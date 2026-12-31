//! Sequential .control execution. Keep solved plots independent of the
//! currently elaborated circuit and stage all files until the program exits.
mod expr;
mod flow;
mod fourier;
mod output;
use super::*;
use crate::measure::{MeasOutcome, Operand};
use expr::Vector;
pub(crate) use expr::{check_expression, check_vector_list, saved_vector};
pub(crate) use flow::{alter_args, alter_path, DeviceEdits};
pub(super) use output::RawSchema;
use std::rc::Rc;
use zams_solve::SourceLine;

#[derive(Default)]
pub(super) struct Text {
    pub bytes: Vec<u8>,
    pub append: bool,
    case: Option<usize>,
    case_start: usize,
}

#[derive(Clone, Default, PartialEq)]
struct Scale {
    bias: bool,
    name: String,
    axis: Vec<f64>,
    outer: Vec<f64>,
}

#[derive(Clone, Copy, Default, PartialEq, Eq, PartialOrd, Ord)]
pub(super) struct SweepPoint {
    pub case: usize,
    pub step: usize,
    pub trial: u64,
}

#[derive(Default)]
struct Data {
    point: SweepPoint,
    run: usize,
    output: usize,
    // Samples charged to this plot can be returned on destroy. The run
    // report and any staged outputs survive the plot.
    samples: usize,
    vars: BTreeMap<String, Vector>,
    // Key by the whole command body. Repeated names can request different
    // thresholds or windows, even on the same plot.
    tran_measures: BTreeMap<String, MeasOutcome>,
    accepted: Accepted,
    unresolved: BTreeSet<String>,
    scale: Rc<Scale>,
    params: BTreeMap<String, f64>,
    saved: Vec<String>,
    // Keep user vectors separate from measurement slots, scale aliases and
    // extra device probes captured only to evaluate expressions.
    let_names: BTreeSet<String>,
    restricted_saves: bool,
    types: BTreeMap<String, String>,
    plot_name: Option<String>,
    source: Option<Metadata>,
}

// A probe can be chosen after the solve by a literal set or foreach.
// Enumerate independent names in v($a,$b) lazily. Repeated occurrences of
// the same variable always select the same value.
fn probe_choices<'a>(
    mut key: &'a str,
    choices: &'a BTreeMap<String, BTreeSet<String>>,
) -> Result<impl Iterator<Item = String> + 'a> {
    let mut parts = Vec::new();
    let mut vars = BTreeMap::new();
    let mut count = 1usize;
    while let Some((before, tail)) = key.split_once('$') {
        let n = tail
            .bytes()
            .take_while(|c| c.is_ascii_alphanumeric() || *c == b'_')
            .count();
        let (var, rest) = tail.split_at(n);
        let Some(values) = choices.get(var) else {
            // The caller can still try a value already defined at solve time.
            count = 0;
            break;
        };
        let braced = usize::from(before.ends_with('{') && rest.starts_with('}'));
        parts.push((&before[..before.len() - braced], var));
        key = &rest[braced..];
        vars.entry(var).or_insert_with(|| {
            let stride = count;
            count = count.saturating_mul(values.len());
            (stride, values.iter().collect::<Vec<_>>())
        });
    }
    crate::limits::points("control probe choices", count)?;
    Ok((0..count).map(move |i| {
        let mut name = String::new();
        for &(prefix, var) in &parts {
            let (stride, values) = &vars[var];
            name.push_str(prefix);
            name.push_str(values[(i / stride) % values.len()]);
        }
        name.push_str(key);
        name
    }))
}

// Named limits can change after the solve. Retain just the native operands
// of those commands on a shared time axis, separate from the print grid.
#[derive(Default)]
struct Accepted {
    start: f64,
    scale: Rc<Scale>,
    fourier: fourier::Fourier,
    columns: BTreeMap<String, (raw::BoundSignal, Vec<Operand>)>,
}

fn native_tran(text: &str, value: impl Fn(&str) -> Result<f64>) -> Result<measure::Measure> {
    measure::Measure::parse(
        text,
        str::to_ascii_lowercase,
        str::to_ascii_lowercase,
        value,
    )
}

impl Accepted {
    // Edge counts bypass the scalar evaluator and parse as positive
    // integers. Bind their probes even if the loop has not started yet
    // or a variable still holds a previous iteration's value.
    fn template(body: &str) -> Result<String> {
        let mut fields = crate::front::tokens(body)?;
        let mut count = false;
        for field in &mut fields {
            if *field == "=" {
                continue;
            }
            if count && field.contains('$') {
                *field = "1";
            }
            count = matches!(cards::lowercase(field).as_ref(), "rise" | "fall" | "cross");
        }
        Ok(fields.join(" "))
    }

    fn bind(
        &mut self,
        text: &str,
        deck: &LoadedDeck,
        c: &Circuit,
        choices: &BTreeMap<String, BTreeSet<String>>,
    ) -> Result<()> {
        // A placeholder lets the measurement grammar identify probes even
        // before a loop variable or an earlier measurement has a value. A
        // WHEN expression containing a second probe still needs both inputs.
        let limit = |term: &str| {
            let term = term.to_ascii_lowercase();
            if term.contains("v(") || term.contains("i(") {
                return Err("expected a scalar limit".into());
            }
            Ok(0.)
        };
        if let Ok(spec) = native_tran(text, limit) {
            for signal in spec.signals().into_iter().flatten() {
                self.bind_key(&signal.label(), deck, c, choices)?;
            }
        } else if let Ok(spec) = measure::Measure::control("tran", cards::split(text).1, limit) {
            // Visit the leaves of inline expressions, leaving let vectors
            // and other computed results on their original plot grid.
            let keys = std::cell::RefCell::new(BTreeSet::new());
            for signal in spec.signals().into_iter().flatten() {
                if let crate::deck::Probe::Voltage(expr) = &signal.probe {
                    let _ = check_expression(expr, |key| {
                        keys.borrow_mut().insert(key.to_owned());
                        Ok(())
                    });
                }
            }
            for key in keys.into_inner() {
                self.bind_key(&key, deck, c, choices)?;
            }
        }
        Ok(())
    }

    fn bind_key(
        &mut self,
        key: &str,
        deck: &LoadedDeck,
        c: &Circuit,
        choices: &BTreeMap<String, BTreeSet<String>>,
    ) -> Result<()> {
        let key = key
            .split_once('.')
            .filter(|(prefix, _)| {
                prefix
                    .strip_prefix("tran")
                    .is_some_and(|n| n.parse::<usize>().is_ok())
            })
            .map_or(key, |(_, tail)| tail);
        for name in probe_choices(key, choices)? {
            if self.columns.contains_key(&name) {
                continue;
            }
            if let Some(probe) = saved_vector(&name, |label| raw::bind_signal(deck, c, label).ok())
            {
                self.columns.insert(name, (probe, Vec::new()));
            }
        }
        Ok(())
    }

    fn replay(&self, mut spec: measure::Measure) -> Option<MeasOutcome> {
        let mut columns = [None; 3];
        for (slot, signal) in columns.iter_mut().zip(spec.signals()) {
            if let Some(signal) = signal {
                *slot = Some(&self.columns.get(&signal.label())?.1);
            }
        }
        if columns.iter().all(Option::is_none) {
            return None;
        }
        spec.default_tran_start(self.start);
        let mut reading = spec.accumulator();
        for (i, &time) in self.scale.axis.iter().enumerate() {
            let probes = columns.map(|col| col.map_or(Operand::default(), |v| v[i]));
            reading.record(time, spec.project_operands(time, probes));
        }
        Some(match reading.finish() {
            Ok((_, x)) => MeasOutcome::Resolved(x),
            Err(e) => MeasOutcome::Unresolved(e.to_string()),
        })
    }
}

#[derive(Clone)]
struct Metadata {
    analysis: RawAnalysis,
    title: String,
    coordinates: BTreeMap<String, f64>,
    axes: usize,
    outer_source: Option<String>,
}

// The plot limit bounds per-run metadata even after destroy. Keep staged
// output separate so a default batch file doesn't halve the control limits.
#[derive(Default)]
struct Budget {
    plots: usize,
    samples: usize,
    bytes: usize,
}
impl Budget {
    fn reserve(&mut self, plots: usize, samples: usize, bytes: usize) -> Result<()> {
        self.plots = self.plots.saturating_add(plots);
        self.samples = self.samples.saturating_add(samples);
        self.bytes = self.bytes.saturating_add(bytes);
        for (resource, used, limit) in [
            ("plot", self.plots, 4096),
            ("sample", self.samples, 8_000_000),
            ("output byte", self.bytes, 128 * 1024 * 1024),
        ] {
            if used > limit {
                return Err(format!("control {resource} limit exceeded ({used} > {limit})").into());
            }
        }
        Ok(())
    }
}

// "set" evaluates a control expression immediately. An option can reference
// deck parameters that only become available when the analysis is built.
enum Temperature {
    Set(f64, SourceLine),
    Option(SpiceLine),
}

// Direct runs use degrees for phase readouts and radians for trigonometry.
// Batch mode and an explicit "set units" use one unit for both.
#[derive(Clone, Copy, PartialEq)]
enum Units {
    Native,
    Radians,
    Degrees,
}

impl Units {
    fn default_for(batch: bool) -> Self {
        if batch {
            Self::Radians
        } else {
            Self::Native
        }
    }
}

pub(super) struct State {
    budget: Budget,
    // Staged files survive destroy and accumulate across appendwrite.
    raw_budget: Budget,
    resets: u64,
    group_start: usize,
    // Keep the original points even after destroy removes the plot data.
    sweeps: Vec<Vec<(SweepPoint, String)>>,
    edits: flow::Edits,
    pub(super) saves: cards::SaveSet,
    // A mandatory limit seen on a non-transient plot still needs a
    // transient in the same .alter case, even if the script omits run.
    assertions: BTreeMap<usize, bool>,
    strings: BTreeMap<String, String>,
    plots: BTreeMap<String, Data>,
    // Live plots in creation order across analysis kinds. The permanent
    // const plot is always first, even after destroy all.
    plot_order: Vec<String>,
    current: String,
    plot_suffix: usize,
    sweep_suffix: usize,
    units: Units,
    pub workers: usize,
    square: bool,
    temp: Option<Temperature>,
    // Executed settings in script order, independent of the deck cards.
    options: Vec<SpiceLine>,
    pub(super) ascii: bool,
    append: bool,
    wr: raw::Wrdata,
    devices: BTreeSet<String>,
    tran_commands: BTreeSet<String>,
    four_commands: BTreeSet<String>,
    probe_choices: BTreeMap<String, BTreeSet<String>>,
    tran_readings_only: bool,
    pub(super) analyses_only: bool,
    tran_samples_before: usize,
    accepted: Accepted,
}

impl Data {
    // setscale also creates RAW metadata for user plots. Only a solved
    // plot owns an entry in the run report and an implicit output slot.
    fn solved(&self) -> bool {
        self.source.is_some() && self.plot_name.is_none()
    }

    fn store_vectors(&mut self, plot: &Plot, axes: usize, noise: bool, square: bool) {
        for (i, key) in plot.labels.iter().enumerate() {
            let mut v = Vector {
                data: vec![],
                complex: false,
                scale: None,
                open_resistance: matches!(plot.analysis, RawAnalysis::Tf)
                    && matches!(key.as_str(), "rin" | "rout"),
            };
            for row in plot.rows() {
                v.data.push(match row[i + axes] {
                    Sample::Real(x) => Complex64::new(if noise && square { x * x } else { x }, 0.),
                    Sample::Complex(x, y) => {
                        v.complex = true;
                        Complex64::new(x, y)
                    }
                });
            }
            let name = if noise {
                ["onoise_spectrum", "inoise_spectrum"][i]
            } else {
                key
            };
            self.vars.insert(name.to_ascii_lowercase(), v);
        }
    }

    fn scale_name(plot: &Plot, deck: &LoadedDeck, kind: &str) -> String {
        match kind {
            "ac" | "noise" | "sp" => "frequency",
            "sens" if plot.analysis == RawAnalysis::Sens(true) => "frequency",
            "tran" => "time",
            "dc" if crate::analysis::temperature_axis(deck) => "temp-sweep",
            "dc" if matches!(plot.analysis, RawAnalysis::Dc(raw::Sweep::Parameter, _)) => {
                "param-sweep"
            }
            "dc" if matches!(plot.analysis, RawAnalysis::Dc(raw::Sweep::Resistance, _)) => {
                "res-sweep"
            }
            "dc" if matches!(plot.analysis, RawAnalysis::Dc(raw::Sweep::Current, _)) => "i-sweep",
            "dc" => "v-sweep",
            _ => deck
                .elements()
                .iter()
                .flat_map(|e| &e.nodes)
                .find(|s| *s != "0" && !s.eq_ignore_ascii_case("gnd"))
                .map_or("", String::as_str),
        }
        .into()
    }

    fn setup_axes(&mut self, plot: &Plot, axes: usize, scale: String) {
        if axes == 2 {
            self.vars.insert(
                "outer_value".into(),
                Vector::real(
                    plot.rows()
                        .map(|row| match row[1] {
                            Sample::Real(x) | Sample::Complex(x, _) => x,
                        })
                        .collect(),
                ),
            );
        }
        if axes > 0 {
            let axis: Vec<_> = plot
                .rows()
                .map(|row| match row[0] {
                    Sample::Real(x) | Sample::Complex(x, _) => x,
                })
                .collect();
            if scale == "temp-sweep" {
                self.vars.insert("temp".into(), Vector::real(axis.clone()));
            }
            self.vars.insert(scale.clone(), Vector::real(axis.clone()));
            self.scale = Rc::new(Scale {
                name: scale,
                axis,
                bias: false,
                outer: self
                    .vars
                    .get("outer_value")
                    .map(|v| v.data.iter().map(|z| z.re).collect())
                    .unwrap_or_default(),
            });
        } else {
            let axis = vec![self
                .vars
                .get(&format!("v({scale})"))
                .map_or(0., |v| v.at(0).re)];
            self.scale = Rc::new(Scale {
                name: scale,
                axis,
                bias: true,
                ..Default::default()
            });
        }
        for v in self.vars.values_mut() {
            v.scale = Some(self.scale.clone());
        }
    }

    fn noise_totals(&mut self, square: bool) {
        for name in ["onoise", "inoise"] {
            let y = &self.vars[&format!("{name}_spectrum")].data;
            let power = |z: Complex64| if square { z.re } else { z.re * z.re };
            let sum: f64 = self
                .scale
                .axis
                .windows(2)
                .zip(y.windows(2))
                .map(|(x, y)| {
                    let (a, b) = (power(y[0]), power(y[1]));
                    if x[0] <= 0. || a <= 0. || b <= 0. || a == b {
                        return (x[1] - x[0]) * a.midpoint(b);
                    }
                    // Integrate a power law between successive log-frequency samples.
                    let ratio = (x[1] / x[0]).ln();
                    let exponent = 1. + (b / a).ln() / ratio;
                    if exponent.abs() < 1e-10 {
                        a * x[0] * ratio
                    } else {
                        a * x[0] * (exponent * ratio).exp_m1() / exponent
                    }
                })
                .sum();
            self.vars.insert(
                format!("{name}_total"),
                Vector::scalar(if square { sum } else { sum.sqrt() }),
            );
        }
    }

    fn store_metadata(
        &mut self,
        plot: Plot,
        axes: usize,
        deck: &LoadedDeck,
        run: &Run,
        selected: Vec<String>,
    ) {
        let kind = run.analysis;
        for (name, x) in run.measurements.resolved() {
            self.vars.insert(name.into(), Vector::scalar(x));
        }
        self.params = deck.parameters.clone();
        self.saved = if kind == "noise" {
            vec!["onoise_spectrum".into(), "inoise_spectrum".into()]
        } else if matches!(kind, "op" | "dc" | "ac" | "tran") {
            selected
        } else {
            plot.labels
        };
        self.source = Some(Metadata {
            analysis: plot.analysis,
            title: plot.title,
            coordinates: plot.coordinates,
            axes,
            outer_source: deck.dc2.as_ref().map(|s| s.source.clone()),
        });
    }

    fn integrated_noise(&self) -> Self {
        Self {
            tran_measures: BTreeMap::new(),
            accepted: Accepted::default(),
            unresolved: BTreeSet::new(),
            restricted_saves: false,
            point: self.point,
            run: self.run,
            output: self.output,
            samples: 0,
            params: self.params.clone(),
            types: BTreeMap::new(),
            plot_name: None,
            saved: vec!["onoise_total".into(), "inoise_total".into()],
            let_names: BTreeSet::new(),
            source: self.source.clone().map(|mut src| {
                src.axes = 0;
                src
            }),
            scale: Rc::new(Scale {
                axis: vec![0.],
                ..Default::default()
            }),
            vars: self
                .vars
                .iter()
                .filter(|(k, _)| k.ends_with("_total"))
                .map(|(k, v)| (k.clone(), v.clone()))
                .collect(),
        }
    }
}

impl State {
    fn new(batch: bool, program: &[(SourceLine, String)]) -> Self {
        // Device asks need a live bias solution. Bind them before the
        // solver drops the circuit, using the same sampler as .save.
        let mut devices = BTreeSet::new();
        let mut tran_commands = BTreeSet::new();
        let mut four_commands = BTreeSet::new();
        let mut probe_choices = BTreeMap::<String, BTreeSet<String>>::new();
        let mut tran_readings_only = true;
        let mut analyses_only = true;
        for (_, text) in program {
            let (cmd, args) = cards::split(text);
            let cmd = cmd.to_ascii_lowercase();
            analyses_only &= matches!(cmd.as_str(), "quit" | "reset" | "option" | "options")
                || matches!(
                    Directive::parse(&cmd),
                    Directive::Run | Directive::Execute(_)
                );
            // Only a straight-line program with no vector consumers can
            // dispense with a copy of the print grid. Check the actual
            // measurement bindings separately for each elaborated point.
            tran_readings_only &= !args.contains('$')
                && match cmd.as_str() {
                    "run" | "tran" | "destroy" | "quit" => true,
                    "meas" | "measure" => cards::split(args).0.eq_ignore_ascii_case("tran"),
                    _ => false,
                };
            // A script can select its probe after the transient has finished.
            // Keep the literal choices so only those columns need recording.
            if cmd == "foreach" {
                let (var, list) = cards::split(args);
                if let Ok(values) = crate::front::tokens(list) {
                    probe_choices
                        .entry(var.to_ascii_lowercase())
                        .or_default()
                        .extend(values.into_iter().map(str::to_ascii_lowercase));
                }
            } else if cmd == "set" {
                if let Ok(fields) = crate::front::comma_fields(args) {
                    for assignment in fields.windows(3) {
                        if let [var, "=", value] = assignment {
                            probe_choices
                                .entry(var.to_ascii_lowercase())
                                .or_default()
                                .insert(value.to_ascii_lowercase());
                        }
                    }
                }
            }
            if matches!(cmd.as_str(), "fourier" | "four") {
                four_commands.insert(args.to_owned());
            }
            if matches!(cmd.as_str(), "meas" | "measure") {
                let analysis = cards::split(args).0;
                if analysis.eq_ignore_ascii_case("tran") || analysis.contains('$') {
                    tran_commands.insert(args.to_owned());
                }
            }
            if !matches!(
                cmd.as_str(),
                "print"
                    | "let"
                    | "wrdata"
                    | "write"
                    | "meas"
                    | "measure"
                    | "if"
                    | "while"
                    | "dowhile"
            ) {
                continue;
            }
            for part in text.split('@').skip(1) {
                if let Some((device, _)) = part.split_once(']') {
                    if device.contains('[') && !device.contains(char::is_whitespace) {
                        devices.insert(format!("@{}]", device.to_ascii_lowercase()));
                    }
                }
            }
        }
        Self {
            budget: Default::default(),
            raw_budget: Default::default(),
            resets: 0,
            group_start: 0,
            sweeps: Vec::new(),
            edits: Default::default(),
            saves: Default::default(),
            assertions: Default::default(),
            strings: Default::default(),
            plots: BTreeMap::from([(
                "const".into(),
                Data {
                    scale: Rc::new(Scale {
                        axis: vec![0.],
                        ..Default::default()
                    }),
                    ..Default::default()
                },
            )]),
            plot_order: vec!["const".into()],
            current: "const".into(),
            plot_suffix: 1,
            sweep_suffix: 1,
            units: Units::default_for(batch),
            workers: 1,
            square: false,
            temp: None,
            options: Vec::new(),
            ascii: false,
            append: false,
            wr: Default::default(),
            devices,
            tran_commands,
            four_commands,
            probe_choices,
            tran_readings_only,
            analyses_only,
            tran_samples_before: 0,
            accepted: Accepted::default(),
        }
    }

    pub(super) fn phase_radians(&self) -> bool {
        self.units == Units::Radians
    }

    pub(super) fn prepare_tran(
        &mut self,
        deck: &mut LoadedDeck,
        c: &Circuit,
    ) -> Result<Vec<String>> {
        // Include readings, preflighted grid space and any accepted-step
        // trace in the amount returned when this plot is destroyed.
        self.tran_samples_before = self.budget.samples;
        let mut pending = Vec::new();
        self.accepted = Accepted {
            start: deck.tran_start,
            scale: Rc::new(Scale {
                name: "time".into(),
                ..Default::default()
            }),
            ..Default::default()
        };
        for args in &self.tran_commands {
            // A dynamic prefix may already be available before the solve.
            // Otherwise defer binding until the command actually executes.
            let Ok((target, body)) = self.measurement_args(args) else {
                continue;
            };
            if target != "tran" {
                continue;
            }
            // Only literal limits are immutable. Even an existing deck
            // parameter can be shadowed by a let before the command runs.
            if args.contains('$') {
                let template = Accepted::template(&body)?;
                self.accepted
                    .bind(&format!("tran {template}"), deck, c, &self.probe_choices)?;
                if let Ok(expanded) = self.expand(&template) {
                    self.accepted.bind(
                        &format!("tran {expanded}"),
                        deck,
                        c,
                        &self.probe_choices,
                    )?;
                }
                continue;
            }
            let text = format!("tran {body}");
            let Ok(mut spec) = native_tran(&text, crate::expr::measurement_scalar) else {
                self.accepted.bind(&text, deck, c, &self.probe_choices)?;
                continue;
            };
            if spec.signals().iter().all(Option::is_none)
                || spec.bind_names(deck).is_err()
                || spec.start_in_deck(deck, c).is_err()
            {
                continue;
            }
            self.budget.reserve(0, 1, body.len())?;
            spec.default_tran_start(deck.tran_start);
            deck.measures.push(spec);
            pending.push(body);
        }
        Ok(pending)
    }

    pub(super) fn accepted_sample(
        &mut self,
        time: f64,
        read: &dyn Fn(zams_solve::Node) -> f64,
    ) -> Result<()> {
        let trace = &mut self.accepted;
        if trace.columns.is_empty() {
            return Ok(());
        }
        let sample = |&raw::BoundSignal(p, n, law): &_| Operand::sample(law, read(p), read(n));
        // Adjacent steps share an endpoint. Keep both sides of actual jumps.
        if trace.scale.axis.last() == Some(&time)
            && trace
                .columns
                .values()
                .all(|(probe, values)| values.last() == Some(&sample(probe)))
        {
            return Ok(());
        }
        self.budget.reserve(0, trace.columns.len() + 1, 0)?;
        Rc::make_mut(&mut trace.scale).axis.push(time);
        for (probe, values) in trace.columns.values_mut() {
            values.push(sample(probe));
        }
        Ok(())
    }

    pub(super) fn needs_tran_vectors(&self, deck: &LoadedDeck, pending: usize) -> bool {
        !self.tran_readings_only
            || pending != self.tran_commands.len()
            || (pending != 0 && deck.saves.requested() && !deck.saves.has_wildcards())
    }

    pub(super) fn reserve_plots(
        &mut self,
        plots: &[Plot],
        deck: &LoadedDeck,
        capture: bool,
        json_columns: usize,
    ) -> Result<()> {
        // The last plot belongs to the VM. Preflight both grids before
        // taking the first timestep, including the final partial interval.
        let (live, outputs) = plots.split_last().unwrap();
        let rows = if live.analysis == RawAnalysis::Tran {
            let (dt, stop) = deck.tran.ok_or("missing .tran")?;
            (((stop - deck.tran_start) / dt).ceil() as usize).saturating_add(1)
        } else {
            0
        };
        let count = |plot: &Plot| rows.saturating_mul(plot.labels.len() + 1);
        let samples = if capture { count(live) } else { 0 };
        self.budget
            .reserve(1, deck.parameters.len().saturating_add(samples), 0)?;
        // A JSON file retains every row even when the VM only needs a
        // measurement. The stdout preview is already bounded separately.
        self.raw_budget
            .reserve(0, rows.saturating_mul(json_columns), 0)?;
        for output in outputs {
            if output.kind == FileKind::Raw && output.data.is_some() {
                self.raw_budget
                    .reserve(1, 0, count(output).saturating_mul(size_of::<f64>()))?;
            } else {
                self.raw_budget.reserve(1, count(output), 0)?;
            }
        }
        Ok(())
    }
    pub(super) fn account_samples(&mut self, plots: &[Plot]) -> Result<()> {
        let (live, outputs) = plots.split_last().unwrap();
        if live.analysis != RawAnalysis::Tran {
            self.budget.reserve(0, live.samples.len(), 0)?;
            for output in outputs {
                self.raw_budget.reserve(0, output.samples.len(), 0)?;
            }
        }
        Ok(())
    }
    pub(super) fn configure(
        &self,
        cards: &mut Cards,
    ) -> Result<Option<Vec<crate::spectre::Template>>> {
        self.edits.apply(cards)?;
        for line in &mut cards.lines {
            if line.text.contains('$')
                && matches!(Directive::line(&line.text), Directive::Execute(_))
            {
                line.text = self.expand(&line.text)?;
            }
        }
        let evaluated;
        let temp = match &self.temp {
            Some(Temperature::Set(temp, _)) if cards.spectre.is_empty() => {
                crate::deck::apply_overrides(
                    cards,
                    &BTreeMap::from([("--temp".into(), temp.to_string())]),
                )?;
                None
            }
            // Native analyses are rebuilt from their original input. Supply
            // the evaluated temperature to the same pass as the other options.
            Some(Temperature::Set(temp, origin)) => {
                evaluated = SpiceLine {
                    text: format!(".temp {temp}"),
                    source: Some(origin.clone()),
                };
                Some(&evaluated)
            }
            Some(Temperature::Option(line)) => Some(line),
            None => None,
        };
        let options = self.options.iter().chain(temp);
        if !cards.spectre.is_empty() {
            let replace_temp = matches!(self.temp, Some(Temperature::Set(..)));
            return crate::spectre::Template::with_batch_edits(cards, options, replace_temp);
        }
        if matches!(self.temp, Some(Temperature::Option(_))) {
            // Keep an earlier deck temperature from shadowing the VM
            // setting when function binding replays declarations in order.
            let mut top = cards::top_level();
            cards.lines.retain(|card| {
                let cmd = cards::split(&card.text).0;
                !top(cmd) || !cmd.eq_ignore_ascii_case(".temp")
            });
        }
        if let Some(line) = temp {
            cards.insert_base(line.clone());
        }
        // Each case overlays its cards on the base before the script runs.
        // Append executed options after the overlay as well as the base.
        if !self.options.is_empty() {
            let lines = std::mem::take(&mut cards.lines);
            for line in lines {
                if cards::split(&line.text).0.eq_ignore_ascii_case(".alter") {
                    cards.lines.extend_from_slice(&self.options);
                }
                cards.lines.push(line);
            }
            cards.lines.extend_from_slice(&self.options);
        }
        Ok(None)
    }
    fn reset(&mut self) {
        self.edits.reset();
        self.temp = None;
        self.options.clear();
        self.resets += 1;
    }

    fn option(&mut self, origin: &SourceLine, args: &str) -> Result<()> {
        let (temp, settings) = cards::ControlBlock::option_settings(
            args,
            cards::Invocation {
                sequential: true,
                command: None,
            },
        )?;
        if !settings.is_empty() {
            // A loop may revisit this command. Keep its latest execution.
            self.options
                .retain(|line| line.source.as_ref() != Some(origin));
            self.options.push(SpiceLine {
                text: format!(".option {settings}"),
                source: Some(origin.clone()),
            });
        }
        if let Some(temp) = temp {
            self.temp = Some(Temperature::Option(SpiceLine {
                text: format!(".temp {temp}"),
                source: Some(origin.clone()),
            }));
        }
        Ok(())
    }
    pub(super) fn capture(
        &self,
        deck: &LoadedDeck,
        c: &Circuit,
        kind: Analysis,
        run: usize,
        selected: &[String],
    ) -> Result<Plot> {
        let mut vectors = vec![];
        if matches!(
            kind,
            Analysis::Op | Analysis::Dc | Analysis::Ac | Analysis::Tran
        ) {
            vectors.extend_from_slice(selected);
            // Saves restrict node and branch vectors. Device queries need
            // live samples even when omitted from the default export list.
            if matches!(kind, Analysis::Tran | Analysis::Op | Analysis::Dc) {
                vectors.extend(self.devices.iter().cloned());
            }
            vectors.sort();
            vectors.dedup();
        }
        let dest = Destination {
            kind: FileKind::Raw,
            request: Request {
                file: PathBuf::new(),
                append: false,
                format: Format::Raw(false),
                vectors,
                target: Target::Analysis,
            },
        };
        Plot::new(&dest, kind, deck, c, run, 0)
    }
    pub(super) fn observe_assertions(&mut self, deck: &LoadedDeck, transient: bool) {
        if deck.soa.iter().any(|m| m.assertion) {
            let case = deck.coordinates.get("alter").copied().unwrap_or_default() as usize;
            *self.assertions.entry(case).or_default() |= transient;
        }
    }

    fn needs_assertions(&self) -> bool {
        self.assertions.values().any(|checked| !checked)
    }

    pub(super) fn begin_step(&mut self) {
        self.sweeps.push(Vec::new());
    }

    fn sweep_group(&self, selected: &str) -> Option<&[(SweepPoint, String)]> {
        self.sweeps
            .iter()
            .rev()
            .find(|group| {
                group
                    .iter()
                    .rfind(|(_, name)| self.plots.contains_key(name))
                    .is_some_and(|(_, name)| name == selected)
            })
            .map(Vec::as_slice)
    }

    fn sweep_plots(&self, selected: &str) -> Vec<String> {
        self.sweep_group(selected)
            .map(|group| {
                group
                    .iter()
                    .map(|(_, name)| name)
                    .filter(|name| self.plots.contains_key(*name))
                    .cloned()
                    .collect()
            })
            .unwrap_or_else(|| vec![selected.to_owned()])
    }

    // ngspice shares the suffix across plot types and advances it only
    // when the proposed name is already in use.
    fn plot_name(&mut self, kind: &str) -> String {
        // Siblings of one invocation need unique names without advancing
        // the next analysis past the first point (tran1..3, then ac1..3).
        let first = self.sweeps.last().is_none_or(Vec::is_empty);
        if first {
            self.sweep_suffix = self.plot_suffix;
        }
        loop {
            let name = format!("{kind}{}", self.sweep_suffix);
            if !self.plots.contains_key(&name) {
                if first {
                    self.plot_suffix = self.sweep_suffix;
                }
                return name;
            }
            self.sweep_suffix += 1;
        }
    }

    fn insert_plot(&mut self, kind: &str, data: Data) -> String {
        let name = self.plot_name(kind);
        self.plots.insert(name.clone(), data);
        self.plot_order.push(name.clone());
        name
    }

    pub(super) fn store<'a>(
        &mut self,
        mut plot: Plot,
        deck: &LoadedDeck,
        run: &Run,
        (index, output, point): (usize, usize, SweepPoint),
        selected: Vec<String>,
        pending: impl Iterator<Item = (String, &'a measure::Reading<'a>)>,
    ) {
        let kind = run.analysis;
        let mut data = Data {
            restricted_saves: deck.saves.requested() && !deck.saves.has_wildcards(),
            point,
            run: index,
            output,
            samples: if kind == "tran" {
                self.budget.samples - self.tran_samples_before
            } else {
                plot.samples.len()
            },
            accepted: std::mem::take(&mut self.accepted),
            tran_measures: pending
                .map(|(body, reading)| (body, reading.finish().into()))
                .collect(),
            ..Default::default()
        };
        let axes = plot.axes().len();
        let noise = kind == "noise";
        let scale = Data::scale_name(&plot, deck, kind);
        // The script may change sqrnoise before writing either saved plot.
        if let RawAnalysis::Noise { squared, .. } = &mut plot.analysis {
            *squared = self.square;
        }
        data.store_vectors(&plot, axes, noise, self.square);
        data.setup_axes(&plot, axes, scale);
        if noise {
            data.noise_totals(self.square);
        }
        data.store_metadata(plot, axes, deck, run, selected);
        // ngspice makes the integrated noise plot current. Keep the totals
        // accessible from the spectrum as well for direct scalar references.
        if noise && data.scale.axis.len() > 1 {
            let totals = data.integrated_noise();
            self.insert_plot(kind, data);
            data = totals;
        }
        let name = self.insert_plot(kind, data);
        // Fourier readouts participate in destroy order, but creating one
        // keeps the transient selected for subsequent commands.
        if kind != "four" {
            self.current.clone_from(&name);
        }
        self.sweeps.last_mut().unwrap().push((point, name));
    }

    // Match lookup for bare names. A local vector or node voltage shadows
    // a shared variable, but an implicit branch-current alias does not.
    fn uses_const(&self, plot: &str, key: &str) -> bool {
        self.plots["const"].vars.contains_key(key)
            && expr::direct_vector(key, |name| self.plots[plot].vars.get(name)).is_none()
    }

    fn let_binding(&mut self, args: &str) -> Result<()> {
        let (name, rhs) = args
            .split_once('=')
            .ok_or("expected let NAME = expression")?;
        let name = self
            .shared_expansion("let target", name)?
            .trim()
            .to_ascii_lowercase();
        let (key, index) = match name.split_once('[') {
            Some((key, index)) => {
                let index = index.strip_suffix(']').ok_or("missing ]")?;
                check_delimiters(index)?;
                (key, Some(index))
            }
            None => (name.as_str(), None),
        };
        // A numeric prefix would be read back as a literal.
        let variable = key.rsplit_once('.').map_or(key, |(_, k)| k);
        if variable.starts_with(|c: char| c.is_ascii_digit()) {
            return Err(format!("invalid let name {name}").into());
        }
        let evaluate = |vm: &Self| -> Result<_> {
            let rhs = vm.expand(rhs)?;
            check_delimiters(&rhs)?;
            let value = vm.eval(&rhs)?;
            check_finite(&value)?;
            let index = if let Some(index) = index {
                let i = vm.scalar(index)?;
                if i < 0. || i.fract() != 0. {
                    return Err("invalid vector index".into());
                }
                Some(i as usize)
            } else {
                None
            };
            Ok((value, index))
        };
        let current = self.current.clone();
        let plots = self.sweep_plots(&current);
        // A failed .meas can leave a local binding on only some plots.
        // If any plot shadows the constant, write locally on every plot.
        let shared = key.starts_with("const.")
            || (!key.contains('.') && plots.iter().all(|plot| self.uses_const(plot, key)));
        if shared {
            // Check both the value and the subscript before changing a
            // shared vector. Every run must see the same old counter.
            let ((value, index), ()) = self.shared_value("let assignment", |vm| {
                let (mut value, index) = evaluate(vm)?;
                if plots.len() > 1 && value.scale.as_ref().is_some_and(|axis| axis.bias) {
                    // Operating points act as scalars even at different biases.
                    value.scale = None;
                }
                Ok(((value, index), ()))
            })?;
            return self.assign(&format!("const.{variable}"), value, index, true);
        }
        if key.contains('.') {
            let (value, index) = evaluate(self)?;
            return self.assign(key, value, index, true);
        }
        let result = plots.into_iter().try_for_each(|plot| {
            self.current = plot;
            let (value, index) = evaluate(self)?;
            self.assign(key, value, index, true)
        });
        self.current = current;
        result
    }

    fn assign(
        &mut self,
        name: &str,
        v: Vector,
        index: Option<usize>,
        from_let: bool,
    ) -> Result<()> {
        let name = name.trim().to_ascii_lowercase();
        let name = name.as_str();
        let (plot, key) = name.split_once('.').unwrap_or((&self.current, name));
        if key.is_empty() || !key.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_') {
            return Err(format!("invalid let name {name}").into());
        }
        if index.is_none() {
            self.budget.reserve(0, v.data.len(), 0)?;
        }
        let p = self
            .plots
            .get_mut(plot)
            .ok_or_else(|| format!("unknown plot {plot}"))?;
        if let Some(i) = index {
            let target = p.vars.get_mut(key).ok_or("unknown indexed vector")?;
            let [value] = v.data.as_slice() else {
                return Err("expected scalar for indexed assignment".into());
            };
            *target.data.get_mut(i).ok_or("invalid vector index")? = *value;
            target.complex |= v.complex;
            target.open_resistance |= v.open_resistance;
        } else {
            p.samples += v.data.len();
            p.unresolved.remove(key);
            if from_let {
                p.let_names.insert(key.into());
            } else {
                p.let_names.remove(key);
            }
            p.vars.insert(key.into(), v);
        }
        Ok(())
    }
    fn expand(&self, text: &str) -> Result<String> {
        self.expand_output(text).map(|(expanded, _)| expanded)
    }

    // A previous point may already have executed successfully. Substitution
    // errors still describe the input command, whichever point failed.
    fn expand_argument(&self, text: &str, failure: &mut Exit) -> Result<String> {
        *failure = Exit::Input;
        self.expand(text)
    }

    fn plot_local(&self, key: &str) -> bool {
        !key.split_once('.')
            .is_some_and(|(plot, _)| self.plots.contains_key(plot))
            && !self.uses_const(&self.current, key)
            && !matches!(key, "pi" | "j")
    }

    // Display commands need to know whether a substitution varies by plot.
    fn expand_output(&self, text: &str) -> Result<(String, bool)> {
        let mut local = false;
        let mut out = String::new();
        // Repeated substitutions can grow exponentially in just a few
        // ticks. Bound the command before copying each replacement.
        let mut size = Budget::default();
        let mut append = |part: &str| -> Result<()> {
            size.reserve(0, 0, part.len())?;
            out.push_str(part);
            Ok(())
        };
        let mut rest = text;
        while let Some((before, tail)) = rest.split_once('$') {
            let vector = tail.starts_with('&');
            let name = tail.strip_prefix('&').unwrap_or(tail);
            let mut end = name
                .bytes()
                .take_while(|c| {
                    c.is_ascii_alphanumeric() || *c == b'_' || (vector && matches!(*c, b'.' | b'#'))
                })
                .count();
            let base = &name[..end];
            // Keep the whole probe and any following sample index. Stop at
            // the matching delimiter so surrounding expression syntax stays intact.
            if vector && end > 0 {
                for (open, close) in [('(', ')'), ('[', ']')] {
                    let suffix = &name[end..];
                    if suffix.starts_with(open) {
                        let mut depth = 0;
                        end += suffix
                            .find(|c| {
                                if c == open {
                                    depth += 1;
                                } else if c == close {
                                    depth -= 1;
                                }
                                depth == 0
                            })
                            .ok_or_else(|| format!("missing {close} in vector substitution"))?
                            + 1;
                    }
                }
            }
            // ngspice uses {$var} to delimit a substitution inside a name.
            let braced = before.ends_with('{') && name[end..].starts_with('}');
            append(&before[..before.len() - usize::from(braced)])?;
            // A digit-leading node such as 3v3 would parse as a number.
            // Keep the sample index outside the probe, as in $&v(3v3)[0].
            let probe;
            let key = if vector && base.starts_with(|c: char| c.is_ascii_digit()) {
                probe = format!("v({base}){}", &name[base.len()..end]);
                &probe[..]
            } else {
                &name[..end]
            };
            if key.eq_ignore_ascii_case("curplot") {
                local = true;
                append(&self.current)?
            } else if let Some(value) = self
                .strings
                .get(&key.to_ascii_lowercase())
                .filter(|_| !vector)
            {
                append(value)?
            } else if key.is_empty() && vector {
                return Err("expected vector name after $&".into());
            } else if key.is_empty() {
                append("$")?
            } else {
                local |= self.plot_local(&key.to_ascii_lowercase());
                append(&self.scalar(key)?.to_string())?
            }
            rest = &name[end + usize::from(braced)..];
        }
        append(rest)?;
        Ok((out, local))
    }
    fn set(&mut self, origin: &SourceLine, args: &str) -> Result<()> {
        let fields = crate::front::comma_fields(args)?;
        let mut it = fields.into_iter().peekable();
        while let Some(k) = it.next() {
            let value = if it.next_if_eq(&"=").is_some() {
                it.next().ok_or("missing set value")?
            } else {
                ""
            };
            match k.to_ascii_lowercase().as_str() {
                "units" => {
                    self.units = match value.to_ascii_lowercase().as_str() {
                        "degrees" => Units::Degrees,
                        "radians" => Units::Radians,
                        _ => return Err("expected degrees or radians".into()),
                    }
                }
                "num_threads" => {
                    self.workers = value.parse()?;
                    if self.workers == 0 {
                        return Err("expected positive num_threads".into());
                    }
                    self.workers = self
                        .workers
                        .min(std::thread::available_parallelism().map_or(1, usize::from));
                }
                "temp" => {
                    let (temp, ()) =
                        self.shared_value("set temp", |vm| Ok((vm.scalar(value)?, ())))?;
                    self.temp = Some(Temperature::Set(temp, origin.clone()));
                }
                "sqrnoise" => self.square = true,
                "appendwrite" => self.append = true,
                "filetype" => {
                    self.ascii = value
                        .trim_matches(['"', '\''])
                        .eq_ignore_ascii_case("ascii")
                }
                "wr_singlescale" => self.wr.single = true,
                "wr_vecnames" => self.wr.names = true,
                "numdgt" => self.wr.precision = value.parse::<usize>()?.min(32),
                "curplot" => {
                    let mut name = value.to_ascii_lowercase();
                    if name == "new" {
                        self.budget.reserve(1, 0, 0)?;
                        self.sweeps.clear();
                        name = self.insert_plot(
                            "unknown",
                            Data {
                                scale: self.plots["const"].scale.clone(),
                                ..Default::default()
                            },
                        );
                    }
                    if !self.plots.contains_key(&name) {
                        return Err(format!("unknown plot {name}").into());
                    }
                    self.sweeps.clear();
                    self.current = name;
                }
                _ if !value.is_empty() => {
                    // Quotes group a single field, even when its contents
                    // are empty. Subsequent substitutions use the contents.
                    let value = match value.chars().next() {
                        Some(q @ ('\'' | '"')) => value[1..].strip_suffix(q).unwrap_or(value),
                        _ => value,
                    };
                    self.budget.reserve(0, 0, k.len() + value.len())?;
                    self.strings.insert(k.to_ascii_lowercase(), value.into());
                }
                _ => {}
            }
        }
        Ok(())
    }
    // A string variable may supply several words, e.g. "tran t50".
    // Defer the remaining substitutions until the sweep point is known.
    fn measurement_args(&self, args: &str) -> Result<(String, String)> {
        let (head, tail) = cards::split(args);
        let head = self.expand(head)?;
        let (target, prefix) = cards::split(head.trim_matches(['"', '\'']));
        let body = if prefix.is_empty() {
            tail.to_owned()
        } else {
            format!("{prefix} {tail}")
        };
        Ok((target.to_ascii_lowercase(), body))
    }

    fn measure(
        &mut self,
        args: &str,
        report: &mut Report,
        group_start: usize,
        failure: &mut Exit,
    ) -> Result<()> {
        *failure = Exit::Input;
        let (target, body) = self.measurement_args(args)?;
        let p = &self.plots[&self.current];
        if !p.solved() {
            return Err("meas must follow run or a matching analysis".into());
        }
        let active = report.runs[p.run].analysis;
        let group = self.sweep_group(&self.current);
        // Select the latest matching analysis without changing curplot.
        let selected = if target == active {
            self.current.clone()
        } else {
            // setplot selects just one point, even when other siblings live.
            let live = self
                .plots
                .iter()
                .filter(|(_, plot)| plot.solved() && (group.is_some() || plot.point == p.point));
            let in_group = |name: &str, plot: &Data| {
                name == self.current || (p.run >= group_start && plot.run >= group_start)
            };
            // A standalone command such as ac can follow the transient.
            // Keep the separate DC fallback restricted to groups with an OP.
            let prior_tran = target == "tran";
            let prefer_sweep = target == "dc"
                && live.clone().any(|(name, plot)| {
                    in_group(name, plot) && report.runs[plot.run].analysis == "op"
                });
            let plots = live
                .filter(|(name, plot)| {
                    let kind = report.runs[plot.run].analysis;
                    in_group(name, plot) || prior_tran || (prefer_sweep && kind == "dc")
                })
                .map(|(name, plot)| (plot.run, report.runs[plot.run].analysis, name));
            measurement_plot(&target, plots)
                .ok_or_else(|| {
                    format!(
                        "meas {target} must follow a matching analysis, active plot is {active}"
                    )
                })?
                .clone()
        };
        let saved = self.current.clone();
        let mut siblings = BTreeMap::new();
        if selected != saved {
            if let Some(group) = group {
                siblings.extend(group.iter().cloned());
            } else {
                siblings.insert(p.point, saved.clone());
            }
        }
        let plots = self.sweep_plots(&selected);
        let swept = plots.len() > 1 || siblings.len() > 1;
        let result = plots.into_iter().try_for_each(|name| {
            // A destroyed sibling falls back to the measured plot. A point
            // outside the active selection must not be measured at all.
            let active = match siblings.get(&self.plots[&name].point) {
                Some(sibling) if self.plots.contains_key(sibling) => sibling,
                None if selected != saved => return Ok(()),
                _ => &name,
            };
            self.current.clone_from(active);
            let body = self.expand_argument(&body, failure)?;
            self.current.clone_from(&name);
            *failure = Exit::Exec;
            let Some((key, values)) = self.measure_current(&body, report, active, swept)? else {
                return Ok(());
            };
            if active != &name {
                self.assign(&key, values.clone(), None, false)?;
                self.current.clone_from(active);
            }
            self.assign(&key, values, None, false)
        });
        self.current = saved;
        result
    }

    fn measure_current(
        &mut self,
        body: &str,
        report: &mut Report,
        active: &str,
        swept: bool,
    ) -> Result<Option<(String, Vector)>> {
        let p = &self.plots[&self.current];
        let kind = report.runs[p.run].analysis;
        let scalar = |s: &str| {
            // A PARAM depending on a missing result is itself unresolved.
            // Keep this local to the plot without creating a printable vector.
            if p.unresolved.contains(&s.to_ascii_lowercase()) {
                Ok(f64::NAN)
            } else {
                self.measurement_scalar(s)
            }
        };
        let mut spec = measure::Measure::control(kind, body, scalar)?;
        if self.phase_radians() {
            spec.phase_radians()
        }
        let mut values = Vec::new();
        let mut unresolved = false;
        let mut publish = |bias: Option<f64>, outcome: MeasOutcome| {
            let coordinate = bias.map(|bias| {
                let source = p
                    .source
                    .as_ref()
                    .and_then(|s| s.outer_source.as_deref())
                    .unwrap_or("outer_value");
                format!("{source}={bias}")
            });
            match &outcome {
                MeasOutcome::Resolved(x) => values.push(*x),
                MeasOutcome::Unresolved(reason) => {
                    unresolved = true;
                    let location = coordinate.as_deref().unwrap_or(&self.current);
                    report.diagnostics.push(format!("{location}: {reason}"));
                }
            }
            report.runs[p.run]
                .measurements
                .add(&spec.name, outcome, coordinate.as_deref());
        };
        let live = p.tran_measures.get(body);
        let replay = if live.is_none() && !p.accepted.columns.is_empty() {
            native_tran(&format!("{} {body}", spec.analysis), scalar)
                .ok()
                .and_then(|spec| p.accepted.replay(spec))
        } else {
            None
        };
        if let Some(native) = live.or(replay.as_ref()) {
            // Explicit saves still restrict control commands, including
            // those whose readings were collected during the solve.
            if p.restricted_saves {
                for signal in spec.signals().into_iter().flatten() {
                    if let crate::deck::Probe::Voltage(key) = &signal.probe {
                        self.eval(key)?;
                    }
                }
            }
            publish(None, native.clone());
        } else {
            self.measure_vectors(p, &spec, publish)?;
        }
        if unresolved {
            // Never expose a stale or partially populated result vector.
            for name in [self.current.as_str(), active] {
                let plot = self.plots.get_mut(name).unwrap();
                plot.vars.remove(&spec.name);
                plot.unresolved.insert(spec.name.clone());
            }
            if !swept {
                self.plots.get_mut("const").unwrap().vars.remove(&spec.name);
            }
            Ok(None)
        } else {
            Ok(Some((spec.name, Vector::real(values))))
        }
    }

    fn measure_vectors(
        &self,
        p: &Data,
        spec: &measure::Measure,
        mut publish: impl FnMut(Option<f64>, MeasOutcome),
    ) -> Result<()> {
        if !p.accepted.columns.is_empty() && spec.signals().iter().any(Option::is_some) {
            // A non-scalar let vector requires the print grid. Propagate evaluation
            // errors instead of retrying the expression at different times.
            let measured = spec.on_vectors(
                &p.accepted.scale.axis,
                &[],
                |key, _| {
                    let v = self.eval_accepted(key)?;
                    Ok(v.data
                        .iter()
                        .map(|z| Operand {
                            value: z.re,
                            scale: 0.,
                        })
                        .collect())
                },
                &mut publish,
            );
            match measured {
                Err(e) if e.is::<expr::UnknownVector>() => (),
                result => return result,
            }
        }
        spec.on_vectors(
            &p.scale.axis,
            &p.scale.outer,
            |key, phase| {
                let v = if spec.analysis == "ac" {
                    self.eval_ac_operand(key)?
                } else {
                    self.eval(key)?
                };
                v.check_scale(&p.scale)?;
                // A saved difference can stand alone. When the plot also
                // has both terminals, retain their scale for crossing tests.
                let terminals = key
                    .strip_prefix("v(")
                    .and_then(|s| s.strip_suffix(')'))
                    .and_then(|s| s.split_once(','))
                    .and_then(|(a, b)| {
                        let node = |n: &str| p.vars.get(&format!("v({})", n.trim()));
                        Some((node(a)?, node(b)?))
                    })
                    .filter(|(a, b)| a.data.len() == v.data.len() && b.data.len() == v.data.len());
                Ok(v.data
                    .iter()
                    .enumerate()
                    .map(|(i, z)| Operand {
                        value: if phase && self.phase_radians() {
                            z.re.to_degrees()
                        } else {
                            z.re
                        },
                        scale: terminals
                            .map_or(0., |(a, b)| a.data[i].re.abs().max(b.data[i].re.abs())),
                    })
                    .collect())
            },
            publish,
        )
    }

    fn set_plot(&mut self, args: &str) -> Result<()> {
        let name = args.to_ascii_lowercase();
        if !self.plots.contains_key(&name) {
            return Err(format!("unknown plot {name}").into());
        }
        self.sweeps.clear();
        self.current = name;
        Ok(())
    }

    fn set_scale(&mut self, args: &str) -> Result<()> {
        let name = args.to_ascii_lowercase();
        let v = self.lookup(&name)?;
        if v.complex {
            return Err("expected real scale".into());
        }
        let p = self.plots.get_mut(&self.current).unwrap();
        if p.source.is_some() && p.plot_name.is_none() && !p.scale.bias {
            return Err("setscale requires a user plot or operating point".into());
        }
        if p.scale.bias && v.data.len() != 1 {
            return Err("expected scalar OP scale".into());
        }
        self.budget.reserve(0, v.data.len(), 0)?;
        p.samples += v.data.len();
        p.scale = Rc::new(Scale {
            name: name.clone(),
            axis: v.data.iter().map(|z| z.re).collect(),
            bias: p.scale.bias,
            ..Default::default()
        });
        for vec in p
            .vars
            .values_mut()
            .filter(|vec| vec.data.len() == v.data.len())
        {
            vec.scale = Some(p.scale.clone());
        }
        if !p.scale.bias {
            p.plot_name.get_or_insert_with(|| "Unknown".into());
            p.source.get_or_insert_with(|| Metadata {
                analysis: RawAnalysis::Dc(raw::Sweep::Voltage, None),
                title: "Control plot".into(),
                axes: 1,
                outer_source: None,
                coordinates: Default::default(),
            });
            p.saved = p.vars.keys().filter(|k| **k != name).cloned().collect();
        }
        Ok(())
    }

    fn set_metadata(&mut self, args: &str) -> Result<()> {
        let (key, val) = args.split_once('=').ok_or("expected setcs name=value")?;
        let val = val.trim().trim_matches('"');
        if val.is_empty() || val.contains(char::is_control) {
            return Err("invalid plot metadata".into());
        }
        let p = self.plots.get_mut(&self.current).unwrap();
        match key.trim().to_ascii_lowercase().as_str() {
            "curplotname" if p.plot_name.is_some() => p.plot_name = Some(val.into()),
            "curplottitle" => {
                p.source
                    .as_mut()
                    .ok_or("setscale before setting plot title")?
                    .title = val.into()
            }
            _ => return Err(format!("unsupported setcs {key}").into()),
        }
        Ok(())
    }

    fn set_type(&mut self, args: &str) -> Result<()> {
        let (kind, name) = cards::split(args);
        if !kind.bytes().all(|c| c.is_ascii_alphanumeric()) {
            return Err("invalid vector type".into());
        }
        let name = name.to_ascii_lowercase();
        self.lookup(&name)?;
        self.plots
            .get_mut(&self.current)
            .unwrap()
            .types
            .insert(name, kind.to_ascii_lowercase());
        Ok(())
    }

    fn write_plot(
        &mut self,
        args: &str,
        plan: &mut BatchPlan,
        plots: &mut Vec<Plot>,
        destinations: &mut BTreeSet<PathBuf>,
    ) -> Result<()> {
        let Some((_, file)) = plan
            .options
            .output
            .iter()
            .find(|(kind, _)| *kind == FileKind::Raw)
        else {
            return self.output("write", args, plan, plots, destinations);
        };
        let p = self.plots.get_mut(&self.current).unwrap();
        let Some(src) = p.source.as_ref().filter(|_| !args.is_empty()) else {
            return self.output("write", args, plan, plots, destinations);
        };
        if p.solved() {
            // The run's first output can be a CSV or another non-RAW file.
            p.output = plots
                .iter()
                .enumerate()
                .skip(p.output)
                .find(|(_, plot)| plot.kind == FileKind::Raw && plot.file == *file)
                .map(|(i, _)| i)
                .ok_or("missing RAW output for analysis")?;
        } else {
            // A user plot has no implicit output. Reserve a fresh slot for
            // write_raw to fill without replacing a previous analysis.
            p.output = plots.len();
            plots.push(Plot {
                file: file.clone(),
                append: p.output > 0,
                ..Plot::empty_raw(src.analysis)
            });
        }
        let index = p.output;
        let append = plots[index].append;
        self.output("write", args, plan, plots, destinations)?;
        plots[index].append = append;
        Ok(())
    }

    fn check_output_expressions(&self, body: &str) -> Result<()> {
        if body.is_empty() || body.eq_ignore_ascii_case("all") {
            return Ok(());
        }
        if crate::deck::probe::list(body).any(str::is_empty) {
            return Err("expected vector list".into());
        }
        // Check computed values before the text formatter stages any
        // bytes. Simple lists of stored names need no extra evaluation.
        if body.contains(['/', '%', '*', '^', '+', '-', '(']) {
            for (_, v) in self.list(body)? {
                check_finite(&v)?;
            }
        }
        Ok(())
    }

    fn command(
        &mut self,
        origin: &SourceLine,
        cmd: &str,
        args: &str,
        plan: &mut BatchPlan,
        report: &mut Report,
        plots: &mut Vec<Plot>,
    ) -> Result<()> {
        match cmd.to_ascii_lowercase().as_str() {
            "reset" => {
                self.reset();
                // Build every analysis between resets from the same draw.
                // DeckPlan uses this key for the grid and for each point.
                plan.flags
                    .insert("--param-seed".into(), self.resets.to_string());
            }
            "save" => self.saves.save_command(args, origin)?,
            "set" => self.set(origin, args)?,
            "option" | "options" => self.option(origin, args)?,
            "unset" => {
                for key in args.split_whitespace() {
                    match key.to_ascii_lowercase().as_str() {
                        "units" => self.units = Units::default_for(plan.options.batch),
                        "filetype" => self.ascii = false,
                        "appendwrite" => self.append = false,
                        "sqrnoise" => self.square = false,
                        "wr_vecnames" => self.wr.names = false,
                        "wr_singlescale" => self.wr.single = false,
                        "numdgt" => self.wr.precision = raw::Wrdata::default().precision,
                        "temp" => self.temp = None,
                        other => {
                            self.strings.remove(other);
                        }
                    }
                }
            }
            "setplot" if args.eq_ignore_ascii_case("new") => self.set(origin, "curplot=new")?,
            "setplot" => self.set_plot(args)?,
            "setscale" => {
                let current = self.current.clone();
                let result = self.sweep_plots(&current).into_iter().try_for_each(|plot| {
                    self.current = plot;
                    self.set_scale(args)
                });
                self.current = current;
                result?;
            }
            "setcs" => self.set_metadata(args)?,
            "settype" => self.set_type(args)?,
            // Unit abbreviations affect interactive display only.
            "deftype" if args.split_whitespace().count() != 3 => {
                return Err("expected deftype class type unit".into())
            }
            "unlet" => {
                if args.is_empty() {
                    return Err("unlet requires a vector name".into());
                }
                let names = args.to_ascii_lowercase();
                for plot in self.sweep_plots(&self.current) {
                    let p = self.plots.get_mut(&plot).unwrap();
                    for key in names.split_whitespace() {
                        p.vars.remove(key);
                        p.let_names.remove(key);
                        p.saved.retain(|name| !name.eq_ignore_ascii_case(key));
                    }
                }
            }
            "destroy" => {
                let target = if args.is_empty() {
                    self.current.clone()
                } else {
                    args.to_ascii_lowercase()
                };
                // A bare destroy can also target the permanent plot.
                if target == "const" {
                    return Ok(());
                }
                if target == "all" {
                    self.plot_suffix = 1;
                    self.sweeps.clear();
                    self.plot_order.truncate(1);
                    self.plots.retain(|name, plot| {
                        if name == "const" {
                            return true;
                        }
                        self.budget.samples -= plot.samples;
                        false
                    });
                } else {
                    let targets = if args.is_empty() {
                        self.sweep_plots(&target)
                    } else {
                        vec![target]
                    };
                    for target in targets {
                        let plot = self
                            .plots
                            .remove(&target)
                            .ok_or_else(|| format!("unknown plot {target}"))?;
                        self.budget.samples -= plot.samples;
                    }
                    self.plot_order.retain(|name| self.plots.contains_key(name));
                }
                if !self.plots.contains_key(&self.current) {
                    let next = self.plot_order.last().map_or("const", String::as_str);
                    next.clone_into(&mut self.current);
                }
            }
            "meas" | "measure" => {
                self.measure(args, report, self.group_start, &mut plan.failure)?
            }
            "wrdata" | "write" => {
                let mut destinations = BTreeSet::new();
                let current = self.current.clone();
                let result = self.sweep_plots(&current).into_iter().try_for_each(|name| {
                    self.current = name;
                    let args = self.expand_argument(args, &mut plan.failure)?;
                    if cmd.eq_ignore_ascii_case("write") {
                        // RAW vectors are resolved against the completed plot.
                        // Keep syntax and destination errors in their own phases.
                        self.write_plot(&args, plan, plots, &mut destinations)
                            .inspect_err(|err| {
                                if err.is::<expr::UnknownVector>() {
                                    plan.failure = Exit::Exec;
                                }
                            })
                    } else {
                        self.check_output_expressions(cards::file_arg(&args)?.1)?;
                        self.output("wrdata", &args, plan, plots, &mut destinations)
                    }
                });
                self.current = current;
                result?;
            }
            _ => {}
        }
        Ok(())
    }
}

// eval strips outer braces and quotes. Check pairing before that step.
fn check_delimiters(text: &str) -> Result<()> {
    if text.contains(['{', '}', '"', '\'']) {
        crate::front::tokens(text)?;
    }
    Ok(())
}

#[derive(Debug)]
struct NonFinite;
impl std::fmt::Display for NonFinite {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("non-finite control expression")
    }
}
impl std::error::Error for NonFinite {}

fn check_finite(value: &Vector) -> Result<()> {
    if value.data.iter().any(|z| {
        let open = value.open_resistance && z.re == f64::INFINITY && z.im == 0.;
        !open && (!z.re.is_finite() || !z.im.is_finite())
    }) {
        return Err(NonFinite.into());
    }
    Ok(())
}

pub(crate) fn select_control(cards: &mut Cards) -> Result<()> {
    let skipped = flow::Flow::select(&mut cards.control)?;
    if !skipped.is_empty() {
        cards
            .lines
            .retain(|line| !site(line).is_some_and(|s| skipped.contains(&s)));
        cards
            .spectre_batch
            .retain(|a| !skipped.contains(&(a.origin.file.clone(), a.origin.line)));
    }
    Ok(())
}

pub(super) fn execute(
    plan: &mut BatchPlan,
    lines: &[SpiceLine],
    report: &mut Report,
    plots: &mut Vec<Plot>,
) -> Result<()> {
    let program = std::mem::take(&mut plan.cards.control.program);
    let mut budget = Budget::default();
    let mut raw_budget = Budget::default();
    let mut ticks = 0;
    let scoped = plan.cases.len() > 1 && !plan.cards.control.alter_starts.is_empty();
    let sets = plan.cards.sets.clone();
    // Reuse compiled scripts, but run a returning .if arm at its position
    // in the grid, after the intervening program or implicit deck analysis.
    let grouped = !scoped && plan.cases.len() > 1;
    if (grouped || plan.schedule.ends.len() > 1) && plan.schedule.points.is_empty() {
        return Err("empty conditional control schedule".into());
    }
    let count = if grouped {
        plan.schedule.points.len()
    } else {
        plan.cases.len()
    };
    let mut next = 0;
    while next < count {
        if next > 0 {
            plan.cards.sets.clone_from(&sets);
            // An unscripted arm bypasses State::configure, so it cannot
            // replace the previous program's device or model edits itself.
            plan.cards.device_edits.clear();
            plan.cards.model_edits.clear();
            plan.flags.clone_from(&plan.options.overrides);
        }
        let (ordinal, active) = if grouped {
            let (group, span) = plan.schedule.select_span(&mut next);
            (group, Some(span))
        } else {
            next += 1;
            (next - 1, None)
        };
        plan.cards.alter_case = scoped.then_some(ordinal);
        // With no local block, inherit the base program or its deck analyses.
        let index = if scoped && !plan.cards.control.local_blocks.contains(&ordinal) {
            0
        } else {
            ordinal
        };
        let script = &program[plan.cases[index].program.clone()];
        let mut vm = State::new(plan.options.batch, script);
        vm.budget = budget;
        vm.raw_budget = raw_budget;
        let flow = flow::Flow::compile(script)?;
        let mut session = Session {
            active: active.as_ref(),
            implicit_at: plan.cases[index]
                .dispatch
                .is_empty()
                .then_some(flow.setup_end),
            plan,
            lines,
            report,
            plots,
            index,
        };
        if session.plan.options.validate {
            session.validate(script, &mut vm)?;
        } else {
            session.run(script, &mut vm, flow, &mut ticks)?;
        }
        session.finish(&mut vm)?;
        // Cases are independent programs but share the batch allocation limits.
        budget = vm.budget;
        raw_budget = vm.raw_budget;
    }
    Ok(())
}

struct Session<'a> {
    implicit_at: Option<usize>,
    active: Option<&'a std::ops::Range<usize>>,
    plan: &'a mut BatchPlan,
    lines: &'a [SpiceLine],
    report: &'a mut Report,
    plots: &'a mut Vec<Plot>,
    index: usize,
}

impl Plot {
    fn empty_raw(analysis: RawAnalysis) -> Self {
        Self {
            file: PathBuf::new(),
            kind: FileKind::Raw,
            append: false,
            control_case: None,
            title: String::new(),
            analysis,
            dc_label: None,
            encoding: Encoding::Binary,
            labels: vec![],
            nodes: vec![],
            bias: None,
            values: vec![],
            coordinates: Default::default(),
            samples: vec![],
            data: None,
            custom: None,
        }
    }
}

impl Session<'_> {
    fn fourier(&mut self, vm: &mut State, args: &str, step: usize) -> Result<()> {
        let current = vm.current.clone();
        let selected = vm.sweep_plots(&current);
        vm.begin_step();
        for name in selected {
            // Measurements and let bindings can differ at each sweep point.
            vm.current = name;
            let expanded = vm.expand(args)?;
            let source = &vm.plots[&vm.current];
            let meta = source
                .source
                .as_ref()
                .filter(|s| s.analysis == RawAnalysis::Tran)
                .ok_or("fourier requires a current transient plot")?;
            let mut run = Run {
                analysis: "four",
                coordinates: meta.coordinates.clone(),
                ..Run::default()
            };
            let output = self.plots.len();
            let empty = || Plot {
                title: meta.title.clone(),
                coordinates: meta.coordinates.clone(),
                ..Plot::empty_raw(RawAnalysis::Four)
            };
            let mut plot = empty();
            source.record_fourier(&expanded, &mut run, &mut plot, &mut self.plan.failure)?;
            let point = source.point;
            let mut data = Data {
                point,
                run: self.report.runs.len(),
                output,
                samples: plot.samples.len(),
                params: source.params.clone(),
                saved: plot.labels.clone(),
                source: Some(Metadata {
                    analysis: RawAnalysis::Four,
                    axes: 1,
                    ..meta.clone()
                }),
                ..Data::default()
            };
            vm.budget.reserve(1, data.samples + data.params.len(), 0)?;
            data.store_vectors(&plot, 1, false, false);
            data.setup_axes(&plot, 1, "frequency".into());
            for dest in &self.plan.steps[step].writes {
                if !dest.request.all() {
                    return Err("four requires the complete result".into());
                }
                vm.raw_budget.reserve(1, data.samples, 0)?;
                let mut plot = Plot {
                    labels: plot.labels.clone(),
                    samples: plot.samples.clone(),
                    ..empty()
                };
                plot.file.clone_from(&dest.request.file);
                plot.kind = dest.kind;
                plot.append = dest.request.append || output > 0;
                plot.encoding = if vm.ascii || matches!(dest.request.format, Format::Raw(true)) {
                    Encoding::Ascii
                } else {
                    Encoding::Binary
                };
                self.plots.push(plot);
            }
            let key = vm.insert_plot("four", data);
            vm.sweeps.last_mut().unwrap().push((point, key));
            self.report.runs.push(run);
        }
        vm.current = current;
        Ok(())
    }

    fn step(
        &mut self,
        index: usize,
        vm: &mut State,
        active: Option<&std::ops::Range<usize>>,
    ) -> Result<()> {
        match self.plan.execute_step(
            StepRun { index, active },
            self.lines,
            self.report,
            self.plots,
            Some(vm),
        ) {
            Err(e) if self.plan.failure == Exit::Input => Err(vm.edits.input_error(e).into()),
            result => result,
        }
    }

    fn dispatch(&mut self, range: std::ops::Range<usize>, vm: &mut State) -> Result<()> {
        if self.plan.cases.len() != 1 || self.plan.schedule.ends.len() <= 1 {
            for i in range {
                self.step(i, vm, self.active)?;
            }
            return Ok(());
        }
        // A shared command can dispatch different cards at each point.
        // Solve in grid order and collect the corresponding plots together.
        // Number repeated cards from the end so the last of each kind
        // matches across arms, even when one has more cards than another.
        let mut groups = BTreeMap::<_, Vec<_>>::new();
        let mut counts = BTreeMap::new();
        for i in range.rev() {
            let group = self.plan.step_group(i);
            let kind = self.plan.steps[i].analysis.name();
            let count = counts.entry((group, kind)).or_insert(0usize);
            groups.entry(group).or_default().push((i, (kind, *count)));
            *count += 1;
        }
        let mut slots = BTreeMap::new();
        // All arms of one shared run start at the command's suffix. A
        // repeated analysis in one arm must not renumber other kinds
        // in another arm. Carry the highest suffix into the next command.
        let initial_suffix = vm.plot_suffix;
        let mut suffixes = BTreeMap::new();
        let mut next = 0;
        while next < self.plan.schedule.points.len() {
            let (group, span) = self.plan.schedule.select_span(&mut next);
            let Some(steps) = groups.get(&group) else {
                continue;
            };
            let start = vm.sweeps.len();
            for &(i, (kind, _)) in steps.iter().rev() {
                let suffix = suffixes.entry(kind).or_insert(initial_suffix);
                vm.plot_suffix = *suffix;
                self.step(i, vm, Some(&span))?;
                *suffix = vm.plot_suffix;
            }
            if vm.sweeps.len().checked_sub(start) != Some(steps.len()) {
                return Err("conditional analysis sweep count does not match step count".into());
            }
            // Walk both lists from the end of the arm, keeping the points
            // within each sweep in grid order.
            let sweeps = vm.sweeps.drain(start..).rev();
            for (distance, (&(_, key), plots)) in steps.iter().zip(sweeps).enumerate() {
                let (nearest, sweep) = slots.entry(key).or_insert_with(|| (distance, Vec::new()));
                *nearest = (*nearest).min(distance);
                sweep.extend(plots);
            }
        }
        vm.plot_suffix = suffixes.into_values().max().unwrap_or(initial_suffix);
        // Order by the minimum distance from an arm's end. The stable sort
        // retains (kind, reverse occurrence) order from the map for ties.
        let mut slots: Vec<_> = slots.into_values().collect();
        slots.sort_by_key(|(distance, _)| std::cmp::Reverse(*distance));
        vm.sweeps.extend(slots.into_iter().map(|(_, plots)| plots));
        Ok(())
    }

    fn implicit(&mut self, vm: &mut State) -> Result<()> {
        self.implicit_at = None;
        let case = &self.plan.cases[self.index];
        let range = case.implicit.clone();
        // Unscripted points use their own deck outputs. Implicit .alter
        // cases still share the VM's batch RAW file with scripted cases.
        if self.plan.cards.alter_case.is_none() && case.program.is_empty() {
            for index in range {
                self.plan.execute_step(
                    StepRun {
                        index,
                        active: self.active,
                    },
                    self.lines,
                    self.report,
                    self.plots,
                    None,
                )?;
            }
            return Ok(());
        }
        self.dispatch(range, vm)
    }

    fn finish(&mut self, vm: &mut State) -> Result<()> {
        if self.implicit_at.is_some() {
            self.implicit(vm)?;
        }
        if vm.needs_assertions() {
            // Dispatch only deck transients. An explicit tran or run that
            // already checked the limits must not cause another solve.
            let mut seen = BTreeSet::new();
            for i in self.plan.cases[self.index].implicit.clone() {
                let step = &self.plan.steps[i];
                if step.analysis == Analysis::Tran
                    && !self
                        .lines
                        .get(step.index)
                        .and_then(site)
                        .is_some_and(|s| self.plan.cases[self.index].dispatch.contains_key(&s))
                    && seen.insert(step.index)
                {
                    self.step(i, vm, self.active)?;
                }
            }
            if vm.needs_assertions() {
                return Err(".assert or .biaschk requires .tran in the active case".into());
            }
        }
        Ok(())
    }

    // Follow the batch dispatch table without creating plots, solving the
    // circuit or opening output files. Only apply edits known before a solve.
    fn validate(&mut self, program: &[(SourceLine, String)], vm: &mut State) -> Result<()> {
        let mut active = 0..0;
        let mut dynamic_plot = false;
        let mut saw_tran = false;
        for (pc, (origin, text)) in program.iter().enumerate() {
            if self.implicit_at == Some(pc) {
                self.implicit(vm)?;
                active = self.plan.cases[self.index].implicit.clone();
            }
            let (cmd, args) = cards::split(text);
            if let Some(range) = self.plan.cases[self.index]
                .dispatch
                .get(&(origin.file.clone(), origin.line))
                .cloned()
            {
                // Like State::store, validate Fourier readouts without
                // changing the current plot for a subsequent measurement.
                let mut selects_plot = false;
                for i in range.clone() {
                    self.step(i, vm, self.active)?;
                    selects_plot |= self.plan.steps[i].analysis != Analysis::Four;
                    saw_tran |= self.plan.steps[i].analysis == Analysis::Tran;
                }
                if selects_plot {
                    active = range;
                    dynamic_plot = false;
                }
                continue;
            }
            let cmd = cmd.to_ascii_lowercase();
            let error = |why: &str| format!("{origin}: .control {text}: {why}");
            match cmd.as_str() {
                "quit" => break,
                "foreach" if cards::split(args).1.is_empty() => {
                    return Err(error("foreach requires values").into());
                }
                "setplot" | "destroy" => dynamic_plot = true,
                "meas" | "measure" if !dynamic_plot => {
                    let target = cards::split(args).0;
                    let group = active
                        .clone()
                        .map(|i| (i, self.plan.steps[i].analysis.name(), i));
                    if !target.contains('$')
                        && !(saw_tran && target.eq_ignore_ascii_case("tran"))
                        && measurement_plot(target, group).is_none()
                    {
                        return Err(error("meas must follow run or a matching analysis").into());
                    }
                }
                "save" if !args.contains('$') => vm.saves.save_command(args, origin)?,
                "reset" => vm.reset(),
                "option" | "options" if !args.contains('$') => vm.option(origin, args)?,
                "alter" | "alterparam" | "altermod" => {
                    let (_, _, rhs) = alter_args(args).map_err(|e| error(&e.to_string()))?;
                    if !args.contains('$') && crate::expr::scalar(rhs.trim()).is_ok() {
                        vm.alter(origin, &cmd, args)
                            .map_err(|e| error(&e.to_string()))?;
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }

    fn run(
        &mut self,
        program: &[(SourceLine, String)],
        vm: &mut State,
        mut flow: flow::Flow,
        ticks: &mut usize,
    ) -> Result<()> {
        let mut pc = 0;
        while let Some((origin, text)) = program.get(pc) {
            if self.implicit_at == Some(pc) {
                self.implicit(vm)?;
            }
            *ticks += 1;
            self.plan.failure = Exit::Input;
            crate::limits::points("control commands", *ticks)
                .map_err(|e| format!("{origin}: {e}"))?;
            let (cmd, args) = cards::split(text);
            if ["if", "while", "dowhile"]
                .iter()
                .any(|c| cmd.eq_ignore_ascii_case(c))
            {
                check_delimiters(args).map_err(|e| format!("{origin}: {text}: {e}"))?;
            }
            if let Some(next) = flow
                .next(pc, program, vm)
                .map_err(|e| format!("{origin}: {text}: {e}"))?
            {
                pc = next;
                continue;
            }
            pc += 1;
            if cmd.eq_ignore_ascii_case("quit") {
                break;
            }
            let mut execute = || -> Result<()> {
                if cmd.eq_ignore_ascii_case("let") {
                    return vm.let_binding(args);
                }
                if cmd.eq_ignore_ascii_case("print") || cmd.eq_ignore_ascii_case("echo") {
                    return vm.display(cmd.eq_ignore_ascii_case("echo"), args, self.plan);
                }
                let site = (origin.file.clone(), origin.line);
                let dispatch = self.plan.cases[self.index].dispatch.get(&site).cloned();
                if let Some(range) = &dispatch {
                    if cmd.eq_ignore_ascii_case("fourier") || cmd.eq_ignore_ascii_case("four") {
                        return self.fourier(vm, args, range.start);
                    }
                }
                let command = cmd.to_ascii_lowercase();
                if matches!(command.as_str(), "alter" | "alterparam" | "altermod") {
                    return vm.alter(origin, &command, args);
                }
                let expanded;
                let args = match command.as_str() {
                    // These commands select their plots before expanding operands.
                    "meas" | "measure" | "wrdata" | "write" => args,
                    _ => {
                        expanded = if matches!(command.as_str(), "set" | "option" | "options") {
                            vm.shared_expansion(&command, args)?
                        } else {
                            vm.expand(args)?
                        };
                        &expanded
                    }
                };
                if let Some(range) = dispatch {
                    // Keep the deck points of earlier sweeps together for
                    // meas dc after op. Explicit plot selection still isolates a point.
                    vm.group_start = self.report.runs.len();
                    return self.dispatch(range, vm);
                }
                vm.command(origin, cmd, args, self.plan, self.report, self.plots)
            };
            execute().map_err(|e| format!("{origin}: .control {text}: {e}"))?;
        }
        Ok(())
    }
}

#[test]
fn issue_1399_shared_run_orders_sweep_slots_independently_of_grid_order() -> Result<()> {
    crate::command_tests::isolated(&[], || {
        let path = Path::new("conditional.sp");
        let ac = ".ac lin 2 100 200";
        let tran = ".tran 1n 2n";
        let tran_ac = ".tran 1n 1n\n.ac lin 2 300 400";
        let twice = ".tran 1n 1n\n.tran 2n 4n";
        // Plot names follow solve order. Inspect the slots directly because
        // looking up a sweep by its last plot can mask a misplaced slot.
        for (grid, short, long, first_slot, last_slot) in [
            ("0 1", ac, tran_ac, "tran1", ["ac1", "ac2"]),
            ("1 0", ac, tran_ac, "tran1", ["ac1", "ac2"]),
            ("0 1", tran, twice, "tran2", ["tran1", "tran3"]),
            ("1 0", tran, twice, "tran1", ["tran2", "tran3"]),
            // Both kinds end an arm. Their minimum distances tie at zero.
            ("0 1", tran, tran_ac, "ac1", ["tran1", "tran2"]),
            ("1 0", tran, tran_ac, "ac1", ["tran1", "tran2"]),
        ] {
            fs::write(
                path,
                format!(
                    "unequal arms
V1 a 0 dc 1 ac 2
R1 a 0 1k
.param k=0
.step param k list {grid}
.if k
{long}
.else
{short}
.endif
.control
run
.endc
.end"
                ),
            )?;
            let mut plan = BatchPlan::build(batch_cards(path)?, &Options::default())?;
            let lines = std::mem::take(&mut plan.cards.lines);
            let range = plan.cases[0].dispatch.values().next().unwrap().clone();
            let mut vm = State::new(false, &plan.cards.control.program);
            Session {
                implicit_at: None,
                active: None,
                plan: &mut plan,
                lines: &lines,
                report: &mut Report::new("batch"),
                plots: &mut vec![],
                index: 0,
            }
            .dispatch(range, &mut vm)?;
            let names: Vec<Vec<_>> = vm
                .sweeps
                .iter()
                .map(|group| group.iter().map(|(_, name)| name.as_str()).collect())
                .collect();
            assert_eq!(
                names,
                [vec![first_slot], last_slot.to_vec()],
                "{grid} {short} {long}"
            );
        }
        Ok(())
    })
}
