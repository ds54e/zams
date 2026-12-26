//! Sequential .control execution. Keep solved plots independent of the
//! currently elaborated circuit and stage all files until the program exits.
mod expr;
mod flow;
mod output;
use super::*;
use crate::measure::MeasOutcome;
use expr::Vector;
pub(crate) use expr::{check_expression, check_vector_list};
pub(crate) use flow::alter_args;
pub(super) use output::RawSchema;
use std::rc::Rc;
use zams_solve::SourceLine;

#[derive(Default)]
pub(super) struct Text {
    pub bytes: Vec<u8>,
    pub append: bool,
}

#[derive(Default, PartialEq)]
struct Scale {
    bias: bool,
    name: String,
    axis: Vec<f64>,
    outer: Vec<f64>,
}

#[derive(Default)]
struct Data {
    run: usize,
    output: usize,
    vars: BTreeMap<String, Vector>,
    // Key by the whole command body. Repeated names can request different
    // thresholds or windows, even on the same plot.
    tran_measures: BTreeMap<String, MeasOutcome>,
    unresolved: BTreeSet<String>,
    scale: Rc<Scale>,
    params: BTreeMap<String, f64>,
    saved: Vec<String>,
    restricted_saves: bool,
    types: BTreeMap<String, String>,
    plot_name: Option<String>,
    source: Option<Metadata>,
}

#[derive(Clone)]
struct Metadata {
    analysis: RawAnalysis,
    title: String,
    coordinates: BTreeMap<String, f64>,
    axes: usize,
}

// Include implicit batch outputs and accumulated writes, even after destroy.
// The plot limit bounds per-run metadata for loops of very small analyses.
#[derive(Default)]
struct Budget {
    plots: usize,
    samples: usize,
    bytes: usize,
}
impl Budget {
    fn reserve(&mut self, plots: usize, samples: usize, bytes: usize) -> Result<()> {
        self.plots += plots;
        self.samples = self.samples.saturating_add(samples);
        self.bytes = self.bytes.saturating_add(bytes);
        if self.plots > 4096 || self.samples > 8_000_000 || self.bytes > 128 * 1024 * 1024 {
            return Err("control plot, sample or output limit exceeded".into());
        }
        Ok(())
    }
}

// "set" evaluates a control expression immediately. An option can reference
// deck parameters that only become available when the analysis is built.
enum Temperature {
    Set(f64),
    Option(SpiceLine),
}

pub(super) struct State {
    budget: Budget,
    // Bound staged RAW copies separately from the live vectors that
    // generated them. Both remain bounded across destroy and appendwrite.
    raw_budget: Budget,
    resets: u64,
    group_start: usize,
    // One group per analysis invocation, in deck point order.
    sweeps: Vec<Vec<String>>,
    edits: flow::Edits,
    strings: BTreeMap<String, String>,
    plots: BTreeMap<String, Data>,
    current: String,
    counts: BTreeMap<String, usize>,
    pub radians: bool,
    pub workers: usize,
    square: bool,
    temp: Option<Temperature>,
    pub(super) ascii: bool,
    append: bool,
    wr: raw::Wrdata,
    devices: BTreeSet<String>,
    tran_commands: BTreeSet<String>,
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
            "tran" => "time",
            "dc" if crate::analysis::temperature_axis(deck) => "temp-sweep",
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
        });
    }

    fn integrated_noise(&self) -> Self {
        Self {
            tran_measures: BTreeMap::new(),
            unresolved: BTreeSet::new(),
            restricted_saves: false,
            run: self.run,
            output: self.output,
            params: self.params.clone(),
            types: BTreeMap::new(),
            plot_name: None,
            saved: vec!["onoise_total".into(), "inoise_total".into()],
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
        for (_, text) in program {
            let (cmd, args) = cards::split(text);
            let cmd = cmd.to_ascii_lowercase();
            if matches!(cmd.as_str(), "meas" | "measure") {
                let (analysis, body) = cards::split(args);
                if analysis.eq_ignore_ascii_case("tran") {
                    tran_commands.insert(body.to_owned());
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
            current: "const".into(),
            counts: Default::default(),
            radians: batch,
            workers: 1,
            square: false,
            temp: None,
            ascii: false,
            append: false,
            wr: Default::default(),
            devices,
            tran_commands,
        }
    }

    pub(super) fn prepare_tran(
        &mut self,
        deck: &mut LoadedDeck,
        c: &Circuit,
    ) -> Result<Vec<String>> {
        let mut pending = Vec::new();
        for body in &self.tran_commands {
            // Only native probes that bind on this circuit can be measured
            // live. A later command may instead use a let vector, a different
            // plot, or a scalar that does not exist until after the solve.
            let Ok(body) = self.expand(body) else {
                continue;
            };
            let Ok(mut spec) = measure::Measure::parse(
                &format!("tran {body}"),
                str::to_ascii_lowercase,
                str::to_ascii_lowercase,
                |s| {
                    crate::front::measurement_value(
                        s,
                        &deck.parameters,
                        None,
                        crate::expr::measurement_scalar,
                    )
                },
            ) else {
                continue;
            };
            if spec.signals().iter().all(Option::is_none)
                || spec.bind_names(deck).is_err()
                || spec.start(c).is_err()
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

    pub(super) fn reserve_plots(&mut self, plots: &[Plot], deck: &LoadedDeck) -> Result<()> {
        // Bound the entire print grid before the first timestep.
        let mut samples = deck.parameters.len();
        if plots.iter().any(|plot| plot.analysis == RawAnalysis::Tran) {
            let (dt, stop) = deck.tran.ok_or("missing .tran")?;
            let rows = ((stop - deck.tran_start) / dt).ceil() as usize;
            let width = plots.iter().map(|plot| plot.labels.len() + 1).sum();
            samples = samples.saturating_add(rows.saturating_add(1).saturating_mul(width));
        }
        self.budget.reserve(plots.len(), samples, 0)
    }
    pub(super) fn account_samples(&mut self, plots: &[Plot]) -> Result<()> {
        for plot in plots {
            if plot.analysis != RawAnalysis::Tran {
                self.budget.reserve(0, plot.samples.len(), 0)?;
            }
        }
        Ok(())
    }
    pub(super) fn configure(&self, cards: &mut Cards) -> Result<()> {
        self.edits.apply(cards)?;
        for line in &mut cards.lines {
            if line.text.contains('$')
                && matches!(Directive::line(&line.text), Directive::Execute(_))
            {
                line.text = self.expand(&line.text)?;
            }
        }
        match &self.temp {
            Some(Temperature::Set(temp)) => crate::deck::apply_overrides(
                cards,
                &BTreeMap::from([("--temp".into(), temp.to_string())]),
            )?,
            Some(Temperature::Option(line)) => cards.insert_base(line.clone()),
            None => (),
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
            if kind == Analysis::Tran {
                // The program-wide scan includes references from other plots.
                // Explicit saves in selected still go through strict binding.
                for label in &self.devices {
                    let probe = raw::Observable::parse(label)?;
                    if crate::analysis::op::check_mos_current(deck, c, &probe).is_ok() {
                        vectors.push(label.clone());
                    }
                }
            } else if matches!(kind, Analysis::Op | Analysis::Dc) {
                vectors.extend(self.devices.iter().cloned());
            }
            vectors.sort();
            vectors.dedup();
        }
        let dest = Destination {
            kind: FileKind::Raw,
            append: false,
            request: Request {
                file: PathBuf::new(),
                format: Format::Raw(false),
                vectors,
                target: Target::Analysis,
            },
        };
        Plot::new(&dest, kind, deck, c, run, 0)
    }
    pub(super) fn begin_step(&mut self) {
        self.sweeps.push(Vec::new());
    }

    fn sweep_plots(&self, selected: &str) -> Vec<String> {
        self.sweeps
            .iter()
            .rev()
            .find(|group| group.last().is_some_and(|name| name == selected))
            .map(|group| {
                group
                    .iter()
                    .filter(|name| self.plots.contains_key(*name))
                    .cloned()
                    .collect()
            })
            .unwrap_or_else(|| vec![selected.to_owned()])
    }

    pub(super) fn store<'a>(
        &mut self,
        plot: Plot,
        deck: &LoadedDeck,
        run: &Run,
        (index, output): (usize, usize),
        selected: Vec<String>,
        pending: impl Iterator<Item = (String, &'a measure::Reading<'a>)>,
    ) {
        let kind = run.analysis;
        let count = self.counts.entry(kind.into()).or_default();
        *count += 1;
        let mut name = format!("{kind}{count}");
        let mut data = Data {
            restricted_saves: deck.saves.requested() && !deck.saves.has_wildcards(),
            run: index,
            output,
            tran_measures: pending
                .map(|(body, reading)| {
                    let outcome = match reading.finish() {
                        Ok((_, x)) => MeasOutcome::Resolved(x),
                        Err(e) => MeasOutcome::Unresolved(e.to_string()),
                    };
                    (body, outcome)
                })
                .collect(),
            ..Default::default()
        };
        let axes = plot.axes().len();
        let noise = kind == "noise";
        let scale = Data::scale_name(&plot, deck, kind);
        data.store_vectors(&plot, axes, noise, self.square);
        data.setup_axes(&plot, axes, scale);
        if noise {
            data.noise_totals(self.square);
        }
        data.store_metadata(plot, axes, deck, run, selected);
        // ngspice makes the integrated noise plot current. Keep the totals
        // accessible from the spectrum as well for direct scalar references.
        if noise && data.scale.axis.len() > 1 {
            *count += 1;
            let totals = data.integrated_noise();
            self.plots.insert(name, data);
            name = format!("noise{count}");
            data = totals;
        }
        self.plots.insert(name.clone(), data);
        // Fourier readouts accompany the transient. Keep them addressable
        // by plot name without changing the default for subsequent commands.
        if kind != "four" {
            self.current.clone_from(&name);
        }
        self.sweeps.last_mut().unwrap().push(name);
    }

    fn let_binding(&mut self, args: &str) -> Result<()> {
        let (name, rhs) = args
            .split_once('=')
            .ok_or("expected let NAME = expression")?;
        let name = self.expand(name)?;
        let key = name.split_once('[').map_or(name.as_str(), |(key, _)| key);
        // A numeric prefix would be read back as a literal.
        let variable = key.trim().rsplit_once('.').map_or(key.trim(), |(_, k)| k);
        if variable.starts_with(|c: char| c.is_ascii_digit()) {
            return Err(format!("invalid let name {name}").into());
        }
        let current = self.current.clone();
        // Qualified assignments and existing const variables have a single
        // destination, including loop counters updated after a stepped run.
        let plots = if key.contains('.')
            || self.plots["const"]
                .vars
                .contains_key(&key.trim().to_ascii_lowercase())
        {
            vec![current.clone()]
        } else {
            self.sweep_plots(&current)
        };
        for plot in plots {
            self.current = plot;
            let rhs = self.expand(rhs)?;
            check_delimiters(&rhs)?;
            let value = self.eval(&rhs)?;
            check_finite(&value)?;
            self.assign(&name, value)?;
        }
        self.current = current;
        Ok(())
    }

    fn assign(&mut self, name: &str, v: Vector) -> Result<()> {
        let name = name.trim().to_ascii_lowercase();
        let (name, index) = match name.split_once('[') {
            Some((name, index)) => {
                let index = index.strip_suffix(']').ok_or("missing ]")?;
                check_delimiters(index)?;
                let i = self.scalar(index)?;
                if i < 0. || i.fract() != 0. {
                    return Err("invalid vector index".into());
                }
                (name, Some(i as usize))
            }
            None => (name.as_str(), None),
        };
        let default = if self.plots["const"].vars.contains_key(name) {
            "const"
        } else {
            &self.current
        };
        let (plot, key) = name.split_once('.').unwrap_or((default, name));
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
        } else {
            p.unresolved.remove(key);
            p.vars.insert(key.into(), v);
        }
        Ok(())
    }
    fn expand(&self, text: &str) -> Result<String> {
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
            let name = tail.strip_prefix('&').unwrap_or(tail);
            let end = name
                .find(|c: char| {
                    !c.is_ascii_alphanumeric()
                        && c != '_'
                        && !(tail.starts_with('&') && ".[]".contains(c))
                })
                .unwrap_or(name.len());
            // ngspice uses {$var} to delimit a substitution inside a name.
            let braced = before.ends_with('{') && name[end..].starts_with('}');
            append(&before[..before.len() - usize::from(braced)])?;
            let key = &name[..end];
            if key.eq_ignore_ascii_case("curplot") {
                append(&self.current)?
            } else if let Some(value) = self
                .strings
                .get(&key.to_ascii_lowercase())
                .filter(|_| !tail.starts_with('&'))
            {
                append(value)?
            } else if key.is_empty() && tail.starts_with('&') {
                return Err("expected vector name after $&".into());
            } else if key.is_empty() {
                append("$")?
            } else {
                append(&self.scalar(key)?.to_string())?
            }
            rest = &name[end + usize::from(braced)..];
        }
        append(rest)?;
        Ok(out)
    }
    fn set(&mut self, args: &str) -> Result<()> {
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
                    self.radians = match value.to_ascii_lowercase().as_str() {
                        "degrees" => false,
                        "radians" => true,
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
                "temp" => self.temp = Some(Temperature::Set(self.scalar(value)?)),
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
                        let count = self.counts.entry("unknown".into()).or_default();
                        *count += 1;
                        name = format!("unknown{count}");
                        self.plots.insert(
                            name.clone(),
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
                    self.budget.reserve(0, 0, k.len() + value.len())?;
                    self.strings.insert(k.to_ascii_lowercase(), value.into());
                }
                _ => {}
            }
        }
        Ok(())
    }
    fn measure(
        &mut self,
        args: &str,
        report: &mut Report,
        group_start: usize,
        failure: &mut Exit,
    ) -> Result<()> {
        let p = &self.plots[&self.current];
        let (target, body) = cards::split(args);
        // Plot selection is a deck error even after an earlier solve.
        *failure = Exit::Input;
        if !p.solved() {
            return Err("meas must follow run or a matching analysis".into());
        }
        let active = report.runs[p.run].analysis;
        // A run can produce several plots. Resolve operands against the
        // latest matching plot in this run and preserve curplot for write.
        let selected = if target.eq_ignore_ascii_case(active) {
            self.current.clone()
        } else {
            let plots = self
                .plots
                .iter()
                .filter(|(name, plot)| {
                    plot.solved()
                        && (**name == self.current
                            || (p.run >= group_start && plot.run >= group_start))
                })
                .map(|(name, plot)| (plot.run, report.runs[plot.run].analysis, name));
            measurement_plot(target, plots)
                .ok_or_else(|| {
                    format!(
                        "meas {target} must follow a matching analysis, active plot is {active}"
                    )
                })?
                .clone()
        };
        *failure = Exit::Exec;
        let saved = self.current.clone();
        for name in self.sweep_plots(&selected) {
            self.current = name;
            let Some((key, x)) = self.measure_current(body, report)? else {
                continue;
            };
            self.assign(&key, Vector::scalar(x))?;
            if self.current == selected && selected != saved {
                self.current.clone_from(&saved);
                self.assign(&key, Vector::scalar(x))?;
            }
        }
        self.current = saved;
        Ok(())
    }

    fn measure_current(
        &mut self,
        body: &str,
        report: &mut Report,
    ) -> Result<Option<(String, f64)>> {
        let p = &self.plots[&self.current];
        let kind = report.runs[p.run].analysis;
        let mode = if matches!(kind, "op" | "noise") {
            "dc"
        } else {
            kind
        };
        let mut spec = measure::Measure::control(&format!("{mode} {body}"), |s| {
            // A PARAM depending on a missing result is itself unresolved.
            // Keep this local to the plot without creating a printable vector.
            if p.unresolved.contains(&s.to_ascii_lowercase()) {
                Ok(f64::NAN)
            } else {
                self.scalar(s)
            }
        })?;
        if self.radians {
            spec.phase_radians()
        }
        let vectors;
        let outcome = if let Some(native) = p.tran_measures.get(body) {
            // Explicit saves still restrict control commands, including
            // those whose readings were collected during the solve.
            if p.restricted_saves {
                for signal in spec.signals().into_iter().flatten() {
                    if let crate::deck::Probe::Voltage(key) = &signal.probe {
                        self.eval(key)?;
                    }
                }
            }
            native
        } else {
            vectors = self.measure_vectors(p, &spec)?;
            &vectors
        };
        let measurements = &mut report.runs[p.run].measurements;
        match outcome {
            MeasOutcome::Resolved(x) => {
                measurements.add(spec.name.clone(), *x);
                Ok(Some((spec.name, *x)))
            }
            MeasOutcome::Unresolved(reason) => {
                report
                    .diagnostics
                    .push(format!("{}: {reason}", self.current));
                let plot = self.plots.get_mut(&self.current).unwrap();
                // Invalidate both the local slot and the fallback binding
                // that assign would have updated on success.
                plot.vars.remove(&spec.name);
                plot.unresolved.insert(spec.name.clone());
                self.plots.get_mut("const").unwrap().vars.remove(&spec.name);
                // Replay with no bound nodes or samples publishes an empty
                // scalar slot. Keep the actual solver or vector diagnostic.
                spec.analysis = "dc".into();
                measurements.record(&measure::replay_dc(&[spec], &[])?);
                Ok(None)
            }
        }
    }

    fn measure_vectors(&self, p: &Data, spec: &measure::Measure) -> Result<MeasOutcome> {
        let result = spec.on_vectors(&p.scale.axis, |key, phase| {
            let v = self.eval(key)?;
            v.check_scale(&p.scale)?;
            Ok(v.data
                .iter()
                .map(|z| {
                    if phase && self.radians {
                        z.re.to_degrees()
                    } else {
                        z.re
                    }
                })
                .collect())
        });
        match result {
            Ok(x) => Ok(MeasOutcome::Resolved(x)),
            Err(e) => {
                let message = e.to_string();
                if message.starts_with(&format!("measurement {} did not resolve", spec.name)) {
                    Ok(MeasOutcome::Unresolved(message))
                } else {
                    Err(e)
                }
            }
        }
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
    ) -> Result<()> {
        let Some((_, file)) = plan
            .options
            .output
            .iter()
            .find(|(kind, _)| *kind == FileKind::Raw)
        else {
            return self.output("write", args, plan, plots);
        };
        let p = self.plots.get_mut(&self.current).unwrap();
        let Some(src) = p.source.as_ref().filter(|_| !args.is_empty()) else {
            return self.output("write", args, plan, plots);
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
                kind: FileKind::Raw,
                append: p.output > 0,
                title: String::new(),
                analysis: src.analysis,
                encoding: Encoding::Binary,
                labels: vec![],
                nodes: vec![],
                bias: None,
                values: vec![],
                coordinates: Default::default(),
                samples: vec![],
                data: None,
                custom: None,
            });
        }
        let index = p.output;
        let append = plots[index].append;
        self.output("write", args, plan, plots)?;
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
            "alter" | "alterparam" | "altermod" => self.alter(&cmd.to_ascii_lowercase(), args)?,
            "reset" => {
                self.edits.reset();
                // Build every analysis between resets from the same draw.
                // DeckPlan uses this key for the grid and for each point.
                self.resets += 1;
                plan.flags
                    .insert("--param-seed".into(), self.resets.to_string());
            }
            "set" => self.set(args)?,
            "option" | "options" => {
                if let Some(temp) = crate::front::operating_temperature(".option", args)? {
                    self.temp = Some(Temperature::Option(SpiceLine {
                        text: format!(".temp {temp}"),
                        source: Some(origin.clone()),
                    }));
                }
            }
            "unset" => {
                for key in args.split_whitespace() {
                    match key.to_ascii_lowercase().as_str() {
                        "filetype" => self.ascii = false,
                        "appendwrite" => self.append = false,
                        "sqrnoise" => self.square = false,
                        "wr_vecnames" => self.wr.names = false,
                        "wr_singlescale" => self.wr.single = false,
                        "temp" => self.temp = None,
                        other => {
                            self.strings.remove(other);
                        }
                    }
                }
            }
            "setplot" if args.eq_ignore_ascii_case("new") => self.set("curplot=new")?,
            "setplot" => self.set_plot(args)?,
            "setscale" => self.set_scale(args)?,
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
                for key in args.split_whitespace() {
                    self.plots
                        .get_mut(&self.current)
                        .unwrap()
                        .vars
                        .remove(&key.to_ascii_lowercase());
                }
            }
            "destroy" => {
                let target = if args.is_empty() {
                    self.current.clone()
                } else {
                    args.to_ascii_lowercase()
                };
                if target == "all" {
                    self.plots.retain(|name, _| name == "const");
                } else if target != "const" && self.plots.remove(&target).is_none() {
                    return Err(format!("unknown plot {target}").into());
                }
                if !self.plots.contains_key(&self.current) {
                    self.current = "const".into()
                }
            }
            "meas" | "measure" => {
                self.measure(args, report, self.group_start, &mut plan.failure)?
            }
            "wrdata" | "write" => {
                let append = self.append;
                let current = self.current.clone();
                for name in self.sweep_plots(&current) {
                    self.current = name;
                    if cmd.eq_ignore_ascii_case("write") {
                        // RAW vectors are resolved against the completed plot.
                        // Keep syntax and destination errors in their own phases.
                        self.write_plot(args, plan, plots).inspect_err(|err| {
                            if err.is::<expr::UnknownVector>() {
                                plan.failure = Exit::Exec;
                            }
                        })?;
                    } else {
                        self.check_output_expressions(cards::file_arg(args)?.1)?;
                        self.output("wrdata", args, plan, plots)?;
                    }
                    self.append = true;
                }
                self.current = current;
                self.append = append;
            }
            "print" => {
                // A comparison inside parentheses is not a redirection.
                let mut depth = 0usize;
                let end = args.find(|ch| {
                    match ch {
                        '(' => depth += 1,
                        ')' => depth = depth.saturating_sub(1),
                        _ => (),
                    }
                    ch == '>' && depth == 0
                });
                let body = args[..end.unwrap_or(args.len())].trim();
                match self.check_output_expressions(body) {
                    // Console-only prints may skip missing probes. Warn once
                    // and still validate every expression that would print.
                    Err(e) if end.is_none() && e.is::<expr::UnknownVector>() => {
                        let items = self.vector_list(body, true)?;
                        for (_, v) in &items {
                            check_finite(v)?;
                        }
                        for (name, _) in items {
                            self.output("print", &name, plan, plots)?;
                        }
                    }
                    result => {
                        result?;
                        self.output("print", args, plan, plots)?;
                    }
                }
            }
            "echo" => self.output("echo", args, plan, plots)?,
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

fn check_finite(value: &Vector) -> Result<()> {
    if value
        .data
        .iter()
        .any(|z| !z.re.is_finite() || !z.im.is_finite())
    {
        return Err("non-finite control expression".into());
    }
    Ok(())
}

pub(crate) fn select_control(cards: &mut Cards) -> Result<()> {
    let skipped = flow::Flow::select(&mut cards.control.program)?;
    if !skipped.is_empty() {
        cards
            .lines
            .retain(|line| !site(line).is_some_and(|s| skipped.contains(&s)));
    }
    Ok(())
}

// Follow the batch dispatch table without creating plots, solving the
// circuit or opening output files. Only apply edits known before a solve.
pub(super) fn validate(
    plan: &mut BatchPlan,
    lines: &[SpiceLine],
    report: &mut Report,
    plots: &mut Vec<Plot>,
) -> Result<()> {
    let program = std::mem::take(&mut plan.cards.control.program);
    let mut vm = State::new(plan.options.batch, &program);
    let mut active = 0..0;
    if plan.dispatch.is_empty() {
        active = 0..plan.steps.len();
        for i in active.clone() {
            plan.execute_step(i, lines, report, plots, Some(&mut vm))?;
        }
    }
    let mut dynamic_plot = false;
    for (origin, text) in &program {
        let (cmd, args) = cards::split(text);
        if let Some(range) = plan
            .dispatch
            .get(&(origin.file.clone(), origin.line))
            .cloned()
        {
            active = range;
            dynamic_plot = false;
            for i in active.clone() {
                plan.execute_step(i, lines, report, plots, Some(&mut vm))?;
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
                    .map(|i| (i, plan.steps[i].analysis.name(), i));
                if !target.contains('$') && measurement_plot(target, group).is_none() {
                    return Err(error("meas must follow run or a matching analysis").into());
                }
            }
            "reset" => vm.edits.reset(),
            "alter" | "alterparam" | "altermod" => {
                let (_, _, rhs) = alter_args(args).map_err(|e| error(&e.to_string()))?;
                if !args.contains('$') && crate::expr::scalar(rhs.trim()).is_ok() {
                    vm.alter(&cmd, args).map_err(|e| error(&e.to_string()))?;
                }
            }
            _ => {}
        }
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
    let mut vm = State::new(plan.options.batch, &program);
    let mut flow = flow::Flow::compile(&program)?;
    if plan.dispatch.is_empty() {
        for i in 0..plan.steps.len() {
            plan.execute_step(i, lines, report, plots, Some(&mut vm))?;
        }
    }
    let mut pc = 0;
    let mut ticks = 0;
    while let Some((origin, text)) = program.get(pc) {
        ticks += 1;
        plan.failure = Exit::Input;
        crate::limits::points("control commands", ticks).map_err(|e| format!("{origin}: {e}"))?;
        let (cmd, args) = cards::split(text);
        if ["if", "while", "dowhile"]
            .iter()
            .any(|c| cmd.eq_ignore_ascii_case(c))
        {
            check_delimiters(args).map_err(|e| format!("{origin}: {text}: {e}"))?;
        }
        if let Some(next) = flow
            .next(pc, &program, &mut vm)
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
            let expanded = vm.expand(args)?;
            let args = expanded.as_str();
            let site = (origin.file.clone(), origin.line);
            if let Some(range) = plan.dispatch.get(&site).cloned() {
                vm.sweeps.clear();
                vm.group_start = report.runs.len();
                for i in range {
                    plan.execute_step(i, lines, report, plots, Some(&mut vm))?;
                }
                return Ok(());
            }
            vm.command(origin, cmd, args, plan, report, plots)
        };
        execute().map_err(|e| format!("{origin}: .control {text}: {e}"))?;
    }
    Ok(())
}
