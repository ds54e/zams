//! Point-major SPICE3 rawfiles. Each sweep point is a self-contained plot.
#![forbid(unsafe_code)]

use crate::deck::{LoadedDeck, Probe};
use crate::{Result, Scratch};
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{self, BufWriter, Seek, SeekFrom, Write};
use std::path::PathBuf;
use zams_solve::{Circuit, GROUND};

pub(crate) fn validate_flags(flags: &BTreeMap<String, String>) -> Result<()> {
    if flags.contains_key("--raw-ascii") && !flags.contains_key("--raw-out") {
        return Err("--raw-ascii requires --raw-out".into());
    }
    Ok(())
}

// Keep the old file intact until every plot, including its counts, is complete.
pub(crate) struct Destination {
    pub file: BufWriter<File>,
    pub stage: Scratch,
    path: PathBuf,
}

impl Destination {
    pub fn new(path: PathBuf) -> Result<Self> {
        if path.exists() && !path.is_file() {
            return Err(format!("--raw-out requires a file: {}", path.display()).into());
        }
        let stage = Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
        let file = File::create(stage.0.join("plots.raw"))?;
        Ok(Self {
            file: BufWriter::with_capacity(super::WRITE_BUFFER_BYTES, file),
            stage,
            path,
        })
    }

    pub fn publish_all(mut outputs: Vec<Self>) -> Result<()> {
        // A run-specific request may have missed every point. Check the
        // entire batch before replacing even the first destination.
        for output in &mut outputs {
            output.file.flush()?;
            if output.file.get_ref().metadata()?.len() == 0 {
                return Err(format!("no plot for output {}", output.path.display()).into());
            }
        }
        for output in outputs {
            drop(output.file);
            fs::rename(output.stage.0.join("plots.raw"), output.path)?;
        }
        Ok(())
    }
}

// As in ngspice, default to named terminal voltages and branch currents.
// Explicit .option savecurrents retains the CLI's currents-only selection.
pub(crate) fn defaults(deck: &LoadedDeck, c: &Circuit) -> Vec<Probe> {
    if deck.save_currents() {
        return deck.saved_currents(c).into_iter().map(|(p, _)| p).collect();
    }
    let mut pins = BTreeSet::new();
    for e in deck.elements() {
        pins.extend(&e.nodes);
    }
    for (device, _) in &deck.extra {
        use crate::devices::Extra::*;
        match device {
            FileSource { pins: pair, .. }
            | CurrentSwitch { pins: pair, .. }
            | Resistor(_, pair, _) => pins.extend(pair),
            Mos1(nodes, ..) => pins.extend(nodes),
            Linear { p, n, .. } | Behavior { p, n, .. } => pins.extend([p, n]),
            Laplace { p, n, input, .. } => {
                pins.extend([p, n]);
                pins.extend(input);
            }
            Nodeset(..) | Mutual(..) => {}
        }
    }
    let branches = deck
        .elements()
        .iter()
        .map(|e| &e.name)
        .chain(deck.extra.iter().filter_map(|(e, _)| e.branch_name()))
        .filter(|name| c.branch(name).is_some())
        .map(|name| deck.probe_name(name).to_ascii_lowercase())
        .collect::<BTreeSet<_>>();
    pins.into_iter()
        .filter(|name| c.node(name).is_some_and(|node| node != GROUND))
        .cloned()
        .map(Probe::Voltage)
        .chain(branches.into_iter().map(Probe::Current))
        .collect()
}

pub(super) fn validate_raw_name(name: &str) -> io::Result<()> {
    if name.is_empty() || name.chars().any(|c| c.is_control() || c.is_whitespace()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid RAW variable name {name:?}"),
        ));
    }
    Ok(())
}

pub(super) fn reserve_name(reserved: &mut BTreeSet<String>, label: &str) -> Result<()> {
    let name = label.to_ascii_lowercase();
    let alias = name.strip_prefix("v(").and_then(|s| s.strip_suffix(')'));
    if !reserved.insert(name.clone()) || alias.is_some_and(|a| !reserved.insert(a.to_owned())) {
        return Err(format!("ambiguous RAW variable name {label:?}").into());
    }
    Ok(())
}

#[derive(Clone, Copy)]
pub(crate) enum Analysis<'a> {
    Tran,
    Dc(&'a str, Option<&'a str>),
    Op,
    Ac,
}

fn dc_axis(deck: &LoadedDeck, source: &str, outer: bool) -> Result<(&'static str, &'static str)> {
    let source = deck.element_name(source)?;
    let (_, voltage, _) = deck
        .independent_sources()
        .find(|(name, _, _)| name.eq_ignore_ascii_case(source))
        .ok_or_else(|| format!("unknown DC sweep source {source}"))?;
    Ok(match (voltage, outer) {
        (true, false) => ("v(v-sweep)", "voltage"),
        (false, false) => ("i(i-sweep)", "current"),
        (true, true) => ("v(v-outer)", "voltage"),
        (false, true) => ("i(i-outer)", "current"),
    })
}

pub(crate) struct Plot<W> {
    out: W,
    ascii: bool,
    complex: bool,
    width: usize,
    count_offset: u64,
    points: u64,
}

impl<W: Write + Seek> Plot<W> {
    pub fn new(
        mut out: W,
        ascii: bool,
        run: usize,
        deck: &LoadedDeck,
        analysis: Analysis<'_>,
        probes: &[Probe],
    ) -> Result<Self> {
        if probes.is_empty() {
            return Err("no signals for --raw-out, specify --probe".into());
        }
        let complex = matches!(analysis, Analysis::Ac);
        let mut variables = Vec::new();
        let name = match analysis {
            Analysis::Tran => {
                variables.push(("time".to_owned(), "time"));
                "Transient Analysis"
            }
            Analysis::Ac => {
                variables.push(("frequency".to_owned(), "frequency"));
                "AC Analysis"
            }
            Analysis::Dc(inner, outer) => {
                let (name, unit) = dc_axis(deck, inner, false)?;
                variables.push((name.to_owned(), unit));
                if let Some(source) = outer {
                    let (name, unit) = dc_axis(deck, source, true)?;
                    variables.push((name.to_owned(), unit));
                }
                "DC transfer characteristic"
            }
            Analysis::Op => "Operating Point",
        };
        for probe in probes {
            variables.push(match probe {
                Probe::Voltage(_) => (probe.to_string(), "voltage"),
                Probe::Current(branch) => (
                    format!("i({})", deck.probe_name(deck.element_name(branch)?)),
                    "current",
                ),
            });
        }
        let mut reserved = BTreeSet::new();
        for (label, _) in &variables {
            validate_raw_name(label)?;
            reserve_name(&mut reserved, label)?;
        }

        write!(out, "Title: Zams run {run}")?;
        for (key, value) in &deck.coordinates {
            write!(out, " {}={value}", super::trace_name(key))?;
        }
        // Fixed epoch for reproducibility. spicelib uses Command to identify
        // the all-double dialect. ngspice load recognizes its own prefix.
        writeln!(
            out,
            "\nDate: Thu Jan  1 00:00:00 1970\nCommand: ngspice compatible (Zams)"
        )?;
        let flags = if complex { "complex" } else { "real" };
        writeln!(
            out,
            "Plotname: {name}\nFlags: {flags}\nNo. Variables: {}",
            variables.len()
        )?;
        write!(out, "No. Points: ")?;
        let count_offset = out.stream_position()?;
        // Adaptive time steps and discontinuities make the count unknown.
        // Reserve the decimal width of u64 and patch only the digits at EOF.
        writeln!(out, "{:20}\nVariables:", "")?;
        for (i, (label, unit)) in variables.iter().enumerate() {
            writeln!(out, "\t{i}\t{label}\t{unit}")?;
        }
        writeln!(out, "{}:", if ascii { "Values" } else { "Binary" })?;
        Ok(Self {
            out,
            ascii,
            complex,
            width: variables.len(),
            count_offset,
            points: 0,
        })
    }

    // Complex plots include a real/imaginary pair even for the frequency.
    pub fn row(&mut self, values: &[f64]) -> Result<()> {
        let stride = if self.complex { 2 } else { 1 };
        if values.len() != self.width * stride {
            return Err("RAW row width mismatch".into());
        }
        if self.ascii {
            write!(self.out, "{}", self.points)?;
            for v in values.chunks_exact(stride) {
                write!(self.out, "\t{:.16e}", v[0])?;
                if self.complex {
                    write!(self.out, ",{:.16e}", v[1])?;
                }
                writeln!(self.out)?;
            }
            writeln!(self.out)?;
        } else {
            for value in values {
                self.out.write_all(&value.to_le_bytes())?;
            }
        }
        self.points += 1;
        Ok(())
    }

    pub fn finish(mut self) -> Result<W> {
        self.out.seek(SeekFrom::Start(self.count_offset))?;
        write!(self.out, "{}", self.points)?;
        self.out.seek(SeekFrom::End(0))?;
        Ok(self.out)
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Wrdata {
    pub names: bool,
    pub single: bool,
    pub precision: usize,
}

impl Default for Wrdata {
    fn default() -> Self {
        Self {
            names: false,
            single: false,
            precision: 16,
        }
    }
}

pub(crate) enum Format {
    Raw(bool),
    Data(Wrdata),
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Target {
    Analysis,
    Op,
    Transient(usize),
}

pub(crate) struct Request {
    pub file: PathBuf,
    pub format: Format,
    pub vectors: Vec<String>,
    pub target: Target,
}

// Indices into the solver row, in doubles. A differential voltage can use
// two existing columns without changing the simulation's probe resolution.
#[derive(Clone, Copy)]
struct Field(usize, Option<usize>);

impl Field {
    fn value(self, row: &[f64]) -> f64 {
        self.1.map_or(row[self.0], |n| row[self.0] - row[n])
    }
}

enum Stream<W> {
    Direct(Plot<W>, usize),
    Raw(Plot<W>, Vec<Field>),
    Data(W, Vec<Field>, usize),
}

pub(crate) struct Plots<W> {
    streams: Vec<Stream<W>>,
    scratch: Vec<f64>,
}

// Variable offsets in the shared row. Only build a lookup table when a
// directive names individual vectors. Plain "write out.raw" streams directly.
struct Layout {
    probes: Vec<Probe>,
    indices: std::collections::HashMap<Probe, usize>,
    axes: usize,
    stride: usize,
    scale: &'static str,
}

impl Layout {
    fn new(deck: &LoadedDeck, analysis: Analysis<'_>, probes: Vec<Probe>) -> Result<Self> {
        let (scale, axes, stride) = match analysis {
            Analysis::Tran => ("time", 1, 1),
            Analysis::Ac => ("frequency", 1, 2),
            Analysis::Dc(source, outer) => {
                let (_, unit) = dc_axis(deck, source, false)?;
                let scale = if unit == "current" {
                    "i-sweep"
                } else {
                    "v-sweep"
                };
                (scale, 1 + usize::from(outer.is_some()), 1)
            }
            Analysis::Op => ("", 0, 1),
        };
        Ok(Self {
            probes,
            indices: Default::default(),
            axes,
            stride,
            scale,
        })
    }

    fn index(&mut self, probe: Probe) -> usize {
        if self.indices.is_empty() {
            self.indices
                .extend(self.probes.iter().cloned().enumerate().map(|(i, p)| (p, i)));
        }
        let i = self.indices.entry(probe.clone()).or_insert_with(|| {
            self.probes.push(probe);
            self.probes.len() - 1
        });
        (self.axes + *i) * self.stride
    }

    fn resolve(&mut self, label: &str) -> Result<(Field, Option<Probe>)> {
        let name = label.to_ascii_lowercase();
        if name == self.scale
            || matches!(
                (self.scale, name.as_str()),
                ("v-sweep", "v(v-sweep)") | ("i-sweep", "i(i-sweep)")
            )
        {
            return Ok((Field(0, None), None));
        }
        let (probe, reference) = if let Some(branch) = name.strip_suffix("#branch") {
            (Probe::Current(branch.into()), None)
        } else if name.starts_with("i(") {
            (Probe::parse(&name)?, None)
        } else {
            let (p, n) = crate::deck::voltage_terminals(&name)?;
            (Probe::Voltage(p.into()), n)
        };
        let p = self.index(probe.clone());
        if let (Probe::Voltage(pos), Some(neg)) = (&probe, reference) {
            let n = self.index(Probe::Voltage(neg.into()));
            Ok((
                Field(p, Some(n)),
                Some(Probe::Voltage(format!("{pos},{neg}"))),
            ))
        } else {
            Ok((Field(p, None), Some(probe)))
        }
    }
}

impl Request {
    pub(crate) fn all(&self) -> bool {
        self.vectors.is_empty() || self.vectors.iter().any(|s| s.eq_ignore_ascii_case("all"))
    }

    fn stream<W: Write + Seek>(
        &self,
        mut writer: W,
        layout: &mut Layout,
        defaults: usize,
        run: usize,
        deck: &LoadedDeck,
        analysis: Analysis<'_>,
    ) -> Result<Stream<W>> {
        let mut fields = Vec::new();
        let mut selected = Vec::new();
        let mut names = Vec::new();
        let stride = layout.stride;
        let mut scale = layout.scale;
        let mut scale_field = Field(0, None);
        if matches!(self.format, Format::Raw(_)) {
            fields.extend((0..layout.axes * stride).map(|i| Field(i, None)));
        } else if matches!(analysis, Analysis::Op) {
            // An OP has no sweep axis. Native wrdata uses the first
            // non-ground node of the circuit as its default scale.
            if let Some(name) = deck
                .elements()
                .iter()
                .flat_map(|e| &e.nodes)
                .find(|s| *s != "0" && !s.eq_ignore_ascii_case("gnd"))
            {
                scale = name;
                scale_field = Field(layout.index(Probe::Voltage(name.clone())), None);
            }
        }
        let mut add = |label: &str, field: Field, probe: Option<Probe>| {
            match self.format {
                Format::Raw(_) => {
                    let Some(probe) = probe else { return };
                    selected.push(probe);
                }
                Format::Data(options) => {
                    if fields.is_empty() || !options.single {
                        fields.push(scale_field);
                        names.push(if scale.is_empty() {
                            label.to_owned()
                        } else {
                            scale.to_owned()
                        });
                    }
                    names.extend(std::iter::repeat_n(label.to_owned(), stride));
                }
            }
            fields.extend((0..stride).map(|i| Field(field.0 + i, field.1.map(|n| n + i))));
        };
        if self.all() {
            for (i, probe) in layout.probes[..defaults].iter().enumerate() {
                let field = Field((layout.axes + i) * stride, None);
                add(&probe.to_string(), field, Some(probe.clone()));
            }
        }
        for label in &self.vectors {
            if !label.eq_ignore_ascii_case("all") {
                let (field, probe) = layout.resolve(label)?;
                add(label, field, probe);
            }
        }
        match self.format {
            Format::Raw(ascii) => Ok(Stream::Raw(
                Plot::new(writer, ascii, run, deck, analysis, &selected)?,
                fields,
            )),
            Format::Data(options) => {
                if options.names {
                    writeln!(writer, "{}", names.join(" "))?;
                }
                Ok(Stream::Data(writer, fields, options.precision))
            }
        }
    }
}

impl<W: Write + Seek> Plots<W> {
    // All destinations share a single solve. Preserve the requested order
    // separately for each file, including repeats in wrdata.
    pub fn start(
        requests: &[Request],
        writers: impl Iterator<Item = W>,
        run: usize,
        deck: &LoadedDeck,
        circuit: &Circuit,
        analysis: Analysis<'_>,
        mut probes: Vec<Probe>,
    ) -> Result<(Self, Vec<Probe>)> {
        let mut streams = Vec::new();
        if probes.is_empty() && requests.iter().any(Request::all) {
            probes = defaults(deck, circuit);
        }
        let count = probes.len();
        let mut layout = Layout::new(deck, analysis, probes)?;
        for (request, writer) in requests.iter().zip(writers) {
            if let Target::Transient(plot) = request.target {
                let index = deck
                    .coordinates
                    .get("alter")
                    .ok_or("missing .control transient run index")?;
                if *index != plot as f64 {
                    continue;
                }
            }
            if let Format::Raw(ascii) = request.format {
                if request
                    .vectors
                    .iter()
                    .all(|s| s.eq_ignore_ascii_case("all"))
                {
                    let plot =
                        Plot::new(writer, ascii, run, deck, analysis, &layout.probes[..count])?;
                    streams.push(Stream::Direct(plot, (layout.axes + count) * layout.stride));
                    continue;
                }
            }
            streams.push(request.stream(writer, &mut layout, count, run, deck, analysis)?);
        }
        if layout.probes.is_empty() {
            // Scale-only tables still require a solved analysis point.
            layout.probes.push(Probe::Voltage("0".into()));
        }
        Ok((
            Self {
                streams,
                scratch: Vec::new(),
            },
            layout.probes,
        ))
    }

    pub fn row(&mut self, row: &[f64]) -> Result<()> {
        for stream in &mut self.streams {
            match stream {
                Stream::Direct(plot, width) => plot.row(&row[..*width])?,
                Stream::Raw(plot, fields) => {
                    self.scratch.clear();
                    self.scratch.extend(fields.iter().map(|f| f.value(row)));
                    plot.row(&self.scratch)?;
                }
                Stream::Data(out, fields, precision) => {
                    for field in fields {
                        write!(out, " {:.*e}", *precision, field.value(row))?;
                    }
                    writeln!(out)?;
                }
            }
        }
        Ok(())
    }

    pub fn finish(self) -> Result<Vec<W>> {
        self.streams
            .into_iter()
            .map(|s| match s {
                Stream::Direct(plot, _) | Stream::Raw(plot, _) => plot.finish(),
                Stream::Data(writer, ..) => Ok(writer),
            })
            .collect()
    }
}
