//! Typed Xschem observables and point-major SPICE3 rawfiles.
#![forbid(unsafe_code)]

use crate::analysis::op::{DeviceIndex, DeviceSlot, ModelFamily, Signals, StreamOpvars};
use crate::deck::{probe, LoadedDeck, Probe, TransientProbes};
use crate::probe_core::voltage_difference;
use crate::{Result, Scratch};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet};
use std::fs::{self, File};
use std::io::{self, BufRead, BufReader, BufWriter, Read, Seek, SeekFrom, Write};
use std::path::{Path, PathBuf};
use zams_osdi::ModelInfo;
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
    pub no_clobber: bool,
    path: PathBuf,
    prefix_len: u64,
}

impl Destination {
    pub fn new(path: PathBuf) -> Result<Self> {
        Self::with_append(path, false)
    }

    pub fn with_append(path: PathBuf, append: bool) -> Result<Self> {
        if path.exists() && !path.is_file() {
            return Err(format!("--raw-out requires a file: {}", path.display()).into());
        }
        let stage = Scratch::in_dir(path.parent().ok_or("missing output directory")?)?;
        let mut file = File::create(stage.0.join("plots.raw"))?;
        // Stage the old bytes once, before any sweep points. The RAW encoder
        // can still seek back and patch the point count of each new plot.
        let prefix_len = if append && path.try_exists()? {
            io::copy(&mut File::open(&path)?, &mut file)?
        } else {
            0
        };
        Ok(Self {
            file: BufWriter::with_capacity(super::WRITE_BUFFER_BYTES, file),
            stage,
            no_clobber: false,
            path,
            prefix_len,
        })
    }

    pub(crate) fn commit(self) -> Result<()> {
        drop(self.file);
        let staged = self.stage.0.join("plots.raw");
        if self.no_clobber {
            zams_cli::publish::create_no_clobber(&staged, &self.path)
                .map_err(|e| format!("--no-clobber: {}: {e}", self.path.display()))?;
        } else {
            fs::rename(staged, self.path)?;
        }
        Ok(())
    }

    pub fn publish_prefix(mut outputs: Vec<Self>, complete: bool) -> Result<()> {
        // A run-specific request may have missed every point. Check the
        // entire batch before replacing even the first destination.
        for output in &mut outputs {
            output.file.flush()?;
            if output.file.get_ref().metadata()?.len() <= output.prefix_len {
                return Err(format!("no plot for output {}", output.path.display()).into());
            }
        }
        for output in outputs {
            drop(output.file);
            fs::rename(output.stage.0.join("plots.raw"), &output.path)?;
            crate::outcome::artifact(&output.path, &output.path, complete)?;
        }
        Ok(())
    }
}

// As in ngspice, default to named terminal voltages and branch currents.
pub(crate) fn defaults(deck: &LoadedDeck, c: &Circuit) -> Vec<Probe> {
    let mut pins = BTreeSet::new();
    for e in deck.elements() {
        pins.extend(&e.nodes);
    }
    // DC-only voltage ports have a named drive with no polar AC parameters.
    let drives = deck.rf.ports.iter().filter(|p| p.source_ac.is_some());
    for port in drives.clone() {
        pins.extend(&port.pins);
    }
    for line in &deck.rf.lines {
        pins.extend(&line.pins);
    }
    for port in &deck.nports {
        pins.extend(port.terminals().1);
    }
    for (device, _) in &deck.extra {
        use crate::devices::Extra::*;
        match device {
            FileSource { pins: pair, .. }
            | CurrentSwitch { pins: pair, .. }
            | Resistor(_, pair, _) => pins.extend(pair),
            Mos1(nodes, ..) => pins.extend(nodes),
            Behavior {
                kind: crate::devices::BehaviorKind::Measurement,
                ..
            } => {}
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
        .chain(drives.map(|port| &port.name))
        .filter(|name| c.branch(name).is_some())
        .map(|name| deck.waveform_branch(name).to_ascii_lowercase())
        .collect::<BTreeSet<_>>();
    pins.into_iter()
        .filter_map(|name| deck.default_voltage(c, name))
        .chain(branches.into_iter().map(Probe::Current))
        .collect()
}

/// A static observable bound to circuit unknowns. Native model opvars use
/// the descriptor-backed bias sampler instead.
#[derive(Clone, Copy, Debug)]
pub(crate) enum SampleLaw {
    Difference,
    Current(f64),
    Constant(f64),
    Bias(f64),
    Power(f64),
}
impl SampleLaw {
    pub fn value(self, v: f64) -> f64 {
        match self {
            Self::Difference => v,
            Self::Current(r) => v / r,
            Self::Constant(x) | Self::Bias(x) => x,
            Self::Power(r) => v * v / r,
        }
    }
}

#[derive(Clone, Copy)]
pub(crate) struct BoundSignal(pub zams_solve::Node, pub zams_solve::Node, pub SampleLaw);

impl BoundSignal {
    pub fn voltage(self, x: &[f64]) -> f64 {
        self.2.value(voltage_difference(x, (self.0, self.1)))
    }
    pub fn phasor(
        self,
        read: impl Fn(zams_solve::Node) -> zams_solve::Complex64,
    ) -> zams_solve::Complex64 {
        if let SampleLaw::Bias(re) = self.2 {
            return zams_solve::Complex64 { re, im: 0. };
        }
        let mut z = read(self.0);
        z -= read(self.1);
        z.re = self.2.value(z.re);
        z.im = self.2.value(z.im);
        z
    }
}

pub(crate) fn bind_ac(deck: &LoadedDeck, c: &Circuit, label: &str) -> Result<BoundSignal> {
    let binding = bind_waveform(deck, c, label, Analysis::Ac)?;
    match binding.2 {
        SampleLaw::Difference | SampleLaw::Current(_) | SampleLaw::Bias(_) => Ok(binding),
        SampleLaw::Power(_) | SampleLaw::Constant(_) => {
            Err("expected a small-signal voltage or current".into())
        }
    }
}

pub(crate) fn bind_signal(deck: &LoadedDeck, c: &Circuit, label: &str) -> Result<BoundSignal> {
    bind_waveform(deck, c, label, Analysis::Tran(None))
}

fn bind_waveform(
    deck: &LoadedDeck,
    c: &Circuit,
    label: &str,
    analysis: Analysis<'_>,
) -> Result<BoundSignal> {
    if let Some(index) = label.strip_prefix(STATE_ROW) {
        let i = index.parse::<usize>()?;
        let Some(TransientProbes::Full(rows)) = &deck.transient_probes else {
            return Err("invalid transient state row".into());
        };
        if i >= rows.get().copied().unwrap_or_default() {
            return Err("invalid transient state row".into());
        }
        return Ok(BoundSignal(
            zams_solve::Node(i),
            GROUND,
            SampleLaw::Difference,
        ));
    }
    match bind_static(deck, c, label) {
        Err(_) if label.contains('@') => {
            if !matches!(analysis, Analysis::Ac) {
                return Err(format!(
                    "cannot sample {label} on this transient output path without the full solution. \
                     Use zams sim --netlist FILE --raw-out FILE.raw without --wave-out for time-varying device outputs."
                ).into());
            }
            let value = Signals::at_bias(deck, c, label)?;
            Ok(BoundSignal(GROUND, GROUND, SampleLaw::Bias(value)))
        }
        other => other,
    }
}

// Internal stream inputs cannot collide with valid SPICE probe syntax.
const STATE_ROW: &str = ":state:";

pub(crate) fn bind_static(deck: &LoadedDeck, c: &Circuit, label: &str) -> Result<BoundSignal> {
    use SampleLaw::*;
    let observable = Observable::parse(label)?;
    let Observable::Device { device, param } = observable else {
        let (p, n) = deck.resolve_pair(&observable.canonical_name(), c)?;
        return Ok(BoundSignal(p, n, Difference));
    };
    let key = deck.element_name(&device)?;
    if param == "i" {
        if let Some(node) = c.branch(key) {
            return Ok(BoundSignal(node, GROUND, Difference));
        }
    }
    if let Some(DeviceSlot::Element(i, _)) = DeviceIndex::get(deck, c, key) {
        let element = &deck.elements()[i];
        // The front end folds local scaling and temperature coefficients.
        // With dtemp retained for noise, hierarchy passes inherited copies
        // to the stamp as a trailing m pair instead of folding them into R.
        let (args, copies) = match element.args.as_slice() {
            [args @ .., key, m] if key == "m" => (args, Some(m)),
            args => (args, None),
        };
        let resistance = match args {
            [r] => Some(r),
            [r, key, _] if key == "dtemp" => Some(r),
            _ => None,
        };
        if let ('r', Some(r), [p, n]) = (element.kind, resistance, element.nodes.as_slice()) {
            let p = c.probe_node(p).ok_or("unknown resistor terminal")?;
            let n = c.probe_node(n).ok_or("unknown resistor terminal")?;
            let m = copies.map_or(Ok(1.), |m| crate::expr::scalar(m))?;
            let (r, branch) = c.spice_resistor_probe(p, n, crate::expr::scalar(r)? / m);
            if let Some(row) = branch {
                // In series form the sample is I, so power is I²R.
                match param.as_str() {
                    "i" => return Ok(BoundSignal(row, GROUND, Difference)),
                    "p" | "power" => return Ok(BoundSignal(row, GROUND, Power(r.recip()))),
                    _ => (),
                }
            }
            // Preserve the finite legacy R/G readout for an ideal jumper.
            // Neither its KVL equation nor its dissipated power uses this value.
            let r = if r == 0. { 1e-12 } else { r };
            let law = match param.as_str() {
                "i" => Current(r),
                "v" => Difference,
                "p" | "power" => Power(r),
                "r" | "resistance" => Constant(r),
                "g" | "conductance" => Constant(r.recip()),
                _ => return Err(format!("unknown resistor observable {label}").into()),
            };
            return Ok(BoundSignal(p, n, law));
        }
    }
    Err(format!("unknown or unsupported device observable {label}").into())
}

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message.into())
}

fn check_time(last: &mut f64, time: f64) -> io::Result<()> {
    if !time.is_finite() || time < *last {
        return Err(invalid(
            "RAW time must be finite and ordered within each plot",
        ));
    }
    *last = time;
    Ok(())
}

// Legacy simulators copy free text from deck titles and comments verbatim.
// Decode just the metadata, never variable names, samples or the binary tail.
pub(super) fn metadata(bytes: &[u8]) -> Result<Cow<'_, str>> {
    let text = match std::str::from_utf8(bytes) {
        Ok(text) => Cow::Borrowed(text),
        Err(_) => Cow::Owned(crate::source_text::SourceText::decode(bytes.to_vec())),
    };
    check_metadata(&text)?;
    Ok(text)
}

pub(super) fn check_metadata(text: &str) -> Result<()> {
    if text.chars().any(|c| c.is_control() && c != '\t') {
        return Err("control character in waveform metadata".into());
    }
    Ok(())
}

// Consume one record delimiter before trimming horizontal whitespace.
// trim_ascii would also discard extra carriage returns and form feeds.
pub(super) fn trim_line(bytes: &[u8]) -> Result<&[u8]> {
    let bytes = bytes.strip_suffix(b"\n").ok_or("truncated waveform line")?;
    let bytes = bytes.strip_suffix(b"\r").unwrap_or(bytes);
    if bytes.contains(&b'\r') {
        return Err("embedded carriage return in waveform line".into());
    }
    if bytes.contains(&0x0c) {
        return Err("form feed in waveform line".into());
    }
    Ok(bytes.trim_ascii())
}

pub(super) fn header_field(bytes: &[u8]) -> Result<(&str, Cow<'_, str>)> {
    let colon = bytes
        .iter()
        .position(|&b| b == b':')
        .ok_or("invalid RAW header")?;
    let key = std::str::from_utf8(&bytes[..colon])?;
    check_metadata(key)?;
    let key = key.trim_start();
    let value = metadata(&bytes[colon + 1..])?;
    Ok((key, value))
}

// The XWF2 writer checks only the selected plot. Walk the other RAW time
// axes as well, without decoding signal columns or retaining another file
// image. Skip binary plots by byte count, never by scanning for "Title:".
pub(super) fn check_import(path: &Path, selected: usize) -> Result<()> {
    use crate::source_text::MAX_DATA_BYTES;
    let file = crate::source_text::open_input_file(path)?;
    let size = file.metadata()?.len();
    if size > MAX_DATA_BYTES {
        return Err("waveform exceeds 256 MiB".into());
    }
    let mut input = BufReader::new(file);
    let prefix = input.fill_buf()?;
    // FST_BL_HDR stores Euler's number after its length and two timestamps.
    // This byte-order marker identifies FST even with a damaged block length.
    if prefix.first() == Some(&0)
        && prefix.get(25..33).is_some_and(|marker| {
            marker == std::f64::consts::E.to_le_bytes()
                || marker == std::f64::consts::E.to_be_bytes()
        })
    {
        return Err(
            crate::Exit::Usage.error("FST is export-only. Use RAW or PSF-ASCII for wave import")
        );
    }
    if !prefix.starts_with(b"Title:") && !prefix.starts_with(b"HEADER") {
        return Ok(());
    }
    fn bytes<'a>(input: &mut BufReader<File>, text: &'a mut Vec<u8>) -> Result<&'a [u8]> {
        text.clear();
        input.by_ref().take((1 << 20) + 2).read_until(b'\n', text)?;
        if !text.ends_with(b"\n") {
            return Err("truncated or oversized waveform line".into());
        }
        trim_line(text)
    }
    fn line<'a>(input: &mut BufReader<File>, text: &'a mut Vec<u8>) -> Result<&'a str> {
        Ok(std::str::from_utf8(bytes(input, text)?)?.trim())
    }
    let mut text = Vec::new();
    let mut plot = 0;
    loop {
        let buf = input.fill_buf()?;
        if buf.is_empty() {
            break;
        }
        let padding = buf.iter().take_while(|b| b.is_ascii_whitespace()).count();
        if padding > 0 {
            input.consume(padding);
            continue;
        }
        let title = bytes(&mut input, &mut text)?;
        if title == b"HEADER" {
            // Mixed streams may interleave PSF-ASCII and RAW plots.
            loop {
                match bytes(&mut input, &mut text) {
                    Ok(b"END") => break,
                    Ok(_) => {}
                    Err(_) => return Ok(()), // Let the PSF decoder report the error.
                }
            }
            plot += 1;
            continue;
        }
        if !title.starts_with(b"Title:") {
            break;
        }
        header_field(title)?;
        let (mut width, mut points, mut stride) = (0usize, 0usize, 0usize);
        loop {
            let field = bytes(&mut input, &mut text)?;
            if field == b"Variables:" {
                break;
            }
            let (key, value) = header_field(field)?;
            match (key, value.trim()) {
                ("No. Variables", n) => width = n.parse()?,
                ("No. Points", n) => points = n.parse()?,
                ("Flags", "real") => stride = 1,
                ("Flags", "complex") => stride = 2,
                ("Flags", flags) => return Err(format!("unsupported RAW flags: {flags}").into()),
                _ => {}
            }
        }
        let bytes = width
            .checked_mul(points)
            .and_then(|n| n.checked_mul(stride * 8))
            .filter(|&n| width <= 65535 && n > 0 && n <= MAX_DATA_BYTES as usize)
            .ok_or("invalid RAW size or exceeds 256 MiB")?;
        let mut time = None;
        for i in 0..width {
            let mut fields = line(&mut input, &mut text)?.split_whitespace();
            let name = fields.nth(1).ok_or("missing RAW variable name")?;
            validate_raw_name(name)?;
            validate_raw_name(fields.next().ok_or("missing RAW variable type")?)?;
            if (name.eq_ignore_ascii_case("time") && (stride == 1 || i == 0))
                || (name == "time_s" && stride == 1)
            {
                time = Some(i * stride);
            }
        }
        let mut last = f64::NEG_INFINITY;
        let words = width * stride;
        match line(&mut input, &mut text)? {
            "Binary:" => {
                if bytes as u64 > size.saturating_sub(input.stream_position()?) {
                    return Err("truncated RAW binary payload".into());
                }
                if let Some(t) = time.filter(|_| plot != selected) {
                    let mut row = vec![0; words * 8];
                    for _ in 0..points {
                        input.read_exact(&mut row)?;
                        check_time(&mut last, f64::from_le_bytes(row.as_chunks::<8>().0[t]))?;
                    }
                } else {
                    input.seek_relative(bytes as i64)?;
                }
            }
            "Values:" => {
                for _ in 0..points {
                    let mut filled = 0;
                    while filled < words {
                        let s = line(&mut input, &mut text)?;
                        if s.is_empty() {
                            continue;
                        }
                        if s.split(',').any(|v| v.trim().is_empty()) {
                            return Err("missing RAW value".into());
                        }
                        let mut fields = s.split([',', ' ', '\t']).filter(|v| !v.is_empty());
                        if filled == 0 {
                            fields.next();
                        }
                        for v in fields {
                            if time == Some(filled) && plot != selected {
                                check_time(&mut last, v.parse()?)?;
                            }
                            filled += 1;
                        }
                        if filled == 0 || filled > words {
                            return Err("invalid RAW row width".into());
                        }
                    }
                }
            }
            _ => return Err("expected RAW Binary: or Values:".into()),
        }
        plot += 1;
    }
    Ok(())
}

pub(super) fn validate_raw_name(name: &str) -> io::Result<()> {
    if name.is_empty() || name.chars().any(|c| c.is_control() || c.is_whitespace()) {
        return Err(invalid(format!("invalid RAW variable name {name:?}")));
    }
    Ok(())
}

/// ngspice also exposes v(node) as node.
pub(super) fn reserve_name(reserved: &mut BTreeSet<String>, label: &str) -> io::Result<()> {
    let name = label.to_ascii_lowercase();
    let alias = name.strip_prefix("v(").and_then(|s| s.strip_suffix(')'));
    if !reserved.insert(name.clone()) || alias.is_some_and(|a| !reserved.insert(a.to_owned())) {
        return Err(invalid(format!("ambiguous RAW variable name {label:?}")));
    }
    Ok(())
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RawType {
    Voltage,
    Current,
    VoltageDensity,
    CurrentDensity,
    VoltageSquared,
    CurrentSquared,
    VoltageSquaredDensity,
    CurrentSquaredDensity,
    SParameter,
    Phase,
    Decibel,
    Conductance,
    Capacitance,
    NoType,
    Time,
    Temperature,
    Resistance,
    Frequency,
}

impl RawType {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Voltage => "voltage",
            Self::Current => "current",
            Self::VoltageDensity => "voltage-density",
            Self::CurrentDensity => "current-density",
            Self::VoltageSquared => "voltage^2",
            Self::CurrentSquared => "current^2",
            Self::VoltageSquaredDensity => "voltage^2-density",
            Self::CurrentSquaredDensity => "current^2-density",
            Self::SParameter => "s-param",
            Self::Phase => "phase",
            Self::Decibel => "decibel",
            Self::Conductance => "conductance",
            Self::Capacitance => "capacitance",
            Self::NoType => "notype",
            Self::Time => "time",
            Self::Temperature => "temperature",
            Self::Resistance => "resistance",
            Self::Frequency => "frequency",
        }
    }

    fn parameter(param: &str) -> Self {
        match param {
            "id" | "ids" | "ide" | "ib" | "ic" | "ie" | "ig" | "is" | "i" => Self::Current,
            "v" | "vth" | "vdsat" | "vdss" | "vgs" | "vds" | "vbs" | "vbe" | "vbc" | "vce"
            | "vgt" | "von" => Self::Voltage,
            "gm" | "gds" | "gmbs" | "gmb" | "go" | "gmu" | "gpi" | "gx" => Self::Conductance,
            "cgg" | "cgdo" | "cgso" | "cgdol" | "cgsol" | "cgs" | "cgd" | "cdd" | "css" | "cdb"
            | "csb" | "cgb" | "cbg" | "cbd" | "cbs" | "cbe" | "cbc" | "cbep" | "cbcp" | "cje"
            | "cjc" => Self::Capacitance,
            // ft, rout, vearly and unclassified native opvars stay bare.
            _ => Self::NoType,
        }
    }
}

/// A public vector name is independent of the model's internal opvar spelling.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum Observable {
    Voltage(String),
    Branch(String),
    Device { device: String, param: String },
}

impl Observable {
    pub fn parse(label: &str) -> io::Result<Self> {
        validate_raw_name(label)?;
        let name = label.to_ascii_lowercase();
        let bad = || invalid(format!("invalid RAW observable {label:?}"));
        let (inner, current) = if let Some(s) = name.strip_prefix("v(") {
            (s.strip_suffix(')').ok_or_else(bad)?, false)
        } else if let Some(s) = name.strip_prefix("i(") {
            (s.strip_suffix(')').ok_or_else(bad)?, true)
        } else if let Some(s) = name.strip_suffix("#branch") {
            if s.contains('@') {
                return Err(bad());
            }
            (s, true)
        } else {
            (name.as_str(), false)
        };
        if let Some(spec) = inner.strip_prefix('@') {
            let (device, param) = spec
                .strip_suffix(']')
                .and_then(|s| s.split_once('['))
                .ok_or_else(bad)?;
            probe::validate_name(device, "device").map_err(|_| bad())?;
            if param.is_empty()
                || !param
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b == b'_')
            {
                return Err(bad());
            }
            return Ok(Self::Device {
                device: device.into(),
                param: param.into(),
            });
        }
        probe::arguments(inner, current).map_err(|_| bad())?;
        Ok(if current {
            Self::Branch(inner.into())
        } else {
            Self::Voltage(inner.into())
        })
    }

    pub fn kind(&self) -> RawType {
        match self {
            Self::Voltage(_) => RawType::Voltage,
            Self::Branch(_) => RawType::Current,
            Self::Device { param, .. } => RawType::parameter(param),
        }
    }

    pub fn canonical_name(&self) -> String {
        match self {
            Self::Voltage(node) => format!("v({node})"),
            Self::Branch(branch) => format!("i({branch})"),
            Self::Device { device, param } => match self.kind() {
                RawType::Current => format!("i(@{device}[{param}])"),
                RawType::Voltage => format!("v(@{device}[{param}])"),
                _ => format!("@{device}[{param}]"),
            },
        }
    }

    /// Return the exact descriptor spelling for use with Circuit::dc_opvars.
    /// PSP103 channel current (ids) and terminal current (ide) are independent.
    pub fn resolve_opvar<'a>(&self, model: ModelInfo<'a>) -> Option<&'a str> {
        let Self::Device { param, .. } = self else {
            return None;
        };
        let find = |name: &str| {
            model
                .opvars
                .iter()
                .find(|v| v.name.eq_ignore_ascii_case(name))
                .map(|v| v.name.as_str())
        };
        // Berkeley id is the physical drain residual. Its ng_id alias
        // reports normalized channel current and must remain opt-in.
        if ModelFamily::classify(model.name) == ModelFamily::Bsim4Ecl
            && matches!(
                param.as_str(),
                "vgs" | "vds" | "vbs" | "cgg" | "cgso" | "cgdo"
            )
        {
            if let Some(native) = find(&format!("ng_{param}")) {
                return Some(native);
            }
        }
        find(param)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Sweep {
    Parameter,
    Temperature,
    Resistance,
    Voltage,
    Current,
}

impl Sweep {
    pub(crate) fn axis(self, outer: bool) -> (&'static str, RawType) {
        match (self, outer) {
            (Self::Parameter, false) => ("param-sweep", RawType::NoType),
            (Self::Parameter, true) => ("param-outer", RawType::NoType),
            (Self::Resistance, false) => ("res-sweep", RawType::Resistance),
            (Self::Resistance, true) => ("res-outer", RawType::Resistance),
            (Self::Temperature, false) => ("temp-sweep", RawType::Temperature),
            (Self::Temperature, true) => ("temp-outer", RawType::Temperature),
            (Self::Voltage, false) => ("v(v-sweep)", RawType::Voltage),
            (Self::Current, false) => ("i(i-sweep)", RawType::Current),
            (Self::Voltage, true) => ("v(v-outer)", RawType::Voltage),
            (Self::Current, true) => ("i(i-outer)", RawType::Current),
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum RawAnalysis {
    Tf,
    Sens(bool),
    Four,
    Op,
    /// An MC row has physical probes first, followed by named scalars.
    Snapshot {
        probes: usize,
        name: &'static str,
    },
    /// Inner sweep followed by the optional outer sweep.
    Dc(Sweep, Option<Sweep>),
    Ac,
    Tran,
    Noise {
        current_input: bool,
        squared: bool,
    },
    Stb,
    Sp(usize),
    Hb,
    Pss,
    Pnoise,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Encoding {
    Binary,
    Ascii,
}

// The CLI supplies source names. Resolve their sweep types against the deck.
#[derive(Clone, Copy)]
pub(crate) enum Analysis<'a> {
    Op,
    Dc(&'a str, Option<&'a str>),
    Ac,
    // Source command selected for this point when routing control outputs.
    Tran(Option<usize>),
}

pub(crate) fn dc_axis(deck: &LoadedDeck, source: &str) -> Result<Sweep> {
    if source.eq_ignore_ascii_case("temp") {
        return Ok(Sweep::Temperature);
    }
    if deck
        .dc_list
        .as_ref()
        .is_some_and(|d| d.parameter && d.source == source)
    {
        return Ok(Sweep::Parameter);
    }
    let source = deck.element_name(source)?;
    if deck
        .elements()
        .iter()
        .any(|e| e.kind == 'r' && e.name.eq_ignore_ascii_case(source))
    {
        return Ok(Sweep::Resistance);
    }
    let (_, voltage, _) = deck
        .independent_sources()
        .find(|(name, _, _)| name.eq_ignore_ascii_case(source))
        .ok_or_else(|| format!("unknown DC sweep source {source}"))?;
    Ok(if voltage {
        Sweep::Voltage
    } else {
        Sweep::Current
    })
}

pub(crate) fn plot_title(run: usize, deck: &LoadedDeck) -> String {
    use std::fmt::Write;
    let mut title = format!("Zams run {run}");
    for (key, value) in &deck.coordinates {
        write!(title, " {}={value}", super::trace_name(key)).unwrap();
    }
    title
}

fn plot_analysis(deck: &LoadedDeck, analysis: Analysis<'_>) -> Result<RawAnalysis> {
    Ok(match analysis {
        Analysis::Op => RawAnalysis::Op,
        Analysis::Tran(_) => RawAnalysis::Tran,
        Analysis::Ac => RawAnalysis::Ac,
        Analysis::Dc(inner, outer) => RawAnalysis::Dc(
            dc_axis(deck, inner)?,
            outer.map(|source| dc_axis(deck, source)).transpose()?,
        ),
    })
}

fn start_plot<W: Write + Seek>(
    out: W,
    ascii: bool,
    run: usize,
    deck: &LoadedDeck,
    analysis: Analysis<'_>,
    probes: &[Probe],
) -> Result<Plot<W>> {
    if probes.is_empty() {
        return Err("no signals for --raw-out, specify --probe".into());
    }
    let analysis = plot_analysis(deck, analysis)?;
    let mut signals = Vec::with_capacity(probes.len());
    for probe in probes {
        signals.push(match probe {
            Probe::Voltage(_) => probe.to_string(),
            Probe::Device(label) => label.clone(),
            Probe::Current(branch) => {
                format!("i({})", deck.waveform_branch(deck.element_name(branch)?))
            }
        });
    }
    let title = plot_title(run, deck);
    let encoding = if ascii {
        Encoding::Ascii
    } else {
        Encoding::Binary
    };
    Ok(Plot::new(out, encoding, &title, analysis, &signals, None)?)
}

/// Streaming writer for one plot, including adaptive analyses with unknown lengths.
struct Plot<W> {
    out: W,
    encoder: Encoder,
    width: usize,
    count_offset: u64,
    points: u64,
    last_time: Option<f64>,
}

impl RawAnalysis {
    pub(crate) fn noise(deck: &LoadedDeck, source: &str) -> Self {
        let current_input = deck
            .independent_sources()
            .any(|(name, voltage, _)| !voltage && name.eq_ignore_ascii_case(source));
        Self::Noise {
            current_input,
            squared: false,
        }
    }

    pub(crate) fn integrated_noise_name(squared: bool) -> &'static str {
        if squared {
            "Integrated Noise - V^2 or A^2"
        } else {
            "Integrated Noise"
        }
    }

    /// Output noise is always voltage. Only input-referred noise can be current.
    pub(crate) fn noise_types(self, integrated: bool) -> Option<(RawType, RawType)> {
        let Self::Noise {
            current_input,
            squared,
        } = self
        else {
            return None;
        };
        use RawType::*;
        let (voltage, current) = match (integrated, squared) {
            (false, false) => (VoltageDensity, CurrentDensity),
            (false, true) => (VoltageSquaredDensity, CurrentSquaredDensity),
            (true, false) => (Voltage, Current),
            (true, true) => (VoltageSquared, CurrentSquared),
        };
        Some((voltage, if current_input { current } else { voltage }))
    }

    // The short name identifies the underlying analysis in a trial header.
    pub(crate) fn names(self) -> (&'static str, &'static str) {
        match self {
            Self::Tf => ("Transfer Function", "tf"),
            Self::Sens(_) => ("Sensitivity Analysis", "sens"),
            Self::Four => ("Fourier Analysis", "four"),
            Self::Op => ("Operating Point", "op"),
            Self::Snapshot { name, .. } => (name, "snapshot"),
            Self::Dc(..) => ("DC transfer characteristic", "dc"),
            Self::Ac => ("AC Analysis", "ac"),
            Self::Tran => ("Transient Analysis", "tran"),
            Self::Noise { squared: true, .. } => {
                ("Noise Spectral Density Curves - (V^2 or A^2)/Hz", "noise")
            }
            Self::Noise { .. } => ("Noise Spectral Density Curves", "noise"),
            Self::Stb => ("Stability Analysis", "stb"),
            Self::Sp(_) => ("SP Analysis", "sp"),
            Self::Hb => ("Harmonic Balance Analysis", "hb"),
            Self::Pss => ("Periodic Steady State Analysis", "pss"),
            Self::Pnoise => ("Periodic Noise Analysis", "pnoise"),
        }
    }

    fn variables(self, signals: &[impl AsRef<str>]) -> io::Result<Vec<(String, RawType)>> {
        let mut vars = Vec::new();
        match self {
            Self::Op | Self::Snapshot { .. } | Self::Tf | Self::Sens(false) => {}
            Self::Dc(inner, outer) => {
                for (name, kind) in
                    std::iter::once(inner.axis(false)).chain(outer.map(|s| s.axis(true)))
                {
                    vars.push((name.into(), kind));
                }
            }
            Self::Tran | Self::Pss => vars.push(("time".into(), RawType::Time)),
            _ => vars.push(("frequency".into(), RawType::Frequency)),
        }
        match self {
            Self::Tf | Self::Sens(_) | Self::Four => {
                for signal in signals {
                    validate_raw_name(signal.as_ref())?;
                    vars.push((signal.as_ref().to_owned(), RawType::NoType));
                }
            }
            Self::Noise { .. } => {
                let (output, input) = self.noise_types(false).unwrap();
                vars.push(("onoise_spectrum".into(), output));
                vars.push(("inoise_spectrum".into(), input));
                for source in signals {
                    let source = source.as_ref();
                    probe::validate_name(source, "noise contributor")
                        .map_err(|e| invalid(e.to_string()))?;
                    vars.push((format!("onoise_{}", source.to_ascii_lowercase()), output));
                }
            }
            Self::Stb | Self::Sp(_) | Self::Pnoise if !signals.is_empty() => {
                return Err(invalid("unexpected RAW signal list"));
            }
            Self::Stb => vars.extend([
                ("loop_gain".into(), RawType::NoType),
                ("magnitude".into(), RawType::NoType),
                ("phase_deg".into(), RawType::Phase),
            ]),
            Self::Sp(ports) => {
                for input in 1..=ports {
                    for output in 1..=ports {
                        vars.push((format!("s({output},{input})"), RawType::SParameter));
                    }
                }
            }
            Self::Pnoise => vars.extend([
                ("phase_psd".into(), RawType::NoType),
                ("l_dbc_per_hz".into(), RawType::Decibel),
            ]),
            _ => {
                if signals.is_empty() {
                    return Err(invalid("empty RAW signal list"));
                }
                for (i, signal) in signals.iter().enumerate() {
                    if matches!(self, Self::Snapshot { probes, .. } if i >= probes) {
                        validate_raw_name(signal.as_ref())?;
                        vars.push((signal.as_ref().to_owned(), RawType::NoType));
                        continue;
                    }
                    let observable = Observable::parse(signal.as_ref())?;
                    vars.push((observable.canonical_name(), observable.kind()));
                }
            }
        }
        Ok(vars)
    }
}

/// Encode columns verbatim, including control-defined types.
pub(crate) struct Encoder {
    pub(crate) ascii: bool,
    pub(crate) complex: bool,
}

impl Encoder {
    pub(crate) fn header<'a, W: Write, T>(
        &self,
        out: &mut W,
        title: &str,
        name: &str,
        columns: impl ExactSizeIterator<Item = (&'a str, &'a str)>,
        write_count: impl FnOnce(&mut W) -> io::Result<T>,
    ) -> io::Result<T> {
        if columns.len() == 0 || name.is_empty() || name.contains(char::is_control) {
            return Err(invalid("invalid RAW plot header"));
        }
        if title.contains(char::is_control) {
            return Err(invalid("invalid RAW title"));
        }
        write!(out, "Title: {title}")?;
        // Fixed epoch for reproducibility. spicelib uses Command to identify
        // the all-double dialect. ngspice load recognizes its own prefix.
        writeln!(
            out,
            "\nDate: Thu Jan  1 00:00:00 1970\nCommand: ngspice compatible (Zams)"
        )?;
        writeln!(out, "Plotname: {name}")?;
        let flags = if self.complex { "complex" } else { "real" };
        writeln!(out, "Flags: {flags}\nNo. Variables: {}", columns.len())?;
        write!(out, "No. Points: ")?;
        let count = write_count(out)?;
        writeln!(out, "\nVariables:")?;
        for (i, (label, kind)) in columns.enumerate() {
            validate_raw_name(label)?;
            validate_raw_name(kind)?;
            writeln!(out, "\t{i}\t{label}\t{kind}")?;
        }
        writeln!(out, "{}:", if self.ascii { "Values" } else { "Binary" })?;
        Ok(count)
    }

    pub(crate) fn samples(
        &self,
        out: &mut impl Write,
        point: u64,
        values: impl Iterator<Item = io::Result<Sample>>,
    ) -> io::Result<()> {
        if self.ascii {
            write!(out, "{point}")?;
        }
        for value in values {
            // A complex plot includes a pair even for frequency and static opvars.
            let (re, im) = match value? {
                Sample::Real(re) => (re, 0.0),
                Sample::Complex(re, im) if self.complex => (re, im),
                Sample::Complex(..) => return Err(invalid("complex sample in real RAW plot")),
            };
            if self.ascii {
                write!(out, "\t{re:.16e}")?;
                if self.complex {
                    write!(out, ",{im:.16e}")?;
                }
                writeln!(out)?;
            } else {
                out.write_all(&re.to_le_bytes())?;
                if self.complex {
                    out.write_all(&im.to_le_bytes())?;
                }
            }
        }
        if self.ascii {
            writeln!(out)?;
        }
        Ok(())
    }
}

impl<W: Write + Seek> Plot<W> {
    fn new(
        mut out: W,
        encoding: Encoding,
        title: &str,
        analysis: RawAnalysis,
        signals: &[impl AsRef<str>],
        trial: Option<u64>,
    ) -> io::Result<Self> {
        let ascii = encoding == Encoding::Ascii;
        let complex = matches!(
            analysis,
            RawAnalysis::Ac
                | RawAnalysis::Sens(true)
                | RawAnalysis::Stb
                | RawAnalysis::Sp(_)
                | RawAnalysis::Hb
        );
        let variables = analysis.variables(signals)?;
        let mut reserved = BTreeSet::new();
        for (label, _) in &variables {
            // Snapshot scalar names are literal. A measurement named rise
            // can coexist with v(rise), but exact duplicates still fail.
            if matches!(analysis, RawAnalysis::Snapshot { .. }) {
                if !reserved.insert(label.to_ascii_lowercase()) {
                    return Err(invalid(format!("ambiguous RAW variable name {label:?}")));
                }
            } else {
                reserve_name(&mut reserved, label)?;
            }
        }
        let encoder = Encoder { ascii, complex };
        let (name, key) = analysis.names();
        let trial_name = trial.map(|index| {
            if matches!(analysis, RawAnalysis::Snapshot { .. }) {
                format!("Monte Carlo {name} Trial {index}")
            } else {
                format!("Monte Carlo Trial {index} ({key})")
            }
        });
        let columns = variables
            .iter()
            .map(|(label, kind)| (label.as_str(), kind.as_str()));
        let count_offset = encoder.header(
            &mut out,
            title,
            trial_name.as_deref().unwrap_or(name),
            columns,
            |out| {
                // Adaptive time steps and discontinuities make the count unknown.
                // Reserve the decimal width of u64 and patch only the digits at EOF.
                let offset = out.stream_position()?;
                write!(out, "{:20}", "")?;
                Ok(offset)
            },
        )?;
        Ok(Self {
            out,
            encoder,
            width: variables.len(),
            count_offset,
            points: 0,
            last_time: matches!(analysis, RawAnalysis::Tran | RawAnalysis::Pss)
                .then_some(f64::NEG_INFINITY),
        })
    }

    // Solver rows already contain both components of every complex vector.
    fn row(&mut self, values: &[f64]) -> io::Result<()> {
        if self.encoder.complex {
            let (pairs, tail) = values.as_chunks::<2>();
            if !tail.is_empty() {
                return Err(invalid("incomplete complex RAW sample"));
            }
            self.samples(pairs.iter().map(|&[re, im]| Sample::Complex(re, im)))
        } else {
            self.samples(values.iter().copied().map(Sample::Real))
        }
    }

    fn samples(&mut self, values: impl ExactSizeIterator<Item = Sample>) -> io::Result<()> {
        if values.len() != self.width {
            return Err(invalid("RAW row width mismatch"));
        }
        // Only the time axis must be finite and ordered. Preserve signal
        // payloads, including signed zeros and binary NaN payload bits.
        let mut values = values.peekable();
        if let Some(last) = &mut self.last_time {
            if let Some(Sample::Real(time)) = values.peek() {
                check_time(last, *time)?;
            }
        }
        self.encoder
            .samples(&mut self.out, self.points, values.map(Ok))?;
        self.points = self
            .points
            .checked_add(1)
            .ok_or_else(|| invalid("RAW point count overflow"))?;
        Ok(())
    }

    fn finish(mut self) -> io::Result<W> {
        self.out.seek(SeekFrom::Start(self.count_offset))?;
        write!(self.out, "{}", self.points)?;
        self.out.seek(SeekFrom::End(0))?;
        Ok(self.out)
    }
}

/// Real samples, including static opvars, have zero imaginary part in complex plots.
#[derive(Clone, Copy, Debug)]
pub enum Sample {
    Real(f64),
    Complex(f64, f64),
}

type Rows<'a> = &'a [&'a [Sample]];

/// Each row begins with the analysis scales (none for OP, inner then optional
/// outer for DC, frequency for AC, time for TRAN), followed by one sample per
/// signal. Scale names and types are generated by the writer.
pub struct RawPlot<'a> {
    pub title: &'a str,
    pub analysis: RawAnalysis,
    pub encoding: Encoding,
    pub signals: &'a [&'a str],
    pub rows: Rows<'a>,
}

/// Rows contain Hz, output and input amplitude densities, then one output
/// density per source in the supplied order. Source names omit `onoise_`.
#[allow(dead_code, reason = "In-memory RAW builder")]
pub fn noise_plot<'a>(
    title: &'a str,
    encoding: Encoding,
    contributors: &'a [&'a str],
    rows: Rows<'a>,
) -> RawPlot<'a> {
    RawPlot {
        title,
        encoding,
        analysis: RawAnalysis::Noise {
            current_input: false,
            squared: false,
        },
        signals: contributors,
        rows,
    }
}

/// Supply Hz and the complex return ratio. Magnitude and principal phase
/// in degrees are derived while writing, without duplicating the sweep.
#[allow(dead_code, reason = "In-memory RAW builder")]
pub fn stb_plot<'a>(title: &'a str, encoding: Encoding, rows: Rows<'a>) -> RawPlot<'a> {
    RawPlot {
        title,
        encoding,
        analysis: RawAnalysis::Stb,
        signals: &[],
        rows,
    }
}

/// Each row starts with Hz, followed by the square scattering matrix in
/// input-port order (S11, S21, ..., S12, S22, ...).
#[allow(dead_code, reason = "In-memory RAW builder")]
pub fn sp_plot<'a>(
    title: &'a str,
    encoding: Encoding,
    ports: usize,
    rows: Rows<'a>,
) -> RawPlot<'a> {
    RawPlot {
        title,
        encoding,
        analysis: RawAnalysis::Sp(ports),
        signals: &[],
        rows,
    }
}

/// Harmonic frequency in Hz, then Fourier coefficients in probe order.
#[allow(dead_code, reason = "In-memory RAW builder")]
pub fn hb_plot<'a>(
    title: &'a str,
    encoding: Encoding,
    probes: &'a [&'a str],
    rows: Rows<'a>,
) -> RawPlot<'a> {
    RawPlot {
        title,
        encoding,
        analysis: RawAnalysis::Hb,
        signals: probes,
        rows,
    }
}

/// Time in seconds, then steady-state waveforms in probe order.
#[allow(dead_code, reason = "In-memory RAW builder")]
pub fn pss_plot<'a>(
    title: &'a str,
    encoding: Encoding,
    probes: &'a [&'a str],
    rows: Rows<'a>,
) -> RawPlot<'a> {
    RawPlot {
        title,
        encoding,
        analysis: RawAnalysis::Pss,
        signals: probes,
        rows,
    }
}

/// Offset in Hz, one-sided phase PSD in rad²/Hz and SSB level in dBc/Hz.
#[allow(dead_code, reason = "In-memory RAW builder")]
pub fn pnoise_plot<'a>(title: &'a str, encoding: Encoding, rows: Rows<'a>) -> RawPlot<'a> {
    RawPlot {
        title,
        encoding,
        analysis: RawAnalysis::Pnoise,
        signals: &[],
        rows,
    }
}

impl RawPlot<'_> {
    pub(crate) fn write(
        &self,
        out: &mut (impl Write + Seek),
        trial: Option<u64>,
    ) -> io::Result<()> {
        use Sample::{Complex, Real};
        let first = self.rows.first().ok_or_else(|| invalid("empty RAW plot"))?;
        if let RawAnalysis::Sp(ports) = self.analysis {
            // Bound header generation by the actual samples, even on overflow.
            if ports == 0
                || ports.checked_mul(ports).and_then(|n| n.checked_add(1)) != Some(first.len())
            {
                return Err(invalid("invalid RAW S-parameter matrix dimensions"));
            }
        }
        let mut plot = Plot::new(
            out,
            self.encoding,
            self.title,
            self.analysis,
            self.signals,
            trial,
        )?;
        for &samples in self.rows {
            match self.analysis {
                RawAnalysis::Stb => {
                    let &[Real(hz), Complex(re, im)] = samples else {
                        return Err(invalid("expected RAW frequency and complex loop gain"));
                    };
                    plot.samples(
                        [
                            Real(hz),
                            Complex(re, im),
                            Real(re.hypot(im)),
                            Real(im.atan2(re).to_degrees()),
                        ]
                        .into_iter(),
                    )?;
                }
                RawAnalysis::Sp(_) | RawAnalysis::Hb
                    if !matches!(samples.first(), Some(Real(_))) =>
                {
                    return Err(invalid("expected real RAW frequency"));
                }
                _ => plot.samples(samples.iter().copied())?,
            }
        }
        plot.finish()?;
        Ok(())
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Publication {
    Replace,
    Append,
    Trials(u64),
}

/// Publish all trials in one transaction, numbered from zero in CLI run order.
/// Each trial keeps its own title, analysis schema, encoding and point count.
#[allow(dead_code, reason = "In-memory RAW builder")]
pub fn mc_multi_plot(path: impl AsRef<Path>, trials: &[RawPlot<'_>]) -> io::Result<()> {
    mc_multi_plot_from(path, trials, 0)
}

pub(crate) fn mc_multi_plot_from(
    path: impl AsRef<Path>,
    trials: &[RawPlot<'_>],
    first: u64,
) -> io::Result<()> {
    publish(path.as_ref(), trials, Publication::Trials(first))
}

/// Replace the destination only after every plot has been written successfully.
pub fn write_raw_plots_atomic(path: impl AsRef<Path>, plots: &[RawPlot<'_>]) -> io::Result<()> {
    publish(path.as_ref(), plots, Publication::Replace)
}

/// Preserve existing plots byte-for-byte. A missing file starts a new recording.
#[allow(
    dead_code,
    reason = "In-memory appendwrite API for previously published files"
)]
pub fn append_raw_plot_atomic(path: impl AsRef<Path>, plot: &RawPlot<'_>) -> io::Result<()> {
    publish(
        path.as_ref(),
        std::slice::from_ref(plot),
        Publication::Append,
    )
}

fn publish(path: &Path, plots: &[RawPlot<'_>], mode: Publication) -> io::Result<()> {
    if plots.is_empty() {
        return Err(invalid("expected at least one RAW plot"));
    }
    // Claim a single staging name per destination before opening the old file.
    // Racing appends must not both copy the same prefix and lose one plot.
    let mut name = path
        .file_name()
        .ok_or_else(|| invalid("missing RAW filename"))?
        .to_owned();
    name.push(".zams-raw.tmp");
    let stage = path.with_file_name(name);
    let file = File::create_new(&stage)?;
    let result = (|| {
        let mut out = BufWriter::new(file);
        match path.symlink_metadata() {
            Ok(meta) if !meta.is_file() => return Err(invalid("expected a regular RAW file")),
            Ok(_) if mode == Publication::Append => {
                io::copy(&mut File::open(path)?, &mut out)?;
            }
            Ok(_) => {}
            Err(e) if e.kind() == io::ErrorKind::NotFound => {}
            Err(e) => return Err(e),
        }
        for (index, plot) in plots.iter().enumerate() {
            let trial = match mode {
                Publication::Trials(first) => Some(
                    first
                        .checked_add(index as u64)
                        .ok_or_else(|| invalid("RAW trial index overflow"))?,
                ),
                _ => None,
            };
            plot.write(&mut out, trial)?;
        }
        out.flush()?;
        out.get_ref().sync_all()?;
        drop(out);
        fs::rename(&stage, path)
    })();
    if result.is_err() {
        let _ = fs::remove_file(stage);
    }
    result
}

#[derive(Clone, Copy)]
pub(crate) struct Wrdata {
    pub names: bool,
    pub single: bool,
    pub precision: usize,
    pub radians: Option<bool>,
}

impl Default for Wrdata {
    fn default() -> Self {
        Self {
            names: false,
            single: false,
            precision: 16,
            radians: None,
        }
    }
}

#[derive(Clone)]
pub(crate) enum Format {
    Raw(bool),
    Data(Wrdata),
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Target {
    Analysis,
    Op,
    Noise(&'static str),
    Transient(usize),
}

#[derive(Clone)]
pub(crate) struct Request {
    pub file: PathBuf,
    pub append: bool,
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

// Only computed wrdata lists need a retained grid (e.g. for deriv and
// continuous phase). Capture just their operands, in the shared solver layout.
struct ComputedData {
    scale: Field,
    fields: Vec<Field>,
    complex: bool,
    table: crate::batch_plan::ExpressionTable,
}

impl ComputedData {
    fn row(&mut self, row: &[f64]) -> Result<()> {
        self.table.push(
            self.scale.value(row),
            self.fields.iter().map(|field| {
                let im = if self.complex {
                    Field(field.0 + 1, field.1.map(|n| n + 1)).value(row)
                } else {
                    0.
                };
                zams_solve::Complex64::new(field.value(row), im)
            }),
        )
    }
}

enum Stream<W> {
    Direct(Plot<W>, usize),
    Bias(Plot<W>, usize, Box<StreamOpvars>),
    Raw(Plot<W>, Vec<Field>),
    Data(W, Vec<Field>, usize),
    Expressions(W, Box<ComputedData>),
}

pub(crate) struct Plots<W> {
    streams: Vec<Stream<W>>,
    input_width: usize,
    transient: Option<Box<TransientOutputs>>,
    scratch: Vec<f64>,
}

// Verification passes the stream inputs directly to ngspice. Project its
// public vectors into solver order only if they cover the whole solution.
pub(crate) struct PublicState {
    probes: Vec<Probe>,
    columns: Vec<usize>,
}

impl PublicState {
    pub(crate) fn new(deck: &LoadedDeck, circuit: &Circuit) -> Option<Self> {
        let probes = defaults(deck, circuit);
        let mut columns = vec![None; circuit.initial().len()];
        for (column, probe) in probes.iter().enumerate() {
            let node = deck.resolve(probe, circuit).ok()?;
            *columns.get_mut(node.0)? = Some(column);
        }
        Some(Self {
            probes,
            columns: columns.into_iter().collect::<Option<_>>()?,
        })
    }
}

// Keep the full interpolated solution (including private model nodes) on
// the input side of the stream. Only selected public vectors reach RAW.
struct TransientOutputs {
    circuit: Circuit,
    signals: Signals,
    // Verification reads named voltage and branch vectors in public order.
    verified: Option<(Vec<usize>, Vec<f64>)>,
    row: Vec<f64>,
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
            Analysis::Tran(_) => ("time", 1, 1),
            Analysis::Ac => ("frequency", 1, 2),
            Analysis::Dc(source, outer) => {
                let scale = match dc_axis(deck, source)? {
                    Sweep::Current => "i-sweep",
                    Sweep::Voltage => "v-sweep",
                    Sweep::Temperature => "temp-sweep",
                    Sweep::Resistance => "res-sweep",
                    Sweep::Parameter => "param-sweep",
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
        let (probe, reference) = if name.contains('@') {
            (Probe::waveform(&name)?, None)
        } else if let Some(branch) = name.strip_suffix("#branch") {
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
        if let Format::Data(options) = self.format {
            let computed = self.vectors.iter().any(|label| {
                if label.contains(['(', '@']) {
                    Probe::waveform(label).is_err()
                } else {
                    !label.eq_ignore_ascii_case(scale) && label.contains(['+', '-', '*', '/', '^'])
                }
            });
            if computed {
                let (table, fields) = crate::batch_plan::ExpressionTable::bind(
                    self.vectors.join(" "),
                    options,
                    deck,
                    scale,
                    stride == 2,
                    |name| layout.resolve(name).map(|(field, _)| field),
                )?;
                return Ok(Stream::Expressions(
                    writer,
                    Box::new(ComputedData {
                        scale: scale_field,
                        fields,
                        complex: stride == 2,
                        table,
                    }),
                ));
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
                start_plot(writer, ascii, run, deck, analysis, &selected)?,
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
        let default_bias = probes.is_empty() && matches!(analysis, Analysis::Op | Analysis::Dc(..));
        let device_request = |r: &Request| {
            default_bias
                && matches!(r.format, Format::Raw(_))
                && r.vectors.iter().any(|v| v.contains('@'))
        };
        if probes.is_empty() && requests.iter().any(|r| r.all() || device_request(r)) {
            probes = defaults(deck, circuit);
        }
        let count = probes.len();
        let mut layout = Layout::new(deck, analysis, probes)?;
        for (request, writer) in requests.iter().zip(writers) {
            if let Target::Transient(plot) = request.target {
                let Analysis::Tran(Some(index)) = analysis else {
                    return Err("missing .control transient run index".into());
                };
                if index != plot {
                    continue;
                }
            }
            if let Format::Raw(ascii) = request.format {
                let all = request
                    .vectors
                    .iter()
                    .all(|s| s.eq_ignore_ascii_case("all"));
                if default_bias && (all || device_request(request)) {
                    if let Some(bias) = StreamOpvars::new(
                        deck,
                        circuit,
                        analysis,
                        &layout.probes[..count],
                        request,
                    )? {
                        let plot = Plot::new(
                            writer,
                            if ascii {
                                Encoding::Ascii
                            } else {
                                Encoding::Binary
                            },
                            &plot_title(run, deck),
                            plot_analysis(deck, analysis)?,
                            bias.names(),
                            None,
                        )?;
                        streams.push(Stream::Bias(plot, layout.axes, Box::new(bias)));
                        continue;
                    }
                }
                if all {
                    let plot =
                        start_plot(writer, ascii, run, deck, analysis, &layout.probes[..count])?;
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
        let mut plots = Self {
            streams,
            input_width: (layout.axes + layout.probes.len()) * layout.stride,
            transient: None,
            scratch: Vec::new(),
        };
        let needs_state = |probe: &Probe| match probe {
            Probe::Device(label) => bind_static(deck, circuit, label).is_err(),
            _ => false,
        };
        if let Some(mode) = deck.transient_probes.as_ref().filter(|_| {
            matches!(analysis, Analysis::Tran(_)) && layout.probes.iter().any(needs_state)
        }) {
            // The live simulator owns the charge history. Keep its columns
            // in the shared stream instead of projecting a frozen bias.
            if layout
                .probes
                .iter()
                .any(|p| crate::analysis::op::live_current(deck, circuit, p))
            {
                return Ok((plots, layout.probes));
            }
            let names = layout
                .probes
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>();
            let labels = names.iter().map(String::as_str).collect::<Vec<_>>();
            let verified = match mode {
                // Batch binds the returned probes directly to the solver.
                TransientProbes::Batch => return Ok((plots, layout.probes)),
                TransientProbes::Full(rows) => {
                    let state = circuit.initial();
                    let _ = rows.set(state.len());
                    layout.probes = (0..state.len())
                        .map(|i| Probe::Device(format!("{STATE_ROW}{i}")))
                        .collect();
                    None
                }
                TransientProbes::Verify(inputs) => {
                    let public = inputs
                        .get_or_init(|| PublicState::new(deck, circuit))
                        .as_ref()
                        .ok_or(
                            "explicit device saves require private nodes unavailable to \
                                --verify-ngspice. Run --raw-out without --verify-ngspice.",
                        )?;
                    layout.probes.clone_from(&public.probes);
                    Some((public.columns.clone(), circuit.initial()))
                }
                TransientProbes::Scalar => {
                    return Err("transient device saves require zams sim --netlist FILE \
                                --raw-out FILE.raw without --wave-out"
                        .into())
                }
            };
            plots.transient = Some(Box::new(TransientOutputs {
                circuit: circuit.clone(),
                signals: Signals::bind(deck, circuit, &[], &labels)?,
                verified,
                row: vec![0.; 1 + names.len()],
            }));
            plots.input_width = 1 + layout.probes.len();
        }
        Ok((plots, layout.probes))
    }

    pub fn row(&mut self, row: &[f64]) -> Result<()> {
        // Check the shared solver row before any projection indexes it.
        if row.len() != self.input_width {
            return Err(invalid("RAW input row width mismatch").into());
        }
        let row = if let Some(t) = &mut self.transient {
            t.row[0] = row[0];
            if let Some((columns, state)) = &mut t.verified {
                t.signals.sample_from(
                    &t.circuit,
                    state,
                    row[0],
                    |node| row[1 + columns[node.0]],
                    &mut t.row[1..],
                )?;
            } else {
                t.signals
                    .sample_at(&t.circuit, &row[1..], row[0], &mut t.row[1..])?;
            }
            &t.row[..]
        } else {
            row
        };
        for stream in &mut self.streams {
            match stream {
                Stream::Direct(plot, width) => plot.row(&row[..*width])?,
                Stream::Bias(plot, axes, bias) => {
                    let (coordinates, probes) = row.split_at(*axes);
                    self.scratch.clear();
                    self.scratch.extend_from_slice(coordinates);
                    self.scratch.resize(*axes + bias.names().len(), 0.);
                    bias.sample(coordinates, probes, &mut self.scratch[*axes..])?;
                    plot.row(&self.scratch)?;
                }
                Stream::Raw(plot, fields) => {
                    self.scratch.clear();
                    self.scratch.extend(fields.iter().map(|f| f.value(row)));
                    plot.row(&self.scratch)?;
                }
                Stream::Expressions(_, data) => data.row(row)?,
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
                Stream::Direct(plot, _) | Stream::Raw(plot, _) | Stream::Bias(plot, _, _) => {
                    Ok(plot.finish()?)
                }
                Stream::Data(writer, ..) => Ok(writer),
                Stream::Expressions(mut writer, data) => {
                    data.table.write(&mut writer)?;
                    Ok(writer)
                }
            })
            .collect()
    }
}
