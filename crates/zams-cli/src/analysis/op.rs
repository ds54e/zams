#![forbid(unsafe_code)]

mod current;
use super::{Circuit, LoadedDeck, Result, SourceSweep, Table, NESTED_COLUMNS};
use crate::deck::{osdi_instance, Probe};
use crate::wave::raw::{self, Observable, RawAnalysis, RawPlot, Sample};
pub(crate) use current::AcOutput;
use current::Current;
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;
use std::path::Path;
use zams_osdi::{ModelInfo, SavedBias};
use zams_solve::{linear::Backend, voltage, MosOperatingPoint, Node, TerminalDevice};

const MOS_COLUMNS: [&str; 9] = [
    "instance",
    "gm_S",
    "gds_S",
    "vth_V",
    "vdsat_V",
    "cgg_F",
    "region",
    "id_A",
    "gm_over_id_per_V",
];

const INFO_COLUMNS: [&str; 5] = [
    "model",
    "descriptor",
    "osdi_version",
    "descriptor_size",
    "opvar_count",
];

fn text(out: &mut String, json: bool, value: &str) {
    if json {
        zams_cli::append_json_string(out, value);
    } else {
        write!(out, "\"{}\"", value.replace('"', "\"\"")).unwrap();
    }
}

fn descriptor_fields(json: bool, source: &str, info: ModelInfo<'_>) -> String {
    let mut out = String::new();
    text(&mut out, json, source);
    out.push(',');
    text(&mut out, json, info.name);
    write!(
        out,
        ",\"{}\",{},{}",
        info.version,
        info.descriptor_size,
        info.opvars.len()
    )
    .unwrap();
    out
}

fn warn_extensions(table: &mut Table, info: ModelInfo<'_>) {
    for warning in crate::native::extension_warnings(info, false) {
        if !table.osdi_warnings.contains(&warning) {
            table.osdi_warnings.push(warning);
        }
    }
}

/// Inspect trusted libraries using the same receipt checks and loader as a deck.
pub(crate) fn inspect(flags: &super::Flags) -> Result<()> {
    let mut table = Table::for_flags(flags)?;
    let mut seen = BTreeSet::new();
    let mut paths = Vec::new();
    for file in crate::osdi_paths(super::required(flags, "--osdi")?) {
        let path = zams_api::clean_canonicalize(Path::new(file))
            .map_err(|e| format!("OSDI library {file}: {e}"))?;
        if seen.insert(path.clone()) {
            crate::compile::verify_osdi_digest(&path, false)?;
            paths.push(path);
        }
    }
    let writer = crate::result_output()?;
    let libraries = crate::front::ModelRouter::libraries(&paths, table.json)?;
    table.columns(
        ["library"]
            .into_iter()
            .chain(INFO_COLUMNS[1..].iter().copied())
            .chain(["uses_abstime", "opvar", "units", "description", "lifecycle"])
            .map(str::to_owned),
    )?;
    for (path, library) in paths.iter().zip(libraries) {
        for info in library.model_info() {
            warn_extensions(&mut table, info);
            let mut prefix = descriptor_fields(table.json, &path.to_string_lossy(), info);
            write!(prefix, ",{}", info.uses_abstime)?;
            // Keep descriptors with no outputs visible as a single empty row.
            for i in 0..info.opvars.len().max(1) {
                let var = info.opvars.get(i);
                let json = table.json;
                let missing = table.missing();
                table.row_with(|out| {
                    out.push_str(&prefix);
                    for cell in [
                        var.map(|v| v.name.as_str()),
                        var.and_then(|v| v.units.as_deref()),
                        var.and_then(|v| v.description.as_deref()),
                    ] {
                        out.push(',');
                        match cell {
                            Some(value) => text(out, json, value),
                            None => out.push_str(missing),
                        }
                    }
                    out.push(',');
                    text(out, json, library.lifecycle());
                });
            }
        }
    }
    table.write(writer)
}

// Public names stay in request order. Group descriptor reads by instance so
// simultaneous currents, voltages and derivatives share one frozen evaluation.
const MOS_PARAMS: [&str; 16] = [
    "id", "ids", "ide", "vth", "vdsat", "vdss", "vgs", "vds", "vbs", "gm", "gds", "cgg", "cgdo",
    "cgso", "cgdol", "cgsol",
];

enum DeviceOutput {
    Native(String, f64),
    PspDrain,
    PspSource,
}

impl DeviceOutput {
    fn native(
        c: &Circuit,
        index: usize,
        info: ModelInfo<'_>,
        observable: &Observable,
        name: &str,
    ) -> Result<Self> {
        // A synthesized pin alias already carries the terminal total.
        // PSP's physical opvars include MULT, but not simulator copies.
        // Exclude local model parameters even when they have units of F.
        let units = info
            .opvars
            .iter()
            .find(|op| op.name == name)
            .and_then(|op| op.units.as_deref());
        let scale = if !zams_osdi::mos::per_copy_opvars(info.name)
            || matches!(name, "id" | "is" | "ib" | "ig")
            || name.starts_with("lp_")
        {
            1.
        } else {
            match units {
                Some("Ohm") => c.osdi_opvar_scale(index)?.recip(),
                Some(
                    "A" | "A^2/Hz" | "A/V^2" | "S" | "F" | "C" | "W" | "mho" | "A/V" | "A*V"
                    | "A*V/K" | "A/K" | "C/K",
                ) => c.osdi_opvar_scale(index)?,
                None if matches!(
                    observable.kind(),
                    raw::RawType::Conductance | raw::RawType::Capacitance
                ) =>
                {
                    c.osdi_opvar_scale(index)?
                }
                _ => 1.,
            }
        };
        Ok(Self::Native(name.to_owned(), scale))
    }
}

#[derive(Default)]
pub(crate) struct Signals {
    uic: bool,
    card_units: bool,
    pub names: Vec<String>,
    currents: Vec<(usize, Vec<(f64, Current)>)>,
    terminals: Vec<(usize, zams_solve::Terminal, f64)>,
    bias_pins: BTreeMap<TerminalDevice, Vec<(usize, usize)>>,
    nodes: Vec<(usize, raw::BoundSignal)>,
    devices: BTreeMap<usize, Vec<(usize, DeviceOutput)>>,
    mos1: BTreeMap<String, MosProbe>,
    bsim4: BTreeMap<usize, Vec<(usize, usize)>>,
    polarity: BTreeMap<usize, f64>,
}

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum ModelFamily {
    Bsim4Ecl,
    Bsim6,
    Psp103,
    OtherPsp,
    OtherMos,
    Vbic13,
    Other,
}

impl ModelFamily {
    pub(crate) fn classify(name: &str) -> Self {
        if name.eq_ignore_ascii_case("bsim4_ecl") {
            Self::Bsim4Ecl
        } else if name.eq_ignore_ascii_case("bsim6") {
            Self::Bsim6
        } else if zams_osdi::vbic_module(name).is_some() {
            Self::Vbic13
        } else if zams_osdi::mos::is_bsim3(name) || name.eq_ignore_ascii_case("bsim4va") {
            Self::OtherMos
        } else if name
            .get(..3)
            .is_some_and(|prefix| prefix.eq_ignore_ascii_case("psp"))
        {
            if ["psp103va", "psp103tva", "pspnqs103va"]
                .iter()
                .any(|known| name.eq_ignore_ascii_case(known))
            {
                Self::Psp103
            } else {
                Self::OtherPsp
            }
        } else {
            Self::Other
        }
    }

    fn mos_outputs(self, info: ModelInfo<'_>) -> bool {
        // Other PSP descriptors use the same terminal aliases only when
        // they qualify through the general id/vgs fallback.
        matches!(
            self,
            Self::Bsim4Ecl | Self::Bsim6 | Self::Psp103 | Self::OtherMos
        ) || (info
            .opvars
            .iter()
            .any(|v| v.name.eq_ignore_ascii_case("id"))
            && info
                .opvars
                .iter()
                .any(|v| v.name.eq_ignore_ascii_case("vgs")))
    }
}

pub(crate) fn mos_outputs(info: ModelInfo<'_>) -> bool {
    ModelFamily::classify(info.name).mos_outputs(info)
}

fn mos_extension<'a>(info: ModelInfo<'_>, param: &'a str) -> Option<&'a str> {
    let family = ModelFamily::classify(info.name);
    if !family.mos_outputs(info) {
        return None;
    }
    if matches!(family, ModelFamily::Psp103 | ModelFamily::OtherPsp) {
        // PSP distinguishes channel current ids from each external pin.
        return match param {
            "id" => Some("ide"),
            "is" => Some("ise"),
            "ib" => Some("ibe"),
            "ig" => Some("ige"),
            "region" => Some("region"),
            _ => None,
        };
    }
    matches!(param, "id" | "is" | "ib" | "ig" | "region").then_some(param)
}

// The extension distinguishes a positive, below-threshold gate drive
// from cutoff. Use voltages in the active source orientation.
pub(super) fn region(drive: f64, overdrive: f64, margin: f64) -> f64 {
    if overdrive <= 0. {
        if drive <= 0. {
            0.
        } else {
            3.
        }
    } else if margin < 0. {
        1.
    } else {
        2.
    }
}

struct MosProbe {
    device: zams_solve::Mos1Probe,
    fields: Vec<(usize, String)>,
}

impl MosProbe {
    fn sample(&self, x: &[f64], out: &mut [f64]) -> Result<()> {
        let sample = self.device.sample(x)?;
        let point = &sample.point;
        let currents = sample.currents;
        let mos = self.device.model();
        let [d, g, s, b] = mos.terminals.map(|p| voltage(x, p));
        let sign = mos.sign();
        let overdrive = point.vov.ok_or("missing MOS1 overdrive")?;
        for (i, key) in &self.fields {
            out[*i] = match key.as_str() {
                "id" | "ids" => currents[0],
                "ig" => currents[1],
                "is" => currents[2],
                "ib" => currents[3],
                "gm" => sample.channel_gm,
                "gds" => sample.channel_gds,
                "cgg" => point.caps.cgg()?,
                "vgs" => sign * (g - s),
                "vds" => sign * (d - s),
                "vbs" => sign * (b - s),
                "vth" => sign * sample.vth,
                "vdsat" => sign * overdrive.max(0.),
                "region" => region(point.drive, overdrive, point.headroom),
                _ => return Err(format!("unknown MOS1 opvar {key}").into()),
            };
        }
        Ok(())
    }
}

fn mos_region(c: &Circuit, index: usize, x: &[f64], bias: SavedBias, polarity: f64) -> Result<f64> {
    let values = c.opvars_at(index, x, bias, MARGIN_KEYS)?;
    let m = mos_margins(c, index, polarity, values);
    if m.reversed.is_none() {
        return Err("region requires vds".into());
    }
    if values[0].or(values[6]).is_none() {
        return Err("region requires vgs".into());
    }
    if m.overdrive.is_none() {
        return Err("region requires vth".into());
    }
    m.region
        .ok_or_else(|| "region requires vdsat or vsat".into())
}

pub(crate) fn model_polarity(deck: &LoadedDeck, e: &zams_solve::SpiceElement) -> f64 {
    let model = &deck.models[&e.args[0]];
    let default = if model.model_type.contains("pmos") {
        -1.
    } else {
        1.
    };
    model
        .numeric
        .iter()
        .rev()
        .find_map(|(key, value)| match key.as_str() {
            "type" => Some(*value),
            // Level 72 is lowered to the selector exposed by the CMG library.
            "devtype" if matches!(model.model_type.as_str(), "bsimcmg" | "bsimcmg_va") => {
                Some(if *value == 0. { -1. } else { *value })
            }
            _ => None,
        })
        .unwrap_or(default)
}

pub(super) struct Margins {
    pub region: Option<f64>,
    pub reversed: Option<bool>,
    pub overdrive: Option<f64>,
    pub headroom: Option<f64>,
    pub psp: bool,
}

pub(super) const MARGIN_KEYS: [&str; 9] = [
    "vgs", "vds", "vth", "vdsat", "vgt", "vsat", "ng_vgs", "ng_vds", "sdint",
];

pub(super) fn mos_margins(
    c: &Circuit,
    index: usize,
    polarity: f64,
    values: [Option<f64>; MARGIN_KEYS.len()],
) -> Margins {
    let [vgs, vds, vth, vdsat, vgt, vsat, ng_gs, ng_ds, sdint] = values;
    let sign = if vgt.is_some() { 1. } else { polarity };
    let ds = ng_ds.or_else(|| vds.map(|v| sign * v));
    let drive = ng_gs
        .or_else(|| vgs.map(|v| sign * v))
        .zip(ds)
        .map(|(gs, ds)| gs - ds.min(0.));
    let family = c
        .osdi_model_info(index)
        .map(|info| ModelFamily::classify(info.name));
    // BSIM6 VTH and Berkeley VON are already normalized even with raw
    // terminal voltages. Keep the sign of a depletion threshold.
    let normalized =
        ng_gs.is_some() || matches!(family, Some(ModelFamily::Bsim4Ecl | ModelFamily::Bsim6));
    let overdrive = vgt.or_else(|| {
        drive
            .zip(vth)
            .map(|(d, vt)| d - if normalized { vt } else { sign * vt })
    });
    let headroom = vsat.or_else(|| ds.zip(vdsat).map(|(ds, sat)| ds.abs() - sat.abs()));
    let region = drive
        .zip(overdrive)
        .zip(headroom)
        .map(|((d, u), h)| region(d, u, h));
    Margins {
        region,
        reversed: sdint
            .filter(|_| family == Some(ModelFamily::Psp103))
            .or(ds)
            .map(|d| d < 0.),
        overdrive,
        headroom,
        psp: vsat.is_some(),
    }
}

// ngspice prefixes flattened X-device paths with the leaf device letter.
// Keep the deck's escaped components intact for public probe lookup.
pub(crate) fn raw_device_name(deck: &LoadedDeck, name: &str, kind: char) -> String {
    let public = deck.probe_name(name);
    let path = public.to_ascii_lowercase();
    if path.starts_with('x') {
        if let Some((_, leaf)) = path.rsplit_once('.') {
            // Routed Q cards acquire a synthetic N prefix internally.
            // Spectre names are arbitrary, so only prefix a matching kind.
            let kind = if kind == 'n' && public != name && leaf.starts_with('q') {
                'q'
            } else {
                kind
            };
            if matches!(kind, 'm' | 'n' | 'q' | 'j' | 'd') && leaf.starts_with(kind) {
                return format!("{kind}.{path}");
            }
        }
    }
    path
}

// Keep element and native instance ordinals separate. Batch AC can also
// request individual .control vectors outside the deck's saved selection.
#[derive(Clone, Copy)]
pub(crate) enum DeviceSlot {
    Element(usize, Option<usize>),
    BuiltinBsim4(usize),
    Junction(TerminalDevice, &'static [&'static str]),
    SpectreMos1(usize),
}

pub(crate) fn junction_currents(kind: char) -> Option<&'static [&'static str]> {
    match kind {
        'd' => Some(&["id"]),
        'q' => Some(&["ic", "ib", "ie", "is"]),
        'j' => Some(&["id", "ig", "is"]),
        _ => None,
    }
}

fn junction_pin(device: TerminalDevice, pins: &[&str], param: &str) -> Option<usize> {
    match (device, param) {
        (TerminalDevice::Diode(_), "i" | "ia") => Some(0),
        (TerminalDevice::Diode(_), "ik") => Some(1),
        _ => pins.iter().position(|&s| s == param),
    }
}

pub(crate) struct DeviceIndex(BTreeMap<String, DeviceSlot>);

impl DeviceIndex {
    pub(crate) fn get(deck: &LoadedDeck, _: &Circuit, key: &str) -> Option<DeviceSlot> {
        let index = deck.device_index.get_or_init(|| {
            let mut names = BTreeMap::new();
            let mut instances = 0;
            let mut bsim4 = 0;
            let mut ordinals = BTreeMap::new();
            for (slot, e) in deck.assembly_order() {
                let entry = if osdi_instance(deck, e) {
                    let entry = DeviceSlot::Element(slot, Some(instances));
                    instances += 1;
                    entry
                } else if deck.builtin_bsim4_instance(e) {
                    let entry = DeviceSlot::BuiltinBsim4(bsim4);
                    bsim4 += 1;
                    entry
                } else if let Some(pins) = junction_currents(e.kind) {
                    let i = ordinals.entry(e.kind).or_insert(0);
                    let device = match e.kind {
                        'd' => TerminalDevice::Diode(*i),
                        'q' => TerminalDevice::Bjt(*i),
                        'j' => TerminalDevice::Jfet(*i),
                        _ => unreachable!(),
                    };
                    *i += 1;
                    DeviceSlot::Junction(device, pins)
                } else {
                    DeviceSlot::Element(slot, None)
                };
                names.insert(e.name.clone(), entry);
                if matches!(
                    entry,
                    DeviceSlot::Element(_, Some(_))
                        | DeviceSlot::BuiltinBsim4(_)
                        | DeviceSlot::Junction(..)
                ) || e.kind == 'm'
                {
                    names
                        .entry(raw_device_name(deck, &e.name, e.kind))
                        .or_insert(entry);
                }
            }
            for (slot, (extra, _)) in deck.extra.iter().enumerate() {
                if let Some(name) = extra.mos1_name() {
                    let entry = DeviceSlot::SpectreMos1(slot);
                    names.insert(name.clone(), entry);
                    names
                        .entry(raw_device_name(deck, name, 'm'))
                        .or_insert(entry);
                }
            }
            Self(names)
        });
        index.0.get(key).copied()
    }
}

pub(crate) fn live_current(deck: &LoadedDeck, c: &Circuit, probe: &Probe) -> bool {
    match probe {
        Probe::Device(label) => transient_terminal(deck, c, label).is_some(),
        Probe::Current(name) => {
            deck.saves.first_terminal(&probe.to_string()).is_some()
                && deck
                    .element_name(name)
                    .is_ok_and(|key| c.branch(key).is_none())
        }
        Probe::Voltage(_) => false,
    }
}

/// Keep intrinsic operating variables (for example PSP ids) on the bias
/// path. Only physical pin aliases require the accepted transient stencil.
pub(crate) fn transient_terminal(
    deck: &LoadedDeck,
    c: &Circuit,
    label: &str,
) -> Option<zams_solve::Terminal> {
    use zams_solve::{Terminal, TerminalDevice::*};
    let Observable::Device { device, param } = Observable::parse(label).ok()? else {
        return None;
    };
    if !param.starts_with('i') {
        return None;
    }
    let key = deck.element_name(&device).ok()?;
    let pin = |names: &[&str]| names.iter().position(|&s| s == param);
    let mos = || pin(&["id", "ig", "is", "ib"]);
    let (device, pin) = match DeviceIndex::get(deck, c, key)? {
        DeviceSlot::Element(_, Some(i)) => (Osdi(i), c.osdi_current_pin(i, &param)?),
        DeviceSlot::BuiltinBsim4(i) => (Bsim4(i), mos()?),
        DeviceSlot::SpectreMos1(i) => (c.mos1_terminals(deck.extra[i].0.mos1_name()?)?, mos()?),
        DeviceSlot::Junction(device, pins) => (device, junction_pin(device, pins, &param)?),
        DeviceSlot::Element(i, None) => (c.mos1_terminals(&deck.elements()[i].name)?, mos()?),
    };
    Some(Terminal { device, pin })
}

pub(crate) struct AcBias {
    x: Vec<f64>,
    values: BTreeMap<String, f64>,
}

// Read writable resistor parameters in card units. Current and power still
// use the physical branch, including temperature and all parallel copies.
pub(crate) fn use_card_units(
    deck: &LoadedDeck,
    c: &Circuit,
    label: &str,
    signal: &mut raw::BoundSignal,
) -> Result<()> {
    // AC stores constant device outputs as real bias phasors.
    let (raw::SampleLaw::Constant(value) | raw::SampleLaw::Bias(value)) = &mut signal.2 else {
        return Ok(());
    };
    let Observable::Device { device, param } = Observable::parse(label)? else {
        return Ok(());
    };
    let key = deck.element_name(&device)?;
    let Some(DeviceSlot::Element(i, _)) = DeviceIndex::get(deck, c, key) else {
        return Ok(());
    };
    let element = &deck.elements()[i];
    if element.kind == 'r' {
        let card = match deck.rf.resistor_nominals.get(key) {
            Some(&axis) => Some(axis),
            None => deck.sensitivity_axis(element)?,
        };
        if let Some((r, _)) = card {
            match param.as_str() {
                "r" | "resistance" => *value = r,
                "g" | "conductance" if r != 0. => *value = r.recip(),
                _ => {}
            }
        }
    }
    Ok(())
}

// Power requires the DC solution, including for series-form resistors
// whose sample is a branch current. Batch it with the other bias outputs.
fn ac_device_signal(deck: &LoadedDeck, c: &Circuit, label: &str) -> Option<raw::BoundSignal> {
    let signal = raw::bind_static(deck, c, label).ok()?;
    (!matches!(signal.2, raw::SampleLaw::Power(_))).then_some(signal)
}

pub(crate) fn bind_ac_output(
    deck: &LoadedDeck,
    c: &Circuit,
    label: &str,
) -> Result<raw::BoundSignal> {
    use raw::{BoundSignal, SampleLaw};
    use zams_solve::GROUND;
    if !label.contains('@') {
        return raw::bind_ac(deck, c, label);
    }
    let value = match ac_device_signal(deck, c, label) {
        // Effective R and G are constants and need no bias solve.
        Some(BoundSignal(_, _, SampleLaw::Constant(value))) => value,
        Some(signal) => return Ok(signal),
        None => Signals::at_bias(deck, c, label)?,
    };
    Ok(BoundSignal(GROUND, GROUND, SampleLaw::Bias(value)))
}

impl Signals {
    pub(crate) fn at_bias(deck: &LoadedDeck, c: &Circuit, label: &str) -> Result<f64> {
        let name = Observable::parse(label)?.canonical_name();
        if deck.op_bias.get().is_none() {
            let selected = deck.saves.selected(deck, c);
            let mut labels: Vec<_> = selected
                .iter()
                .map(String::as_str)
                .filter(|s| s.contains('@') && ac_device_signal(deck, c, s).is_none())
                .collect();
            // A named write may bypass the deck selection entirely.
            if !labels
                .iter()
                .any(|s| Observable::parse(s).is_ok_and(|o| o.canonical_name() == name))
            {
                labels = vec![label];
            }
            let signals = Self::bind(deck, c, &[], &labels)?;
            let mut worker = c.worker_clone()?;
            let x = super::dc_bias(deck, &mut worker, &mut None)?;
            let mut values = vec![0.; signals.names.len()];
            signals.sample(c, &x, &mut values)?;
            let values = signals.names.into_iter().zip(values).collect();
            let _ = deck.op_bias.set(AcBias { x, values });
        }
        let bias = deck.op_bias.get().unwrap();
        if let Some(&value) = bias.values.get(&name) {
            return Ok(value);
        }
        let signal = Self::bind(deck, c, &[], &[label])?;
        let mut value = [0.];
        signal.sample(c, &bias.x, &mut value)?;
        Ok(value[0])
    }

    pub(crate) fn bind(
        deck: &LoadedDeck,
        c: &Circuit,
        defaults: &[Probe],
        labels: &[&str],
    ) -> Result<Self> {
        let inner = deck
            .dc_list
            .as_ref()
            .filter(|l| !l.parameter)
            .map(|l| l.source.as_str())
            .or_else(|| deck.dc.as_ref().map(|d| d.source.as_str()));
        let outer = deck.dc2.as_ref().map(|d| d.source.as_str());
        Self::bind_axes(deck, c, defaults, labels, [inner, outer])
    }

    pub(super) fn bind_axes(
        deck: &LoadedDeck,
        c: &Circuit,
        defaults: &[Probe],
        labels: &[&str],
        axes: [Option<&str>; 2],
    ) -> Result<Self> {
        let mut signals = Self {
            uic: deck.uic,
            ..Self::default()
        };
        signals.bind_defaults(deck, c, defaults)?;
        if labels.is_empty() {
            signals.bind_default_opvars(deck, c)?;
            return Ok(signals);
        }
        for label in labels {
            signals
                .bind_label(deck, c, label)
                .map_err(|e| deck.saves.error(label, e))?;
        }
        for (_, terms) in &mut signals.currents {
            for (_, current) in terms {
                current.bind_axes(deck, axes);
            }
        }
        Ok(signals)
    }

    /// Control expressions can feed a parameter back into alter. Saved
    /// waveform observables instead report the effective branch law.
    pub(crate) fn use_card_units(&mut self, deck: &LoadedDeck, c: &Circuit) -> Result<()> {
        for (i, signal) in &mut self.nodes {
            use_card_units(deck, c, &self.names[*i], signal)?;
        }
        self.card_units = true;
        Ok(())
    }

    pub(crate) fn rebind(&mut self, deck: &LoadedDeck, c: &Circuit) -> Result<()> {
        let labels = self.names.iter().map(String::as_str).collect::<Vec<_>>();
        let mut next = Self::bind(deck, c, &[], &labels)?;
        if self.card_units {
            next.use_card_units(deck, c)?;
        }
        *self = next;
        Ok(())
    }

    fn bind_defaults(&mut self, deck: &LoadedDeck, c: &Circuit, defaults: &[Probe]) -> Result<()> {
        for probe in defaults {
            let node = deck.resolve(probe, c)?;
            self.nodes.push((
                self.names.len(),
                raw::BoundSignal(node, zams_solve::GROUND, raw::SampleLaw::Difference),
            ));
            self.names.push(probe.to_string());
        }
        Ok(())
    }

    fn bind_default_opvars(&mut self, deck: &LoadedDeck, c: &Circuit) -> Result<()> {
        let instances = deck
            .assembly_order()
            .into_iter()
            .map(|(_, e)| e)
            .filter(|e| osdi_instance(deck, e))
            .enumerate();
        for (index, element) in instances {
            let device = raw_device_name(deck, &element.name, element.kind);
            let info = c
                .osdi_model_info(index)
                .ok_or_else(|| format!("missing OSDI descriptor for {device}"))?;
            let params: &[_] = if ModelFamily::classify(info.name) == ModelFamily::Vbic13 {
                &[
                    "gm", "go", "gmu", "gpi", "gx", "vbe", "vbc", "ib", "ic", "cbe", "cbc", "cbep",
                    "cbcp",
                ]
            } else {
                &MOS_PARAMS
            };
            for &param in params {
                let observable = Observable::Device {
                    device: device.clone(),
                    param: param.to_owned(),
                };
                if let Some(native) = observable.resolve_opvar(info) {
                    let output = DeviceOutput::native(c, index, info, &observable, native)?;
                    self.add_opvar(index, output, &observable);
                }
            }
        }
        Ok(())
    }

    pub(crate) fn bind_label(&mut self, deck: &LoadedDeck, c: &Circuit, label: &str) -> Result<()> {
        self.uic = deck.uic;
        let observable = Observable::parse(label)?;
        let column = self.names.len();
        if let Some(name) = deck.saves.first_terminal(label) {
            if c.branch(deck.element_name(name)?).is_none() {
                self.currents.push((column, Current::first(deck, c, name)?));
                self.names.push(observable.canonical_name());
                return Ok(());
            }
        }
        if let Observable::Device { device, param } = &observable {
            if deck.transient_probes.is_some() {
                if let Some(terminal) = transient_terminal(deck, c, label) {
                    let sign = c
                        .terminal_probe_sign(terminal.device)
                        .ok_or("missing terminal device")?;
                    self.terminals.push((column, terminal, sign));
                    self.names.push(observable.canonical_name());
                    return Ok(());
                }
            }
            let key = deck.element_name(device)?;
            match DeviceIndex::get(deck, c, key) {
                Some(DeviceSlot::Junction(device, pins)) => {
                    let pin = junction_pin(device, pins, param).ok_or_else(|| {
                        format!("unknown or unsupported device observable {label}")
                    })?;
                    self.bias_pins
                        .entry(device)
                        .or_default()
                        .push((column, pin));
                    self.names.push(observable.canonical_name());
                    return Ok(());
                }
                Some(DeviceSlot::SpectreMos1(i)) => {
                    let name = deck.extra[i].0.mos1_name().ok_or("missing Spectre MOS1")?;
                    return self.bind_mos1(c, name, param, &observable);
                }
                Some(DeviceSlot::BuiltinBsim4(index)) => {
                    let pin = match param.as_str() {
                        "id" => 0,
                        "ig" => 1,
                        "is" => 2,
                        "ib" => 3,
                        _ => {
                            return Err(format!(
                                "BSIM4 device probe {label} requires bsim4_ecl.osdi"
                            )
                            .into())
                        }
                    };
                    self.bsim4.entry(index).or_default().push((column, pin));
                    self.names.push(observable.canonical_name());
                    return Ok(());
                }
                Some(DeviceSlot::Element(i, None)) if deck.elements()[i].kind == 'm' => {
                    return self.bind_mos1(c, &deck.elements()[i].name, param, &observable);
                }
                Some(DeviceSlot::Element(i, Some(index))) => {
                    let e = &deck.elements()[i];
                    return self.bind_osdi(
                        deck,
                        c,
                        (e, index),
                        label,
                        &observable,
                        (device, param),
                    );
                }
                _ => {}
            }
        }
        self.nodes.push((column, raw::bind_static(deck, c, label)?));
        self.names.push(observable.canonical_name());
        Ok(())
    }

    fn bind_mos1(
        &mut self,
        c: &Circuit,
        name: &str,
        param: &str,
        observable: &Observable,
    ) -> Result<()> {
        use std::collections::btree_map::Entry;
        let probe = match self.mos1.entry(name.to_owned()) {
            Entry::Vacant(slot) => slot.insert(MosProbe {
                device: c.mos1_probe(name).ok_or("missing MOS1 instance")?,
                fields: vec![],
            }),
            Entry::Occupied(slot) => slot.into_mut(),
        };
        probe.fields.push((self.names.len(), param.to_owned()));
        self.names.push(observable.canonical_name());
        Ok(())
    }

    fn bind_osdi(
        &mut self,
        deck: &LoadedDeck,
        c: &Circuit,
        (e, index): (&zams_solve::SpiceElement, usize),
        label: &str,
        observable: &Observable,
        (device, param): (&str, &str),
    ) -> Result<()> {
        if matches!(param, "w" | "l") {
            if let Some([_, value]) = e.args[1..]
                .as_chunks::<2>()
                .0
                .iter()
                .find(|[key, _]| key == param)
            {
                let law = raw::SampleLaw::Constant(crate::expr::scalar(value)?);
                self.nodes.push((
                    self.names.len(),
                    raw::BoundSignal(zams_solve::GROUND, zams_solve::GROUND, law),
                ));
                self.names.push(observable.canonical_name());
                return Ok(());
            }
        }
        if param == "region" {
            let polarity = model_polarity(deck, e);
            self.polarity.insert(index, polarity);
        }
        let info = c
            .osdi_model_info(index)
            .ok_or_else(|| format!("missing OSDI descriptor for {device}"))?;
        let native = observable
            .resolve_opvar(info)
            .or_else(|| mos_extension(info, param))
            .ok_or_else(|| format!("unknown opvar {label} for {}", info.name))?;
        // PSP103 reports ide and ise in active-channel order. Only the
        // external pin aliases follow the interchange at each sample.
        let output = match (ModelFamily::classify(info.name), param, native) {
            (ModelFamily::Psp103, "id", "ide") => DeviceOutput::PspDrain,
            (ModelFamily::Psp103, "is", "ise") => DeviceOutput::PspSource,
            _ => DeviceOutput::native(c, index, info, observable, native)?,
        };
        self.add_opvar(index, output, observable);
        Ok(())
    }

    fn add_opvar(&mut self, index: usize, output: DeviceOutput, observable: &Observable) {
        self.devices
            .entry(index)
            .or_default()
            .push((self.names.len(), output));
        self.names.push(observable.canonical_name());
    }

    pub(crate) fn only_tracked_pins(&self) -> bool {
        self.terminals.len() == self.names.len()
    }

    pub(crate) fn terminals(&self) -> impl Iterator<Item = zams_solve::Terminal> + '_ {
        let pins = self.currents.iter().flat_map(|(_, terms)| {
            terms.iter().filter_map(|(_, term)| match term {
                Current::Terminal(t) => Some(*t),
                _ => None,
            })
        });
        self.terminals.iter().map(|&(_, p, _)| p).chain(pins)
    }

    /// Sample a transient print point using the batch solver's node reader.
    /// Allocate state with c.initial() once and reuse it across print points.
    pub(crate) fn sample_from(
        &self,
        c: &Circuit,
        state: &mut [f64],
        time: f64,
        read: impl Fn(Node) -> f64,
        values: &mut [f64],
    ) -> Result<()> {
        for (i, slot) in state.iter_mut().enumerate() {
            *slot = read(Node(i));
        }
        self.sample_at(c, state, time, values)
    }

    pub(crate) fn sample(&self, c: &Circuit, x: &[f64], values: &mut [f64]) -> Result<()> {
        self.sample_dc(c, x, &[], values)
    }

    // CSV coordinates are outermost first. Batch and RAW use the fast
    // axis first, as does the source binding.
    pub(super) fn sample_table(
        &self,
        c: &Circuit,
        x: &[f64],
        coordinates: &[f64],
        values: &mut [f64],
    ) -> Result<()> {
        if let &[outer, inner] = coordinates {
            return self.sample_dc(c, x, &[inner, outer], values);
        }
        self.sample_dc(c, x, coordinates, values)
    }

    pub(crate) fn sample_dc(
        &self,
        c: &Circuit,
        x: &[f64],
        axes: &[f64],
        values: &mut [f64],
    ) -> Result<()> {
        self.sample_currents(c, x, axes, None, false, values)?;
        self.sample_bias(c, x, SavedBias::Dc, values)
    }

    fn sample_currents(
        &self,
        c: &Circuit,
        x: &[f64],
        axes: &[f64],
        time: Option<f64>,
        incoming: bool,
        values: &mut [f64],
    ) -> Result<()> {
        for (column, terms) in &self.currents {
            let mut total = 0.;
            for (sign, current) in terms {
                total += sign * current.sample(c, x, axes, time, incoming)?;
            }
            values[*column] = total;
        }
        Ok(())
    }

    pub(crate) fn sample_at(
        &self,
        c: &Circuit,
        x: &[f64],
        time: f64,
        values: &mut [f64],
    ) -> Result<()> {
        self.sample_transient(c, x, time, false, values)
    }

    pub(crate) fn sample_transient(
        &self,
        c: &Circuit,
        x: &[f64],
        time: f64,
        incoming: bool,
        values: &mut [f64],
    ) -> Result<()> {
        self.sample_currents(c, x, &[], Some(time), incoming, values)?;
        for &(column, terminal, sign) in &self.terminals {
            values[column] = sign * c.terminal_sample(terminal, time, incoming)?;
        }
        // The initial solution is a DC operating point unless UIC skipped it.
        let bias = if time == 0. && !self.uic {
            SavedBias::Dc
        } else {
            SavedBias::Tran(time)
        };
        self.sample_bias(c, x, bias, values)
    }

    fn sample_bias(
        &self,
        c: &Circuit,
        x: &[f64],
        bias: SavedBias,
        values: &mut [f64],
    ) -> Result<()> {
        for &(column, signal) in &self.nodes {
            values[column] = signal.voltage(x);
        }
        for mos in self.mos1.values() {
            mos.sample(x, values)?;
        }
        // Bias and transient probes share the solver's physical pin rows,
        // positive into the device. The JFET stamp already applies P-channel
        // polarity. Only the transient probe adds the charge current.
        for (&device, fields) in &self.bias_pins {
            let currents = c.junction_bias_currents(device, x)?;
            for &(column, pin) in fields {
                values[column] = currents[pin];
            }
        }
        if !self.bsim4.is_empty() {
            // Read each requested instance once, in the solver's assembly order.
            let mut currents = c.builtin_bsim4_currents(x)?;
            let mut next = 0;
            for (&index, fields) in &self.bsim4 {
                let pins = currents
                    .nth(index - next)
                    .ok_or("missing built-in BSIM4 instance")?;
                next = index + 1;
                for &(column, pin) in fields {
                    values[column] = pins[pin];
                }
            }
        }
        for (&index, bindings) in &self.devices {
            // opvars_at takes a fixed-size array. Empty names have no output.
            const N: usize = MOS_PARAMS.len();
            for group in bindings.chunks(N) {
                let mut names = [""; N + 3];
                for (i, (_, output)) in group.iter().enumerate() {
                    match output {
                        DeviceOutput::Native(name, _) => names[i] = name,
                        _ => names[N..].copy_from_slice(&["sdint", "ide", "ise"]),
                    }
                }
                let samples = c.opvars_at(index, x, bias, names)?;
                let [.., sdint, mut drain, mut source] = samples;
                if sdint.is_some_and(|v| v < 0.) {
                    std::mem::swap(&mut drain, &mut source);
                }
                for ((column, output), sample) in group.iter().zip(samples) {
                    let sample = match output {
                        DeviceOutput::PspDrain => drain,
                        DeviceOutput::PspSource => source,
                        DeviceOutput::Native(name, _) if name == "region" && sample.is_none() => {
                            Some(mos_region(c, index, x, bias, self.polarity[&index])?)
                        }
                        DeviceOutput::Native(_, scale) => sample.map(|x| x * scale),
                    };
                    values[*column] =
                        sample.ok_or_else(|| format!("missing opvar {}", self.names[*column]))?;
                }
            }
        }
        if values.iter().any(|value| !value.is_finite()) {
            return Err("non-finite analysis result".into());
        }
        Ok(())
    }
}

// Streaming RAW rows contain only named pins and branches. Use them directly
// when they span the native devices. For models with private unknowns (PSP103
// for example), replay the bias on a private workspace and verify the public
// solution before publishing. Never substitute zero for an internal node.
enum BiasState {
    Projected(Vec<f64>),
    Op(Vec<f64>),
    Single {
        source: String,
        scale: f64,
        history: super::DcHistory,
    },
    Nested(std::vec::IntoIter<zams_solve::NestedDcPoint>),
}

pub(crate) struct StreamOpvars {
    circuit: Circuit,
    signals: Signals,
    inputs: Vec<Node>,
    state: BiasState,
}

impl StreamOpvars {
    pub(crate) fn new(
        deck: &LoadedDeck,
        circuit: &Circuit,
        analysis: raw::Analysis<'_>,
        probes: &[Probe],
        request: &raw::Request,
    ) -> Result<Option<Self>> {
        if request.vectors.is_empty() && !circuit.traits().osdi {
            return Ok(None);
        }
        let labels = request
            .vectors
            .iter()
            .filter(|s| !s.eq_ignore_ascii_case("all"))
            .map(String::as_str)
            .collect::<Vec<_>>();
        let extracted;
        let defaults = if !request.all() {
            &[][..]
        } else if deck.parasitics.is_some() {
            // The input row contains only device pins and branches. The
            // bias replay below can also sample a displaced net's port.
            extracted = deck.default_probes(circuit);
            &extracted
        } else {
            probes
        };
        let axes = match analysis {
            raw::Analysis::Dc(inner, outer) => [Some(inner), outer],
            _ => [None, None],
        };
        let signals = Signals::bind_axes(deck, circuit, defaults, &labels, axes)?;
        if signals.devices.is_empty()
            && signals.mos1.is_empty()
            && signals.bsim4.is_empty()
            && signals.bias_pins.is_empty()
            && defaults.len() <= probes.len()
            && !labels.iter().any(|v| v.contains('@'))
        {
            return Ok(None);
        }
        let inputs = deck.resolve_probes(probes, circuit)?;
        let nodes: BTreeSet<_> = inputs.iter().copied().chain([zams_solve::GROUND]).collect();
        let x = circuit.initial();
        let private = signals
            .nodes
            .iter()
            .any(|(_, raw::BoundSignal(p, n, _))| !nodes.contains(p) || !nodes.contains(n))
            // MOS1 series resistors move the channel onto unnamed drain
            // and source nodes. Check the terminals actually being sampled.
            || signals.mos1.values().any(|probe| {
                probe.device.model().terminals.iter().any(|p| !nodes.contains(p))
            })
            || (0..x.len()).any(|i| {
                !nodes.contains(&Node(i))
                    && (!signals.bsim4.is_empty() || !signals.bias_pins.is_empty() || circuit.osdi_node_name(i).is_some())
            });
        let (circuit, state) = if private {
            let mut worker = circuit.worker_clone()?;
            let state = match analysis {
                raw::Analysis::Op => BiasState::Op(super::dc_bias(deck, &mut worker, &mut None)?),
                raw::Analysis::Dc(source, None) => BiasState::Single {
                    source: source.to_owned(),
                    scale: deck.source_bias(source, 1.).1,
                    history: super::DcHistory::default(),
                },
                raw::Analysis::Dc(_, Some(_)) => {
                    let inner = deck.dc.as_ref().ok_or("missing inner sweep")?;
                    let outer = deck.dc2.as_ref().ok_or("missing outer sweep")?;
                    let points = worker.dc_sweep_nested(
                        &deck.solver_axis(inner),
                        &deck.solver_axis(outer),
                        &Backend::Auto,
                    )?;
                    BiasState::Nested(points.into_iter())
                }
                _ => return Ok(None),
            };
            (worker, state)
        } else {
            (circuit.clone(), BiasState::Projected(x))
        };
        Ok(Some(Self {
            circuit,
            signals,
            inputs,
            state,
        }))
    }

    pub(crate) fn names(&self) -> &[String] {
        &self.signals.names
    }

    pub(crate) fn sample(
        &mut self,
        axes: &[f64],
        probes: &[f64],
        values: &mut [f64],
    ) -> Result<()> {
        let c = &mut self.circuit;
        let point;
        let x = match &mut self.state {
            BiasState::Projected(x) => {
                for (&node, &value) in self.inputs.iter().zip(probes) {
                    if node != zams_solve::GROUND {
                        x[node.0] = value;
                    }
                }
                x.as_slice()
            }
            BiasState::Op(x) => x.as_slice(),
            BiasState::Nested(points) => {
                point = points.next().ok_or("missing nested DC bias")?;
                &point.x
            }
            BiasState::Single {
                source,
                scale,
                history,
            } => history.single_step(
                axes[0],
                super::dc_prediction_damping(c),
                |v| (source.as_str(), v * *scale),
                |guess, speculative, bias, previous| {
                    if speculative {
                        return Ok(c.try_dc_prediction(guess.unwrap(), bias, &Backend::Auto)?);
                    }
                    Ok(Some(c.operating_point_at_with_prev_bias(
                        0.,
                        guess,
                        Some(bias),
                        previous,
                        &Backend::Auto,
                    )?))
                },
            )?,
        };
        if self
            .inputs
            .iter()
            .zip(probes)
            .any(|(&node, &value)| voltage(x, node).to_bits() != value.to_bits())
        {
            return Err("RAW operating point differs from the solved DC bias".into());
        }
        self.signals.sample_dc(c, x, axes, values)
    }
}

/// Solve one elaborated deck using its original bias for OP, even when it
/// contains a .dc card. Publish only after all bias and measurement checks.
pub fn write_raw(
    mut deck: LoadedDeck,
    command: &str,
    flags: &super::Flags,
    table: &mut Table,
    workers: usize,
) -> Result<()> {
    let output = super::raw_output(&deck, flags)?.ok_or("missing RAW output")?;
    let sweep = match command {
        "dc" => super::dc_sweep(&deck, flags)?,
        "op" => None,
        _ => return Err("expected op or dc for a bias plot".into()),
    };
    if let Some(sweep) = &sweep {
        sweep.set_start(&mut deck)?;
    }
    let c = table.dc_circuit(&deck, workers)?;
    table.osdi_warnings.extend(deck.osdi_warnings(false));
    let saved = deck.saves.selected(&deck, &c);
    let mut labels = flags
        .get("--probe")
        .into_iter()
        .flat_map(|list| crate::deck::probe::list(list))
        .collect::<Vec<_>>();
    if labels.is_empty() && (deck.saves.requested() || deck.save_currents()) {
        labels = saved.iter().map(String::as_str).collect();
    }
    let defaults = if labels.is_empty() {
        deck.default_probes(&c)
    } else {
        Vec::new()
    };
    let signals = Signals::bind_axes(
        &deck,
        &c,
        &defaults,
        &labels,
        SourceSweep::sources(sweep.as_ref()),
    )?;
    super::distinct_probes(flags, &signals.names)?;
    let (axes, analysis): (&[&str], _) = match &sweep {
        None => (&[], RawAnalysis::Op),
        Some(SourceSweep::Single { source, label, .. }) => (
            &[label],
            RawAnalysis::Dc(raw::dc_axis(&deck, source)?, None),
        ),
        Some(SourceSweep::Nested { inner, outer }) => (
            &NESTED_COLUMNS,
            RawAnalysis::Dc(
                raw::dc_axis(&deck, &inner.source)?,
                Some(raw::dc_axis(&deck, &outer.source)?),
            ),
        ),
    };
    if signals.names.is_empty() {
        return Err("no signals for --raw-out, specify --probe".into());
    }
    let width = axes.len() + signals.names.len();
    table.columns(
        axes.iter()
            .map(|s| s.to_string())
            .chain(signals.names.iter().cloned()),
    )?;
    let specs = if command == "dc" {
        &deck.measures[..]
    } else {
        &[]
    };
    let mut values = vec![0.; signals.names.len()];
    let mut samples = Vec::new();
    let sweep = Bias::Solve(sweep);
    biases(&deck, c, specs, sweep, table, |table, c, x, coordinates| {
        signals.sample_table(c, x, coordinates, &mut values)?;
        table.numeric_row(coordinates.iter().chain(&values).copied().map(Some));
        // RAW puts the fast axis first. Keep the original f64s for both axes.
        samples.extend(
            coordinates
                .iter()
                .rev()
                .chain(&values)
                .copied()
                .map(Sample::Real),
        );
        Ok(())
    })?;
    let names = signals.names.iter().map(String::as_str).collect::<Vec<_>>();
    let rows = samples.chunks_exact(width).collect::<Vec<_>>();
    let plot = RawPlot {
        title: &raw::plot_title(table.run, &deck),
        analysis,
        encoding: output.encoding,
        signals: &names,
        rows: &rows,
    };
    raw::write_raw_plots_atomic(output.path, &[plot]).map_err(crate::outcome::output)?;
    crate::outcome::artifact(output.path, output.path, true).map_err(crate::outcome::output)?;
    Ok(())
}

fn prepare_probe_rows(table: &mut Table, deck: &LoadedDeck, command: &str) {
    // An alter can add or remove nodes and branches. Defer formatting
    // numeric OP rows until the sweep has the union of their probe names.
    if command == "op" && deck.coordinates.contains_key("alter") {
        table.waveform_rows = Some(Vec::new());
    } else if table.columns.is_empty() && table.prefix.ends_with(',') {
        // No signal columns follow the coordinate separator.
        table.prefix.pop();
    }
}

// A rebuilt parameter curve owns the solve and the measurement interval.
// Device tables still sample the actual circuit at each accepted bias.
pub(super) enum Bias<'a> {
    Solve(Option<SourceSweep>),
    Solved(&'a [f64]),
}

pub(super) fn table(
    deck: &LoadedDeck,
    command: &str,
    flags: &super::Flags,
    bias: Bias<'_>,
    table: &mut Table,
    c: Circuit,
) -> Result<()> {
    let selected = flags.get("--instance").map(String::as_str);
    let op_info = flags.contains_key("--op-info");
    let device_table = op_info || selected.is_some() || flags.contains_key("--devices");
    let specs = if command == "dc" {
        &deck.measures[..]
    } else {
        &[]
    };
    let axes: &[&str] = match &bias {
        Bias::Solved(_) | Bias::Solve(None) => &[],
        Bias::Solve(Some(SourceSweep::Nested { .. })) => &NESTED_COLUMNS,
        Bias::Solve(Some(SourceSweep::Single { label, .. })) => &[label],
    };
    let axes = axes.iter().copied().map(str::to_owned);
    if !device_table
        && matches!(command, "dc" | "op")
        && (deck.save_currents() || deck.saves.requested())
    {
        table.osdi_warnings.extend(deck.osdi_warnings(false));
        let labels = deck.saves.selected(deck, &c);
        let sweep = match &bias {
            Bias::Solve(sweep) => sweep.as_ref(),
            Bias::Solved(_) => None,
        };
        let signals = Signals::bind_axes(
            deck,
            &c,
            &[],
            &labels.iter().map(String::as_str).collect::<Vec<_>>(),
            SourceSweep::sources(sweep),
        )?;
        table.columns(axes.chain(signals.names.iter().cloned()))?;
        prepare_probe_rows(table, deck, command);
        let mut values = vec![0.; signals.names.len()];
        return biases(deck, c, specs, bias, table, |table, c, x, coordinates| {
            signals.sample_table(c, x, coordinates, &mut values)?;
            table.numeric_row(coordinates.iter().chain(&values).copied().map(Some));
            Ok(())
        });
    }
    let selected = selected.map(|s| deck.element_name(s)).transpose()?;
    let mut instances = deck
        .assembly_order()
        .into_iter()
        .map(|(_, e)| e)
        .filter(|e| osdi_instance(deck, e))
        .enumerate()
        .filter(|(_, e)| selected.is_none_or(|s| e.name.eq_ignore_ascii_case(s)))
        .peekable();
    // Built-in BSIM4 has no descriptor table. Default to the ordinary
    // electrical probes, including the sweep coordinates for DC.
    if instances.peek().is_none()
        && !device_table
        && (command == "op"
            || command == "dc"
                && deck
                    .elements()
                    .iter()
                    .any(|e| deck.builtin_bsim4_instance(e)))
    {
        table.osdi_warnings.extend(deck.osdi_warnings(false));
        let probes = deck.default_probes(&c);
        let nodes = deck.resolve_probes(&probes, &c)?;
        table.columns(axes.chain(probes.iter().map(ToString::to_string)))?;
        prepare_probe_rows(table, deck, command);
        return biases(deck, c, specs, bias, table, |table, _, x, coordinates| {
            let values = nodes.iter().map(|&n| zams_solve::voltage(x, n));
            if values.clone().any(|v| !v.is_finite()) {
                return Err("non-finite analysis result".into());
            }
            table.numeric_row(coordinates.iter().copied().chain(values).map(Some));
            Ok(())
        });
    }
    if instances.peek().is_none() {
        return Err(match selected {
            Some(name) => format!("unknown OSDI instance {name}"),
            None => "no OSDI instances for operating-point table".into(),
        }
        .into());
    }
    let metadata = if op_info { &INFO_COLUMNS[..] } else { &[] };
    let columns = MOS_COLUMNS[..1]
        .iter()
        .chain(metadata)
        .chain(&MOS_COLUMNS[1..]);
    table.columns(axes.chain(columns.copied().map(str::to_owned)))?;
    let mut devices = Vec::new();
    for (index, element) in instances {
        let name = deck.display_name(&element.name);
        let info = c
            .osdi_model_info(index)
            .ok_or_else(|| format!("missing OSDI descriptor for {name}"))?;
        warn_extensions(table, info);
        let fields = op_info.then(|| descriptor_fields(table.json, &element.args[0], info));
        devices.push((index, name, fields));
    }
    let emit = |table: &mut Table, c: &Circuit, x: &[f64], coordinates: &[f64]| -> Result<()> {
        let coordinates = coordinate_prefix(coordinates);
        for (index, name, fields) in &devices {
            let op = c
                .mos_operating_point(*index, x)
                .map_err(|e| format!("operating point for {name}: {e}"))?;
            mos_row(table, &coordinates, name, fields.as_deref(), op);
        }
        Ok(())
    };
    biases(deck, c, specs, bias, table, emit)
}

fn mos_row(
    table: &mut Table,
    coordinates: &str,
    name: &str,
    metadata: Option<&str>,
    op: MosOperatingPoint,
) {
    let fields = [
        op.gm,
        op.gds,
        op.vth,
        op.vdsat,
        op.cgg,
        op.region,
        op.id,
        op.gm_over_id,
    ];
    let missing = table.missing();
    let json = table.json;
    table.row_with(|out| {
        out.push_str(coordinates);
        text(out, json, name);
        if let Some(info) = metadata {
            out.push(',');
            out.push_str(info);
        }
        out.push(',');
        super::write_numbers(out, fields.map(|v| v.filter(|n| n.is_finite())), missing);
    });
}

fn coordinate_prefix(coordinates: &[f64]) -> String {
    let mut prefix = String::new();
    for value in coordinates {
        write!(prefix, "{value},").unwrap();
    }
    prefix
}

pub(super) fn biases(
    deck: &LoadedDeck,
    mut c: Circuit,
    specs: &[crate::measure::Measure],
    bias: Bias<'_>,
    table: &mut Table,
    mut emit: impl FnMut(&mut Table, &Circuit, &[f64], &[f64]) -> Result<()>,
) -> Result<()> {
    match bias {
        Bias::Solved(x) => emit(table, &c, x, &[])?,
        Bias::Solve(Some(SourceSweep::Nested { inner, outer })) => {
            super::nested_dc(deck, &c, specs, &inner, &outer, table, |table, p| {
                emit(table, &c, &p.x, &[p.outer, p.inner])
            })?;
        }
        Bias::Solve(Some(SourceSweep::Single {
            parameter: true,
            values,
            ..
        })) => {
            let [at] = values.as_slice() else {
                return Err("expected one bound DC parameter value".into());
            };
            let x = super::table_dc_bias(deck, &mut c, table)?;
            deck.check_swept_bias(&c, &x)?;
            emit(table, &c, &x, &values)?;
            let mut measures = crate::measure::start_selected(specs, deck, "dc", &c)?;
            crate::measure::sample_at(&mut measures, &c, *at, &x)?;
            table.measure(&measures)?;
        }
        Bias::Solve(Some(SourceSweep::Single { source, values, .. })) => {
            let resistances = deck.resistances(&c)?;
            let mut measures = crate::measure::start_selected(specs, deck, "dc", &c)?;
            // Saved signals must use the same prediction history as explicit
            // probes and batch output, including nonlinear continuation.
            let mut counters = table.counters.take();
            let result = super::single_dc(
                deck,
                &mut c,
                &resistances,
                &source,
                &values,
                &mut counters,
                |value, x, circuit| {
                    emit(table, circuit, x, &[value])?;
                    crate::measure::sample_at(&mut measures, circuit, value, x)
                },
            );
            table.counters = counters;
            result?;
            table.measure(&measures)?;
        }
        Bias::Solve(None) => {
            let x = super::table_dc_bias(deck, &mut c, table)?;
            deck.check_swept_bias(&c, &x)?;
            emit(table, &c, &x, &[])?;
            super::measure_dc_bias(deck, specs, &c, &x, table)?;
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::dc_circuit;

    #[test]
    fn vbic_op_outputs_recognize_only_supported_modules() {
        for name in ["VBiC", "vbic13_4t", "VBIC13_5T"] {
            assert!(ModelFamily::classify(name) == ModelFamily::Vbic13);
        }
        assert!(ModelFamily::classify("vbic_other") == ModelFamily::Other);
    }

    fn fixture() -> ModelInfo<'static> {
        ModelInfo {
            name: "mos,\"5\"",
            version: zams_osdi::AbiVersion::V0_5,
            descriptor_size: 400,
            uses_abstime: true,
            opvars: &[],
            unsupported_extensions: &["accept"],
        }
    }

    #[test]
    fn op_info_preserves_escaped_names_signed_zero_and_adjacent_floats() {
        let op = MosOperatingPoint {
            gm: Some(1.0),
            gds: Some(1.0_f64.next_up()),
            vth: None,
            vdsat: None,
            cgg: Some(f64::NAN),
            region: None,
            id: Some(-0.0),
            gm_over_id: None,
        };
        for (json, expected) in [
            (
                false,
                r#"-0,"m1","a\b","mos,""5""","0.5",400,0,1,1.0000000000000002,,,,,-0,"#,
            ),
            (
                true,
                r#"[-0,"m1","a\\b","mos,\"5\"","0.5",400,0,1,1.0000000000000002,null,null,null,null,-0,null]"#,
            ),
        ] {
            let mut table = Table {
                json,
                ..Default::default()
            };
            let fields = descriptor_fields(json, r"a\b", fixture());
            mos_row(&mut table, "-0,", "m1", Some(&fields), op);
            assert_eq!(table.rows, format!("{expected}\n"));
        }
    }

    #[test]
    fn optional_extension_warnings_are_escaped_and_deduplicated() {
        let mut table = Table::default();
        warn_extensions(&mut table, fixture());
        warn_extensions(&mut table, fixture());
        warn_extensions(
            &mut table,
            ModelInfo {
                unsupported_extensions: &[],
                ..fixture()
            },
        );
        assert_eq!(
            table.osdi_warnings,
            [
                r#"{"schema_version":1,"severity":"warning","code":"osdi_unsupported_extension","osdi_version":"0.5","descriptor":"mos,\"5\"","extension":"accept","action":"ignored"}"#
            ]
        );
        assert!(table.rows.is_empty());
    }

    fn report(json: bool, points: &[(&str, MosOperatingPoint)]) -> Result<String> {
        let mut table = Table {
            json,
            ..Table::default()
        };
        table.columns(
            ["source_value"]
                .into_iter()
                .chain(MOS_COLUMNS)
                .map(String::from),
        )?;
        for &(name, op) in points {
            mos_row(&mut table, "0.75,", name, None, op);
        }
        let mut bytes = Vec::new();
        table.write(&mut bytes)?;
        Ok(String::from_utf8(bytes)?)
    }

    fn check_rows(points: &[(&str, MosOperatingPoint)], csv: &str, json: &str) -> Result<()> {
        let header =
            "source_value,instance,gm_S,gds_S,vth_V,vdsat_V,cgg_F,region,id_A,gm_over_id_per_V";
        assert_eq!(report(false, points)?, format!("{header}\n{csv}\n"));
        let columns = header.replace(',', r#"",""#);
        assert_eq!(
            report(true, points)?,
            format!("{{\"schema_version\":1,\"columns\":[\"{columns}\"],\"rows\":[{json}\n]}}\n")
        );
        Ok(())
    }

    #[test]
    fn gm_id_schema_preserves_native_signs_and_column_order() -> Result<()> {
        let nmos = MosOperatingPoint {
            gm: Some(0.004),
            gds: Some(0.0001),
            vth: Some(0.4),
            vdsat: Some(0.35),
            cgg: Some(2e-15),
            region: Some(2.),
            id: Some(0.001),
            gm_over_id: Some(4.),
        };
        let pmos = MosOperatingPoint {
            vth: Some(-0.4),
            id: Some(-0.002),
            gm_over_id: Some(2.),
            ..nmos
        };
        check_rows(
            &[("mn", nmos), ("mp", pmos)],
            r#"0.75,"mn",0.004,0.0001,0.4,0.35,0.000000000000002,2,0.001,4
0.75,"mp",0.004,0.0001,-0.4,0.35,0.000000000000002,2,-0.002,2"#,
            r#"[0.75,"mn",0.004,0.0001,0.4,0.35,0.000000000000002,2,0.001,4]
,[0.75,"mp",0.004,0.0001,-0.4,0.35,0.000000000000002,2,-0.002,2]"#,
        )
    }

    #[test]
    fn gm_id_non_finite_and_missing_cells_keep_their_positions() -> Result<()> {
        let op = MosOperatingPoint {
            gm: Some(f64::NAN),
            gds: Some(f64::INFINITY),
            vth: Some(f64::NEG_INFINITY),
            vdsat: None,
            cgg: Some(0.),
            region: Some(1.),
            id: Some(-0.),
            gm_over_id: Some(f64::NEG_INFINITY),
        };
        let invalid_current = MosOperatingPoint {
            gm: Some(-0.004),
            gds: Some(0.0001),
            vth: None,
            vdsat: Some(f64::NAN),
            cgg: Some(f64::NEG_INFINITY),
            region: Some(f64::INFINITY),
            id: Some(f64::NEG_INFINITY),
            gm_over_id: None,
        };
        check_rows(
            &[("m,\"p\"\\x", op), ("mn", invalid_current)],
            r#"0.75,"m,""p""\x",,,,,0,1,-0,
0.75,"mn",-0.004,0.0001,,,,,,"#,
            r#"[0.75,"m,\"p\"\\x",null,null,null,null,0,1,-0,null]
,[0.75,"mn",-0.004,0.0001,null,null,null,null,null,null]"#,
        )
    }

    #[test]
    fn stepped_op_without_signals_keeps_rows_well_formed() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("op.sp");
        for body in [
            "R1 0 0 {k}",
            "I1 0 out {k}\nR1 out 0 1k\n.control\nsave alli\nop\n.endc",
        ] {
            std::fs::write(
                &path,
                format!("empty\n.param k=1\n.step param k list 1 2\n{body}\n.op\n.end\n"),
            )?;
            let flags = super::super::Flags::new();
            let (cards, rc) = crate::deck::load_inputs(&path, &flags, false, Some("op"))?;
            let plan = super::super::DeckPlan::new(&cards, &flags, rc)?;
            for (json, expected) in [(false, "1\n"), (true, "[1]\n")] {
                let deck = plan.point(0, &plan.models)?;
                let mut out = Table {
                    json,
                    ..Default::default()
                };
                out.prefix = out.coordinate_prefix(&plan.template.axes(), &deck.coordinates);
                let c = dc_circuit(&deck, 1)?;
                table(&deck, "op", &flags, Bias::Solve(None), &mut out, c)?;
                assert!(out.columns.is_empty(), "{body}");
                assert_eq!(out.rows, expected, "{body}");
            }
        }
        Ok(())
    }
}
