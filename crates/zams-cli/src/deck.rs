mod floats;
mod overrides;
mod support;
pub(crate) use overrides::{apply_overrides, Overrides};
pub(crate) mod probe;
mod sens_rc;
pub(crate) use sens_rc::SensRc;
mod trial;
#[cfg(all(test, unix))]
pub(crate) mod trial_audit;
pub(crate) use trial::TrialCircuit;
mod typed;
use crate::{cards::SourceMode, compile, devices::Observer, source_text, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::io::Write as _;
use std::{
    borrow::Cow,
    fmt,
    path::{Path, PathBuf},
    sync::{Arc, Mutex, OnceLock},
    time::{Duration, Instant},
};
pub(crate) use typed::TypedLaw;
use zams_osdi::diagnostic_path;
use zams_solve::{linear::SparseFactor, Circuit, Node, SpiceDeck};
use zams_vams::Diagnostic;

pub(crate) fn vams_diagnostics(path: &Path, diagnostics: Vec<Diagnostic>) -> String {
    diagnostics
        .into_iter()
        .map(|d| vams_diagnostic(path, d))
        .collect::<Vec<_>>()
        .join("\n")
}

fn vams_diagnostic(path: &Path, d: Diagnostic) -> String {
    format!(
        "{}:{}:{}: {} [{}]",
        path.display(),
        d.span.line,
        d.span.col,
        d.message,
        d.code
    )
}

/// Preserve the case of island qualifiers while parsing a voltage expression.
/// Map probes and POR also allow a bare node.
pub(super) fn voltage_terminals(label: &str) -> Result<(&str, Option<&str>)> {
    let label = label.trim();
    let args = if let Some(args) = label
        .strip_prefix("v(")
        .or_else(|| label.strip_prefix("V("))
    {
        args.strip_suffix(')')
            .ok_or_else(|| format!("expected V(node[,ref]), missing ')' in {label:?}"))?
    } else if label.contains(',') {
        return Err(format!("expected V(node[,ref]), got {label:?}").into());
    } else {
        label
    };
    probe::arguments(args, false)
        .map_err(|e| format!("expected V(node[,ref]), got {label:?}: {e}").into())
}

#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum Probe {
    /// Canonical observable label, bound by the waveform or bias sampler.
    Device(String),
    Voltage(String),
    Current(String),
}

impl Probe {
    // RAW uses a comma-separated voltage label for a differential field.
    // Keep that same label for CSV and XWF, but resolve and protect both nodes.
    pub(super) fn waveform(label: &str) -> Result<Probe> {
        if label.contains('@') {
            use crate::wave::raw::Observable;
            return Ok(match Observable::parse(label)? {
                Observable::Voltage(name) => Probe::Voltage(name),
                Observable::Branch(name) => Probe::Current(name),
                device @ Observable::Device { .. } => Probe::Device(device.canonical_name()),
            });
        }
        if label.contains(',') {
            let (p, n) = crate::deck::voltage_terminals(label)?;
            if let Some(n) = n {
                return Ok(Probe::Voltage(format!("{p},{n}").to_ascii_lowercase()));
            }
        }
        Probe::parse(label)
    }

    pub(super) fn parse(label: &str) -> Result<Self> {
        let (probe, reference) = Self::parse_pair(label)?;
        if reference.is_some() {
            return Err(format!(
                "differential --probe {label:?} is unsupported here, expected v(node) or i(branch)"
            )
            .into());
        }
        Ok(probe)
    }

    pub(crate) fn parse_pair(label: &str) -> Result<(Self, Option<String>)> {
        let expected =
            || format!("invalid --probe {label:?}: expected v(node), v(node,ref) or i(branch)");
        let (kind, args) = label
            .trim()
            .strip_suffix(')')
            .and_then(|s| s.split_once('('))
            .ok_or_else(expected)?;
        let current = match kind {
            "v" | "V" => false,
            "i" | "I" => true,
            _ => return Err(expected().into()),
        };
        let (name, reference) = probe::arguments(args, current)
            .map_err(|e| format!("invalid --probe {label:?}: {e}"))?;
        let name = name.to_ascii_lowercase();
        let probe = if current {
            Self::Current(name)
        } else {
            Self::Voltage(name)
        };
        Ok((probe, reference.map(str::to_ascii_lowercase)))
    }

    /// Render a wrdata expression without changing the public probe label.
    pub(super) fn ngspice_expression(
        &self,
        deck: &LoadedDeck,
        node: Node,
        hierarchy: &crate::front::ReferenceHierarchy,
    ) -> Result<String> {
        let (kind, mut vector) = match self {
            // ngspice names device vectors directly, even when the public
            // column carries a current or voltage wrapper.
            Self::Device(label) => {
                let name = label
                    .strip_prefix("i(")
                    .or_else(|| label.strip_prefix("v("))
                    .and_then(|s| s.strip_suffix(')'))
                    .unwrap_or(label);
                return Ok(name.to_owned());
            }
            _ if node == zams_solve::GROUND => return Ok("0*time".into()),
            Self::Voltage(name) => ('v', crate::spice_spelling(deck.node_name(name)?)),
            Self::Current(name) => ('i', hierarchy.current(deck.element_name(name)?)),
        };
        if !vector
            .chars()
            .all(|c| c.is_ascii_alphanumeric() || "._".contains(c))
        {
            vector = format!(r#""{vector}""#);
        }
        Ok(format!("{kind}({vector})"))
    }
}

impl fmt::Display for Probe {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Device(label) => f.write_str(label),
            Self::Voltage(name) => write!(f, "v({name})"),
            Self::Current(name) => write!(f, "i({name})"),
        }
    }
}

// Workers cache their own networks and builders. All native handles and
// their receipt checks belong to the plan that loads them.
#[derive(Default)]
pub struct ModelCache {
    pub builder: Arc<Mutex<zams_solve::DeckModelCache>>,
    networks: crate::touchstone::Cache,
}

// Keep each receipt paired with its load path, including on worker cache hits.
pub(super) struct LibraryRequest {
    pub path: PathBuf,
    pub expected: Option<String>,
}

impl LibraryRequest {
    pub fn from_sidecar(path: &Path, required: bool) -> Result<Self> {
        let sidecar = path.with_added_extension("sha256");
        let expected =
            match source_text::read_bounded_regular_string(&sidecar, source_text::MAX_CONFIG_BYTES)
            {
                Ok(text) => Some(text.trim_end().to_owned()),
                Err(e) if !required && e.kind() == std::io::ErrorKind::NotFound => None,
                Err(e) => {
                    return Err(
                        format!("cannot verify OSDI {}: {e}", diagnostic_path(&sidecar)).into(),
                    )
                }
            };
        Ok(Self {
            path: path.into(),
            expected,
        })
    }

    pub fn check(&self, library: &zams_osdi::OsdiLibrary) -> Result<()> {
        if let Some(expected) = &self.expected {
            if library.sha256() != Some(expected.as_str()) {
                return Err(
                    format!("OSDI SHA-256 mismatch for {}", diagnostic_path(&self.path)).into(),
                );
            }
        }
        Ok(())
    }
}

// Keep the owner separate from the display text. A label can contain
// dots or spell the name of an unrelated device or anonymous source.
#[derive(Clone, Eq, PartialEq, Ord, PartialOrd)]
pub(crate) struct Contributor {
    pub name: String,
    typed_instance: Option<String>,
    explicit: bool,
}

impl Contributor {
    pub fn element(name: String) -> Self {
        Self {
            name,
            typed_instance: None,
            explicit: false,
        }
    }

    pub fn group(&self, deck: &LoadedDeck, mode: &str) -> String {
        if let Some(path) = &self.typed_instance {
            return match mode {
                "instance" => path.clone(),
                "subckt" => "(top)".into(),
                _ => "(devices)".into(),
            };
        }
        crate::analysis::groups::key(deck, mode, &self.name)
    }
}

// Assembly index and contributor names for the bound typed device.
pub(super) struct TypedNoise {
    pub index: usize,
    pub name: String,
    pub contributors: BTreeMap<String, Contributor>,
}

impl TypedNoise {
    pub fn label<'a>(&'a self, source: &'a str) -> &'a str {
        self.contributors
            .get(source)
            .map_or(source, |owner| &owner.name)
    }
}

#[derive(PartialEq)]
pub(super) struct DcList {
    pub source: String,
    pub label: String,
    pub values: Vec<f64>,
    pub parameter: bool,
}

pub(crate) enum TransientProbes {
    Batch,
    Scalar,
    Full(OnceLock<usize>),
    Verify(OnceLock<Option<crate::wave::raw::PublicState>>),
}

pub struct LoadedDeck {
    hspice: bool,
    pub(crate) info: Option<crate::analysis::info::Request>,
    pub geometry_scale: f64,
    pub(crate) selected_cells: Vec<crate::front::BinCell>,
    pub instance_cells: BTreeMap<String, String>,
    probe_tnom: BTreeMap<String, f64>,
    pub(crate) stitched: crate::rc::stitch::Origins,
    pub rc_range: std::sync::OnceLock<std::ops::Range<usize>>,
    pub(crate) saves: crate::cards::SaveSet,
    pub base: SpiceDeck,
    /// Library verification, PDK resolution and loading during elaboration.
    pub osdi_load: Duration,
    /// Verified handles in the same order as the deck's native library paths.
    pub osdi_libraries: Vec<Arc<zams_osdi::OsdiLibrary>>,
    pub uic: bool,
    pub(super) line_domain: crate::mtline::Domain,
    pub(crate) rf: crate::rf::Deck,
    // These describe the element arguments. Keep them out of the
    // non-element state compared by design and optimization stencils.
    pub sensitivity_nominals: BTreeMap<String, (f64, f64)>,
    pub(super) nports: Vec<crate::touchstone::Bound>,
    pub(crate) typed: Vec<(Arc<TypedLaw>, PathBuf)>,
    pub(crate) four: Vec<crate::four::Request>,
    pub(crate) soa: Vec<crate::soa::Monitor>,
    pub measures: Vec<crate::measure::Measure>,
    pub inputs: BTreeSet<std::path::PathBuf>,
    pub(super) extra: Vec<crate::devices::LocatedExtra>,
    coupled_windings: BTreeMap<String, f64>,
    periodic_stb: bool,
    linearize_sources: bool,
    pub parasitics: Option<Arc<crate::rc::Network>>,
    sens_rc: Option<Arc<SensRc>>,
    cache: Arc<Mutex<zams_solve::DeckModelCache>>,
    aliases: BTreeMap<String, String>,
    display_names: OnceLock<BTreeMap<String, String>>,
    spice_spellings: OnceLock<BTreeMap<String, String>>,
    probe_index: OnceLock<zams_solve::Result<ProbeIndex>>,
    pub(crate) device_index: OnceLock<crate::analysis::op::DeviceIndex>,
    pub(crate) op_bias: OnceLock<crate::analysis::op::AcBias>,
    pub(crate) transient_probes: Option<TransientProbes>,
    pub(crate) grids: BTreeMap<String, crate::spectre::FrequencyGrid<f64>>,
    pub coordinates: BTreeMap<String, f64>,
    pub(crate) dc_list: Option<DcList>,
    pub standalone_dc_table: bool,
    current_multipliers: BTreeMap<String, f64>,
}
impl std::ops::Deref for LoadedDeck {
    type Target = SpiceDeck;
    fn deref(&self) -> &SpiceDeck {
        &self.base
    }
}
impl std::ops::DerefMut for LoadedDeck {
    fn deref_mut(&mut self) -> &mut SpiceDeck {
        &mut self.base
    }
}
// AC clauses have already been separated. A DC prefix followed by a
// waveform still drives the transient circuit and cannot be swept as DC.
pub(super) fn dc_source_value(args: &[String]) -> Option<f64> {
    let value = match args {
        [value] => value,
        [dc, value] if dc.eq_ignore_ascii_case("dc") => value,
        _ => return None,
    };
    crate::expr::scalar(value).ok()
}

pub(super) fn first_numeric(card: &zams_solve::ModelCard, key: &str) -> Option<f64> {
    card.numeric.iter().find(|(k, _)| k == key).map(|(_, v)| *v)
}

// Built-in MOS1 and BSIM4 stamps consume no OSDI slots. In mixed decks
// the next loaded device must retain its own OP variables and trial edits.
pub fn osdi_instance(deck: &LoadedDeck, e: &zams_solve::SpiceElement) -> bool {
    if !matches!(e.kind, 'm' | 'n') {
        return false;
    }
    let Some(card) = e.args.first().and_then(|name| deck.models.get(name)) else {
        return true;
    };
    !(e.kind == 'm' && card.is_mos1() || deck.builtin_bsim4(card))
}

// A flat card ordinal addresses elements and AC metadata. Only native
// devices consume OSDI slots, in the order chosen by the circuit builder.
#[derive(Clone, Copy)]
pub(crate) struct CardIdx(usize);

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub(crate) struct OsdiIdx(usize);

impl OsdiIdx {
    pub(crate) fn index(self) -> usize {
        self.0
    }
}

pub(crate) struct OsdiSlots {
    by_card: Vec<Option<OsdiIdx>>,
    by_slot: Vec<CardIdx>,
}

impl OsdiSlots {
    pub(crate) fn get(&self, card: CardIdx) -> Option<OsdiIdx> {
        self.by_card[card.0]
    }

    pub(crate) fn is_empty(&self) -> bool {
        self.by_slot.is_empty()
    }

    pub(crate) fn len(&self) -> usize {
        self.by_slot.len()
    }

    pub(crate) fn element<'a>(
        &self,
        deck: &'a LoadedDeck,
        slot: OsdiIdx,
    ) -> &'a zams_solve::SpiceElement {
        &deck.elements()[self.by_slot[slot.0].0]
    }
}

impl LoadedDeck {
    pub(crate) fn cards(&self) -> impl Iterator<Item = (CardIdx, &zams_solve::SpiceElement)> {
        self.elements()
            .iter()
            .enumerate()
            .map(|(i, e)| (CardIdx(i), e))
    }

    pub(crate) fn osdi_assembly(
        &self,
    ) -> impl Iterator<Item = (OsdiIdx, CardIdx, &zams_solve::SpiceElement)> {
        self.assembly_order()
            .into_iter()
            .filter(|(_, e)| osdi_instance(self, e))
            .enumerate()
            .map(|(slot, (card, e))| (OsdiIdx(slot), CardIdx(card), e))
    }

    pub(crate) fn osdi_slots(&self) -> OsdiSlots {
        let mut by_card = vec![None; self.elements().len()];
        let mut by_slot = Vec::new();
        if self.elements().iter().any(|e| osdi_instance(self, e)) {
            for (slot, card, _) in self.osdi_assembly() {
                by_card[card.0] = Some(slot);
                by_slot.push(card);
            }
        }
        OsdiSlots { by_card, by_slot }
    }
}

/// Index names per elaboration. Solver row numbers belong to the individual
/// circuit and can change across sweep points or worker builds.
#[derive(Default)]
struct ProbeIndex {
    nodes: ProbePaths,
    branches: ProbePaths,
}

fn extra_pins(device: &crate::devices::Extra) -> impl Iterator<Item = &String> {
    use crate::devices::Extra::*;
    let pins = match device {
        FileSource { pins: [p, n], .. }
        | CurrentSwitch { pins: [p, n], .. }
        | Linear { p, n, .. }
        | Behavior { p, n, .. } => [Some(p), Some(n), None, None],
        Laplace {
            p,
            n,
            input: [a, b],
            ..
        } => [Some(p), Some(n), Some(a), Some(b)],
        Mos1(pins, ..) => pins.each_ref().map(Some),
        _ => [None; 4],
    };
    pins.into_iter().flatten()
}

impl ProbeIndex {
    fn new(deck: &LoadedDeck) -> zams_solve::Result<Self> {
        let mut index = Self::default();
        for name in deck.aliases.keys() {
            index.branches.insert(name)?;
        }
        index.nodes.shared.push(deck.terminal_names()?);
        if let Some(net) = &deck.parasitics {
            index.nodes.shared.push(net.arena());
        }
        deck.try_visit_paths(|branch, name| {
            if branch {
                index.branches.insert(name)?;
            } else if name.contains('%') {
                index.nodes.insert(name)?;
            }
            Ok::<_, zams_api::AmsError>(())
        })?;
        for port in &deck.rf.ports {
            index.branches.insert(&port.name)?;
            for pin in &port.pins {
                index.nodes.insert(pin)?;
            }
        }
        // Extra stamps can introduce terminals absent from primitive cards.
        for (device, _) in &deck.extra {
            if let Some(name) = device.branch_name().or_else(|| device.mos1_name()) {
                index.branches.insert(name)?;
            }
            for pin in extra_pins(device) {
                index.nodes.insert(pin)?;
            }
        }
        Ok(index)
    }
}

#[derive(Clone, Default)]
struct ProbePaths {
    canonical: zams_solve::NameArena,
    shared: Vec<Arc<zams_solve::NameArena>>,
    escaped: BTreeMap<String, Vec<String>>,
}

impl ProbePaths {
    fn insert(&mut self, name: &str) -> zams_solve::Result<()> {
        if !name.contains(['.', '%']) || self.canonical.contains_key(name) {
            return Ok(());
        }
        if name.contains('%') {
            self.escaped
                .entry(Self::key(name))
                .or_default()
                .push(name.to_owned());
        }
        self.canonical.intern(name)?;
        Ok(())
    }

    // A component may be printed or escaped, even when a literal percent
    // introduces another escape (e.g. %252e). Fold all levels only to group
    // candidates. spice_name still checks each component and diagnoses ties.
    fn key(name: &str) -> String {
        let mut parts = name.split('%');
        let mut key = parts.next().unwrap().to_owned();
        for part in parts {
            let part = part.trim_start_matches("25");
            if let Some(rest) = part.strip_prefix("2e") {
                key.push('.');
                key.push_str(rest);
            } else {
                key.push('%');
                key.push_str(part);
            }
        }
        key
    }

    fn find(&self, name: &str) -> Result<Option<&str>> {
        let requested = crate::cards::lowercase(name);
        for arena in std::iter::once(&self.canonical).chain(self.shared.iter().map(Arc::as_ref)) {
            if let Some(&id) = arena.get(&requested) {
                return Ok(Some(arena.name(id)));
            }
        }
        if let Some(paths) = self.escaped.get(&Self::key(&requested)) {
            return crate::spice_name(paths.iter(), &requested);
        }
        Ok(None)
    }

    fn lookup<'a>(&'a self, name: &'a str) -> Result<&'a str> {
        Ok(self.find(name)?.unwrap_or(name))
    }

    // ngspice prefixes subcircuit devices with their type. Bind the path
    // before inspecting the leaf, since literal dots can occur in either.
    fn device_alias(&self, name: &str) -> Result<Option<&str>> {
        let Some((kind, path)) = name.split_once('.') else {
            return Ok(None);
        };
        if !matches!(
            kind,
            "v" | "V" | "i" | "I" | "r" | "R" | "l" | "L" | "e" | "E" | "h" | "H" | "b" | "B"
        ) || !path.starts_with(['x', 'X'])
        {
            return Ok(None);
        }
        Ok(self.find(path)?.filter(|bound| {
            bound.rsplit_once('.').is_some_and(|(_, leaf)| {
                leaf.get(..1).is_some_and(|s| s.eq_ignore_ascii_case(kind))
            })
        }))
    }
}

impl LoadedDeck {
    // These analyses rebuild the model from element cards. Global shunts
    // are added later by the circuit builder and have no corresponding card.
    pub(crate) fn reject_global_shunts(&self, analysis: &str) -> Result<()> {
        for key in ["rshunt", "cshunt"] {
            if let Some(value) = self.options.get(key) {
                if key == "rshunt" || crate::expr::scalar(value)? != 0. {
                    return Err(format!("{analysis} does not support .options {key}").into());
                }
            }
        }
        Ok(())
    }

    /// XWF2 keeps operating temperature alongside the other run coordinates.
    /// An alter can introduce a temperature after the first run's header.
    pub(crate) fn wave_temperature(&self) -> Result<Option<f64>> {
        match self.options.get("temp") {
            Some(v) => crate::expr::scalar(v).map(Some),
            None => Ok(self.coordinates.contains_key("alter").then_some(27.)),
        }
    }

    /// The design pullback handles flat element arguments separately. Compare
    /// everything else that was bound from the parameter environment, excluding
    /// sweep coordinates, bin lookup dimensions, caches and library handles.
    pub(crate) fn same_non_element_state(&self, other: &Self) -> bool {
        self.base.same_non_element_state(&other.base)
            && self.extra == other.extra
            && self.coupled_windings == other.coupled_windings
            && self.current_multipliers == other.current_multipliers
            && self.aliases == other.aliases
            && self.hspice == other.hspice
            && self.uic == other.uic
            && self.line_domain == other.line_domain
            && self.periodic_stb == other.periodic_stb
            && self.rf == other.rf
            && self.grids == other.grids
            && self.dc_list == other.dc_list
            && self.standalone_dc_table == other.standalone_dc_table
            && self.inputs == other.inputs
            && self.saves == other.saves
            && self.four == other.four
            && self.soa == other.soa
            && self.measures == other.measures
            // Opaque model bindings cannot certify an element-only change.
            && self.nports.is_empty() && other.nports.is_empty()
            && self.typed.is_empty() && other.typed.is_empty()
            && self.sens_rc.is_none() && other.sens_rc.is_none()
            && match (&self.parasitics, &other.parasitics) {
                (Some(a), Some(b)) => a.same_stamps(b),
                (None, None) => true,
                _ => false,
            }
    }

    pub fn osdi_warnings(&self, transient: bool) -> impl Iterator<Item = String> + '_ {
        self.osdi_libraries
            .iter()
            .flat_map(|lib| lib.model_info())
            .flat_map(move |info| crate::native::extension_warnings(info, transient))
    }

    pub fn name<'a>(&'a self, name: &'a str) -> &'a str {
        self.aliases
            .get(crate::cards::lowercase(name).as_ref())
            .map_or(name, String::as_str)
    }
    pub(crate) fn element_names(&self) -> impl Iterator<Item = &String> {
        let extra = self
            .extra
            .iter()
            .filter_map(|(device, _)| device.branch_name().or_else(|| device.mos1_name()));
        self.elements().iter().map(|e| &e.name).chain(extra)
    }
    pub(crate) fn spectre_mos1_names(&self) -> impl Iterator<Item = &str> {
        self.extra
            .iter()
            .filter_map(|(device, _)| device.mos1_name().map(String::as_str))
    }
    // Keep compact hierarchies intact for simple names. Only paths need
    // translation before the circuit's own node and branch lookups.
    fn probe_index(&self) -> zams_solve::Result<&ProbeIndex> {
        self.probe_index
            .get_or_init(|| ProbeIndex::new(self))
            .as_ref()
            .map_err(Clone::clone)
    }
    pub fn element_name<'a>(&'a self, name: &'a str) -> Result<&'a str> {
        if !name.contains(['.', '%']) {
            return Ok(self.name(name));
        }
        let branches = &self.probe_index()?.branches;
        // A real element with the full spelling takes precedence.
        let public = match branches.find(name)? {
            Some(full) => full,
            None => branches.device_alias(name)?.unwrap_or(name),
        };
        Ok(self.name(public))
    }
    pub fn save_currents(&self) -> bool {
        self.options
            .get("savecurrents")
            .is_some_and(|v| v == "true")
    }

    pub(crate) fn default_probes(&self, circuit: &Circuit) -> Vec<Probe> {
        let mut probes = crate::wave::raw::defaults(self, circuit);
        if let Some(net) = &self.parasitics {
            let count = probes.len();
            probes.extend(
                net.bound_nets()
                    .into_iter()
                    .filter_map(|name| self.default_voltage(circuit, name)),
            );
            // A device omitted from the extraction may still use the net.
            if probes.len() != count {
                probes.sort_unstable();
                probes.dedup();
            }
        }
        probes
    }

    // Only the assembled circuit knows which devices have a named current
    // unknown (for example, a switch with switch=branch). Device probes have
    // no branch and use GROUND as the unused slot. Keep public names
    // in stable order even when lowering separates primitives and extra stamps.
    pub fn saved_currents(&self, circuit: &Circuit) -> Vec<(Probe, Node)> {
        if !self.save_currents() {
            return Vec::new();
        }
        let mut saved: Vec<_> = self
            .element_names()
            .filter_map(|name| {
                let node = circuit.branch(name)?;
                Some((self.waveform_branch(name).to_ascii_lowercase(), node))
            })
            .collect::<BTreeMap<_, _>>()
            .into_iter()
            .map(|(name, node)| (Probe::Current(name), node))
            .collect();
        let mos: &[&str] = &["id", "ig", "is", "ib"];
        let slots = self.osdi_slots();
        let ordinary = self.cards().filter_map(|(card, e)| {
            if let Some(slot) = slots.get(card) {
                let info = circuit.osdi_model_info(slot.index());
                if !info.is_some_and(crate::analysis::op::mos_outputs) {
                    return None;
                }
            } else if !matches!(e.kind, 'm' | 'n') {
                return Some((
                    e.name.as_str(),
                    e.kind,
                    crate::analysis::op::junction_currents(e.kind)?,
                ));
            }
            Some((e.name.as_str(), e.kind, mos))
        });
        for (name, kind, pins) in
            ordinary.chain(self.spectre_mos1_names().map(|name| (name, 'm', mos)))
        {
            if let Some(TransientProbes::Verify(inputs)) = &self.transient_probes {
                if inputs
                    .get_or_init(|| crate::wave::raw::PublicState::new(self, circuit))
                    .is_none()
                {
                    let _ = writeln!(std::io::stderr(), "warning: --verify-ngspice omits implicit device currents because public probes do not cover private solution nodes");
                    break;
                }
            }
            let name = crate::analysis::op::raw_device_name(self, name, kind);
            for param in pins {
                saved.push((
                    Probe::Device(format!("@{name}[{param}]")),
                    zams_solve::GROUND,
                ));
            }
        }
        saved
    }
    pub fn node_name<'a>(&'a self, name: &'a str) -> Result<&'a str> {
        if self.hspice && crate::cards::commercial::hspice_ground(name) {
            return Ok("0");
        }
        if !name.contains(['.', '%']) {
            return Ok(name);
        }
        self.probe_index()?.nodes.lookup(name)
    }
    // Keep component escapes in the canonical probe name, including for
    // public aliases. Waveform labels can shorten unambiguous leaf names.
    pub fn probe_name<'a>(&'a self, name: &'a str) -> &'a str {
        self.display_names
            .get_or_init(|| {
                let mut names = BTreeMap::new();
                for (public, internal) in &self.aliases {
                    // Preserve the first public name in alias order.
                    names
                        .entry(internal.clone())
                        .or_insert_with(|| public.clone());
                }
                names
            })
            .get(name)
            .map_or(name, String::as_str)
    }
    pub fn display_name<'a>(&'a self, name: &'a str) -> &'a str {
        let label = self.probe_name(name);
        if label != name
            || !(name.contains('%') || name.contains(crate::cards::parasitics::PRIVATE_TAG))
        {
            return label;
        }
        // Print literal SPICE components in reports only when the label
        // still selects this element. Leave ambiguous paths escaped.
        self.spice_spellings
            .get_or_init(|| {
                let mut names = BTreeMap::new();
                for internal in self.element_names().filter(|s| s.contains('%')) {
                    let public = crate::spice_spelling(internal);
                    if self.element_name(&public).is_ok_and(|id| id == internal) {
                        names.insert(internal.clone(), public);
                    }
                }
                self.loss_spellings(&mut names);
                names
            })
            .get(name)
            .map_or(name, String::as_str)
    }
    // Both losses share the principal's physical card. Include the instance
    // path because repeated cells can even have identical external pins.
    fn loss_spellings(&self, names: &mut BTreeMap<String, String>) {
        fn split(name: &str) -> (&str, &str) {
            name.rsplit_once('.').unwrap_or(("", name))
        }
        let losses: BTreeMap<_, _> = self
            .elements()
            .iter()
            .filter(|r| r.kind == 'r')
            .filter_map(|r| {
                let axis = crate::cards::parasitics::loss_parameter(r)?;
                let loc = r.location.as_ref()?;
                let (scope, local) = split(&r.name);
                Some(((&loc.file, loc.line, scope, axis), (r, local)))
            })
            .collect();
        if losses.is_empty() {
            return;
        }
        let mut bind = |owner: &str, pins: &[String], origin: &Option<zams_solve::SourceLine>| {
            let Some(loc) = origin else { return };
            let (scope, local) = split(owner);
            for (axis, pin) in [("rser", &pins[0]), ("rpar", &pins[1])] {
                let key = (&loc.file, loc.line, scope, axis);
                let Some(&(r, resistor)) = losses.get(&key) else {
                    continue;
                };
                // Cp and Rp share a generated tag and both external pins.
                // The parallel capacitor is a sibling, never the principal.
                if r.nodes.get(1) != Some(pin)
                    || local.strip_prefix('c') == resistor.strip_prefix('r')
                {
                    continue;
                }
                let label = names
                    .get(owner)
                    .map_or_else(|| self.probe_name(owner), String::as_str);
                names.insert(r.name.clone(), format!("{label}.{axis}"));
            }
        };
        for e in self
            .elements()
            .iter()
            .filter(|e| matches!(e.kind, 'c' | 'l' | 'v'))
        {
            bind(&e.name, &e.nodes, &e.location);
        }
        // A voltage source can be routed outside SpiceDeck.
        for port in &self.rf.ports {
            bind(&port.name, &port.pins, &port.origin);
        }
        for (extra, origin) in &self.extra {
            if let crate::devices::Extra::FileSource { name, pins, .. } = extra {
                bind(name, pins, origin);
            }
        }
    }
    pub(super) fn independent_sources(&self) -> impl Iterator<Item = (&str, bool, &[String])> {
        self.elements()
            .iter()
            .filter(|e| matches!(e.kind, 'v' | 'i'))
            .map(|e| (e.name.as_str(), e.kind == 'v', e.nodes.as_slice()))
            .chain(
                self.rf
                    .ports
                    .iter()
                    .filter(|p| p.source_ac.is_some())
                    .map(|p| (p.name.as_str(), true, p.pins.as_slice())),
            )
            .chain(self.extra.iter().filter_map(|(extra, _)| match extra {
                crate::devices::Extra::FileSource {
                    name,
                    voltage,
                    pins,
                    ..
                } => Some((name.as_str(), *voltage, pins.as_slice())),
                _ => None,
            }))
    }

    fn independent_source(&self, local: &str) -> Result<Option<&str>> {
        let name = self.element_name(local)?;
        Ok(self
            .independent_sources()
            .map(|(source, _, _)| source)
            .chain(self.rf.ports.iter().map(|p| p.name.as_str()))
            .find(|source| source.eq_ignore_ascii_case(name)))
    }

    pub fn check_tf(&self, circuit: &Circuit) -> Result<()> {
        let tf = self.tf.as_ref().ok_or("tf requires a .tf card")?;
        circuit.xf_source(&tf.input)?;
        if let zams_solve::SensOutput::Current(name) = &tf.output {
            circuit
                .xf_source(name)
                .map_err(|_| ".tf current output requires an independent voltage source")?;
        }
        tf.output.resolve(circuit)?;
        Ok(())
    }

    pub fn has_dc_source(&self, local: &str) -> Result<bool> {
        Ok(self.independent_source(local)?.is_some())
    }
    pub fn set_dc_start(&mut self) -> Result<()> {
        if let Some(list) = &self.dc_list {
            let &start = list
                .values
                .first()
                .ok_or("expected at least one .dc list value")?;
            return self.set_dc_source(&list.source.clone(), start);
        }
        if let Some(inner) = self.dc.clone() {
            self.set_dc_source(&inner.source, inner.start)?;
        }
        if let Some(outer) = self.dc2.clone() {
            self.set_dc_source(&outer.source, outer.start)?;
        }
        Ok(())
    }
    pub(super) fn current_multiplier(&self, source: &str) -> Option<f64> {
        if self.current_multipliers.is_empty() {
            return None;
        }
        self.current_multipliers
            .get(source)
            .or_else(|| self.current_multipliers.get(&source.to_ascii_lowercase()))
            .copied()
    }

    // File sources are registered outside SpiceDeck. Native sources only
    // need conversion here if the solver replaces the aggregate bias.
    fn bias_scale(&self, source: &str) -> Option<f64> {
        let m = self.current_multiplier(source)?;
        (!crate::front::solver_scales_current_bias() || self.extra.iter().any(|(e, _)| {
            matches!(e,
                crate::devices::Extra::FileSource { name, .. } if name.eq_ignore_ascii_case(source)
            )
        }))
        .then_some(m)
    }

    pub fn source_bias<'a>(&self, source: &'a str, value: f64) -> (&'a str, f64) {
        (source, self.bias_scale(source).map_or(value, |m| value * m))
    }

    pub fn solver_axis<'a>(&self, axis: &'a zams_solve::DcSweep) -> Cow<'a, zams_solve::DcSweep> {
        let Some(scale) = self.bias_scale(&axis.source) else {
            return Cow::Borrowed(axis);
        };
        Cow::Owned(zams_solve::DcSweep {
            source: axis.source.clone(),
            start: axis.start * scale,
            stop: axis.stop * scale,
            step: axis.step * scale,
        })
    }

    pub fn set_dc_source(&mut self, name: &str, value: f64) -> Result<()> {
        self.set_source_bias(name, value, false)
    }

    pub(super) fn set_hb_source(&mut self, name: &str, value: f64) -> Result<()> {
        self.set_source_bias(name, value, true)
    }

    fn set_source_bias(&mut self, name: &str, value: f64, hb: bool) -> Result<()> {
        self.op_bias.take();
        let name = self.element_name(name)?.to_owned();
        let (_, value) = self.source_bias(&name, value);
        if let Some(port) = self.rf.drive_port(&name) {
            if !value.is_finite() {
                return Err("invalid DC source value".into());
            }
            port.dc = value;
            return Ok(());
        }
        // Port drives have only a DC bias and an optional AC phasor. For
        // ordinary HB sources the solver must also edit the SIN offset.
        if hb {
            return Ok(self.base.set_hb_source(&name, value)?);
        }
        for (extra, _) in &mut self.extra {
            if let crate::devices::Extra::FileSource {
                name: source, dc, ..
            } = extra
            {
                if source.eq_ignore_ascii_case(&name) {
                    if !value.is_finite() {
                        return Err("invalid DC source value".into());
                    }
                    *dc = Some(value);
                    return Ok(());
                }
            }
        }
        Ok(self.base.set_dc_source(&name, value)?)
    }
    /// Finish binding before an analysis starts. A voltage clamp or a dependent
    /// feedback law can defeat a structurally possible match in the source IR.
    pub fn circuit(&self) -> Result<Circuit> {
        self.finish_circuit(self.builder()?)
    }

    pub fn assertion_circuit(&self) -> Result<Circuit> {
        if self.transient_probes.is_some() && self.line_domain == crate::mtline::Domain::Transient {
            return self.circuit();
        }
        let (builder, _) = self.assemble(false, None, Some(Observer::Assertions))?;
        self.finish_circuit(builder)
    }

    pub fn sensitivity_circuit(&self) -> Result<Circuit> {
        let (builder, _) = self.assemble(false, None, Some(Observer::Sensitivity))?;
        self.finish_circuit(builder)
    }

    pub fn finish_circuit(&self, builder: zams_solve::CircuitBuilder) -> Result<Circuit> {
        self.finish_circuit_at(builder, 0.)
    }

    pub fn finish_circuit_at(
        &self,
        builder: zams_solve::CircuitBuilder,
        time: f64,
    ) -> Result<Circuit> {
        let mut circuit = builder.build()?;
        if !self.uic {
            self.validate_feedback_dc(&mut circuit, time)?;
        }
        Ok(circuit)
    }

    pub fn validate_feedback_dc(&self, circuit: &mut Circuit, time: f64) -> Result<()> {
        self.check_feedback_dc(|| {
            let bias = self
                .resistances(circuit)?
                .operating_point(circuit, time, None, None)?;
            Self::factor_dc(circuit, time, &bias)
        })
    }

    fn check_feedback_dc(&self, check: impl FnOnce() -> Result<()>) -> Result<()> {
        if let Some((path, (site, operator))) = self
            .typed
            .iter()
            .find_map(|(law, path)| law.dc_feedback_site().map(|site| (path, site)))
        {
            check().map_err(|e| format!(
                "{}:{}:{}: cannot establish closed-loop {operator} DC operating point (open loop or DC-singular circuit): {e}",
                path.display(), site.line, site.col))?;
        }
        Ok(())
    }

    fn factor_dc(circuit: &Circuit, time: f64, bias: &[f64]) -> Result<()> {
        let (flow, _) = circuit.jacobians(time, bias)?;
        Ok(SparseFactor::analyze(&flow)?.factor(&flow)?)
    }

    pub(crate) fn resistor_values(
        &self,
        selected: impl Fn(&zams_solve::SourceLine) -> bool,
    ) -> impl Iterator<Item = (&zams_solve::SourceLine, &str, f64)> {
        self.elements().iter().filter_map(move |element| {
            let site = element.location.as_ref()?;
            if element.kind != 'r' || !selected(site) {
                return None;
            }
            let value = crate::expr::scalar(element.args.first()?).ok()?;
            Some((site, element.name.as_str(), value))
        })
    }

    // Ordinary SPICE simulations allow jumpers and active conductances.
    // Diagnostic callers can require passive R cards at selected source sites.
    pub(crate) fn check_passive_resistors(
        &self,
        selected: impl Fn(&zams_solve::SourceLine) -> bool,
    ) -> Result<()> {
        for (site, name, value) in self.resistor_values(selected) {
            if value <= 0. {
                return Err(format!(
                    "{site}: invalid device parameter for {name}: expected positive resistance"
                )
                .into());
            }
        }
        Ok(())
    }

    pub fn resistances(
        &self,
        circuit: &Circuit,
    ) -> Result<crate::devices::resistance::Resistances> {
        crate::devices::resistance::Resistances::bind(&self.extra, circuit)
    }

    pub fn check_swept_bias(&self, circuit: &Circuit, bias: &[f64]) -> Result<()> {
        self.check_feedback_dc(|| Self::factor_dc(circuit, 0., bias))
    }

    pub fn builder(&self) -> Result<zams_solve::CircuitBuilder> {
        Ok(self.assemble(false, None, None)?.0)
    }

    pub fn builder_from(&self, base: &SpiceDeck) -> Result<zams_solve::CircuitBuilder> {
        let mut builder = self.base_builder(base, None)?;
        self.stamp_typed(&mut builder, false, false)?;
        Ok(builder)
    }

    pub(crate) fn noise_circuit(&self) -> Result<(Circuit, Option<TypedNoise>)> {
        let (builder, noise) = self.assemble(true, None, None)?;
        Ok((self.finish_circuit(builder)?, noise))
    }

    pub(crate) fn assemble(
        &self,
        capture_noise: bool,
        channels: Option<&mut Vec<crate::rf::NoiseChannel>>,
        observer: Option<crate::devices::Observer<'_>>,
    ) -> Result<(zams_solve::CircuitBuilder, Option<TypedNoise>)> {
        let mut builder = self.base_builder_with_observer(&self.base, channels, observer, false)?;
        // Check the selected point, after includes, guards and subcircuit expansion.
        // Ground-only elements need no unknowns, and a parameter measurement
        // can legitimately run without devices. Keep compact hierarchies lazy.
        if self.element_kinds().next().is_none()
            && self.extra.is_empty()
            && self.rf.ports.is_empty()
            && self.rf.lines.is_empty()
            && self.nports.is_empty()
            && self.parasitics.is_none()
            && self.sens_rc.is_none()
            && self.typed.is_empty()
            && self.measures.is_empty()
        {
            return Err("deck contains no circuit elements".into());
        }
        let noise = self.stamp_typed(&mut builder, capture_noise, false)?;
        Ok((builder, noise))
    }

    pub fn restart(
        &mut self,
        circuit: Circuit,
        config: zams_solve::Config,
        path: &Path,
    ) -> Result<(zams_solve::Simulator, Vec<u8>)> {
        use std::io::{BufReader, Seek};
        use zams_solve::Simulator;
        let mut image = BufReader::new(source_text::open_input_file(path)?);
        let mut result =
            Simulator::from_analog_checkpoint(circuit, config.clone(), !self.uic, &mut image);
        let mut legacy = None;
        // The row layout and typed-law fingerprint changed independently.
        // Retry only identity mismatches, validating the intact image each time.
        for (source_order, old_laws) in [(true, false), (false, true), (true, true)] {
            if (old_laws && self.typed.is_empty())
                || !matches!(&result, Err(zams_api::AmsError::ProtocolViolation(msg))
                    if msg == "analog checkpoint circuit or configuration mismatch")
            {
                break;
            }
            image.rewind()?;
            let base = if source_order {
                legacy.get_or_insert_with(|| self.base.for_legacy_checkpoint())
            } else {
                &self.base
            };
            let mut builder = self.base_builder(base, None)?;
            self.stamp_typed(&mut builder, false, old_laws)?;
            result = Simulator::from_analog_checkpoint(
                self.finish_circuit(builder)?,
                config.clone(),
                !self.uic,
                &mut image,
            );
            if result.is_ok() && !source_order {
                legacy = None;
            }
        }
        let (mut sim, context) = result?;
        let context = self.restore_startup(&sim.circuit, context)?;
        if let Some(base) = legacy {
            // Output validation may already have cached canonical device slots.
            // Rebind both terminal rows and device indices in the writer's order.
            self.base = base;
            self.device_index.take();
            if !sim.config.noise_names.is_empty() {
                sim.config.noise_names = self.osdi_noise_names();
            }
        }
        Ok((sim, context))
    }

    pub fn check_transient_noise(&self) -> Result<()> {
        if self
            .typed
            .iter()
            .any(|(law, _)| !law.ir.flicker_rows().is_empty())
        {
            return Err(
                "typed transient noise does not support a declared 1/f flicker source".into(),
            );
        }
        Ok(())
    }

    // Drivers can introduce shared electrical nodes. Bind them after the deck
    // devices and before resolving the typed laws' external ports.
    pub(crate) fn base_builder(
        &self,
        base: &SpiceDeck,
        channels: Option<&mut Vec<crate::rf::NoiseChannel>>,
    ) -> Result<zams_solve::CircuitBuilder> {
        self.base_builder_with_observer(base, channels, None, false)
    }

    pub(crate) fn node_probe(
        &self,
        island: &str,
        bind: impl FnOnce(&str, &mut zams_solve::CircuitBuilder) -> Result<()>,
    ) -> Result<crate::cosim::NodeProbe> {
        let mut builder = self.base_builder(&self.base, None)?;
        bind(island, &mut builder)?;
        self.stamp_typed(&mut builder, false, false)?;
        let paths = self.probe_index()?.nodes.clone();
        Ok(Box::new(move |name: &str| {
            let resolved = if !name.contains(['.', '%']) {
                name
            } else {
                paths.lookup(name)?
            };
            Ok(builder.probe_node(resolved).is_some())
        }))
    }

    pub fn builder_with_drives(
        &self,
        drives: &mut BTreeMap<Node, crate::devices::VoltageDrive>,
    ) -> Result<zams_solve::CircuitBuilder> {
        self.observed_builder(Observer::Drives(drives))
    }

    fn observed_builder(&self, observer: Observer<'_>) -> Result<zams_solve::CircuitBuilder> {
        let mut builder =
            self.base_builder_with_observer(&self.base, None, Some(observer), false)?;
        self.stamp_typed(&mut builder, false, false)?;
        Ok(builder)
    }

    // Reuse the solver's temperature, geometry and junction laws on four
    // independent pins, even when source and body are tied in the deck.
    pub fn bsim4_probe(&self, e: &zams_solve::SpiceElement) -> Result<Circuit> {
        let (model, args) = e.args.split_first().ok_or_else(|| {
            crate::front::located_at(
                e.location.as_ref(),
                format!("{}: missing MOS model", e.name),
            )
        })?;
        let intrinsic = self.models.get(model).cloned().ok_or_else(|| {
            crate::front::located_at(
                e.location.as_ref(),
                format!("{}: unknown MOS model {model}", e.name),
            )
        })?;
        // Callers supply and read [D, G, S, B] arrays. Keep those four
        // independent terminals in that order after lexical binding.
        let line = format!(
            "MOS probe\n.model dut nmos level=1\nM1 d g s substrate dut {}\n.end",
            args.join(" ")
        );
        let mut base = zams_solve::parse_spice_str(&line, None)?;
        base.options.clone_from(&self.options);
        // Keep the circuit's node shunts out of the four-pin device replay.
        base.options.remove("rshunt");
        base.options.remove("cshunt");
        if let Some(tnom) = self.probe_tnom.get(model) {
            // An explicit model TNOM still takes precedence over this default.
            base.options.insert("tnom".into(), tnom.to_string());
        }
        base.models.insert("dut".into(), intrinsic);
        Ok(self
            .base_builder_with_observer(&base, None, None, true)?
            .build()?)
    }

    pub(super) fn builtin_model_type(ty: &str) -> bool {
        matches!(
            ty,
            "d" | "c"
                | "r"
                | "res"
                | "sw"
                | "csw"
                | "npn"
                | "njf"
                | "pjf"
                | "pnp"
                | "ltra"
                | "mtl"
                | "__cli_mtline"
                | "__cli_invalid_d"
                | "__cli_nport"
                | "__cli_laplace"
                | "__cli_port"
                | "__cli_relay"
                | "bsimcmg_va"
                | "bsimbulk"
                | "bsimsoi_va"
                | "hicuml2va"
                | "pspnqs103va"
                | "psp103tva"
                | "r3_cmc"
                | "mosvar"
        )
    }

    pub(super) fn known_model_type(&self, ty: &str) -> bool {
        Self::builtin_model_type(ty)
            || self
                .osdi_libraries
                .iter()
                .any(|lib| lib.model_names().any(|n| n.eq_ignore_ascii_case(ty)))
    }

    // Mixed Spectre decks can retain the original NMOS/PMOS level card.
    // Use the solver's descriptor preference for both slot counting and
    // replaying an instance during mismatch analysis.
    fn bsim4_descriptor(&self, card: &zams_solve::ModelCard) -> Option<&'static str> {
        use zams_cli::pdk_install::Engine;
        let ty = card.model_type.as_str();
        if Engine::for_card_with_strings(ty, &card.numeric, &card.strings) != Some(Engine::Bsim4) {
            return None;
        }
        Some(match ty {
            "bsim4" if self.known_model_type(ty) => "bsim4",
            "bsim4_ecl" => "bsim4_ecl",
            _ if self.known_model_type("bsim4_ecl") => "bsim4_ecl",
            _ => "bsim4va",
        })
    }

    fn builtin_bsim4(&self, card: &zams_solve::ModelCard) -> bool {
        self.bsim4_descriptor(card)
            .is_some_and(|ty| !self.known_model_type(ty))
    }

    pub(super) fn osdi_descriptor<'a>(&self, card: &'a zams_solve::ModelCard) -> &'a str {
        self.bsim4_descriptor(card).unwrap_or(&card.model_type)
    }

    pub(super) fn builtin_bsim4_instance(&self, e: &zams_solve::SpiceElement) -> bool {
        matches!(e.kind, 'm' | 'n')
            && e.args
                .first()
                .and_then(|k| self.models.get(k))
                .is_some_and(|m| self.builtin_bsim4(m))
    }

    // Model descriptors can remain unresolved during trial planning. At
    // assembly reject unknown declarations even when no device uses them.
    fn validate_models(&self, base: &SpiceDeck) -> Result<()> {
        for (name, model) in &base.models {
            let ty = model.model_type.as_str();
            if model.is_mos1()
                || zams_cli::pdk_install::Engine::recognizes(ty, &model.numeric)
                || (ty == "grid"
                    && name
                        .rsplit('.')
                        .next()
                        .is_some_and(|n| n.starts_with("__zams_")))
                || self.known_model_type(ty)
            {
                continue;
            }
            return Err(crate::front::located_at(
                base.model_origins.get(name),
                format!(
                    "unknown OSDI model {ty} for .model {name}, supply a matching OSDI descriptor"
                ),
            )
            .into());
        }
        Ok(())
    }

    pub(crate) fn base_builder_with_observer(
        &self,
        base: &SpiceDeck,
        mut channels: Option<&mut Vec<crate::rf::NoiseChannel>>,
        mut observer: Option<Observer<'_>>,
        isolated_primitive: bool,
    ) -> Result<zams_solve::CircuitBuilder> {
        self.validate_models(base)?;
        // DeckPlan validates native library paths before handing out a point.
        let mut b = unsafe { base.circuit_builder_cached(&mut self.cache.lock().unwrap())? };
        if isolated_primitive {
            return Ok(b);
        }
        self.rf.stamp(&mut b, observer.as_mut())?;
        // Assertions run their own transient even for a frequency-domain
        // analysis. Keep the requested analysis on its original line model.
        let line_domain = if matches!(observer, Some(Observer::Assertions)) {
            crate::mtline::Domain::Transient
        } else {
            self.line_domain
        };
        for line in &self.rf.lines {
            line.stamp(&mut b, line_domain, channels.as_deref_mut())
                .map_err(|e| {
                    format!(
                        "{}: {}: {e}",
                        line.origin
                            .as_ref()
                            .map(ToString::to_string)
                            .unwrap_or_default(),
                        line.name
                    )
                })?;
        }
        for instance in &self.nports {
            instance.stamp(&mut b, channels.as_deref_mut())?;
        }
        let branch_switch = self
            .options
            .get("switch")
            .is_some_and(|v| v.eq_ignore_ascii_case("branch"));
        // This solver's builder accepts a resolved resistance. With GMIN
        // disabled the SPICE default remains one teraohm.
        let gmin = base
            .options
            .get("gmin")
            .map_or(Ok(0.), |v| crate::expr::scalar(v))?;
        let default_roff = if gmin > 0. { 1. / gmin } else { 1e12 };
        if self.linearize_sources {
            b.retain_source_derivatives();
        }
        crate::devices::stamp(
            &self.coupled_windings,
            (&self.extra, &self.rf.resistor_kelvin),
            branch_switch,
            self.periodic_stb && !self.coupled_windings.is_empty(),
            default_roff,
            &mut b,
            (
                self.transient_probes.is_some()
                    || matches!(observer, Some(Observer::Drives(_) | Observer::Assertions)),
                observer,
            ),
        )?;
        // Mixed SPICE resistors acquire their names in devices::stamp.
        b.set_resistor_nominals(&self.rf.resistor_nominals);
        b.set_resistor_noise(&self.rf.resistor_noise)?;
        if let Some(rc) = &self.parasitics {
            rc.check_remaining_nodes(&b)?;
            let range = rc.stamp_scaled(&mut b, &self.rf.parasitic_multipliers)?;
            let _ = self.rc_range.set(range);
        }
        if let Some(rc) = &self.sens_rc {
            rc.stamp_ties(&mut b);
        }
        // TICER can move every branch incident on a protected node into
        // the RC network. Resolve hints only once its terminals exist.
        crate::devices::apply_nodesets(&self.extra, &mut b)?;
        Ok(b)
    }

    pub(super) fn stamp_typed(
        &self,
        b: &mut zams_solve::CircuitBuilder,
        capture_noise: bool,
        legacy_fingerprint: bool,
    ) -> Result<Option<TypedNoise>> {
        let mut noise = None;
        for (law, path) in &self.typed {
            let ir = &law.ir;
            let mut ports = BTreeMap::new();
            let mut bound = BTreeSet::new();
            for port in ir.top_ports() {
                let node = b
                    .probe_node(port)
                    .ok_or_else(|| format!("undefined SPICE node for VAMS port {port}"))?;
                if !bound.insert(node.0) {
                    return Err(format!("VAMS port name collision at {port} in SPICE").into());
                }
                ports.insert(port, node);
            }
            let mut nodes = law
                .terminals()
                .iter()
                .map(|name| ports.get(name).copied().unwrap_or_else(|| b.private_node()))
                .collect();
            law.stamp_filters(b, &mut nodes);
            let temp_c = self
                .options
                .get("temp")
                .map_or(Ok(27.), |value| crate::expr::scalar(value))?;
            let bind = if self.transient_probes.is_some() {
                zams_cli::vams::TypedDevice::bind
            } else {
                zams_cli::vams::TypedDevice::bind_static
            };
            let mut device = bind(b, ir.clone(), nodes, temp_c + 273.15)
                .map_err(|d| vams_diagnostic(path, d))?;
            if legacy_fingerprint {
                device.use_legacy_checkpoint_fingerprint();
            }
            let ports = zams_solve::DeviceEval::nodes(&device).len();
            let index = b.device(Box::new(device));
            if ir.has_branch_charge() {
                b.record_charge_device(&path.to_string_lossy(), index, ports);
            }
            if capture_noise && !(ir.noise_rows().is_empty() && ir.flicker_rows().is_empty()) {
                let name = path.display().to_string();
                let mut contributors = BTreeMap::new();
                for (kind, rows) in [("source", ir.noise_rows()), ("flicker", ir.flicker_rows())] {
                    for (j, row) in rows.iter().enumerate() {
                        let instance = if row.instance_path.is_empty() {
                            &name
                        } else {
                            &row.instance_path
                        };
                        let label = match &row.label {
                            Some(label) if row.instance_path.is_empty() => label.clone(),
                            Some(label) => format!("{instance}.{label}"),
                            None => instance.clone(),
                        };
                        contributors.insert(
                            format!("device[{index}].{kind}[{j}]"),
                            Contributor {
                                name: label,
                                typed_instance: Some(instance.clone()),
                                explicit: row.label.is_some(),
                            },
                        );
                    }
                }
                noise = Some(TypedNoise {
                    index,
                    name,
                    contributors,
                });
            }
        }
        Ok(noise)
    }
}

pub fn load_deck(path: &Path, flags: &BTreeMap<String, String>) -> Result<LoadedDeck> {
    load_single_deck(path, flags, false, None)
}

/// A standalone cosimulation uses the same die as trial zero of a batch.
pub(super) fn load_cosim_deck(path: &Path, flags: &BTreeMap<String, String>) -> Result<LoadedDeck> {
    let (cards, parasitics) = load_cosim_inputs(path, flags, None, &[])?;
    let plan = DeckPlan::new(&cards, flags, parasitics)?;
    if plan.template.point_count() != 1 {
        return Err(
            "this command requires a single deck point; use cosim --sweep for scalar results"
                .into(),
        );
    }
    plan.point_for_run(0, 0, &plan.models)
}

pub(super) fn load_forced_deck(
    path: &Path,
    flags: &BTreeMap<String, String>,
    command: &str,
) -> Result<LoadedDeck> {
    let meters = command == "pnoise" && flags.contains_key("--top-k");
    let (mut cards, parasitics) = load_inputs(path, flags, meters, Some("tran"))?;
    cards.invocation.command = match command {
        "pss" => Some("pss"),
        "pnoise" => Some("pnoise"),
        "pac" => Some("pac"),
        _ => None,
    };
    single_point(&cards, flags, parasitics)
}

pub(super) fn load_transient_deck(
    path: &Path,
    flags: &BTreeMap<String, String>,
) -> Result<LoadedDeck> {
    load_single_deck(path, flags, false, Some("tran"))
}

pub(crate) fn load_single_deck(
    path: &Path,
    flags: &BTreeMap<String, String>,
    meters: bool,
    analysis: Option<&str>,
) -> Result<LoadedDeck> {
    let (cards, parasitics) = load_inputs(path, flags, meters, analysis)?;
    single_point(&cards, flags, parasitics)
}
pub(super) fn single_point(
    cards: &crate::cards::Cards,
    flags: &BTreeMap<String, String>,
    parasitics: Option<Arc<crate::rc::Network>>,
) -> Result<LoadedDeck> {
    let plan = DeckPlan::new(cards, flags, parasitics)?;
    if plan.template.point_count() != 1 {
        return Err("this command requires a single deck point".into());
    }
    plan.point(0, &plan.models)
}

pub struct DeckPlan<'a> {
    hspice: bool,
    #[cfg(test)]
    snapshot: bool,
    stitched: &'a crate::rc::stitch::Origins,
    requested: String,
    deferred_sources: Option<Mutex<BTreeSet<PathBuf>>>,
    pub(crate) saves: crate::cards::SaveSet,
    pub template: crate::front::Template<'a>,
    draw_island: &'a str,
    phase_units: Option<&'a crate::cards::PhaseUnits>,
    pub resample_params: bool,
    pub line_domain: crate::mtline::Domain,
    use_sp_ports: bool,
    standalone_dc_table: bool,
    pub(super) transient: bool,
    // Mixed consumers such as EM/IR select the analysis after elaboration.
    deferred_analysis: bool,
    dc_replaced: bool,
    linearize_sources: bool,
    // A batch isolates each analysis. Its transient step owns assertion
    // evaluation even when the current step has no transient window.
    pub(super) batch_has_tran: bool,
    mismatch: &'a crate::spectre::MatchCard,
    statistics: Option<&'a crate::spectre::statistics::Statistics>,
    pub(super) variation: crate::spectre::statistics::Variation,
    inputs: BTreeSet<PathBuf>,
    pub models: ModelCache,
    sourcepath: &'a crate::cards::SourcePath,
    campaign_sources: Option<&'a crate::cards::CampaignSources>,
    parasitics: Option<Arc<crate::rc::Network>>,
    sens_rc: Option<Arc<SensRc>>,
    artifact: Option<compile::Artifact>,
    typed: Option<Arc<TypedLaw>>,
    flags: &'a BTreeMap<String, String>,
}
pub(crate) type Inputs = (crate::cards::Cards, Option<Arc<crate::rc::Network>>);
pub fn load_inputs(
    path: &Path,
    flags: &BTreeMap<String, String>,
    meters: bool,
    analysis: Option<&str>,
) -> Result<Inputs> {
    load_inputs_with(path, flags, meters, analysis, InputMode::Standard)
}

pub(super) fn load_transient_sens_inputs(
    path: &Path,
    flags: &BTreeMap<String, String>,
    meters: bool,
) -> Result<Inputs> {
    load_inputs_with(path, flags, meters, Some("tran"), InputMode::TransientSens)
}

// Study corners and mismatch replay set an operating temperature while
// retaining the original DC grid for probe selection and draw validation.
pub(super) fn load_inputs_preserving_dc(
    path: &Path,
    flags: &BTreeMap<String, String>,
    analysis: &str,
) -> Result<Inputs> {
    load_inputs_with(path, flags, false, Some(analysis), InputMode::PreserveDc)
}

pub(super) fn load_waveform_inputs(
    path: &Path,
    flags: &BTreeMap<String, String>,
    analysis: &str,
) -> Result<Inputs> {
    load_inputs_with(
        path,
        flags,
        false,
        Some(analysis),
        InputMode::Sources(SourceMode::Waveform),
    )
}

// Scope compares the same sweep points in both source modes. Selecting
// an OP analysis here would discard Spectre DC parameter rows.
pub(super) fn load_bias_inputs(path: &Path, flags: &BTreeMap<String, String>) -> Result<Inputs> {
    load_inputs_with(
        path,
        flags,
        false,
        None,
        InputMode::Sources(SourceMode::Bias),
    )
}

/// EM/IR and PEX choose between bias and waveform after reading the deck.
/// Spectre can lower sources during that read, before a metric is selected.
pub(super) fn load_mixed_inputs(path: &Path, flags: &BTreeMap<String, String>) -> Result<Inputs> {
    load_inputs_with(path, flags, false, None, InputMode::Wire)
}

pub(super) fn load_wire_inputs(path: &Path, flags: &BTreeMap<String, String>) -> Result<Inputs> {
    load_inputs_with(path, flags, false, Some("sens"), InputMode::Wire)
}

pub(crate) fn load_cosim_inputs(
    path: &Path,
    flags: &BTreeMap<String, String>,
    island: Option<&str>,
    sampled: &[&str],
) -> Result<Inputs> {
    load_inputs_with(
        path,
        flags,
        false,
        Some("tran"),
        InputMode::Cosim { island, sampled },
    )
}

enum InputMode<'a> {
    Standard,
    TransientSens,
    PreserveDc,
    Wire,
    Sources(SourceMode),
    Cosim {
        island: Option<&'a str>,
        sampled: &'a [&'a str],
    },
}

fn load_inputs_with(
    path: &Path,
    flags: &BTreeMap<String, String>,
    meters: bool,
    analysis: Option<&str>,
    mode: InputMode<'_>,
) -> Result<Inputs> {
    // FRA needs the drive even without --period so it can diagnose missing
    // periods. Keep the STB sweep selection in both time-domain modes.
    let source_override = match mode {
        InputMode::Sources(mode) => Some(mode),
        _ if analysis == Some("stb")
            && (flags.contains_key("--periodic") || flags.contains_key("--fra")) =>
        {
            Some(SourceMode::Waveform)
        }
        _ => None,
    };
    let check_ie_invariance = matches!(mode, InputMode::Cosim { .. });
    // Only transient and cosim draws replace an entire waveform. HB needs
    // the original source so set_hb_source can edit or reject its offset.
    let source = match flags.get("--analysis").map(String::as_str) {
        Some("tran") => flags.get("--source").map(String::as_str),
        _ => None,
    };
    let (island, sampled) = match mode {
        InputMode::Cosim { island, sampled } => (island, sampled),
        _ => (None, source.as_slice()),
    };
    let (mut network, extraction, sens_rc) = if let Some(file) = flags.get("--parasitics") {
        let path = zams_api::clean_canonicalize(Path::new(file))
            .map_err(|e| crate::outcome::context(format!("--parasitics {file}"), Box::new(e)))?;
        let rc = if let Some(name) = island {
            crate::rc::Network::load_island(&path, name)
        } else if flags.contains_key("--spef")
            || flags.contains_key("--erc") && !flags.contains_key("--collapse-shorts")
        {
            crate::rc::Network::load_wires(&path)
        } else if matches!(mode, InputMode::TransientSens)
            || matches!(analysis, Some("sens" | "ac-sens"))
            || matches!(analysis, Some("noise" | "hb")) && flags.contains_key("--sens")
        {
            crate::rc::Network::load_for_sens(&path)
        } else {
            crate::rc::Network::load(&path)
        }
        .map_err(|e| crate::outcome::context(format!("--parasitics {file}"), e))?;
        // Reserve sensitivity mode without introducing extraction nodes
        // into the host namespace used to resolve returns and partial taps.
        let sens_rc = rc.has_sens_labels().then(Arc::default);
        (Some(rc), Some(path), sens_rc)
    } else {
        (None, None, None)
    };
    let load = |sens_rc: Option<Arc<SensRc>>| -> Result<_> {
        let pending_overrides = Overrides::parse(flags)?;
        if flags.contains_key("--campaign") {
            let mut cards = crate::cards::Cards::load_campaign(
                path,
                analysis,
                flags.get("--corner").map(Path::new),
                source_override,
            )?;
            cards.pending_overrides = pending_overrides;
            return Ok(cards);
        }
        if matches!(mode, InputMode::Wire) {
            let mut cards = crate::cards::Cards {
                stream_rc: sens_rc.is_none(),
                sens_rc,
                analysis: analysis.map(str::to_owned),
                source_override: analysis.is_none().then_some(SourceMode::Both),
                pending_overrides,
                pending_tables: Some(Default::default()),
                ..Default::default()
            };
            crate::cards::Cards::load_root(&mut cards, path, analysis, None)?;
            return Ok(cards);
        }
        if flags.contains_key("--erc")
            || flags.contains_key("--live") && !flags.contains_key("--analysis")
        {
            // The initial bias or transient binding is not an analysis
            // selection. Keep SPICE tables and Spectre sweeps for the
            // single-point check, regardless of the enclosed analysis.
            let mut cards = crate::cards::Cards {
                stream_rc: true,
                pending_overrides,
                inventory_sweeps: true,
                analysis: analysis.map(str::to_owned),
                // ERC checks the operating point and can also follow a trajectory.
                source_override: flags.contains_key("--erc").then_some(SourceMode::Both),
                ..Default::default()
            };
            crate::cards::Cards::load_root(&mut cards, path, None, None)?;
            return Ok(cards);
        }
        // Noise sensitivity takes its rows from .noise. Keep sensitivity
        // elaboration and parameter axes once the sweep has been selected.
        let noise_sens =
            analysis == Some("sens") && flags.get("--analysis").is_some_and(|a| a == "noise");
        let mut cards = crate::cards::Cards {
            sens_rc,
            cli_dc: if analysis == Some("dc") && flags.contains_key("--step") {
                Some(crate::analysis::DcOverride::parse(flags)?)
            } else {
                None
            },
            pending_overrides,
            ..Default::default()
        }
        .load_with_options(
            path,
            meters,
            if noise_sens { Some("noise") } else { analysis },
            source_override,
            sampled,
            check_ie_invariance,
        )?;
        if noise_sens {
            cards.analysis = Some("sens".into());
        }
        Ok(cards)
    };
    let read_host = |sens_rc| -> Result<_> {
        let load = || load(sens_rc);
        let mut cards = if let Some(file) = flags.get("--config") {
            let config_path = zams_api::clean_canonicalize(Path::new(file))
                .map_err(|e| format!("--config {file}: {e}"))?;
            let src = crate::source_text::read_bounded_regular_string(
                &config_path,
                crate::source_text::MAX_CONFIG_BYTES,
            )
            .map_err(|e| format!("--config {file}: {e}"))?;
            let config = crate::front::views::parse_file(&src, &config_path)
                .map_err(|e| format!("--config {file}: {e}"))?;
            let mut cards = crate::spectre::load_with_config(config, load)?;
            cards.inputs.insert(config_path);
            cards
        } else {
            load()?
        };
        crate::rc::stitch::substitute(&mut cards, flags)?;
        cards.finish_temperature_overrides(!matches!(mode, InputMode::PreserveDc))?;
        Ok(cards)
    };
    let mut cards = read_host(sens_rc)?;
    if let (Some(rc), Some(file)) = (&mut network, &extraction) {
        rc.bind_ground(file, &cards, flags)?;
        rc.prepare_import(file, flags, &cards)?;
        if let Some(bound) = SensRc::from_network(file, rc).map(Arc::new) {
            if cards.spectre.is_empty() {
                cards.sens_rc = Some(bound);
            } else {
                // Spectre embeds the primitives during source compilation.
                cards = read_host(Some(bound))?;
            }
        }
    }
    cards.hb_spectrum = analysis == Some("hb")
        && !flags.contains_key("--resonator")
        && ![
            "--sens",
            "--pnoise",
            "--sp",
            "--autonomous",
            "--pac",
            "--pxf",
        ]
        .iter()
        .any(|key| flags.contains_key(*key));
    // Only Spectre readout cards can implicitly select a sideband ranking.
    if cards.spectre.is_empty() {
        cards.meter_native_lines &= flags.contains_key("--top-k")
            || flags.contains_key("--group-by")
            || flags.contains_key("--sideband");
    }
    let network = network.map(Arc::new);
    if let Some(rc) = network.as_ref().filter(|rc| rc.needs_binding()) {
        if cards.spectre.is_empty() {
            cards.spice_lines()?;
        }
        for template in &mut cards.spectre {
            template.bind_pins(rc)?;
        }
    }
    cards.inputs.extend(extraction);
    Ok((cards, network))
}

pub(super) fn binary_text(s: &str) -> bool {
    s.bytes().any(|b| matches!(b, 0..=8 | 14..=31 | 127))
}

fn ambiguous_encoding(text: &str) -> bool {
    !text.is_ascii() && text.contains(|ch| ('\u{80}'..='\u{ff}').contains(&ch))
}

// SourceText also accepts single-byte text in titles and comments. Once
// decoded, e.g. byte FF and UTF-8 C3 BF have identical spelling. Check the
// original encoding only for ambiguous cards. A source may be used both
// as a root with a title and as an include starting on line one.
#[derive(Default)]
struct SpiceText {
    verified: BTreeSet<(Arc<Path>, bool)>,
}

impl SpiceText {
    fn check(&mut self, text: &str, at: Option<&zams_solve::SourceLine>) -> Result<()> {
        if binary_text(text) {
            return Err(
                crate::front::located_at(at, "invalid control character in SPICE card").into(),
            );
        }
        let Some(at) = at else { return Ok(()) };
        let first_card = at.line == 1;
        if ambiguous_encoding(text) && self.verified.insert((at.file.clone(), first_card)) {
            let mut reader = source_text::SourceText::load(&at.file)?;
            let mut raw = String::new();
            let mut physical = crate::cards::PhysicalCards::default();
            for line in 1.. {
                let (len, utf8) = reader
                    .read_line_with_utf8_prefix(&mut raw, u64::MAX)
                    .map_err(|e| format!("{}:{line}: {e}", at.file.display()))?;
                if len == 0 {
                    break;
                }
                if line == 1 && !first_card {
                    continue;
                }
                let card = crate::cards::physical_card(&raw, Some(&mut physical));
                if card.is_empty() || card.starts_with('*') {
                    continue;
                }
                // A waveform comment marker such as '#' can be part of a SPICE node.
                let card_end = raw.len() - raw.trim_start().len() + card.len();
                if utf8 < card_end {
                    return Err(format!(
                        "{}:{line}: expected UTF-8 SPICE cards",
                        at.file.display()
                    )
                    .into());
                }
            }
        }
        Ok(())
    }

    // A selected .include may consist entirely of local parameter bindings.
    // Elaboration consumes them, leaving no names or origins on the circuit.
    // Only inspect parameter cards here: the input set can also contain
    // waveform data, which has its own decoder and comment syntax.
    fn check_declarations(&mut self, path: &Path) -> Result<()> {
        let mut reader = source_text::SourceText::load(path)?;
        let mut raw = String::new();
        let mut origin = zams_solve::SourceLine {
            file: path.into(),
            line: 0,
        };
        let mut parameter = false;
        let mut physical = crate::cards::PhysicalCards::default();
        while reader.read_line(&mut raw, u64::MAX)? != 0 {
            origin.line += 1;
            let card = crate::cards::physical_card(&raw, Some(&mut physical));
            if card.is_empty() || card.starts_with('*') {
                continue;
            }
            if !card.starts_with('+') {
                let cmd = crate::cards::split(card).0;
                parameter =
                    cmd.eq_ignore_ascii_case(".param") || cmd.eq_ignore_ascii_case(".params");
            }
            if parameter {
                self.check(card, Some(&origin))?;
            }
        }
        Ok(())
    }
}

// Validate folded cards without expanding packed RC runs. A deferred
// include can introduce additional names once a point has been selected.
fn check_spice_text(cards: &crate::cards::Cards) -> Result<bool> {
    // The session has already checked its UTF-8 snapshot and disallows
    // deferred includes. Never reopen the original path during an edit.
    #[cfg(test)]
    if cards.snapshot {
        return Ok(false);
    }
    if !cards.spectre.is_empty() {
        return Ok(false);
    }
    if binary_text(&cards.title) {
        return Err("invalid control character in SPICE title".into());
    }
    let mut text = SpiceText::default();
    let mut deferred = false;
    for card in &cards.lines {
        text.check(&card.text, card.source.as_ref())?;
        deferred |= crate::cards::is_include(crate::cards::split(&card.text).0);
    }
    Ok(deferred
        || cards.rc_runs.values().any(|(src, range)| {
            src.get(range.clone())
                .is_none_or(|run| binary_text(run) || ambiguous_encoding(run))
        }))
}

impl LoadedDeck {
    fn check_spice_names(&self) -> Result<()> {
        let mut text = SpiceText::default();
        // Preserve the compact hierarchy in the common case. Only obtain
        // source locations for suspect names.
        if self
            .try_visit_paths(|_, name| {
                (!binary_text(name) && !ambiguous_encoding(name))
                    .then_some(())
                    .ok_or(())
            })
            .is_err()
        {
            for e in self.elements() {
                for name in std::iter::once(&e.name).chain(&e.nodes) {
                    text.check(name, e.location.as_ref())?;
                }
            }
        }
        for (device, origin) in &self.extra {
            for name in device.branch_name().into_iter().chain(extra_pins(device)) {
                text.check(name, origin.as_ref())?;
            }
        }
        for port in &self.rf.ports {
            for name in std::iter::once(&port.name).chain(&port.pins) {
                text.check(name, port.origin.as_ref())?;
            }
        }
        for name in self.models.keys() {
            text.check(name, self.model_origins.get(name))?;
        }
        Ok(())
    }
}

impl<'a> DeckPlan<'a> {
    pub fn typed_ir(&self) -> Option<&zams_vams::TypedAnalogIr> {
        self.typed.as_ref().map(|law| law.ir.as_ref())
    }

    pub fn new(
        cards: &'a crate::cards::Cards,
        flags: &'a BTreeMap<String, String>,
        parasitics: Option<Arc<crate::rc::Network>>,
    ) -> Result<Self> {
        Self::with_grid_ledger(cards, flags, parasitics, None, "tran")
    }

    // A scope audit binds both source views without selecting an analysis
    // or imposing simulation grid limits on the declared transient.
    pub(crate) fn for_scope(
        cards: &'a crate::cards::Cards,
        flags: &'a BTreeMap<String, String>,
        parasitics: Option<Arc<crate::rc::Network>>,
    ) -> Result<Self> {
        let mut plan = Self::new(cards, flags, parasitics)?;
        plan.requested = "scope".into();
        Ok(plan)
    }

    pub(crate) fn with_grid_ledger(
        cards: &'a crate::cards::Cards,
        flags: &'a BTreeMap<String, String>,
        parasitics: Option<Arc<crate::rc::Network>>,
        grid: Option<&crate::front::DrawLedger>,
        analysis: &str,
    ) -> Result<Self> {
        let deferred_sources = check_spice_text(cards)?.then(Mutex::default);
        let spice_draws = cards.has_spice_draws();
        if flags.contains_key("--variation")
            && cards.statistics.is_none()
            && !(spice_draws && flags["--variation"] == "mismatch")
        {
            return Err(
                "--variation requires a Spectre statistics block or SPICE mismatch draws".into(),
            );
        }
        let seed = flags
            .get("--param-seed")
            .map(|s| crate::integer(s))
            .transpose()?
            .unwrap_or(0);
        // Every chunk uses the same sweep shape. Only the trial draws
        // and their output indices start at --firstrun.
        let variation = crate::spectre::statistics::Variation::parse(
            flags.get("--variation").map_or("all", String::as_str),
        )?;
        let key = crate::front::DrawKey::new(seed, 0);
        let build = |grid_key: crate::front::DrawKey| {
            crate::front::Template::with_pins(
                cards,
                seed,
                parasitics.clone().filter(|rc| rc.needs_binding()),
                grid_key
                    .with_variation(
                        (!cards.preloaded.hspice() || grid.is_some()).then_some(variation),
                    )
                    .in_island(&cards.draw_island),
            )
        };
        let template = match build(grid.map_or(key, |ledger| key.frozen(ledger))) {
            Err(first) if grid.is_none() && spice_draws && flags.contains_key("--analysis") => {
                // If run zero is invalid, borrow the schedule from the mean
                // or a later draw. Workers still use their original keys.
                let nominal = crate::front::DrawLedger::default();
                build(key.frozen(&nominal)).or_else(|_| {
                    if nominal.is_empty() {
                        return Err(first);
                    }
                    crate::analysis::mc_schema_runs(flags)?
                        .skip(1)
                        .find_map(|run| build(crate::front::DrawKey::new(seed, run)).ok())
                        .ok_or(first)
                })?
            }
            result => result?,
        };
        if grid.is_some_and(|g| !g.is_empty()) {
            return Err(
                "mismatch analysis requires sweep coordinates independent of statistical draws"
                    .into(),
            );
        }
        crate::limits::points("deck sweep", template.point_count())?;
        let mut inputs = cards.inputs.clone();
        let typed = if let Some(path) = flags.get("--typed-vams") {
            if flags.contains_key("--vams") {
                return Err("choose one of --typed-vams and --vams".into());
            }
            let source =
                source_text::read_input_text(Path::new(path), source_text::MAX_CONFIG_BYTES)?;
            let law = TypedLaw::compile(
                &source,
                Path::new(path),
                flags.get("--top").cloned(),
                analysis,
            )?;
            inputs.insert(zams_api::clean_canonicalize(Path::new(path))?);
            Some(Arc::new(law))
        } else {
            None
        };
        let artifact = if flags.contains_key("--vams") {
            if cards.spectre.iter().any(crate::spectre::Template::has_ahdl) {
                return Err(
                    "ahdl_include requires offline prebuilt models and cannot use --vams".into(),
                );
            }
            Some(compile::build(flags)?)
        } else {
            if ["--cache-dir", "--openvaf-bin"]
                .iter()
                .any(|k| flags.contains_key(*k))
            {
                return Err("--cache-dir and --openvaf-bin require --vams".into());
            }
            if typed.is_none() && flags.contains_key("--top") {
                return Err("--top requires --vams or --typed-vams".into());
            }
            None
        };
        Ok(Self {
            #[cfg(test)]
            snapshot: cards.snapshot,
            hspice: cards.preloaded.hspice(),
            stitched: &cards.stitched,
            deferred_sources,
            requested: match (cards.invocation.command, cards.analysis.as_deref()) {
                (Some("compat"), _) => flags
                    .get("--analysis")
                    .cloned()
                    .unwrap_or_else(|| "compat".into()),
                (Some(cmd @ ("pss" | "pac" | "pnoise")), _) => cmd.into(),
                (Some("mismatch" | "tranmatch"), Some("tran")) => "tranmatch".into(),
                (Some("mismatch" | "stbmatch"), Some("stb")) => "stbmatch".into(),
                (_, Some("sens")) if flags.get("--analysis").is_some_and(|s| s == "noise") => {
                    "noise-sens".into()
                }
                (_, Some(a)) => a.into(),
                _ => "op".into(),
            },
            saves: cards.saves_for(cards.analysis.as_deref().unwrap_or_default()),
            template,
            draw_island: &cards.draw_island,
            // The sequential VM applies units itself as it executes each command.
            phase_units: (!cards.invocation.sequential).then_some(&cards.control.units),
            // Study trials and design stencils build their own plans without
            // passing through the standalone noise command's domain override.
            line_domain: if cards.analysis.as_deref() == Some("noise") {
                crate::mtline::Domain::Frequency
            } else {
                crate::mtline::Domain::Transient
            },
            transient: matches!(cards.analysis.as_deref(), Some("tran" | "four")),
            deferred_analysis: cards.analysis.is_none(),
            dc_replaced: cards.dc_replaced,
            linearize_sources: matches!(analysis, "sens" | "tranmatch")
                || cards.invocation.command == Some("pac")
                || flags.contains_key("--actimes")
                || flags.contains_key("--design"),
            batch_has_tran: false,
            standalone_dc_table: cards.rows.as_ref().is_some_and(|r| r.standalone_dc_table),
            use_sp_ports: cards.analysis.as_deref() == Some("sp")
                || (cards.analysis.as_deref() == Some("hb") && flags.contains_key("--sp")),
            resample_params: cards.statistics.is_some() || spice_draws,
            mismatch: &cards.mismatch,
            statistics: cards.statistics.as_deref(),
            variation,
            inputs,
            models: Default::default(),
            sourcepath: &cards.preloaded.sourcepath,
            campaign_sources: cards.preloaded.campaign.as_deref(),
            // The template keeps the network for pin binding. Once the RC
            // cards are named primitives only the anonymous ties need stamps.
            parasitics: parasitics.filter(|_| cards.sens_rc.is_none()),
            sens_rc: cards.sens_rc.clone(),
            artifact,
            typed,
            flags,
        })
    }
    pub fn point(&self, index: usize, cache: &ModelCache) -> Result<LoadedDeck> {
        self.build_point(index, None, self.template.draw_key(0), cache)
    }
    /// Bind SPICE draws at their means without enabling Spectre variation.
    pub fn nominal_point(&self, index: usize, cache: &ModelCache) -> Result<LoadedDeck> {
        let ledger = crate::front::DrawLedger::default();
        self.build_point(
            index,
            None,
            self.template.draw_key(0).frozen(&ledger),
            cache,
        )
    }

    pub fn point_for_run(&self, index: usize, run: u64, cache: &ModelCache) -> Result<LoadedDeck> {
        self.build_point(
            index,
            Some(self.variation),
            self.template.draw_key(run),
            cache,
        )
    }
    pub fn mismatch_probe(&self, index: usize) -> Result<&str> {
        let template = self.template.spectre_at(index)?;
        self.flags
            .get("--probe")
            .map(String::as_str)
            .or_else(|| template.and_then(|t| t.mismatch.probe.as_deref()))
            .or(self.mismatch.probe.as_deref())
            .ok_or_else(|| {
                "mismatch analysis requires --probe or an output on the selected Spectre card"
                    .into()
            })
    }

    pub(super) fn validate_models(&self, i: usize, point: &LoadedDeck) -> Result<()> {
        // Check the analyses actually declared at this point, including
        // conditional cards, without solving or drawing random values.
        if point.rf.hb_readouts.contains_key("pnoise")
            || point
                .rf
                .hb_readouts
                .get("hbnoise")
                .is_some_and(|r| r.flicker != Some(false))
        {
            crate::front::validate_bjt_noise(point)?;
        }
        if point.rf.hb_readouts.contains_key("pnoise")
            || point.options.contains_key("trannoise_fmax")
        {
            crate::periodic::noise::validate_models(point)?;
        }
        if self.statistics.is_some()
            || self
                .template
                .spectre_at(i)?
                .is_some_and(|t| t.statistics.is_some())
        {
            self.frozen_trial(i, &crate::front::DrawLedger::default())?;
        }
        Ok(())
    }

    /// Campaign adjoints must perturb the same draw families sampled by MC.
    pub(crate) fn frozen_trial(
        &self,
        index: usize,
        ledger: &crate::front::DrawLedger,
    ) -> Result<LoadedDeck> {
        self.build_point(
            index,
            Some(self.variation),
            self.template.draw_key(0).frozen(ledger),
            &self.models,
        )
    }

    /// A frozen trial with study parameters bound to validation values.
    pub(crate) fn frozen_study_trial(
        &self,
        index: usize,
        ledger: &crate::front::DrawLedger,
        params: &[(String, f64)],
    ) -> Result<LoadedDeck> {
        self.build_with_params(
            index,
            Some(self.variation),
            self.template.draw_key(0).frozen(ledger),
            &self.models,
            params,
        )
    }

    pub(crate) fn latent_trial(
        &self,
        index: usize,
        ledger: &crate::front::DrawLedger,
    ) -> Result<LoadedDeck> {
        self.build_point(
            index,
            Some(self.variation),
            self.template.draw_key(0).frozen(ledger),
            &ModelCache::default(),
        )
    }

    pub(crate) fn frozen_point(
        &self,
        index: usize,
        ledger: &crate::front::DrawLedger,
        cache: &ModelCache,
    ) -> Result<LoadedDeck> {
        self.build_point(
            index,
            Some(crate::spectre::statistics::Variation::Mismatch),
            self.template.draw_key(0).frozen(ledger),
            cache,
        )
    }
    fn libraries(
        &self,
        requests: &[LibraryRequest],
        cache: &ModelCache,
        on_load: impl Fn(&Path, &zams_osdi::OsdiLibrary),
    ) -> Result<Vec<Arc<zams_osdi::OsdiLibrary>>> {
        if requests.is_empty() || std::ptr::eq(cache, &self.models) {
            return crate::front::ModelRouter::load_libraries(requests, &self.models, on_load);
        }
        let mut worker = cache.builder.lock().unwrap();
        let mut cached = Vec::with_capacity(requests.len());
        for request in requests {
            if let Some(handle) = worker.library(&request.path) {
                request.check(handle)?;
                cached.push(handle.clone());
            }
        }
        if cached.len() == requests.len() {
            return Ok(cached);
        }
        // Preserve one loader and the exact handles shared with the router.
        let handles = crate::front::ModelRouter::load_libraries(requests, &self.models, on_load)?;
        for (request, handle) in requests.iter().zip(&handles) {
            worker.register_library(&request.path, handle);
        }
        Ok(handles)
    }

    fn build_point(
        &self,
        index: usize,
        variation: Option<crate::spectre::statistics::Variation>,
        key: crate::front::DrawKey,
        cache: &ModelCache,
    ) -> Result<LoadedDeck> {
        self.build_with_params(index, variation, key, cache, &[])
    }

    pub(crate) fn study_trial(
        &self,
        index: usize,
        run: u64,
        params: &[(String, f64)],
        cache: &ModelCache,
    ) -> Result<LoadedDeck> {
        self.build_with_params(
            index,
            Some(self.variation),
            self.template.draw_key(run),
            cache,
            params,
        )
    }

    fn build_with_params(
        &self,
        index: usize,
        variation: Option<crate::spectre::statistics::Variation>,
        key: crate::front::DrawKey,
        cache: &ModelCache,
        params: &[(String, f64)],
    ) -> Result<LoadedDeck> {
        let empty = BTreeMap::new();
        let bindings = crate::front::PointBindings {
            params,
            ports: (!self.template.needs_osdi_ports()).then_some(&empty),
        };
        self.build_with_bindings(index, variation, key, cache, bindings)
    }

    fn build_with_bindings(
        &self,
        index: usize,
        variation: Option<crate::spectre::statistics::Variation>,
        key: crate::front::DrawKey,
        cache: &ModelCache,
        bindings: crate::front::PointBindings<'_>,
    ) -> Result<LoadedDeck> {
        let spectre = self.template.spectre_at(index)?;
        let pins = self.template.pins_at(index)?;
        let sens_rc = pins
            .and_then(|net| net.alter_sens_rc.as_ref())
            .or(self.sens_rc.as_ref());
        let dc_values = spectre.and_then(|t| t.dc_values.as_ref());
        let saves = spectre
            .and_then(|t| t.batch_saves.as_deref())
            .unwrap_or(&self.saves);
        let stats = variation
            .zip(spectre.map_or(self.statistics, |t| t.statistics.as_deref()))
            .map(|(v, s)| {
                let mut trial = crate::spectre::statistics::Trial::new(s, v);
                // Process variation is shared across the die. Only local
                // expressions and mismatch use the island-qualified key.
                trial.process_key = (!self.draw_island.is_empty()).then_some(key);
                trial
            });
        let elaborate = || {
            let key = key.with_variation(variation).in_island(self.draw_island);
            let mut inputs = self.inputs.clone();
            let (sampled, coordinates) =
                match (spectre.and_then(|t| t.sampling.as_ref()), stats.as_ref()) {
                    (Some(layout), trial) if trial.is_some() || layout.conditional => {
                        let coordinates = self.template.spectre_parameters(index, key, trial)?;
                        let sampled =
                            layout.sample(coordinates.clone(), key, trial, &mut inputs)?;
                        (Some(sampled), Some(coordinates))
                    }
                    _ => (None, None),
                };
            let deck = self.template.elaborate_with_params(
                index,
                key,
                &mut inputs,
                stats.as_ref(),
                sampled.as_ref().zip(coordinates),
                bindings,
            )?;
            Ok((sampled, deck, inputs))
        };
        let (
            sampled,
            (
                (
                    mut deck,
                    mut extra,
                    measures,
                    mut four,
                    soa,
                    router,
                    mut rf,
                    mut dc_list,
                    mut current_multipliers,
                    scoped_saves,
                    startup,
                ),
                mut coordinates,
            ),
            mut inputs,
        ) = match &stats {
            Some(trial) => trial.replay(elaborate)?,
            None => elaborate()?,
        };
        if let Some(sources) = &self.deferred_sources {
            let mut checked = sources.lock().map_err(|_| "cannot verify SPICE inputs")?;
            for path in inputs.difference(&self.inputs) {
                if !checked.contains(path) {
                    SpiceText::default().check_declarations(path)?;
                    checked.insert(path.clone());
                }
            }
        }
        // Check effective values only. An inactive section or an earlier,
        // overridden assignment must not invalidate the selected corner.
        for key in ["temp", "tnom"] {
            let Some(value) = deck.options.get(key) else {
                continue;
            };
            if !crate::expr::scalar(value).is_ok_and(|t| t > -273.15) {
                let message = format!(
                    ".options {key}={value}: temperature must be finite and above absolute zero (-273.15 C)"
                );
                return Err(crate::front::located_at(deck.option_origins.get(key), message).into());
            }
        }
        if self.transient {
            if let Some((step, stop)) = deck.tran {
                crate::limits::transient(step, stop)?;
            }
        }
        // Periodic STB and FRA select the STB sweep but shoot on the
        // transient window. Preserve its startup choice for the shooting check.
        let periodic_stb = self.requested == "stb"
            && (self.flags.contains_key("--periodic")
                || self.flags.contains_key("--fra") && self.flags.contains_key("--period"));
        let uic = startup.resolve(
            self.flags,
            self.transient || periodic_stb,
            self.deferred_analysis || self.requested == "scope",
        )?;
        // why --live uses DC bindings to inventory active analyses with
        // transient startup enabled, and replays selected sweeps separately.
        // Only a bare DC fallback would implicitly initialize a UIC deck.
        // Resistance and temperature sweeps lose their .dc card during
        // elaboration, but the active case still has a DC curve.
        if self.requested == "dc"
            && !self.transient
            && !self.dc_replaced
            && !deck.op
            && deck.dc.is_none()
            && dc_list.is_none()
            && !self.flags.contains_key("--step")
            && self.template.dc_curve(index)?.is_none()
        {
            startup.check_dc_fallback()?;
        }
        if self.transient && deck.has_tline_ic() {
            // The CLI strips UIC from the window and resolves it with --uic.
            // The line builder needs that choice before stamping the ports.
            deck.tran_uic = uic;
            if !uic {
                let _ = writeln!(
                    std::io::stderr(),
                    "Tline IC is unused with DC operating-point initialization"
                );
            }
        }
        if uic {
            crate::cards::parasitics::seed_series_capacitors(&mut deck);
        }
        // Saltation projects stored charge without enabling .tran UIC.
        // Neither startup may use Newton guesses as capacitor voltages.
        if uic || self.flags.get("--startup").is_some_and(|s| s == "charge") {
            extra.retain(|(device, _)| !matches!(device, crate::devices::Extra::Nodeset(..)));
        }
        let mismatch = spectre.map_or(self.mismatch, |t| &t.mismatch);
        // The first bias was needed for elaboration. The ordered list now
        // supplies the scale and the solver advances it on one circuit.
        if let Some(axis) = dc_values {
            let label = axis.columns[0].clone();
            coordinates.remove(&label);
            dc_list = Some(DcList {
                source: axis.dc_source.clone().ok_or("missing DC source")?,
                label,
                values: axis.rows.iter().map(|row| row[0]).collect(),
                parameter: false,
            });
        }
        let spectre = sampled.as_ref().or(spectre);
        let osdi_start = self.flags.contains_key("--profile").then(Instant::now);
        #[cfg(test)]
        if self.snapshot {
            crate::batch_plan::snapshot::check_dependencies(&deck, &rf)?;
        }
        let ahdl = spectre.filter(|s| !s.ahdl.is_empty());
        if ahdl.is_some() && (!deck.libraries.is_empty() || self.artifact.is_some()) {
            return Err(
                "ahdl_include cannot use deck-supplied libraries or runtime compilation".into(),
            );
        }
        if let Some(paths) = self.flags.get("--osdi") {
            deck.libraries
                .splice(0..0, crate::osdi_paths(paths).map(PathBuf::from));
        }
        let mut libraries = BTreeSet::new();
        for lib in &mut deck.libraries {
            let canonical = crate::source_text::canonicalize_input(lib)
                .map_err(|e| format!("OSDI library {}: {e}", diagnostic_path(lib)))?;
            if canonical != *lib && self.sourcepath.approved_digest(lib).is_some() {
                return Err(format!("startup OSDI path changed: {}", diagnostic_path(lib)).into());
            }
            *lib = canonical;
        }
        deck.libraries.retain(|lib| libraries.insert(lib.clone()));
        if let Some(artifact) = &self.artifact {
            let used = deck
                .elements()
                .iter()
                .filter(|e| matches!(e.kind, 'm' | 'n'))
                .filter_map(|e| e.args.first().and_then(|name| deck.models.get(name)))
                .any(|card| card.model_type.eq_ignore_ascii_case(&artifact.model));
            if !used {
                return Err(format!(
                    "deck must instantiate the compiled model {}",
                    artifact.model
                )
                .into());
            }
            deck.libraries.retain(|lib| lib != &artifact.path);
            deck.libraries.insert(0, artifact.path.clone());
        }
        let requests = deck
            .libraries
            .iter()
            .map(|path| {
                let required = self.artifact.as_ref().is_some_and(|a| a.path == *path);
                let mut request = LibraryRequest::from_sidecar(path, required)?;
                if let Some(digest) = self.sourcepath.approved_digest(path) {
                    if request.expected.as_ref().is_some_and(|sha| sha != &digest) {
                        return Err(
                            format!("OSDI SHA-256 mismatch for {}", diagnostic_path(path)).into(),
                        );
                    }
                    request.expected = Some(digest);
                }
                Ok(request)
            })
            .collect::<Result<Vec<_>>>()?;
        let mut loaded_libraries = self.libraries(&requests, cache, |_, _| {})?;
        if let Some(template) = ahdl {
            for unit in template.ahdl.values() {
                let request = unit.request()?;
                let handles = self.libraries(std::slice::from_ref(request), cache, |_, _| {})?;
                for module in &unit.modules {
                    let name = &module.name;
                    if !handles[0]
                        .model_names()
                        .any(|n| n.eq_ignore_ascii_case(name))
                    {
                        return Err(format!(
                            "{}: missing AHDL descriptor {name}",
                            request.path.display()
                        )
                        .into());
                    }
                    if loaded_libraries
                        .iter()
                        .any(|lib| lib.model_names().any(|n| n.eq_ignore_ascii_case(name)))
                    {
                        return Err(format!("ambiguous AHDL descriptor {name}").into());
                    }
                }
                deck.libraries.push(request.path.clone());
                loaded_libraries.extend(handles);
            }
        }
        // PDK lookup scans the flat instance list for referenced models.
        // A model-free hierarchy can go straight to the circuit builder.
        if self.artifact.is_none() && !deck.models.is_empty() {
            let providers = crate::pdk::bind(&deck, &loaded_libraries)?;
            loaded_libraries.extend(self.libraries(
                &providers,
                cache,
                crate::pdk::warn_if_stale,
            )?);
            deck.libraries.extend(providers.into_iter().map(|r| r.path));
        }
        // Check the combined list, including worker cache hits and PDK
        // providers, before resolving ports or binding model inputs.
        crate::front::ModelRouter::check_providers(&loaded_libraries)?;
        let osdi_load = osdi_start
            .filter(|_| !deck.libraries.is_empty())
            .map_or(Duration::ZERO, |start| start.elapsed());
        if deck.libraries.is_empty() {
            if let Some((name, origin)) = spectre.and_then(|s| s.osdi.as_ref()) {
                return Err(
                    format!("{origin}: Spectre model {name} requires an OSDI library").into(),
                );
            }
        }

        // Only named N pins need a discovery pass. The selected model (including
        // lexical scope and bin), pre_osdi and automatic PDK providers are now
        // known. Replay this point with the same draw and cached library handles
        // so ownership checks and reductions see the actual extracted pins.
        if bindings.ports.is_none() {
            let ports = deck
                .elements()
                .iter()
                .filter(|e| e.kind == 'n')
                .filter_map(|e| {
                    let model = deck.models.get(e.args.first()?)?;
                    let descriptor = crate::pdk::descriptor_alias(model, &loaded_libraries)
                        .unwrap_or(&model.model_type);
                    let names = loaded_libraries
                        .iter()
                        .find_map(|lib| lib.terminal_names(descriptor))?;
                    Some((e.name.as_str(), names))
                })
                .collect();
            return self.build_with_bindings(
                index,
                variation,
                key,
                cache,
                crate::front::PointBindings {
                    ports: Some(&ports),
                    ..bindings
                },
            );
        }

        inputs.extend(deck.libraries.iter().cloned());
        let mut aliases = spectre.map(|t| t.aliases(&deck)).unwrap_or_default();
        if let (Some(_), Some(rc)) = (spectre, sens_rc) {
            rc.spectre_aliases(&deck, &mut aliases);
        }
        if let Some(template) = spectre {
            template.restore_locations(&mut deck);
        }
        deck.bind_current_controls(&aliases);
        // CLI stamps also use public branch names until the full instance
        // paths and Spectre aliases are known.
        if !aliases.is_empty() {
            use crate::{devices::Extra, expr::Expr};
            for (device, _) in &mut extra {
                match device {
                    Extra::Mutual(_, a, b, _) => {
                        for winding in [a, b] {
                            if let Some(internal) = aliases.get(winding) {
                                winding.clone_from(internal);
                            }
                        }
                    }
                    Extra::Behavior { expr, .. } => expr.bind(&mut |probe| match probe {
                        Expr::Current(name) => {
                            Ok(Expr::Current(aliases.get(name).unwrap_or(name).clone()))
                        }
                        _ => Ok(probe.clone()),
                    })?,
                    _ => (),
                }
            }
        }
        for (hz, output) in std::mem::take(&mut deck.four) {
            use zams_solve::SensOutput;
            let probe = match output {
                SensOutput::Voltage(p, n) if n == "0" => format!("v({p})"),
                SensOutput::Voltage(p, n) => format!("v({p},{n})"),
                SensOutput::Current(b) => format!("i({b})"),
            };
            four.push(crate::four::Request::new(
                hz,
                &probe,
                str::to_owned,
                str::to_owned,
            )?);
        }
        let info = spectre
            .map(|t| {
                t.bind_info(
                    &mut deck,
                    self.flags.get("info command").map(String::as_str),
                )
            })
            .transpose()?
            .flatten();
        let mut grids = spectre
            .map(|t| t.frequency_grids(&mut deck, &mut rf))
            .transpose()?
            .unwrap_or_default();
        if let Some(grid) = mismatch.bind(&mut deck, &mut rf)? {
            grids.insert("ac".into(), grid);
        }
        rf.port_noise = deck.options.remove("portnoise").map_or_else(
            || !self.flags.contains_key("--ngspice-compat"),
            |value| value == "true",
        );
        rf.order_ports(self.use_sp_ports)?;
        if self.flags.contains_key("--vswr") {
            let name = self.flags.get("--load-port").ok_or("missing --load-port")?;
            rf.oscillator_load = Some(
                rf.ports
                    .iter()
                    .position(|p| {
                        p.name.eq_ignore_ascii_case(name)
                            || p.number.is_some_and(|n| n.to_string() == *name)
                    })
                    .ok_or_else(|| format!("unknown load port {name}"))?,
            );
        }
        let hb_sample = match self.flags.get("--analysis").map(String::as_str) {
            Some("hb") => self.flags.get("--source").map(|name| {
                aliases
                    .get(crate::cards::lowercase(name).as_ref())
                    .unwrap_or(name)
                    .as_str()
            }),
            _ => None,
        };
        self.check_support(&deck, &rf, &extra, uic, hb_sample)?;
        let mut router = router;
        aliases.append(&mut router.bipolar_aliases);
        let mut instance_cells = std::mem::take(&mut deck.instance_cells);
        instance_cells.append(&mut router.instance_cells);
        let selected_cells = std::mem::take(&mut router.selected_cells);
        let probe_tnom = std::mem::take(&mut router.probe_tnom);
        let geometry_scale = router.geometry_scale.unwrap_or(1.);
        router.bind(&mut deck, &loaded_libraries)?;
        // Share only the immutable network fits. Each trial still builds
        // fresh model state and applies its own nport multipliers.
        let networks = if self.campaign_sources.is_some() {
            &self.models.networks
        } else {
            &cache.networks
        };
        let lumped = self.flags.contains_key("--autonomous")
            || rf.hb_autonomous && matches!(self.requested.as_str(), "hb" | "pss" | "pnoise");
        let nports = rf
            .nports
            .drain(..)
            .map(|instance| networks.bind(instance, &mut inputs, self.campaign_sources, lumped))
            .collect::<Result<_>>()?;
        // A selected include or a bound nport can add inputs at this point.
        crate::machine::protect_reports(|path| inputs.contains(path))?;
        // File sources are registered directly with named_current, outside
        // SpiceDeck. Their nominal samples and phasors already include M.
        for (device, _) in &extra {
            if let crate::devices::Extra::FileSource {
                name, multiplier, ..
            } = device
            {
                if *multiplier != 1. {
                    current_multipliers.insert(name.clone(), *multiplier);
                }
            }
        }
        for (name, model) in &deck.models {
            if matches!(model.model_type.as_str(), "nmos" | "pmos")
                && model.numeric.iter().any(|(key, _)| key == "wd")
            {
                let _ = writeln!(
                    std::io::stderr(),
                    "warning: model {name}: ignoring unrecognized MOS1 parameter wd"
                );
            }
        }
        deck.meyer_mos1 = true;
        deck.capacitor_ic = startup.capacitors;
        deck.frequency_lines = self.line_domain == crate::mtline::Domain::Frequency;
        let mut loaded = LoadedDeck {
            hspice: self.hspice,
            info,
            geometry_scale,
            selected_cells,
            instance_cells,
            probe_tnom,
            stitched: self.stitched.clone(),
            rc_range: Default::default(),
            saves: {
                let mut saves = saves.clone();
                for (label, origin) in scoped_saves {
                    saves.insert(label, origin);
                }
                saves
            },
            osdi_libraries: loaded_libraries,
            osdi_load,
            uic,
            dc_list: None,
            standalone_dc_table: self.standalone_dc_table,
            current_multipliers,
            line_domain: self.line_domain,
            nports,
            sensitivity_nominals: std::mem::take(&mut rf.sensitivity_nominals),
            rf,
            coupled_windings: crate::devices::coupled_windings(&deck, &extra)?,
            periodic_stb: self.flags.contains_key("--periodic"),
            linearize_sources: self.linearize_sources,
            typed: self
                .typed
                .clone()
                .zip(self.flags.get("--typed-vams").map(PathBuf::from))
                .into_iter()
                .collect(),
            aliases,
            display_names: OnceLock::new(),
            spice_spellings: OnceLock::new(),
            probe_index: OnceLock::new(),
            device_index: OnceLock::new(),
            op_bias: OnceLock::new(),
            transient_probes: self.transient.then(|| {
                // Only sim with a dedicated RAW stream owns its input columns.
                // Batch and XWF share scalar bindings with the public output.
                let raw = self.flags.contains_key("--raw-out")
                    || (self.flags.contains_key("--netlist") && self.template.has_control_output());
                if !raw || self.flags.contains_key("--wave-out") {
                    TransientProbes::Scalar
                } else if self.flags.contains_key("--verify-ngspice") {
                    TransientProbes::Verify(OnceLock::new())
                } else {
                    TransientProbes::Full(OnceLock::new())
                }
            }),
            grids,
            base: deck,
            extra,
            measures: Vec::new(),
            four,
            soa,
            parasitics: self
                .parasitics
                .as_ref()
                .map(|net| pins.unwrap_or(net).clone()),
            sens_rc: sens_rc.cloned(),
            cache: cache.builder.clone(),
            coordinates,
            inputs,
        };
        if !uic {
            for (name, volts) in &loaded.capacitor_ic {
                let name = loaded.display_name(name);
                let _ = writeln!(std::io::stderr(), "{name}: capacitor ic={volts:e} is unused with DC operating-point initialization");
            }
        }
        if self.deferred_sources.is_some() {
            loaded.check_spice_names()?;
        }
        // Resolve after expansion, independently for every corner and .alter.
        if let Some(name) = self.template.dc_outer_path(index)? {
            let bias = *loaded
                .coordinates
                .get(name)
                .ok_or("missing outer DC coordinate")?;
            loaded.set_dc_source(name, bias)?;
        }
        let mut inner = loaded.base.dc.take();
        let mut outer = loaded.base.dc2.take();
        let mut tf = loaded.base.tf.take();
        let mut noise = loaded.base.noise.take();
        let mut stb = loaded.base.stb.take();
        for source in [
            inner.as_mut().map(|v| &mut v.source),
            outer.as_mut().map(|v| &mut v.source),
            dc_list.as_mut().map(|v| &mut v.source),
            tf.as_mut().map(|v| &mut v.input),
            stb.as_mut().map(|v| &mut v.probe),
        ]
        .into_iter()
        .flatten()
        {
            *source = loaded.element_name(source)?.to_owned();
        }
        if let Some(card) = &mut noise {
            let at = |msg: String| crate::front::located_at(loaded.rf.noise_origin.as_ref(), msg);
            card.input = loaded
                .independent_source(&card.input)
                .map_err(|e| at(format!(".noise input: {e}")))?
                .ok_or_else(|| {
                    at(format!(
                        ".noise input: unknown independent source '{}'",
                        card.input
                    ))
                })?
                .to_owned();
            crate::rf::check_frequencies(card.sweep.start, card.sweep.stop, &[])
                .map_err(|e| at(format!(".noise sweep: {e}")))?;
        }
        if let Some(zams_solve::SensOutput::Current(branch)) = tf.as_mut().map(|v| &mut v.output) {
            *branch = loaded.element_name(branch)?.to_owned();
        }
        // Keep RF sweeps on their native power-wave ports. Only the active
        // input needs a named voltage branch for the scalar source APIs.
        if self.requested == "tf" {
            if let Some(card) = &tf {
                loaded.rf.drive_port(&card.input);
            }
        } else if self.requested == "noise" {
            let input = self
                .flags
                .get("--source")
                .or_else(|| noise.as_ref().map(|card| &card.input));
            if let Some(input) = input {
                let name = loaded.element_name(input)?.to_owned();
                loaded.rf.drive_port(&name);
            }
        }
        loaded.base.tf = tf;
        loaded.base.noise = noise;
        loaded.base.stb = stb;
        loaded.base.dc = inner;
        loaded.base.dc2 = outer;
        loaded.dc_list = dc_list;
        let phase_units = spectre
            .and_then(|t| t.phase_units.as_deref())
            .or(self.phase_units);
        let mut measures = measures;
        for measure in &mut measures {
            if let Some(units) = phase_units {
                units.apply(measure);
            }
            measure
                .bind_names(&loaded)
                .map_err(|e| crate::front::located_at(measure.origin.as_ref(), e))?;
        }
        loaded.measures = measures;
        if let Some(m) = loaded.soa.iter().find(|m| m.assertion) {
            if loaded.tran.is_none() && !self.batch_has_tran {
                return Err(crate::front::located_at(
                    m.origin.as_ref(),
                    format!(".assert {} requires .tran", m.probe),
                )
                .into());
            }
            // Command-line noise is absent from the deck options consulted
            // by the deterministic SOA replay. Check each expanded point/draw.
            if self.transient && self.flags.contains_key("--noise-fmax") {
                return Err(crate::Exit::Input.error(crate::front::located_at(
                    m.origin.as_ref(),
                    ".assert does not support transient noise (--noise-fmax)",
                )));
            }
        }
        Ok(loaded)
    }
}

#[cfg(test)]
#[path = "../tests/support/milliohm_mesh.rs"]
mod milliohm_mesh;

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn issue_2098_ac_units_bind_even_without_an_analysis_flag() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("units.sp");
        let src = "mixed analyses
V1 in 0 DC 1 AC 1
R1 in o 1k
C1 o 0 1n
.meas ac ph find vp(o) at=100k
.tran 1n 10n
.ac dec 5 1k 1meg
.control
set units=radians
.endc
.end";
        std::fs::write(&file, src)?;
        for analysis in [None, Some("ac"), Some("tran")] {
            let deck = load_single_deck(&file, &BTreeMap::new(), false, analysis)?;
            let (_, hz, radians) = deck.measures[0].wire_objective()?;
            assert_eq!(hz, 100e3);
            assert!(radians);
        }
        std::fs::write(&file, src.replace(".meas ac", ".meas"))?;
        let err = load_deck(&file, &BTreeMap::new())
            .err()
            .expect("untyped .meas was ignored");
        assert!(
            err.to_string().contains("expected .meas tran|dc|ac"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn mixed_sources_start_transient_at_first_pwl_sample_after_dc() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("sources.sp");
        std::fs::write(dir.0.join("wave.txt"), "0 -3\n2 1\n")?;
        std::fs::write(
            &file,
            "independent biases
V1 x 0 DC 10 PWL(0 -2V 1 2V 2 6V) R=0 AC 3 TD=1
V2 y 0 DC 7 PWL FILE=\"wave.txt\"
.tran .25 5
.end",
        )?;
        let flags = BTreeMap::new();
        let (cards, network) = load_mixed_inputs(&file, &flags)?;
        let deck = single_point(&cards, &flags, network)?;
        let circuit = deck.circuit()?;
        let x = circuit.node("x").unwrap();
        let y = circuit.node("y").unwrap();
        let dc = circuit.dc(0., &Default::default())?;
        assert_eq!([dc[x.0], dc[y.0]], [10., 7.]);
        let sim = zams_solve::Simulator::new(circuit, deck.transient_config()?, vec![], true)?;
        assert_eq!(sim.time, 0.);
        assert_eq!([sim.voltage(x), sim.voltage(y)], [-2., -3.]);
        Ok(())
    }

    #[test]
    fn bsim4_probe_excludes_node_shunts() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("probe.sp");
        let sample = |options: &str| -> Result<_> {
            std::fs::write(
                &file,
                format!(
                    "BSIM4 inventory\n{options}
.model mn nmos level=54 vth0=.5 k1=.53 k2=-.0186
M1 d g s b mn l=160n w=1.1u
.end"
                ),
            )?;
            let deck = load_single_deck(&file, &BTreeMap::new(), false, Some("op"))?;
            let probe = deck.bsim4_probe(&deck.elements()[0])?;
            let pins = [1.5, 1.2, 0.1, 0.];
            let currents = probe.dc_residual(0., &pins)?;
            let (g, c) = probe.ac_jacobians(0., &pins)?;
            Ok((currents, g.get(0, 0), c.get(1, 1)))
        };
        let baseline = sample("")?;
        assert!(baseline.0[0] > 0. && baseline.2 > 0.);
        assert_eq!(sample(".options rshunt=1meg cshunt=1p")?, baseline);
        Ok(())
    }

    #[test]
    fn small_signal_mesh_has_only_voltage_unknowns() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("mesh.sp");
        for (side, r) in [(30, "1m"), (60, "1m"), (30, "100n")] {
            std::fs::write(&file, milliohm_mesh::deck(side, r))?;
            for analysis in ["ac", "noise", "tf"] {
                let deck = load_single_deck(&file, &BTreeMap::new(), false, Some(analysis))?;
                assert_eq!(
                    deck.circuit()?.initial().len(),
                    side * side,
                    "{analysis} {r}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn small_signal_link_checks_the_other_conductance_at_either_end() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("link.sp");
        for (left, right, rows) in [
            ("1k", "1k", 2),
            ("1k", "100k", 3),
            ("100k", "1k", 3),
            ("1k", "10meg", 3),
        ] {
            // At 100 kΩ the link conductance is exactly 1e9 times the load.
            let text = format!("* link\nRa a 0 {left}\nRs a b 100u\nRb b 0 {right}\n.end\n");
            std::fs::write(&file, text)?;
            let deck = load_single_deck(&file, &BTreeMap::new(), false, Some("ac"))?;
            assert_eq!(deck.circuit()?.initial().len(), rows, "{left} {right}");
        }
        Ok(())
    }

    #[test]
    fn tran_milliohm_mesh_with_ac_drive_has_no_resistor_branches() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("mesh.sp");
        std::fs::write(
            &file,
            "milliohm mesh
V1 a 0 dc 1 ac 1
R1 a b 1m
R2 a c 1m
R3 b d 1m
R4 c d 1m
RL d 0 1k
CL d 0 1n
.tran 1n 3n
.ac lin 3 1 3
.end",
        )?;
        let flags = BTreeMap::new();
        let deck = load_transient_deck(&file, &flags)?;
        let circuit = deck.circuit()?;
        // Four node voltages and the source current, even with both AC triggers.
        assert_eq!(circuit.initial().len(), 5);
        let mut sim = zams_solve::Simulator::new(circuit, deck.transient_config()?, vec![], true)?;
        sim.advance(deck.tran.unwrap().1)?;

        for analysis in ["dc", "ac", "xf", "pz", "tf", "noise"] {
            let deck = load_single_deck(&file, &flags, false, Some(analysis))?;
            assert_eq!(deck.circuit()?.initial().len(), 5, "{analysis}");
        }
        // HB with a PAC readout keeps ordinary resistors, bypassing the
        // spectrum-only CCVS conversion for sub-ohm current measurements.
        let flags = BTreeMap::from([("--pac".into(), String::new())]);
        let hb = load_single_deck(&file, &flags, false, Some("hb"))?;
        assert_eq!(hb.circuit()?.initial().len(), 5);
        Ok(())
    }

    #[test]
    fn fine_step_transients_pass_deck_preflight_without_running_the_grid() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("fine.sp");
        let flags = BTreeMap::new();
        for card in [".tran 1p 20u", ".tran 10p 1m"] {
            std::fs::write(
                &file,
                format!("fine steps\nV1 out 0 1\nR1 out 0 1k\n{card}\n.end"),
            )?;
            let (cards, rc) = load_inputs(&file, &flags, false, Some("tran"))?;
            let plan = DeckPlan::new(&cards, &flags, rc)?;
            let deck = plan.point(0, &plan.models)?;
            let (step, stop) = deck.tran.unwrap();
            crate::limits::transient(step, stop)?;
        }
        Ok(())
    }

    #[test]
    fn inline_ticer_seeds_nodeset_on_reduced_network() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("nodeset.sp");
        std::fs::write(
            &file,
            "series
V1 in 0 1
R1 in mid 10
R2 mid tap 10
R3 tap 0 10
.nodeset v(tap)=0.25
.tran 1n 3n
.end",
        )?;
        let flags = BTreeMap::new();
        let (cards, rc) = load_inputs(&file, &flags, false, Some("tran"))?;
        let mut plan = DeckPlan::new(&cards, &flags, rc)?;
        let options = crate::front::TransientOptions::new(true, Some(1e10), 1, None);
        plan.template.enable_optimizations(options)?;
        let mut deck = plan.point(0, &plan.models)?;
        let stats = plan.template.take_optimizations(0)?;
        assert_eq!((stats.eliminated, stats.branches), (1, (3, 2)));
        deck.parasitics = stats.network.map(Arc::new);
        let circuit = deck.circuit()?;
        assert!(circuit.node("mid").is_none());
        let tap = circuit.node("tap").unwrap();
        assert_eq!(circuit.initial()[tap.0], 0.25);
        Ok(())
    }

    #[test]
    fn cosim_config_selects_spice_view_and_tracks_input() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("deck.sp");
        let config = dir.0.join("views.cfg");
        std::fs::write(
            &file,
            "view selection
.subckt cell p
R1 p 0 1
.ends
.subckt cell__rtl p
R1 p 0 42
.ends
X1 out cell
.tran 1n 2n
.end",
        )?;
        let flags = BTreeMap::from([("--config".into(), config.display().to_string())]);
        std::fs::write(
            &config,
            "config c; design top; instance top.X1 use rtl; endconfig",
        )?;
        let deck = load_cosim_deck(&file, &flags)?;
        assert!(deck
            .inputs
            .contains(&zams_api::clean_canonicalize(&config)?));
        assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, 42.);
        std::fs::write(&config, "invalid")?;
        let err = load_cosim_deck(&file, &flags).err().unwrap().to_string();
        assert!(
            err.contains("--config") && err.contains("views.cfg"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn cosim_config_merges_before_spectre_view_selection() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("deck.scs");
        let config = dir.0.join("views.json");
        let src = "simulator lang=spectre
subckt cell (p)
R1 (p 0) resistor r=1
ends cell
subckt cell__rtl (p)
R1 (p 0) resistor r=42
ends cell__rtl
U (out) cell
amsd { ie scope=U low_ratio=.8 }
run tran stop=2n";
        std::fs::write(&file, src)?;
        std::fs::write(
            &config,
            r#"{"views":{"U":"rtl"},"ie_cards":{"*":{"high_ratio":0.9}}}"#,
        )?;
        let flags = BTreeMap::from([("--config".into(), config.display().to_string())]);
        let (cards, _) = load_inputs(&file, &flags, false, Some("tran"))?;
        let cfg = cards.cosim_config.unwrap();
        let ie = cfg.ie_for("top.U").params.model;
        assert_eq!((ie.low_ratio, ie.high_ratio), (0.8, 0.9));
        let deck = load_cosim_deck(&file, &flags)?;
        assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, 42.);

        std::fs::write(
            &file,
            src.replace("ie scope=U low_ratio=.8", "config inst=top.U view=spice"),
        )?;
        let err = load_cosim_deck(&file, &flags).err().unwrap().to_string();
        assert!(
            err.contains("duplicate view") && err.contains("deck.scs:"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn indexed_paths_match_spice_name_for_collisions_and_literal_escapes() {
        let names = [
            "x%2e1.a",
            "x%2e1%2ea",
            "x%2e1.a",
            "x%2e1.b",
            "x.1.b",
            "x%2e1.p%252e",
        ]
        .map(str::to_owned);
        let mut paths = ProbePaths::default();
        for name in &names {
            paths.insert(name).unwrap();
        }
        for probe in [
            "X.1.A",
            "x%2E1.a",
            "X.1.b",
            "x.1.p%2E",
            "x%2e1.p%252e",
            "x.1.p.",
            "x.1.missing",
        ] {
            let expected = crate::spice_name(names.iter(), probe).map(|path| path.unwrap_or(probe));
            assert_eq!(
                paths.lookup(probe).map_err(|e| e.to_string()),
                expected.map_err(|e| e.to_string()),
                "{probe}"
            );
        }
    }

    #[test]
    fn validated_hierarchy_stays_compact_through_circuit_build() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("array.sp");
        let body = "array
.subckt cell p
Rtop p mid 1k
Rbase mid 0 2k
.ends
Vrail rail 0 1
Xa rail cell
Xb rail cell";
        std::fs::write(&path, body)?;
        let reference = zams_solve::SpiceTemplate::from_file(&path)?.point_flat(0)?;
        let dc = |circuit: Circuit| -> Result<Vec<u64>> {
            Ok(circuit
                .dc(0., &zams_solve::linear::Backend::Auto)?
                .into_iter()
                .map(f64::to_bits)
                .collect())
        };
        // The fixture contains only independent sources and resistors.
        let expected = dc(unsafe { reference.build_circuit()? })?;
        for suffix in ["", "\n.if 0\nVbad rail 0 SIN(0 1 -1)\n.endif"] {
            std::fs::write(&path, format!("{body}{suffix}"))?;
            let cards = crate::cards::Cards::load(&path)?;
            let flags = BTreeMap::new();
            let plan = DeckPlan::new(&cards, &flags, None)?;
            let point = plan.point(0, &ModelCache::default())?;
            assert_eq!(dc(point.circuit()?)?, expected);
            let direct = crate::front::parse_spice_cards(&cards)?;
            for deck in [&point.base, &direct] {
                // The first explicit request for the flat view clones the
                // physical source location of each expanded resistor.
                let file = &cards.lines[1].source.as_ref().unwrap().file;
                let before = Arc::strong_count(file);
                let elements = deck.elements();
                assert!(Arc::strong_count(file) > before);
                assert_eq!(elements.len(), reference.elements().len());
                for (a, b) in elements.iter().zip(reference.elements()) {
                    assert_eq!(
                        (&a.name, &a.nodes, &a.args, a.kind, a.ac, &a.location),
                        (&b.name, &b.nodes, &b.args, b.kind, b.ac, &b.location)
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn k_card_errors_are_located_during_deck_loading() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("coupling.sp");
        for (args, reason) in [
            ("Lp Lmissing .5", "unknown coupled inductor lmissing"),
            ("Lmissing Ls .5", "unknown coupled inductor lmissing"),
            ("Rload Ls .5", "rload is not an inductor"),
            ("Lp Vdrive .5", "vdrive is not an inductor"),
            ("Lp Ebuf .5", "ebuf is not an inductor"),
            ("Lp Kbad .5", "kbad is not an inductor"),
            ("Lp lP .5", "self-coupling of inductor lp"),
            (
                "Lp Ls",
                "expected two inductor names and a coupling coefficient",
            ),
            ("Lp Ls {0 / 0}", "non-finite"),
            ("Lp Ls {1 / 0}", "non-finite"),
            ("Lp Ls 1e999", "non-finite"),
            ("Lp Ls NaN", "coefficient must be finite"),
            ("Lp Ls -Inf", "coefficient must be finite"),
            ("Lp Ls {gain + 1}", "[-1, 1]"),
            ("Lp Ls -1.01", "[-1, 1]"),
            ("Lp Ls {missing}", "undefined parameter missing"),
            ("Lp Ls .5 .4", "unexpected expression suffix"),
        ] {
            std::fs::write(
                &path,
                format!(
                    "transformer
Kbad {args}
.param gain=.25
Vdrive in 0 AC 1
Rload in a 1
Ebuf out 0 in 0 1
Lp a 0 1m
Ls b 0 4m"
                ),
            )?;
            let err = load_deck(&path, &Default::default())
                .err()
                .unwrap_or_else(|| panic!("accepted Kbad {args}"))
                .to_string();
            assert!(
                err.contains("coupling.sp:2: kbad:") && err.contains(reason),
                "{args}: {err}"
            );
        }
        Ok(())
    }

    #[test]
    fn k_card_cannot_bind_an_outer_winding_with_the_same_name() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("outer.sp");
        std::fs::write(
            dir.0.join("tx.inc"),
            ".subckt tx p\nK1 Lp Ls .5\nLp p 0 1m\n.ends",
        )?;
        std::fs::write(&path, "outer\n.include tx.inc\nLs b 0 4m\nX1 a tx")?;
        let err = load_deck(&path, &Default::default())
            .err()
            .expect("missing secondary in X1")
            .to_string();
        assert!(
            err.contains("tx.inc:2: x1.k1: unknown coupled inductor x1.ls"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn duplicate_k_cards_report_both_lines_in_their_instance() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("duplicate.sp");
        for pair in ["lp LS", "Ls LP"] {
            std::fs::write(
                &path,
                format!(
                    "transformer
.subckt tx a b
Kfirst Lp Ls .25
Lp a 0 1m
Ls b 0 4m
Ksecond {pair} -.25
.ends
X1 a b tx"
                ),
            )?;
            let err = load_deck(&path, &Default::default())
                .err()
                .unwrap_or_else(|| panic!("accepted duplicate pair {pair}"))
                .to_string();
            assert!(
                err.contains("duplicate.sp:6: x1.ksecond: duplicate K pair")
                    && err.contains("x1.lp")
                    && err.contains("x1.ls")
                    && err.contains("duplicate.sp:3: x1.kfirst"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn k_cards_preserve_signed_transformer_gain_across_scopes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("transformers.sp");
        std::fs::write(
            &path,
            "transformers
Vdrive in 0 AC 1
Rdrive in a 1
R1 in b 1
R2 in c 1
R3 in d 1
K1 lP LS -.5
Lp a 0 1m
Ls flat 0 4m
.subckt tx p s gain=-1
K1 LP ls {gain / 2}
Lp p 0 1m
Ls s 0 4m
.ends
X1 b nested tx
X2 c positive tx gain=2
X3 d negative tx gain=-2
.ac lin 1 1k 1k",
        )?;
        let deck = load_deck(&path, &Default::default())?;
        let circuit = deck.circuit()?;
        let points = circuit.ac_sweep(
            deck.ac.as_ref().unwrap(),
            &zams_solve::linear::Backend::Auto,
        )?;
        let voltage = |name| points[0].x[circuit.node(name).unwrap().0];
        // Open secondary voltage divided by primary voltage is k * sqrt(Ls/Lp).
        for (primary, node, expected) in [
            ("a", "flat", -1.),
            ("b", "nested", -1.),
            ("c", "positive", 2.),
            ("d", "negative", -2.),
        ] {
            let gain = voltage(node) / voltage(primary);
            assert!(
                (gain.re - expected).abs() < 1e-12 && gain.im.abs() < 1e-12,
                "{node}: {gain:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn noise_cards_preserve_native_terminals_and_frequency_bits() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("noise.sp");
        for card in [
            ".NOISE V(out+, ref) vIN DEC 7 1.23k 4.56meg",
            ".noise v(out+) IBIAS LIN 1 1k 1k",
            "noise V(out+,0) Vin oct {samples} {lo} {lo * 8}",
        ] {
            let text = format!(
                "noise\n{card}\n.param samples=3 lo=0.31k\nVin ref 0 AC 1\nIbias 0 out+ 1m\nR1 out+ ref 1k"
            );
            std::fs::write(&path, &text)?;
            let expected = zams_solve::parse_spice_str(&text, None)?.noise.unwrap();
            let deck = load_deck(&path, &Default::default())?;
            let actual = deck.noise.as_ref().unwrap();
            assert_eq!(actual.output, expected.output);
            assert_eq!(actual.input, expected.input);
            let (a, b) = (actual.sweep, expected.sweep);
            assert_eq!((a.scale, a.points), (b.scale, b.points));
            assert_eq!(a.start.to_bits(), b.start.to_bits());
            assert_eq!(a.stop.to_bits(), b.stop.to_bits());
            assert!(a
                .frequencies()?
                .into_iter()
                .map(f64::to_bits)
                .eq(b.frequencies()?.into_iter().map(f64::to_bits)));
        }
        Ok(())
    }

    #[test]
    fn noise_card_errors_are_located_during_deck_loading() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("noise.sp");
        for (args, reason) in [
            ("I(Vin) Vin dec 1 1 10", "output"),
            ("out Vin dec 1 1 10", "output"),
            ("V() Vin dec 1 1 10", "output"),
            ("V(,out) Vin dec 1 1 10", "output"),
            ("V(out,) Vin dec 1 1 10", "output"),
            ("V(out,,ref) Vin dec 1 1 10", "output"),
            ("V(out,ref,0) Vin dec 1 1 10", "output"),
            ("V(V(out)) Vin dec 1 1 10", "output"),
            ("V(out)extra Vin dec 1 1 10", "output"),
            ("V(out Vin dec 1 1 10", "output"),
            ("V(out)", "missing input source"),
            ("V(out) Dec 1 1 10", "missing input source"),
            (
                "V(out) Vmissing dec 1 1 10",
                "unknown independent source 'vmissing'",
            ),
            ("V(out) R1 dec 1 1 10", "unknown independent source 'r1'"),
            ("V(out) Vin log 1 1 10", "LIN, DEC or OCT"),
            ("V(out) Vin dec 1 1", "start stop"),
            ("V(out) Vin dec 0 1 10", "points per decade"),
            ("V(out) Vin dec -2 1 10", "points per decade"),
            ("V(out) Vin oct 1.5 1 10", "positive integer"),
            ("V(out) Vin lin 1 0 10", "positive finite frequencies"),
            ("V(out) Vin dec 1 -1 10", "positive finite frequencies"),
            ("V(out) Vin dec 1 1 0", "positive finite frequencies"),
            ("V(out) Vin dec 1 10k 1k", "stop frequency"),
            ("V(out) Vin dec 1 1 1e999", "positive finite frequencies"),
            ("V(out) Vin lin 2 1 1e308", "angular frequency"),
        ] {
            std::fs::write(
                &path,
                format!("noise\nVin in 0 1\nR1 in out 1k\n.noise {args}"),
            )?;
            let err = load_deck(&path, &Default::default())
                .err()
                .unwrap_or_else(|| panic!("accepted .noise {args}"))
                .to_string();
            assert!(
                err.contains("noise.sp:4") && err.contains(".noise") && err.contains(reason),
                "{args}: {err}"
            );
        }
        Ok(())
    }

    #[test]
    fn embedded_noise_card_keeps_its_location_and_source_alias() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("mixed.scs");
        let text = "simulator lang=spectre
drive (out 0) vsource dc=1
simulator lang=spice
.noise V(out) Drive lin 3 1 1.0000000000000002";
        std::fs::write(&path, text)?;
        let deck = load_deck(&path, &Default::default())?;
        assert_eq!(deck.noise.as_ref().unwrap().input, deck.name("drive"));
        let err = crate::analysis::prepare_sweep(&deck, "noise", &Default::default())
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("mixed.scs:4") && err.contains(".noise sweep"),
            "{err}"
        );
        for (bad, reason) in [
            ("V(out,) Drive", "output"),
            ("V(out) missing", "unknown independent source"),
        ] {
            std::fs::write(&path, text.replace("V(out) Drive", bad))?;
            let err = load_deck(&path, &Default::default())
                .err()
                .unwrap()
                .to_string();
            assert!(err.contains("mixed.scs:4") && err.contains(reason), "{err}");
        }
        Ok(())
    }

    #[test]
    fn noise_source_is_checked_in_the_selected_instance() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("cell.sp");
        let text = "noise
.subckt cell p
.if 0
.noise V(,) missing dec 0 0 0
.else
.noise V(p) Vref lin 1 1k 1k
.endif
Vref p 0 1
.ends
X1 out cell";
        std::fs::write(&path, text)?;
        let deck = load_deck(&path, &Default::default())?;
        let card = deck.noise.as_ref().unwrap();
        assert_eq!(card.input, "x1.vref");
        assert_eq!(card.output.0, "out");
        std::fs::write(&path, text.replace("Vref p", "Vother p"))?;
        let err = load_deck(&path, &Default::default())
            .err()
            .unwrap()
            .to_string();
        assert!(
            err.contains("cell.sp:6") && err.contains("x1.vref"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn osdi_load_enforces_captured_sidecar_before_opening_replacement() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("model.osdi");
        std::fs::write(&path, b"original")?;
        let sidecar = path.with_added_extension("sha256");
        std::fs::write(&sidecar, compile::osdi_sha256(&path)?)?;
        let request = LibraryRequest::from_sidecar(&path, false)?;
        #[cfg(not(target_os = "linux"))]
        zams_osdi::set_staging_directory(std::env::temp_dir());
        std::fs::write(&path, b"replaced")?;
        std::fs::write(&sidecar, compile::osdi_sha256(&path)?)?;
        let error = crate::front::ModelRouter::load_libraries(
            &[request],
            &ModelCache::default(),
            |_, _| panic!("unexpected native load"),
        )
        .err()
        .unwrap()
        .to_string();
        assert!(error.contains("SHA-256 mismatch"), "{error}");
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn osdi_receipts_apply_to_plan_and_worker_cache_hits() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("resistor.osdi");
        let source = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
        assert!(std::process::Command::new("cc")
            .args(["-shared", "-fPIC"])
            .arg(source)
            .args(["-lm", "-o"])
            .arg(&path)
            .status()?
            .success());
        let sidecar = path.with_added_extension("sha256");
        let digest = compile::osdi_sha256(&path)?;
        std::fs::write(&sidecar, format!("{digest}\r\n"))?;
        let file = dir.0.join("test.sp");
        std::fs::write(&file, "models\npre_osdi resistor.osdi\nR1 in 0 1k\n")?;
        let cards = crate::cards::Cards::load(&file)?;
        let flags = BTreeMap::new();
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let worker = ModelCache::default();
        let point = plan.point(0, &worker)?;
        assert_eq!(point.osdi_libraries[0].sha256(), Some(digest.as_str()));
        std::fs::write(sidecar, "0".repeat(64))?;
        for cache in [&plan.models, &worker] {
            let error = plan.point(0, cache).err().unwrap().to_string();
            assert!(error.contains("SHA-256 mismatch"), "{error}");
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn routing_and_worker_builders_use_the_same_loaded_library() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("resistor.osdi");
        let source = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
        assert!(std::process::Command::new("cc")
            .args(["-shared", "-fPIC"])
            .arg(source)
            .args(["-lm", "-o"])
            .arg(&path)
            .status()?
            .success());
        let path = zams_api::clean_canonicalize(&path)?;
        let file = dir.0.join("test.sp");
        std::fs::write(
            &file,
            "models\npre_osdi resistor.osdi\n.model rm resistor\nV1 in 0 1\nNr in 0 rm\n",
        )?;
        let cards = crate::cards::Cards::load(&file)?;
        let flags = BTreeMap::new();
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let serial = plan.point(0, &plan.models)?;
        let worker = ModelCache::default();
        let parallel = plan.point(0, &worker)?;
        let handle = plan
            .models
            .builder
            .lock()
            .unwrap()
            .library(&path)
            .unwrap()
            .clone();
        assert!(Arc::ptr_eq(
            &handle,
            worker.builder.lock().unwrap().library(&path).unwrap()
        ));
        // A second load from either builder would now fail.
        std::fs::rename(&path, dir.0.join("moved.osdi"))?;
        assert!(serial.circuit()?.traits().osdi);
        assert!(parallel.circuit()?.traits().osdi);
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn multi_osdi_loads_both_models_in_cli_order_before_deck_duplicates() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let mocks = Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock");
        let build = |name: &str| -> Result<PathBuf> {
            let path = dir.0.join(format!("{name}.osdi"));
            assert!(std::process::Command::new("cc")
                .args(["-shared", "-fPIC"])
                .arg(mocks.join(format!("mock_{name}.c")))
                .args(["-lm", "-o"])
                .arg(&path)
                .status()?
                .success());
            Ok(zams_api::clean_canonicalize(&path)?)
        };
        let resistor = build("resistor")?;
        let diode = build("diode")?;
        let file = dir.0.join("test.sp");
        std::fs::write(
            &file,
            "models\npre_osdi resistor.osdi\n.model rm resistor\n.model dm diode\n\
             V1 in 0 1\nNr in out rm\nNd out 0 dm\n.end\n",
        )?;
        let flags = crate::parse_flags(
            [
                "--osdi".into(),
                resistor.display().to_string(),
                "--osdi".into(),
                format!("{},{}", diode.display(), resistor.display()),
            ],
            &["--osdi"],
        )?
        .unwrap();
        let deck = load_deck(&file, &flags)?;
        assert_eq!(deck.libraries, [resistor, diode.clone()]);
        assert!(deck.circuit()?.traits().osdi);

        std::fs::write(diode.with_extension("osdi.sha256"), "bad")?;
        assert!(load_deck(&file, &flags)
            .err()
            .unwrap()
            .to_string()
            .contains("SHA-256 mismatch"));
        Ok(())
    }

    #[test]
    fn current_switch_zero_gmin_matches_explicit_teraohm() -> Result<()> {
        use zams_solve::{linear::Backend, GROUND};
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("switch.sp");
        for form in ["conductance", "branch"] {
            let solve = |roff: &str| -> Result<_> {
                std::fs::write(
                    &file,
                    format!(
                        "switch leakage
.options gmin=0 switch={form}
Vsense ctrl 0 0
V1 in 0 1
R1 in out 1T
W1 out 0 Vsense contact
.model contact csw(it=1 {roff})
.end"
                    ),
                )?;
                let mut c = load_deck(&file, &BTreeMap::new())?.circuit()?;
                let out = c.node("out").unwrap();
                let x = c.operating_point(None, None, &Backend::Auto)?;
                assert!((x[out.0] - 0.5).abs() < 1e-12, "{form} {roff}: {x:?}");
                let sens = c.dc_sensitivity((out, GROUND), &Backend::Auto)?;
                let i = sens
                    .parameters
                    .iter()
                    .position(|(k, _)| k == "w1.roff")
                    .unwrap();
                assert_eq!(sens.parameters[i].1, 1e12);
                assert!((sens.points[0].derivatives[i].re - 2.5e-13).abs() < 1e-24);
                Ok(x.len())
            };
            assert_eq!(solve("")?, solve("roff=1e12")?);
        }
        Ok(())
    }

    #[test]
    fn current_switch_zero_gmin_fixed_off_pstb_loop_gain() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("loop.sp");
        std::fs::write(
            &file,
            "switch feedback
.options gmin=0
Vsense ctrl 0 0
Vprobe p n 0
Rp p 0 1T
W1 n 0 Vsense contact
.model contact csw(it=1)
Gfb p 0 n 0 2p
.tran 10u 1m
.end",
        )?;
        let flags = BTreeMap::new();
        let deck = load_deck(&file, &flags)?;
        let mut circuit = deck.circuit()?;
        // Shooting accepts only fixed contacts. Vsense has no load, so its
        // current is identically zero and this switch stays off.
        let contact = circuit.switch_mut(0);
        assert!(!contact.on);
        contact.control = None;
        let resistances = deck.resistances(&circuit)?;
        let config = crate::periodic::forced_config(&deck, 1e-3, &flags)?;
        let sim = resistances.start(circuit, config, vec![])?;
        let orbit = crate::periodic::shoot(&sim, 1e-3, &flags, &resistances)?;
        let report = orbit.pstb(&[100.], "vprobe")?;
        // The 2 pS feedback sees two 1 TΩ shunts in parallel.
        let gain = report.points[0].return_ratio;
        assert!(
            (gain.re - 1.).abs() < 1e-10 && gain.im.abs() < 1e-10,
            "{gain:?}"
        );
        Ok(())
    }

    fn check_process_draws(src: &str, cases: &[(f64, f64)]) -> Result<()> {
        use crate::front::DrawLedger;
        use crate::spectre::statistics::Variation;

        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.scs");
        std::fs::write(&file, src)?;
        let flags = BTreeMap::new();
        let (cards, _) = load_inputs(&file, &flags, false, Some("dc"))?;
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let key = plan.template.draw_key(0);
        let site = key.named("process").named("x");
        for &(draw, expected) in cases {
            let ledger = DrawLedger::shifted(site.0, draw);
            let deck = plan.build_point(
                0,
                Some(Variation::Process),
                key.frozen(&ledger),
                &ModelCache::default(),
            )?;
            assert_eq!(dc_source_value(&deck.elements()[0].args), Some(expected));
        }
        Ok(())
    }

    const BRANCH_LAWS: &str = "simulator lang=spectre
parameters x=0
if (x > 0) {
  statistics { process { vary x dist=gauss std=2 } }
} else {
  statistics { process { vary x dist=gauss std=1 } }
}
simulator lang=spice
V1 out 0 {x}";

    const BRANCH_VIEWS: &str = "simulator lang=spectre
parameters x=0
amsd { config inst=U view=rtl }
subckt low (p)
V1 (p 0) vsource dc=1
ends low
subckt low__rtl (p)
V1 (p 0) vsource dc=10
ends low__rtl
subckt high (p)
V1 (p 0) vsource dc=2
ends high
subckt high__rtl (p)
V1 (p 0) vsource dc=20
ends high__rtl
if (x > 0) { U (out) high } else { U (out) low }";

    #[test]
    fn structural_sweep_checks_views_in_each_arm() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("views.scs");
        let config = dir.0.join("views.cfg");
        std::fs::write(&config, r#"{"views":{"U":"rtl"}}"#)?;
        let flags = BTreeMap::from([("--config".into(), config.display().to_string())]);
        let circuit = BRANCH_VIEWS.replace("amsd { config inst=U view=rtl }", "");
        let src = format!("{circuit}\nsimulator lang=spice\n.step param x list 0 1");
        std::fs::write(&file, &src)?;
        let (cards, _) = load_inputs(&file, &flags, false, Some("dc"))?;
        let template = crate::front::Template::new(&cards, 0)?;
        for (point, expected) in [10., 20.].into_iter().enumerate() {
            let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
            assert_eq!(dc_source_value(&deck.elements()[0].args), Some(expected));
        }
        std::fs::write(&file, src.replace("high__rtl", "other"))?;
        let (cards, _) = load_inputs(&file, &flags, false, Some("dc"))?;
        let err = crate::front::Template::new(&cards, 0)
            .err()
            .unwrap()
            .to_string();
        assert!(
            err.contains("missing sibling subcircuit high__rtl"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn structural_replay_checks_views_in_selected_arm() -> Result<()> {
        let src = format!("{BRANCH_VIEWS}\nstatistics {{ process {{ vary x dist=gauss std=1 }} }}");
        check_process_draws(&src, &[(-0.5, 10.), (0.5, 20.)])?;
        let conditional = src.replace(
            "amsd { config inst=U view=rtl }",
            "if (x > 0) { amsd { config inst=U view=rtl } }",
        );
        check_process_draws(&conditional, &[(-0.5, 1.), (0.5, 20.)])?;
        let missing = src.replace("high__rtl", "other");
        check_process_draws(&missing, &[(-0.5, 10.)])?;
        let err = check_process_draws(&missing, &[(0.5, 20.)])
            .unwrap_err()
            .to_string();
        assert!(
            err.contains("missing sibling subcircuit high__rtl"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn mixed_structural_if_uses_selected_process_width() -> Result<()> {
        check_process_draws(BRANCH_LAWS, &[(0.5, 1.), (-0.5, -0.5)])
    }

    #[test]
    fn mixed_structural_if_rejects_self_contradictory_laws() {
        let src = BRANCH_LAWS.replace("std=2", "std=0");
        let err = check_process_draws(&src, &[(0.5, 0.)]).unwrap_err();
        assert!(
            err.to_string()
                .contains("selected statistics change the structural condition"),
            "{err}"
        );
    }

    #[test]
    fn mixed_structural_if_reselects_spice_bias_for_process_draw() -> Result<()> {
        check_process_draws(
            "simulator lang=spectre
parameters x=0
statistics { process { vary x dist=gauss std=1 } }
if (x > 0) { parameters level=1 } else { parameters level=-1 }
simulator lang=spice
V1 out 0 {level+x}",
            &[(0.5, 1.5), (-0.5, -1.5), (0., -1.)],
        )
    }

    #[test]
    fn set_dc_source_accepts_public_spectre_names() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.scs");
        std::fs::write(
            &file,
            "simulator lang=spectre\ndrive (out 0) vsource dc=1 mag=1\nload (out 0) resistor r=1k",
        )?;
        let mut deck = load_deck(&file, &BTreeMap::new())?;
        assert!(deck.has_dc_source("Drive")?);
        assert_ne!(deck.name("drive"), "drive");
        deck.set_dc_source("Drive", 2.)?;
        let mut circuit = deck.circuit()?;
        let point = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
        assert_eq!(point[circuit.node("out").unwrap().0], 2.);
        Ok(())
    }

    #[test]
    fn ngspice_expressions_decode_components_after_resolving_current_aliases() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("test.sp");
        std::fs::write(&file, "test\nV1 in 0 1\nR1 in 0 1k\n.end\n")?;
        let mut deck = load_deck(&file, &BTreeMap::new())?;
        deck.aliases.insert("monitor".into(), "x1.x2.vsense".into());
        for (label, expected) in [
            ("i(v1)", "i(v1)"),
            ("i(@r1[i])", "@r1[i]"),
            ("@r1[p]", "@r1[p]"),
            ("i(monitor)", "i(v.x1.x2.vsense)"),
            ("i(x1.lcoil)", "i(l.x1.lcoil)"),
            ("i(v%2esense)", "i(v.sense)"),
            ("i(x%2e1.vs%2e1)", "i(v.x.1.vs.1)"),
            ("i(x1.v%252e)", r#"i("v.x1.v%2e")"#),
            ("v(x1%2ex2.m)", "v(x1.x2.m)"),
            ("v(x%252e.m)", r#"v("x%2e.m")"#),
        ] {
            let probe = Probe::waveform(label)?;
            assert_eq!(
                probe.ngspice_expression(&deck, Node(0), &Default::default())?,
                expected
            );
            assert_eq!(probe.to_string(), label);
        }
        assert_eq!(
            Probe::parse("v(0)")?.ngspice_expression(
                &deck,
                zams_solve::GROUND,
                &Default::default()
            )?,
            "0*time"
        );
        Ok(())
    }

    #[test]
    fn plans_and_loaded_points_can_cross_worker_boundaries() {
        fn send_sync<T: Send + Sync>() {}
        send_sync::<DeckPlan<'_>>();
        send_sync::<LoadedDeck>();
    }
}
