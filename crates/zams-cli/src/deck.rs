mod typed;
use crate::{compile, Result};
use std::collections::{BTreeMap, BTreeSet};
use std::{
    fmt,
    path::{Path, PathBuf},
    sync::{Arc, Mutex},
};
pub(crate) use typed::TypedLaw;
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
        args.strip_suffix(')').ok_or("expected V(node[,ref])")?
    } else if label.contains(',') {
        return Err("expected V(node[,ref])".into());
    } else {
        label
    };
    let (p, n) = args
        .split_once(',')
        .map_or((args, None), |(p, n)| (p, Some(n.trim())));
    let p = p.trim();
    if std::iter::once(p)
        .chain(n)
        .any(|s| s.is_empty() || s.contains([',', '(', ')']) || s.contains(char::is_whitespace))
    {
        return Err("expected V(node[,ref])".into());
    }
    Ok((p, n))
}

#[derive(Clone, Debug)]
pub(super) enum Probe {
    Voltage(String),
    Current(String),
}

impl Probe {
    pub(super) fn parse(label: &str) -> Result<Self> {
        let label = label.to_ascii_lowercase();
        let (kind, name) = label
            .strip_suffix(')')
            .and_then(|s| s.split_once('('))
            .filter(|(_, name)| {
                !name.is_empty()
                    && name
                        .chars()
                        .all(|c| c.is_ascii_alphanumeric() || "_.$:#-/%[]".contains(c))
            })
            .ok_or("expected --probe v(node) or i(branch)")?;
        match kind {
            "v" => Ok(Self::Voltage(name.into())),
            "i" => Ok(Self::Current(name.into())),
            _ => Err("expected --probe v(node) or i(branch)".into()),
        }
    }

    pub(super) fn resolve(&self, circuit: &Circuit) -> Result<Node> {
        match self {
            Self::Voltage(name) => circuit.probe_node(name),
            Self::Current(name) => circuit.branch(name),
        }
        .ok_or_else(|| format!("unknown probe {self}").into())
    }

    /// Render a wrdata expression without changing the public probe label.
    pub(super) fn ngspice_expression(&self, deck: &LoadedDeck, node: Node) -> Result<String> {
        if node == zams_solve::GROUND {
            return Ok("0*time".into());
        }
        let (kind, mut vector) = match self {
            Self::Voltage(name) => ('v', crate::spice_spelling(deck.node_name(name)?)),
            Self::Current(name) => {
                let name = deck.element_name(name)?;
                // Only unescaped dots separate instances. ngspice prefixes a
                // subcircuit branch with the leaf's device letter, e.g. v.x1.vs.
                let designator = name
                    .rsplit_once('.')
                    .and_then(|(_, leaf)| leaf.chars().next());
                let mut branch = crate::spice_spelling(name);
                if let Some(letter) = designator {
                    branch = format!("{letter}.{branch}");
                }
                ('i', branch)
            }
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
            Self::Voltage(name) => write!(f, "v({name})"),
            Self::Current(name) => write!(f, "i({name})"),
        }
    }
}

// The worker and the decks it elaborates retain the same native model cache.
pub(super) type ModelCache = Arc<Mutex<zams_solve::DeckModelCache>>;

// Assembly index and contributor names for the bound typed device.
pub(super) struct TypedNoise {
    pub index: usize,
    pub name: String,
    labels: BTreeMap<String, String>,
}

impl TypedNoise {
    pub fn label<'a>(&'a self, source: &'a str) -> &'a str {
        self.labels.get(source).map_or(source, String::as_str)
    }

    pub fn has_repeated_labels(&self) -> bool {
        let mut seen = BTreeSet::new();
        self.labels.values().any(|label| !seen.insert(label))
    }

    // Calls can drive different branches. Sum their transferred powers, keeping
    // native and anonymous sources distinct even if a user copies their names.
    pub fn combine(&self, contributors: &mut Vec<(Arc<str>, f64)>, k: usize) {
        let mut totals = BTreeMap::new();
        for (id, power) in contributors.iter() {
            if let Some(label) = self.labels.get(id.as_ref()) {
                *totals.entry(label).or_insert(0.) += power;
            }
        }
        contributors.retain_mut(|(id, power)| {
            let Some(label) = self.labels.get(id.as_ref()) else {
                return true;
            };
            let Some(total) = totals.remove(label) else {
                return false;
            };
            *power = total;
            true
        });
        contributors.sort_by(|a, b| b.1.total_cmp(&a.1));
        contributors.truncate(k);
    }
}

#[derive(PartialEq)]
pub(super) struct DcList {
    pub source: String,
    pub values: Vec<f64>,
}

pub(super) struct LoadedDeck {
    pub base: SpiceDeck,
    pub(super) line_domain: crate::mtline::Domain,
    pub rf: crate::rf::Deck,
    pub(super) nports: Vec<crate::touchstone::Bound>,
    pub(crate) typed: Vec<(Arc<TypedLaw>, PathBuf)>,
    pub four: Vec<crate::four::Request>,
    pub soa: Vec<crate::soa::Monitor>,
    pub measures: Vec<crate::measure::Measure>,
    pub inputs: BTreeSet<std::path::PathBuf>,
    pub(super) extra: Vec<crate::devices::LocatedExtra>,
    coupled_windings: BTreeMap<String, f64>,
    pub parasitics: Option<Arc<crate::rc::Network>>,
    cache: ModelCache,
    aliases: BTreeMap<String, String>,
    pub grids: BTreeMap<String, crate::spectre::FrequencyGrid<f64>>,
    pub coordinates: BTreeMap<String, f64>,
    pub dc_list: Option<DcList>,
    current_multipliers: BTreeMap<String, f64>,
    pub dc_values: Option<Arc<crate::rows::RowAxis>>,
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

impl LoadedDeck {
    pub fn name<'a>(&'a self, name: &'a str) -> &'a str {
        self.aliases
            .get(&name.to_ascii_lowercase())
            .map_or(name, String::as_str)
    }
    // Branches and nodes have separate namespaces. Match the public path
    // before mapping its leaf to the name stamped by the Spectre lowering.
    pub fn element_name<'a>(&'a self, name: &'a str) -> Result<&'a str> {
        if !name.contains(['.', '%']) {
            return Ok(self.name(name));
        }
        let extra = self.extra.iter().filter_map(|(device, _)| {
            use crate::devices::Extra::*;
            match device {
                FileSource { name, .. }
                | CurrentSwitch { name, .. }
                | Linear { name, .. }
                | Behavior { name, .. }
                | Laplace { name, .. } => Some(name),
                _ => None,
            }
        });
        let names = self
            .aliases
            .keys()
            .chain(self.elements().iter().map(|e| &e.name))
            .chain(extra);
        Ok(self.name(crate::spice_name(names, name)?.unwrap_or(name)))
    }
    pub fn node_name<'a>(&'a self, name: &'a str) -> Result<&'a str> {
        if !name.contains(['.', '%']) {
            return Ok(name);
        }
        // File and behavioral sources can introduce a terminal that does
        // not occur on any primitive card.
        let extra = self
            .extra
            .iter()
            .flat_map(|(device, _)| {
                use crate::devices::Extra::*;
                match device {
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
                }
            })
            .flatten();
        let names = self.elements().iter().flat_map(|e| &e.nodes).chain(extra);
        Ok(crate::spice_name(names, name)?.unwrap_or(name))
    }
    pub fn display_name<'a>(&'a self, name: &'a str) -> &'a str {
        self.aliases
            .iter()
            .find(|(_, v)| v.as_str() == name)
            .map_or(name, |(k, _)| k.as_str())
    }
    pub fn resolve(&self, probe: &Probe, circuit: &Circuit) -> Result<Node> {
        match probe {
            Probe::Current(name) => circuit.branch(self.element_name(name)?),
            Probe::Voltage(name) => circuit.probe_node(self.node_name(name)?),
        }
        .ok_or_else(|| format!("unknown probe {probe}").into())
    }
    pub(super) fn independent_sources(&self) -> impl Iterator<Item = (&str, bool, &[String])> {
        self.elements()
            .iter()
            .filter(|e| matches!(e.kind, 'v' | 'i'))
            .map(|e| (e.name.as_str(), e.kind == 'v', e.nodes.as_slice()))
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

    pub fn has_dc_source(&self, local: &str) -> Result<bool> {
        let name = self.element_name(local)?;
        Ok(self
            .independent_sources()
            .any(|(source, _, _)| source.eq_ignore_ascii_case(name)))
    }
    pub fn set_dc_start(&mut self) -> Result<()> {
        if let Some(list) = &self.dc_list {
            return self.set_dc_source(&list.source.clone(), list.values[0]);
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

    pub fn set_dc_source(&mut self, name: &str, value: f64) -> Result<()> {
        let name = self.element_name(name)?.to_owned();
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

    pub fn finish_circuit(&self, builder: zams_solve::CircuitBuilder) -> Result<Circuit> {
        self.finish_circuit_at(builder, 0.)
    }

    pub fn finish_circuit_at(
        &self,
        builder: zams_solve::CircuitBuilder,
        time: f64,
    ) -> Result<Circuit> {
        let mut circuit = builder.build()?;
        self.validate_feedback_dc(&mut circuit, time)?;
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
        Ok(self.assemble(false, None)?.0)
    }

    pub fn builder_from(&self, base: &SpiceDeck) -> Result<zams_solve::CircuitBuilder> {
        let mut builder = self.base_builder(base, None)?;
        self.stamp_typed(&mut builder, false, false)?;
        Ok(builder)
    }

    pub fn noise_circuit(&self) -> Result<(Circuit, Option<TypedNoise>)> {
        let (builder, noise) = self.assemble(true, None)?;
        Ok((self.finish_circuit(builder)?, noise))
    }

    pub(crate) fn assemble(
        &self,
        capture_noise: bool,
        channels: Option<&mut Vec<crate::rf::NoiseChannel>>,
    ) -> Result<(zams_solve::CircuitBuilder, Option<TypedNoise>)> {
        let mut builder = self.base_builder(&self.base, channels)?;
        let noise = self.stamp_typed(&mut builder, capture_noise, false)?;
        Ok((builder, noise))
    }

    pub fn restart(
        &self,
        circuit: Circuit,
        mut config: zams_solve::Config,
        path: &Path,
    ) -> Result<(zams_solve::Simulator, Vec<u8>)> {
        use std::io::{BufRead, BufReader, Seek};
        use zams_solve::Simulator;
        let mut image = BufReader::new(std::fs::File::open(path)?);
        // XAMSCKP2 stores the writer's worker count after the two hashes.
        // Let the solver validate the intact image with that budget before
        // switching both the integrator and circuit to the reader's budget.
        let workers = config.osdi_workers;
        if let Some(word) = image
            .fill_buf()?
            .strip_prefix(b"XAMSCKP2")
            .and_then(|h| h.get(16..24))
        {
            let saved = u64::from_le_bytes(word.try_into()?);
            if (1..=20).contains(&saved) {
                config.osdi_workers = saved as usize;
            }
        }
        let (mut sim, context) =
            match Simulator::from_analog_checkpoint(circuit, config.clone(), true, &mut image) {
                Err(zams_api::AmsError::ProtocolViolation(msg))
                    if !self.typed.is_empty()
                        && msg == "analog checkpoint circuit or configuration mismatch" =>
                {
                    image.rewind()?;
                    let mut builder = self.base_builder(&self.base, None)?;
                    self.stamp_typed(&mut builder, false, true)?;
                    Simulator::from_analog_checkpoint(
                        self.finish_circuit(builder)?,
                        config,
                        true,
                        image,
                    )?
                }
                result => result?,
            };
        sim.config.osdi_workers = workers;
        sim.circuit.set_osdi_workers(workers);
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
    pub(super) fn base_builder(
        &self,
        base: &SpiceDeck,
        channels: Option<&mut Vec<crate::rf::NoiseChannel>>,
    ) -> Result<zams_solve::CircuitBuilder> {
        self.base_builder_with_drives(base, channels, None)
    }

    pub(super) fn circuit_with_drives(
        &self,
        drives: &mut BTreeMap<Node, crate::devices::VoltageDrive>,
    ) -> Result<Circuit> {
        let mut builder = self.base_builder_with_drives(&self.base, None, Some(drives))?;
        self.stamp_typed(&mut builder, false, false)?;
        self.finish_circuit(builder)
    }

    fn base_builder_with_drives(
        &self,
        base: &SpiceDeck,
        mut channels: Option<&mut Vec<crate::rf::NoiseChannel>>,
        drives: Option<&mut BTreeMap<Node, crate::devices::VoltageDrive>>,
    ) -> Result<zams_solve::CircuitBuilder> {
        // DeckPlan validates native library paths before handing out a point.
        let mut b = unsafe { base.circuit_builder_cached(&mut self.cache.lock().unwrap())? };
        self.rf.stamp(&mut b)?;
        for line in &self.rf.lines {
            line.stamp(&mut b, self.line_domain, channels.as_deref_mut())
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
        crate::devices::stamp(
            &self.coupled_windings,
            &self.extra,
            branch_switch,
            default_roff,
            &mut b,
            drives,
        )?;
        if let Some(rc) = &self.parasitics {
            rc.stamp(&mut b);
        }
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
            let mut device =
                zams_cli::vams::TypedDevice::bind(b, ir.clone(), nodes, temp_c + 273.15)
                    .map_err(|d| vams_diagnostic(path, d))?;
            if legacy_fingerprint {
                device.use_legacy_checkpoint_fingerprint();
            }
            let index = b.device(Box::new(device));
            if capture_noise && !(ir.noise_rows().is_empty() && ir.flicker_rows().is_empty()) {
                let mut labels = BTreeMap::new();
                for (kind, rows) in [("source", ir.noise_rows()), ("flicker", ir.flicker_rows())] {
                    for (j, row) in rows.iter().enumerate() {
                        if let Some(label) = &row.label {
                            labels.insert(format!("device[{index}].{kind}[{j}]"), label.clone());
                        }
                    }
                }
                noise = Some(TypedNoise {
                    index,
                    name: path.display().to_string(),
                    labels,
                });
            }
        }
        Ok(noise)
    }
}

pub(super) fn load_deck(path: &Path, flags: &BTreeMap<String, String>) -> Result<LoadedDeck> {
    load_analysis_deck(path, flags, false)
}

/// A standalone cosimulation uses the same die as trial zero of a batch.
pub(super) fn load_cosim_deck(path: &Path, flags: &BTreeMap<String, String>) -> Result<LoadedDeck> {
    let (cards, parasitics) = load_inputs(path, flags, false, Some("tran"))?;
    let plan = DeckPlan::new(&cards, flags, parasitics)?;
    if plan.template.point_count() != 1 {
        return Err(
            "this command requires a single deck point; use cosim --sweep for scalar results"
                .into(),
        );
    }
    plan.point_for_run(0, 0, &ModelCache::default())
}

pub(super) fn load_analysis_deck(
    path: &Path,
    flags: &BTreeMap<String, String>,
    noise_analysis: bool,
) -> Result<LoadedDeck> {
    let meters = noise_analysis
        && flags.contains_key("--period")
        && flags.contains_key("--top-k")
        && !flags.contains_key("--autonomous");
    let (cards, parasitics) = load_inputs(path, flags, meters, None)?;
    let plan = DeckPlan::new(&cards, flags, parasitics)?;
    if plan.template.point_count() != 1 {
        return Err("this command requires a single deck point".into());
    }
    plan.point(0, &ModelCache::default())
}

pub(super) struct DeckPlan<'a> {
    pub template: crate::front::Template<'a>,
    pub resample_params: bool,
    pub line_domain: crate::mtline::Domain,
    use_sp_ports: bool,
    mismatch: &'a crate::spectre::MatchCard,
    statistics: Option<&'a crate::spectre::statistics::Statistics>,
    variation: crate::spectre::statistics::Variation,
    inputs: BTreeSet<PathBuf>,
    verified: Mutex<BTreeSet<PathBuf>>,
    networks: crate::touchstone::Cache,
    routing_libraries: Mutex<BTreeMap<PathBuf, Arc<zams_osdi::OsdiLibrary>>>,
    parasitics: Option<Arc<crate::rc::Network>>,
    artifact: Option<compile::Artifact>,
    typed: Option<Arc<TypedLaw>>,
    flags: &'a BTreeMap<String, String>,
}
type Inputs = (crate::cards::Cards, Option<Arc<crate::rc::Network>>);
pub(super) fn load_inputs(
    path: &Path,
    flags: &BTreeMap<String, String>,
    meters: bool,
    analysis: Option<&str>,
) -> Result<Inputs> {
    let periodic_stb = analysis == Some("stb") && flags.contains_key("--periodic");
    let mut cards =
        crate::cards::Cards::load_with_line_meters(path, meters, analysis, periodic_stb)?;
    // Only Spectre readout cards can implicitly select a sideband ranking.
    if cards.spectre.is_empty() {
        cards.meter_native_lines &=
            flags.contains_key("--top-k") || flags.contains_key("--sideband");
    }
    let network = if let Some(file) = flags.get("--parasitics") {
        let path = Path::new(file)
            .canonicalize()
            .map_err(|e| format!("--parasitics {file}: {e}"))?;
        let rc =
            crate::rc::Network::load(&path).map_err(|e| format!("--parasitics {file}: {e}"))?;
        if rc.has_pins() {
            cards.spice_lines()?;
        }
        cards.inputs.insert(path);
        Some(Arc::new(rc))
    } else {
        None
    };
    Ok((cards, network))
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
        Self::with_grid_ledger(cards, flags, parasitics, None)
    }

    pub fn with_grid_ledger(
        cards: &'a crate::cards::Cards,
        flags: &'a BTreeMap<String, String>,
        parasitics: Option<Arc<crate::rc::Network>>,
        grid: Option<&crate::front::DrawLedger>,
    ) -> Result<Self> {
        let spice_draws = cards.has_spice_draws();
        if flags.contains_key("--variation")
            && cards.statistics.is_none()
            && !(cards.spectre.is_empty() && spice_draws && flags["--variation"] == "mismatch")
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
        let key = crate::front::DrawKey::new(seed, 0);
        let template = crate::front::Template::with_pins(
            cards,
            seed,
            parasitics.clone().filter(|rc| rc.has_pins()),
            grid.map_or(key, |ledger| key.frozen(ledger)),
        )?;
        if grid.is_some_and(|g| !g.is_empty()) {
            return Err(
                "mismatch analysis requires sweep coordinates independent of statistical draws"
                    .into(),
            );
        }
        let mut inputs = cards.inputs.clone();
        let typed = if let Some(path) = flags.get("--typed-vams") {
            if flags.contains_key("--vams") {
                return Err("choose one of --typed-vams and --vams".into());
            }
            let source = std::fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?;
            let law = TypedLaw::compile(&source, Path::new(path), flags.get("--top").cloned())?;
            inputs.insert(Path::new(path).canonicalize()?);
            Some(Arc::new(law))
        } else {
            None
        };
        let artifact = if flags.contains_key("--vams") {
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
            template,
            line_domain: crate::mtline::Domain::Transient,
            use_sp_ports: cards.analysis.as_deref() == Some("sp")
                || (cards.analysis.as_deref() == Some("hb") && flags.contains_key("--sp")),
            resample_params: cards.statistics.is_some() || spice_draws,
            mismatch: &cards.mismatch,
            statistics: cards.statistics.as_deref(),
            variation: crate::spectre::statistics::Variation::parse(
                flags.get("--variation").map_or("all", String::as_str),
            )?,
            inputs,
            verified: Default::default(),
            networks: Default::default(),
            routing_libraries: Default::default(),
            parasitics,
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

    pub fn frozen_point(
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
    fn build_point(
        &self,
        index: usize,
        variation: Option<crate::spectre::statistics::Variation>,
        key: crate::front::DrawKey,
        cache: &ModelCache,
    ) -> Result<LoadedDeck> {
        let spectre = self.template.spectre_at(index)?;
        let dc_values = spectre.and_then(|t| t.dc_values.clone());
        let stats = variation
            .zip(spectre.map_or(self.statistics, |t| t.statistics.as_deref()))
            .map(|(v, s)| crate::spectre::statistics::Trial::new(s, v));
        let elaborate = || {
            let mut inputs = self.inputs.clone();
            let sampled = match (spectre.and_then(|t| t.sampling.as_ref()), stats.as_ref()) {
                (Some(layout), trial) if trial.is_some() || layout.conditional => {
                    Some(layout.sample(
                        self.template.point_parameters(index)?,
                        key,
                        trial,
                        &mut inputs,
                    )?)
                }
                _ => None,
            };
            let deck = self.template.elaborate_sample(
                index,
                key,
                &mut inputs,
                stats.as_ref(),
                sampled.as_ref(),
            )?;
            Ok((sampled, deck, inputs))
        };
        let (
            sampled,
            (
                (
                    mut deck,
                    extra,
                    measures,
                    mut four,
                    soa,
                    router,
                    mut rf,
                    mut dc_list,
                    mut current_multipliers,
                ),
                coordinates,
            ),
            mut inputs,
        ) = match &stats {
            Some(trial) => trial.replay(elaborate)?,
            None => elaborate()?,
        };
        let mismatch = spectre.map_or(self.mismatch, |t| &t.mismatch);
        let spectre = sampled.as_ref().or(spectre);
        if let Some(lib) = self.flags.get("--osdi") {
            deck.libraries.insert(0, lib.into());
        }
        let mut libraries = BTreeSet::new();
        for lib in &mut deck.libraries {
            *lib = lib
                .canonicalize()
                .map_err(|e| format!("OSDI library {}: {e}", lib.display()))?;
            let mut verified = self.verified.lock().unwrap();
            if !verified.contains(lib) {
                compile::verify_osdi_digest(lib, false)?;
                verified.insert(lib.clone());
            }
        }
        deck.libraries.retain(|lib| libraries.insert(lib.clone()));
        if let Some(artifact) = &self.artifact {
            let used = deck
                .elements()
                .iter()
                .filter(|e| matches!(e.kind, 'm' | 'n'))
                .filter_map(|e| deck.models.get(&e.args[0]))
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
        let load = |paths: &[PathBuf]| {
            crate::front::ModelRouter::libraries(paths, &self.routing_libraries)
        };
        let mut loaded_libraries = load(&deck.libraries)?;
        if self.artifact.is_none() {
            let explicit = deck.libraries.len();
            crate::pdk::bind(
                &mut deck,
                &mut self.verified.lock().unwrap(),
                &loaded_libraries,
            )?;
            loaded_libraries.extend(load(&deck.libraries[explicit..])?);
        }
        if deck.libraries.is_empty() {
            if let Some((name, origin)) = spectre.and_then(|s| s.osdi.as_ref()) {
                return Err(
                    format!("{origin}: Spectre model {name} requires an OSDI library").into(),
                );
            }
        }

        inputs.extend(deck.libraries.iter().cloned());
        let aliases = spectre.map(|t| t.aliases(&deck)).unwrap_or_default();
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
        let mut grids = spectre
            .map(|t| t.frequency_grids(&mut deck, &mut rf))
            .transpose()?
            .unwrap_or_default();
        if let Some(grid) = mismatch.bind(&mut deck, &mut rf)? {
            grids.insert("ac".into(), grid);
        }
        rf.order_ports(self.use_sp_ports)?;
        router.bind(&mut deck, &loaded_libraries)?;
        let nports = rf
            .nports
            .drain(..)
            .map(|instance| self.networks.bind(instance, &mut inputs))
            .collect::<Result<_>>()?;
        for (device, _) in &extra {
            if let crate::devices::Extra::FileSource {
                name, multiplier, ..
            } = device
            {
                let m = multiplier.apply(1.)?;
                if m != 1. {
                    current_multipliers.insert(name.clone(), m);
                }
            }
        }
        let mut loaded = LoadedDeck {
            dc_list: None,
            current_multipliers,
            dc_values,
            line_domain: self.line_domain,
            nports,
            rf,
            coupled_windings: crate::devices::coupled_windings(&deck, &extra)?,
            typed: self
                .typed
                .clone()
                .zip(self.flags.get("--typed-vams").map(PathBuf::from))
                .into_iter()
                .collect(),
            aliases,
            grids,
            base: deck,
            extra,
            measures: Vec::new(),
            four,
            soa,
            parasitics: self.parasitics.clone(),
            cache: cache.clone(),
            coordinates,
            inputs,
        };
        // Resolve after expansion, independently for every corner and .alter.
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
            noise.as_mut().map(|v| &mut v.input),
            stb.as_mut().map(|v| &mut v.probe),
        ]
        .into_iter()
        .flatten()
        {
            *source = loaded.element_name(source)?.to_owned();
        }
        if let Some(zams_solve::SensOutput::Current(branch)) = tf.as_mut().map(|v| &mut v.output) {
            *branch = loaded.element_name(branch)?.to_owned();
        }
        loaded.base.tf = tf;
        loaded.base.noise = noise;
        loaded.base.stb = stb;
        loaded.base.dc = inner;
        loaded.base.dc2 = outer;
        loaded.dc_list = dc_list;
        let mut measures = measures;
        for measure in &mut measures {
            measure.bind_names(&loaded)?;
        }
        loaded.measures = measures;
        Ok(loaded)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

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
            ("i(monitor)", "i(v.x1.x2.vsense)"),
            ("i(x1.lcoil)", "i(l.x1.lcoil)"),
            ("i(v%2esense)", "i(v.sense)"),
            ("i(x%2e1.vs%2e1)", "i(v.x.1.vs.1)"),
            ("i(x1.v%252e)", r#"i("v.x1.v%2e")"#),
            ("v(x1%2ex2.m)", "v(x1.x2.m)"),
            ("v(x%252e.m)", r#"v("x%2e.m")"#),
        ] {
            let probe = Probe::parse(label)?;
            assert_eq!(probe.ngspice_expression(&deck, Node(0))?, expected);
            assert_eq!(probe.to_string(), label);
        }
        assert_eq!(
            Probe::parse("v(0)")?.ngspice_expression(&deck, zams_solve::GROUND)?,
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
