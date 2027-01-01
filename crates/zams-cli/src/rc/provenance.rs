//! Keep extraction identity separate from solver names and stamp order.
//! Only wire analyses and reduced DSPF export need this side table.
mod archive;
mod layout;
use super::{reduction::escape, Import, Network};
use crate::Result;
use std::{
    collections::{BTreeMap, HashMap},
    path::Path,
    sync::Arc,
};
use zams_solve::{ticer::Pullback, Circuit, Node, GROUND};

#[derive(Clone)]
pub(crate) struct ParasiticProvenance {
    pub kind: &'static str,
    pub net_name: String,
    pub aggressor_net: Option<String>,
    pub layer: String,
    pub explicit_layer: bool,
    pub width_m: Option<f64>,
    pub length_m: Option<f64>,
    pub segment_id: String,
    pub nominal_value: f64,
    pub line: u64,
    pub endpoints: (u32, u32),
    // Shorts and lumped pins can share a solver unknown but be at
    // different physical sites. Keep the original terminal order.
    pub source_nodes: (u32, u32),
    aggressor_first: bool,
}

pub(crate) struct WireMap {
    pub(super) archive: String,
    history: Vec<Arc<archive::Stage>>,
    pub file: String,
    pub records: Vec<ParasiticProvenance>,
    // Explicit port ties are editable in ECO replay but have no slot in the
    // reduction pullback, which only indexes the reduced RC cards.
    pub dspf_shorts: Vec<ParasiticProvenance>,
    // Original *P / *|P node, expanded net owner and source line, before
    // alias folding can hide a mismatched port from the budget check.
    pub(super) port_owners: Vec<(u32, String, u64)>,
    pub(super) coordinates: BTreeMap<u32, [f64; 2]>,
    pub reduction: Option<(Pullback, Vec<(u32, u32)>)>,
    pub(super) owner: String,
    raw_roots: HashMap<String, String>,
    cap_indices: Vec<usize>,
    // Derivatives of the effective G and C with respect to one physical copy.
    multipliers: Vec<f64>,
    layers: HashMap<u64, String>,
}

fn metal_token(word: &str) -> Option<String> {
    if !word.starts_with(['M', 'm']) {
        return None;
    }
    let upper = word.to_ascii_uppercase();
    let number = upper
        .strip_prefix("METAL")
        .or_else(|| upper.strip_prefix('M'))?;
    (!number.is_empty() && number.bytes().all(|b| b.is_ascii_digit())).then_some(upper)
}

fn annotation(text: &str) -> Option<String> {
    let mut fields = text
        .split(|c: char| !c.is_ascii_alphanumeric() && !matches!(c, '_' | '-' | '.'))
        .filter(|s| !s.is_empty());
    if fields.any(|word| word.eq_ignore_ascii_case("layer")) {
        return fields.next().map(String::from);
    }
    // A bare metal comment is also a label. Do not tokenize free-form
    // descriptions containing pin names such as M12:G or m7/q.
    metal_token(text.trim())
}

impl WireMap {
    pub(super) fn new(path: &Path) -> Self {
        Self {
            archive: String::new(),
            history: Vec::new(),
            file: path.display().to_string(),
            records: Vec::new(),
            dspf_shorts: Vec::new(),
            port_owners: Vec::new(),
            coordinates: BTreeMap::new(),
            reduction: None,
            owner: String::new(),
            raw_roots: HashMap::new(),
            cap_indices: Vec::new(),
            multipliers: Vec::new(),
            layers: HashMap::new(),
        }
    }

    // A SPEF short can leave a provenance record without a live branch.
    // Match only live endpoints, before remapping them for an inline graph.
    pub(super) fn bind_multipliers(
        &mut self,
        rc: &Network,
        multipliers: &BTreeMap<String, f64>,
    ) -> Result<()> {
        if multipliers.is_empty() {
            return Ok(());
        }
        self.multipliers = vec![1.; self.records.len()];
        for resistor in [true, false] {
            let mut records = self
                .records
                .iter()
                .zip(&mut self.multipliers)
                .filter(|(p, _)| (p.kind == "R") == resistor && p.endpoints.0 != p.endpoints.1);
            for branch in rc.branch_multipliers(resistor, multipliers) {
                let ((a, b, _), m) = branch?;
                if a != b {
                    let (p, scale) = records.next().ok_or("missing wire scale record")?;
                    if p.endpoints != (a, b) {
                        return Err("wire endpoints changed during scaling".into());
                    }
                    *scale = m;
                }
            }
        }
        Ok(())
    }

    // The inline graph resolves aliases in a new node arena. Only the
    // current extraction's endpoints change. Earlier tapes use their own IDs.
    pub(super) fn for_inline(
        &self,
        ids: &[u32],
        rc: &Network,
        multipliers: &BTreeMap<String, f64>,
    ) -> Result<Self> {
        let mut map = Self::new(Path::new(&self.file));
        map.history.clone_from(&self.history);
        map.records.clone_from(&self.records);
        map.bind_multipliers(rc, multipliers)?;
        for record in &mut map.records {
            let (i, j) = record.endpoints;
            record.endpoints = (ids[i as usize], ids[j as usize]);
        }
        Ok(map)
    }

    // The lexer identifies real comments before decoding names. Key them
    // by physical line since a wrapped SPEF record may be emitted later.
    pub(super) fn annotate(&mut self, line: u64, text: &str) {
        if let Some(value) = annotation(text) {
            self.layers.insert(line, value);
        }
    }

    pub(super) fn record(
        &mut self,
        r: bool,
        (i, j, value): (u32, u32, f64),
        segment: &str,
        line: u64,
        geometry: super::Geometry,
        boundary_short: bool,
    ) {
        if !r {
            self.cap_indices.push(self.records.len());
        }
        let record = ParasiticProvenance {
            kind: if r { "R" } else { "C_gnd" },
            net_name: self.owner.clone(),
            aggressor_net: None,
            explicit_layer: geometry.layer.is_some(),
            layer: geometry.layer.unwrap_or_default(),
            width_m: geometry.width,
            length_m: geometry.length,
            segment_id: segment.into(),
            nominal_value: value,
            line,
            endpoints: (i, j),
            source_nodes: (i, j),
            aggressor_first: false,
        };
        if boundary_short {
            self.dspf_shorts.push(record);
        } else {
            self.records.push(record);
        }
    }

    pub(super) fn mirror(&mut self, index: usize) {
        self.records[self.cap_indices[index]].kind = "";
    }

    pub(super) fn finish(&mut self, net: &Network) {
        let delimiter = net.delimiter();
        self.records.retain(|p| !p.kind.is_empty());
        self.cap_indices = Vec::new();
        let names = net.extraction_names();
        let divider = net.divider.unwrap_or('/');
        let canonical = Network::canonical_node(&net.aliases);
        let mut owners = vec![None; names.len()];
        let ground = net.names.get("0").copied();
        let mut previous = None;
        for p in &self.records {
            let (i, j) = p.endpoints;
            if p.net_name.is_empty() {
                continue;
            }
            // A whole DSPF or SPEF section shares one declared owner.
            if previous != Some(&p.net_name) {
                if let Some(&node) = net.names.get(&p.net_name.to_ascii_lowercase()) {
                    owners[node as usize] = Some(p.net_name.clone());
                }
                previous = Some(&p.net_name);
            }
            if p.kind == "R" || [i, j].iter().any(|&v| Some(canonical(v)) == ground) {
                for v in [i, j] {
                    owners[v as usize].get_or_insert_with(|| p.net_name.clone());
                }
            }
        }
        for pin in &net.pins {
            owners[pin.node as usize].get_or_insert_with(|| pin.net.clone());
        }
        // Preserve protected separators in the report. Decoding them as
        // plain hierarchy separators would merge distinct extraction names.
        let owner = |id: u32| {
            // Explicit physical owners take precedence across shorts. A
            // lumped *I pin, however, was already moved to its net root.
            owners[id as usize]
                .as_deref()
                .or_else(|| owners[canonical(id) as usize].as_deref())
                .unwrap_or_else(|| names[id as usize].split(delimiter).next().unwrap())
        };
        for p in self.records.iter_mut().chain(&mut self.dspf_shorts) {
            let (i, j) = p.endpoints;
            p.endpoints = (canonical(i), canonical(j));
            let (a, b) = p.endpoints;
            let raw = if p.net_name.is_empty() {
                owner(if Some(a) == ground { j } else { i })
            } else {
                &p.net_name
            };
            let display = escape(raw, divider);
            // Counterfactuals reconnect removed wires to the electrical root.
            // Retain the inverse mapping only when escaping changes its name.
            if p.kind == "R" && display != raw {
                self.raw_roots
                    .entry(display.to_string())
                    .or_insert_with(|| raw.to_owned());
            }
            if display != p.net_name {
                p.net_name = display.into_owned();
            }
            if p.kind != "R" && Some(a) != ground && Some(b) != ground {
                p.kind = "C_cc";
                p.aggressor_first = escape(owner(j), divider).eq_ignore_ascii_case(&p.net_name);
                p.aggressor_net = [j, i]
                    .into_iter()
                    .map(|id| escape(owner(id), divider).into_owned())
                    .find(|other| !other.eq_ignore_ascii_case(&p.net_name));
            }
            if !p.layer.is_empty() {
                continue;
            }
            p.explicit_layer = self.layers.contains_key(&p.line);
            p.layer = self
                .layers
                .get(&p.line)
                .cloned()
                .or_else(|| p.segment_id.split(['_', '-', '.']).find_map(metal_token))
                .unwrap_or_else(|| "unknown".into());
        }
        self.layers = HashMap::new();
    }

    pub fn pairs(&self) -> impl Iterator<Item = (u32, u32)> + '_ {
        let reduced = self.reduction.as_ref().map(|(_, pairs)| pairs);
        (0..reduced.map_or(self.records.len(), Vec::len))
            .map(move |i| reduced.map_or_else(|| self.records[i].endpoints, |pairs| pairs[i]))
    }
}

impl Network {
    pub(crate) fn load_wires(path: &Path) -> Result<Self> {
        Self::read(path, Import::Wire)
    }

    // Wire sensitivity works on a single elaborated point. Apply its
    // multipliers before TICER and keep the chain rule in record order.
    pub(crate) fn scale_wire_inputs(&mut self, multipliers: &BTreeMap<String, f64>) -> Result<()> {
        let mut map = self.wires.take().ok_or("missing wire provenance")?;
        map.bind_multipliers(self, multipliers)?;
        for resistor in [true, false] {
            let branches = if resistor {
                &mut self.resistors
            } else {
                &mut self.capacitors
            };
            let mut live = branches.iter_mut().filter(|(p, n, _)| p != n);
            for (record, &m) in map.records.iter().zip(&map.multipliers) {
                let (p, n) = record.endpoints;
                if p != n && (record.kind == "R") == resistor {
                    let (_, _, value) = live.next().ok_or("missing wire branch")?;
                    *value = Self::scaled_value(*value, if resistor { m.recip() } else { m })?;
                }
            }
        }
        self.wires = Some(map);
        self.resistor_owners.clear();
        self.capacitor_owners.clear();
        Ok(())
    }

    pub(crate) fn wire_nodes(&self, c: &Circuit) -> Result<Vec<(Node, Node)>> {
        self.wire_terminals(c).collect()
    }

    pub(super) fn wire_terminals(
        &self,
        c: &Circuit,
    ) -> impl Iterator<Item = Result<(Node, Node)>> + '_ {
        // Resolve once per distinct node, including parallel branches.
        let nodes: Vec<_> = self
            .circuit_names()
            .into_iter()
            .map(|name| (name, c.node(name)))
            .collect();
        let node = move |i: u32| {
            let (name, id) = nodes[i as usize];
            id.ok_or_else(|| format!("unresolved wire terminal {name}"))
        };
        self.wires.as_ref().unwrap().pairs().map(move |(i, j)| {
            if i == j {
                Ok((GROUND, GROUND))
            } else {
                Ok((node(i)?, node(j)?))
            }
        })
    }

    // All host terminals stay on the boundary, even unannotated DSPF
    // taps. Resolve against the elaborated builder before adding any RC.
    pub(crate) fn wire_partition(
        &mut self,
        host: &zams_solve::CircuitBuilder,
        outputs: &[&str],
        fmax: Option<f64>,
        workers: usize,
    ) -> Result<(usize, Vec<String>)> {
        let mut fixed = self.ports.clone();
        for &(i, j) in &self.boundary_shorts {
            fixed.extend([i, j]);
        }
        for (i, name) in self.circuit_names().into_iter().enumerate() {
            if host.existing_node(name).is_some()
                || outputs.iter().any(|n| {
                    n.eq_ignore_ascii_case(name)
                        || n.eq_ignore_ascii_case(&crate::spice_spelling(name))
                })
            {
                fixed.insert(i as u32);
            }
        }
        if let Some(hz) = fmax {
            self.ports = fixed;
            let count = self.apply_reduction(&Default::default(), hz, workers)?;
            Ok((count, Vec::new()))
        } else {
            let names = self.circuit_names();
            let interior: Vec<_> = names
                .into_iter()
                .enumerate()
                .filter(|(i, _)| !fixed.contains(&(*i as u32)))
                .map(|(_, name)| name.to_owned())
                .collect();
            Ok((0, interior))
        }
    }
}

pub(crate) enum Selection<'a> {
    Removed(&'a [String]),
    Only(&'a [String]),
}
impl Network {
    /// Rebuild from the imported graph, never from a previous experiment.
    /// Unused arena entries allocate no solver unknowns (see stamp).
    pub(crate) fn select(&self, which: Selection<'_>) -> Result<Self> {
        let map = self
            .wires
            .as_ref()
            .ok_or("selection needs wire provenance")?;
        if let Selection::Only(names) = which {
            crate::why::pex_layout(map, names);
        }
        // Wire reports and CLI selections use escaped names. Pins and the
        // electrical node arena retain the lexer's protected separators.
        let divider = self.divider.unwrap_or('/');
        let has = |names: &[String], s: &str| names.iter().any(|key| key.eq_ignore_ascii_case(s));
        let keep = |s: &str| match which {
            Selection::Removed(names) => !has(names, s),
            Selection::Only(names) => has(names, s),
        };
        let mut out = Self {
            names: self.names.clone(),
            divider: self.divider,
            delimiter: self.delimiter,
            dspf_ground: self.dspf_ground.clone(),
            spef_grounds: self.spef_grounds.clone(),
            hierarchical_owners: self.hierarchical_owners.clone(),
            formal_ports: self.formal_ports.clone(),
            ports: self.ports.clone(),
            ..Self::default()
        };
        // A selection must not turn a declared owner into an inferred endpoint.
        for name in &self.hierarchical_owners {
            if let Some(&line) = self.defined.0.get(name) {
                out.defined.0.insert(name.clone(), line);
            }
        }
        // Preserve the exact stamped sequence for the full selection, including
        // SPEF alias resolution and any self-branches kept by the importer.
        if map
            .records
            .iter()
            .all(|p| keep(&p.net_name) && p.aggressor_net.as_deref().is_none_or(keep))
            && self.pins.iter().all(|p| keep(&escape(&p.net, divider)))
        {
            out.resistors.clone_from(&self.resistors);
            out.capacitors.clone_from(&self.capacitors);
            out.boundary_shorts.clone_from(&self.boundary_shorts);
            out.pins.clone_from(&self.pins);
            out.literal_names.clone_from(&self.literal_names);
            out.circuit_aliases.clone_from(&self.circuit_aliases);
            out.detached.clone_from(&self.detached);
            return Ok(out);
        }
        if !map
            .records
            .iter()
            .any(|p| keep(&p.net_name) || p.aggressor_net.as_deref().is_some_and(keep))
        {
            return Ok(out);
        }
        let mut roots = HashMap::new();
        for p in &map.records {
            if p.kind == "R" && !keep(&p.net_name) {
                let raw = map
                    .raw_roots
                    .get(&p.net_name)
                    .unwrap_or(&p.net_name)
                    .as_str();
                for node in [p.endpoints.0, p.endpoints.1] {
                    roots.insert(node, raw);
                }
            }
        }
        for p in &self.pins {
            if keep(&escape(&p.net, divider)) {
                out.pins.push(p.clone());
            } else {
                roots.insert(p.node, p.net.as_str());
            }
        }
        let names = self.extraction_names();
        for p in &map.records {
            let owner = keep(&p.net_name);
            let include = match (&which, &p.aggressor_net) {
                (_, None) => owner,
                (Selection::Only(_), Some(b)) => owner || keep(b),
                (Selection::Removed(_), Some(b)) => owner && keep(b),
            };
            if !include {
                continue;
            }
            let mut endpoint = |node: u32| -> Result<u32> {
                if names[node as usize] == "0" {
                    return Ok(node);
                }
                if let Some(name) = roots.get(&node) {
                    return out.id(name);
                }
                if let Some((name, _)) = names[node as usize].split_once(self.delimiter()) {
                    let display = escape(name, divider);
                    if !keep(&display)
                        && p.aggressor_net
                            .as_ref()
                            .is_some_and(|s| s.eq_ignore_ascii_case(&display))
                    {
                        return out.id(name);
                    }
                }
                Ok(node)
            };
            let a = endpoint(p.endpoints.0)?;
            let b = endpoint(p.endpoints.1)?;
            if a != b && p.nominal_value > 0. {
                out.add(p.kind == "R", a, b, p.nominal_value)?;
            }
        }
        out.boundary_shorts.extend(
            self.boundary_shorts
                .iter()
                .copied()
                .filter(|(p, n)| !roots.contains_key(p) && !roots.contains_key(n)),
        );
        out.map_pin_names()?;
        // The node IDs survive selection. Keep the literal host terminals
        // chosen by prepare_import when remapping the remaining pins.
        for (id, path) in &mut out.circuit_aliases {
            if let Some(flat) = self.circuit_aliases.get(id).filter(|s| !s.contains('.')) {
                path.clone_from(flat);
            }
        }
        out.index_detached_roots();
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn selected_wires_keep_declared_and_literal_endpoints() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("host.sp");
        let path = dir.0.join("wires.dspf");
        std::fs::write(&host, "* host\nV1 in 0 1\nRload x1/mid 0 1k\n.end")?;
        std::fs::write(
            &path,
            "*|DIVIDER /\n*|NET in 0\nR1 in x1/mid 10\n\
             *|NET x1/stub 0\nR2 in x1/stub 20\n*|NET other 0\nC1 other 0 1p",
        )?;
        let flags = BTreeMap::from([
            ("--parasitics".into(), path.display().to_string()),
            ("--spef".into(), String::new()),
        ]);
        let (cards, network) = crate::deck::load_inputs(&host, &flags, false, None)?;
        let selected = network
            .unwrap()
            .select(Selection::Removed(&["other".into()]))?;
        let plan = crate::deck::DeckPlan::new(&cards, &flags, Some(selected.into()))?;
        let c = plan.point(0, &plan.models)?.circuit()?;
        assert!(c.node("x1.mid").is_none());
        assert!(c.node("x1.stub").is_some());
        let dc = c.dc(0., &zams_solve::linear::Backend::Auto)?;
        assert!((dc[c.node("x1/mid").unwrap().0] - 100. / 101.).abs() < 1e-13);
        Ok(())
    }

    #[test]
    fn selection_identities_and_coupling_roots() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("pair.dspf");
        std::fs::write(&path,"*|NET a 0\n*|I (R1:P R1 P B)\nRa a R1:P 10\nCc R1:P b:1 1p\n*|NET b 0\nRb b b:1 20\nCb b:1 0 2p")?;
        let network = Network::load_wires(&path)?;
        let all = ["a".to_string(), "b".to_string()];
        let empty = network.select(Selection::Only(&[]))?;
        assert!(empty.same_stamps(&network.select(Selection::Removed(&all))?));
        assert!(empty.resistors.is_empty() && empty.capacitors.is_empty() && empty.pins.is_empty());
        assert!(network.same_stamps(&network.select(Selection::Only(&all))?));
        let keep = network.select(Selection::Only(&all[..1]))?;
        assert_eq!(keep.capacitors.len(), 1);
        assert_eq!(keep.capacitors[0].1, *keep.names.get("b").unwrap());
        let removed = network.select(Selection::Removed(&all[1..]))?;
        assert!(removed.capacitors.is_empty());
        Ok(())
    }
}
