//! Keep extraction identity separate from solver names and stamp order.
//! Only wire analyses and reduced DSPF export need this side table.
mod archive;
use super::{reduction::escape, Import, Network};
use crate::Result;
use std::{collections::HashMap, path::Path};
use zams_solve::{ticer::Pullback, Circuit, Node, GROUND};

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
}

pub(crate) struct WireMap {
    pub(super) archive: String,
    history: Vec<archive::Stage>,
    pub file: String,
    pub records: Vec<ParasiticProvenance>,
    pub reduction: Option<(Pullback, Vec<(u32, u32)>)>,
    pub(super) owner: String,
    cap_indices: Vec<usize>,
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
        .split(|c: char| !c.is_ascii_alphanumeric())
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
            reduction: None,
            owner: String::new(),
            cap_indices: Vec::new(),
            layers: HashMap::new(),
        }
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
    ) {
        if !r {
            self.cap_indices.push(self.records.len());
        }
        self.records.push(ParasiticProvenance {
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
        });
    }

    pub(super) fn mirror(&mut self, index: usize) {
        self.records[self.cap_indices[index]].kind = "";
    }

    pub(super) fn finish(&mut self, net: &Network, delimiter: char) {
        self.records.retain(|p| !p.kind.is_empty());
        self.cap_indices = Vec::new();
        let names = net.extraction_names();
        let divider = net.divider.unwrap_or('/');
        let canonical = Network::canonical_node(&net.aliases);
        let mut owners = vec![None; names.len()];
        let ground = net.names.get("0").copied();
        for p in &self.records {
            let (i, j) = p.endpoints;
            if p.net_name.is_empty() {
                continue;
            }
            if let Some(&node) = net.names.get(&p.net_name.to_ascii_lowercase()) {
                owners[node as usize] = Some(p.net_name.clone());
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
        let display = |name: &str| escape(name, divider).into_owned();
        let owner = |id: u32| {
            let name = owners[id as usize]
                .as_deref()
                .unwrap_or_else(|| names[id as usize].split(delimiter).next().unwrap());
            display(name)
        };
        for p in &mut self.records {
            let (i, j) = p.endpoints;
            p.endpoints = (canonical(i), canonical(j));
            let (a, b) = p.endpoints;
            p.net_name = if p.net_name.is_empty() {
                owner(if Some(a) == ground { j } else { i })
            } else {
                display(&p.net_name)
            };
            if p.kind != "R" && Some(a) != ground && Some(b) != ground {
                p.kind = "C_cc";
                p.aggressor_net = [j, i]
                    .into_iter()
                    .map(owner)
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

    pub(crate) fn wire_nodes(&self, c: &Circuit) -> Result<Vec<(Node, Node)>> {
        // Resolve once per distinct node, including parallel branches.
        let nodes: Vec<_> = self
            .circuit_names()
            .into_iter()
            .map(|name| (name, c.node(name)))
            .collect();
        let node = |i: u32| {
            let (name, id) = nodes[i as usize];
            id.ok_or_else(|| format!("unresolved wire terminal {name}"))
        };
        self.wires
            .as_ref()
            .unwrap()
            .pairs()
            .map(|(i, j)| {
                if i == j {
                    Ok((GROUND, GROUND))
                } else {
                    Ok((node(i)?, node(j)?))
                }
            })
            .collect()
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
            // Keep a zero-valued capacitor's tangent even though the
            // forward graph omits its stamp.
            for &(i, j, c) in &self.capacitors {
                if c == 0. {
                    fixed.extend([i, j]);
                }
            }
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
