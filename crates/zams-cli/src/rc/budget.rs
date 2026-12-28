//! Strict budget checks supplement the ordinary (partial extraction) loader.
//! PinBindings has already checked instances and formals during elaboration.
//! External ports must exist on the schematic before stamping can create them.
use super::{find, pins::named_terminal, reduction::escape, Network, WireMap};
use crate::{
    deck::LoadedDeck,
    front::{is_spice_ground, ParasiticKind, ParasiticLexer},
    Result,
};
use std::collections::{BTreeMap, BTreeSet};
use zams_cli::pex_budget::Segment;
use zams_solve::{pex_adjoint::RcValue, Circuit};

struct Layout {
    cell: String,
    delimiter: char,
    sites: Vec<Option<[f64; 2]>>,
    subnodes: Vec<bool>,
}

impl Network {
    // SPEF sites are already keyed by expanded physical node. DSPF also
    // has coordinates on *|S, *|P and *|I, including grouped X,Y pairs.
    fn budget_layout(&self, source: &str) -> Result<Layout> {
        let mut layout = Layout {
            cell: "TOP".into(),
            delimiter: ':',
            sites: Vec::new(),
            subnodes: vec![false; self.names.len()],
        };
        let instances: BTreeSet<_> = if self.ignored_devices {
            self.pins.iter().map(|p| p.instance.as_str()).collect()
        } else {
            BTreeSet::new()
        };
        for card in ParasiticLexer::new(source) {
            let card = card?;
            if self.ignored_devices
                && card.head.starts_with(['m', 'M', 'x', 'X'])
                && !instances.contains(card.head.to_ascii_lowercase().as_str())
            {
                return Err(format!(
                    "line {}: missing pin stitch for extracted instance {}",
                    card.line, card.head
                )
                .into());
            }
            let Some(field) = card.fields.first() else {
                continue;
            };
            if matches!(
                card.kind,
                ParasiticKind::DspfPort | ParasiticKind::DspfPin | ParasiticKind::Subnode
            ) {
                if let Some(&id) = self.names.get(&field.to_ascii_lowercase()) {
                    if card.kind == ParasiticKind::Subnode {
                        layout.subnodes[id as usize] = true;
                    }
                    if let Some(xy) = card.xy {
                        // Dense arena IDs permit direct indexing. Leave this
                        // table empty for SPEF and coordinate-free DSPF.
                        if layout.sites.is_empty() {
                            layout.sites.resize(self.names.len(), None);
                        }
                        layout.sites[id as usize] = Some(xy);
                    }
                }
            } else if card.head.eq_ignore_ascii_case("*DESIGN")
                || card.head.eq_ignore_ascii_case(".subckt")
            {
                layout.cell = field.trim_matches('"').to_owned();
            } else if card.head.eq_ignore_ascii_case("*DELIMITER")
                || card.head.eq_ignore_ascii_case("*|DELIMITER")
            {
                layout.delimiter = field.chars().next().unwrap_or(':');
            }
        }
        Ok(layout)
    }

    fn check_budget_stitch(
        &self,
        map: &WireMap,
        layout: &Layout,
        deck: &LoadedDeck,
        schematic: &Circuit,
    ) -> Result<()> {
        let ground = |s: &str| {
            is_spice_ground(s)
                || self
                    .dspf_ground
                    .as_deref()
                    .is_some_and(|g| g.eq_ignore_ascii_case(s))
        };
        let names = self.circuit_names();
        for (id, net, line) in &map.port_owners {
            let port = self.names.name(*id);
            if !net.is_empty() && !port.eq_ignore_ascii_case(net) && !(ground(port) && ground(net))
            {
                return Err(format!("line {line}: port {port} is on extraction net {net}").into());
            }
            if !ground(port) && schematic.node(names[*id as usize]).is_none() {
                return Err(format!("line {line}: unmatched schematic port {port}").into());
            }
        }
        let canonical = Self::canonical_node(&self.aliases);
        let mut roots = self.resistor_roots(&self.boundary_shorts);
        let root: Vec<_> = (0..names.len() as u32)
            .map(|id| find(&mut roots, canonical(id)))
            .collect();
        drop(roots);
        let mut attached = vec![false; names.len()];
        let mut used = vec![false; names.len()];
        for p in &map.records {
            used[p.endpoints.0 as usize] = true;
            used[p.endpoints.1 as usize] = true;
        }

        // A named pin that binds successfully can still be on a detached
        // piece of the extraction. Require one conductive component per net.
        let mut owners = BTreeMap::new();
        let key = |name: &str| escape(name, self.divider.unwrap_or('/')).to_ascii_lowercase();
        let mut bind = |name: &str, id: u32| -> Result<()> {
            let component = root[id as usize];
            if owners
                .insert(key(name), component)
                .is_some_and(|prev| prev != component)
            {
                return Err(format!("disconnected port or pin on net {name}").into());
            }
            Ok(())
        };
        let mut pins = vec![false; names.len()];
        for pin in &self.pins {
            // The general binder also accepts a deck already wired to a
            // tap. In a paired budget that must not mask a different owner.
            let tap = names[pin.node as usize];
            if schematic.node(tap).is_some()
                && !(ground(tap) && ground(&pin.net))
                && self.names.get(&pin.net).copied().map(&canonical) != Some(pin.node)
            {
                return Err(format!(
                    "instance pin {}:{} uses schematic node {tap} but declares net {}",
                    pin.instance, pin.terminal, pin.net
                )
                .into());
            }
            if !used[pin.node as usize] {
                return Err(
                    format!("unconnected instance pin {}:{}", pin.instance, pin.terminal).into(),
                );
            }
            bind(&pin.net, pin.node)?;
            pins[pin.node as usize] = true;
        }
        let devices: BTreeSet<_> = deck.element_names().map(String::as_str).collect();
        // After flattening, a call such as Xdrive is visible through its
        // descendants (Xdrive.M1, etc.). Match the exact hierarchy prefix.
        let subcircuit = |device: &str| {
            let prefix = format!("{device}.");
            devices
                .range(prefix.as_str()..)
                .next()
                .is_some_and(|name| name.starts_with(&prefix))
        };
        for (i, &name) in names.iter().enumerate() {
            let id = i as u32;
            let host = schematic.node(name).is_some();
            let pin = pins[i];
            if self.ports.contains(&id) && !pin {
                if !host {
                    return Err(format!("unmatched schematic port {name}").into());
                }
                bind(self.names.name(id), id)?;
            }
            if host || pin {
                attached[root[i] as usize] = true;
            } else if used[i] && !layout.subnodes[i] {
                // A missing *|I or *I must not silently turn a device pin
                // into a dangling wire. Allow numeric internal taps (net:1).
                if let Some((device, term)) = name.rsplit_once(layout.delimiter) {
                    let kind = device.as_bytes().first().copied().unwrap_or_default();
                    if devices.contains(device)
                        || (kind == b'x'
                            && !term.bytes().all(|c| c.is_ascii_digit())
                            && subcircuit(device))
                        || (matches!(kind, b'm' | b'x' | b'q' | b'd' | b'r' | b'c')
                            && named_terminal(kind, term).is_some())
                    {
                        return Err(format!("missing instance pin declaration for {name}").into());
                    }
                }
            }
        }
        if !self.ports.iter().any(|&id| used[id as usize]) {
            return Err("missing port or instance pin stitch to the RC network".into());
        }
        if let Some(&zero) = self.names.get("0") {
            for name in self
                .dspf_ground
                .iter()
                .map(String::as_str)
                .chain(["0", "gnd"])
            {
                bind(name, zero)?;
            }
        }
        let mut claimed = BTreeMap::new();
        let mut defined: Vec<_> = self.defined.0.iter().collect();
        defined.sort_unstable_by_key(|&(name, _)| name);
        for (name, line) in defined {
            let Some(component) = owners.get(&key(name)) else {
                return Err(format!(
                    "line {line}: missing port or instance pin stitch for net {name}"
                )
                .into());
            };
            if let Some(other) = claimed.insert(component, name) {
                if !(ground(name) && ground(other)) {
                    return Err(format!(
                        "line {line}: extraction nets {name} and {other} share a resistive component"
                    ).into());
                }
            }
        }
        // Adjacent segments usually belong to the same extraction net.
        let mut last_owner = None;
        for p in &map.records {
            let (a, b) = p.endpoints;
            let components = [root[a as usize], root[b as usize]];
            if !self.defined.0.is_empty() {
                let owner = match last_owner {
                    Some((name, owner)) if name == &p.net_name => owner,
                    _ => owners.get(&p.net_name.to_ascii_lowercase()),
                };
                if !owner.is_some_and(|r| components.contains(r)) {
                    return Err(format!(
                        "line {}: segment {} does not reach owner {}",
                        p.line, p.segment_id, p.net_name
                    )
                    .into());
                }
                last_owner = Some((&p.net_name, owner));
            }
            for id in [a, b] {
                if !attached[root[id as usize] as usize] {
                    return Err(format!(
                        "line {}: disconnected extraction terminal {}",
                        p.line, names[id as usize]
                    )
                    .into());
                }
            }
        }
        Ok(())
    }

    pub(crate) fn budget_segments(
        &self,
        source: &str,
        deck: &LoadedDeck,
        schematic: &Circuit,
        extracted: &Circuit,
    ) -> Result<(String, Vec<Segment<'_>>)> {
        let map = self.wires.as_ref().ok_or("missing wire provenance")?;
        let layout = self.budget_layout(source)?;
        self.check_budget_stitch(map, &layout, deck, schematic)?;
        let site = |id| {
            map.coordinates
                .get(&id)
                .copied()
                .or_else(|| layout.sites.get(id as usize).copied().flatten())
        };
        let mut segments = Vec::with_capacity(map.records.len());
        for (p, terminals) in map.records.iter().zip(self.wire_terminals(extracted)) {
            segments.push(Segment {
                net: &p.net_name,
                id: &p.segment_id,
                layer: &p.layer,
                aggressor: p.aggressor_net.as_deref(),
                terminals: terminals?,
                value: if p.kind == "R" {
                    RcValue::Ohms(p.nominal_value)
                } else {
                    RcValue::Farads(p.nominal_value)
                },
                sites: [site(p.source_nodes.0), site(p.source_nodes.1)],
            });
        }
        Ok((layout.cell, segments))
    }
}
