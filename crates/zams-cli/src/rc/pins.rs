//! Bind extraction terminals while the deck still has per-instance connections.
//! Rewriting a subcircuit call leaves other calls to the same cell independent.
use super::{literal, Network};
use crate::{cards::split, front::header, Result};
use std::borrow::Cow;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use zams_solve::{escape_spice_name, SpiceLine};

// Tap node names stay literal. Only the terminal field selects a position.
pub(super) const MOS_TERMINALS: [&[&str]; 4] = [
    &["d", "drn", "drain"],
    &["g", "gate"],
    &["s", "src", "source"],
    &["b", "bulk"],
];

pub(super) fn named_terminal(kind: u8, term: &str) -> Option<usize> {
    let labels: &[&str] = match kind {
        b'm' => return MOS_TERMINALS.iter().position(|names| names.contains(&term)),
        b'n' => return None,
        b'j' => &["d", "g", "s"],
        b'q' => &["c", "b", "e", "s"],
        b'd' => {
            return match term {
                "a" | "p" | "anode" => Some(0),
                "k" | "n" | "c" | "cathode" => Some(1),
                _ => None,
            }
        }
        b'e' | b'g' | b's' => &["p", "n", "cp", "cn"],
        _ => &["p", "n"],
    };
    labels.iter().position(|&n| n == term)
}

// Prefer the declared separator, then accept legacy slash paths.
fn path_divider(name: &str, divider: char) -> Option<char> {
    if name.contains(divider) {
        Some(divider)
    } else {
        name.contains('/').then_some('/')
    }
}

fn component(name: &str, divider: char) -> Cow<'_, str> {
    match literal(name, divider) {
        Cow::Borrowed(name) => escape_spice_name(name),
        Cow::Owned(name) => escape_spice_name(&name).into_owned().into(),
    }
}

pub(super) fn hierarchy_path(name: &str, divider: char) -> Cow<'_, str> {
    let Some(separator) = path_divider(name, divider) else {
        return literal(name, divider);
    };
    let mut path = String::with_capacity(name.len());
    for (i, part) in name.split(separator).enumerate() {
        if i != 0 {
            path.push('.');
        }
        path.push_str(&component(part, divider));
    }
    path.into()
}

// Only a subcircuit call can introduce a hierarchy. A bare device such
// as R.a or R%2ea is a single literal component, even at the root.
fn instance_path<'a>(name: &'a str, divider: char, roots: &BTreeSet<String>) -> Cow<'a, str> {
    if !name.starts_with('x') {
        return component(name, divider);
    }
    if name.contains(divider) {
        return hierarchy_path(name, divider);
    }
    // Without the declared divider, prefer an exact call over interpreting
    // its literal dots or slashes as legacy path separators.
    if name.contains(['.', '/']) && !roots.contains(name) {
        return hierarchy_path(name, divider);
    }
    component(name, divider)
}

#[derive(Clone)]
pub(super) struct Pin {
    pub node: u32,
    pub instance: String,
    pub terminal: String,
    pub net: String,
}

impl Pin {
    // A net inside the instance hierarchy already names a solver node.
    // In particular a lumped SPEF pin can alias that node directly.
    pub(super) fn internal_net(&self, divider: char) -> bool {
        fn root(name: &str, divider: char) -> Option<&str> {
            name.split_once(path_divider(name, divider).unwrap_or('.'))
                .map(|(root, _)| root)
        }
        root(&self.net, divider)
            .is_some_and(|net| net.starts_with('x') && root(&self.instance, divider) == Some(net))
    }
}

pub(crate) struct PinBindings<'a> {
    names: Vec<&'a str>,
    pins: BTreeMap<String, Vec<&'a Pin>>,
    taps: BTreeMap<String, BTreeMap<u32, String>>,
    global_names: BTreeSet<String>,
    pub(crate) has_bjt: bool,
    pending_globals: BTreeMap<String, String>,
    network: &'a Network,
    floating_return: Option<&'a Pin>,
    divider: char,
}

impl Network {
    pub(super) fn canonical_node(aliases: &HashMap<u32, u32>) -> impl Fn(u32) -> u32 + '_ {
        |id| aliases.get(&id).copied().unwrap_or(id)
    }

    // An RC endpoint can reference a lumped pin before its *D_NET has appeared.
    // Rewrite endpoints only after matching mirrored SPEF coupling records.
    pub(super) fn resolve_aliases(&mut self, spef: bool) {
        if self.aliases.is_empty() {
            return;
        }
        let canonical = Self::canonical_node(&self.aliases);
        for pin in &mut self.pins {
            pin.node = canonical(pin.node);
        }
        self.ports = self.ports.iter().copied().map(&canonical).collect();
        for port in self.formal_ports.iter_mut().flatten() {
            *port = canonical(*port);
        }
        // A DSPF short can reference a late ground alias. SPEF boundary
        // shorts deliberately retain both original external terminals.
        if !spef {
            for (p, n) in &mut self.boundary_shorts {
                *p = canonical(*p);
                *n = canonical(*n);
            }
        }
        let (resistors, capacitors) = self
            .labels
            .as_mut()
            .map(|labels| (&mut labels.resistors, &mut labels.capacitors))
            .unzip();
        let resolve = |(p, n, _): &mut (u32, u32, f64)| {
            let was_self = p == n;
            *p = canonical(*p);
            *n = canonical(*n);
            !spef || was_self || p != n
        };
        super::retain_branches(
            &mut self.resistors,
            &mut self.resistor_owners,
            resistors,
            resolve,
        );
        super::retain_branches(
            &mut self.capacitors,
            &mut self.capacitor_owners,
            capacitors,
            resolve,
        );
    }

    pub(super) fn map_pin_names(&mut self) -> Result<()> {
        // Interning has already folded case. Distinct return spellings may
        // also have collapsed to zero before a driven return is resolved.
        if let Some(ports) = &self.formal_ports {
            let mut seen = BTreeSet::new();
            for &id in ports {
                if !seen.insert(id) && !crate::front::is_spice_ground(self.names.name(id)) {
                    let name = literal(self.names.name(id), self.divider.unwrap_or('/'));
                    return Err(format!("duplicate DSPF formal pin {name}").into());
                }
            }
        }
        #[derive(Clone, Copy, PartialEq)]
        enum Mapping {
            Raw,
            Hierarchical,
            Bound,
        }
        let divider = self.divider.unwrap_or('/');
        let mut mapping = vec![Mapping::Raw; self.names.len()];
        for owner in &self.hierarchical_owners {
            if let Some(&id) = self.names.get(owner) {
                mapping[id as usize] = Mapping::Hierarchical;
            }
        }
        for pin in &self.pins {
            if pin.internal_net(divider) {
                if let Some(&id) = self.names.get(&pin.net) {
                    if mapping[id as usize] != Mapping::Bound {
                        mapping[id as usize] = Mapping::Hierarchical;
                    }
                    if id == pin.node {
                        continue;
                    }
                }
            } else if let Some(&id) = self.names.get(&pin.net) {
                // A branch may reach the original top-level net without an
                // explicit *P. Use the same spelling as the deck terminals.
                if mapping[id as usize] == Mapping::Raw {
                    mapping[id as usize] = Mapping::Bound;
                }
            }
            mapping[pin.node as usize] = Mapping::Bound;
        }
        // SPEF ports (also retained as formals in reduced DSPF) can name
        // internal nodes without an *I card. Otherwise the entire port
        // spelling is one literal SPICE name, including dots and percent signs.
        let classify = |raw: &str, id: u32| match mapping[id as usize] {
            Mapping::Raw if self.ports.contains(&id) => {
                if raw.starts_with('x')
                    && self.divider.is_some()
                    && path_divider(raw, divider).is_some()
                {
                    Mapping::Hierarchical
                } else {
                    Mapping::Bound
                }
            }
            kind => kind,
        };
        for (raw, id) in self.names.iter() {
            let kind = classify(raw, id);
            let flat = match literal(raw, divider) {
                Cow::Borrowed(_) if kind == Mapping::Raw => continue,
                Cow::Borrowed(name) => name,
                Cow::Owned(mut name) => {
                    // A child path already has its own dotted solver name.
                    // If both spellings are flat, keep the unescaped deck
                    // name and address the second node by its escaped key.
                    if self
                        .names
                        .get(&name)
                        .is_some_and(|&other| classify(&name, other) != Mapping::Hierarchical)
                    {
                        name = super::reduction::escape(raw, divider).into_owned();
                    }
                    self.literal_names.entry(id).or_insert(name).as_str()
                }
            };
            let name = if kind == Mapping::Hierarchical {
                hierarchy_path(raw, divider)
            } else {
                // Keep literal taps distinct from nested instance paths in both passes.
                if kind == Mapping::Bound && flat.contains('.') {
                    self.flat_ports.push(flat.to_owned());
                }
                escape_spice_name(flat)
            };
            if let Cow::Owned(name) = name {
                if self
                    .names
                    .get(&name)
                    .is_some_and(|&i| i != id && classify(&name, i) != Mapping::Bound)
                {
                    return Err(format!("ambiguous extraction nodes {raw} and {name}").into());
                }
                self.circuit_aliases.insert(id, name);
            }
        }
        Ok(())
    }

    // A branch in another net's block can name a host terminal without a
    // declaration of its own. Only these inferred paths are ambiguous.
    fn implicit_paths(&self) -> impl Iterator<Item = (u32, &str)> {
        self.hierarchical_owners.iter().filter_map(|raw| {
            let &id = self.names.get(raw)?;
            let path = self.circuit_aliases.get(&id)?;
            (path.contains('.')
                && path != raw
                && !self.defined.0.contains_key(raw)
                && !self.ports.contains(&id))
            .then_some((id, path.as_str()))
        })
    }

    // Ground declarations that never occurred as bare nodes are discarded
    // by the first import. Recover them only for otherwise unbound taps,
    // using the same SPEF lexer, name map and free-format record reader.
    fn tap_grounds(path: &std::path::Path, missing: &[(u32, &str)]) -> Result<BTreeSet<String>> {
        let mut reader = crate::source_text::SourceText::load(path)?;
        let mut lexer = super::SpefLexer::default();
        let mut record = super::SpefRecord::default();
        let mut spef = super::Spef::default();
        let mut header = Self::default();
        let mut line = String::new();
        let mut in_net = false;
        let mut recognized = path
            .extension()
            .is_some_and(|s| s.eq_ignore_ascii_case("spef"));
        'lines: for number in 1.. {
            line.clear();
            if reader.read_line(&mut line, u64::MAX)? == 0 {
                break;
            }
            let mut rest = line.trim();
            while let Some((token, start)) = lexer.next(&mut rest, number, &spef, None) {
                if !recognized {
                    if !token.eq_ignore_ascii_case("*SPEF") {
                        return Ok(BTreeSet::new());
                    }
                    recognized = true;
                }
                if in_net {
                    in_net = !token.eq_ignore_ascii_case("*END");
                } else if token.eq_ignore_ascii_case("*D_NET") {
                    if record.len != 0 {
                        record.consume(record.len, &mut spef, &mut header, path)?;
                        // Usually all grounds are in the header. Skip RC bodies
                        // if we still need a later declaration.
                        if missing
                            .iter()
                            .all(|&(_, root)| header.spef_grounds.contains(root))
                        {
                            break 'lines;
                        }
                    }
                    in_net = true;
                } else {
                    record.push(&token, start, &mut spef, &mut header, path)?;
                }
            }
        }
        if record.len != 0 {
            record.consume(record.len, &mut spef, &mut header, path)?;
        }
        Ok(header.spef_grounds)
    }

    // Only numeric, capacitor-only taps of omitted nets can be collapsed.
    // Wait for late blocks, pins, shorts and resistors before deciding.
    pub(super) fn partial_taps(&self) -> BTreeMap<u32, &str> {
        let mut taps = BTreeMap::new();
        for &(a, b, value) in &self.capacitors {
            if a == b || value == 0. {
                continue;
            }
            for id in [a, b] {
                let name = self.names.name(id);
                let Some((root, index)) = name.rsplit_once(self.delimiter()) else {
                    continue;
                };
                if !root.is_empty()
                    && !index.is_empty()
                    && index.bytes().all(|c| c.is_ascii_digit())
                    && !self.defined.0.contains_key(root)
                    && !self.defined.0.contains_key(name)
                    && !self.ports.contains(&id)
                {
                    taps.insert(id, root);
                }
            }
        }
        if taps.is_empty() {
            return taps;
        }
        for (a, b) in self
            .resistors
            .iter()
            .map(|&(a, b, _)| (a, b))
            .chain(self.boundary_shorts.iter().copied())
        {
            taps.remove(&a);
            taps.remove(&b);
        }
        for &id in self.aliases.values() {
            taps.remove(&id);
        }
        taps
    }

    pub(super) fn tap_targets(
        &self,
        path: &std::path::Path,
        taps: &BTreeMap<u32, &str>,
        nodes: &zams_solve::NameArena,
    ) -> Result<BTreeMap<String, String>> {
        let mut targets = BTreeMap::new();
        let divider = self.divider.unwrap_or('/');
        let terminal = |name: &str| {
            let flat = component(name, divider);
            if name.starts_with('x') && self.divider.is_some() {
                let path = hierarchy_path(name, divider);
                if nodes.contains_key(&path) {
                    return Some(path.into_owned());
                }
            }
            nodes.contains_key(&flat).then(|| flat.into_owned())
        };
        let mut missing = Vec::new();
        for (&id, &root) in taps {
            let name = self.names.name(id);
            let target = if let Some(exact) = terminal(name) {
                exact
            } else if let Some(node) = terminal(root) {
                node
            } else if self.ground_net(root) {
                "0".into()
            } else {
                missing.push((id, root));
                continue;
            };
            targets.insert(name.to_owned(), target);
        }
        if !missing.is_empty() {
            let grounds = Self::tap_grounds(path, &missing)?;
            for (id, root) in missing {
                if !grounds.contains(root) {
                    return Err(format!("unbound extraction net {}", self.names.name(id)).into());
                }
                targets.insert(self.names.name(id).to_owned(), "0".into());
            }
        }
        Ok(targets)
    }

    // Re-importing a driven return can change node IDs. Apply the case's
    // endpoints by spelling, retaining physical IDs for wire provenance.
    pub(super) fn bind_partial_taps(&mut self, targets: BTreeMap<String, String>) -> Result<()> {
        for (name, target) in targets {
            let id = self
                .names
                .get(&name)
                .ok_or("extraction tap changed during import")?;
            self.circuit_aliases.insert(*id, target);
        }
        Ok(())
    }

    pub(super) fn bind_literal_endpoints(&mut self, cards: &crate::cards::Cards) -> Result<()> {
        let mut candidates: BTreeMap<_, _> = self
            .implicit_paths()
            .map(|(id, _)| (self.names.name(id), id))
            .collect();
        // An escaped spelling already occupies the literal terminal.
        for name in self.literal_names.values() {
            candidates.remove(name.as_str());
        }
        // Avoid elaborating the host again unless a literal spelling occurs
        // in the deck. It can be a global used only inside a subcircuit.
        let divider = self.divider.unwrap_or('/');
        let fields = cards
            .lines
            .iter()
            .flat_map(|line| cards.stream_line(line))
            .map(|(text, _)| split(text).1)
            .filter(|args| args.contains([divider, '/', '.']))
            .filter_map(|args| crate::front::comma_fields(args).ok())
            .flatten()
            .flat_map(crate::front::terminal_fields);
        let mut found = false;
        for token in fields {
            let name = crate::cards::lowercase(token);
            found |= candidates.contains_key(name.as_ref());
            // A coupling endpoint without its own *D_NET or *P can name
            // a dotted host net. SPEF has already decoded the backslash.
            if name.contains('.') {
                if let Some(&id) = self.names.get(&name) {
                    if !self.circuit_aliases.contains_key(&id) {
                        candidates.insert(self.names.name(id), id);
                        found = true;
                    }
                }
            }
        }
        if !found {
            return Ok(());
        }
        // Only actual terminals count. A model or cell can share the name.
        let host = crate::front::Template::new(cards, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        let nodes = host.terminal_names()?;
        for (raw, id) in candidates {
            let flat = escape_spice_name(raw);
            if !nodes.contains_key(self.circuit_aliases.get(&id).map_or(raw, String::as_str))
                && nodes.contains_key(&flat)
            {
                self.circuit_aliases.insert(id, flat.into_owned());
            }
        }
        Ok(())
    }

    pub(super) fn resistor_roots(&self, shorts: &[(u32, u32)]) -> Vec<u32> {
        let mut parent: Vec<u32> = (0..self.names.len() as u32).collect();
        for (a, b) in self
            .resistors
            .iter()
            .map(|&(a, b, _)| (a, b))
            .chain(shorts.iter().copied())
        {
            let a = super::find(&mut parent, a);
            parent[a as usize] = super::find(&mut parent, b);
        }
        parent
    }

    fn ground_net(&self, name: &str) -> bool {
        crate::front::is_spice_ground(name)
            || self
                .dspf_ground
                .as_ref()
                .is_some_and(|g| g.eq_ignore_ascii_case(name))
            || self.spef_grounds.contains(name)
    }

    // A root may be mentioned only as metadata or as a coupling endpoint.
    // Only a conductive path keeps omitted deck pins on the extracted net.
    pub(super) fn index_detached_roots(&mut self) {
        let mut parent = self.resistor_roots(&self.boundary_shorts);
        let divider = self.divider.unwrap_or('/');
        let canonical = Self::canonical_node(&self.aliases);
        for pin in &self.pins {
            let ground = self.ground_net(&pin.net);
            let owner = if ground { "0" } else { &pin.net };
            if self.names.get(owner).is_some_and(|&root| {
                super::find(&mut parent, canonical(root)) == super::find(&mut parent, pin.node)
            }) {
                continue;
            }
            let root = if ground {
                Cow::Borrowed("0")
            } else if pin.internal_net(divider) {
                hierarchy_path(&pin.net, divider)
            } else {
                component(&pin.net, divider)
            };
            self.detached.insert(root.into_owned());
        }
    }

    // A return can run to a host pad, including a separately stamped RF
    // port or controlled source. Look for an independent contact on the
    // original selected cards, before rebinding creates new uses of the tap.
    fn floating_return(&self, lines: &[&SpiceLine], names: &[&str]) -> Option<&Pin> {
        if !self.detached.contains("0") {
            return None;
        }
        let mut parent = self.resistor_roots(&self.boundary_shorts);
        let mut floating = vec![false; parent.len()];
        for pin in self.pins.iter().filter(|pin| self.ground_net(&pin.net)) {
            floating[super::find(&mut parent, pin.node) as usize] = true;
        }
        let mut contacts = HashMap::new();
        for (i, &name) in names.iter().enumerate() {
            let root = super::find(&mut parent, i as u32) as usize;
            if !floating[root] {
                continue;
            }
            // A qualified internal node may only appear inside the child.
            let key = self
                .circuit_aliases
                .get(&(i as u32))
                .map_or(name, String::as_str);
            if key == "0" || zams_solve::spice_terminal_instance(key).is_some() {
                floating[root] = false;
            } else {
                contacts.insert(name, root);
            }
        }
        for line in lines {
            let (_, args) = split(&line.text);
            let Ok(fields) = crate::front::comma_fields(args) else {
                continue;
            };
            for field in fields {
                for node in crate::front::terminal_fields(field) {
                    if let Some(&root) = contacts.get(node.to_ascii_lowercase().as_str()) {
                        floating[root] = false;
                    }
                }
            }
        }
        self.pins.iter().find(|pin| {
            self.ground_net(&pin.net) && floating[super::find(&mut parent, pin.node) as usize]
        })
    }

    // Check flattened terminals before TICER or device folding can hide a
    // stranded pin. Bound child formals already point at their actual taps.
    pub(crate) fn check_connections(&self, deck: &zams_solve::SpiceDeck) -> Result<()> {
        if self.detached.is_empty() {
            return Ok(());
        }
        for e in deck.elements() {
            for (index, node) in e.nodes.iter().enumerate() {
                if node != "0" && self.detached.contains(node) {
                    return Err(format!(
                        "unmapped deck pin {}:{} on extracted net {}: list all pins or connect the net root to the extracted resistance network",
                        crate::spice_spelling(&e.name), index + 1, crate::spice_spelling(node)
                    ).into());
                }
            }
        }
        // Even a fully enumerated net can be split into disconnected
        // islands. No original deck terminal remains to flag that case.
        if self.pins.len() > 1 {
            let mut parent = self.resistor_roots(&self.boundary_shorts);
            let mut components = HashMap::new();
            for pin in self.pins.iter().filter(|pin| !self.ground_net(&pin.net)) {
                let root = super::find(&mut parent, pin.node);
                if *components.entry(&pin.net).or_insert(root) != root {
                    return Err(format!(
                        "disconnected extraction pin {}:{} on net {}",
                        pin.instance, pin.terminal, pin.net
                    )
                    .into());
                }
            }
        }
        Ok(())
    }

    // Check owners before stamp() can create nodes. A pin that was rebound
    // by the hierarchical loader also anchors its extracted net. Check RC
    // components too: DSPF may omit *|NET, and a coupling capacitor alone
    // cannot bind the foreign plate to the island.
    fn check_island_nodes(&self, builder: &zams_solve::CircuitBuilder, island: &str) -> Result<()> {
        let divider = self.divider.unwrap_or('/');
        let bound: BTreeSet<_> = self.pins.iter().map(|p| p.net.as_str()).collect();
        let unbound = |net: &str| format!("island {island:?}: unbound extraction net {net:?}");
        for net in self.defined.0.keys().collect::<BTreeSet<_>>() {
            if !bound.contains(net.as_str())
                && !self.ground_net(net)
                && builder.existing_node(net).is_none()
                && builder
                    .existing_node(&hierarchy_path(net, divider))
                    .is_none()
            {
                return Err(unbound(net).into());
            }
        }
        let mut roots = self.resistor_roots(&self.boundary_shorts);
        let mut attached = vec![false; roots.len()];
        let names = self.circuit_names();
        for (i, name) in names.iter().enumerate() {
            if crate::front::is_spice_ground(name) || builder.existing_node(name).is_some() {
                attached[super::find(&mut roots, i as u32) as usize] = true;
            }
        }
        for &(p, n, _) in self.resistors.iter().chain(&self.capacitors) {
            for id in [p, n] {
                if !attached[super::find(&mut roots, id) as usize] {
                    return Err(unbound(names[id as usize]).into());
                }
            }
        }
        Ok(())
    }

    // The CLI stamps additional devices outside the solver's flat deck.
    pub(crate) fn check_remaining_nodes(&self, builder: &zams_solve::CircuitBuilder) -> Result<()> {
        if let Some(island) = &self.island {
            self.check_island_nodes(builder, island)?;
        }
        if let Some(net) = self
            .detached
            .iter()
            .find(|net| net.as_str() != "0" && builder.existing_node(net).is_some())
        {
            return Err(format!(
                "unmapped deck terminal on extracted net {}",
                crate::spice_spelling(net)
            )
            .into());
        }
        if let Some(id) = self
            .unbound_endpoints(|path| builder.existing_node(path).is_some())
            .next()
        {
            return Err(format!("unbound extraction net {}", self.names.name(id)).into());
        }
        Ok(())
    }

    // An internal junction needs two distinct resistive neighbours.
    // Keep only the first neighbour and drop proven junctions from the map.
    pub(super) fn unbound_endpoints(
        &self,
        bound: impl Fn(&str) -> bool,
    ) -> impl Iterator<Item = u32> {
        let mut missing: BTreeMap<_, _> = self
            .implicit_paths()
            .filter(|(_, path)| !bound(path))
            .map(|(id, _)| (id, (false, None)))
            .collect();
        for (resistive, branches) in [(true, &self.resistors), (false, &self.capacitors)] {
            if missing.is_empty() {
                break;
            }
            for &(a, b, value) in branches {
                if a == b || (!resistive && value == 0.) {
                    continue;
                }
                for (id, other) in [(a, b), (b, a)] {
                    if let Some((touched, first)) = missing.get_mut(&id) {
                        *touched = true;
                        if resistive && *first.get_or_insert(other) != other {
                            missing.remove(&id);
                        }
                    }
                }
            }
        }
        missing
            .into_iter()
            .filter_map(|(id, (touched, _))| touched.then_some(id))
    }

    pub(crate) fn needs_binding(&self) -> bool {
        !self.pins.is_empty()
            || !self.flat_ports.is_empty()
            || !self.hierarchical_owners.is_empty()
            || !self.alter_returns.is_empty()
    }

    pub(crate) fn needs_osdi_ports(&self) -> bool {
        let divider = self.divider.unwrap_or('/');
        self.pins.iter().any(|pin| {
            pin.terminal.parse::<usize>().is_err()
                && (pin.instance.starts_with('n')
                    || (pin.instance.starts_with('x')
                        && pin
                            .instance
                            .split([divider, '/', '.'])
                            .any(|s| s.starts_with('n'))))
        })
    }

    // A pin rewrite can remove the last deck terminal on the original net.
    // Keep connected owners in stamp() spelling, even without a port record.
    pub(crate) fn bound_nets(&self) -> BTreeSet<&str> {
        self.pins
            .iter()
            .filter_map(|pin| {
                let id = self.names.get(&pin.net)?;
                let name = self
                    .circuit_aliases
                    .get(id)
                    .or_else(|| self.literal_names.get(id))
                    .unwrap_or(&pin.net);
                (!self.detached.contains(name)).then_some(name.as_str())
            })
            .collect()
    }

    pub(crate) fn pin_bindings(&self, lines: &[&SpiceLine]) -> PinBindings<'_> {
        let divider = self.divider.unwrap_or('/');
        let roots = lines
            .iter()
            .map(|line| split(&line.text).0)
            .filter(|name| name.starts_with(['x', 'X']) && name.contains(['.', '/']))
            .map(str::to_ascii_lowercase)
            .collect();
        let mut pins = BTreeMap::<String, Vec<&Pin>>::new();
        let mut taps = BTreeMap::<String, BTreeMap<u32, String>>::new();
        let mut has_bjt = false;
        for pin in &self.pins {
            let path = instance_path(&pin.instance, divider, &roots).into_owned();
            if !pin.internal_net(divider) || self.names.get(&pin.net) != Some(&pin.node) {
                let mut parent = path.as_str();
                while let Some((scope, _)) = parent.rsplit_once('.') {
                    taps.entry(scope.into())
                        .or_default()
                        .entry(pin.node)
                        .or_insert_with(|| format!("__zams_pex_pin_{}", pin.node));
                    parent = scope;
                }
            }
            has_bjt |= path
                .rsplit('.')
                .next()
                .is_some_and(|name| name.starts_with('q'));
            pins.entry(path).or_default().push(pin);
        }
        let names = self.ordered_names();
        PinBindings {
            floating_return: self.floating_return(lines, &names),
            names,
            pins,
            taps,
            global_names: BTreeSet::new(),
            has_bjt,
            pending_globals: BTreeMap::new(),
            network: self,
            divider,
        }
    }
}

// The general card tokenizer coalesces commas and whitespace. An empty
// position must not shift a pin onto its neighbor during rebinding.
fn check_pin_list(mut args: &str, fields: &[&str], mut count: usize, instance: &str) -> Result<()> {
    for &field in fields {
        if count == 0 {
            break;
        }
        let group = field.strip_prefix('(').and_then(|s| s.strip_suffix(')'));
        let Some(rest) = args.strip_prefix(field) else {
            return Err(format!("missing deck terminal on {instance}").into());
        };
        if group.is_some_and(|s| s.split(',').any(|pin| pin.trim().is_empty())) {
            return Err(format!("missing deck terminal on {instance}").into());
        }
        count = count.saturating_sub(crate::front::terminal_fields(field).count());
        let rest = rest.trim_start();
        args = rest.strip_prefix(',').unwrap_or(rest).trim_start();
    }
    Ok(())
}

impl PinBindings<'_> {
    // Allocate in the local namespace after expanding deferred includes. Scan
    // identifiers so grouped terminals and references in expressions count too.
    pub(crate) fn allocate_ports(
        &mut self,
        path: &str,
        ports: &mut BTreeMap<String, String>,
        lines: &[&SpiceLine],
        globals: &BTreeSet<String>,
    ) {
        let Some(taps) = self.taps.get_mut(path) else {
            return;
        };
        let reserved: BTreeSet<_> = lines
            .iter()
            .flat_map(|l| {
                l.text
                    .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            })
            .filter(|word| word.starts_with("__"))
            .map(str::to_ascii_lowercase)
            .collect();
        for (&node, port) in taps {
            while ports.contains_key(port)
                || reserved.contains(port)
                || globals.contains(port)
                || self.global_names.contains(port)
            {
                port.push('_');
            }
            let tap = self.names[node as usize];
            ports.insert(port.clone(), escape_spice_name(tap).into_owned());
        }
    }

    pub(crate) fn declare_globals(&mut self, args: &str) {
        self.global_names.extend(crate::front::global_names(args));
    }

    // Forward the same extraction node through independently named private
    // ports. Only the top-level call connects directly to the flat tap.
    pub(crate) fn tap_ports<'a>(
        &'a self,
        path: &str,
        parent: &'a str,
    ) -> impl Iterator<Item = Result<(&'a str, &'a str)>> {
        self.taps
            .get(path)
            .into_iter()
            .flatten()
            .map(move |(&node, port)| {
                let actual = if parent.is_empty() {
                    self.names[node as usize]
                } else {
                    self.tap(parent, node)?
                };
                Ok((port.as_str(), actual))
            })
    }

    fn tap(&self, scope: &str, node: u32) -> Result<&str> {
        self.taps
            .get(scope)
            .and_then(|ports| ports.get(&node))
            .map(String::as_str)
            .ok_or_else(|| format!("missing extraction tap in {scope} for node {node}").into())
    }

    pub(crate) fn bind_pair(
        &mut self,
        line: &SpiceLine,
        instance: &str,
        resolve: impl Fn(&str) -> String,
    ) -> Result<Option<SpiceLine>> {
        let Some(bindings) = self.pins.remove(instance) else {
            return Ok(None);
        };
        let (terminals, _) = crate::front::source_prefix(split(&line.text).1)?;
        self.rewrite(line, instance, bindings, &terminals, None, resolve)
    }

    pub(crate) fn bind<'a>(
        &mut self,
        line: &SpiceLine,
        instance: &str,
        resolve: impl Fn(&str) -> String,
        ports: impl FnOnce(&str) -> Option<&'a [String]>,
        device_terminals: impl FnOnce(&str) -> Result<(usize, Option<&'a [String]>)>,
        model_and_area: impl FnOnce(&str, &str) -> bool,
    ) -> Result<Option<SpiceLine>> {
        let Some(bindings) = self.pins.remove(instance) else {
            return Ok(None);
        };
        let (cmd, args) = split(&line.text);
        let kind = cmd
            .as_bytes()
            .first()
            .ok_or("missing extraction instance")?
            .to_ascii_lowercase();
        let formals = if kind == b'x' {
            let (pos, _) = header(args)?;
            let sub = pos.last().ok_or("missing subcircuit name")?;
            let formal = ports(sub).ok_or_else(|| format!("unknown cell {sub} on {instance}"))?;
            if pos.len() != formal.len() + 1 {
                return Err(format!("port count mismatch for {sub}").into());
            }
            Some(formal)
        } else {
            None
        };
        // Keep byte ranges into the original card so parameter expressions,
        // waveform arguments and comments after the terminals survive intact.
        let fields = crate::front::comma_fields(args)?;
        let mut words = fields
            .iter()
            .copied()
            .filter(|s| kind != b'x' || !s.eq_ignore_ascii_case("params:"))
            .flat_map(crate::front::terminal_fields);
        let mut port_names = formals;
        let count = match kind {
            b'x' => formals.ok_or("missing extraction cell ports")?.len(),
            b'y' => crate::touchstone::spice_args(args)?.pins.len(),
            b'm' | b'n' => {
                let (count, names) = device_terminals(args)?;
                port_names = names;
                count
            }
            b'j' => 3,
            b'q' => {
                let mut fields = crate::front::grouped_fields(args, true)?;
                if let Some(group) = fields
                    .first()
                    .and_then(|s| s.strip_prefix('(')?.strip_suffix(')'))
                {
                    fields.splice(..1, crate::front::grouped_fields(group, true)?);
                }
                // Only positional operands can be a substrate, model or area.
                // Named options may start with M even when AREA is present.
                match crate::front::parameters::split_assignments(&fields).0 {
                    [_, _, _, _] => 3,
                    [_, _, _, model, area] if model_and_area(model, area) => 3,
                    [_, _, _, _, _] | [_, _, _, _, _, _] => 4,
                    _ => return Err(format!("invalid BJT terminals on {instance}").into()),
                }
            }
            b'o' => {
                // O cards end with the model name after four pins per conductor.
                let count = words.clone().count().saturating_sub(1);
                if !matches!(count, 4 | 8 | 12 | 16) {
                    return Err(format!("{instance} requires four terminals per conductor").into());
                }
                count
            }
            b'e' | b'g' | b's' | b't' => 4,
            // A positional W has two pins followed by a controlling source
            // and a CSW model. W lines with RLGCMODEL= use a different grammar.
            b'w' if !args.contains('=') => 2,
            b'r' | b'c' | b'l' | b'd' | b'v' | b'i' | b'b' | b'h' | b'f' | b'p' => 2,
            _ => return Err(format!("unsupported extraction instance {instance}").into()),
        };
        if args.contains([',', '(']) {
            // E/G control operands may instead be expressions or options.
            let positional = if matches!(kind, b'e' | b'g') {
                2
            } else {
                count
            };
            check_pin_list(args, &fields, positional, instance)?;
        }
        let mut terminals: Vec<_> = words.by_ref().take(count).collect();
        if matches!(kind, b'e' | b'g') {
            let (p, n, tail) = crate::devices::source_pair(instance, args, "output")?;
            terminals = vec![p, n];
            terminals.extend(crate::devices::eg_control_pins(instance, tail)?);
        }
        self.rewrite(line, instance, bindings, &terminals, port_names, resolve)
    }

    fn rewrite(
        &mut self,
        line: &SpiceLine,
        instance: &str,
        bindings: Vec<&Pin>,
        terminals: &[&str],
        port_names: Option<&[String]>,
        resolve: impl Fn(&str) -> String,
    ) -> Result<Option<SpiceLine>> {
        let path = instance.rsplit_once('.').map_or("", |(path, _)| path);
        let kind = split(&line.text).0.as_bytes()[0].to_ascii_lowercase();
        let divider = self.divider;
        let mut replacements = BTreeMap::new();
        for pin in bindings {
            let term = literal(&pin.terminal, divider);
            let term = term.as_ref();
            let index = if let Some(formal) = port_names {
                let mut matches = formal
                    .iter()
                    .enumerate()
                    .filter(|(_, n)| n.eq_ignore_ascii_case(term));
                let first = matches.next().map(|(i, _)| i);
                if matches.next().is_some() {
                    return Err(format!("ambiguous extraction pin {instance}:{term}").into());
                }
                first
            } else if kind == b'n' {
                // Without a descriptor only numbered pins are meaningful.
                None
            } else {
                match term {
                    "+" => Some(0),
                    "-" => Some(1),
                    _ => named_terminal(kind, term),
                }
            }
            // A numeric formal name wins over a one-based positional alias.
            .or_else(|| term.parse::<usize>().ok()?.checked_sub(1))
            .filter(|&i| i < terminals.len())
            .ok_or_else(|| format!("unknown extraction pin {instance}:{term}"))?;
            let actual = terminals.get(index).ok_or("missing deck terminal")?;
            let new = self.names[pin.node as usize];
            let net = literal(&pin.net, divider);
            // A tap is spliced into a card and must survive as one terminal.
            if new.contains('=') || crate::front::terminal_fields(new).next() != Some(new) {
                return Err(format!("invalid extraction tap {new:?} for {instance}:{term}").into());
            }
            // SPICE resolves 0 and GND before formal substitution. Rewriting
            // such an actual would silently bypass the extracted return.
            if kind == b'x'
                && port_names.is_some_and(|ports| crate::front::is_spice_ground(&ports[index]))
                && !crate::front::is_spice_ground(new)
            {
                return Err(
                    format!("cannot rebind ground formal {instance}:{term} to {new}").into(),
                );
            }
            let connected = resolve(actual);
            if !(connected == hierarchy_path(&pin.net, divider)
                || connected == escape_spice_name(&net)
                || connected == escape_spice_name(new)
                || (self.network.ground_net(&connected) && self.network.ground_net(&pin.net)))
            {
                // A capacitor-only tap was folded into its owner before
                // binding. Keep its original schematic name in the error.
                let error = if self.network.aliases.iter().any(|(&tap, &owner)| {
                    owner == pin.node && connected == escape_spice_name(self.names[tap as usize])
                }) {
                    format!("instance pin {instance}:{term} uses schematic node {connected} but declares net {net}")
                } else {
                    format!("extraction pin {instance}:{term} belongs to {net}, deck connects {connected}")
                };
                // A selected .global can follow the call that uses it.
                if path.is_empty() || !actual.eq_ignore_ascii_case(&net) {
                    return Err(error.into());
                }
                self.pending_globals.insert(net.to_string(), error);
            }
            let start = (actual.as_ptr() as usize)
                .checked_sub(line.text.as_ptr() as usize)
                .filter(|&i| {
                    line.text
                        .get(i..)
                        .is_some_and(|s| !actual.is_empty() && s.starts_with(*actual))
                })
                .ok_or_else(|| format!("invalid deck terminal for {instance}:{term}"))?;
            let replacement = if pin.internal_net(divider) && new == net {
                actual.to_string()
            } else if path.is_empty() {
                new.to_owned()
            } else {
                self.tap(path, pin.node)?.to_owned()
            };
            if replacements
                .insert(start, (actual.len(), replacement))
                .is_some()
            {
                return Err(format!("duplicate extraction pin {instance}:{term}").into());
            }
        }
        let mut line = line.clone();
        let mut end = line.text.len();
        for (start, (len, new)) in replacements.into_iter().rev() {
            if start + len > end {
                return Err(format!("overlapping extraction terminals on {instance}").into());
            }
            line.text.replace_range(start..start + len, &new);
            end = start;
        }
        Ok(Some(line))
    }

    pub(crate) fn needs_global_replay(&self, globals: &BTreeSet<String>) -> bool {
        // Rebind a deferred pin with all globals in scope. The declaration
        // alone cannot establish ownership if a formal shadows that name.
        self.pending_globals.keys().any(|net| globals.contains(net))
            || self
                .taps
                .values()
                .flat_map(|taps| taps.values())
                .any(|port| globals.contains(port))
    }

    pub(crate) fn finish(self) -> Result<()> {
        if let Some(error) = self.pending_globals.into_values().next() {
            return Err(error.into());
        }
        if let Some(instance) = self.pins.keys().next() {
            return Err(format!("unresolved extraction instance {instance}").into());
        }
        if let Some(pin) = self.floating_return {
            return Err(format!(
                "extraction pin {}:{} has no conductive path to ground or a host return",
                pin.instance, pin.terminal
            )
            .into());
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diode_extraction_aliases_preserve_polarity_and_tap_names() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("host.sp");
        std::fs::write(&host, "* diode\nV1 mid 0 1\nD1 mid 0 dm\n.model dm d\n.end")?;
        let path = dir.0.join("wire.dspf");
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        let nodes = |a: &str, k: &str| -> Result<_> {
            std::fs::write(
                &path,
                format!(
                    "*|NET mid 0\n*|I (D1:p D1 {a} I 0 0)\nRw1 mid D1:p 10\n\
                     *|NET 0 0\n*|I (D1:n D1 {k} I 0 0)\nRw2 D1:n 0 1"
                ),
            )?;
            let deck = crate::deck::load_deck(&host, &flags)?;
            Ok(deck
                .elements()
                .iter()
                .find(|e| e.name == "d1")
                .unwrap()
                .nodes
                .clone())
        };
        for (a, k) in [
            ("P", "N"),
            ("a", "c"),
            ("Anode", "Cathode"),
            ("a", "k"),
            ("1", "2"),
            ("+", "-"),
        ] {
            assert_eq!(nodes(a, k)?, ["d1:p", "d1:n"]);
        }
        assert!(nodes("p", "b")
            .unwrap_err()
            .to_string()
            .contains("unknown extraction pin"));
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn issue_1987_named_n_pins_follow_external_descriptor_order() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../zams-osdi/tests/osdi_mock/mock_resistor.c");
        // The mock exposes c, b, e, s followed by the internal node dt.
        assert!(std::process::Command::new("cc")
            .args(["-shared", "-fPIC", "-DVBIC_TERMINAL_PROBE"])
            .arg(source)
            .args(["-lm", "-o"])
            .arg(dir.0.join("mock.osdi"))
            .status()?
            .success());
        let host = dir.0.join("host.sp");
        std::fs::write(
            &host,
            "* host\npre_osdi mock.osdi\nVe vee 0 0\nX1 vee cell\n\
            .subckt cell rail\nN1 (c,b,rail,rail) qm\n.model qm vbic13_4t\n.ends\n.end",
        )?;
        let path = dir.0.join("wire.dspf");
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        let nodes = |pin: &str| -> Result<_> {
            std::fs::write(
                &path,
                format!("*|NET vee 0\n*|I (tap X1/N1 {pin} I 0 0 0)\nRw vee tap 500"),
            )?;
            let deck = crate::deck::load_deck(&host, &flags)?;
            let n = deck.elements().iter().find(|e| e.name == "x1.n1").unwrap();
            Ok(n.nodes.clone())
        };
        assert_eq!(nodes("S")?, ["x1.c", "x1.b", "vee", "tap"]);
        assert_eq!(nodes("S")?, nodes("4")?);
        assert_eq!(nodes("E")?, ["x1.c", "x1.b", "tap", "vee"]);
        assert_eq!(nodes("E")?, nodes("3")?);
        for pin in ["dt", "source", "g", "+"] {
            let err = nodes(pin).unwrap_err();
            assert!(err.to_string().contains("unknown extraction pin"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn partial_coupling_taps_load_the_host_or_ground_like_bare_nets() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("cc.sp");
        std::fs::write(
            &host,
            "* partial load\nV1 in 0 dc 0 ac 1\nVagg agg 0 0\nRl out 0 1meg\n.end",
        )?;
        let spef = |metadata: &str, plates: &str| {
            format!(
                "*DIVIDER /\n*C_UNIT 1 PF\n*R_UNIT 1 KOHM\n{metadata}\n\
                     *D_NET out 1\n*CAP\n1 {plates} 1\n*RES\n1 in out 1\n*END\n"
            )
        };
        for (ext, text, target) in [
            ("spef", spef("*DELIMITER :", "out agg:7"), "agg"),
            ("spef", spef("*GROUND_NETS VSS", "out VSS:3"), "0"),
            ("spef", spef("", "out VSS:3") + "*GROUND_NETS VSS", "0"),
            (
                "spef",
                spef("*DELIMITER |\n*NAME_MAP\n*2 AGG", "*2|17 out"),
                "agg",
            ),
            (
                "spef",
                spef("*NAME_MAP\n*2 VSS\n*GROUND_NETS *2", "out *2:7"),
                "0",
            ),
            (
                "dspf",
                "*|DELIMITER :\n*|NET out 1p\nR1 in out 1k\nC2 out agg:7 1p".into(),
                "agg",
            ),
            (
                "dspf",
                "*|DELIMITER :\n*|GROUND_NET vss\nR1 in out 1k\nC2 out vss:3 1p".into(),
                "0",
            ),
        ] {
            let path = dir.0.join(format!("cc.{ext}"));
            std::fs::write(&path, &text)?;
            let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
            let deck = crate::deck::load_deck(&host, &flags)?;
            let (a, b, _) = deck
                .parasitics
                .as_ref()
                .unwrap()
                .capacitances()
                .next()
                .unwrap();
            assert_eq!(if a == "out" { b } else { a }, target, "{text}");
            let circuit = deck.circuit()?;
            let out = circuit.node("out").unwrap().0;
            let gain = circuit.map_ac_frequencies(
                &[1e9],
                None,
                1,
                &zams_solve::linear::Backend::Auto,
                |p| p.x[out].abs(),
            )?[0];
            // 1 / |1 + R/Rload + j*omega*R*C| at 1 GHz.
            assert!(
                (gain - 1. / 1.001_f64.hypot(std::f64::consts::TAU)).abs() < 1e-13,
                "{text}: {gain}"
            );
        }
        Ok(())
    }

    #[test]
    fn partial_return_taps_follow_alter_before_sensitivity_lowering() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("return.sp");
        let path = dir.0.join("partial.spef");
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        std::fs::write(&host,
            "* return\nV1 a 0 ac 1\n.alter add return\nRret VSS 0 1k\n.alter exact tap\nRtap VSS:3 0 2k\n.end")?;
        std::fs::write(
            &path,
            "*C_UNIT 1 PF\n*GROUND_NETS VSS\n*D_NET a 1\n*CAP\n1 a VSS:3 1\n*END",
        )?;
        for analysis in ["ac", "ac-sens"] {
            let (cards, network) = crate::deck::load_inputs(&host, &flags, false, Some(analysis))?;
            let plan = crate::deck::DeckPlan::new(&cards, &flags, network)?;
            for (i, expected) in ["0", "vss", "vss:3"].into_iter().enumerate() {
                let deck = plan.point(i, &Default::default())?;
                if analysis == "ac-sens" {
                    let cap = deck.elements().iter().find(|e| e.kind == 'c').unwrap();
                    assert_eq!(cap.nodes, ["a", expected]);
                } else {
                    let caps = deck.parasitics.as_ref().unwrap().capacitances();
                    assert!(caps.eq([("a", expected, 1e-12)]));
                }
                let circuit = deck.circuit()?;
                assert_eq!(circuit.node("vss:3").is_some(), expected == "vss:3");
                circuit.dc(0., &zams_solve::linear::Backend::Auto)?;
            }
        }
        Ok(())
    }

    #[test]
    fn partial_taps_preserve_explicit_connections_and_reject_missing_hosts() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("cc.sp");
        std::fs::write(
            &host,
            "* host\nV1 out 0 1\nVagg agg 0 0\nRret vss 0 10\nRtap agg:9 0 50\n.end",
        )?;
        let path = dir.0.join("cc.spef");
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        let load = |name: &str, extra: &str| -> Result<_> {
            std::fs::write(
                &path,
                format!(
                    "*DELIMITER :\n*C_UNIT 1 PF\n*R_UNIT 1 OHM\n*GROUND_NETS VSS\n\
                *D_NET out 1\n*CAP\n1 out {name} 1\n*END\n{extra}"
                ),
            )?;
            crate::deck::load_deck(&host, &flags)
        };
        for (name, extra, target) in [
            (
                "agg:7",
                "*D_NET agg 1\n*CAP\n1 agg:7 out 1\n*RES\n1 agg agg:7 1\n*END",
                "agg:7",
            ),
            ("agg:9", "", "agg:9"),
            ("vss:3", "", "vss"),
        ] {
            let deck = load(name, extra)?;
            let caps: Vec<_> = deck.parasitics.as_ref().unwrap().capacitances().collect();
            assert_eq!(caps, [("out", target, 1e-12)]);
        }
        let err = load("missing:7", "")
            .and_then(|deck| deck.circuit())
            .expect_err("missing host");
        assert!(err.to_string().contains("missing:7"), "{err}");
        Ok(())
    }

    #[test]
    fn partial_extraction_finds_both_child_and_literal_slash_nodes() -> Result<()> {
        use zams_solve::{linear::Backend, Complex64 as C};

        let dir = crate::Scratch::new()?;
        let host = dir.0.join("host.sp");
        for (ext, cap, res) in [
            (
                "spef",
                "*DIVIDER /\n*C_UNIT 1 PF\n*R_UNIT 1 OHM\n*D_NET in 1\n\
                 *CAP\n1 in:1 x1/mid 1\n*RES\n1 in in:1 10\n*END",
                "*DIVIDER /\n*R_UNIT 1 OHM\n*D_NET in 0\n*RES\n1 in in:1 10\n2 in:1 x1/mid 10\n*END",
            ),
            (
                "dspf",
                "*|DIVIDER /\n*|NET in 0\nR1 in in:1 10\nC1 in:1 x1/mid 1p",
                "*|DIVIDER /\n*|NET in 0\nR1 in in:1 10\nR2 in:1 x1/mid 10",
            ),
        ] {
            let path = dir.0.join(format!("partial.{ext}"));
            let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
            for (load, absent) in [
                ("X1 out cell\n.subckt cell o\nR1 mid o 1k\nR3 mid 0 1k\n.ends", "x1/mid"),
                ("R1 X1/MID out 1k\nR3 X1/MID 0 1k", "x1.mid"),
                (".global x1/mid\nX2 out cell\n.subckt cell o\n\
                  R1 x1/mid o 1k\nR3 x1/mid 0 1k\n.ends", "x1.mid"),
            ] {
                std::fs::write(
                    &host,
                    format!("* host\nV1 in 0 dc 1 ac 1\nR0 in 0 1k\nR2 out 0 1k\n{load}\n.end\n"),
                )?;
                let circuit = |branch| -> Result<_> {
                    std::fs::write(&path, branch)?;
                    let deck = crate::deck::load_deck(&host, &flags)?;
                    let mut reference = Vec::new();
                    deck.parasitics.as_ref().unwrap().write_spice(&mut reference)?;
                    assert!(!String::from_utf8(reference)?.contains(absent));
                    let c = deck.circuit()?;
                    assert!(c.node(absent).is_none(), "{ext} {absent}");
                    Ok(c)
                };
                let c = circuit(res)?;
                let out = c.node("out").unwrap().0;
                let dc = c.dc(0., &Backend::Auto)?[out];
                assert!((dc - 50. / 103.).abs() < 1e-13);
                let c = circuit(cap)?;
                let out = c.node("out").unwrap().0;
                let ac = c.map_ac_frequencies(&[1e9], None, 1, &Backend::Auto, |p| p.x[out])?[0];
                let z = C::new(10., -1. / (std::f64::consts::TAU * 1e9 * 1e-12));
                let expected = C::new(0.5, 0.) / (C::new(1., 0.) + z * 1.5e-3);
                assert!((ac - expected).abs() < 1e-13);
            }
        }
        Ok(())
    }

    #[test]
    fn implicit_paths_prefer_existing_children_and_report_dangling_ends() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("host.sp");
        let path = dir.0.join("partial.dspf");
        std::fs::write(
            &host,
            "* host\nV1 in 0 1\nX1 0 cell\nRflat x1/mid 0 1k\n\
                    .subckt cell g\nRload mid g 1k\n.ends\n.end",
        )?;
        let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
        let load = |end: &str| -> Result<_> {
            std::fs::write(
                &path,
                format!("*|DIVIDER /\n*|NET in 0\nR1 in x1/seg 10\nR2 x1/seg {end} 10"),
            )?;
            crate::deck::load_deck(&host, &flags)?.circuit()
        };
        let c = load("x1/mid")?;
        let dc = c.dc(0., &zams_solve::linear::Backend::Auto)?;
        assert_eq!(dc[c.node("x1/mid").unwrap().0], 0.);
        assert!((dc[c.node("x1.mid").unwrap().0] - 50. / 51.).abs() < 1e-13);
        let err = load("x1/missing").expect_err("unbound branch");
        assert!(err.to_string().contains("x1/missing"), "{err}");
        Ok(())
    }

    #[test]
    fn shunts_parallel_resistors_and_couplings_do_not_bind_missing_endpoints() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let host = dir.0.join("host.sp");
        std::fs::write(
            &host,
            "* host\nV1 in 0 1\nRload out mid 1k\nRaux mid 0 1k\n.end",
        )?;
        for (dspf, spef) in [
            (
                "R1 in x1/seg 10\nR2 x1/seg x1/missing 10\nC1 x1/missing 0 1p",
                "*D_NET in 1\n*CAP\n1 x1/missing 1\n*RES\n1 in x1/seg 10\n2 x1/seg x1/missing 10",
            ),
            (
                "R1 in x1/missing 10\nR2 x1/missing in 20",
                "*D_NET in 0\n*RES\n1 in x1/missing 10\n2 x1/missing in 20",
            ),
            (
                "C1 in x1/missing 1p\nC2 x1/missing out 1p",
                "*D_NET in 2\n*CAP\n1 in x1/missing 1\n2 x1/missing out 1",
            ),
        ] {
            for (ext, text) in [
                ("dspf", format!("*|DIVIDER /\n*|NET in 0\n{dspf}")),
                (
                    "spef",
                    format!("*DIVIDER /\n*C_UNIT 1 PF\n*R_UNIT 1 OHM\n{spef}\n*END"),
                ),
            ] {
                let path = dir.0.join(format!("partial.{ext}"));
                std::fs::write(&path, &text)?;
                let flags = BTreeMap::from([("--parasitics".into(), path.display().to_string())]);
                let (cards, rc) = crate::deck::load_inputs(&host, &flags, false, None)?;
                // Reducing the unrelated host divider must leave the same diagnostic.
                for fmax in [None, Some(1e9)] {
                    let mut plan = crate::deck::DeckPlan::new(&cards, &flags, rc.clone())?;
                    let options = crate::front::TransientOptions::new(false, fmax, 1, rc.clone());
                    plan.template.enable_optimizations(options)?;
                    let mut deck = plan.point(0, &plan.models)?;
                    if let Some(merged) = plan.template.take_optimizations(0)?.network {
                        deck.parasitics = Some(merged.into());
                    }
                    let err = deck.circuit().expect_err(&text);
                    assert_eq!(
                        err.to_string(),
                        "unbound extraction net x1/missing",
                        "{text}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn zero_ohm_links_conduct_but_zero_caps_and_self_branches_are_inert() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("links.dspf");
        std::fs::write(
            &path,
            "*|DIVIDER /\n*|NET in 0\nR1 in x1/seg 10\nR2 x1/seg out 10\n\
             C1 x1/unused 0 0\nR3 x1/unused x1/unused 10",
        )?;
        let mut net = Network::load(&path)?;
        net.prepare_import(&path, &BTreeMap::new(), &Default::default())?;
        // ERC represents ideal jumpers as zero-ohm resistors.
        net.resistors[0].2 = 0.;
        net.check_remaining_nodes(&zams_solve::CircuitBuilder::new())
    }

    #[test]
    fn ngspice_parasitics_use_the_host_hierarchy_and_literal_pin_spelling() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("tap.spef");
        std::fs::write(
            &path,
            "*DIVIDER |
*R_UNIT 1 KOHM
*D_NET X1|tap 0
*CONN
*P load.%2e O
*RES
1 X1|tap load.%2e 3
*END",
        )?;
        let net = Network::load(&path)?;
        let mut deck = Vec::new();
        net.write_spice(&mut deck)?;
        assert_eq!(
            String::from_utf8(deck)?,
            "R__zams_parasitic_0 x1.tap load.%2e 3e3\n"
        );
        Ok(())
    }

    #[test]
    fn stamp_and_noise_share_pin_identity_and_preserve_qualified_nodes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("pins.dspf");
        std::fs::write(&path, "*|GROUND_NET VSS\n*|NET in 0\n*|I (Rload.1 Rload 1 I 0 0 0)\nR1 x1.mid Rload.1 1k\nR2 Rload.1 VSS 2k")?;
        let net = Network::load(&path)?;
        let mut builder = zams_solve::CircuitBuilder::new();
        let terminal = builder.node("rload%2e1");
        net.stamp(&mut builder)?;
        let c = builder.build()?;
        assert_eq!(c.probe_node("rload.1"), Some(terminal));
        assert_eq!(c.node("rload.1"), None);
        assert!(c.node("x1.mid").is_some());
        assert_eq!(
            net.resistances().collect::<Vec<_>>(),
            [("x1.mid", "rload%2e1", 1000.), ("rload%2e1", "0", 2000.)]
        );
        Ok(())
    }

    #[test]
    fn coupled_line_binds_every_numbered_terminal_and_leaves_the_model() {
        for conductors in 1..=4 {
            let mut network = Network::default();
            let mut nodes = Vec::new();
            let mut taps = Vec::new();
            for i in 1..=4 * conductors {
                let net = format!("n{i}");
                let tap = format!("tap{i}");
                let node = network.id(&tap).unwrap();
                network.add_pin(Pin {
                    node,
                    instance: "o1".into(),
                    terminal: i.to_string(),
                    net: net.clone(),
                });
                nodes.push(net);
                taps.push(tap);
            }
            for (open, sep, close) in [("(", ",", ")"), ("", " ", "")] {
                let card = |pins: &[String]| format!("O1 {open}{}{close} model", pins.join(sep));
                let line = SpiceLine {
                    text: card(&nodes),
                    source: None,
                };
                let mut bindings = network.pin_bindings(&[&line]);
                let bound = bindings
                    .bind(
                        &line,
                        "o1",
                        str::to_owned,
                        |_| None,
                        |_| unreachable!(),
                        |_, _| false,
                    )
                    .unwrap()
                    .unwrap();
                assert_eq!(bound.text, card(&taps));
                bindings.finish().unwrap();
            }
        }
    }
}
