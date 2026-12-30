//! Resolve map nodes against independent deck namespaces before binding global SV slots.
use super::{BTreeMap, BTreeSet, LoadedDeck, Map, Path, Result};
use zams_solve::{CircuitBuilder, Node, SsE2l, Threshold, GROUND};

pub(crate) fn paths(
    netlist: Option<&String>,
    map_dir: &Path,
    map: &Map,
    flags: &BTreeMap<String, String>,
) -> Result<Vec<(String, std::path::PathBuf)>> {
    let mut paths = Vec::new();
    for (name, file) in &map.islands {
        let path = zams_api::clean_canonicalize(&map_dir.join(file))
            .map_err(|e| format!("island {name:?}, deck {file:?}: {e}"))?;
        paths.push((name.clone(), path));
    }
    if let Some(path) = netlist {
        let path = zams_api::clean_canonicalize(Path::new(path))?;
        if !paths.iter().any(|(_, p)| p == &path) {
            paths.insert(0, (String::new(), path));
        }
    }
    if paths.is_empty() {
        return Err("missing --netlist or connect map islands".into());
    }
    if paths.len() > 1 && flags.contains_key("--parasitics") {
        return Err("--parasitics requires a single analog deck; use a {deck, parasitics} entry for each extracted island".into());
    }
    if paths.len() > 1 && flags.contains_key("--dspf") {
        return Err(
            "--dspf requires a single analog deck. Use .dspf_include in each extracted island"
                .into(),
        );
    }
    if !map.island_parasitics.is_empty() && flags.contains_key("--parasitics") {
        return Err("cannot combine --parasitics with island parasitics".into());
    }
    Ok(paths)
}

pub(super) fn load_inputs(
    name: &str,
    path: &Path,
    map: &Map,
    flags: &super::Flags,
    unmatched: &mut BTreeSet<String>,
    sampled: &[&str],
) -> Result<crate::deck::Inputs> {
    let extraction = map.island_parasitics.get(name);
    let load = |flags: &super::Flags| {
        if let Some(file) = extraction {
            let mut local = flags.clone();
            local.insert(
                "--parasitics".into(),
                file.to_str()
                    .ok_or("non-UTF8 island extraction path")?
                    .into(),
            );
            crate::deck::load_cosim_inputs(path, &local, Some(name), sampled)
        } else {
            crate::deck::load_cosim_inputs(path, flags, None, sampled)
        }
    };
    let Some(sets) = flags.get("--set").filter(|_| !map.islands.is_empty()) else {
        return load(flags);
    };
    let mut local = flags.clone();
    let mut assignments = Vec::new();
    let mut shared = BTreeSet::new();
    for pair in sets.split('\0') {
        let (key, value) = pair.split_once('=').ok_or("expected --set NAME=VALUE")?;
        if let Some((island, param)) = key.trim().split_once('.') {
            if !map.islands.contains_key(island) {
                return Err(format!("unknown --set island {island:?}").into());
            }
            if name == island {
                assignments.push(format!("{param}={value}"));
            }
        } else {
            shared.insert(key.trim().to_ascii_lowercase());
            assignments.push(pair.to_owned());
        }
    }
    if assignments.is_empty() {
        local.remove("--set");
    } else {
        local.insert("--set".into(), assignments.join("\0"));
    }
    let (mut cards, rc) = load(&local)?;
    if !shared.is_empty() {
        let seed = flags
            .get("--param-seed")
            .map(|s| crate::integer(s))
            .transpose()?
            .unwrap_or(0);
        let known = crate::front::island_parameters(&cards, seed)?;
        cards.sets.retain(|set| {
            if !shared.contains(&set.name) {
                return true;
            }
            if known.contains(&set.name) {
                unmatched.remove(&set.name);
                return true;
            }
            false
        });
    }
    Ok((cards, rc))
}

/// The map name is the stable noise stream ID, even when replaying one named
/// deck in isolation. Keep the original stream for the unnamed --netlist.
pub(super) fn noise_seed(base: u64, name: &str) -> u64 {
    if name.is_empty() {
        return base;
    }
    let id = zams_solve::fnv1a(zams_solve::FNV_OFFSET, name.as_bytes());
    // SplitMix64 finalizer over the full-width seed and island ID.
    crate::analysis::splitmix64(base ^ id)
}

pub(super) struct Island<'a> {
    pub name: &'a str,
    pub(super) deck: &'a LoadedDeck,
    pub builder: CircuitBuilder,
    pub rails: BTreeSet<Node>,
    // Keep both terminals of named domains, meters and effective pin
    // supplies. A monitored rail may have no digital pin of its own.
    pub rail_returns: BTreeMap<Node, BTreeSet<Node>>,
    pub guards: Vec<SsE2l>,
    pub couplings: Vec<[Node; 2]>,
    voltages: BTreeMap<Node, (String, bool)>,
}

impl<'a> Island<'a> {
    pub fn new(name: &'a str, deck: &'a LoadedDeck, map: &Map, part: u32) -> Result<Self> {
        let mut builder = deck
            .base_builder(&deck.base, None)
            .map_err(|e| super::TrialCircuitError(e.to_string()))?;
        let events = map.bind_drivers(name, &mut builder, part)?;
        deck.stamp_typed(&mut builder, false, false)
            .map_err(|e| super::TrialCircuitError(e.to_string()))?;
        Ok(Self {
            name,
            deck,
            builder,
            guards: events.guards,
            couplings: events.couplings,
            rails: BTreeSet::from([GROUND]),
            rail_returns: BTreeMap::new(),
            voltages: BTreeMap::new(),
        })
    }

    pub(super) fn node(&self, name: &str) -> Result<Option<Node>> {
        Ok(self.builder.probe_node(self.deck.node_name(name)?))
    }

    pub fn observe(&mut self, name: &str) -> Result<Node> {
        self.column(name, true)
    }

    // Deck probes are local even when several islands have the same node.
    // Single-ended selections share the map's per-node waveform column.
    pub fn observe_deck(&mut self) -> Result<Vec<(String, [Node; 2])>> {
        if self.deck.save_currents() {
            return Err(".option savecurrents: cosim recordings support only voltages".into());
        }
        let saves = &self.deck.saves;
        if saves.has_wildcards() {
            return Err("cosim requires explicit voltages for .save, .print and .probe".into());
        }
        let mut pairs = Vec::new();
        for label in &saves.labels {
            if !label.starts_with("v(") {
                return Err(saves
                    .error(label, "cosim recordings support only voltages")
                    .into());
            }
            let (p, reference) = crate::deck::voltage_terminals(label)?;
            if let Some(n) = reference {
                let node = |name| self.required_node(name).map_err(|e| saves.error(label, e));
                let pair = [node(p)?, node(n)?];
                self.couplings.push(pair);
                let [p, n] = [p, n].map(|name| super::qualified(self.name, name));
                pairs.push((format!("{p},{n}"), pair));
            } else {
                self.observe(p).map_err(|e| saves.error(label, e))?;
            }
        }
        Ok(pairs)
    }

    fn required_node(&self, name: &str) -> Result<Node> {
        self.node(name)?
            .ok_or_else(|| format!("unknown analog node {name:?} in island {:?}", self.name).into())
    }

    fn column(&mut self, name: &str, probe: bool) -> Result<Node> {
        let node = self.required_node(name)?;
        let (_, observed) = self
            .voltages
            .entry(node)
            .or_insert_with(|| (super::qualified(self.name, name), false));
        *observed |= probe;
        Ok(node)
    }

    pub fn probes(&self) -> impl Iterator<Item = Node> + '_ {
        self.voltages
            .iter()
            .filter_map(|(&row, (_, probe))| probe.then_some(row))
    }

    pub fn columns(&mut self, group: usize) -> impl Iterator<Item = (String, (usize, [Node; 2]))> {
        std::mem::take(&mut self.voltages)
            .into_iter()
            .map(move |(node, (name, _))| (name, (group, [node, GROUND])))
    }
}

fn qualified<'a, 'g>(
    mut names: impl Iterator<Item = &'g str>,
    name: &'a str,
) -> Option<(usize, &'a str)> {
    let (prefix, local) = name.split_once('.')?;
    Some((names.position(|n| n == prefix)?, local))
}

pub(crate) fn address<'a, 'g>(
    names: impl ExactSizeIterator<Item = &'g str> + Clone,
    name: &'a str,
    context: Option<usize>,
    exists: impl Fn(usize, &str) -> Result<bool>,
) -> Result<(usize, &'a str)> {
    let default =
        context.or_else(|| (names.len() == 1 || names.clone().next() == Some("")).then_some(0));
    if let Some((i, local)) = qualified(names, name) {
        if let Some(g) = default {
            if !exists(g, name)? {
                return Ok((i, local));
            }
            if exists(i, local)? {
                return Err(format!("ambiguous analog node {name:?}: both an island-qualified and a hierarchical node").into());
            }
            return Ok((g, name));
        }
        return Ok((i, local));
    }
    default
        .map(|g| (g, name))
        .ok_or_else(|| format!("expected island.node for analog node {name:?}").into())
}

fn mapped_address<'a>(
    groups: &[Island<'_>],
    name: &'a str,
    island: Option<&str>,
) -> Result<(usize, &'a str)> {
    let mut names = groups.iter().map(|g| g.name);
    if let Some(owner) = island {
        let i = names
            .position(|n| n == owner)
            .ok_or_else(|| format!("unknown island {owner:?}"))?;
        return Ok((i, name));
    }
    address(names, name, None, |i, n| Ok(groups[i].node(n)?.is_some()))
}

/// A measurement can read any circuit row without adding a waveform column.
pub(super) fn probe(
    groups: &[Island<'_>],
    name: &str,
    context: Option<usize>,
) -> Result<(usize, Node)> {
    let (i, local) = address(groups.iter().map(|g| g.name), name, context, |i, n| {
        Ok(groups[i].node(n)?.is_some())
    })?;
    let node = groups[i]
        .node(local)?
        .ok_or_else(|| format!("unknown cosim probe v({name})"))?;
    Ok((i, node))
}

pub(super) fn voltage_pair(
    groups: &[Island<'_>],
    label: &str,
    (p, n): (&str, Option<&str>),
) -> Result<(usize, [Node; 2])> {
    if let Some(n) = n.filter(|_| p == "0" || p.eq_ignore_ascii_case("gnd")) {
        let (group, negative) = probe(groups, n, None)?;
        return Ok((group, [GROUND, negative]));
    }
    let (group, positive) = probe(groups, p, None)?;
    let (owner, negative) = probe(groups, n.unwrap_or("0"), Some(group))?;
    if owner != group {
        return Err(format!("cosim probe {label} must use nodes on the same island").into());
    }
    Ok((group, [positive, negative]))
}

pub(super) fn observe(
    groups: &mut [Island<'_>],
    name: &str,
    island: Option<&str>,
) -> Result<(usize, Node)> {
    let (i, local) = mapped_address(groups, name, island)?;
    Ok((i, groups[i].observe(local)?))
}

pub(super) fn local_node(groups: &mut [Island<'_>], group: usize, name: &str) -> Result<Node> {
    let local = local_name(groups, group, name)?;
    groups[group].observe(local)
}

fn local_name<'a>(groups: &[Island<'_>], group: usize, name: &'a str) -> Result<&'a str> {
    let (i, local) = address(groups.iter().map(|g| g.name), name, Some(group), |i, n| {
        Ok(groups[i].node(n)?.is_some())
    })?;
    if i != group {
        return Err(format!(
            "cross-island rail or reference {name:?} on island {:?}",
            groups[group].name
        )
        .into());
    }
    Ok(local)
}

fn rails(
    groups: &mut [Island<'_>],
    group: usize,
    pair: [Option<&String>; 2],
) -> Result<[Option<Node>; 2]> {
    let mut nodes = [None; 2];
    for (dest, name) in nodes.iter_mut().zip(pair) {
        if let Some(name) = name {
            let local = local_name(groups, group, name)?;
            let node = groups[group].column(local, false)?;
            *dest = Some(node);
            groups[group].rails.insert(node);
        }
    }
    if let [Some(dd), Some(ss)] = nodes {
        if dd == ss {
            return Err("supply rails must be distinct".into());
        }
        groups[group].rail_returns.entry(dd).or_default().insert(ss);
    }
    Ok(nodes)
}

fn declared_rails(groups: &mut [Island<'_>], map: &Map) -> Result<()> {
    // Meter terminals are local to the measured branch's deck. Protect
    // both without adding waveform columns for measurement-only nodes.
    for rail in &map.power_rails {
        let i = rail.owner(groups.iter().map(|g| g.name))?;
        let group = &mut groups[i];
        let resolve = |name: &str| -> Result<Node> {
            group.node(name)?.ok_or_else(|| {
                format!(
                    "unknown power rail node {name:?} in island {:?}",
                    group.name
                )
                .into()
            })
        };
        let dd = resolve(&rail.node)?;
        let ss = resolve(&rail.reference)?;
        if dd == ss {
            return Err("supply rails must be distinct".into());
        }
        group.rails.extend([dd, ss]);
        group.rail_returns.entry(dd).or_default().insert(ss);
    }
    for pair in &map.declared_rails {
        let pair = pair.each_ref().map(Option::as_ref);
        let mut owner = None;
        for name in pair.iter().flatten() {
            if qualified(groups.iter().map(|g| g.name), name).is_some() {
                owner = Some(mapped_address(groups, name, None)?.0);
                break;
            }
        }
        if let Some(i) = owner {
            rails(groups, i, pair)?;
        } else if groups.len() > 1
            && map.d2a.iter().chain(&map.a2d).any(|port| {
                (0..port.nodes.len()).any(|bit| {
                    pair.iter()
                        .zip(port.electrical.rails_for(bit))
                        .all(|(declared, actual)| {
                            declared.is_none_or(|name| name.eq_ignore_ascii_case(actual))
                        })
                })
            })
        {
            // The effective pins below establish ownership. A same-named
            // signal in an unrelated island must remain available to drive.
            continue;
        } else {
            // Keep validating unused declarations and single-deck maps.
            let mut found = false;
            for i in 0..groups.len() {
                let mut present = true;
                for name in pair.iter().flatten() {
                    present &= groups[i].node(name)?.is_some();
                }
                if groups.len() == 1 || present {
                    rails(groups, i, pair)?;
                    found = true;
                }
            }
            if !found {
                let names = pair
                    .into_iter()
                    .flatten()
                    .map(String::as_str)
                    .collect::<Vec<_>>();
                return Err(format!(
                    "no island contains the declared supply rails {}",
                    names.join(", ")
                )
                .into());
            }
        }
    }
    Ok(())
}

// Register all effective rails first so a pin alias for a supply keeps the
// original voltage column name, including on legacy single-deck recordings.
pub(super) fn pins<'a>(groups: &mut [Island<'_>], map: &'a Map) -> Result<Vec<Pin<'a>>> {
    declared_rails(groups, map)?;
    let mut pins = Vec::new();
    let mut fixed = BTreeMap::new();
    for port in map.d2a.iter().chain(&map.a2d) {
        for (bit, name) in port.nodes.iter().enumerate() {
            let (group, local) = mapped_address(groups, name, port.island())?;
            if let Some(expected) = port.ie_owners.get(bit) {
                if groups[group].name != expected {
                    return Err(format!(
                        "analog node {name:?} resolved to island {:?}, but its IE card was bound to island {expected:?}",
                        groups[group].name
                    )
                    .into());
                }
            }
            let [dd_name, ss_name] = port.electrical.rails_for(bit);
            let high = match port.electrical.supply {
                Some(zams_cli::cosim_config::Supply::Volts(v)) => Some(v),
                _ => None,
            };
            let [dd, ss] = rails(
                groups,
                group,
                [high.is_none().then_some(dd_name), Some(ss_name)],
            )?;
            let ss = ss.unwrap();
            if high.is_some() {
                // Recheck the resolved node before relying on one-ULP trip offsets.
                let model = &port.electrical.ie.model;
                if ss != GROUND
                    && (model.continuous.is_some_and(|c| !c.inclusive)
                        || port.electrical.mixed_thresholds)
                {
                    return Err(format!(
                        "{}[{bit}] vss={ss_name}: comparator equality requires a grounded local return (vss=0)",
                        port.name
                    ).into());
                }
            }
            // Share sources by island, reference and voltage. A fixed low
            // rail can accompany either a live or a fixed high rail.
            let mut rail = |reference, voltage: f64| {
                *fixed
                    .entry((group, reference, voltage.to_bits()))
                    .or_insert_with(|| {
                        let island = &mut groups[group];
                        let node = island.builder.private_node();
                        island
                            .builder
                            .voltage(node, reference, zams_solve::Source::Dc(voltage));
                        island.rails.insert(node);
                        node
                    })
            };
            let dd = high.map_or_else(|| dd.unwrap(), |volts| rail(ss, volts));
            let ss = if port.electrical.fixed_return == 0. {
                ss
            } else {
                rail(ss, port.electrical.fixed_return)
            };
            pins.push(Pin {
                group,
                local,
                port,
                bit,
                dd,
                ss,
            });
        }
    }
    Ok(pins)
}

pub(super) struct Pin<'a> {
    pub group: usize,
    pub local: &'a str,
    pub port: &'a super::Port,
    pub bit: usize,
    pub dd: Node,
    pub ss: Node,
}

// Only rows in solver components get an owner. Ground and cut rail/branch
// rows therefore cannot connect otherwise independent observations.
fn join_observers(components: &mut Vec<Vec<Node>>, guards: &[SsE2l], pairs: &[[Node; 2]]) {
    let mut parent: Vec<_> = (0..components.len()).collect();
    let owners: BTreeMap<_, _> = components
        .iter()
        .enumerate()
        .flat_map(|(i, rows)| rows.iter().map(move |&row| (row, i)))
        .collect();

    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while i != parent[i] {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut join = |rows: &[Node]| {
        let mut ids = rows.iter().filter_map(|row| owners.get(row));
        if let Some(&first) = ids.next() {
            for &other in ids {
                let a = root(&mut parent, first);
                let b = root(&mut parent, other);
                parent[a.max(b)] = a.min(b);
            }
        }
    };
    for guard in guards {
        match guard.threshold {
            Threshold::Ratio { vdd, vss, .. } => join(&[guard.pad, vdd, vss]),
            Threshold::Differential { reference, .. } => join(&[guard.pad, reference]),
            _ => (),
        }
    }
    for pair in pairs {
        join(pair);
    }
    // Preserve the solver's order by smallest row, including after transitive joins.
    let mut merged = BTreeMap::<_, Vec<Node>>::new();
    for (i, rows) in components.drain(..).enumerate() {
        merged.entry(root(&mut parent, i)).or_default().extend(rows);
    }
    components.extend(merged.into_values().map(|mut rows| {
        rows.sort_unstable();
        rows
    }));
}

pub(super) fn report(
    name: &str,
    circuit: &zams_solve::Circuit,
    deck: &LoadedDeck,
    mut probes: Vec<Node>,
    guards: &[SsE2l],
    pairs: &[[Node; 2]],
    out: &mut impl std::io::Write,
) -> Result<()> {
    // VAMS expressions explicitly sample both terminals, even for an empty event body.
    for guard in guards.iter().filter(|g| !g.is_boundary_guard()) {
        probes.push(guard.pad);
        if let Threshold::Differential { reference, .. } = guard.threshold {
            probes.push(reference);
        }
    }
    probes.extend(pairs.iter().flatten());
    let mut report = circuit.island_report(&probes)?;
    join_observers(&mut report.topology.components, guards, pairs);
    let mut names = BTreeMap::new();
    for e in deck.base.elements() {
        for n in &e.nodes {
            if let Some(row) = circuit.node(n) {
                names.entry(row).or_insert_with(|| format!("v({n})"));
            }
        }
        if let Some(row) = circuit.branch(&e.name) {
            names.insert(row, format!("i({})", e.name));
        }
    }
    let label = |row: Node| {
        if row == GROUND {
            return "ground".into();
        }
        match names.get(&row) {
            Some(name) => format!("{}:{name}", row.0),
            None => row.0.to_string(),
        }
    };
    writeln!(
        out,
        "islands[{name}] components={} dc_boundaries={} vetoes={}",
        report.topology.components.len(),
        report.topology.dc_boundaries.len(),
        report.vetoes.len()
    )?;
    for (i, component) in report.topology.components.iter().enumerate() {
        let members = component.iter().copied().map(label).collect::<Vec<_>>();
        writeln!(out, "  component[{i}] {}", members.join(" "))?;
    }
    for cut in report.topology.dc_boundaries {
        writeln!(
            out,
            "  dc_boundary rail={} branch={} voltage={}",
            label(cut.rail),
            label(cut.branch),
            cut.voltage
        )?;
    }
    for veto in report.vetoes {
        writeln!(
            out,
            "  veto branch={} positive={} negative={} reasons={:?}",
            label(veto.branch),
            label(veto.positive),
            label(veto.negative),
            veto.reasons
        )?;
    }
    Ok(())
}
