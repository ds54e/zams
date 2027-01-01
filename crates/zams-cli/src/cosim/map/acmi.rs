//! Lower inferred DUT crossings into the same pin lists as explicit maps.
//! A raw wire uses the same Bidir triple, with enable derived from Z.
use super::*;
use crate::cosim::{
    ie_for_scope,
    ports::{self, Crossing},
};
use zams_cli::cosim_config::IeCard;

pub(super) fn instance(j: &mut Json<'_>) -> Result<String> {
    let path = j.string()?;
    port_path(&path)?;
    Ok(path)
}

pub(super) fn qualified_rail<'a>(
    rail: &'a str,
    islands: &BTreeMap<String, String>,
) -> Option<(&'a str, &'a str)> {
    rail.split_once('.')
        .filter(|(prefix, _)| islands.contains_key(*prefix))
}

pub(super) struct Cards<'a> {
    pub modules: &'a BTreeMap<String, behavior::Behavior>,
    pub config: Option<&'a Config>,
    pub decks: &'a BTreeMap<String, DeckBinding>,
    pub scope: &'a str,
    pub defaults: &'a Settings,
    pub rules: &'a BTreeMap<String, Settings>,
    pub domains: &'a Domains,
    pub extended_ie: bool,
}

impl Cards<'_> {
    pub fn base(&self, scope: &str) -> Result<Electrical> {
        let card = self.config.map(|config| ie_for_scope(config, scope));
        self.defaults
            .apply(Self::scoped(card), self.domains, self.extended_ie)
    }

    fn scoped(card: Option<IeCard>) -> Electrical {
        let mut base = Electrical::default();
        if let Some(card) = card {
            base.ie = card.params;
            base.supply = Some(card.vsup);
        }
        base
    }

    pub(super) fn owner_of<'a>(
        &'a self,
        island: Option<&'a str>,
        node: &str,
        islands: &'a BTreeMap<String, String>,
    ) -> Result<Option<&'a str>> {
        if let Some(owner) = island {
            return Ok(Some(owner));
        }
        if self.decks.len() == 1 {
            return Ok(self.decks.keys().next().map(String::as_str));
        }
        if !self.decks.is_empty() && self.decks.values().all(|deck| deck.has_node.is_some()) {
            let names: Vec<&str> = self.decks.keys().map(String::as_str).collect();
            let (index, _) =
                crate::cosim::islands::address(names.iter().copied(), node, None, |i, local| {
                    self.decks[names[i]].has_node.as_ref().unwrap()(local)
                })?;
            return Ok(Some(names[index]));
        }
        let qualified = node.split_once('.').and_then(|(prefix, _)| {
            self.decks
                .get_key_value(prefix)
                .map(|(key, _)| key.as_str())
                .or_else(|| islands.get_key_value(prefix).map(|(key, _)| key.as_str()))
        });
        if qualified.is_some() {
            Ok(qualified)
        } else if self.decks.contains_key("") {
            Ok(Some(""))
        } else if self.decks.is_empty() && islands.len() == 1 {
            Ok(islands.keys().next().map(String::as_str))
        } else {
            Ok(None)
        }
    }

    fn rule(&self, binding: &Binding, name: &str) -> Result<Option<&Settings>> {
        binding
            .rule
            .as_ref()
            .map(|rule| {
                self.rules
                    .get(rule)
                    .ok_or_else(|| format!("unknown rule {rule:?} on {name}").into())
            })
            .transpose()
    }

    fn resolve(
        &self,
        binding: &Binding,
        name: &str,
        nodes: &[String],
        sense: Option<bool>,
        islands: &BTreeMap<String, String>,
    ) -> Result<(Electrical, Vec<String>)> {
        let scope = binding.instance.as_deref().unwrap_or(self.scope);
        let mut owners = Vec::with_capacity(nodes.len());
        let mut first = None;
        for (i, node) in nodes.iter().enumerate() {
            let owner = self.owner_of(binding.island.as_deref(), node, islands)?;
            let card = owner
                .and_then(|owner| self.decks.get(owner))
                .or_else(|| self.decks.get(""))
                .map_or(self.config, |deck| deck.config.as_ref())
                .map(|config| ie_for_scope(config, scope));
            if i == 0 {
                first = Some(card);
            } else if card != first.unwrap() {
                return Err(format!("port {name} spans islands with different IE cards").into());
            }
            if self.decks.len() > 1 {
                owners.push(owner.unwrap_or("").to_owned());
            }
        }
        let rule = self.rule(binding, name)?;
        let mut e = Self::scoped(first.flatten());
        // Select once, so replacing a rule's module cannot leak its defaults.
        if let Some(module) = binding
            .settings
            .module
            .as_ref()
            .or_else(|| rule.and_then(|r| r.module.as_ref()))
            .or(self.defaults.module.as_ref())
        {
            self.modules
                .get(module)
                .ok_or_else(|| format!("unknown connectmodule {module:?} on {name}"))?
                .bind(&mut e, sense)
                .map_err(|err| format!("connectmodule {module:?} on {name}: {err}"))?;
            e.module = Some(module.clone());
        }
        Ok((e, owners))
    }

    pub(super) fn settings(
        &self,
        binding: &Binding,
        name: &str,
        mut e: Electrical,
    ) -> Result<Electrical> {
        e = self.defaults.apply(e, self.domains, self.extended_ie)?;
        if let Some(rule) = self.rule(binding, name)? {
            e = rule.apply(e, self.domains, self.extended_ie)?;
        }
        binding.settings.apply(e, self.domains, self.extended_ie)
    }

    // Real ports borrow IE resistance through resolve() but never need a supply.
    pub fn resolve_logic(
        &self,
        port: &Port,
        sense: bool,
        islands: &BTreeMap<String, String>,
    ) -> Result<(Electrical, Vec<String>)> {
        let (base, owners) =
            self.resolve(&port.binding, &port.name, &port.nodes, Some(sense), islands)?;
        let mut e = self.settings(&port.binding, &port.name, base.clone())?;
        if (e.supply == Some(Supply::Auto) || self.extended_ie && e.supply.is_none())
            && e.mapped != [true; 2]
            && !self.domains.is_empty()
        {
            // Select once per owning deck. Preserve the LSB-first pin order
            // even if a bus visits a deck more than once.
            let mut by_owner = BTreeMap::new();
            let mut bits = Vec::new();
            for (bit, node) in port.nodes.iter().enumerate() {
                let owner = match owners.get(bit) {
                    Some(name) => Some(name.as_str()),
                    None => self.owner_of(port.island(), node, islands)?,
                };
                if let std::collections::btree_map::Entry::Vacant(entry) = by_owner.entry(owner) {
                    let selected =
                        match self.auto_domain(&port.name, port.instance(), &e, owner, islands)? {
                            Some((name, domain)) => {
                                let mut selected = base.clone();
                                selected.domain = Some(name.clone());
                                domain.apply(&mut selected)?;
                                self.settings(&port.binding, &port.name, selected)?
                            }
                            None => e.clone(),
                        };
                    entry.insert(selected);
                }
                bits.push(owner);
            }
            e = by_owner[&bits[0]].clone();
            if by_owner.len() > 1 {
                if by_owner.values().any(|other| {
                    other.ie != e.ie || other.supply != e.supply || other.mode != e.mode
                }) {
                    return Err(format!(
                        "port {} spans domains with different IE defaults",
                        port.name
                    )
                    .into());
                }
                e.bit_rails = bits
                    .iter()
                    .map(|owner| by_owner[owner].rails.clone())
                    .collect();
                e.bit_domains = bits
                    .iter()
                    .map(|owner| by_owner[owner].domain.clone())
                    .collect();
            }
        }
        if !matches!(e.mode, Mode::Logic | Mode::Auto) {
            return Err(format!(
                "COSIM-MODE: logic port {} conflicts with {:?}",
                port.name, e.mode
            )
            .into());
        }
        if e.differential
            .reference
            .as_deref()
            .is_some_and(|node| node.trim().is_empty())
        {
            return Err(format!("empty ref_node on {}", port.name).into());
        }
        Ok((e, owners))
    }

    /// Unscoped domains must match the pin's explicit rails, even when only
    /// one domain is declared.
    pub(super) fn auto_domain(
        &self,
        port_name: &str,
        instance: Option<&str>,
        e: &Electrical,
        island: Option<&str>,
        islands: &BTreeMap<String, String>,
    ) -> Result<Option<(&String, &Domain)>> {
        let scope = instance.unwrap_or(self.scope);
        // Use the pin's local namespace for *both* declared and mapped rails.
        // A dotted rail may be a real hierarchical node, even if its first
        // component is also the name of another island.
        let names: Vec<_> = self.decks.keys().map(String::as_str).collect();
        let context = names.iter().position(|&name| Some(name) == island);
        let probed = context.is_some() && self.decks.values().all(|d| d.has_node.is_some());
        let identity = |rail: &str| -> Result<Option<(String, String)>> {
            // Numeric supplies have no node to probe. Compare their voltage
            // separately before inheriting any domain settings.
            let (owner, local) = if rail.is_empty() {
                (island.unwrap_or(""), rail)
            } else if probed {
                let probe =
                    |i: usize, local: &str| self.decks[names[i]].has_node.as_ref().unwrap()(local);
                let (i, local) =
                    crate::cosim::islands::address(names.iter().copied(), rail, context, probe)?;
                if Some(i) != context || !probe(i, local)? {
                    return Ok(None);
                }
                (names[i], local)
            } else if let Some((prefix, local)) = qualified_rail(rail, islands) {
                if island.is_some_and(|owner| owner != prefix) {
                    return Ok(None);
                }
                (prefix, local)
            } else {
                (island.unwrap_or(""), rail)
            };
            let node = if local.eq_ignore_ascii_case("gnd") {
                "0".into()
            } else {
                local.to_ascii_lowercase()
            };
            Ok(Some((owner.to_owned(), node)))
        };

        // Prefer whole instance paths, then short names and the owning
        // island. An explicit rail replaces that half of a scoped pair.
        let parents = std::iter::successors(Some(scope), |s| s.rsplit_once('.').map(|(p, _)| p));
        let keys = parents
            .chain(scope.rsplit('.'))
            .chain(island.filter(|s| !s.is_empty()));
        for (name, domain) in keys.filter_map(|key| self.domains.get_key_value(key)) {
            let pair = &domain.rails;
            if (e.mapped[0] || domain.volts.is_some() || identity(&pair[0])?.is_some())
                && (e.mapped[1] || identity(&pair[1])?.is_some())
            {
                return Ok(Some((name, domain)));
            }
        }

        // Unscoped fallback needs a unique compatible physical pair. BTreeMap
        // order chooses a stable spelling among aliases of the same rails.
        let mapped = [identity(&e.rails[0])?, identity(&e.rails[1])?];
        let mut candidate = None;
        let mut all_remote = true;
        let error = |problem: &str| {
            format!(
                "{problem} vsup=auto for port {} (instance {scope}): select a domain from {:?} or specify vdd and vss",
                port_name, self.domains.keys().collect::<Vec<_>>()
            )
        };
        for (name, domain) in self.domains {
            let pair = &domain.rails;
            let rails = [identity(&pair[0])?, identity(&pair[1])?];
            if rails[0].is_none()
                && qualified_rail(&pair[0], islands).is_some_and(|(owner, _)| Some(owner) != island)
            {
                continue;
            }
            all_remote = false;
            if (0..2).any(|i| rails[i].is_none() || (e.mapped[i] && rails[i] != mapped[i]))
                || (e.mapped[0]
                    && e.rails[0].is_empty()
                    && e.supply != domain.volts.map(Supply::Volts))
            {
                continue;
            }
            let mut params = Electrical::default();
            domain.apply(&mut params)?;
            let key = (rails, params.supply, params.ie, params.mode);
            if let Some((_, first)) = &candidate {
                if first != &key {
                    return Err(error("ambiguous").into());
                }
            } else {
                candidate = Some(((name, domain), key));
            }
        }
        // Keep a powered pin's own defaults only if every declaration
        // belongs to another island. A local conflict still needs a choice.
        if all_remote && e.mapped[0] && mapped[0].is_some() {
            return Ok(None);
        }
        candidate
            .map(|(pair, _)| Some(pair))
            .ok_or_else(|| error("no compatible domain for").into())
    }
}

// Only discover names and shapes here. The normal ACMI pass still validates
// the selected top, widths, directions, wire pads and Norton declarations.
fn top_ports(words: &[&str], top: &str) -> Result<Option<BTreeMap<String, usize>>> {
    let Some(declarations) = ports::top_port_list(words, top)? else {
        return Ok(None);
    };
    let error = || {
        format!(
            "COSIM-AUTO-CONNECT: expected simple top ports with literal zero-based ranges on {top}"
        )
    };
    let mut ports = BTreeMap::new();
    let mut packed = 0;
    let mut rest = declarations;
    while !rest.is_empty() {
        let comma = ports::boundary(rest, &[","]);
        let declaration = &rest[..comma];
        rest = rest.get(comma + 1..).unwrap_or_default();
        let declaration = &declaration[..ports::boundary(declaration, &["="])];
        let range = |n: &str| -> Result<usize> {
            n.parse::<usize>()
                .ok()
                .filter(|&n| n < 65536)
                .map(|n| n + 1)
                .ok_or_else(|| error().into())
        };
        let (prefix, name, unpacked) = match declaration {
            [prefix @ .., name, "[", "0", ":", n, "]"] => (prefix, *name, range(n)?),
            [prefix @ .., name] => (prefix, *name, 0),
            _ => return Err(error().into()),
        };
        identifier(name)?;
        if !prefix.is_empty() {
            let kind;
            (kind, packed) = match prefix {
                [kind @ .., "[", n, ":", "0", "]"] => (kind, range(n)?),
                _ => (prefix, 0),
            };
            if kind
                .iter()
                .any(|w| matches!(*w, "[" | "]" | "(" | ")" | "=" | "." | "`"))
            {
                return Err(error().into());
            }
        }
        if ports
            .insert(name.to_owned(), packed.max(unpacked))
            .is_some()
        {
            return Err(format!("COSIM-AUTO-CONNECT: ambiguous port {top}.{name}").into());
        }
    }
    Ok(Some(ports))
}

pub(super) fn discover(
    flags: &crate::cosim::Flags,
    includes: &[std::path::PathBuf],
    map: &super::Map,
) -> Result<BTreeMap<String, usize>> {
    let top = flags.get("--top").ok_or("auto_connect requires --top")?;
    let Some(controller) = &map.controller else {
        return ports::inspect_project(flags, includes, map, |words| {
            top_ports(words, top)?.ok_or_else(|| {
                format!("COSIM-AUTO-CONNECT: missing top {top} in --sv or -f").into()
            })
        });
    };
    let ports = top_ports(&ports::tokens(&controller.interface()?), top)?
        .ok_or_else(|| format!("missing top {top}"))?;
    // Celox emits [width-1:0] regardless of the SV bounds. Apply the same
    // literal range checks to the original SV top for multi-bit ports.
    if controller.backend == crate::cosim::BackendId::Celox
        && (flags.contains_key("--sv") || flags.contains_key("-f"))
        && ports.values().any(|&width| width > 1)
    {
        let inputs = ports::read_sources(
            &crate::cosim::HdlProject::read(flags, includes)?.paths(crate::cosim::Language::Sv),
        )?;
        let words: Vec<_> = inputs.iter().flat_map(|src| ports::tokens(src)).collect();
        let selected = top_ports(&words, top)?;
        if selected.is_none() && crate::cosim::stim::veryl_top(flags, top)? {
            return Ok(ports);
        }
        for (name, &width) in &ports {
            if width > 1 && selected.as_ref().and_then(|p| p.get(name)) != Some(&width) {
                return Err(format!(
                    "COSIM-AUTO-CONNECT: expected a literal zero-based range on {top}.{name}"
                )
                .into());
            }
        }
    }
    Ok(ports)
}

pub(super) struct Pin {
    pub name: String,
    split: Option<[String; 2]>,
    nodes: Vec<String>,
    array: bool,
    binding: Binding,
    resistance: Option<f64>,
    logic_only: BTreeSet<String>,
    options: PadOptions,
}

impl Pin {
    pub(super) fn settings(&self) -> &Settings {
        &self.binding.settings
    }

    pub fn synthesized(array: bool, name: String, nodes: Vec<String>) -> Self {
        Self {
            name,
            nodes,
            array,
            split: None,
            binding: Binding::default(),
            resistance: None,
            logic_only: BTreeSet::new(),
            options: PadOptions::default(),
        }
    }

    pub fn parse(j: &mut Json<'_>) -> Result<Self> {
        let (mut name, mut nodes, mut resistance) = (None, None, None);
        let mut logic_only = BTreeSet::new();
        let (mut out, mut oe, mut input) = (None, None, None);
        let mut array = false;
        let mut options = PadOptions::default();
        let mut binding = Binding::default();
        j.object(|key, j| {
            match key {
                "out" => out = Some(j.string()?),
                "oe" => oe = Some(j.string()?),
                "in" => input = Some(j.string()?),
                "port" => name = Some(j.string()?),
                "node" | "nodes" if nodes.is_some() => {
                    return Err("choose one of node or nodes".into())
                }
                "node" => nodes = Some(vec![j.string()?]),
                "nodes" => {
                    array = true;
                    nodes = Some(j.array(Json::string)?);
                }
                "r_ohm" => resistance = Some(j.resistance()?),
                _ if options.field(key, j)? => (),
                _ => {
                    if !matches!(
                        key,
                        "instance"
                            | "island"
                            | "rule"
                            | "domain"
                            | "mode"
                            | "norton_net"
                            | "r_on"
                            | "r_off"
                    ) {
                        // A later vdd or vss must not hide a logic-only field
                        // when the DUT declaration turns out to be Norton.
                        logic_only.insert(key.to_owned());
                    }
                    let start = j.rest();
                    binding.field(key, j)?;
                    // JSON conversion and ps scaling can both round a nonzero
                    // value to zero, even a negative delay to an allowed -0.
                    if matches!(start.as_bytes().first(), Some(b'-' | b'0'..=b'9')) {
                        let raw = start[..start.len() - j.rest().len()].trim_end();
                        let scale = if key.ends_with("_ps") { crate::PS } else { 1. };
                        if raw.parse::<f64>()? * scale == 0.
                            && raw
                                .bytes()
                                .take_while(|b| !matches!(b, b'e' | b'E'))
                                .any(|b| matches!(b, b'1'..=b'9'))
                        {
                            return Err(format!("ACMI {key} underflows to zero").into());
                        }
                    }
                }
            }
            Ok(())
        })?;
        let (name, split) = match (name, out, oe, input) {
            (Some(name), None, None, None) => (name, None),
            (None, Some(out), Some(oe), Some(input))
                if !array && out != oe && out != input && oe != input =>
            {
                identifier(&oe)?;
                identifier(&input)?;
                (out, Some([oe, input]))
            }
            _ => return Err(INOUT.into()),
        };
        if split.is_some() {
            identifier(&name)?;
        } else {
            port_path(&name)?;
        }
        let nodes = nodes
            .filter(|v| !v.is_empty() && v.iter().all(|s| !s.trim().is_empty()))
            .ok_or("ACMI requires node or nonempty nodes")?;
        Ok(Self {
            split,
            name,
            nodes,
            array,
            binding,
            resistance,
            logic_only,
            options,
        })
    }

    pub fn ports(&self) -> impl Iterator<Item = (&str, usize)> {
        // As in udn_shapes, distinguish a scalar from an array of length one.
        let size = if self.array { self.nodes.len() } else { 0 };
        std::iter::once((self.name.as_str(), size))
            .chain(self.split.iter().flatten().map(|p| (p.as_str(), 0)))
    }

    pub fn insert(
        self,
        inferred: &BTreeMap<String, Crossing>,
        pads: &mut Vec<Split>,
        cards: &Cards<'_>,
        map: &mut Map,
        udn: &mut Vec<(RealDrive, RealSense)>,
    ) -> Result<()> {
        let Self {
            split,
            name,
            nodes,
            array,
            binding,
            resistance,
            logic_only,
            options,
        } = self;
        let kind = *inferred
            .get(&name)
            .ok_or_else(|| format!("missing ACMI port {name}"))?;
        map.source.push_str(&format!("\0{name}={kind:?}"));
        if resistance.is_some() && kind != Crossing::R2E {
            return Err(format!("r_ohm requires a real output on {name}").into());
        }
        if let Some([oe, input]) = split {
            if kind != Crossing::L2E
                || inferred.get(&oe) != Some(&Crossing::L2E)
                || inferred.get(&input) != Some(&Crossing::E2L)
            {
                return Err(
                    format!("Bidir requires logic outputs {name}, {oe} and input {input}").into(),
                );
            }
            pads.push(Split {
                out: name,
                oe,
                input,
                node: nodes[0].clone(),
                model: options.model,
                binding,
            });
            return Ok(());
        }
        if kind == Crossing::Bidir {
            if array || nodes.len() != 1 || options.enable_policy {
                return Err(INOUT.into());
            }
            pads.push(Split::wire(name, nodes[0].clone(), binding, options.model)?);
            return Ok(());
        }
        if options.specified {
            return Err(format!("pad options require a bidirectional port on {name}").into());
        }
        if matches!(kind, Crossing::L2E | Crossing::E2L) {
            let ports = if kind == Crossing::L2E {
                &mut map.d2a
            } else {
                &mut map.a2d
            };
            ports.push(Port {
                name,
                nodes,
                binding,
                electrical: Electrical::default(),
                differential: None,
                ie_owners: Vec::new(),
            });
            return Ok(());
        }
        if let Some(key) = logic_only
            .iter()
            .find(|key| kind != Crossing::N2E || !matches!(key.as_str(), "vdd" | "vss"))
        {
            return Err(format!("logic field {key} on {kind:?} port {name}").into());
        }
        if kind != Crossing::N2E && nodes.len() != 1 {
            return Err(format!("real port {name} requires one node").into());
        }
        let mut binding = binding;
        binding.scope_pin(cards.scope, &name);
        // Only a voltage driver without r_ohm consumes the IE model. norton_net
        // array elements have independent Norton stamps, so differing cards
        // on their owning decks cannot make the array ambiguous.
        let node = nodes[0].clone();
        if let Some(module) = cards
            .rule(&binding, &name)?
            .and_then(|rule| rule.module.as_ref())
            .or(cards.defaults.module.as_ref())
        {
            return Err(format!(
                "connectmodule {module:?} on {name}: direction or discipline mismatch"
            )
            .into());
        }
        let (mut base, owners) = if kind == Crossing::R2E && resistance.is_none() {
            cards.resolve(&binding, &name, &nodes, None, &map.islands)?
        } else {
            (Electrical::default(), vec![])
        };
        // A unique domain with extended settings also supplies defaults for inferred real pins.
        // There is no rail lookup for real inputs or Norton arrays.
        if cards.extended_ie
            && cards.domains.len() == 1
            && cards.defaults.domain.is_none()
            && cards
                .rule(&binding, &name)?
                .is_none_or(|r| r.domain.is_none())
            && binding.settings.domain.is_none()
        {
            let (key, domain) = cards.domains.first_key_value().unwrap();
            base.domain = Some(key.clone());
            domain.apply(&mut base)?;
        }
        let resolved = cards.settings(&binding, &name, base)?;
        let actual = if kind == Crossing::N2E {
            Mode::Norton
        } else {
            Mode::Real
        };
        if resolved.mode != Mode::Auto && resolved.mode != actual {
            return Err(format!(
                "COSIM-MODE: {kind:?} port {name} conflicts with {:?}",
                resolved.mode
            )
            .into());
        }
        if kind == Crossing::E2R {
            if let Some(key) = binding.settings.params.driver_setting() {
                return Err(format!("a2d_real port {name}: {key} requires a driver").into());
            }
            map.a2d_real.push(
                SenseFields {
                    port: Some(name),
                    instance: binding.instance,
                    ..Default::default()
                }
                .finish(node, binding.island)?,
            );
            return Ok(());
        }
        let ie_owner = owners.into_iter().next();
        let source = if kind == Crossing::R2E {
            Source::Voltage {
                port: name.clone(),
                resistance: resistance.unwrap_or(resolved.ie.model.rhi),
            }
        } else {
            Source::Norton {
                g_port: format!("{name}__g"),
                j_port: format!("{name}__j"),
            }
        };
        let drive = RealDrive {
            settings: binding.settings,
            island: binding.island,
            node,
            return_node: None,
            source,
            dc: None,
            transition: 0.,
            ie_owner,
            instance: binding.instance,
        };
        if kind == Crossing::R2E {
            map.d2a_real.push(drive);
        } else {
            if nodes.len() > 256 {
                return Err("COSIM-UDN-PORT: nodes requires 1..256 elements".into());
            }
            let fields = SenseFields {
                port: Some(name),
                nodes: array.then_some(nodes),
                ..Default::default()
            };
            udn.extend(pair_nodes(drive, fields)?);
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        cosim::{islands, Flags},
        Scratch,
    };
    use std::{fs, path::Path};

    #[test]
    fn sv_top_paths_select_cards_and_islands_without_aliasing_siblings() -> Result<()> {
        let dir = Scratch::new()?;
        let sv = dir.0.join("dut.sv");
        fs::write(
            &sv,
            "module top; block a(), b(); endmodule
            module block; load u(pin, drive); endmodule
            module load(input pin, input real drive); endmodule",
        )?;
        let flags = Flags::from([
            ("--top".into(), "top".into()),
            ("--sv".into(), sv.to_string_lossy().into_owned()),
        ]);
        let config =
            r#"{"ie_cards":{"top.a":{"rhi":10},"top.b.u":{"rhi":20},"custom":{"rhi":30}}}"#;
        let src = r#"{"schema_version":3,"structure":{
            "islands":{"x":"first.sp","y":"second.sp"},"ports":{
            "acmi":[{"port":"b.u.pin","island":"y","node":"p"},
                    {"port":"a.u.drive","island":"x","node":"q"},
                    {"port":"b.u.drive","island":"y","node":"q","instance":"custom"}],
            "d2a":[{"port":"a.u.pin","island":"x","node":"p"}]}}}"#;
        let map = Map::elaborate(src, &dir.0, Some(config), &flags, &[])?;
        for (index, island, rhi, r) in [(0, "x", 10., 10.), (1, "y", 20., 30.)] {
            let pin = &map.d2a[index];
            assert_eq!(pin.island(), Some(island));
            assert_eq!(pin.electrical.ie.model.rhi, rhi);
            let drive = &map.d2a_real[index];
            assert_eq!(drive.island.as_deref(), Some(island));
            assert!(matches!(drive.source, Source::Voltage { resistance, .. } if resistance == r));
        }
        for bad in ["a..pin", "a.u.pin[0]", "a.u.pin;", "b.u.pin"] {
            let invalid = src.replace("a.u.pin", bad);
            assert!(
                Map::elaborate(&invalid, &dir.0, Some(config), &flags, &[]).is_err(),
                "{bad}"
            );
        }
        Ok(())
    }

    #[test]
    fn acmi_card_lattice_and_auto_domain_are_fieldwise() -> Result<()> {
        let config = r#"{"ie_cards":{
            "top.A":{"vsup":"auto","trise_ps":0,"rlo":70},
            "*":{"vsup":1.8,"rhi":120,"rlo":90,"tr_ps":8,"tx_ps":1}}}"#;
        let src = r#"{"schema_version":3,"structure":{
            "instance":"top.A",
            "domains":{"top.A":{"vdd":"core","vss":"ret"},"io":{"vdd":"dd","vss":"0"}},
            "rules":{"fast":{"rhi":80,"tfall_ps":4}},"settings":{
            "rhi":100},"ports":{
            "d2a":[{"port":"a","node":"a","rule":"fast","rhi":60},
                   {"port":"b","node":"b","instance":"top.A.child"}],
            "io":[{"out":"o","oe":"en","in":"i","node":"pad","domain":"io","rule":"fast"}]
        }}}"#;
        let map = Map::elaborate(src, Path::new("."), Some(config), &Flags::new(), &[])?;
        let a = &map.d2a[0].electrical;
        assert_eq!(a.supply, Some(Supply::Auto));
        assert_eq!(a.rails, ["core", "ret"]);
        assert_eq!((a.ie.model.rhi, a.ie.model.rlo), (60., 70.));
        assert_eq!(
            (a.ie.rise, a.ie.fall, a.ie.tx),
            (0., 4. * crate::PS, crate::PS)
        );
        let b = &map.d2a[1].electrical;
        assert_eq!(b.supply, Some(Supply::Auto));
        assert_eq!(b.rails, ["core", "ret"]);
        assert_eq!((b.ie.model.rhi, b.ie.model.rlo), (100., 70.));
        assert_eq!((b.ie.rise, b.ie.fall), (0., 8. * crate::PS));
        for p in [&map.d2a[2], &map.d2a[3], &map.a2d[0]] {
            assert_eq!(p.electrical.rails, ["dd", "0"]);
            assert_eq!(p.electrical.ie.model.rhi, 80.);
        }
        Ok(())
    }

    #[test]
    fn acmi_fixed_supply_floats_and_auto_uses_live_nodes() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("rails.sp");
        fs::write(
            &path,
            "rails\nVret ret 0 0.2\nVdd dd ret 1.1\nRpad pad 0 100\n.tran 1p 8p\n.end",
        )?;
        let deck = crate::deck::load_cosim_deck(&path, &Flags::new())?;
        let config = r#"{"ie_cards":{"*":{"vsup":1.8},"chip":{"vsup":"auto"}}}"#;
        let src = r#"{"schema_version":3,"structure":{"settings":{"vss":"ret"},"ports":{"io":[{"out":"o","oe":"en","in":"i","node":"pad"}],
            "a2d":[{"port":"a","node":"pad","instance":"chip","vdd":"dd"}]}}}"#;
        let map = Map::elaborate(src, &dir.0, Some(config), &Flags::new(), &[])?;
        let mut groups = [islands::Island::new("", &deck, &map, 0)?];
        let pins = islands::pins(&mut groups, &map)?;
        assert_eq!(pins[0].dd, pins[1].dd);
        assert_eq!(pins[0].dd, pins[3].dd);
        assert_ne!(pins[0].dd, pins[2].dd);
        let [group] = groups;
        let c = group.builder.build()?;
        let x = c.dc(0., &Default::default())?;
        for (pin, span) in pins.iter().zip([1.8, 1.8, 1.1, 1.8]) {
            let v = |node| zams_solve::voltage(&x, node);
            assert!((v(pin.dd) - v(pin.ss) - span).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn auto_binds_live_floating_domains_per_instance_and_split_pad() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("domains.sp");
        fs::write(&path, "domains\nVret ret 0 0.2\nVcore vc ret 0.9\nVio vi 0 1.8\nRpad pad 0 100\n.tran 1p 8p\n.end")?;
        let deck = crate::deck::load_cosim_deck(&path, &Flags::new())?;
        let config = r#"{"ie_cards":{"*":{"vsup":"auto"}}}"#;
        let src = r#"{"schema_version":3,"structure":{
            "instance":"top.core.logic",
            "domains":{"io":{"vdd":"vi","vss":"0"},"top.core":{"vdd":"vc","vss":"ret"}},"ports":{
            "d2a":[{"port":"drive","node":"pad"}],
            "a2d":[{"port":"sample","node":"pad","instance":"top.core"}],
            "io":[{"out":"o","oe":"en","in":"i","node":"pad","instance":"top.io.u"}]
        }}}"#;
        let map = Map::elaborate(src, &dir.0, Some(config), &Flags::new(), &[])?;
        let mut groups = [islands::Island::new("", &deck, &map, 0)?];
        let pins = islands::pins(&mut groups, &map)?;
        let [group] = groups;
        let x = group.builder.build()?.dc(0., &Default::default())?;
        assert_eq!(pins.len(), 5);
        for pin in pins {
            let (dd, ss) = match pin.port.name.as_str() {
                "drive" | "sample" => (1.1, 0.2),
                "o" | "en" | "i" => (1.8, 0.),
                name => panic!("unexpected port {name}"),
            };
            assert!((zams_solve::voltage(&x, pin.dd) - dd).abs() < 1e-12);
            assert!((zams_solve::voltage(&x, pin.ss) - ss).abs() < 1e-12);
        }
        Ok(())
    }

    #[test]
    fn auto_fills_only_unmapped_rails_after_rule_and_pin_overrides() -> Result<()> {
        let config = r#"{"ie_cards":{"*":{"vsup":"auto"},"fixed":{"vsup":1.2}}}"#;
        let src = r#"{"schema_version":3,"structure":{
            "domains":{"top":{"vdd":"vt","vss":"gt"},
                       "top.io":{"vdd":"vi","vss":"gi"},
                       "top.io.pad":{"vdd":"vp","vss":"gp"}},
            "instance":"top.io.pad.u",
            "rules":{"force":{"domain":"top","vss":"g"},"custom":{"vdd":"vdd"}},"ports":{
            "a2d":[{"port":"a","node":"a","vss":"0"},
                   {"port":"b","node":"b","instance":"top.io.pad2","rule":"custom"},
                   {"port":"c","node":"c","rule":"force","vdd":"vx"},
                   {"port":"d","node":"d","instance":"other","vdd":"vi"},
                   {"port":"e","node":"e","instance":"other","vdd":"vdd","vss":"0"},
                   {"port":"f","node":"f","instance":"fixed"}]
        }}}"#;
        let map = Map::elaborate(src, Path::new("."), Some(config), &Flags::new(), &[])?;
        let rails = map
            .a2d
            .iter()
            .map(|p| p.electrical.rails.each_ref().map(String::as_str));
        assert_eq!(
            rails.collect::<Vec<_>>(),
            [
                ["vp", "0"],
                ["vdd", "gi"],
                ["vx", "g"],
                ["vi", "gi"],
                ["vdd", "0"],
                ["vdd", "0"]
            ]
        );
        assert_eq!(map.a2d[5].electrical.supply, Some(Supply::Volts(1.2)));
        Ok(())
    }

    #[test]
    fn auto_uses_named_islands_and_qualified_rails_without_loading_decks() -> Result<()> {
        let src = r#"{"schema_version":3,"structure":{
            "islands":{"a":"a.sp","b":"b.sp"},
            "domains":{"a":{"vdd":"a.dd","vss":"0"},"io":{"vdd":"b.dd","vss":"b.ss"}},"ports":{
            "d2a":[{"port":"d","node":"n","island":"a"}],
            "a2d":[{"port":"s","nodes":["b.n0","b.n1"]},
                   {"port":"t","node":"n","island":"b","vdd_node":"dd"}]
        }}}"#;
        let map = Map::elaborate(src, Path::new("."), Some("{}"), &Flags::new(), &[])?;
        assert_eq!(map.d2a[0].electrical.rails, ["a.dd", "0"]);
        assert_eq!(map.a2d[0].electrical.rails, ["b.dd", "b.ss"]);
        assert_eq!(map.a2d[1].electrical.rails, ["dd", "b.ss"]);
        let legacy = Map::parse(src)?;
        assert_eq!(legacy.a2d[0].electrical.rails, ["vdd", "0"]);
        Ok(())
    }

    #[test]
    fn auto_rejects_distinct_supplies_sharing_ground_aliases() {
        let src = r#"{"schema_version":3,"structure":{
            "domains":{"a":{"vdd":"v1","vss":"0"},"b":{"vdd":"v2","vss":"gnd"}},"settings":{
            "vss":"0"},"ports":{
            "a2d":[{"port":"sense","node":"n"}]
        }}}"#;
        let config = r#"{"ie_cards":{"*":{"vsup":"auto"}}}"#;
        let err = Map::elaborate(src, Path::new("."), Some(config), &Flags::new(), &[])
            .err()
            .expect("both supplies match vss=0")
            .to_string();
        assert!(err.contains("ambiguous vsup=auto for port sense"), "{err}");
    }

    #[test]
    fn auto_compares_local_rail_aliases_and_preserves_spelling() -> Result<()> {
        let src = r#"{"schema_version":3,"structure":{
            "islands":{"die":"one.sp","DIE":"two.sp"},
            "domains":{"a":{"vdd":"die.DD","vss":"GND"},"b":{"vdd":"dd","vss":"die.0"},
                       "c":{"vdd":"DIE.dd","vss":"DIE.ret"}},"ports":{
            "a2d":[{"port":"sense","node":"die.n","vdd":"Dd"}]
        }}}"#;
        let map = Map::elaborate(src, Path::new("."), Some("{}"), &Flags::new(), &[])?;
        assert_eq!(map.a2d[0].electrical.rails, ["Dd", "GND"]);
        Ok(())
    }

    #[test]
    fn issue_2118_unscoped_domain_cannot_override_a_different_local_rail() -> Result<()> {
        let src = r#"{"schema_version":3,"structure":{
            "islands":{"die":"die.sp"},
            "domains":{"weak":{"vdd":"die.core","r_on":5000}},
            "ports":{"d2a":[{"port":"p","node":"die.n","vdd":"io"}]}}}"#;
        let elaborate = |s| Map::elaborate(s, Path::new("."), Some("{}"), &Flags::new(), &[]);
        let err = elaborate(src).err().expect("conflicting local supplies");
        assert!(err
            .to_string()
            .contains("no compatible domain for vsup=auto for port p"));
        let explicit = src.replace(r#""vdd":"io""#, r#""vdd":"io","vss":"0""#);
        let map = elaborate(&explicit)?;
        assert_eq!(map.d2a[0].electrical.ie.model.rhi, 50.);
        Ok(())
    }

    #[test]
    fn issue_2118_auto_distinguishes_numeric_and_named_supplies() -> Result<()> {
        let src = r#"{"schema_version":3,"structure":{
            "domains":{"core":{"vdd":"vdd"},"io":{"vdd":3.3}},
            "ports":{"d2a":[{"port":"p","node":"n"}]}}}"#;
        let elaborate = |s| {
            Map::elaborate_with(s, Path::new("."), None, None, &Flags::new(), &[], |_, _| {
                let deck = DeckBinding {
                    config: None,
                    projects: vec![],
                    has_node: Some(Box::new(|n| Ok(matches!(n, "n" | "vdd" | "0")))),
                };
                Ok(BTreeMap::from([(String::new(), deck)]))
            })
        };
        let err = elaborate(src).err().expect("two distinct supplies");
        assert!(err.to_string().contains("ambiguous vsup=auto for port p"));
        let named = src.replace(r#""node":"n""#, r#""node":"n","vdd":"vdd""#);
        assert_eq!(
            elaborate(&named)?.d2a[0].electrical.domain.as_deref(),
            Some("core")
        );
        let numeric = src.replace(r#""node":"n""#, r#""node":"n","domain":"io""#);
        assert_eq!(
            elaborate(&numeric)?.d2a[0].electrical.supply,
            Some(Supply::Volts(3.3))
        );
        Ok(())
    }

    #[test]
    fn issue_2118_remote_domains_leave_a_powered_island_alone() -> Result<()> {
        let src = r#"{"schema_version":3,"structure":{
            "islands":{"die":"die.sp","pad":"pad.sp"},
            "domains":{"core":{"vdd":"die.core","r_on":5000},"io":{"vdd":"die.io","r_on":1000}},
            "ports":{"d2a":[{"port":"p","node":"pad.n","vdd":"dd"}]}}}"#;
        let elaborate = |s: &str| Map::elaborate(s, Path::new("."), Some("{}"), &Flags::new(), &[]);
        let map = elaborate(src)?;
        let pin = &map.d2a[0].electrical;
        assert_eq!(pin.rails, ["dd", "0"]);
        assert_eq!(pin.ie.model.rhi, 50.);
        assert!(pin.domain.is_none());
        for invalid in [
            src.replace(r#","vdd":"dd""#, ""),
            src.replace("die.io", "pad.io"),
        ] {
            let err = elaborate(&invalid)
                .err()
                .expect("missing or conflicting local supply");
            assert!(err
                .to_string()
                .contains("no compatible domain for vsup=auto for port p"));
        }
        Ok(())
    }

    #[test]
    fn issue_2118_numeric_pin_rejects_driver_defaults_from_a_different_voltage() -> Result<()> {
        let src = r#"{"schema_version":3,"structure":{
            "domains":{"weak":{"vdd":1.0,"r_on":5000}},
            "ports":{"d2a":[{"port":"p","node":"n","vdd":3.3}]}}}"#;
        let map = Map::elaborate(src, Path::new("."), Some("{}"), &Flags::new(), &[])?;
        let pin = &map.d2a[0].electrical;
        assert_eq!(pin.supply, Some(Supply::Volts(3.3)));
        assert_eq!(pin.ie.model.rhi, 50.);
        assert!(pin.domain.is_none());

        // Fixed logic pins skip inference. Call the shared fallback directly
        // too, since an electrical pad can still need a return node.
        let domains = BTreeMap::from([(
            "weak".into(),
            Domain {
                rails: [String::new(), "0".into()],
                volts: Some(1.),
                params: Parameters::default(),
            },
        )]);
        let cards = Cards {
            domains: &domains,
            scope: "dut",
            config: None,
            decks: &BTreeMap::new(),
            modules: &BTreeMap::new(),
            defaults: &Settings::default(),
            rules: &BTreeMap::new(),
            extended_ie: true,
        };
        let select = |e| cards.auto_domain("p", None, e, None, &map.islands);
        let err = select(pin).err().expect("different numeric supplies");
        assert!(err.to_string().contains("no compatible domain"));
        let mut matching = pin.clone();
        matching.set_vdd("", Some(1.));
        assert_eq!(select(&matching)?.unwrap().0, "weak");
        Ok(())
    }

    #[test]
    fn auto_accepts_domain_aliases_but_rejects_incompatible_rails() -> Result<()> {
        let elaborate = |src| Map::elaborate(src, Path::new("."), Some("{}"), &Flags::new(), &[]);
        let src = r#"{"schema_version":3,"structure":{
            "domains":{"a":{"vdd":"dd","vss":"g"},"b":{"vdd":"dd","vss":"g"}},"ports":{
            "a2d":[{"port":"s","node":"n"}]
        }}}"#;
        let map = elaborate(src)?;
        assert_eq!(map.a2d[0].electrical.rails, ["dd", "g"]);

        let err = elaborate(
            r#"{"schema_version":3,"structure":{
            "domains":{"a":{"vdd":"da","vss":"ga"},"b":{"vdd":"db","vss":"gb"}},"settings":{
            "vdd":"unmatched"},"ports":{
            "a2d":[{"port":"sense","node":"n"}]
        }}}"#,
        )
        .err()
        .expect("neither return can be inferred")
        .to_string();
        assert!(
            err.contains("no compatible domain") && err.contains("sense"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn acmi_rejects_unresolvable_and_incompatible_ports() -> Result<()> {
        let dir = Scratch::new()?;
        let sv = dir.0.join("dut.sv");
        fs::write(&sv,"module dut(inout wire pad, input real a, output logic [1:0] bus, input logic en); endmodule")?;
        let flags = Flags::from([
            ("--top".into(), "dut".into()),
            ("--sv".into(), sv.to_string_lossy().into_owned()),
        ]);
        for pin in [
            r#""port":"pad","nodes":["p","q"]"#,
            r#""port":"missing","node":"p""#,
            r#""port":"a","nodes":["a","b"]"#,
            r#""port":"bus","node":"p""#,
            r#""port":"en","node":"p","r_ohm":20"#,
            r#""out":"en","oe":"bus","in":"a","node":"p""#,
        ] {
            let src =
                format!(r#"{{"schema_version":3,"structure":{{"ports":{{"acmi":[{{{pin}}}]}}}}}}"#);
            assert!(
                Map::elaborate(&src, &dir.0, None, &flags, &[]).is_err(),
                "{pin}"
            );
        }
        Ok(())
    }

    #[test]
    fn distinct_sv_names_can_bind_one_case_insensitive_spice_pad() -> Result<()> {
        let dir = Scratch::new()?;
        let path = dir.0.join("shared.sp");
        fs::write(
            &path,
            "pad\nVdd VDD 0 1\nRpull VDD Pad 1k\n.tran 1p 4p\n.end",
        )?;
        let deck = crate::deck::load_cosim_deck(&path, &Flags::new())?;
        let map = Map::parse(
            r#"{"schema_version":3,"structure":{"ports":{"io":[
            {"out":"D","oe":"EN","in":"Q","node":"pad"},
            {"out":"d","oe":"en","in":"q","node":"PAD"}]}}}"#,
        )?;
        let mut groups = [islands::Island::new("", &deck, &map, 0)?];
        let pins = islands::pins(&mut groups, &map)?;
        assert!(pins
            .iter()
            .map(|p| p.port.name.as_str())
            .eq(["D", "EN", "d", "en", "Q", "q"]));
        let node = groups[0].observe("Pad")?;
        for pin in pins {
            assert_eq!(groups[0].observe(pin.local)?, node);
        }
        Ok(())
    }
}
