//! Lower inferred DUT crossings into the same pin lists as explicit maps.
//! A raw wire uses the same Bidir triple, with enable derived from Z.
use super::*;
use crate::cosim::{ie_for_scope, ports::Crossing};
use zams_cli::cosim_config::IeCard;

pub(super) fn instance(j: &mut Json<'_>) -> Result<String> {
    let path = j.string()?;
    port_path(&path)?;
    Ok(path)
}

pub(super) struct Cards<'a> {
    pub config: Option<&'a Config>,
    pub decks: &'a BTreeMap<String, DeckBinding>,
    pub scope: &'a str,
    pub defaults: &'a Settings,
    pub rules: &'a BTreeMap<String, Settings>,
    pub domains: &'a Domains,
}

impl Cards<'_> {
    pub fn base(&self, scope: &str) -> Result<Electrical> {
        self.apply_defaults(self.config.map(|config| ie_for_scope(config, scope)))
    }

    fn apply_defaults(&self, card: Option<IeCard>) -> Result<Electrical> {
        let mut base = Electrical::default();
        if let Some(card) = card {
            base.ie = card.params;
            base.supply = Some(card.vsup);
        }
        self.defaults.apply(base, self.domains)
    }

    fn owner_of<'a>(
        &'a self,
        island: Option<&'a str>,
        node: &str,
        islands: &'a BTreeMap<String, String>,
    ) -> Result<Option<&'a str>> {
        if let Some(owner) = island {
            return Ok(Some(owner));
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
        } else {
            Ok(None)
        }
    }

    fn resolve(
        &self,
        binding: &Binding,
        name: &str,
        nodes: &[String],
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
        let mut e = self.apply_defaults(first.flatten())?;
        if let Some(rule) = &binding.rule {
            e = self
                .rules
                .get(rule)
                .ok_or_else(|| format!("unknown rule {rule:?} on {name}"))?
                .apply(e, self.domains)?;
        }
        Ok((binding.settings.apply(e, self.domains)?, owners))
    }

    // Real ports borrow IE resistance through resolve() but never need a supply.
    pub fn resolve_logic(
        &self,
        port: &Port,
        islands: &BTreeMap<String, String>,
    ) -> Result<(Electrical, Vec<String>)> {
        let (mut e, owners) = self.resolve(&port.binding, &port.name, &port.nodes, islands)?;
        if e.supply == Some(Supply::Auto) && e.mapped != [true; 2] && !self.domains.is_empty() {
            let pair = self.auto_domain(port, &e, islands)?;
            for (i, rail) in pair.iter().enumerate() {
                if !e.mapped[i] {
                    e.rails[i].clone_from(rail);
                }
            }
        }
        Ok((e, owners))
    }

    fn auto_domain(
        &self,
        port: &Port,
        e: &Electrical,
        islands: &BTreeMap<String, String>,
    ) -> Result<&[String; 2]> {
        // Preserve single-domain maps, including a partial rail override.
        if self.domains.len() == 1 {
            return Ok(self.domains.first_key_value().unwrap().1);
        }
        let scope = port.binding.instance.as_deref().unwrap_or(self.scope);
        // Prefer full paths, then short names, nearest first in each group.
        // Walk whole components only, so top.io never matches top.io2.
        let parents = std::iter::successors(Some(scope), |s| s.rsplit_once('.').map(|(p, _)| p));
        if let Some(pair) = parents
            .chain(scope.rsplit('.'))
            .find_map(|key| self.domains.get(key))
        {
            return Ok(pair);
        }

        // A vector has one electrical model. Only use a node owner as its
        // island when every bit resolves to the same deck (including "").
        let node_owner =
            |node: &str| -> Result<Option<&str>> { self.owner_of(port.island(), node, islands) };
        let island = if let Some(owner) = port.island() {
            Some(owner)
        } else if let Some(first) = port.nodes.first() {
            if let Some(owner) = node_owner(first)? {
                let mut same = true;
                for node in &port.nodes[1..] {
                    if node_owner(node)? != Some(owner) {
                        same = false;
                        break;
                    }
                }
                same.then_some(owner)
            } else {
                None
            }
        } else {
            None
        };
        if let Some(pair) = island
            .filter(|name| !name.is_empty())
            .and_then(|name| self.domains.get(name))
        {
            return Ok(pair);
        }

        // Island identifiers are case sensitive. Only the analog name follows
        // probe_node's case and ground rules. Preserve the original map spelling.
        let qualifier = |node: &str| {
            let (prefix, _) = node.split_once('.')?;
            islands.get_key_value(prefix).map(|(key, _)| key.as_str())
        };
        let identity = |rail: &String, use_island: bool| {
            let owner = if rail == "0" || rail.eq_ignore_ascii_case("gnd") {
                None
            } else if use_island && island.is_some_and(|c| !c.is_empty()) && !rail.contains('.') {
                island
            } else if !self.decks.is_empty() {
                self.owner_of(None, rail, islands).ok().flatten()
            } else {
                qualifier(rail)
            };
            let local = owner
                .filter(|name| !name.is_empty())
                .and_then(|name| rail.strip_prefix(name)?.strip_prefix('.'))
                .unwrap_or(rail.as_str());
            let node = if local.eq_ignore_ascii_case("gnd") {
                "0".into()
            } else {
                local.to_ascii_lowercase()
            };
            (owner.or(island), node)
        };
        let mapped = e.rails.each_ref().map(|rail| identity(rail, true));
        let mut candidates = self.domains.values().filter_map(|pair| {
            let rails = pair.each_ref().map(|rail| identity(rail, false));
            rails
                .iter()
                .enumerate()
                .all(|(i, rail)| {
                    island.is_none_or(|owner| rail.0 == Some(owner))
                        && (!e.mapped[i] || *rail == mapped[i])
                })
                .then_some((pair, rails))
        });
        let problem = match candidates.next() {
            Some((pair, rails)) if candidates.all(|(_, other)| other == rails) => return Ok(pair),
            Some(_) => "ambiguous",
            None => "no compatible domain for",
        };
        Err(format!(
            "{problem} vsup=auto for port {} (instance {scope}): select a domain from {:?} or specify vdd and vss",
            port.name, self.domains.keys().collect::<Vec<_>>()
        ).into())
    }
}

pub(super) struct Pin {
    pub name: String,
    split: Option<[String; 2]>,
    nodes: Vec<String>,
    array: bool,
    binding: Binding,
    resistance: Option<f64>,
    logic_only: Option<String>,
}

impl Pin {
    pub fn parse(j: &mut Json<'_>) -> Result<Self> {
        let (mut name, mut nodes, mut resistance, mut logic_only) = (None, None, None, None);
        let (mut out, mut oe, mut input) = (None, None, None);
        let mut array = false;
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
                _ => {
                    if !matches!(key, "instance" | "island" | "rule") {
                        logic_only = Some(key.to_owned());
                    }
                    binding.field(key, j)?;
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
        })
    }

    pub fn ports(&self) -> impl Iterator<Item = (&str, usize)> {
        std::iter::once((self.name.as_str(), self.nodes.len()))
            .chain(self.split.iter().flatten().map(|p| (p.as_str(), 1)))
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
                model: IoModel::default(),
                binding,
            });
            return Ok(());
        }
        if kind == Crossing::Bidir {
            if array || nodes.len() != 1 {
                return Err(INOUT.into());
            }
            pads.push(Split::wire(
                name,
                nodes[0].clone(),
                binding,
                IoModel::default(),
            )?);
            return Ok(());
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
        if let Some(key) = logic_only {
            return Err(format!("logic field {key} on {kind:?} port {name}").into());
        }
        if kind != Crossing::EE2E && nodes.len() != 1 {
            return Err(format!("real port {name} requires one node").into());
        }
        let mut binding = binding;
        binding.scope_pin(cards.scope, &name);
        let (resolved, owners) = cards.resolve(&binding, &name, &nodes, &map.islands)?;
        let ie = resolved.ie;
        let ie_owner = (kind == Crossing::R2E && resistance.is_none())
            .then(|| owners.into_iter().next())
            .flatten();
        let node = nodes[0].clone();
        let island = binding.island;
        if kind == Crossing::E2R {
            map.a2d_real.push(
                SenseFields {
                    port: Some(name),
                    ..Default::default()
                }
                .finish(node, island)?,
            );
            return Ok(());
        }
        let source = if kind == Crossing::R2E {
            Source::Voltage {
                port: name.clone(),
                resistance: resistance.unwrap_or(ie.model.rhi),
            }
        } else {
            Source::Norton {
                g_port: format!("{name}__g"),
                j_port: format!("{name}__j"),
            }
        };
        let drive = RealDrive {
            island,
            node,
            return_node: None,
            source,
            dc: None,
            transition: 0.,
            ie_owner,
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
        let src = r#"{
            "islands":{"x":"first.sp","y":"second.sp"},
            "acmi":[{"port":"b.u.pin","island":"y","node":"p"},
                    {"port":"a.u.drive","island":"x","node":"q"},
                    {"port":"b.u.drive","island":"y","node":"q","instance":"custom"}],
            "d2a":[{"port":"a.u.pin","island":"x","node":"p"}]}"#;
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
        let src = r#"{
            "instance":"top.A",
            "domains":{"top.A":{"vdd":"core","vss":"ret"},"io":{"vdd":"dd","vss":"0"}},
            "rhi":100,
            "rules":{"fast":{"rhi":80,"tfall_ps":4}},
            "d2a":[{"port":"a","node":"a","rule":"fast","rhi":60},
                   {"port":"b","node":"b","instance":"top.A.child"}],
            "io":[{"out":"o","oe":"en","in":"i","node":"pad","domain":"io","rule":"fast"}]
        }"#;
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
        let src = r#"{"vss":"ret","io":[{"out":"o","oe":"en","in":"i","node":"pad"}],
            "a2d":[{"port":"a","node":"pad","instance":"chip","vdd":"dd"}]}"#;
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
        let src = r#"{
            "instance":"top.core.logic",
            "domains":{"io":{"vdd":"vi","vss":"0"},"top.core":{"vdd":"vc","vss":"ret"}},
            "d2a":[{"port":"drive","node":"pad"}],
            "a2d":[{"port":"sample","node":"pad","instance":"top.core"}],
            "io":[{"out":"o","oe":"en","in":"i","node":"pad","instance":"top.io.u"}]
        }"#;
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
        let src = r#"{
            "domains":{"top":{"vdd":"vt","vss":"gt"},
                       "top.io":{"vdd":"vi","vss":"gi"},
                       "top.io.pad":{"vdd":"vp","vss":"gp"}},
            "instance":"top.io.pad.u",
            "rules":{"force":{"domain":"top","vss":"g"},"custom":{"vdd":"vdd"}},
            "a2d":[{"port":"a","node":"a","vss":"0"},
                   {"port":"b","node":"b","instance":"top.io.pad2","rule":"custom"},
                   {"port":"c","node":"c","rule":"force","vdd":"vx"},
                   {"port":"d","node":"d","instance":"other","vdd":"vi"},
                   {"port":"e","node":"e","instance":"other","vdd":"vdd","vss":"0"},
                   {"port":"f","node":"f","instance":"fixed"}]
        }"#;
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
        let src = r#"{
            "islands":{"a":"a.sp","b":"b.sp"},
            "domains":{"a":{"vdd":"a.dd","vss":"0"},"io":{"vdd":"b.dd","vss":"b.ss"}},
            "d2a":[{"port":"d","node":"n","island":"a"}],
            "a2d":[{"port":"s","nodes":["b.n0","b.n1"]},
                   {"port":"t","node":"n","island":"b","vdd_node":"dd"}]
        }"#;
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
        let src = r#"{
            "domains":{"a":{"vdd":"v1","vss":"0"},"b":{"vdd":"v2","vss":"gnd"}},
            "vss":"0",
            "a2d":[{"port":"sense","node":"n"}]
        }"#;
        let config = r#"{"ie_cards":{"*":{"vsup":"auto"}}}"#;
        let err = Map::elaborate(src, Path::new("."), Some(config), &Flags::new(), &[])
            .err()
            .expect("both supplies match vss=0")
            .to_string();
        assert!(err.contains("ambiguous vsup=auto for port sense"), "{err}");
    }

    #[test]
    fn auto_compares_local_rail_aliases_and_preserves_spelling() -> Result<()> {
        let src = r#"{
            "islands":{"die":"one.sp","DIE":"two.sp"},
            "domains":{"a":{"vdd":"die.DD","vss":"GND"},"b":{"vdd":"dd","vss":"die.0"},
                       "c":{"vdd":"DIE.dd","vss":"DIE.ret"}},
            "a2d":[{"port":"sense","node":"die.n","vdd":"Dd"}]
        }"#;
        let map = Map::elaborate(src, Path::new("."), Some("{}"), &Flags::new(), &[])?;
        assert_eq!(map.a2d[0].electrical.rails, ["Dd", "GND"]);
        Ok(())
    }

    #[test]
    fn auto_accepts_domain_aliases_but_rejects_incompatible_rails() -> Result<()> {
        let elaborate = |src| Map::elaborate(src, Path::new("."), Some("{}"), &Flags::new(), &[]);
        let src = r#"{
            "domains":{"a":{"vdd":"dd","vss":"g"},"b":{"vdd":"dd","vss":"g"}},
            "a2d":[{"port":"s","node":"n"}]
        }"#;
        let map = elaborate(src)?;
        assert_eq!(map.a2d[0].electrical.rails, ["dd", "g"]);

        let err = elaborate(
            r#"{
            "domains":{"a":{"vdd":"da","vss":"ga"},"b":{"vdd":"db","vss":"gb"}},
            "vdd":"unmatched",
            "a2d":[{"port":"sense","node":"n"}]
        }"#,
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
            let src = format!(r#"{{"acmi":[{{{pin}}}]}}"#);
            assert!(
                Map::elaborate(&src, &dir.0, None, &flags, &[]).is_err(),
                "{pin}"
            );
        }
        Ok(())
    }
}
