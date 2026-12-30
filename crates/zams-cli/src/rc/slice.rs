//! Index the fully resolved SPEF once. Node numbers in a deck are stable even
//! when a different set of neighbours is retained for the aligned run.
use super::{find, Network};
use crate::Result;
use std::collections::{BTreeMap, BTreeSet};

pub(crate) struct Extraction {
    network: Network,
    pins: BTreeMap<String, u32>,
    owner: BTreeMap<u32, String>,
    deck_ids: Vec<u32>,
    roots: Vec<u32>,
    ground: Option<u32>,
}

impl Extraction {
    pub fn bind(network: Network, terminals: &BTreeMap<String, String>) -> Result<Self> {
        let map = network
            .wires
            .as_ref()
            .ok_or("missing extraction provenance")?;
        let ground = network.names.get("0").copied();
        let mut pins = BTreeMap::new();
        let mut owner = BTreeMap::new();
        let mut assign = |node: u32, net: &str| -> Result<()> {
            let net = net.to_ascii_lowercase();
            if Some(node) != ground
                && owner
                    .insert(node, net.clone())
                    .is_some_and(|prev| prev != net)
            {
                return Err(format!("conflicting SPEF ownership on {net}").into());
            }
            Ok(())
        };
        // Validate ALL instance pins before discarding anything, including
        // pins on branches that won't occur in the requested paths.
        for pin in &network.pins {
            let key = format!("{}/{}", pin.instance, pin.terminal);
            if terminals.get(&key) != Some(&pin.net) {
                return Err(format!("unmatched SPEF instance pin {key} on {}", pin.net).into());
            }
            pins.insert(key, pin.node);
            assign(pin.node, &pin.net)?;
        }
        for (key, net) in terminals {
            if key.contains('/') {
                continue;
            }
            if let Some(&node) = network.names.get(key) {
                let node = Network::canonical_node(&network.aliases)(node);
                if network.ports.contains(&node) {
                    pins.insert(key.clone(), node);
                    assign(node, net)?;
                }
            }
        }
        let mut pairs = BTreeMap::new();
        for r in &map.records {
            let (a, b) = r.endpoints;
            if r.kind == "C_cc" {
                // Exact mirrors were removed by match_couplings. Records
                // surviving under two owners cannot safely be added together.
                if pairs
                    .insert((a.min(b), a.max(b)), &r.net_name)
                    .is_some_and(|prev| prev != &r.net_name)
                {
                    return Err(format!("inconsistent mirrored Cc at SPEF line {}", r.line).into());
                }
            } else {
                assign(a, &r.net_name)?;
                assign(b, &r.net_name)?;
            }
        }
        let mut roots = network.resistor_roots(&[]);
        for i in 0..roots.len() {
            // find halves the path. Store the representative for read-only lookups.
            roots[i] = find(&mut roots, i as u32);
        }
        for &(a, b, _) in &network.capacitors {
            for id in [a, b] {
                if Some(id) != ground && !owner.contains_key(&id) {
                    return Err(format!("unresolved SPEF coupling terminal {id}").into());
                }
            }
        }
        // Interning follows SPEF order. Number the simulation nodes by name
        // so moving a *D_NET cannot change the deck or solver ordering.
        let mut names: Vec<_> = network.names.iter().collect();
        names.sort_unstable_by_key(|&(name, _)| name);
        let mut deck_ids = vec![0; names.len()];
        for (i, (_, id)) in names.into_iter().enumerate() {
            deck_ids[id as usize] = i as u32;
        }
        Ok(Self {
            network,
            pins,
            owner,
            deck_ids,
            roots,
            ground,
        })
    }

    pub fn inout_port(&self, pin: &str) -> bool {
        // Direction belongs to the original port, even across a SPEF short.
        self.network
            .names
            .get(&pin.to_ascii_lowercase())
            .is_some_and(|id| self.network.inout_ports.contains(id))
    }

    pub fn has_net(&self, net: &str) -> bool {
        self.network
            .defined
            .0
            .contains_key(&net.to_ascii_lowercase())
    }

    pub fn terminal(&self, pin: &str, net: &str) -> Result<String> {
        let id = *self
            .pins
            .get(&pin.to_ascii_lowercase())
            .ok_or_else(|| format!("missing SPEF pin {pin}"))?;
        let net = net.to_ascii_lowercase();
        if self.owner.get(&id) != Some(&net) || !self.has_net(&net) {
            return Err(format!("missing or mismatched SPEF net {net} at {pin}").into());
        }
        Ok(format!("n{}", self.deck_ids[id as usize]))
    }

    pub fn connected(&self, a: &str, b: &str) -> Result<()> {
        let root = |pin: &str| self.roots[self.pins[&pin.to_ascii_lowercase()] as usize];
        if root(a) != root(b) {
            return Err(format!("disconnected SPEF terminals {a} and {b}").into());
        }
        Ok(())
    }

    pub fn neighbours(&self, victims: &BTreeSet<String>) -> BTreeMap<String, BTreeSet<String>> {
        let mut neighbours = BTreeMap::<_, BTreeSet<_>>::new();
        for &(a, b, c) in &self.network.capacitors {
            if c == 0. || Some(a) == self.ground || Some(b) == self.ground {
                continue;
            }
            for (p, n) in [(a, b), (b, a)] {
                let (x, y) = (&self.owner[&p], &self.owner[&n]);
                if victims.contains(x) && !victims.contains(y) {
                    neighbours.entry(y.clone()).or_default().insert(x.clone());
                }
            }
        }
        neighbours
    }

    pub fn spice(&self, nets: &BTreeSet<String>) -> Result<String> {
        let mut slice = Network::default();
        let g = slice.id("0")?;
        let mut nodes: Vec<_> = self
            .owner
            .iter()
            .filter(|(_, net)| nets.contains(*net))
            .map(|(&node, _)| (self.deck_ids[node as usize], node))
            .collect();
        nodes.sort_unstable();
        let mut ids = BTreeMap::new();
        for (number, node) in nodes {
            ids.insert(node, slice.id(&format!("n{number}"))?);
        }
        for &(a, b, r) in &self.network.resistors {
            if let (Some(&p), Some(&n)) = (ids.get(&a), ids.get(&b)) {
                slice.resistors.push((p, n, r));
            }
        }
        for &(a, b, c) in &self.network.capacitors {
            let p = ids.get(&a).copied().unwrap_or(g);
            let n = ids.get(&b).copied().unwrap_or(g);
            if p != n && c > 0. {
                // Either side of a mirrored Cc may have been retained.
                slice.capacitors.push((p.min(n), p.max(n), c));
            }
        }
        for branches in [&mut slice.resistors, &mut slice.capacitors] {
            branches.sort_unstable_by_key(|&(p, n, value)| (p, n, value.to_bits()));
        }
        let mut bytes = Vec::new();
        slice.write_spice(&mut bytes)?;
        Ok(String::from_utf8(bytes)?)
    }
}
