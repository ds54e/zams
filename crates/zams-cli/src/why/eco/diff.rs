//! Match on physical terminals, before the importer's short and pin aliases.
//! Solver names come from the actual stamped branches, never from display names.
use super::{LoadedDeck, Network, Result};
use crate::{
    cards::lowercase,
    rc::{ParasiticProvenance, PortTies, WireMap},
};
use std::{
    borrow::Cow,
    collections::{BTreeMap, BTreeSet, VecDeque},
    sync::Arc,
};
use zams_solve::{Circuit, CircuitBuilder, NameArena, GROUND};

pub(super) struct Layout<'a> {
    pub rc: &'a Network,
    pub map: &'a WireMap,
    pub records: Vec<&'a ParasiticProvenance>,
    pub nets: BTreeSet<String>,
    arena: Arc<NameArena>,
    names: Vec<Option<&'a str>>,
    shorted: Vec<bool>,
}

impl<'a> Layout<'a> {
    pub fn new(rc: &'a Network) -> Result<Self> {
        let map = rc.wires.as_ref().ok_or("missing SPEF wire provenance")?;
        let arena = rc.arena();
        let mut names = vec![None; arena.len()];
        let mut shorted = vec![false; arena.len()];
        let mut nets = BTreeSet::new();
        // Reduced DSPF ties are explicit branches. Keep their bound names
        // even for ports that have no finite branch of their own.
        if !map.dspf_shorts.is_empty() {
            let bound = rc.circuit_names();
            for p in &map.dspf_shorts {
                nets.insert(p.net_name.to_ascii_lowercase());
                for id in [p.endpoints.0, p.endpoints.1] {
                    names[id as usize] = Some(bound[id as usize]);
                }
            }
        }
        let mut resistors = rc.resistances();
        let mut capacitors = rc.capacitances();
        for p in &map.records {
            nets.insert(p.net_name.to_ascii_lowercase());
            let resistor = p.kind == "R";
            // The import keeps provenance for zero-ohm shorts and branches
            // folded onto them even though there is no corresponding RC stamp.
            if resistor && p.nominal_value == 0. {
                shorted[p.source_nodes.0 as usize] = true;
                shorted[p.source_nodes.1 as usize] = true;
                continue;
            }
            let (i, j) = p.endpoints;
            if i == j && p.source_nodes.0 != p.source_nodes.1 {
                continue;
            }
            let branch = if resistor {
                resistors.next()
            } else {
                capacitors.next()
            };
            let (a, b, _) = branch
                .filter(|s| s.2 == p.nominal_value)
                .ok_or("SPEF stamp and provenance disagree")?;
            names[i as usize] = Some(a);
            names[j as usize] = Some(b);
        }
        if resistors.next().is_some() || capacitors.next().is_some() {
            return Err("untracked SPEF branches".into());
        }
        Ok(Self {
            rc,
            map,
            records: map.dspf_shorts.iter().chain(&map.records).collect(),
            nets,
            arena,
            names,
            shorted,
        })
    }

    fn key(&self, index: usize) -> (Cow<'_, str>, &str, &str, &str) {
        let p = self.records[index];
        // Mirror deduplication retains whichever D_NET appears first.
        let owner = if p.kind == "C_cc" {
            Cow::Borrowed("")
        } else {
            lowercase(&p.net_name)
        };
        let (i, j) = p.source_nodes;
        let (a, b) = (self.arena.name(i), self.arena.name(j));
        (owner, p.kind, a.min(b), a.max(b))
    }

    fn stamp(
        &self,
        builder: &mut CircuitBuilder,
        ties: &mut PortTies,
        active: impl Iterator<Item = (usize, f64)> + Clone,
    ) {
        // Keep lumped pin aliases, but reopen both physical terminals of
        // a jumper so it can also be edited into a finite resistance.
        let id = |raw: u32, bound: u32| if self.shorted[raw as usize] { raw } else { bound } as usize;
        let branches = active.map(|(i, value)| {
            let p = self.records[i];
            (
                id(p.source_nodes.0, p.endpoints.0),
                id(p.source_nodes.1, p.endpoints.1),
                p.kind == "R",
                value,
            )
        });
        // Follow Network::stamp's node allocation and per-family ordering.
        let mut used = vec![false; self.names.len()];
        for (i, j, _, _) in branches.clone() {
            used[i] = true;
            used[j] = true;
        }
        let nodes: Vec<_> = used
            .into_iter()
            .enumerate()
            .map(|(i, used)| {
                if used {
                    builder.node(self.names[i].unwrap_or_else(|| self.arena.name(i as u32)))
                } else {
                    GROUND
                }
            })
            .collect();
        for r in [true, false] {
            for (i, j, resistor, value) in branches.clone().filter(|b| b.2 == r) {
                let (p, n) = (nodes[i], nodes[j]);
                if resistor && value == 0. {
                    ties.stamp(builder, p, n);
                } else if resistor {
                    builder.resistor(p, n, value);
                } else if value != 0. {
                    builder.capacitor(p, n, value);
                }
            }
        }
    }
}

pub(super) struct Change<'a> {
    pub net: String,
    pub kind: &'static str,
    pub segment: &'a str,
    pub old: Option<usize>,
    pub new: Option<usize>,
}

impl Change<'_> {
    pub fn key(&self) -> (&str, &str, &str) {
        (&self.net, self.segment, self.kind)
    }

    fn phase(&self) -> u8 {
        // Connect new taps before loading them. Unload old taps before
        // disconnecting them, including the opposite plate of a coupling.
        match (self.kind, self.old, self.new) {
            ("R", None, _) => 0,
            ("R", _, None) => 2,
            _ => 1,
        }
    }
}

// A set of new wires can be numbered from the leaf towards the driver.
// Grow such routes from connected terminals, then use the reverse order
// for removal. A floating intermediate island would make a DC solve singular.
fn order_route(
    wires: &mut [Change],
    layout: &Layout,
    other: &Layout,
    host: &LoadedDeck,
    adding: bool,
) -> Result<()> {
    if wires.len() < 2 {
        return Ok(());
    }
    let terminals = host.terminal_names()?;
    let ends = |edit: &Change| {
        let index = if adding { edit.new } else { edit.old };
        layout.records[index.unwrap()].source_nodes
    };
    let mut neighbors = BTreeMap::<_, Vec<_>>::new();
    for (a, b) in wires.iter().map(ends) {
        neighbors.entry(a).or_default().push(b);
        neighbors.entry(b).or_default().push(a);
    }
    let mut distance = BTreeMap::new();
    let mut queue = VecDeque::new();
    for &id in neighbors.keys() {
        let raw = layout.arena.name(id);
        let name = layout.names[id as usize].unwrap_or(raw);
        if name == "0"
            || terminals.contains_key(name)
            || other
                .arena
                .get(raw)
                .is_some_and(|&i| other.names[i as usize].is_some())
        {
            distance.insert(id, 0usize);
            queue.push_back(id);
        }
    }
    while let Some(i) = queue.pop_front() {
        let next = distance[&i] + 1;
        for &j in &neighbors[&i] {
            distance.entry(j).or_insert_with(|| {
                queue.push_back(j);
                next
            });
        }
    }
    wires.sort_by_key(|edit| {
        let (i, j) = ends(edit);
        let depth = distance
            .get(&i)
            .min(distance.get(&j))
            .copied()
            .unwrap_or_default();
        if adding {
            depth
        } else {
            usize::MAX - depth
        }
    });
    Ok(())
}

pub(super) fn changes<'a>(
    old: &Layout<'a>,
    new: &Layout<'a>,
    host: &LoadedDeck,
) -> Result<Vec<Change<'a>>> {
    // Match stable IDs first, so an inserted parallel branch cannot steal
    // an existing ID. Section indices can change when a file is re-exported.
    let mut unmatched = BTreeMap::<_, Vec<usize>>::new();
    for i in 0..old.records.len() {
        unmatched.entry(old.key(i)).or_default().push(i);
    }
    let mut paired = vec![None; new.records.len()];
    for by_id in [true, false] {
        for (j, p) in new.records.iter().enumerate() {
            if paired[j].is_some() {
                continue;
            }
            let Some(ids) = unmatched.get_mut(&new.key(j)) else {
                continue;
            };
            let at = ids.iter().position(|&i| {
                let q = old.records[i];
                if by_id {
                    q.segment_id == p.segment_id
                } else {
                    q.nominal_value == p.nominal_value
                }
            });
            if let Some(at) = at {
                paired[j] = Some(ids.remove(at));
            }
        }
    }
    let mut edits = Vec::new();
    for (j, previous) in paired.into_iter().enumerate() {
        let p = new.records[j];
        if previous.is_some_and(|i| old.records[i].nominal_value == p.nominal_value) {
            continue;
        }
        edits.push(Change {
            net: p.net_name.to_ascii_lowercase(),
            kind: p.kind,
            segment: &p.segment_id,
            old: previous,
            new: Some(j),
        });
    }
    for i in unmatched.into_values().flatten() {
        let p = old.records[i];
        edits.push(Change {
            net: p.net_name.to_ascii_lowercase(),
            kind: p.kind,
            segment: &p.segment_id,
            old: Some(i),
            new: None,
        });
    }
    edits.sort_by(|x, y| (x.phase(), x.key()).cmp(&(y.phase(), y.key())));
    let added = edits.partition_point(|e| e.phase() == 0);
    let removed = edits.partition_point(|e| e.phase() < 2);
    order_route(&mut edits[..added], new, old, host, true)?;
    order_route(&mut edits[removed..], old, new, host, false)?;
    Ok(edits)
}

// Build a fresh intermediate circuit from the already pin-bound host. Keep
// old slots for replacements so untouched parallel elements never reorder.
pub(super) fn replay(
    deck: &mut LoadedDeck,
    old: &Layout,
    new: &Layout,
    prefix: &[Change],
) -> Result<Circuit> {
    let rc = deck.parasitics.take();
    let mut builder = deck.builder_from(&deck.base)?;
    deck.parasitics = rc;
    let mut values: Vec<_> = old.records.iter().map(|p| Some(p.nominal_value)).collect();
    let mut added = Vec::new();
    for edit in prefix {
        if let Some(i) = edit.old {
            values[i] = edit.new.map(|j| new.records[j].nominal_value);
        } else if let Some(j) = edit.new {
            added.push((j, new.records[j].nominal_value));
        }
    }
    // A replacement strap can close a loop until the old tie is removed.
    // Track both sets of active ties together, afresh for each replay step.
    let mut ties = PortTies::default();
    old.stamp(
        &mut builder,
        &mut ties,
        values
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(i, v)| Some((i, v?))),
    );
    if !added.is_empty() {
        new.stamp(&mut builder, &mut ties, added.iter().copied());
    }
    deck.finish_circuit(builder)
}
