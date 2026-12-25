//! Channel-connected components for scheduling OSDI evaluation. All indices
//! refer to the existing assembled circuit. No numerical storage moves.
use super::{Circuit, Components, Node, GROUND};
use crate::circuit::{osdi::ArenaRecipe, Bsim};
use crate::{
    error, fingerprint::Digest, CapEdge, CccPartition, CccPlan, CccStats, PartitionId, Result,
};
use std::{collections::BTreeMap, ops::Range};
use zams_osdi::abi;

#[path = "ccc/activity.rs"]
pub mod activity;
#[path = "ccc/multirate.rs"]
pub(crate) mod multirate;
#[path = "ccc/vx_driver.rs"]
pub mod vx_driver;
#[path = "ccc/vx_islands.rs"]
pub(crate) mod vx_islands;

enum Pins {
    Mos([Node; 6]),
    Unsupported(Box<[Node]>),
}

fn external(pin: u32) -> Node {
    if pin == abi::GROUND {
        GROUND
    } else {
        Node(pin as usize)
    }
}

fn dgsb(native:&[u32],indices:[usize;4])->[Node;4] {
    indices.map(|index|external(native[index]))
}

impl ArenaRecipe {
    // In this layout the four distinct external terminals must own exactly
    // the boundary rows. A grounded, collapsed or privately owned contact
    // cannot be substituted for an external pin by the reduced solver.
    pub(crate) fn schur5_pins(&self, rows: &[usize], local: &[usize]) -> bool {
        // Match the selectors used by the Berkeley adapter's SKY130
        // specialization. Instance selectors override the model defaults.
        let selector = |key: &str, default: f64| {
            self.instance
                .iter()
                .rev()
                .find(|(k, _)| k.eq_ignore_ascii_case(key))
                .map(|(_, v)| *v)
                .or_else(|| {
                    self.inputs
                        .numeric
                        .iter()
                        .rev()
                        .find(|(k, _)| k.eq_ignore_ascii_case(key))
                        .map(|(_, bits)| f64::from_bits(*bits))
                })
                .unwrap_or(default)
        };
        self.model.eq_ignore_ascii_case("bsim4_ecl")
            && rows.len() == 9
            && selector("rbodymod", 0.) == 1.
            && selector("rgatemod", 0.) == 0.
            && selector("igcmod", 0.) == 0.
            && selector("igbmod", 0.) == 0.
            && selector("rdsmod", 0.) == 0.
            && selector("capmod", 2.) == 2.
            && selector("mobmod", 0.) == 0.
            && selector("diomod", 1.) == 1.
            && selector("permod", 1.) == 1.
            && local.len() == 9
            && self.terminals.len() == 4
            && self
                .terminals
                .iter()
                .zip(rows)
                .all(|(&pin, &row)| pin != abi::GROUND && pin as usize == row)
            && local[..4].iter().all(|&r| (5..9).contains(&r))
            && local[4..].iter().all(|&r| r < 5)
    }

    fn ccc_pins(&self) -> Pins {
        let name = self.model.to_ascii_lowercase();
        let recognized = Bsim::from_card(&name, &[]).is_some()
            || matches!(
                name.as_str(),
                "mos4"
                    | "psp103va"
                    | "psp103tva"
                    | "pspnqs103va"
                    | "bsimbulk"
                    | "bsimcmg_va"
                    | "bsimimg"
                    | "asmhemt"
                    | "mvsg_cmc"
                    | "hisimhv_va"
                    | "hisimhv_n4_va"
                    | "bsimsoi_va"
            );
        if let Some(roles) = self.library.mos_roles(&self.model).ok().filter(|roles| {
            recognized && roles.dgsb.iter().all(|&index| index < self.terminals.len())
        }) {
            let [d, g, s, b] = dgsb(&self.terminals, roles.dgsb);
            let port = |index: Option<usize>| {
                index.and_then(|i| self.terminals.get(i)).copied().map_or(GROUND, external)
            };
            return Pins::Mos([d, g, s, b, port(roles.thermal), port(roles.substrate)]);
        }
        Pins::Unsupported(self.terminals.iter().copied().map(external).collect())
    }
}

impl Circuit {
    /// Build a deterministic, topology-only worklist for the current OSDI
    /// arenas. This query never enables skipping or changes evaluation order.
    pub fn ccc_plan(&self) -> Result<CccPlan> {
        let mut cut = vec![false; self.core.init.len()];
        for supply in self.dc_boundaries(&[], |_| {})? {
            cut[supply.rail.0] = true;
        }
        let pins: Vec<_> = self
            .core
            .recipes
            .iter()
            .map(|(r, _)| r.ccc_pins())
            .collect();
        let channels = Channels::connect(&cut, &pins, 0..pins.len());
        channels.pack(&pins, &self.core.capacitors)
    }
}

struct Channels {
    sets: Components,
    first: Vec<Option<usize>>,
}

impl Channels {
    fn connect(cut: &[bool], pins: &[Pins], arenas: impl Iterator<Item = usize>) -> Self {
        let mut sets = Components::new(pins.len());
        let mut first = vec![None; cut.len()];
        for i in arenas {
            if let Pins::Mos([d, _, s, ..]) = pins[i] {
                for node in [d, s] {
                    if node != GROUND && !cut[node.0] {
                        if let Some(previous) = first[node.0] {
                            sets.join(previous, i);
                        } else {
                            first[node.0] = Some(i);
                        }
                    }
                }
            }
        }
        Self { sets, first }
    }

    fn groups(&mut self, count: u32) -> (Vec<Vec<u32>>, Vec<usize>) {
        // Walking original ordinals sorts both the members and the groups
        // (by first member), independent of representative and union order.
        let mut groups = Vec::<Vec<u32>>::new();
        let mut by_root = vec![None; count as usize];
        let mut owner = Vec::with_capacity(count as usize);
        for i in 0..count {
            let root = self.sets.root(i as usize);
            let group = *by_root[root].get_or_insert_with(|| {
                groups.push(Vec::new());
                groups.len() - 1
            });
            groups[group].push(i);
            owner.push(group);
        }
        (groups, owner)
    }

    fn pack(mut self, pins: &[Pins], capacitors: &[(Node, Node, f64)]) -> Result<CccPlan> {
        let count = u32::try_from(pins.len()).map_err(|_| error("CCC arena count overflow"))?;
        let (groups, owner) = self.groups(count);
        let mut partitions = Vec::with_capacity(groups.len());
        let mut order = Vec::with_capacity(pins.len());
        let mut inverse = vec![0; pins.len()];
        let mut boundary = Vec::new();
        let mut unsupported_devices = 0;
        let mut digest = Digest::new();
        digest.word(groups.len() as u64);
        let mut rows = Vec::new();
        for (index, members) in groups.into_iter().enumerate() {
            let id = PartitionId::new(index)?;
            let start = order.len();
            rows.clear();
            let mut eligible = false;
            digest.word(members.len() as u64);
            for arena in members {
                let i = arena as usize;
                inverse[i] = order.len() as u32; // bounded by count
                order.push(arena);
                digest.word(arena.into());
                let terminals: &[Node] = match &pins[i] {
                    Pins::Mos(nodes) => {
                        let [d, _, s, ..] = *nodes;
                        let channel = |n: Node| n != GROUND && self.first[n.0].is_some();
                        let mask = u64::from(channel(d)) | (u64::from(channel(s)) << 1);
                        eligible |= mask != 0;
                        // Reserve zero for unsupported devices. Include which
                        // channel pins were cut even if membership is unchanged.
                        digest.word(1 + mask);
                        // Keep existing four- and five-pin fingerprints.
                        if nodes[5] != GROUND {
                            nodes
                        } else if nodes[4] != GROUND {
                            &nodes[..5]
                        } else {
                            &nodes[..4]
                        }
                    }
                    Pins::Unsupported(nodes) => {
                        unsupported_devices += 1;
                        digest.word(0);
                        nodes
                    }
                };
                digest.nodes(terminals);
                rows.extend(terminals.iter().copied().filter(|&n| n != GROUND));
            }
            rows.sort_unstable();
            rows.dedup();
            let offset = boundary.len();
            boundary.extend_from_slice(&rows);
            partitions.push(CccPartition {
                id,
                devices: start..order.len(),
                boundary: offset..boundary.len(),
                eligible,
            });
        }

        let driver = |n: Node| {
            let arena = self.first.get(n.0).copied().flatten()?;
            Some(partitions[owner[arena]].id)
        };
        let mut gate_edges = Vec::new();
        let mut bulk_edges = Vec::new();
        for (i, device) in pins.iter().enumerate() {
            if let Pins::Mos([_, gate, _, bulk, _, sub]) = *device {
                let consumer = partitions[owner[i]].id;
                let control = |node, edges: &mut Vec<_>| {
                    if let Some(source) = driver(node).filter(|&p| p != consumer) {
                        edges.push((source, consumer));
                    }
                };
                control(gate, &mut gate_edges);
                control(bulk, &mut bulk_edges);
                control(sub, &mut bulk_edges);
            }
        }
        for edges in [&mut gate_edges, &mut bulk_edges] {
            edges.sort_unstable();
            edges.dedup();
            digest.word(edges.len() as u64);
            for &(a, b) in edges.iter() {
                digest.word(a.index() as u64);
                digest.word(b.index() as u64);
            }
        }
        let cap_edges = crossings(capacitors, driver, &mut digest);
        Ok(CccPlan {
            partitions: partitions.into(),
            order: order.into(),
            inverse: inverse.into(),
            owner: owner.into(),
            boundary: boundary.into(),
            gate_edges: gate_edges.into(),
            bulk_edges: bulk_edges.into(),
            cap_edges: cap_edges.into(),
            unsupported_devices,
            fingerprint: digest.0,
        })
    }
}

// Parallel capacitors share a partition pair but retain distinct stamp indices.
fn crossings(
    capacitors: &[(Node, Node, f64)],
    driver: impl Fn(Node) -> Option<PartitionId>,
    digest: &mut Digest,
) -> Vec<CapEdge> {
    let mut cap_edges = Vec::new();
    for (capacitor, &(p, n, _)) in capacitors.iter().enumerate() {
        if let (Some(x), Some(y)) = (driver(p), driver(n)) {
            if x != y {
                cap_edges.push(CapEdge {
                    a: x.min(y),
                    b: x.max(y),
                    capacitor,
                });
            }
        }
    }
    cap_edges.sort_unstable();
    digest.word(cap_edges.len() as u64);
    for edge in &cap_edges {
        digest.word(edge.a.index() as u64);
        digest.word(edge.b.index() as u64);
        digest.word(edge.capacitor as u64);
        let (p, n, _) = capacitors[edge.capacitor];
        digest.nodes(&[p.min(n), p.max(n)]);
    }
    cap_edges
}

impl CccPartition {
    pub fn id(&self) -> PartitionId {
        self.id
    }

    pub fn device_range(&self) -> Range<usize> {
        self.devices.clone()
    }

    pub fn eligible(&self) -> bool {
        self.eligible
    }
}

impl CccStats {
    pub fn mean_size(&self) -> f64 {
        self.devices as f64 / self.partitions.max(1) as f64
    }
}

impl CccPlan {
    pub fn partitions(&self) -> &[CccPartition] {
        &self.partitions
    }

    /// Packed slot to original arena.
    pub fn order(&self) -> &[u32] {
        &self.order
    }

    /// Original arena to packed slot.
    pub fn inverse(&self) -> &[u32] {
        &self.inverse
    }

    pub fn devices(&self, id: PartitionId) -> &[u32] {
        &self.order[self.partitions[id.index()].device_range()]
    }

    /// Sorted external terminal rows, including supplies and excluding ground.
    pub fn boundary(&self, id: PartitionId) -> &[Node] {
        &self.boundary[self.partitions[id.index()].boundary.clone()]
    }

    /// Original arena to partition ordinal, for [crate::Circuit::tral_block_activity_stats].
    pub fn arena_partition_ids(&self) -> &[usize] {
        &self.owner
    }

    /// Directed pairs from the channel owner to the gate consumer.
    pub fn gate_edges(&self) -> &[(PartitionId, PartitionId)] {
        &self.gate_edges
    }

    /// Directed pairs from the channel owner to the bulk consumer.
    pub fn bulk_edges(&self) -> &[(PartitionId, PartitionId)] {
        &self.bulk_edges
    }

    pub fn cap_edges(&self) -> &[CapEdge] {
        &self.cap_edges
    }

    pub fn fingerprint(&self) -> u64 {
        self.fingerprint
    }

    pub fn stats(&self) -> CccStats {
        let mut sizes = BTreeMap::new();
        let mut fallback_devices = 0;
        for p in &self.partitions {
            *sizes.entry(p.devices.len()).or_default() += 1;
            fallback_devices += usize::from(!p.eligible);
        }
        CccStats {
            devices: self.order.len(),
            partitions: self.partitions.len(),
            max_size: sizes.keys().next_back().copied().unwrap_or(0),
            sizes,
            gate_edges: self.gate_edges.len(),
            bulk_edges: self.bulk_edges.len(),
            cap_crossings: self.cap_edges.len(),
            cap_pairs: self
                .cap_edges
                .chunk_by(|x, y| (x.a, x.b) == (y.a, y.b))
                .count(),
            fallback_devices,
            unsupported_devices: self.unsupported_devices,
            rail_only_devices: fallback_devices - self.unsupported_devices,
        }
    }
}

#[cfg(test)]
const THREE_INVERTERS: &str = "
.model n nmos level=1 vto=0.3 cox=3e-3 cgso=1e-10 cgdo=1e-10
.model p pmos level=1 vto=-0.3
Vdd vdd 0 1
M1 y1 a  vdd vdd p
M2 y1 a  0 0 n
M3 y2 y1 vdd vdd p
M4 y2 y1 0 0 n
M5 y3 y2 vdd vdd p
M6 y3 y2 0 0 n";

// Two branches from x reconverge at a NAND. M9 drives the stack midpoint
// when M8 is off, so every diffusion has a complementary pull network.
#[cfg(test)]
const RECONVERGENT_CMOS: &str = "
.model n nmos level=1 vto=0.3 cox=3e-3 cgso=1e-10 cgdo=1e-10
.model p pmos level=1 vto=-0.3 cox=3e-3 cgso=1e-10 cgdo=1e-10
Vdd vdd 0 1
Va a 0 pulse(0 1 1n 1p 1p 1n 2n)
M0p x a vdd vdd p
M0n x a 0 0 n
M1 y1 x vdd vdd p
M2 y1 x 0 0 n
M3 y2 x vdd vdd p
M4 y2 x 0 0 n
M5 y3 y1 vdd vdd p
M6 y3 y2 vdd vdd p
M7 y3 y1 mid 0 n
M8 mid y2 0 0 n
M9 mid y2 vdd vdd p";

#[cfg(test)]
#[path = "ccc/tests.rs"]
mod tests;
