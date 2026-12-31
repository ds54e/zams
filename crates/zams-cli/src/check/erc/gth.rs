//! Equivalent DC driving-point conductance to the common clamped reference.
//! The symmetric graph includes only non-negative branch conductances.
//! Qualify directional channel drive and slew separately at the sampled bias.
use super::{
    driven, link, link_channels, reach_avoiding, through, uncertain_current, voltage, Circuit,
    Graph, Part,
};
use crate::inventory::{Sample, Stamp};
use std::{
    cell::OnceCell,
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
};

// Bound dense work per connected component *after* removing the reference.
// The Rayleigh bounds and disconnected islands have no size limit.
const MAX_MESH: usize = 256;

pub(super) enum Verdict {
    Pass,
    Fail,
    Unknown(Option<usize>),
}

pub(super) struct Witness {
    pub value: f64,
    pub detail: String,
}

struct Branch {
    a: usize,
    b: usize,
    part: usize,
    g: Option<f64>,
}

pub(super) struct Network<'a> {
    ids: BTreeMap<&'a str, usize>,
    names: Vec<&'a str>,
    low: Bound,
    loaded: Option<Bound>,
    high: Option<Bound>,
    limit: f64,
    driven: BTreeSet<&'a str>,
    uncertain: BTreeMap<&'a str, Option<usize>>,
}

impl<'a> Network<'a> {
    pub fn new(
        c: &'a Circuit,
        parts: &[Part<'a>],
        samples: &[Sample],
        x: &[f64],
        minimum: f64,
    ) -> Self {
        let mut names = vec!["0"];
        let mut ids = BTreeMap::from([("0", 0), ("gnd", 0)]);
        let mut id = |name| {
            *ids.entry(name).or_insert_with(|| {
                names.push(name);
                names.len() - 1
            })
        };
        for (name, _) in c.named_nodes() {
            id(name);
        }
        for p in parts {
            for &pin in &p.pins {
                id(pin);
            }
        }
        let mut branches = Vec::new();
        let mut biased = Vec::new();
        let mut bjts = Vec::new();
        let mut connect = |part, a, b, g: Option<f64>| {
            let (a, b) = (ids[a], ids[b]);
            if a != b && g.is_none_or(|value| value > 0.) {
                branches.push(Branch { a, b, part, g });
            }
        };
        let mut lines = Vec::new();
        for (i, (p, s)) in parts.iter().zip(samples).enumerate() {
            let &[a, b, ..] = p.pins.as_slice() else {
                continue;
            };
            // Only explicit ideal ties may have infinite conductance.
            let g = s.conductance.filter(|g| g.is_finite());
            match p.kind {
                'v' | 'e' | 'h' | 'l' => connect(i, a, b, Some(f64::INFINITY)),
                'r' if p.value == Some(0.) && p.osdi().is_none() => {
                    connect(i, a, b, Some(f64::INFINITY))
                }
                't' | 'o' => {
                    if let Some((u, v)) = through(p) {
                        let g = if p.kind == 't' {
                            Some(f64::INFINITY)
                        } else {
                            p.value.map(f64::recip).filter(|g| g.is_finite())
                        };
                        connect(i, u, v, g);
                    } else {
                        lines.push((i, p));
                    }
                }
                'q' if p.diode_connected_bjt() => connect(i, a, p.pins[2], g),
                'm' | 'q' | 'j' if p.pins.len() >= 3 => {
                    let end = p.pins[2];
                    let controlled = g.is_some()
                        && s.drive.is_some_and(|d| {
                            d.current.is_finite() && d.current != 0. && (d.gm != 0. || d.gmbs != 0.)
                        });
                    if p.kind == 'q' {
                        // Defer all BJT branches until the external loads are known.
                        let ce = if controlled { Some(0.) } else { g };
                        bjts.push((i, [ids[a], ids[b], ids[end]], ce));
                    }
                    if controlled {
                        if a != end {
                            biased.push(Branch {
                                a: ids[a],
                                b: ids[end],
                                part: i,
                                g,
                            });
                        }
                    } else if p.kind != 'q' {
                        connect(i, a, end, g);
                    }
                }
                'r' | 's' | 'w' | 'd' | 'n' if p.osdi().is_some() && p.pins.len() > 2 => {
                    // Unknown terminal roles. Short all possible pins only
                    // in the optimistic network.
                    for &pin in &p.pins[1..] {
                        connect(i, a, pin, None);
                    }
                }
                'r' | 's' | 'w' | 'd' | 'n' => connect(i, a, b, g),
                'g' if p.value.is_some() => connect(i, a, b, g),
                'b' if uncertain_current(p) => connect(i, a, b, None),
                // Capacitors and independent current sources supply no DC drive.
                _ => (),
            }
        }
        if !lines.is_empty() {
            // A differential ideal line with three clamped terminals also
            // clamps the fourth. Other four-port couplings need bounds.
            let mut ties = Graph::new();
            for edge in &branches {
                if edge.g == Some(f64::INFINITY) {
                    link(&mut ties, names[edge.a], names[edge.b]);
                }
            }
            let unresolved: Vec<_> = lines
                .iter()
                .map(|&(_, p)| p)
                .filter(|p| p.kind == 't')
                .collect();
            let clamped = driven(&ties, &unresolved);
            for (i, p) in lines {
                let fixed = p.kind == 't' && p.pins.iter().all(|n| clamped.contains(n));
                for &pin in &p.pins {
                    let a = ids[pin];
                    let b = if fixed { 0 } else { ids[p.pins[0]] };
                    if a != b {
                        branches.push(Branch {
                            a,
                            b,
                            part: i,
                            g: fixed.then_some(f64::INFINITY),
                        });
                    }
                }
            }
        }
        if !bjts.is_empty() {
            // A passive component with one BJT terminal is an independent
            // one-port. Shared or unresolved loads cannot certify a base.
            let loads = Bound::new(names.len(), &branches, false);
            let component = |i: usize| loads.vertices[loads.group[i]].component;
            let mut ports = vec![0; loads.components.len()];
            for &(_, pins, _) in &bjts {
                for pin in pins {
                    ports[component(pin)] += 1;
                }
            }
            // A biased FET is absent from the passive bound. Either channel
            // terminal makes its entire load component a multi-port.
            for edge in &biased {
                if matches!(parts[edge.part].kind, 'm' | 'j') {
                    ports[component(edge.a)] += 1;
                    ports[component(edge.b)] += 1;
                }
            }
            for (part, [collector, base, emitter], ce) in bjts {
                let mut add = |a, b, g: Option<f64>| {
                    if a != b && g.is_none_or(|value| value > 0.) {
                        branches.push(Branch { a, b, part, g });
                    }
                };
                if loads.group[base] == 0 {
                    let clamped = [collector, emitter].map(|i| loads.group[i] == 0);
                    let [bc, be, via_base] = match parts[part].stamp {
                        Stamp::Primitive(index) => c.bjt_base_junctions(index, x, clamped),
                        _ => None,
                    }
                    .map(|gs| gs.map(|g| g.is_finite().then_some(g)))
                    .unwrap_or_default();
                    add(base, collector, bc);
                    add(base, emitter, be);
                    // The two C-E paths share the device's access resistors.
                    add(collector, emitter, ce.zip(via_base).map(|(a, b)| a.max(b)));
                    continue;
                }
                add(collector, emitter, ce);
                let load = |i| {
                    if i == base || loads.group[i] == 0 {
                        Some(f64::INFINITY)
                    } else if ports[component(i)] == 1 && loads.missing(i).is_none() {
                        loads.exact(i)
                    } else {
                        None
                    }
                };
                let g = match parts[part].stamp {
                    Stamp::Primitive(index) => load(collector)
                        .zip(load(emitter))
                        .and_then(|(gc, ge)| c.bjt_base_conductance(index, x, [gc, ge])),
                    _ => None,
                };
                add(base, 0, g);
            }
        }
        // A biased controlled channel and its opposing load must not pool
        // their slopes to certify a drive. Keep the full small-signal G_th
        // for the witness. At zero bias and for series-reduced models the
        // channel remains a passive branch in the equivalent network.
        let low = Bound::new(names.len(), &branches, false);
        let high = branches
            .iter()
            .any(|e| e.g.is_none())
            .then(|| Bound::new(names.len(), &branches, true));
        // A saturated FET with zero gds can still control a load via gm.
        biased.retain(|e| e.g != Some(0.));
        let loaded = (!biased.is_empty()).then(|| {
            branches.extend(biased);
            Bound::new(names.len(), &branches, false)
        });
        Self {
            ids,
            names,
            low,
            loaded,
            high,
            limit: minimum * (1. - 1e-9),
            driven: BTreeSet::new(),
            uncertain: BTreeMap::new(),
        }
    }

    // Evaluate the directed channel paths separately. A chain of passive
    // edges above the threshold is not itself proof of a low impedance.
    pub fn add_drives(
        &mut self,
        c: &Circuit,
        parts: &[Part<'a>],
        samples: &[Sample],
        x: &[f64],
        t: f64,
    ) {
        if !samples.iter().any(|s| s.drive.is_some()) {
            return;
        }
        let mut rails = BTreeSet::from(["0"]);
        let mut graph = Graph::new();
        let mut channels = Vec::new();
        for (i, (p, s)) in parts.iter().zip(samples).enumerate() {
            let &[a, b, ..] = p.pins.as_slice() else {
                continue;
            };
            if let Some(d) = s.drive {
                if p.pins.len() >= 3
                    && [d.drain_conductance, d.gm, d.gmbs]
                        .iter()
                        .all(|v| v.is_finite())
                {
                    channels.push((i, p, d));
                }
                continue;
            }
            match p.kind {
                'v' | 'e' | 'h' => {
                    link(&mut graph, a, b);
                    if a == "0" || b == "0" {
                        rails.extend([a, b]);
                    }
                }
                'l' => link(&mut graph, a, b),
                't' | 'o' => {
                    if let Some((u, v)) = through(p).filter(|_| {
                        p.kind == 't' || p.value.is_some_and(|r| r.recip() >= self.limit)
                    }) {
                        link(&mut graph, u, v);
                    }
                }
                _ if s.conductance.is_some_and(|g| g >= self.limit) => {
                    let end = if matches!(p.kind, 'm' | 'q' | 'j') && p.pins.len() > 2 {
                        p.pins[2]
                    } else {
                        b
                    };
                    link(&mut graph, a, end);
                }
                _ => (),
            }
        }
        let flow = OnceCell::new();
        let mut missing = Vec::new();
        let edges = link_channels(
            &mut graph,
            &rails,
            channels,
            self.limit,
            |pin| c.node(pin).map_or(0., |n| voltage(x, n)),
            |pin| {
                let f = flow.get_or_init(|| c.flow(t, x).ok()).as_ref()?;
                Some(voltage(f, c.node(pin)?))
            },
            &mut missing,
        );
        let mut seeds = Vec::new();
        let mut unknown: Vec<_> = missing.into_iter().map(|(i, to)| (Some(i), to)).collect();
        for (from, to) in edges {
            if rails.contains(to) {
                continue;
            }
            match self.passive(from) {
                Verdict::Pass => seeds.push(to),
                Verdict::Unknown(i) => unknown.push((i, to)),
                Verdict::Fail => (),
            }
        }
        self.driven = reach_avoiding(&graph, seeds, &rails);
        for (i, to) in unknown {
            for pin in reach_avoiding(&graph, [to], &rails) {
                self.uncertain.entry(pin).or_insert(i);
            }
        }
    }

    pub fn verdict(&self, name: &str) -> Verdict {
        if self.driven.contains(name) {
            return Verdict::Pass;
        }
        match self.passive(name) {
            Verdict::Fail if self.uncertain.contains_key(name) => {
                Verdict::Unknown(self.uncertain[name])
            }
            other => other,
        }
    }

    fn passive(&self, name: &str) -> Verdict {
        let i = self.ids[name];
        let low = self.low.passes(i, self.limit);
        if low == Some(true) {
            return Verdict::Pass;
        }
        let missing = self.low.missing(i);
        let upper = self.high.as_ref().filter(|_| missing.is_some());
        if upper.map_or(low, |bound| bound.passes(i, self.limit)) == Some(false) {
            Verdict::Fail
        } else {
            Verdict::Unknown(missing)
        }
    }

    pub fn witness(&self, name: &str, parts: &[Part]) -> Witness {
        let mut i = self.ids[name];
        let upper = self.high.as_ref().filter(|_| self.low.missing(i).is_some());
        // Report the full conductance when it too witnesses the failure.
        // Otherwise distinguish the passive drive from the loaded value.
        let loaded = self.loaded.as_ref().filter(|_| upper.is_none());
        let bound = upper
            .or_else(|| loaded.filter(|b| b.passes(i, self.limit) == Some(false)))
            .unwrap_or(&self.low);
        // Refine a bounded failure for reporting when the mesh fits.
        let exact = bound.exact(i);
        let value = exact.unwrap_or_else(|| bound.upper_bound(i));
        let relation = if upper.is_some() || exact.is_none() {
            "<="
        } else {
            "="
        };
        let mut detail = format!("G_th {relation} {value:e} S, strongest path");
        if upper.is_some() {
            detail.push_str(" (uncertain branches shorted)");
        }
        if let Some(full) = loaded.filter(|b| b.passes(i, self.limit) == Some(true)) {
            detail.push_str(" (passive drive alone");
            if let Some(g) = full.exact(i) {
                let _ = write!(detail, ", {g:e} S including biased channels");
            }
            detail.push(')');
        }
        let r = bound.distance[i];
        if r.is_finite() {
            let _ = write!(detail, " ({r:e} ohm) {name}");
            while let Some((next, part)) = bound.next[i] {
                let _ = write!(detail, " -[{}]-> {}", parts[part].name, self.names[next]);
                i = next;
            }
        } else {
            detail.push_str(" absent");
        }
        Witness { value, detail }
    }
}

#[derive(Default)]
struct Vertex {
    edges: Vec<(usize, f64)>,
    component: usize,
    slot: usize,
    missing: Option<usize>,
}

#[derive(Default)]
struct Component {
    nodes: Vec<usize>,
    shunt: f64,
    missing: Option<usize>,
    conductances: OnceCell<Option<Vec<f64>>>,
}

struct Bound {
    distance: Vec<f64>,
    next: Vec<Option<(usize, usize)>>,
    group: Vec<usize>,
    vertices: Vec<Vertex>,
    components: Vec<Component>,
}

impl Bound {
    fn new(n: usize, branches: &[Branch], optimistic: bool) -> Self {
        let mut graph = vec![vec![]; n];
        for &Branch { a, b, part, g } in branches {
            let g = g.unwrap_or(if optimistic { f64::INFINITY } else { 0. });
            if g > 0. {
                graph[a].push((b, g, part));
                graph[b].push((a, g, part));
            }
        }

        // Dijkstra on individual physical branches, including zero-cost ties.
        // Positive IEEE bit patterns have the same ordering as their values.
        let mut distance = vec![f64::INFINITY; n];
        let mut next = vec![None; n];
        distance[0] = 0.;
        // Keep at most one queue entry per vertex even for parallel edges.
        let mut queue = BTreeSet::from([(0_u64, 0)]);
        while let Some((bits, a)) = queue.pop_first() {
            let r = f64::from_bits(bits);
            for &(b, g, part) in &graph[a] {
                let candidate = r + g.recip();
                if candidate < distance[b] {
                    queue.remove(&(distance[b].to_bits(), b));
                    distance[b] = candidate;
                    next[b] = Some((a, part));
                    queue.insert((candidate.to_bits(), b));
                }
            }
        }

        // Contract ideal ties before forming incident sums or eliminating.
        // Group zero contains all rails and ground-referenced drives.
        let mut group = vec![usize::MAX; n];
        let mut vertices = Vec::new();
        for root in 0..n {
            if group[root] != usize::MAX {
                continue;
            }
            let id = vertices.len();
            vertices.push(Vertex::default());
            group[root] = id;
            let mut stack = vec![root];
            while let Some(a) = stack.pop() {
                for &(b, g, _) in &graph[a] {
                    if g.is_infinite() && group[b] == usize::MAX {
                        group[b] = id;
                        stack.push(b);
                    }
                }
            }
        }
        for &Branch { a, b, part, g } in branches {
            let (a, b) = (group[a], group[b]);
            if a == b {
                continue;
            }
            if let Some(g) = g {
                vertices[a].edges.push((b, g));
                vertices[b].edges.push((a, g));
            } else {
                vertices[a].missing.get_or_insert(part);
                vertices[b].missing.get_or_insert(part);
            }
        }

        let mut components = vec![Component::default()];
        for root in 1..vertices.len() {
            if vertices[root].component != 0 {
                continue;
            }
            let mut component = Component::default();
            let mut stack = vec![root];
            while let Some(a) = stack.pop() {
                let v = &mut vertices[a];
                if v.component != 0 {
                    continue;
                }
                v.component = components.len();
                v.slot = component.nodes.len();
                component.nodes.push(a);
                component.missing = component.missing.or(v.missing);
                for &(b, g) in &v.edges {
                    if b == 0 {
                        component.shunt += g;
                    } else {
                        stack.push(b);
                    }
                }
            }
            components.push(component);
        }
        Self {
            distance,
            next,
            group,
            vertices,
            components,
        }
    }

    fn component(&self, i: usize) -> &Component {
        &self.components[self.vertices[self.group[i]].component]
    }

    fn missing(&self, i: usize) -> Option<usize> {
        self.component(i).missing
    }

    // Short either the neighbors to ground or all free nodes in the
    // component to one another. Each gives a Rayleigh upper bound.
    fn upper_bound(&self, i: usize) -> f64 {
        self.vertices[self.group[i]]
            .edges
            .iter()
            .map(|&(_, g)| g)
            .sum::<f64>()
            .min(self.component(i).shunt)
    }

    fn passes(&self, i: usize, limit: f64) -> Option<bool> {
        // Keeping only the least-resistance path gives a lower bound.
        if self.group[i] != 0 && self.upper_bound(i) < limit {
            Some(false)
        } else if self.distance[i].recip() >= limit {
            Some(true)
        } else {
            self.exact(i).map(|g| g >= limit)
        }
    }

    fn exact(&self, i: usize) -> Option<f64> {
        if self.distance[i].is_infinite() {
            return Some(0.);
        }
        let component = self.component(i);
        let values = component.conductances.get_or_init(|| {
            let n = component.nodes.len();
            if n > MAX_MESH {
                return None;
            }
            // The final column holds the shunt to the common reference.
            let mut g = vec![vec![0.; n + 1]; n];
            for (row, &a) in component.nodes.iter().enumerate() {
                for &(b, value) in &self.vertices[a].edges {
                    let col = if b == 0 { n } else { self.vertices[b].slot };
                    g[row][col] += value;
                }
            }
            star_mesh(g)
        });
        Some(values.as_ref()?[self.vertices[self.group[i]].slot])
    }
}

// Positive GTH elimination. Rebuild each pivot from the surviving branches,
// including ground. Updating a diagonal by subtraction can erase a pS shunt
// beside a kS contact. Only the upper triangle is needed for the mesh.
fn star_mesh(mut g: Vec<Vec<f64>>) -> Option<Vec<f64>> {
    let n = g.len();
    for k in 0..n {
        let pivot: f64 = g[k][k + 1..].iter().sum();
        if !(pivot > 0. && pivot.is_finite()) {
            return None;
        }
        for i in k + 1..n {
            let a = g[k][i];
            if a == 0. {
                continue;
            }
            for j in i + 1..=n {
                let b = g[k][j];
                g[i][j] += a.min(b) * (a.max(b) / pivot);
            }
            g[k][i] = a / pivot;
        }
        g[k][k] = pivot.recip();
    }

    // Undo each elimination by the block inverse identity. With weights
    // w_i = g_ki / pivot and remaining inverse Z, column k is Z w and
    // Z_kk = 1/pivot + w' Z w. This shares one solve across all targets.
    let mut z = vec![vec![0.; n]; n];
    for k in (0..n).rev() {
        for i in k + 1..n {
            let value = (k + 1..n).map(|j| z[i][j] * g[k][j]).sum();
            z[i][k] = value;
            z[k][i] = value;
        }
        z[k][k] = g[k][k] + (k + 1..n).map(|i| g[k][i] * z[i][k]).sum::<f64>();
    }
    (0..n)
        .map(|i| {
            let value = z[i][i].recip();
            value.is_finite().then_some(value)
        })
        .collect()
}

#[test]
fn erc_highz_brackets_unidentified_osdi_pins_and_nonfinite_samples() {
    let c = zams_solve::CircuitBuilder::new().build().unwrap();
    let mut part = Part {
        name: "device",
        kind: 'n',
        pins: vec!["0", "a", "o"],
        loc: None,
        stamp: crate::inventory::Stamp::Osdi(0),
        value: None,
        mos: None,
        law: None,
    };
    let mut sample = Sample {
        conductance: Some(1.),
        ..Sample::default()
    };
    let uncertain = |p: &Part, s: &Sample| {
        let net = Network::new(
            &c,
            std::slice::from_ref(p),
            std::slice::from_ref(s),
            &[],
            1e-3,
        );
        assert!(matches!(net.verdict("o"), Verdict::Unknown(Some(0))));
    };
    for kind in ['n', 'r', 'd', 's', 'w'] {
        part.kind = kind;
        uncertain(&part, &sample);
    }
    part.pins = vec!["0", "o"];
    for g in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        sample.conductance = Some(g);
        uncertain(&part, &sample);
    }
}
