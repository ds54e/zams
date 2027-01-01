//! The sum of currents through the windings incident on an isolated
//! component is zero. Its time derivative fixes a voltage combination,
//! even if the component has internal junction charge.
use super::{circuit_components::Components, Backend, Core, Matrix, Node, Switch, GROUND};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Clone, Debug)]
pub(super) struct Cut {
    pub terms: Vec<(usize, f64)>,
    pub plate: Option<usize>,
}

pub(super) fn build(c: &Core, switches: &[Switch]) -> BTreeMap<usize, Cut> {
    // Restrict elimination to linear windings and two-terminal
    // networks whose entire current incidence is known here.
    if !c.flux_loops.is_empty()
        || c.inductors.len() < 2
        || c.diodes.is_empty()
        || !c.only_diode_charges
        || c.traits.osdi
        || !c.shorts.is_empty()
        || !c.ideal_turns.is_empty()
        || c.controlled_sources != 0
        || !c.tlines.is_empty()
        || !c.norton_ports.is_empty()
        || !c.wave_rows.is_empty()
        || !c.ports.is_empty()
        || !c.delay_taps.is_empty()
        || !c.smooth.is_empty()
        || !c.q.switched_diffusion.is_empty()
    {
        return BTreeMap::new();
    }
    let n = c.init.len();
    let mut sets = Components::new(n + 1);
    let mut join = |a: Node, b: Node| sets.join(a.0.min(n), b.0.min(n));
    for &(a, b) in &c.caps {
        join(a, b);
    }
    for &(a, b, _) in &c.resistors {
        join(a, b);
    }
    // RSHUNT is stamped outside the physical resistor list. Its
    // current also crosses the cut and fixes the plate common mode.
    for &(p, n, ..) in &c.linear_branches[c.numerical_shunts.clone()] {
        join(p, n);
    }
    for d in &c.diodes {
        join(d.p, d.n);
    }
    for s in switches {
        join(s.p, s.n);
    }
    for law in &c.kvl {
        if law.is_voltage_source {
            let (_, _, a, b, _) = c.linear_branches[law.voltage_term];
            join(a, b);
        }
    }
    // A prescribed current across a cut would require its derivative.
    for &(a, b, _) in &c.sources {
        join(a, GROUND);
        join(b, GROUND);
    }
    let ground = sets.root(n);
    let mut incidence = BTreeMap::<usize, Vec<(usize, f64)>>::new();
    let indices: BTreeMap<_, _> = c
        .inductors
        .iter()
        .enumerate()
        .map(|(i, &(_, _, r, _))| (r.0, i))
        .collect();
    for (i, &(p, m, ..)) in c.inductors.iter().enumerate() {
        let a = sets.root(p.0.min(n));
        let b = sets.root(m.0.min(n));
        if a != b {
            for (root, sign) in [(a, 1.), (b, -1.)] {
                if root != ground {
                    incidence.entry(root).or_default().push((i, sign));
                }
            }
        }
    }
    if c.inductors.iter().any(|&(_, _, row, _)| {
        c.q.lin
            .row(row.0)
            .iter()
            .any(|(j, _)| !indices.contains_key(j))
    }) {
        return BTreeMap::new();
    }
    let mut plates = BTreeMap::new();
    for group in &c.groups {
        plates.entry(sets.root(group[0])).or_insert(group[0]);
    }
    let mut cuts = BTreeMap::new();
    let mut used = BTreeSet::new();
    for (root, incident) in incidence {
        if incident.len() < 2 {
            continue;
        }
        // Close only over mutual couplings. Independent transformers do
        // not enter this solve. Avoid overlapping row replacements.
        let mut block: Vec<_> = incident.iter().map(|&(i, _)| i).collect();
        let mut present: BTreeSet<_> = block.iter().copied().collect();
        let mut at = 0;
        while at < block.len() {
            for &(j, _) in c.q.lin.row(c.inductors[block[at]].2 .0) {
                let k = indices[&j];
                if present.insert(k) {
                    block.push(k);
                }
            }
            at += 1;
        }
        if !used.is_disjoint(&present) {
            continue;
        }
        let position: BTreeMap<_, _> = block.iter().enumerate().map(|(k, &i)| (i, k)).collect();
        let mut inductance = Matrix::new(block.len());
        let mut direction = vec![0.; block.len()];
        for (i, sign) in incident {
            direction[position[&i]] = sign;
        }
        for (k, &i) in block.iter().enumerate() {
            for &(j, v) in c.q.lin.row(c.inductors[i].2 .0) {
                inductance.add(k, position[&indices[&j]], -v);
            }
        }
        // L di/dt = V, s^T i = 0, hence (L^-1 s)^T V = 0.
        let Ok((weights, _)) = crate::linear::solve(&inductance, &direction, &Backend::Auto) else {
            continue;
        };
        let Some((pivot, &scale)) = weights
            .iter()
            .enumerate()
            .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
        else {
            continue;
        };
        if scale == 0. {
            continue;
        }
        let row = c.inductors[block[pivot]].2 .0;
        let mut terms = Vec::new();
        for (k, &i) in block.iter().enumerate() {
            if k != pivot && weights[k] != 0. {
                for &(j, v) in c.g.row(c.inductors[i].2 .0) {
                    terms.push((j, v * (weights[k] / scale)));
                }
            }
        }
        let plate = plates.get(&root).copied();
        cuts.insert(row, Cut { terms, plate });
        used.extend(present);
    }
    cuts
}
