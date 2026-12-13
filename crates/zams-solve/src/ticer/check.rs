//! Independent complex star-mesh elimination down to the port admittance.
//! Store only the upper triangle. Never materialize a dense port matrix.
use super::{put, Edge, Graph};
use crate::{error, Complex64 as Y, Result};
use std::collections::BTreeSet;
use std::rc::Rc;

type Key = (u32, u32);

pub(super) struct Original {
    keys: Rc<Vec<Key>>,
    values: Vec<Y>,
}

// One per edge list. A zero caused by underflow can change the graph,
// so cache the exact minimum-degree order only for a complete pattern.
#[derive(Default)]
pub(super) struct Order {
    ids: Vec<u32>,
    complete: bool,
    pub stats: super::KronStats,
    measured: bool,
}

fn response<'a>(
    edges: &[Edge],
    fixed: &'a [bool],
    ground: Option<u32>,
    hz: f64,
    plan: &mut Order,
) -> Result<(usize, impl Iterator<Item = (Key, Y)> + 'a)> {
    // Allow 3 GiB for active adjacency at 768 bytes per undirected edge.
    const MAX_EDGES: usize = 4 * 1024 * 1024;
    let mut graph = Graph::<Y>::new();
    let mut nnz = 0usize;
    let mut complete = true;
    for &(i, j, b) in edges {
        let y = Y::new(b.g, (std::f64::consts::TAU * hz) * b.c);
        if i == j || y == Y::default() {
            complete &= i == j || b.c == 0.;
            continue;
        }
        let old = graph.get(&i).and_then(|row| row.get(&j));
        nnz += usize::from(old.is_none());
        let sum = old.copied().unwrap_or_default() + y;
        if nnz > MAX_EDGES || !sum.is_finite() {
            return Err(error(
                "TICER port check exceeds numerical or storage budget",
            ));
        }
        put(&mut graph, i, j, sum);
    }
    let replay = complete && plan.complete;
    let mut order = BTreeSet::new();
    if !replay {
        plan.ids.clear();
        for (&i, row) in &graph {
            if !fixed[i as usize] {
                order.insert((row.len(), i));
            }
        }
    }
    let mut stats = super::KronStats::default();
    let mut star = Vec::new();
    loop {
        let k = if replay {
            let Some(&k) = plan.ids.get(stats.pivots) else {
                break;
            };
            k
        } else if let Some((_, k)) = order.pop_first() {
            plan.ids.push(k);
            k
        } else {
            break;
        };
        let row = graph.remove(&k).unwrap();
        let degree = row.len();
        stats.pivots += 1;
        stats.max_degree = stats.max_degree.max(degree);
        let grounded = ground.is_some_and(|g| row.contains_key(&g));
        stats.nnz_lu += 2 * (degree + 1 - usize::from(grounded));
        // Every pair of neighbors will occupy one entry after this pivot,
        // even when the clique overlaps existing edges.
        if degree as u64 * degree.saturating_sub(1) as u64 / 2 > MAX_EDGES as u64 {
            return Err(error("AC Kron fill exceeds the 16 GiB workspace budget"));
        }
        star.clear();
        star.extend(row);
        let pivot = star.iter().fold(Y::default(), |sum, (_, y)| sum + *y);
        if degree > 1 && (pivot == Y::default() || !pivot.is_finite()) {
            return Err(error("invalid AC Kron pivot"));
        }
        nnz -= degree;
        for &(i, _) in &star {
            let other = graph.get_mut(&i).unwrap();
            if !replay && !fixed[i as usize] {
                order.remove(&(other.len(), i));
            }
            other.remove(&k);
        }
        for (index, &(i, a)) in star.iter().enumerate() {
            for &(j, b) in &star[index + 1..] {
                let old = graph[&i].get(&j);
                nnz += usize::from(old.is_none());
                if nnz > MAX_EDGES {
                    return Err(error("AC Kron fill exceeds the 16 GiB workspace budget"));
                }
                // Divide the larger arm first. Scaling a tiny arm by the
                // pivot can underflow even when the final branch is normal.
                let (large, small) = if a.re.abs().max(a.im.abs()) >= b.re.abs().max(b.im.abs()) {
                    (a, b)
                } else {
                    (b, a)
                };
                let next = old.copied().unwrap_or_default() + (large / pivot) * small;
                if !next.is_finite() {
                    return Err(error("nonfinite TICER port response"));
                }
                put(&mut graph, i, j, next);
            }
        }
        for &(i, _) in &star {
            if !replay && !fixed[i as usize] {
                order.insert((graph[&i].len(), i));
            }
        }
    }
    plan.complete = complete;
    if !plan.measured {
        plan.stats = stats;
        plan.measured = true;
    }
    // One diagonal per signal port and one off-diagonal per non-ground edge.
    let grounded = ground.and_then(|g| graph.get(&g));
    let entries = graph.len() + nnz - grounded.map_or(0, |row| 1 + row.len());
    // Visit the upper triangle in key order after the last pivot. Each row
    // still sums its neighbors in the BTreeMap's original order.
    let rows = fixed.iter().enumerate().filter_map(move |(i, &port)| {
        let i = i as u32;
        if !port || Some(i) == ground {
            return None;
        }
        graph.remove(&i).map(|row| (i, row))
    });
    let matrix = rows.flat_map(move |(i, row)| {
        let diag = row.values().fold(Y::default(), |sum, &y| sum + y);
        let off_diag = row
            .into_iter()
            .filter(move |&(j, _)| i < j && Some(j) != ground)
            .map(move |(j, y)| ((i, j), y * -1.));
        std::iter::once(((i, i), diag)).chain(off_diag)
    });
    Ok((entries, matrix))
}

impl Original {
    pub(super) fn new(
        edges: &[Edge],
        fixed: &[bool],
        ground: Option<u32>,
        hz: f64,
        previous: Option<&Self>,
        plan: &mut Order,
    ) -> Result<Self> {
        let (len, matrix) = response(edges, fixed, ground, hz, plan)?;
        let mut keys = Vec::with_capacity(len);
        let mut values = Vec::with_capacity(len);
        for (key, y) in matrix {
            keys.push(key);
            values.push(y);
        }
        // Underflow can change sparsity across frequencies. Share indices
        // only when the computed pattern matches exactly.
        let keys = match previous {
            Some(old) if *old.keys == keys => old.keys.clone(),
            _ => Rc::new(keys),
        };
        Ok(Self { keys, values })
    }
}

pub(super) fn compare(
    original: &Original,
    reduced: &[Edge],
    fixed: &[bool],
    ground: Option<u32>,
    hz: f64,
    plan: &mut Order,
) -> Result<(f64, f64)> {
    let entries = original
        .keys
        .iter()
        .copied()
        .zip(original.values.iter().copied());
    let mut reference = vec![0_f64; fixed.len()];
    for ((i, j), y) in entries.clone() {
        let magnitude = y.abs();
        if !magnitude.is_finite() {
            return Err(error("nonfinite reference port admittance"));
        }
        for row in [i, j] {
            reference[row as usize] = reference[row as usize].max(magnitude);
        }
    }
    let mut delta = 0f64;
    let mut relative = 0_f64;
    let mut measure = |(i, j): (u32, u32), y: Y| -> Result<()> {
        let difference = y.abs();
        if !difference.is_finite() {
            return Err(error("nonfinite port admittance difference"));
        }
        delta = delta.max(difference);
        if difference > 0. {
            relative = relative.max(difference / reference[i as usize].min(reference[j as usize]));
        }
        Ok(())
    };
    // Merge the sparse upper triangles, treating absent entries as zero.
    let (_, matrix) = response(reduced, fixed, ground, hz, plan)?;
    let mut reduced = matrix.peekable();
    for (key, mut y) in entries {
        while let Some((k, v)) = reduced.next_if(|&(k, _)| k < key) {
            measure(k, Y::default() - v)?;
        }
        if let Some((_, v)) = reduced.next_if(|&(k, _)| k == key) {
            y -= v;
        }
        measure(key, y)?;
    }
    for (k, v) in reduced {
        measure(k, Y::default() - v)?;
    }
    Ok((delta, relative))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ticer::Branch;

    #[test]
    fn sparse_patterns_can_differ_by_frequency_and_candidate() {
        let fixed = [true; 4];
        let resistor = Branch { g: 1., c: 0. };
        let cap = Branch {
            g: 0.,
            c: f64::from_bits(1),
        };
        let input = [(1, 0, cap), (2, 0, resistor), (3, 0, cap)];
        let mut plan = Order::default();
        let low = Original::new(&input, &fixed, Some(0), 0.001, None, &mut plan).unwrap();
        let high = Original::new(&input, &fixed, Some(0), 1., Some(&low), &mut plan).unwrap();
        assert_eq!(*low.keys, [(2, 2)]);
        assert_eq!(*high.keys, [(1, 1), (2, 2), (3, 3)]);
        let wide = [(0, 1, resistor), (0, 2, resistor), (0, 3, resistor)];
        // Candidate-only entries on both sides of the sole original entry.
        assert_eq!(
            compare(&low, &wide, &fixed, Some(0), 0.001, &mut Order::default()).unwrap(),
            (1., f64::INFINITY)
        );
        // The high-frequency reference also has entries absent in this candidate.
        assert_eq!(
            compare(
                &high,
                &input[1..2],
                &fixed,
                Some(0),
                1.,
                &mut Order::default()
            )
            .unwrap(),
            (f64::from_bits(6), 1.)
        );
    }
}
