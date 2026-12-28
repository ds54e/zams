//! Exact Kron elimination when the remaining graph fits in a dense triangle.
use super::{error, size, HybridRow, Result, Row, Y};
use crate::ticer::KronStats;

// At most 8 MiB of values and 128 KiB of adjacency. Even a complete
// graph here fits well inside the sparse check's live edge budget.
pub(super) const MAX_NODES: usize = 1024;

// A fill edge is present even if its admittance rounded to zero. Keep
// the symbolic pattern separately for pivot degrees and exported keys.
#[derive(Clone, Copy, Default)]
struct Neighbors([u64; MAX_NODES / 64]);

impl Neighbors {
    fn insert(&mut self, i: usize) {
        self.0[i / 64] |= 1 << (i % 64);
    }

    fn fill(&mut self, arms: &Self, pivot: usize, node: usize) {
        // The entire star becomes a clique, excluding the pivot and self.
        for (dst, src) in self.0.iter_mut().zip(&arms.0) {
            *dst |= src;
        }
        for i in [pivot, node] {
            self.0[i / 64] &= !(1 << (i % 64));
        }
    }

    fn len(&self) -> usize {
        self.0.iter().map(|w| w.count_ones() as usize).sum()
    }

    fn iter(&self) -> impl Iterator<Item = usize> + '_ {
        self.0.iter().enumerate().flat_map(|(word, &bits)| {
            let mut left = bits;
            std::iter::from_fn(move || {
                if left == 0 {
                    return None;
                }
                let i = left.trailing_zeros() as usize;
                left &= left - 1;
                Some(64 * word + i)
            })
        })
    }
}

struct Arm {
    i: usize,
    y: Y,
    size: f64,
    weight: Y,
}

pub(super) fn finish(
    graph: &mut [Row],
    fixed: &[bool],
    ground: Option<u32>,
    order: &mut Vec<u32>,
    stats: &mut KronStats,
) -> Result<usize> {
    // Compact monotonically so degree ties, pivot sums and diagonal sums
    // all retain node ID order. Ground had no row in the sparse graph.
    let ids: Vec<_> = (0..graph.len() as u32)
        .filter(|&i| graph[i as usize].is_some() || Some(i) == ground)
        .collect();
    let n = ids.len();
    let mut lower: Vec<_> = (0..n).map(|i| vec![Y::default(); i]).collect();
    let mut neighbors = vec![Neighbors::default(); n];
    let mut internal = Vec::new();
    for (i, &id) in ids.iter().enumerate() {
        if !fixed[id as usize] {
            internal.push(i);
        }
        let Some(row) = graph[id as usize].take() else {
            continue;
        };
        for (other, y) in row.into_entries() {
            if other < id || Some(other) == ground {
                let j = ids.binary_search(&other).unwrap();
                lower[i.max(j)][i.min(j)] = y;
                neighbors[i].insert(j);
                neighbors[j].insert(i);
            }
        }
    }

    let mut star = Vec::new();
    while !internal.is_empty() {
        // The first pivot was already popped from the sparse queue. On
        // replay the entire suffix is available in the same order.
        let at = if let Some(&next) = order.get(stats.pivots) {
            internal.iter().position(|&i| ids[i] == next).unwrap()
        } else {
            let (_, i, at) = internal
                .iter()
                .enumerate()
                .map(|(at, &i)| (neighbors[i].len(), i, at))
                .min()
                .unwrap();
            order.push(ids[i]);
            at
        };
        let k = internal.swap_remove(at);
        let arms = std::mem::take(&mut neighbors[k]);
        let mut pivot = Y::default();
        let mut grounded = false;
        star.clear();
        for i in arms.iter() {
            let y = lower[i.max(k)][i.min(k)];
            pivot += y;
            grounded |= Some(ids[i]) == ground;
            star.push(Arm {
                i,
                y,
                size: size(y),
                weight: Y::default(),
            });
            neighbors[i].fill(&arms, k, i);
        }
        stats.record(star.len(), grounded);
        if star.len() < 2 {
            continue;
        }
        if pivot == Y::default() || !pivot.is_finite() {
            return Err(error("invalid AC Kron pivot"));
        }
        // Same larger-arm division (lower ID on ties) as series(), once
        // per spoke. Each pair still accumulates in pivot order.
        for arm in &mut star {
            arm.weight = arm.y / pivot;
        }
        for (right, b) in star.iter().enumerate() {
            let row = &mut lower[b.i];
            for a in &star[..right] {
                let y = if a.size >= b.size {
                    a.weight * b.y
                } else {
                    b.weight * a.y
                };
                row[a.i] += y;
                if !row[a.i].is_finite() {
                    return Err(error("nonfinite TICER port response"));
                }
            }
        }
    }

    // These rows are read only from here on. Stream them through the same
    // diagonal summation and sparse comparison as the small-degree case.
    for (i, &id) in ids.iter().enumerate() {
        if fixed[id as usize] && Some(id) != ground {
            let mut row = Vec::with_capacity(neighbors[i].len());
            for j in neighbors[i].iter() {
                row.push((ids[j], lower[i.max(j)][i.min(j)]));
            }
            graph[id as usize] = Some(HybridRow::Flat(row));
        }
    }
    Ok(neighbors.iter().map(Neighbors::len).sum::<usize>() / 2)
}
