//! Apply S X = Ypp X + Ypi V, with Yii V = -Yip X. Only the internal
//! block Yii is factored. Neither a port clique nor a dense Yip is needed.
use super::{error, put, Edge, MinDegreeQueue, Order, Result, Row, Y};
use crate::ticer::KronStats;

const K: usize = 16;
pub(super) type Block = [Y; K];
const ZERO: Y = Y::new(0., 0.);

// Four Walsh drives separate any three consecutive ports on a wire.
// Permute the other twelve bits with fixed odd multipliers and xor shifts.
// Up to 32768 ports no two sign patterns coincide, even up to negation.
fn drive(rank: usize) -> Block {
    let n = rank as u32;
    let mut x = ((n >> 2) ^ (n & 3).wrapping_mul(0x9e37) ^ 0xd35) & 0xfff;
    x ^= x >> 7;
    x = x.wrapping_mul(0x5bd1) & 0xfff;
    x ^= x >> 5;
    x = x.wrapping_mul(0x6d2b) & 0xfff;
    x ^= x >> 8;
    x = (x << 4) | [0, 0xa, 0xc, 6][rank % 4];
    x ^= (n >> 14).wrapping_mul(0x9e37_79b9) & 0xfff1;
    if n.wrapping_mul(0x9e37_79b9) >> 31 != 0 {
        x = !x;
    }
    std::array::from_fn(|b| Y::new(if x & (1 << b) == 0 { 1. } else { -1. }, 0.))
}

// After the first complete factorization each internal pair has a slot
// in the column of its earlier pivot. Entries within a column are sorted
// by node ID, just like HybridRow. Restamp those slots in input order,
// adding fill in pivot order, then overwrite them with the LDL weights.
#[derive(Clone, Default)]
pub(super) struct Factors {
    rank: Vec<u32>,
    starts: Vec<usize>,
    pub(super) entries: Vec<(u32, Y)>,
}

impl Factors {
    fn column(&self, rank: usize) -> std::ops::Range<usize> {
        let end = self
            .starts
            .get(rank + 1)
            .copied()
            .unwrap_or(self.entries.len());
        self.starts[rank]..end
    }

    fn add(&mut self, i: u32, j: u32, y: Y) {
        let (a, b) = (self.rank[i as usize], self.rank[j as usize]);
        let (rank, key) = if a < b { (a, j) } else { (b, i) };
        let column = self.column(rank as usize);
        let entries = &mut self.entries[column];
        let index = entries.binary_search_by_key(&key, |e| e.0).unwrap();
        entries[index].1 += y;
    }
}

pub(super) fn response(
    edges: &[Edge],
    fixed: &[bool],
    ground: Option<u32>,
    hz: f64,
    plan: &mut Order,
) -> Result<Vec<Block>> {
    let mut v = vec![[ZERO; K]; fixed.len()];
    let mut port = vec![None; fixed.len()];
    let mut count = 0;
    for (i, &is_fixed) in fixed.iter().enumerate() {
        if is_fixed && Some(i as u32) != ground {
            port[i] = Some(count);
            v[i] = drive(count);
            count += 1;
        }
    }
    let omega = std::f64::consts::TAU * hz;
    // Underflow can drop a pure capacitor and change the symbolic graph.
    let mut factors = plan
        .probes
        .take()
        .filter(|_| {
            edges
                .iter()
                .all(|&(i, j, b)| i == j || b.g != 0. || b.c == 0. || omega * b.c != 0.)
        })
        .unwrap_or_default();
    let reuse = !factors.rank.is_empty();
    let mut graph: Vec<Row> = Vec::new();
    if reuse {
        for (_, y) in &mut factors.entries {
            *y = ZERO;
        }
    } else {
        graph.resize_with(fixed.len(), || None);
    }
    // Store the diagonal as a sum of incident edges plus a boundary shunt.
    // Updating that shunt directly avoids subtracting nearly equal diagonals.
    let mut shunt = vec![ZERO; fixed.len()];
    let mut complete = true;
    let mut live = 0;
    let mut stats = KronStats::default();
    for &(i, j, b) in edges {
        if i == j {
            continue;
        }
        let y = Y::new(b.g, omega * b.c);
        if !y.is_finite() {
            return Err(error("nonfinite TICER probe admittance"));
        }
        if y == ZERO {
            complete &= b.c == 0.;
            continue;
        }
        let (a, b) = (i as usize, j as usize);
        match (fixed[a], fixed[b]) {
            (true, true) => (),
            (false, false) if reuse => factors.add(i, j, y),
            (false, false) => {
                let old = graph[a].as_ref().and_then(|row| row.get(j));
                live += usize::from(old.is_none());
                put(&mut graph, i, j, old.unwrap_or_default() + y);
            }
            _ => {
                let (k, p) = if fixed[a] { (b, a) } else { (a, b) };
                if !reuse {
                    graph[k].get_or_insert_default();
                }
                shunt[k] += y;
                if port[p].is_some() {
                    stats.nnz_lu += 2;
                    let signs = v[p];
                    for (rhs, sign) in v[k].iter_mut().zip(signs) {
                        *rhs += y * sign.re;
                    }
                }
            }
        }
    }

    // Complex symmetric LDL^T with the forward solve fused into each pivot.
    // The ordering depends only on the internal pattern, never on port fanout.
    let replay = complete && plan.complete;
    let mut order = if replay {
        MinDegreeQueue::default()
    } else {
        plan.ids.clear();
        MinDegreeQueue::build(&graph, fixed)
    };

    let mut star = Vec::new();
    loop {
        let k = if replay {
            let Some(&k) = plan.ids.get(stats.pivots) else {
                break;
            };
            k
        } else if let Some(k) = order.pop(&graph) {
            plan.ids.push(k);
            k
        } else {
            break;
        };
        let idx = k as usize;
        const MAX_LIVE: usize = 8 * 1024 * 1024;
        const MAX_FACTORS: usize = 32 * 1024 * 1024;
        star.clear();
        let start = if reuse {
            let column = factors.column(stats.pivots);
            star.extend(
                factors.entries[column.clone()]
                    .iter()
                    .map(|&(i, y)| (i, y, 0)),
            );
            column.start
        } else {
            let row = graph[idx].take().unwrap();
            let d = row.len();
            let start = factors.entries.len();
            // Bound actual internal fill and saved multipliers independently.
            if d as u64 * d.saturating_sub(1) as u64 / 2 > MAX_LIVE as u64
                || start + d > MAX_FACTORS
            {
                return Err(error("TICER internal factor fill exceeds storage budget"));
            }
            live -= d;
            factors.starts.push(start);
            for (i, y) in row.into_entries() {
                let other = graph[i as usize].as_mut().unwrap();
                star.push((i, y, other.len()));
                other.remove(k);
            }
            start
        };
        let d = star.len();
        stats.pivots += 1;
        stats.max_degree = stats.max_degree.max(d);
        stats.nnz_lu += 2 * (1 + d);
        let boundary = shunt[idx];
        let pivot = star.iter().fold(boundary, |sum, &(_, y, _)| sum + y);
        if d == 0 && pivot == ZERO && v[idx] == [ZERO; K] {
            // Last node of an island disconnected from every fixed node.
            continue;
        }
        if !pivot.is_finite() || pivot == ZERO {
            return Err(error("invalid TICER internal pivot"));
        }
        let rhs = v[idx];
        v[idx] = rhs.map(|y| y / pivot);
        for (pos, &(i, y, _)) in star.iter().enumerate() {
            let a = i as usize;
            let weight = y / pivot;
            if reuse {
                factors.entries[start + pos].1 = weight;
            } else {
                factors.entries.push((i, weight));
            }
            shunt[a] += weight * boundary;
            for (dest, source) in v[a].iter_mut().zip(rhs) {
                *dest += weight * source;
            }
        }
        for (pos, &(i, _, _)) in star.iter().enumerate() {
            let weight = factors.entries[start + pos].1;
            for &(j, y, _) in &star[pos + 1..] {
                if reuse {
                    factors.add(i, j, weight * y);
                    continue;
                }
                let old = graph[i as usize].as_ref().unwrap().get(j);
                live += usize::from(old.is_none());
                if live > MAX_LIVE {
                    return Err(error("TICER internal factor fill exceeds storage budget"));
                }
                put(&mut graph, i, j, old.unwrap_or_default() + weight * y);
            }
        }
        if !replay {
            order.update(&graph, fixed, &star);
        }
    }
    plan.complete = complete;
    if !plan.measured {
        plan.stats = stats;
        plan.measured = true;
    }
    let mut end = factors.entries.len();
    for (&k, &start) in plan.ids.iter().zip(&factors.starts).rev() {
        let mut voltage = v[k as usize];
        for &(i, w) in &factors.entries[start..end] {
            for (out, x) in voltage.iter_mut().zip(v[i as usize]) {
                *out += w * x;
            }
        }
        if !voltage.iter().all(|x| x.is_finite()) {
            return Err(error("nonfinite TICER internal voltage"));
        }
        v[k as usize] = voltage;
        end = start;
    }
    // Bound the extra storage retained while checking the other network.
    // Large factorizations still reuse the minimum-degree ordering alone.
    if complete && fixed.len() <= 1 << 20 && factors.entries.capacity() <= 1 << 20 {
        if !reuse {
            factors.rank.resize(fixed.len(), u32::MAX);
            for (rank, &i) in plan.ids.iter().enumerate() {
                factors.rank[i as usize] = rank as u32;
            }
        }
        plan.probes = Some(factors);
    }
    // Sign-align each current to its own port drive so that the diagonal
    // always enters with coefficient +1 and mutual terms with either sign.
    let mut currents = vec![[ZERO; K]; count];
    for &(i, j, b) in edges {
        if i == j {
            continue;
        }
        let y = Y::new(b.g, omega * b.c);
        for (p, q) in [(i as usize, j as usize), (j as usize, i as usize)] {
            if let Some(rank) = port[p] {
                for (lane, out) in currents[rank].iter_mut().enumerate() {
                    *out += y * ((v[p][lane] - v[q][lane]) * v[p][lane].re);
                }
            }
        }
    }
    Ok(currents)
}

// With one significant mutual term the two extrema are D +/- M, giving
// the diagonal and mutual magnitude exactly. With several, the half-span
// estimates their combined effect. Keep the worst row, so a weak terminal
// cannot be hidden by high-admittance ports elsewhere in the network.
fn magnitudes(row: Block) -> Result<(f64, f64)> {
    let mut lo = row[0];
    let mut hi = lo;
    for y in row {
        if !y.is_finite() {
            return Err(error("nonfinite TICER probe response"));
        }
        lo.re = lo.re.min(y.re);
        lo.im = lo.im.min(y.im);
        hi.re = hi.re.max(y.re);
        hi.im = hi.im.max(y.im);
    }
    let center = Y::new(lo.re.midpoint(hi.re), lo.im.midpoint(hi.im));
    let span = Y::new(hi.re.midpoint(-lo.re), hi.im.midpoint(-lo.im));
    Ok((center.abs(), span.abs()))
}

pub(super) fn compare(old: &[Block], new: &[Block]) -> Result<(f64, f64)> {
    let mut delta = 0_f64;
    let mut relative = 0_f64;
    for (a, b) in old.iter().zip(new) {
        let (reference, _) = magnitudes(*a)?;
        let (diag, mutual) = magnitudes(std::array::from_fn(|i| a[i] - b[i]))?;
        let difference = diag.max(mutual);
        if !reference.is_finite() || !difference.is_finite() {
            return Err(error("nonfinite TICER probe magnitude"));
        }
        delta = delta.max(difference);
        if difference > 0. {
            relative = relative.max(difference / reference);
        }
    }
    // Allow 1% headroom for estimation error near the cutoff. This is
    // empirical (see the fan and chain oracles), not a worst-case bound.
    Ok((delta, relative * 1.01))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ticer::Branch;

    #[test]
    fn packed_columns_match_fresh_pivots_across_underflow() -> Result<()> {
        let fixed = [true, false, false, false, false, true];
        let mut edges = Vec::new();
        for (i, j) in [(0, 3), (3, 1), (1, 3), (1, 4), (4, 2), (2, 5)] {
            edges.push((
                i,
                j,
                Branch {
                    g: 0.123 * f64::from(i + 1),
                    c: 1.23e-6,
                },
            ));
        }
        edges.push((
            2,
            3,
            Branch {
                g: 0.,
                c: f64::from_bits(1),
            },
        ));
        let mut plan = Order::default();
        for hz in [1., 1e5, 0.001, 10., 1e7] {
            let actual = response(&edges, &fixed, None, hz, &mut plan)?;
            let fresh = response(&edges, &fixed, None, hz, &mut Order::default())?;
            assert_eq!(plan.probes.is_some(), hz != 0.001);
            for (a, b) in actual.iter().flatten().zip(fresh.iter().flatten()) {
                assert_eq!(
                    (a.re.to_bits(), a.im.to_bits()),
                    (b.re.to_bits(), b.im.to_bits())
                );
            }
        }
        Ok(())
    }

    #[test]
    fn block_currents_match_exact_schur_products_through_fill_and_replay() -> Result<()> {
        // A loop with parallel edges, a direct port coupling and a detached
        // island. Ground is last so the signal ranks also index the oracle.
        let mut edges = Vec::new();
        for (i, j) in [
            (0, 4),
            (0, 1),
            (1, 5),
            (2, 6),
            (3, 7),
            (4, 5),
            (5, 6),
            (6, 7),
            (7, 4),
            (5, 4),
            (5, 8),
            (9, 10),
        ] {
            edges.push((
                i,
                j,
                Branch {
                    g: 0.1 * f64::from(i + 1),
                    c: 1e-10 * f64::from(j + 1),
                },
            ));
        }
        let mut fixed = [false; 11];
        fixed[..4].fill(true);
        for ground in [None, Some(8)] {
            fixed[8] = ground.is_some();
            let mut plan = Order::default();
            for hz in [1e6, 1e9] {
                let actual = response(&edges, &fixed, ground, hz, &mut plan)?;
                let (_, entries) =
                    super::super::response(&edges, &fixed, ground, hz, &mut Order::default())?;
                let mut expected = [[ZERO; K]; 4];
                for ((i, j), y) in entries {
                    let (i, j) = (i as usize, j as usize);
                    for (lane, (a, b)) in drive(i).into_iter().zip(drive(j)).enumerate() {
                        let current = y * (a.re * b.re);
                        expected[i][lane] += current;
                        if i != j {
                            expected[j][lane] += current;
                        }
                    }
                }
                for (a, b) in actual.iter().flatten().zip(expected.iter().flatten()) {
                    assert!((*a - *b).abs() < 1e-13, "{hz} Hz: {a:?} vs {b:?}");
                }
                let mut broken = edges.clone();
                broken.remove(1);
                let candidate = response(&broken, &fixed, ground, hz, &mut Order::default())?;
                assert!(compare(&actual, &candidate)?.1 > 0.01);
            }
        }
        Ok(())
    }
}
