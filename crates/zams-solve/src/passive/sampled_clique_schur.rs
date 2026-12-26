//! Opt-in, port-only RC approximation using sampled star-mesh elimination.
//!
//! The returned TICER branches are a constructive PSD factorization of both
//! nodal matrices. Each contributes a nonnegative multiple of (e_i-e_j)(e_i-e_j)ᵀ,
//! taking the reference vector to be zero. Floating ports can have zero modes.
//! A general dynamic Schur complement has poles. Even with exact cliques,
//! replacing it by a linear pencil needs the separate [Reduction::certify] check.

use crate::linear::complex_ldl::{ComplexLdlWorkspace, ComplexSymPlan};
use crate::linear::parallel_jobs;
use crate::noise::{mix, normal};
use crate::sparse_lu::{ordering, CscPattern};
use crate::ticer::{Branch, Edge, MAX_RECORDS};
use crate::{error, Complex64 as C, Result};
use std::collections::BTreeMap;
use std::sync::Arc;

#[derive(Clone, Copy, Debug)]
pub struct CliqueOptions {
    pub seed: u64,
    /// Enumerate all pairs through this many non-reference neighbors.
    pub exact_degree: usize,
    /// Larger stars spend at most (degree - 1) times this many pairs.
    /// One per lighter arm preserves local connectivity. Allocate the
    /// remainder by relative G and C, evaluating small strata exactly.
    pub samples_per_spoke: usize,
}

impl Default for CliqueOptions {
    fn default() -> Self {
        Self {
            seed: 43,
            exact_degree: 8,
            samples_per_spoke: 5,
        }
    }
}

#[derive(Clone, Copy, Debug)]
pub struct PencilOptions {
    /// Positive angular frequency endpoints in radians per second.
    pub omega_min: f64,
    pub omega_max: f64,
    /// Number of log-spaced points including both endpoints. DC is additional.
    pub points: usize,
    pub probes: usize,
    pub power_iters: usize,
    pub seed: u64,
    pub rtol: f64,
    pub threads: usize,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum PencilCertStatus {
    Certified,
    ExceededBudget,
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PencilPoint {
    pub omega: f64,
    /// Ratio of the two power estimates, in operator 2-norm.
    pub relative_error: f64,
    /// Randomized upper bound for the ratio used to test the budget.
    pub upper_bound: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Passivity {
    pub min_diag: Branch,
    /// Includes implicit zeros.
    pub max_off_diagonal: Branch,
}

#[derive(Debug, PartialEq)]
pub struct PencilCertificate {
    pub status: PencilCertStatus,
    pub points: Vec<PencilPoint>,
    /// Point with the largest upper bound, breaking ties in grid order.
    pub worst: PencilPoint,
    pub passivity: Passivity,
    pub compression_ratio: f64,
}

#[derive(Debug)]
pub struct Reduction<'a> {
    /// Parallel edges merged, with the original TICER node IDs.
    pub edges: Vec<Edge>,
    pub sampled_stars: usize,
    /// Structural undirected edges of the exact G+C Schur pattern, including shunts.
    pub exact_schur_edges: u64,
    original: &'a [Edge],
    rank: Vec<usize>,
    interior: usize,
    dc_open: bool,
}

type Row = BTreeMap<usize, Branch>;

fn accumulate(row: &mut Row, j: usize, b: Branch) -> Result<()> {
    if b != Branch::default() {
        let v = row.entry(j).or_default();
        v.g += b.g;
        v.c += b.c;
        if !v.g.is_finite() || !v.c.is_finite() {
            return Err(error("RC branch overflow"));
        }
    }
    Ok(())
}

fn add(rows: &mut [Row], i: usize, j: usize, b: Branch) -> Result<()> {
    if i == j {
        return Ok(());
    }
    accumulate(&mut rows[i.min(j)], i.max(j), b)
}

// An interior connected component induces exactly one structural clique on
// its boundary. Count the union one row at a time, without storing the pairs.
fn schur_edges(rows: &[Row], n: usize) -> u64 {
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    let mut parent: Vec<_> = (0..n).collect();
    for (i, row) in rows[..n].iter().enumerate() {
        let a = root(&mut parent, i);
        for (&j, _) in row.range(..n) {
            let b = root(&mut parent, j);
            parent[b] = a;
        }
    }
    let mut groups = vec![Vec::new(); n];
    for (i, row) in rows[..n].iter().enumerate() {
        groups[root(&mut parent, i)].extend(row.range(n..).map(|(&j, _)| j - n));
    }
    let mut members = vec![Vec::new(); rows.len() - n];
    for (id, group) in groups.iter_mut().enumerate() {
        group.sort_unstable();
        group.dedup();
        for (k, &i) in group.iter().enumerate() {
            if k + 1 < group.len() {
                members[i].push((id, k + 1));
            }
        }
    }
    let mut seen = vec![usize::MAX; members.len()];
    let mut count = 0u64;
    for (i, sets) in members.iter().enumerate() {
        let direct = &rows[n + i];
        if let &[(id, start)] = sets.as_slice() {
            let others = &groups[id][start..];
            count += others.len() as u64;
            count += direct
                .keys()
                .filter(|&&j| others.binary_search(&(j - n)).is_err())
                .count() as u64;
        } else {
            for j in direct.keys().map(|j| j - n).chain(
                sets.iter()
                    .flat_map(|&(id, start)| groups[id][start..].iter().copied()),
            ) {
                if seen[j] != i {
                    seen[j] = i;
                    count += 1;
                }
            }
        }
    }
    count
}

// A two-arm series RC pair has derivative (gj² ci + gi² cj)/(gi+gj)².
// Weight it by (gi+gj)/S to define a positive multi-arm clique. This is
// exact for proportional arms, transfers a pure coupling ci by gj/S and
// avoids negative mutual capacitors from differentiating a shunted star.
// Here a is the lighter arm and weight = (gj/S) / (draws * probability).
fn pair(a: Branch, b: Branch, weight: f64) -> Result<Branch> {
    let r = a.g / b.g;
    let g = a.g * weight;
    let c = (a.c + r * (r * b.c)) * (weight / (1. + r));
    if a.g > 0. && g == 0. {
        return Err(error("RC conductance fill underflow"));
    }
    Ok(Branch { g, c })
}

fn uniform(key: u64) -> f64 {
    (mix(key) >> 11) as f64 / (1u64 << 53) as f64
}

fn importance(b: Branch, g: f64, c: f64) -> f64 {
    (if g > 0. { b.g / g } else { 0. }) + if c > 0. { b.c / c } else { 0. }
}

// Several stars can reach the same port. Bound their combined sampled
// fill online. Keep the heaviest entries exactly and systematically
// resample the tail with probability proportional to its RC importance.
// Shunts, original port edges and small exact stars bypass this reservoir.
fn compact(row: &mut Row, limit: usize, key: u64) -> Result<()> {
    if row.len() <= limit {
        return Ok(());
    }
    let g: f64 = row.values().map(|b| b.g).sum();
    let c: f64 = row.values().map(|b| b.c).sum();
    if !g.is_finite() || !c.is_finite() {
        return Err(error("sampled port diagonal overflow"));
    }
    let mut list: Vec<_> = std::mem::take(row)
        .into_iter()
        .map(|(i, b)| (i, b, importance(b, g, c)))
        .collect();
    list.sort_unstable_by(|a, b| b.2.total_cmp(&a.2).then(a.0.cmp(&b.0)));
    // Include with certainty each branch larger than one remaining stratum.
    let mut total: f64 = list[limit..].iter().map(|entry| entry.2).sum();
    let mut cutoff = limit;
    while cutoff > 0 && list[cutoff - 1].2 * ((limit - cutoff) as f64) < total {
        cutoff -= 1;
        total += list[cutoff].2;
    }
    let (heavy, tail) = list.split_at(cutoff);
    row.extend(heavy.iter().map(|&(i, b, _)| (i, b)));
    let draws = limit - heavy.len();
    let slice = total / draws as f64;
    if !slice.is_normal() {
        return Err(error("unrepresentable RC importance"));
    }
    let offset = uniform(key);
    let mut k = 0;
    let mut end = tail[k].2;
    for t in 0..draws {
        let x = slice * (t as f64 + offset);
        while end <= x && k + 1 < tail.len() {
            k += 1;
            end += tail[k].2;
        }
        let (j, b, mass) = tail[k];
        let y = row.entry(j).or_default();
        y.g += b.g * (slice / mass);
        y.c += b.c * (slice / mass);
        if !y.g.is_finite() || !y.c.is_finite() || (b.g > 0. && y.g == 0.) {
            return Err(error("unrepresentable sampled port edge"));
        }
    }
    Ok(())
}

fn eliminate(
    rows: &mut [Row],
    fill: &mut [Row],
    step: usize,
    limit: usize,
    options: CliqueOptions,
) -> Result<bool> {
    let n = rows.len() - 1 - fill.len();
    let ground = rows.len() - 1;
    let mut row = std::mem::take(&mut rows[step]);
    let shunt = row.remove(&ground).unwrap_or_default();
    let mut star: Vec<_> = row.into_iter().collect();
    star.sort_unstable_by(|(i, a), (j, b)| b.g.total_cmp(&a.g).then(i.cmp(j)));
    let mut sum = 0.;
    let prefix: Vec<_> = star
        .iter()
        .map(|(_, b)| {
            sum += b.g;
            sum
        })
        .collect();
    let total = sum + shunt.g;
    if !(total.is_finite() && total > 0.) {
        return Err(error("missing or nonfinite DC pivot in RC star"));
    }
    if sum == 0. {
        // A node tied only to the reference at DC is a return for its couplings.
        for (i, b) in star {
            add(rows, i, ground, b)?;
        }
        return Ok(false);
    }
    // Ground arms are never sampled. Carry common-mode charge with the
    // normalized non-ground weights, so sum_i C_i0 is invariant. Terminal
    // conductance shunts are supplied independently by the exact DC solve.
    let sampled = star.len() > options.exact_degree && star.len() > 2;
    let key = mix(options.seed ^ mix(step as u64));
    let mut extra = (options.samples_per_spoke - 1) * star.len().saturating_sub(1);
    let c_sum: f64 = star.iter().map(|(_, b)| b.c).sum();
    if !(c_sum + shunt.c).is_finite() {
        return Err(error("RC star capacitance overflow"));
    }
    let mut mass = 0.;
    let mut tail = vec![0.; star.len()];
    for (k, &(i, a)) in star.iter().enumerate().rev() {
        mass += importance(a, sum, c_sum);
        tail[k] = mass;
        let g = if i < n { shunt.g * (a.g / total) } else { 0. };
        let c = shunt.c * (a.g / sum);
        add(rows, i, ground, Branch { g, c })?;
    }
    let mut sample = 0u64;
    for (k, &(i, a)) in star.iter().enumerate().skip(1) {
        let mut emit = |j: usize, b| {
            if sampled && i >= n && j >= n {
                // Charge each sample to its lighter endpoint. Even a hub
                // spanning every port then needs no second sampling pass.
                accumulate(&mut fill[i - n], j - n, b)
            } else {
                add(rows, i, j, b)
            }
        };
        let budget = (extra as f64 * (importance(a, sum, c_sum) / tail[k])) as usize;
        let draws = 1 + budget.min(k - 1).min(extra);
        extra -= draws - 1;
        if !sampled || (draws == k && k + 1 < star.len()) {
            for &(j, b) in &star[..k] {
                if b.g > 0. {
                    emit(j, pair(a, b, b.g / total)?)?;
                }
            }
            continue;
        }
        // One stratified sample per stratum of the heavier neighbors' CDF.
        // P(j) = gj / prefix. The expected sum for (i,j) is gi gj/S.
        // Each conducting arm has a path to the heaviest, even at one draw.
        let mass = prefix[k - 1];
        let weight = (mass / total) / draws as f64;
        for t in 0..draws {
            let u = uniform(key ^ sample);
            sample += 1;
            let x = mass * ((t as f64 + u) / draws as f64);
            let pos = prefix[..k].partition_point(|&v| v < x);
            let (j, b) = star[pos];
            emit(j, pair(a, b, weight)?)?;
        }
    }
    for (i, _) in star {
        if i >= n && fill[i - n].len() > 4 * limit {
            compact(&mut fill[i - n], limit, !key ^ mix(i as u64))?;
        }
    }
    Ok(sampled)
}

/// Eliminate interiors in ascending node ID. Ports and ground must be
/// distinct. Each interior needs a DC path to a fixed node. Parallel
/// input branches are summed in input order. All values use SI units.
/// Each port contributes at most max(3 ceil(log2 p), 2 samples_per_spoke)
/// sampled mutuals in addition to original branches and exact low-degree fill.
pub fn reduce<'a>(
    nodes: usize,
    input: &'a [Edge],
    ports: &[u32],
    ground: u32,
    options: CliqueOptions,
) -> Result<Reduction<'a>> {
    if nodes.saturating_add(input.len()) > MAX_RECORDS
        || ports.is_empty()
        || ports.len() >= nodes
        || !(1..=MAX_RECORDS).contains(&options.samples_per_spoke)
    {
        return Err(error("invalid sampled RC dimensions or sample count"));
    }
    let interior = nodes - ports.len() - 1;
    let mut rank = vec![usize::MAX; nodes];
    for (k, &id) in ports.iter().chain([&ground]).enumerate() {
        if id as usize >= nodes || rank[id as usize] != usize::MAX {
            return Err(error("invalid or duplicate RC terminal"));
        }
        rank[id as usize] = interior + k;
    }
    for (i, slot) in rank.iter_mut().filter(|v| **v == usize::MAX).enumerate() {
        *slot = i;
    }
    // Only store the forward half. Each pivot owns its entire live star.
    let mut rows = vec![Row::new(); nodes];
    for &(i, j, b) in input {
        b.validate(i, j, nodes)?;
        add(&mut rows, rank[i as usize], rank[j as usize], b)?;
    }
    let exact_schur_edges = schur_edges(&rows, interior);
    let mut result = Reduction {
        edges: Vec::new(),
        sampled_stars: 0,
        exact_schur_edges,
        original: input,
        rank,
        interior,
        dc_open: false,
    };
    if rows[..interior]
        .iter()
        .any(|r| r.get(&(nodes - 1)).is_some_and(|b| b.g > 0.))
    {
        Pencil::new(&result)?.dc_shunts(&mut rows)?;
    }
    let limit =
        (3 * ports.len().next_power_of_two().ilog2() as usize).max(2 * options.samples_per_spoke);
    let mut fill = vec![Row::new(); ports.len()];
    for step in 0..interior {
        result.sampled_stars += usize::from(eliminate(&mut rows, &mut fill, step, limit, options)?);
    }
    result.dc_open = rows[interior..]
        .iter()
        .chain(&fill)
        .all(|r| r.values().all(|b| b.g == 0.));
    for (i, mut row) in fill.into_iter().enumerate() {
        compact(&mut row, limit, mix(!options.seed ^ i as u64))?;
        for (j, b) in row {
            add(&mut rows, interior + i, interior + j, b)?;
        }
    }
    let id = |k: usize| ports.get(k - interior).copied().unwrap_or(ground);
    for (i, row) in rows.into_iter().enumerate().skip(interior) {
        for (j, b) in row {
            let (a, z) = (id(i), id(j));
            result.edges.push((a.min(z), a.max(z), b));
        }
    }
    result.edges.sort_unstable_by_key(|&(i, j, _)| (i, j));
    Ok(result)
}

// Interior first (AMD for the independent direct solves only), then ports
// in caller order and a final zero-voltage reference. Never form Ypp's fill.
type Stamp = (usize, usize, Branch);
struct Pencil {
    plan: Arc<ComplexSymPlan>,
    values: Vec<Branch>,
    border: Vec<Stamp>,
}

fn admittance(b: Branch, omega: f64) -> C {
    let im = omega * b.c;
    if im == 0. && omega != 0. && b.c != 0. {
        return C::new(f64::NAN, f64::NAN);
    }
    C::new(b.g, im)
}

impl Pencil {
    fn new(model: &Reduction<'_>) -> Result<Self> {
        let n = model.interior;
        let mut border = Vec::new();
        let mut internal = Vec::new();
        let mut diag = vec![Branch::default(); n];
        for &(a, b, y) in model.original {
            if a == b || y == Branch::default() {
                continue;
            }
            let (i, j) = model.ends(a, b);
            for k in [i, j] {
                if k < n {
                    diag[k].g += y.g;
                    diag[k].c += y.c;
                }
            }
            if j < n {
                internal.push((i, j, y));
            } else {
                border.push((i, j, y));
            }
        }
        let pattern: Vec<_> = internal.iter().map(|&(i, j, _)| (i, j, 1.)).collect();
        let mut perm: Vec<_> = (0..n).collect();
        let (graph, _) = CscPattern::from_triplets::<false>(n, &pattern);
        for (k, i) in ordering::amd(&graph, &perm).into_iter().enumerate() {
            perm[i] = k;
        }
        for (i, _, _) in &mut border {
            if *i < n {
                *i = perm[*i];
            }
        }
        let mut columns = vec![Vec::new(); n];
        for (i, j, b) in internal {
            let (u, v) = (perm[i], perm[j]);
            columns[u.max(v)].push((u.min(v), Branch { g: -b.g, c: -b.c }));
        }
        for (i, b) in diag.into_iter().enumerate() {
            columns[perm[i]].push((perm[i], b));
        }
        let mut offsets = vec![0];
        let mut indices = Vec::new();
        let mut values = Vec::new();
        for col in columns {
            for (i, b) in col {
                indices.push(i);
                values.push(b);
            }
            offsets.push(values.len());
        }
        let plan = ComplexSymPlan::build_interior(n, &offsets, &indices)
            .map_err(|_| error("invalid RC interior pattern"))?;
        Ok(Self {
            plan,
            values,
            border,
        })
    }

    fn factor(&self, omega: f64) -> Result<ComplexLdlWorkspace> {
        let values: Vec<_> = self.values.iter().map(|&b| admittance(b, omega)).collect();
        let mut ws = ComplexLdlWorkspace::new(&self.plan);
        self.plan
            .factor_into(&values, &mut ws)
            .map_err(|_| error("invalid RC interior factor"))?;
        Ok(ws)
    }

    fn solve(&self, ws: &ComplexLdlWorkspace, rhs: &mut [C]) -> Result<()> {
        self.plan
            .apply_into(ws, rhs)
            .map_err(|_| error("invalid RC interior solution"))
    }

    // Exact row sums for any number of sampled pivots. Solve for the voltage
    // DROP from a unit common drive so tiny shunts never require subtraction.
    fn dc_shunts(&self, rows: &mut [Row]) -> Result<()> {
        let ground = rows.len() - 1;
        let n = self.plan.dim();
        let mut drop = vec![C::default(); n];
        for &(i, j, b) in &self.border {
            if i < n && j == ground {
                drop[i].re += b.g;
            }
        }
        self.solve(&self.factor(0.)?, &mut drop)?;
        for &(i, j, b) in &self.border {
            if i < n && j != ground {
                let g = b.g * drop[i].re;
                if g < 0. {
                    return Err(error("negative DC transfer from reference"));
                }
                add(rows, j, ground, Branch { g, c: 0. })?;
            }
        }
        Ok(())
    }

    // V_i = -Yii^{-1} Yip X. Sum the branch currents at the ports, with
    // optional subtraction of the reduced pencil on the very same drive.
    fn apply(
        &self,
        ws: &ComplexLdlWorkspace,
        omega: f64,
        x: &[C],
        subtract: &[Stamp],
    ) -> Result<Vec<C>> {
        let n = self.plan.dim();
        let mut v = vec![C::default(); n];
        for &(i, j, b) in &self.border {
            if i < n {
                v[i] += admittance(b, omega) * x[j - n];
            }
        }
        self.solve(ws, &mut v)?;
        let mut y = vec![C::default(); x.len()];
        for &(i, j, b) in &self.border {
            let vi = if i < n { v[i] } else { x[i - n] };
            let current = admittance(b, omega) * (vi - x[j - n]);
            if i >= n {
                y[i - n] += current;
            }
            y[j - n] -= current;
        }
        for &(i, j, b) in subtract {
            let current = admittance(b, omega) * (x[i - n] - x[j - n]);
            y[i - n] -= current;
            y[j - n] += current;
        }
        *y.last_mut().unwrap() = C::default();
        Ok(y)
    }
}

fn norm(x: &[C]) -> Result<f64> {
    let squared: f64 = x.iter().map(|z| z.re * z.re + z.im * z.im).sum();
    let value = if squared.is_normal() {
        squared.sqrt()
    } else {
        x.iter().fold(0_f64, |s, z| s.hypot(z.abs()))
    };
    if !value.is_finite() {
        return Err(error("nonfinite RC probe norm"));
    }
    Ok(value)
}

// Complex-symmetric A has A* = conjugate(A). Iterating x <- conj(A x)
// thus applies (A* A)^q after 2q steps. Track the unnormalized product
// in logs for the Gaussian tail bound, including the initial drive norm.
fn power(
    mut x: Vec<C>,
    steps: usize,
    mut apply: impl FnMut(&[C]) -> Result<Vec<C>>,
) -> Result<(f64, f64)> {
    let mut scale = norm(&x)?;
    let mut log_product = scale.ln();
    for _ in 0..steps {
        for z in &mut x {
            *z = C::new(z.re / scale, -z.im / scale);
        }
        x = apply(&x)?;
        scale = norm(&x)?;
        if scale == 0. {
            return Ok((0., f64::NEG_INFINITY));
        }
        log_product += scale.ln();
    }
    Ok((scale, log_product))
}

impl Reduction<'_> {
    fn ends(&self, i: u32, j: u32) -> (usize, usize) {
        let (a, b) = (self.rank[i as usize], self.rank[j as usize]);
        (a.min(b), a.max(b))
    }

    pub fn compression_ratio(&self) -> f64 {
        if self.edges.is_empty() {
            1.
        } else {
            self.exact_schur_edges as f64 / self.edges.len() as f64
        }
    }

    fn terminals(&self) -> Result<(Passivity, Vec<Stamp>)> {
        let n = self.interior;
        let ground = self.rank.len() - 1;
        let mut diag = vec![Branch::default(); ground - n];
        let mut reduced = Vec::new();
        let mut off = Branch {
            g: f64::NEG_INFINITY,
            c: f64::NEG_INFINITY,
        };
        let mut mutual = 0;
        for &(a, b, y) in &self.edges {
            y.validate(a, b, self.rank.len())?;
            let (i, j) = self.ends(a, b);
            if i < n || i == j {
                return Err(error("invalid reduced RC terminal"));
            }
            reduced.push((i, j, y));
            if j < ground {
                off.g = off.g.max(-y.g);
                off.c = off.c.max(-y.c);
                mutual += 1;
            }
            for k in [i, j] {
                if k < ground {
                    diag[k - n].g += y.g;
                    diag[k - n].c += y.c;
                }
            }
        }
        if mutual == 0 || mutual < diag.len() * (diag.len() - 1) / 2 {
            off = Branch::default();
        }
        let mut min_diag = Branch {
            g: f64::INFINITY,
            c: f64::INFINITY,
        };
        for d in diag {
            if !d.g.is_finite() || !d.c.is_finite() {
                return Err(error("reduced RC diagonal overflow"));
            }
            min_diag.g = min_diag.g.min(d.g);
            min_diag.c = min_diag.c.min(d.c);
        }
        Ok((
            Passivity {
                min_diag,
                max_off_diagonal: off,
            },
            reduced,
        ))
    }

    /// HMT power probes of both the exact admittance and the error. For
    /// independent standard complex Gaussian drives (unit variance per
    /// component), P(|v* x| < t) <= t²/2 for any fixed unit right singular
    /// vector. Bound the largest singular value of A(A* A)^q by the largest
    /// observed product norm divided by t, then take the (2q+1)th root.
    /// The denominator uses only unit-drive lower bounds. The union bound
    /// allocates 1e-9 failure probability across this grid under the ideal
    /// Gaussian model. Fixed seeds give repeatable estimates. This check
    /// covers only grid points and excludes roundoff.
    pub fn certify(&self, options: PencilOptions) -> Result<PencilCertificate> {
        let PencilOptions {
            omega_min,
            omega_max,
            points,
            probes,
            power_iters,
            seed,
            rtol,
            threads,
        } = options;
        if !(omega_min > 0.
            && omega_max >= omega_min
            && omega_max.is_finite()
            && (1..=MAX_RECORDS).contains(&points)
            && (points == 1) == (omega_max == omega_min)
            && (1..=MAX_RECORDS).contains(&probes)
            && (1..=MAX_RECORDS).contains(&power_iters)
            && rtol >= 0.
            && rtol.is_finite()
            && (1..=20).contains(&threads))
        {
            return Err(error("invalid RC pencil grid, probes or budget"));
        }
        let (passivity, reduced) = self.terminals()?;
        let pencil = Pencil::new(self)?;
        let p = self.rank.len() - self.interior - 1;
        let mut grid = vec![PencilPoint::default(); points + 1];
        let steps = 2 * power_iters + 1;
        let log_t = (2_f64.ln() + (1e-9 / grid.len() as f64).ln() / probes as f64) / 2.;
        parallel_jobs(grid.iter_mut().enumerate(), threads, |(m, point)| {
            let omega = match m {
                0 => 0.,
                1 => omega_min,
                _ if m == points => omega_max,
                _ => (omega_min.ln()
                    + (omega_max.ln() - omega_min.ln()) * ((m - 1) as f64 / (points - 1) as f64))
                    .exp(),
            };
            if m == 0 && self.dc_open && self.edges.iter().all(|e| e.2.g == 0.) {
                return Ok(());
            }
            let ws = pencil.factor(omega)?;
            let mut reference = 0_f64;
            let mut delta = 0_f64;
            let mut product = f64::NEG_INFINITY;
            for probe in 0..probes {
                let key = mix(seed ^ 0x484d_545f_5045_4e43 ^ mix((m * probes + probe) as u64));
                let mut x: Vec<_> = (0..p as u64)
                    .map(|i| C::new(normal(key ^ (2 * i)), normal(key ^ (2 * i + 1))))
                    .collect();
                x.push(C::default());
                let (r, _) = power(x.clone(), steps, |u| pencil.apply(&ws, omega, u, &[]))?;
                let (d, l) = power(x, steps, |u| pencil.apply(&ws, omega, u, &reduced))?;
                reference = reference.max(r);
                delta = delta.max(d);
                product = product.max(l);
            }
            point.omega = omega;
            if reference > 0. {
                point.relative_error = delta / reference;
                point.upper_bound = point
                    .relative_error
                    .max(((product - log_t) / steps as f64 - reference.ln()).exp());
            } else if delta != 0. {
                point.relative_error = f64::INFINITY;
                point.upper_bound = f64::INFINITY;
            }
            Ok(())
        })?;
        let mut worst = grid[0];
        for &point in &grid[1..] {
            if point.upper_bound > worst.upper_bound {
                worst = point;
            }
        }
        let status = if worst.upper_bound <= rtol {
            PencilCertStatus::Certified
        } else {
            PencilCertStatus::ExceededBudget
        };
        Ok(PencilCertificate {
            status,
            points: grid,
            worst,
            passivity,
            compression_ratio: self.compression_ratio(),
        })
    }
}
