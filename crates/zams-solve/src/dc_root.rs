//! Unlimited DC endpoint verification. All matrices here are sparse and
//! private to the audit. No continuation stamp or Newton LU is reused.
use super::*;
use crate::detmath;
use crate::sparse_lu::{CscPattern, GpLu, SparseLuBackend};
use circuit_components::Components;
use voltage_forest::VoltageForest;

const MAX_OPEN: usize = 64;
// Inverse seconds, deliberately independent of any integration settings.
const PENCIL_RATES: [f64; 2] = [1., 1e9];
pub(super) type Check<T> = std::result::Result<T, &'static str>;

#[derive(Debug, Default)]
pub(super) struct Report {
    pub open: usize,
    pub index_two: bool,
}

// A plan is valid only for this exact nonzero pattern. Numeric zeros
// created by equilibration still occupy their original slots.
#[derive(Clone)]
struct RankPlan {
    offsets: Vec<usize>,
    columns: Vec<usize>,
    source: Vec<usize>, // ordered GP slot -> row-major value
    lu: GpLu,
}

type RankSlot = Option<Box<RankPlan>>;

struct ScaledRows {
    offsets: Vec<usize>,
    columns: Vec<usize>,
    values: Vec<f64>,
    col: Vec<f64>,
}

impl ScaledRows {
    // Scale both sides of each equation, then equilibrate columns. In
    // particular a femtosiemens diagonal is a unit pivot in its own row.
    fn new<I: Iterator<Item = (usize, f64)>>(
        scales: &mut [f64],
        nnz: usize,
        row: impl Fn(usize) -> I,
    ) -> Check<Self> {
        let n = scales.len();
        let mut col = vec![0_f64; n];
        let mut values = Vec::with_capacity(nnz);
        let mut columns = Vec::with_capacity(nnz);
        let mut offsets = Vec::with_capacity(n + 1);
        offsets.push(0);
        for (i, scale) in scales.iter_mut().enumerate() {
            let start = values.len();
            *scale = 0.;
            for (j, v) in row(i) {
                if v != 0. {
                    *scale = scale.max(v.abs());
                    columns.push(j);
                    values.push(v);
                }
            }
            if !scale.is_finite() || *scale == 0. {
                return Err("deficient DC row");
            }
            for (&j, v) in columns[start..].iter().zip(&mut values[start..]) {
                *v /= *scale;
                col[j] = col[j].max(v.abs());
            }
            offsets.push(values.len());
        }
        Ok(Self {
            offsets,
            columns,
            values,
            col,
        })
    }

    // Sufficient certificate on the actual equilibrated stamp. Require
    // unit diagonals (so column scaling is the identity) and find positive
    // row weights making every column strictly diagonally dominant. The
    // averaging sweeps just propose weights, never a rank decision.
    fn dominant(&self, weights: &mut [f64]) -> bool {
        let n = weights.len();
        for (i, r) in self.offsets.windows(2).enumerate() {
            let mut slots = r[0]..r[1];
            if !self.columns[slots.clone()].windows(2).all(|p| p[0] < p[1])
                || !slots.any(|s| self.columns[s] == i && self.values[s].abs() == 1.)
            {
                return false;
            }
        }
        // GP's matching is then the diagonal, in any symmetric AMD
        // order. With 1 <= w <= 8 a dominant pivot passes the 0.1 test.
        // Each earlier elimination consumes w[p]*|u| and redistributes
        // at most that mass, since sum_i w[i]*|L[i,p]| <= w[p].
        // This preserves the diagonal margin as well as bounding growth.
        const MAX: f64 = 8.;
        const { assert!(MAX * crate::policy::LU_PIVOT_TOL < 1.) };
        // Weighted column 1-norm starts below 16. While below 17,
        // rounding the products costs <= 17 eps in that norm, and
        // subtraction <= 35 eps (plus negligible subnormal terms).
        // Allow 128 eps per elimination and another 128*n eps for
        // scaling, summing the input and rounding the L divisions. This
        // keeps the norm below 17 and the margin positive by induction.
        let margin = 256. * f64::EPSILON * n as f64;
        if margin >= 1. {
            return false;
        }
        let peak = weights.iter().copied().fold(0., f64::max);
        for w in weights.iter_mut() {
            *w = (MAX * (*w / peak)).max(1.);
        }
        let mut off = vec![0.; n];
        for _ in 0..8 {
            off.fill(0.);
            for (i, (&w, r)) in weights.iter().zip(self.offsets.windows(2)).enumerate() {
                for s in r[0]..r[1] {
                    let j = self.columns[s];
                    if j != i {
                        off[j] += w * self.values[s].abs();
                    }
                }
            }
            if weights.iter().zip(&off).all(|(&w, &v)| w > v + margin) {
                return true;
            }
            for (w, &v) in weights.iter_mut().zip(&off) {
                *w = (0.5 * (*w + v)).clamp(1., MAX);
            }
        }
        false
    }

    fn matches(&self, plan: &RankSlot) -> bool {
        plan.as_ref()
            .is_some_and(|p| p.offsets == self.offsets && p.columns == self.columns)
    }

    fn factor(self, plan: &mut RankSlot) -> Check<Vec<f64>> {
        let matches = self.matches(plan);
        let Self {
            offsets,
            columns,
            values,
            col,
        } = self;
        // A cancellation can remove a different coordinate at each rate.
        // Compare the entire unscaled nonzero pattern, even for equal nnz.
        if !matches {
            *plan = None;
            let map = CscPattern::from_csr(col.len(), &offsets, &columns)
                .map_err(|_| "invalid DC pattern")?;
            let lu = GpLu::analyze(&map.pattern).map_err(|_| "structurally deficient DC matrix")?;
            let mut source = vec![0; values.len()];
            for (s, &slot) in map.csr_to_csc.iter().enumerate() {
                source[lu.symbolic.scatter[slot]] = s;
            }
            *plan = Some(Box::new(RankPlan {
                offsets,
                columns,
                source,
                lu,
            }));
        }
        let RankPlan {
            columns,
            source,
            lu,
            ..
        } = plan.as_deref_mut().unwrap();
        // Stage zero requires the fresh pivot including tie breaking. GP
        // compares input bits and the L dependencies of every column,
        // rechecks recovered pivots and repivots the first differing suffix.
        lu.update_stage(0, |slot| {
            let s = source[slot];
            values[s] / col[columns[s]]
        })
        .map_err(|_| "singular DC pivot")?;
        Ok(col)
    }
}

#[cfg(test)]
fn solve(a: &Matrix, rhs: &mut [f64]) -> Check<()> {
    solve_rows(rhs, a.nnz(), |i| a.row(i).iter().copied(), &mut None)
}

fn solve_rows<I: Iterator<Item = (usize, f64)>>(
    rhs: &mut [f64],
    nnz: usize,
    row: impl Fn(usize) -> I,
    plan: &mut RankSlot,
) -> Check<()> {
    let n = rhs.len();
    if n == 0 {
        return Ok(());
    }
    let mut work = vec![0.; n];
    let a = ScaledRows::new(&mut work, nnz, row)?;
    for (b, s) in rhs.iter_mut().zip(&work) {
        *b /= s;
    }
    // A projected rank check may already have factored this exact
    // Jacobian. Never displace it with a different correction pattern.
    let mut local = None;
    let plan = if plan.is_some() && !a.matches(plan) {
        &mut local
    } else {
        plan
    };
    let col = a.factor(plan)?;
    SparseLuBackend::solve(&plan.as_ref().unwrap().lu, rhs, &mut work);
    for (d, s) in rhs.iter_mut().zip(col) {
        *d /= s;
        if !d.is_finite() {
            return Err("non-finite DC correction");
        }
    }
    Ok(())
}

#[cfg(test)]
#[derive(Default, Clone, Copy, PartialEq, Eq)]
enum Reference {
    #[default]
    Off,
    Fresh,
    Base,
}

// Charge logical rank probes, including unsuccessful trials, to the same
// deterministic allowance as continuation. Ordinary audits have no limit.
#[derive(Default)]
pub(super) struct Budget {
    pub remaining: u64,
    // Preserve the full MC64 diagnostic separately from descriptor warnings.
    pub(super) certify_blocks: bool,
    pub(super) reduced: bool,
    pub(super) rank_log: crate::sparse_lu::RankLog,
    pub(super) block_failure: Option<AmsError>,
    // A one-shot audit needs only one plan. During a sweep or PTC,
    // compare each rate to the same rate at the preceding endpoint:
    // switching rates can change every column of a passive network.
    direct: RankSlot,
    rates: Option<[RankSlot; PENCIL_RATES.len()]>,
    #[cfg(test)]
    reference: Reference,
    #[cfg(test)]
    factors: usize,
}

impl std::fmt::Debug for Budget {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("Budget")
            .field("remaining", &self.remaining)
            .finish_non_exhaustive()
    }
}

impl Budget {
    pub(super) fn new(remaining: u64) -> Self {
        Self {
            remaining,
            ..Self::default()
        }
    }

    pub(super) fn restart(&mut self, remaining: u64) {
        self.remaining = remaining;
        self.rates.get_or_insert_default();
    }

    fn recheck_rank(&mut self, live: &Matrix) {
        self.block_failure = crate::linear::observe_live_rank(
            live,
            crate::linear::RankPolicy::Strict,
            Some(&self.rank_log),
        )
        .err();
        // An alternative rank proof always requires a clean correction.
        self.reduced |= self.block_failure.is_none();
    }

    // Only conditioning failures may be reconsidered using summed
    // contact rows. A weak supply tie can disappear into a singleton
    // after that transformation, losing the original conductance scale.
    fn retry_access_rank(
        &mut self,
        live: &Matrix,
        pairs: impl IntoIterator<Item = (usize, usize)>,
    ) {
        if self.block_failure.is_none() {
            return;
        }
        let mut eligible = false;
        for probe in self.rank_log.get_mut().unwrap().iter() {
            if let Some(reason) = probe.failure {
                if !matches!(reason, RankFailure::Conditioning)
                    || !probe.weak_rank
                    || probe.weak_tie
                    || probe.unresolved_cut
                    || probe.grounded
                    || probe.wire
                {
                    return;
                }
                eligible = true;
            }
        }
        if eligible {
            if let Some((a, _)) = access_kcl_rows(live, &vec![0.; live.dim()], pairs) {
                self.recheck_rank(&a);
            }
        }
    }

    fn reserve(&mut self) -> Check<()> {
        self.remaining = self
            .remaining
            .checked_sub(1)
            .ok_or("PTC factorization budget exhausted")?;
        Ok(())
    }

    fn reserve_rank(&mut self, dim: usize) -> Check<()> {
        if dim > 1 {
            self.reserve()?;
        }
        Ok(())
    }

    fn full_rank(&mut self, a: &Matrix) -> Check<bool> {
        self.rank_rows(a.dim(), a.nnz(), |i| a.row(i).iter().copied(), None)
    }

    fn rank_rows<I: Iterator<Item = (usize, f64)>>(
        &mut self,
        n: usize,
        nnz: usize,
        row: impl Fn(usize) -> I,
        rate: Option<usize>,
    ) -> Check<bool> {
        self.reserve_rank(n)?;
        if n <= 1 {
            return Ok(n == 0 || row(0).any(|(j, v)| j == 0 && v.is_finite() && v != 0.));
        }
        let mut scales = vec![0.; n];
        let Ok(a) = ScaledRows::new(&mut scales, nnz, row) else {
            return Ok(false);
        };
        #[cfg(test)]
        if self.reference != Reference::Off {
            if self.reference == Reference::Fresh || rate.is_none_or(|k| k == 0) {
                self.direct = None;
            }
            return Ok(a
                .reference_rank(&mut self.direct, &mut self.factors)
                .is_ok());
        }
        if a.dominant(&mut scales) {
            return Ok(true);
        }
        let plan = if let (Some(k), Some(rates)) = (rate, &mut self.rates) {
            // Bootstrap the second rate with the first rate's DFS reach.
            // Each workspace owns its numeric values and pivot choices.
            if k != 0 && rates[k].is_none() && a.matches(&rates[0]) {
                rates[k] = rates[0].clone();
            }
            &mut rates[k]
        } else {
            &mut self.direct
        };
        // A successful GP factor has finite entries and nonzero pivots.
        // The zero RHS necessarily solves to zeros, including unscaling.
        #[cfg(test)]
        let skipped = plan.as_ref().map_or(0, |p| p.lu.stats.refactor_identity);
        let ok = a.factor(plan).is_ok();
        #[cfg(test)]
        if plan
            .as_ref()
            .is_some_and(|p| p.lu.stats.refactor_identity <= skipped)
        {
            self.factors += 1;
        }
        Ok(ok)
    }
}

type Row = BTreeMap<usize, f64>;

// One scattered work row. Visit columns in elimination order, but do
// arithmetic by direct index even when a pivot has considerable fill.
struct EliminationRow {
    values: Vec<Option<f64>>,
    pending: BinaryHeap<Reverse<usize>>,
}

impl EliminationRow {
    fn load(&mut self, entries: &[(usize, f64)], inverse: &[usize]) {
        assert!(self.pending.is_empty());
        for &(j, v) in entries {
            if v != 0. {
                let col = inverse[j];
                if let Some(old) = &mut self.values[col] {
                    *old += v;
                } else {
                    self.pending.push(Reverse(col));
                    self.values[col] = Some(v);
                }
            }
        }
    }

    fn subtract(&mut self, src: &[(usize, f64)], factor: f64) {
        for &(col, v) in src {
            let slot = &mut self.values[col];
            let old = slot.unwrap_or(0.);
            let next = old - factor * v;
            if next.abs() <= 32. * f64::EPSILON * old.abs() {
                // Leave cancelled slots queued in case a later pivot
                // restores them before the column is visited.
                if slot.is_some() {
                    *slot = Some(0.);
                }
            } else {
                if slot.is_none() {
                    self.pending.push(Reverse(col));
                }
                *slot = Some(next);
            }
        }
    }

    fn pop(&mut self) -> Option<(usize, f64)> {
        while let Some(Reverse(col)) = self.pending.pop() {
            let v = self.values[col].take().unwrap();
            if v != 0. {
                return Some((col, v));
            }
        }
        None
    }

    fn drain(&mut self) -> Vec<(usize, f64)> {
        std::iter::from_fn(|| self.pop()).collect()
    }
}

struct Pivot {
    row: usize,
    diagonal: f64,
    tail: Vec<(usize, f64)>,
}

fn elimination_order(a: &Matrix) -> Vec<usize> {
    let n = a.dim();
    let identity: Vec<_> = (0..n).collect();
    // Pivots are positional. Preserve borderline cancellations unless a
    // wide row can spread fill, using the same hub cutoff as sparse LU.
    const HUB: usize = 64;
    if !identity.iter().any(|&i| {
        let row = a.row(i);
        row.len() > HUB && row.iter().filter(|&&(j, v)| j != i && v != 0.).count() > HUB
    }) {
        return identity;
    }
    // AMD symmetrizes and deduplicates edges, so read rows as columns of
    // the transpose. The diagonal is structural only, even for empty rows.
    let mut col_ptr = Vec::with_capacity(n + 1);
    let mut row_idx = Vec::with_capacity(a.nnz() + n);
    for i in 0..n {
        col_ptr.push(row_idx.len());
        row_idx.push(i);
        for &(j, v) in a.row(i) {
            if j != i && v != 0. {
                row_idx.push(j);
            }
        }
    }
    col_ptr.push(row_idx.len());
    let pattern = CscPattern {
        n,
        col_ptr,
        row_idx,
    };
    crate::sparse_lu::ordering::amd(&pattern, &identity)
}

fn eliminate(a: &Matrix, carry: Option<&Matrix>) -> Check<Matrix> {
    // The standalone DC deficiency check counts missing pivots directly.
    // Keep its original arithmetic order even for a wide conductance row.
    let order = match carry {
        Some(_) => elimination_order(a),
        None => (0..a.dim()).collect(),
    };
    eliminate_in_order(a, carry, &order)
}

// The left elimination depends only on C. Record its multipliers instead
// of propagating J into every pivot row (quadratic even on an RC chain).
// Only zero C rows and their dependencies need the transformed J.
fn eliminate_in_order(a: &Matrix, carry: Option<&Matrix>, order: &[usize]) -> Check<Matrix> {
    let n = a.dim();
    // Apply the same symmetric permutation to both matrices as rows load.
    let inverse = zams_pattern::inverse(order);
    let mut pivots: Vec<Option<Pivot>> = (0..n).map(|_| None).collect();
    let mut steps = Vec::new();
    let mut algebraic = Vec::new();
    let mut r = EliminationRow {
        values: vec![None; n],
        pending: Default::default(),
    };
    for (i, &row) in order.iter().enumerate() {
        r.load(a.row(row), &inverse);
        let mut ops = Vec::new();
        loop {
            let Some((col, v)) = r.pop() else {
                algebraic.push(i);
                if carry.is_none() && algebraic.len() > MAX_OPEN {
                    return Err("more than 64 deficient DC pivots");
                }
                break;
            };
            let Some(p) = &pivots[col] else {
                pivots[col] = Some(Pivot {
                    row: i,
                    diagonal: v,
                    tail: r.drain(),
                });
                break;
            };
            let factor = v / p.diagonal;
            if !factor.is_finite() {
                return Err("invalid sparse elimination pivot");
            }
            r.subtract(&p.tail, factor);
            if carry.is_some() {
                ops.push((p.row, factor));
            }
        }
        if carry.is_some() {
            steps.push(ops);
        }
    }
    let mut aa = Matrix::new(algebraic.len());
    let Some(j) = carry.filter(|_| !algebraic.is_empty()) else {
        return Ok(aa);
    };

    // Dependencies point to earlier rows. Count uses backwards, replay
    // each needed row in the original arithmetic order, and release it
    // after its last use. No dense nullspace basis is formed.
    let mut uses = vec![0usize; n];
    for &i in &algebraic {
        uses[i] = 1;
    }
    for i in (0..n).rev() {
        if uses[i] != 0 {
            for &(src, _) in &steps[i] {
                uses[src] += 1;
            }
        }
    }
    let mut free = vec![0; n];
    for (k, col) in (0..n).filter(|&col| pivots[col].is_none()).enumerate() {
        free[col] = k;
    }
    let mut rows = vec![Vec::new(); n];
    let mut out = 0;
    for (i, ops) in steps.into_iter().enumerate() {
        if uses[i] == 0 {
            continue;
        }
        r.load(j.row(order[i]), &inverse);
        for (src, factor) in ops {
            r.subtract(&rows[src], factor);
            uses[src] -= 1;
            if uses[src] == 0 {
                rows[src] = Vec::new();
            }
        }
        if algebraic.get(out) != Some(&i) {
            rows[i] = r.drain();
            continue;
        }
        // Reduce each algebraic row modulo the pivot rows of C.
        while let Some((col, v)) = r.pop() {
            if let Some(p) = &pivots[col] {
                r.subtract(&p.tail, v / p.diagonal);
            } else {
                aa.add(out, free[col], v);
            }
        }
        out += 1;
    }
    Ok(aa)
}

// Conservation exposes explicit zero rows on projected islands.
// If completing just those rows with unit pivots yields full rank,
// the remaining rows are independent. Avoid eliminating a whole PEX
// block to rediscover this known deficiency.
fn deficiency(g: &Matrix, budget: &mut Budget) -> Check<usize> {
    let empty: Vec<_> = (0..g.dim())
        .map(|i| g.row(i).iter().all(|&(_, v)| v == 0.))
        .collect();
    let count = empty.iter().filter(|&&e| e).count();
    if count > MAX_OPEN {
        return Err("more than 64 deficient DC pivots");
    }
    if count != 0 {
        // Stream the unit completions into the private rank probe without
        // cloning and unpacking the entire projected Jacobian.
        let completed = |i: usize| g.row(i).iter().copied().chain(empty[i].then_some((i, 1.)));
        if budget.rank_rows(g.dim(), g.nnz() + count, completed, None)? {
            return Ok(count);
        }
    }
    Ok(eliminate(g, None)?.dim())
}

// Merge the sorted rows once. Each probe stamps J first and adds alpha*C
// with the same rounding as Matrix::add_scaled, then equilibrates afresh.
fn pencil(j: &Matrix, c: &Matrix, budget: &mut Budget) -> Check<()> {
    let mut offsets = Vec::with_capacity(j.dim() + 1);
    let mut entries = Vec::with_capacity(j.nnz() + c.nnz());
    offsets.push(0);
    for i in 0..j.dim() {
        let mut cap = c.row(i).iter().copied().peekable();
        for &(k, g) in j.row(i) {
            while let Some((l, v)) = cap.next_if(|&(l, _)| l < k) {
                entries.push((l, 0., v));
            }
            let v = cap.next_if(|&(l, _)| l == k).map_or(0., |(_, v)| v);
            entries.push((k, g, v));
        }
        entries.extend(cap.map(|(l, v)| (l, 0., v)));
        offsets.push(entries.len());
    }
    for (k, alpha) in PENCIL_RATES.into_iter().enumerate() {
        let row = |i: usize| {
            entries[offsets[i]..offsets[i + 1]]
                .iter()
                .map(move |&(k, g, v)| (k, g + alpha * v))
        };
        if !budget.rank_rows(j.dim(), entries.len(), row, Some(k))? {
            return Err("singular projected DC pencil");
        }
    }
    Ok(())
}

#[cfg(test)]
fn descriptor(j: &Matrix, c: &Matrix, inductive: bool) -> Check<Report> {
    classify(j, c, inductive, &mut Budget::new(u64::MAX))
}

fn classify(j: &Matrix, c: &Matrix, inductive: bool, budget: &mut Budget) -> Check<Report> {
    let mut report = Report::default();
    let full_rank = budget.full_rank(j)?;
    if full_rank && !inductive {
        return Ok(report);
    }
    // A block must be independent in both operators. A capacitor can
    // connect two otherwise disjoint singular DC components.
    let mut sets = Components::new(j.dim());
    for a in [j, c] {
        for i in 0..a.dim() {
            for &(k, v) in a.row(i) {
                if v != 0. {
                    sets.join(i, k);
                }
            }
        }
    }
    let mut blocks = BTreeMap::<usize, Vec<usize>>::new();
    for i in 0..j.dim() {
        blocks.entry(sets.root(i)).or_default().push(i);
    }
    if blocks.len() == 1 {
        // The block is the original matrix in its original row order.
        budget.reserve_rank(j.dim())?;
        classify_block(j, c, full_rank, budget, &mut report)?;
        return Ok(report);
    }
    let mut local = vec![usize::MAX; j.dim()];
    for ids in blocks.values() {
        for (k, &i) in ids.iter().enumerate() {
            local[i] = k;
        }
        let block = |m: &Matrix| {
            let mut a = Matrix::new(ids.len());
            for (k, &i) in ids.iter().enumerate() {
                a.gather_block_row(k, m.row(i), &local);
            }
            a
        };
        let g = block(j);
        let full_rank = budget.full_rank(&g)?;
        if !full_rank || inductive {
            classify_block(&g, &block(c), full_rank, budget, &mut report)?;
        }
        for &i in ids {
            local[i] = usize::MAX;
        }
    }
    Ok(report)
}

// Called only for a deficient block or an inductive audit.
fn classify_block(
    g: &Matrix,
    cap: &Matrix,
    full_rank: bool,
    budget: &mut Budget,
    report: &mut Report,
) -> Check<()> {
    if !full_rank {
        let k = deficiency(g, budget)?;
        report.open += k;
        if report.open > MAX_OPEN {
            return Err("more than 64 deficient DC pivots");
        }
        if k == 0 {
            return Err("uncertified DC pivot");
        }
        pencil(g, cap, budget)?;
        report.index_two |= !budget.full_rank(&eliminate(cap, Some(g))?)?;
    } else {
        // An L/I cutset may have a nonsingular DC Jacobian but a
        // deficient algebraic block. A regular pencil is a warning.
        let aa = eliminate(cap, Some(g))?;
        if !budget.full_rank(&aa)? {
            pencil(g, cap, budget)?;
            // The final algebraic check is identical to the one above.
            budget.reserve_rank(aa.dim())?;
            report.index_two = true;
        }
    }
    Ok(())
}

#[derive(Default)]
struct Cut {
    nodes: Vec<usize>,
    crossing: CutStamp,
    // Preserve the full off-device row, including its body derivatives.
    // Even an arbitrarily small nonzero pivot can fix the common mode.
    cutoff: Option<CutStamp>,
    // A vanished derivative of a nonlinear device is not a KCL identity.
    active: bool,
}

#[derive(Default)]
struct CutStamp {
    tangent: Row,
    external: f64,
    tail: f64,
    magnitude: f64,
}

impl CutStamp {
    fn conserved(&self) -> bool {
        let current = self.external + self.tail;
        current.is_finite()
            && self.magnitude.is_finite()
            && current.abs() <= 64. * f64::EPSILON * self.magnitude
    }

    fn inject(&mut self, current: f64) {
        let (hi, lo) = crate::linear::two_sum(self.external, current);
        self.external = hi;
        self.tail += lo;
        self.magnitude += current.abs();
    }

    fn derivative(&mut self, pin: Node, g: f64) {
        if pin != GROUND && g != 0. {
            *self.tangent.entry(pin.0).or_default() += g;
        }
    }
}

pub(super) fn native_mos(model: &str) -> bool {
    use zams_osdi::mos::{is_bsim3, is_bsim4, is_psp103};
    is_bsim3(model) || is_bsim4(model) || is_psp103(model)
}

// Discover strong conducting groups before assembly. On a weak cut sum
// *only* crossing branch stamps. A 1 S internal branch must never enter
// the sum that determines a 1 fS common-mode pivot.
fn cuts(
    c: &Circuit,
    t: f64,
    terms: DcTerms,
    x: &[f64],
    w: &mut Workspace,
    p: &VoltageForest,
) -> Vec<Cut> {
    let j = &w.matrix;
    let n = x.len();
    let mut sets = Components::new(n + 1);
    let mut first = vec![None; p.dim];
    for (i, col) in p.column.iter().enumerate() {
        if let Some(k) = *col {
            sets.join(i, *first[k].get_or_insert(i));
        } else {
            sets.join(n, i);
        }
    }
    for (node, _) in terms.clamps(c) {
        sets.join(n, node.0);
    }
    let peak = |a: Node| {
        if a == GROUND {
            0.
        } else {
            j.get(a.0, a.0).abs()
        }
    };
    for &(a, b, r) in &c.core.resistors {
        if r >= 0. && r.recip() >= detmath::sqrt(f64::EPSILON) * peak(a).max(peak(b)) {
            sets.join(a.0.min(n), b.0.min(n));
        }
    }
    // A conducting junction can be internal to the strong group too.
    // Leave reverse junctions on the boundary even when a branch-form
    // series resistor contributes no diagonal conductance at its pin.
    for d in &c.core.diodes {
        let (v, _, g) = d.operating_point(x);
        if v > 0. && g > detmath::sqrt(f64::EPSILON) * peak(d.p).max(peak(d.n)) {
            sets.join(d.p.0.min(n), d.n.0.min(n));
        }
    }
    // Preserve general port, merged and delay equations verbatim.
    for &(a, b) in &c.core.shorts {
        sets.join(n, a.0.min(n));
        sets.join(n, b.0.min(n));
    }
    for d in c.drivers.iter() {
        for node in [d.pad, d.vdd, d.vss] {
            sets.join(n, node.0.min(n));
        }
    }
    for port in c.norton_ports() {
        for node in [port.node, port.return_node] {
            sets.join(n, node.0.min(n));
        }
    }
    for line in &c.core.tlines {
        let s = line.spec;
        for node in [s.p1, s.n1, s.p2, s.n2] {
            sets.join(n, node.0.min(n));
        }
    }
    let ground = sets.root(n);
    let mut groups = Vec::<Cut>::new();
    let mut ids = vec![None; n + 1];
    let mut at = vec![None; n + 1];
    // Lumped rail currents follow the physical unknowns. Their defining
    // equations are algebraic outputs, never floating KCL cuts.
    for (i, slot) in at.iter_mut().take(c.physical_unknowns()).enumerate() {
        let root = sets.root(i);
        if root == ground
            || c.core.current_rows[i]
            || c.core.thermal[i]
            || c.core.is_auxiliary_row(i)
        {
            continue;
        }
        let k = *ids[root].get_or_insert_with(|| {
            groups.push(Cut::default());
            groups.len() - 1
        });
        groups[k].nodes.push(i);
        *slot = Some(k);
    }
    if groups.is_empty() {
        return groups;
    }
    let id = |pin: Node| at[pin.0.min(n)];
    let mut branch = |a: Node, b: Node, u: Node, v: Node, g: f64, current: f64, active: bool| {
        if id(a) == id(b) {
            return;
        }
        for (node, sign) in [(a, 1.), (b, -1.)] {
            if let Some(k) = id(node) {
                let cut = &mut groups[k];
                cut.crossing.inject(sign * current);
                cut.crossing.derivative(u, sign * g);
                cut.crossing.derivative(v, -sign * g);
                cut.active |= active;
            }
        }
    };
    for &(a, b, u, v, g) in &c.core.linear_branches {
        branch(a, b, u, v, g, g * (voltage(x, u) - voltage(x, v)), g != 0.);
    }
    for (i, &(a, b, _)) in c.core.sources.iter().enumerate() {
        branch(
            a,
            b,
            GROUND,
            GROUND,
            0.,
            -c.source_value(terms, i, t, false),
            false,
        );
    }
    for SmoothCurrent(a, b, law) in &c.core.smooth {
        branch(*a, *b, GROUND, GROUND, 0., law(t, SourceLimit::Dc).0, false);
    }
    for d in &c.core.diodes {
        let (_, i, g) = d.operating_point(x);
        branch(d.p, d.n, d.p, d.n, g, i, true);
    }
    for (i, s) in c.switches.iter().enumerate() {
        if let Some(&row) = c.core.switch_branches.get(&i) {
            branch(s.p, s.n, row, GROUND, 1., x[row.0], true);
        } else {
            let g = s.resistance().recip();
            branch(
                s.p,
                s.n,
                s.p,
                s.n,
                g,
                g * (voltage(x, s.p) - voltage(x, s.n)),
                g != 0.,
            );
        }
    }
    for (index, (dev, stamp)) in c.core.devices.iter().zip(&w.prepared).enumerate() {
        let pins = dev.0.nodes();
        // Only a registered channel in cutoff can expose a diffusion.
        // Never classify a small resistor or an arbitrary vanishing
        // nonlinear derivative as an open circuit.
        let group = &c.core.mos1_group;
        let off = group
            .binary_search_by_key(&index, |e| e.0)
            .ok()
            .map(|k| &group[k].1)
            .filter(|m| m.overdrive(x) <= 0. && m.gmin <= c.core.gmin);
        for (i, &node) in pins.iter().enumerate() {
            if let Some(k) = id(node) {
                let cut = &mut groups[k];
                let diffusion = off.is_some_and(|m| {
                    let leak = m.gmin * (x[node.0] - voltage(x, pins[3]));
                    let g = stamp.out.jf[4 * i + i];
                    matches!(i, 0 | 2)
                        && g >= 0.
                        && g <= c.core.gmin
                        && (stamp.out.f[i] - leak).abs() <= 8. * f64::EPSILON * leak.abs()
                });
                let row = if diffusion {
                    cut.cutoff.get_or_insert_default()
                } else {
                    &mut cut.crossing
                };
                row.inject(stamp.out.f[i]);
                for (l, &other) in pins.iter().enumerate() {
                    row.derivative(other, stamp.out.jf[i * pins.len() + l]);
                    cut.active |= !diffusion && dev.0.resist_entry(i, l);
                }
            }
        }
    }
    if let Some(native) = w.native.as_mut() {
        let mut a = j.clone();
        a.entries_mut().iter_mut().for_each(|e| e.1 = 0.);
        native.resist(&mut a, &mut vec![0.; n], None);
        let mut mos = vec![false; n];
        for (instance, (layout, (recipe, _))) in
            c.core.layouts.iter().zip(c.core.recipes.iter()).enumerate()
        {
            let model = native_mos(&recipe.model);
            let pins = model.then(|| c.osdi_mos_terminals(instance)).flatten();
            for &i in layout.rows() {
                if let Some(k) = at[i] {
                    let eligible = model
                        && (pins.is_some_and(|[d, _, s, _]| d.0 == i || s.0 == i)
                            || layout.internal_rows().any(|r| r == i));
                    groups[k].active |= !eligible;
                    mos[i] |= eligible;
                }
            }
        }
        for (i, &k) in at[..n].iter().enumerate() {
            if let Some(k) = k {
                // For native MOS rows require a passive junction stencil
                // and zero affine current, even below global ABSTOL.
                let g = a.get(i, i);
                let cut = &mut groups[k];
                let diffusion = mos[i] && g >= 0. && g <= c.core.gmin && {
                    let mut sum = CutStamp::default();
                    sum.inject(native.f[i]);
                    let mut crossing = 0.;
                    for &(l, v) in a.row(i) {
                        if l != i {
                            crossing += if v > 0. { f64::INFINITY } else { -v };
                        }
                        sum.inject(-v * x[l]);
                    }
                    crossing <= g && sum.conserved()
                };
                let row = if diffusion {
                    cut.cutoff.get_or_insert_default()
                } else {
                    cut.active |= mos[i];
                    &mut cut.crossing
                };
                row.inject(native.f[i]);
                for &(l, v) in a.row(i) {
                    row.derivative(Node(l), v);
                }
            }
        }
    }
    groups.retain_mut(|cut| {
        let row = &mut cut.crossing;
        row.tangent.retain(|_, g| *g != 0.);
        if let Some(mut off) = cut.cutoff.take() {
            off.tangent.retain(|_, g| *g != 0.);
            // Only a KCL identity can be replaced by charge. Test the
            // two sums separately so cancellation against a real drive
            // cannot manufacture a null mode. Rank and storage are still
            // certified on the projected physical system below.
            if !cut.active
                && row.tangent.is_empty()
                && row.conserved()
                && off.tangent.is_empty()
                && off.conserved()
            {
                cut.cutoff = Some(off);
            } else {
                row.inject(off.external);
                row.inject(off.tail);
                for (j, g) in off.tangent {
                    row.derivative(Node(j), g);
                }
                row.tangent.retain(|_, g| *g != 0.);
                cut.active = true;
            }
        }
        // Singletons already have a directly stamped row. Keep their
        // open cuts to test conservation below the global current floor.
        let scale = cut.nodes.iter().map(|&i| peak(Node(i))).fold(0., f64::max);
        row.tangent.is_empty()
            || (cut.nodes.len() > 1
                && row
                    .tangent
                    .values()
                    .all(|v| v.abs() <= detmath::sqrt(f64::EPSILON) * scale))
    });
    groups
}

pub(super) fn correction_rows(
    c: &Circuit,
    t: f64,
    terms: DcTerms,
    x: &[f64],
    w: &mut Workspace,
    forest: &VoltageForest,
) -> Option<(Matrix, Vec<f64>)> {
    let mut groups = cuts(c, t, terms, x, w, forest)
        .into_iter()
        .filter(|cut| !cut.crossing.tangent.is_empty())
        .peekable();
    groups.peek()?;
    let mut a = w.matrix.clone();
    let mut b = w.newton_scratch.flow.r.clone();
    for cut in groups {
        let i = cut.nodes[0];
        let row = cut.crossing;
        a.replace_row(i, row.tangent.into_iter().collect());
        b[i] = row.external + row.tail;
    }
    Some((a, b))
}

fn charge_row(cap: &Matrix, nodes: &[usize]) -> Row {
    let mut row = Row::new();
    for &i in nodes {
        for &(j, v) in cap.row(i) {
            *row.entry(j).or_default() += v;
        }
    }
    row.retain(|_, v| *v != 0.);
    row
}

fn certify_storage(open: &[&Cut], cap: &Matrix) -> Check<()> {
    // The compressed storage must be positive definite on the open
    // coordinates. Positive individual diagonals alone miss floating loops.
    let mut id = vec![None; cap.dim()];
    for (k, cut) in open.iter().enumerate() {
        for &i in &cut.nodes {
            id[i] = Some(k);
        }
    }
    let mut rows = vec![Row::new(); open.len()];
    let mut scale = vec![0.; open.len()];
    for (k, cut) in open.iter().enumerate() {
        for (col, v) in charge_row(cap, &cut.nodes) {
            if let Some(l) = id[col] {
                *rows[k].entry(l).or_default() += v;
                scale[k] += v.abs();
            }
        }
        rows[k].entry(k).or_default();
    }
    charge_closure::Closure::certify_storage(rows, scale)
        .map_err(|_| "unphysical open-mode storage")
}

pub(super) struct Mode {
    nodes: Vec<usize>,
    target: f64,
    pub(super) cutoff: bool,
}

impl Mode {
    pub(super) fn passive(group: &charge_closure::Component) -> Self {
        Self {
            nodes: group.nodes.iter().map(|n| n.0).collect(),
            target: group.q_neutral,
            cutoff: false,
        }
    }

    pub(super) fn index(&self) -> usize {
        self.nodes[0]
    }

    // One Coulomb equation per mode. Rebuild the derivative from the
    // current physical capacitance, never from the pseudo-time tangent.
    pub(super) fn stamp(
        &self,
        x: &[f64],
        q: &[f64],
        cap: &Matrix,
        j: &mut Matrix,
        f: &mut [f64],
    ) -> bool {
        let i = self.index();
        let row = charge_row(cap, &self.nodes);
        let scale = self.target.abs()
            + row
                .iter()
                .map(|(&k, v)| v.abs() * (1. + x[k].abs()))
                .sum::<f64>();
        f[i] = summed_kcl(&self.nodes, q, &[]) - self.target;
        j.replace_row(i, row.into_iter().collect());
        f[i].is_finite() && scale.is_finite() && f[i].abs() <= 1e-8 * scale
    }
}

// Eligibility is based on physical cards, not the signs of a linearized
// MOS Jacobian. A zero device derivative does not make its pin passive.
fn passive_rows(c: &Circuit, a: &Matrix) -> Vec<bool> {
    let core = &c.core;
    let n = a.dim();
    let mut eligible: Vec<_> = (0..n)
        .map(|i| core.is_dc_voltage_row(i) && !c.is_charge_row(i))
        .collect();
    let mut resist = Matrix::new(n);
    for (index, &(p, q, r)) in core.resistors.iter().enumerate() {
        if r <= 0. || !r.is_finite() || core.resistor_branches.contains_key(&index) || p == q {
            for node in [p, q] {
                if node != GROUND {
                    eligible[node.0] = false;
                }
            }
            continue;
        }
        let g = r.recip();
        for (i, j) in [(p, q), (q, p)] {
            if i != GROUND {
                resist.add(i.0, i.0, g);
                if j != GROUND {
                    resist.add(i.0, j.0, -g);
                }
            }
        }
    }
    for node in core
        .devices
        .iter()
        .flat_map(|d| d.0.nodes().iter().copied())
        .chain(
            core.bsim4_batches
                .iter()
                .flat_map(|b| b.nodes().iter().copied()),
        )
        .chain(
            core.layouts
                .iter()
                .flat_map(|l| l.rows().iter().copied().map(Node)),
        )
        .chain(core.diodes.iter().flat_map(|d| [d.p, d.n]))
        .chain(core.sources.iter().flat_map(|&(p, q, _)| [p, q]))
        .chain(
            core.linear_branches
                .iter()
                .filter(|&&(p, q, u, v, g)| p != u || q != v || g <= 0.)
                .flat_map(|&(p, q, u, v, _)| [p, q, u, v]),
        )
        .chain(core.ic_nodes.iter().copied())
    {
        if node != GROUND {
            eligible[node.0] = false;
        }
    }
    for i in 0..n {
        eligible[i] &= !resist.row(i).is_empty() && a.row(i) == resist.row(i);
        for &(j, v) in a.row(i) {
            if v != resist.get(j, i) {
                eligible[j] = false;
            }
        }
    }
    eligible
}

fn endpoint_block(
    c: &Circuit,
    a: &Matrix,
    x: &[f64],
    b: &[f64],
    pairs: &[(usize, usize)],
) -> Option<(usize, f64)> {
    // A floating supply can leave a small nonzero common-mode pivot
    // from rounding. Before any elimination, a uniform voltage shift
    // must be observable above assembly uncertainty in this very block.
    // Include KVL rows, but never shift a branch current or another BTF.
    let mut shift = vec![0.; a.dim()];
    for &(_, j) in pairs {
        if c.core.is_dc_voltage_row(j) {
            shift[j] = 1.;
        }
    }
    if !pairs.iter().any(|&(i, _)| {
        let (r, scale, _) = crate::linear::compensated_row(a.row(i).iter().copied(), &shift, 0.);
        r.is_finite() && r.abs() > crate::linear::rank_threshold(1) * scale
    }) {
        return None;
    }
    let passive = passive_rows(c, a);
    let tol: Vec<_> = x
        .iter()
        .enumerate()
        .map(|(i, v)| step_tolerance(c, i, *v))
        .collect();
    // Obtain off-block boundary values, then replace the entire suspect
    // block by its independently reconstructed Schur solution.
    let mut dx = b.to_vec();
    solve_rows(&mut dx, a.nnz(), |i| a.row(i).iter().copied(), &mut None).ok()?;
    let metrics = crate::sparse_lu::passive_rank::certify(a, pairs, &passive, b, &tol, &mut dx)?;
    let mut residual = vec![0.; b.len()];
    for _ in 0..3 {
        if a.compensated_residual(&dx, b, &mut residual) <= crate::linear::BACKWARD_LIMIT {
            check_step(c, x, &dx).ok()?;
            return Some(metrics);
        }
        solve_rows(
            &mut residual,
            a.nnz(),
            |i| a.row(i).iter().copied(),
            &mut None,
        )
        .ok()?;
        for (v, d) in dx.iter_mut().zip(&residual) {
            *v += d;
        }
    }
    None
}

pub(super) fn check(
    c: &Circuit,
    t: f64,
    x: &[f64],
    terms: DcTerms,
    budget: &mut Budget,
) -> Check<Report> {
    probe(c, t, x, terms, budget)?.verdict
}

// A polish can use the correction of a rejected point, never its
// verdict. The accepted point gets a fresh, independent CLEAN audit.
pub(super) struct Probe {
    pub(super) modes: Vec<Mode>,
    pub(super) dx: Vec<f64>,
    pub(super) verdict: Check<Report>,
}

pub(super) fn probe(
    c: &Circuit,
    t: f64,
    x: &[f64],
    terms: DcTerms,
    budget: &mut Budget,
) -> Check<Probe> {
    let p = VoltageForest::new(c, t, terms)
        .map_err(|_| "invalid ideal voltage forest or source cycle")?;
    if !crate::linear::all_finite(&p.offset) {
        return Err("non-finite voltage tree offset");
    }
    let image = c.native_snapshot();
    if !c
        .dc_balanced(t, x, terms)
        .map_err(|_| "unlimited DC evaluation")?
    {
        return Err("unbalanced clean KCL or KVL");
    }
    let (mut system, mut dx, cuts) = {
        let mut w = c.workspace.lock().unwrap();
        if w.mode.limit || w.limited || w.used_probe_jacobian || w.used_probe_residual {
            return Err("limited or bypassed clean stamp");
        }
        // Capture prepared device rows alongside the unlimited J and F.
        // Charge evaluations may reuse the same native and assembly storage.
        let cuts = cuts(c, t, terms, x, &mut w, &p);
        (w.matrix.clone(), w.newton_scratch.flow.r.clone(), cuts)
    };
    c.native_restore(&image).map_err(|_| "DC history restore")?;
    // A homogeneous RHS proves consistency even if the common mode is
    // lost. Check the original live blocks before projection or summing
    // cut currents can hide that loss. Newton's permissive rank policy is
    // only for intermediate corrections. Omit zero slots of the union
    // pattern so an unrelated device cannot merge two blocks.
    let mut failed = None;
    if budget.certify_blocks {
        let mut live = Matrix::new(system.dim());
        live.add_scaled(&system, 1.);
        assert_eq!(terms.g.to_bits(), 0.0_f64.to_bits());
        let certify = |pairs: &[(usize, usize)]| endpoint_block(c, &live, x, &dx, pairs);
        budget.block_failure = crate::linear::check_endpoint(
            &live,
            crate::linear::RankPolicy::Strict,
            Some(&budget.rank_log),
            Some(&certify),
        )
        .err();
        budget.reduced = budget.rank_log.get_mut().unwrap().iter().any(|probe| {
            probe.reduced.is_some() || (probe.weak_rank && (probe.wire || probe.grounded))
        });
        if budget.block_failure.is_some() {
            failed = Some(live);
        }
    }
    let q = c.charges_at(t, x).map_err(|_| "invalid unlimited charge")?;
    c.native_restore(&image)
        .map_err(|_| "charge history restore")?;
    let cap = c
        .capacitance(t, x)
        .map_err(|_| "invalid unlimited capacitance")?;
    c.native_restore(&image)
        .map_err(|_| "capacitance history restore")?;
    c.check_island_charge(x, &q)
        .map_err(|_| "unbalanced island charge")?;
    let mut flow = dx.clone();
    p.bottom_up(&mut flow, |_, _| {});
    if !crate::linear::all_finite(&flow) {
        return Err("non-finite voltage tree current");
    }
    let (mut report, open) = project(c, &p, &cuts, &cap, &mut system, &mut dx, budget)?;
    // Test the physical pencil above, including the loop flux. Each
    // redundant winding KVL leaves one circulation free at DC. Use the
    // active winding forest to check the selected zero chord currents
    // in the Newton correction, independently of the physical KVL check.
    for &chord in terms.winding_chords(c).iter() {
        report.open = report
            .open
            .checked_sub(1)
            .ok_or("missing DC winding mode")?;
        system.replace_row(chord.0, vec![(chord.0, 1.)]);
        dx[chord.0] = x[chord.0];
    }
    let modes = certify_modes(c, &report, open, &cap, budget)?;
    if let Some(mut live) = failed {
        // A series contact can swallow the diagonal of an entire
        // device. Use its compensated cut KCL, as in the correction
        // below, only for resistive groups. A repeated forest column
        // means the group includes an ideal voltage law. Keep those
        // original rows: the drive would excite their lost common mode.
        let mut seen = vec![false; p.dim];
        for cut in &cuts {
            if cut.nodes.len() > 1
                && !cut.crossing.tangent.is_empty()
                && cut
                    .nodes
                    .iter()
                    .all(|&i| p.column[i].is_some_and(|k| !std::mem::replace(&mut seen[k], true)))
            {
                let row = cut.nodes[0];
                live.replace_row(
                    row,
                    system
                        .row(row)
                        .iter()
                        .copied()
                        .filter(|e| e.1 != 0.)
                        .collect(),
                );
            }
        }
        // Physical charge and circulation constraints remove only the
        // modes independently certified by the pencil above.
        for row in modes
            .iter()
            .map(Mode::index)
            .chain(terms.winding_chords(c).iter().map(|n| n.0))
        {
            live.replace_row(row, vec![(row, 1.)]);
        }
        budget.recheck_rank(&live);
        // Internal access resistors belong to the device stamp, so they
        // are absent from the external resistance cuts. Apply the same
        // compensated KCL row operation as the DC access solver. Retain
        // every voltage law and require strict rank on the whole result.
        if budget.block_failure.is_some() {
            let pairs = c.core.bsim4_batches.iter().flat_map(|batch| {
                let pins = batch.nodes();
                pins.iter().enumerate().flat_map(move |(r, &Node(i))| {
                    pins.iter().enumerate().filter_map(move |(k, &Node(j))| {
                        (i != j
                            && c.core.is_dc_voltage_row(i)
                            && c.core.is_dc_voltage_row(j)
                            && batch.resist_entry(r, k))
                        .then_some((i, j))
                    })
                })
            });
            // The OSDI descriptor advertises the union of charge and
            // resistive slots. Only propose contacts involving a private
            // BSIM4 node. The live DC stamp must still prove the coupling.
            let native = c
                .core
                .layouts
                .iter()
                .zip(c.core.recipes.iter())
                .filter(|(_, (recipe, _))| zams_osdi::mos::is_bsim4(&recipe.model))
                .flat_map(|(layout, _)| {
                    layout.entries().filter_map(move |(Node(i), Node(j), _)| {
                        (i != j
                            && c.core.is_dc_voltage_row(i)
                            && c.core.is_dc_voltage_row(j)
                            && layout.internal_rows().any(|k| k == i || k == j))
                        .then_some((i, j))
                    })
                });
            budget.retry_access_rank(&live, pairs.chain(native));
        }
    }
    let mut neutral = true;
    for mode in &modes {
        neutral &= mode.stamp(x, &q, &cap, &mut system, &mut dx);
    }
    budget.reserve()?;
    solve_rows(
        &mut dx,
        system.nnz(),
        |i| system.row(i).iter().copied(),
        &mut budget.direct,
    )?;
    let verdict = if neutral {
        check_step(c, x, &dx).map(|()| report)
    } else {
        Err("unbalanced neutral charge")
    };
    Ok(Probe { modes, dx, verdict })
}

fn project<'a>(
    c: &Circuit,
    p: &VoltageForest,
    cuts: &'a [Cut],
    cap: &Matrix,
    j: &mut Matrix,
    f: &mut [f64],
    budget: &mut Budget,
) -> Check<(Report, Vec<&'a Cut>)> {
    let mut jp = p.project_jacobian(j);
    let mut cp = p.project_cap(cap);
    let mut open = Vec::new();
    for cut in cuts {
        let i = cut.nodes[0];
        let k = p.column[i].ok_or("invalid projected cut")?;
        let row = &cut.crossing;
        let current = row.external + row.tail;
        if row.tangent.is_empty() {
            if !row.conserved() {
                return Err("external current into open island");
            }
            if cut.active && !c.is_charge_row(i) {
                continue;
            }
            open.push(cut);
        }
        // Replace a projected row only after P has removed every internal
        // source current. Keep the physical pencil in amperes and farads.
        let project = |r: &Row| {
            let mut projected = Row::new();
            for (&col, &v) in r {
                if let Some(l) = p.column[col] {
                    *projected.entry(l).or_default() += v;
                }
            }
            projected.into_iter().collect()
        };
        // Apply the same left row operation to C even when the only
        // physical storage is on a different node of the component.
        jp.replace_row(k, project(&row.tangent));
        cp.replace_row(k, project(&charge_row(cap, &cut.nodes)));
        if !row.tangent.is_empty() {
            j.replace_row(i, row.tangent.iter().map(|(&l, &v)| (l, v)).collect());
            f[i] = current;
        }
    }
    let report = classify(&jp, &cp, c.has_inductors(), budget)?;
    Ok((report, open))
}

fn certify_modes(
    c: &Circuit,
    report: &Report,
    open: Vec<&Cut>,
    cap: &Matrix,
    budget: &mut Budget,
) -> Check<Vec<Mode>> {
    if report.open != open.len() {
        return Err("uncertified DC null mode");
    }
    // A nonzero gate current or conductance must never be overridden
    // by a charge constraint. Match every planned component to a complete
    // open cut, including all of its resistively connected stubs.
    if let Some(plan) = c.charge_closure.as_ref().filter(|p| p.coupled()) {
        for group in &plan.components {
            if !open.iter().any(|cut| {
                cut.nodes
                    .iter()
                    .copied()
                    .eq(group.nodes.iter().map(|n| n.0))
            }) {
                return Err("unconfirmed gate or island charge mode");
            }
        }
    }
    if !open.is_empty() {
        budget.reserve()?;
        certify_storage(&open, cap)?;
    }
    if report.index_two && open.iter().any(|cut| cut.cutoff.is_some()) {
        return Err("quasi-island requires an index-one DC pencil");
    }
    let mut modes: Vec<_> = open
        .into_iter()
        .map(|cut| {
            let target = c
                .charge_closure
                .as_ref()
                .and_then(|plan| {
                    plan.components
                        .iter()
                        .find(|g| g.nodes[0].0 == cut.nodes[0])
                })
                .map_or(0., |group| group.q_neutral);
            Mode {
                nodes: cut.nodes.clone(),
                target,
                cutoff: cut.cutoff.is_some(),
            }
        })
        .collect();
    modes.sort_unstable_by_key(Mode::index);
    Ok(modes)
}

fn step_tolerance(c: &Circuit, i: usize, x: f64) -> f64 {
    let [reltol, abstol, vntol] = c.core.tolerances;
    let floor = if c.core.current_rows[i] || i >= c.physical_unknowns() {
        abstol
    } else {
        vntol
    };
    floor + reltol * x.abs()
}
fn check_step(c: &Circuit, x: &[f64], f: &[f64]) -> Check<()> {
    for (i, &d) in f.iter().enumerate() {
        if !d.is_finite() || d.abs() > step_tolerance(c, i, x[i]) {
            return Err("clean Newton correction exceeds tolerance");
        }
    }
    Ok(())
}

// A sweep may have only independent one-row blocks after all prescribed
// voltages are eliminated. Reuse an isolated SAMPLE workspace for these
// blocks. No value, rank decision or factor is reused between biases.
#[derive(Debug)]
pub(super) struct DiagonalSweep {
    sample: Circuit,
    forest: VoltageForest,
    q: Vec<f64>,
    cap: Matrix,
    dx: Vec<f64>,
    flow: Vec<f64>,
}

impl DiagonalSweep {
    pub(super) fn new(c: &Circuit) -> Option<Box<Self>> {
        if c.traits().osdi
            || c.has_inductors()
            || !c.switches.is_empty()
            || c.charge_closure.is_some()
            || !c.core.shorts.is_empty()
        {
            return None;
        }
        let forest = VoltageForest::new(c, 0., DcTerms::CLEAN).ok()?;
        // Each free voltage must be a singleton, and the only branch
        // currents must be those eliminated by the forest.
        if forest.column.iter().flatten().count() != forest.dim
            || forest
                .column
                .iter()
                .enumerate()
                .any(|(i, k)| k.is_some() && (c.core.current_rows[i] || c.core.is_auxiliary_row(i)))
        {
            return None;
        }
        let n = forest.column.len();
        Some(Box::new(Self {
            sample: c.worker_without_probes(&[]).ok()?,
            forest,
            q: vec![0.; n],
            cap: Matrix::new(n),
            dx: vec![0.; n],
            flow: vec![0.; n],
        }))
    }

    // Fall back to the general certificate on coupling, a deficient
    // pivot, or any KVL correction. The offsets themselves change with
    // the sweep, so test the actual full-bias KVL at every point.
    pub(super) fn check(&mut self, x: &[f64], terms: DcTerms) -> Option<Check<Report>> {
        let c = &self.sample;
        if !c.dc_balanced(0., x, terms).ok()? {
            return Some(Err("unbalanced clean KCL or KVL"));
        }
        let mut w = c.workspace.lock().unwrap();
        if w.mode.limit || w.limited || w.used_probe_jacobian || w.used_probe_residual {
            return None;
        }
        let charge = c.transient_charge();
        charge.linear_into(x, 1, &mut self.q).ok()?;
        self.cap.reset_rows(x.len());
        self.cap.add_scaled(&charge.lin, 1.);
        for dev in &c.core.devices {
            if !dev.0.has_nonlinear_charge() {
                continue;
            }
            let nodes = dev.0.nodes();
            let out = w.newton_scratch.flow.sample(&*dev.0, 0., x);
            for (i, &pin) in nodes.iter().enumerate() {
                inject(&mut self.q, pin, out.q[i]);
                for (j, &other) in nodes.iter().enumerate() {
                    stamp(&mut self.cap, pin, other, out.jq[i * nodes.len() + j]);
                }
            }
        }
        if !crate::linear::all_finite(&self.q)
            || (0..x.len()).any(|i| self.cap.row(i).iter().any(|e| !e.1.is_finite()))
        {
            return None;
        }
        let j = &w.matrix;
        let f = &w.newton_scratch.flow.r;
        let cols = &self.forest.column;
        self.dx.fill(0.);
        for (i, col) in cols.iter().enumerate() {
            if c.core.current_rows[i] && f[i] != 0. {
                return None;
            }
            if col.is_some() {
                let pivot = j.get(i, i);
                if pivot == 0.
                    || !pivot.is_finite()
                    || j.row(i)
                        .iter()
                        .any(|&(k, v)| k != i && cols[k].is_some() && v != 0.)
                {
                    return None;
                }
                // Unit row equilibration of a scalar block.
                self.dx[i] = f[i] / pivot;
            }
        }
        // Recover the missing current corrections from the original KCL.
        for (i, r) in self.flow.iter_mut().enumerate() {
            *r = f[i] - j.boundary_product(i, &self.dx);
        }
        self.forest
            .bottom_up(&mut self.flow, |i, v| self.dx[i] = -v);
        Some(check_step(c, x, &self.dx).map(|()| Report::default()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{parse_netlist, Config, Simulator};

    #[test]
    fn segmented_pad_with_diode_contacts_preserves_midrail_bias() -> Result<()> {
        let c = parse_netlist(
            "Vdd vdd 0 1.8
Vin a 0 DC 0 AC 1
C1 a w 1p
R1 w w1 1
R2 w1 out 1
D1 0 out dx
D2 out vdd dx
C2 out 0 1p
.model dx d(is=1e-15 cjo=0.2p rs=0.5)",
        )?;
        // Equal reverse currents and equal contacts put the unloaded
        // wire at half the supply, even when both currents are below ABSTOL.
        for backend in [Backend::Auto, Backend::Sparse] {
            let run = |workers| -> Result<_> {
                let c = c.worker_clone()?;
                c.set_osdi_workers(workers);
                let x = c.dc(0., &backend)?;
                for name in ["w", "w1", "out"] {
                    assert!((x[c.node(name).unwrap().0] - 0.9).abs() < 1e-10);
                }
                c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap();
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            let one = run(1)?;
            assert_eq!(one, run(4)?);
            assert_eq!(one, run(8)?);
        }
        Ok(())
    }

    #[test]
    fn access_kcl_cannot_erase_a_weak_supply_tie() {
        for resistance in [1e14, 1e15] {
            // The first two rows are a private contact and its terminal.
            // Keep the reciprocal supply edge so the original audit sees
            // the weak cut, including its scale relative to the contact.
            let g = 1. / resistance;
            let mut a = Matrix::new(3);
            a.add(0, 0, 1.);
            a.add(0, 1, -1.);
            a.add(1, 0, -1.);
            a.add(1, 1, 1. + g);
            a.add(1, 2, -g);
            a.add(2, 1, -g);
            a.add(2, 2, 1. + g);
            let mut budget = Budget::default();
            budget.recheck_rank(&a);
            assert!(budget.block_failure.is_some());
            assert!(budget
                .rank_log
                .get_mut()
                .unwrap()
                .iter()
                .any(|p| p.weak_tie && p.unresolved_cut));
            let pairs = [(0, 1)];
            let (summed, _) = access_kcl_rows(&a, &[0.; 3], pairs).unwrap();
            assert!(crate::linear::check_live_rank(&summed).is_ok());
            budget.retry_access_rank(&a, pairs);
            assert!(budget.block_failure.is_some());
            assert!(!budget.reduced);
        }
    }

    #[test]
    fn access_conditioning_retry_requires_clean_correction() {
        let mut a = Matrix::new(2);
        a.add(0, 0, 1.);
        a.add(0, 1, -1.);
        a.add(1, 0, -1. + 1e-14);
        a.add(1, 1, 1.);
        let mut budget = Budget::default();
        budget.recheck_rank(&a);
        assert!(budget.block_failure.is_some());
        budget.retry_access_rank(&a, [(0, 1)]);
        assert!(budget.block_failure.is_none());
        assert!(budget.reduced);
    }

    #[test]
    fn lumped_rail_currents_keep_their_algebraic_rows() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let dd = b.node("dd");
        let ss = b.node("ss");
        let pad = b.node("pad");
        b.voltage(dd, GROUND, Source::Dc(1.));
        b.voltage(ss, GROUND, Source::Dc(0.));
        b.resistor(pad, GROUND, 50.);
        let id = b.l2e(SsL2e::new(dd, pad, ss, 50., Coupling::Lumped));
        let mut c = b.build()?;
        for logic in [crate::Logic::High, crate::Logic::Low] {
            c.driver_mut(id).drive(0., logic, 6, 6);
            let mut x = c.dc(0., &Backend::Auto)?;
            assert_eq!(c.dc_stats().clean_warning, None);
            assert_eq!(c.dc_stats().clean_open_modes, 0);
            x[c.physical_unknowns()] += 1e-3;
            assert_eq!(
                c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap_err(),
                "unbalanced clean KCL or KVL"
            );
        }
        Ok(())
    }

    #[test]
    fn native_gate_samples_in_the_owning_arena_and_restores_history() -> Result<()> {
        for (model, name) in [("limiter", "limiter"), ("limit_history", "resistor")] {
            let mut b = CircuitBuilder::with_mock_model(model)?;
            let p = b.node("p");
            b.add_osdi_instance(name, &[], &[], &[], &[p, p], 27.)?;
            b.resistor(p, GROUND, 10.);
            let c = b.build()?;
            let entry = c.sweep_snapshot().unwrap();
            c.accept_dc_root(0., &c.initial(), DcTerms::CLEAN).unwrap();
            let after = c.sweep_snapshot().unwrap();
            assert_eq!(entry[0].1.epoch(), after[0].1.epoch());
            assert_eq!(entry[0].1.prev_solve(), after[0].1.prev_solve());
            assert_eq!(entry[0].1.state_values(), after[0].1.state_values());
        }
        Ok(())
    }

    #[test]
    fn unlimited_correction_detects_high_impedance_errors_and_internal_cancellation() -> Result<()>
    {
        for internal in [false, true] {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let z = if internal { b.node("z") } else { a };
            if internal {
                b.resistor(a, z, 1.);
            }
            b.resistor(z, GROUND, 1e15);
            b.current(GROUND, a, Source::Dc(1e-12));
            let c = b.build()?;
            let zero = c.initial();
            assert!(c.dc_balanced(0., &zero, DcTerms::CLEAN)?);
            assert_eq!(
                c.accept_dc_root(0., &zero, DcTerms::CLEAN).unwrap_err(),
                "clean Newton correction exceeds tolerance"
            );
            let mut x = zero;
            x[z.0] = 1000.;
            x[a.0] = 1000. + if internal { 1e-12 } else { 0. };
            c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap();
        }
        Ok(())
    }

    #[test]
    fn conservation_storage_and_deficient_pivot_budget() -> Result<()> {
        for (injected, storage, expected) in [
            (0., 1e-15, None),
            (1e-14, 1e-15, Some("external current into open island")),
            (0., 0., Some("singular projected DC pencil")),
        ] {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let z = b.node("z");
            b.resistor(a, z, 1.);
            b.current(GROUND, a, Source::Dc(injected));
            b.capacitor(z, GROUND, storage);
            let c = b.build()?;
            let result = c.accept_dc_root(0., &c.initial(), DcTerms::CLEAN);
            assert_eq!(result.err(), expected);
        }
        let c = parse_netlist("C1 x y 1p")?;
        assert!(c.accept_dc_root(0., &c.initial(), DcTerms::CLEAN).is_err());
        for n in [64, 65] {
            let mut b = CircuitBuilder::new();
            for i in 0..n {
                let p = b.node(&format!("p{i}"));
                b.capacitor(p, GROUND, 1e-15);
            }
            let c = b.build()?;
            let result = c.accept_dc_root(0., &c.initial(), DcTerms::CLEAN);
            if n == 64 {
                assert_eq!(result.unwrap().open, 64);
            } else {
                assert_eq!(result.unwrap_err(), "more than 64 deficient DC pivots");
            }
        }
        Ok(())
    }

    #[test]
    fn holding_any_winding_removes_only_its_dc_circulation() -> Result<()> {
        for held in 0..3 {
            for second_loop in [false, true] {
                let mut b = CircuitBuilder::new();
                let a = b.node("a");
                let z = b.node("z");
                let windings = [
                    b.inductor(GROUND, a, 1e-6),
                    b.inductor(a, z, 2e-6),
                    b.inductor(z, GROUND, 3e-6),
                ];
                b.resistor(a, GROUND, 50.);
                b.resistor(z, GROUND, 50.);
                // The first two windings are tree edges, the third a chord.
                b.spice_ic(windings[held], 1e-3);
                let extra = second_loop.then(|| {
                    let p = b.node("p");
                    b.resistor(p, GROUND, 50.);
                    [b.inductor(z, p, 1e-6), b.inductor(p, a, 1e-6)]
                });
                let mut c = b.build()?;
                let x = c.initial_dc(&c.initial(), true, &Backend::Sparse)?;
                assert_eq!(c.dc_clamps(), &[windings[held]]);
                assert_eq!(c.dc_stats().clean_warning, None, "held L{}", held + 1);
                assert_eq!(c.dc_stats().clean_open_modes, 0);
                for row in windings {
                    assert!((x[row.0] - 1e-3).abs() < 1e-15);
                }
                // A shared loop still needs its own zero-current chord.
                for row in extra.into_iter().flatten() {
                    assert!(x[row.0].abs() < 1e-15);
                }
                // Without the hold, the same circulation is inadmissible.
                assert_eq!(
                    c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap_err(),
                    "clean Newton correction exceeds tolerance"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn winding_loop_requires_zero_dc_circulation_and_a_regular_pencil() -> Result<()> {
        // With only windings incident on b the physical index-two
        // warning must survive the DC circulation constraint.
        let deck = "V1 in 0 1\nR1 in a 50\nL1 a b 10u\nL2 b c 10u\nL3 c a 10u\nR2 c 0 50";
        for (load, warning) in [
            ("R3 b 0 50", None),
            ("", Some("regular index-two L/I cutset")),
        ] {
            let c = parse_netlist(&format!("{deck}\n{load}"))?;
            let mut x = c.dc(0., &Backend::Sparse)?;
            assert_eq!(c.dc_stats().clean_warning, warning);
            assert_eq!(c.dc_stats().clean_open_modes, 0);
            for name in ["l1", "l2", "l3"] {
                x[c.branch(name).unwrap().0] += 1e-3;
            }
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            assert_eq!(
                c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap_err(),
                "clean Newton correction exceeds tolerance"
            );
        }
        Ok(())
    }

    #[test]
    fn algebraic_subblock_and_both_fixed_pencil_rates() -> Result<()> {
        let c = parse_netlist("I1 0 x 1m\nL1 x 0 1u")?;
        let root = c.dc(0., &Backend::Sparse)?;
        assert!(
            c.accept_dc_root(0., &root, DcTerms::CLEAN)
                .unwrap()
                .index_two
        );
        for alpha in PENCIL_RATES {
            let mut g = Matrix::new(2);
            let mut cap = Matrix::new(2);
            g.add(0, 0, -alpha);
            cap.add(0, 0, 1.);
            cap.add(1, 1, 1.);
            cap.add(1, 0, 0.5);
            assert!(descriptor(&g, &cap, false).is_err());
        }
        let mut c = parse_netlist(
            "V1 vdd 0 1.8\nC1 vdd 0 1p\nC2 vdd 0 2p\nC3 vdd a 1p\nR1 a b 1\nC4 b 0 1p",
        )?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        let x = c.ac_bias(&Backend::Auto)?;
        let report = c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap();
        assert_eq!(report.open, 1);
        assert!(!report.index_two);
        assert_eq!(c.dc_stats().clean_open_modes, 1);
        Ok(())
    }

    // Keep explicit zero slots, as in a packed projected Jacobian.
    fn matrix<const N: usize>(rows: [[f64; N]; N]) -> Matrix {
        let mut a = Matrix::new(N);
        for (i, row) in rows.into_iter().enumerate() {
            a.replace_row(i, row.into_iter().enumerate().collect());
        }
        a.freeze();
        a
    }

    fn check_descriptor(
        j: &Matrix,
        c: &Matrix,
        inductive: bool,
        expected: Check<(usize, bool)>,
        cost: u64,
    ) {
        for limit in 0..=cost + 1 {
            let mut budget = Budget::new(limit);
            let result = classify(j, c, inductive, &mut budget).map(|r| (r.open, r.index_two));
            let verdict = if limit < cost {
                Err("PTC factorization budget exhausted")
            } else {
                expected
            };
            assert_eq!(result, verdict, "limit={limit}");
            assert_eq!(budget.remaining, limit.saturating_sub(cost));
        }
    }

    #[test]
    fn descriptor_ranks_and_logical_probe_costs() {
        check_descriptor(
            &matrix([[0.]]),
            &matrix([[1e-15]]),
            false,
            Ok((1, false)),
            0,
        );
        let laplacian = matrix([[1., -1.], [-1., 1.]]);
        let grounded = matrix([[1., 0.], [0., 0.]]);
        check_descriptor(
            &matrix([[1., -1.], [-1., 2.]]),
            &laplacian,
            false,
            Ok((0, false)),
            1,
        );
        // An open gate versus a floating resistor with no explicit empty row.
        check_descriptor(&grounded, &laplacian, false, Ok((1, false)), 5);
        check_descriptor(&laplacian, &grounded, false, Ok((1, false)), 4);
        check_descriptor(
            &laplacian,
            &laplacian,
            false,
            Err("singular projected DC pencil"),
            3,
        );

        // det(J + s C) = -s, but J restricted to ker(C) is zero.
        let j = matrix([[0., 1., 1.], [1., 0., 0.], [0., 0., 0.]]);
        let c = matrix([[0., 0., 0.], [0., 1., 0.], [0., 0., 1.]]);
        check_descriptor(&j, &c, false, Ok((1, true)), 5);

        // Full-rank inductive J. A conductance on the first algebraic
        // coordinate removes the cutset and the need for the two rates.
        let mut j = matrix([[0., 0., 1.], [0., 1., 1.], [1., 0., 0.]]);
        let c = matrix([[0., 0., 0.], [0., 0., 0.], [0., 0., -1e-6]]);
        check_descriptor(&j, &c, true, Ok((0, true)), 6);
        j.add(0, 0, 1.);
        check_descriptor(&j, &c, true, Ok((0, false)), 3);
    }

    #[test]
    fn disconnected_capacitive_islands_and_open_limit() {
        let islands = matrix([
            [2., -1., 0., 0.],
            [-1., 2., 0., 0.],
            [0., 0., 2., -1.],
            [0., 0., -1., 2.],
        ]);
        check_descriptor(&Matrix::new(4), &islands, false, Ok((4, false)), 9);
        let mut c = Matrix::new(MAX_OPEN + 1);
        for i in 0..c.dim() {
            c.add(i, i, 2.);
        }
        let j = Matrix::new(c.dim());
        let excess = Err("more than 64 deficient DC pivots");
        check_descriptor(&j, &c, false, excess, 1);
        for i in 1..c.dim() {
            c.add(i, i - 1, -1.);
            c.add(i - 1, i, -1.);
        }
        check_descriptor(&j, &c, false, excess, 2);
    }

    #[test]
    fn algebraic_rows_replay_shared_pivots_and_restore_cancelled_entries() {
        let c = matrix([
            [2., 2., 0., -2., 0.],
            [2., 4., 0., 0., 2.],
            [2., 4., 0., 0., 2.],
            [0., 2., 0., 2., 2.],
            [0., 0., 0., 0., 0.],
        ]);
        // Rows 2 and 3 both use the transformed row 1. Its residual
        // of 1 in column 3 falls below the relative cancellation cutoff.
        // In row 2 column 2 cancels at pivot 0 and returns at pivot 1.
        let j = matrix([
            [0., 0., 1., 1e15, 0.],
            [1., 0., 3., 1e15 + 1., 0.],
            [2., 1., 1., 1e15, 1.],
            [0., 2., 3., 1., 1.],
            [0., 0., 0., 1., 0.],
        ]);
        let aa = eliminate(&c, Some(&j)).unwrap();
        assert_eq!(aa.dim(), 3);
        assert_eq!(aa.row(0), &[(0, -2.), (1, 1.), (2, 1.)]);
        assert_eq!(aa.row(1), &[(0, 1.), (1, -3.), (2, -2.)]);
        assert_eq!(aa.row(2), &[(1, 1.)]);
    }

    #[test]
    fn pencil_matches_fresh_matrix_probes_at_zero_crossings() {
        // The first row loses a different column at each rate, with the
        // same nnz and row offsets. The second probe may become singular.
        let c = matrix([[1., 1.], [0., 0.]]);
        for second in [[1., 0.], [0., 1.], [1., 1.]] {
            let j = matrix([[-1., -1e9], second]);
            let mut fresh = Budget::new(2);
            let expected = PENCIL_RATES.into_iter().try_for_each(|alpha| {
                let mut a = Matrix::new(2);
                a.add_scaled(&j, 1.);
                a.add_scaled(&c, alpha);
                if fresh.full_rank(&a)? {
                    Ok(())
                } else {
                    Err("singular projected DC pencil")
                }
            });
            let mut reused = Budget::new(2);
            assert_eq!(pencil(&j, &c, &mut reused), expected);
            assert_eq!(reused.remaining, fresh.remaining);
        }
    }

    #[test]
    fn reused_ordering_still_selects_fresh_numeric_pivots() {
        let mut plan = None;
        let mut previous = None;
        for alpha in PENCIL_RATES {
            let v = alpha * 1e-5;
            let a = matrix([[1., v], [v, 1.]]);
            let mut expected = [1., -3.];
            let mut actual = expected;
            solve(&a, &mut expected).unwrap();
            solve_rows(
                &mut actual,
                a.nnz(),
                |i| a.row(i).iter().copied(),
                &mut plan,
            )
            .unwrap();
            assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
            let lu = &plan.as_ref().unwrap().lu;
            if let Some((symbolic, pivots)) = previous {
                assert!(Arc::ptr_eq(&symbolic, &lu.symbolic));
                assert_ne!(pivots, lu.row_perm);
            }
            previous = Some((lu.symbolic.clone(), lu.row_perm.clone()));
        }
    }

    #[test]
    fn elimination_keeps_empty_rows_and_combines_repeated_stamps() {
        for n in [0, 1, 128] {
            let mut j = Matrix::new(n);
            let mut c = Matrix::new(n);
            for i in 0..n {
                j.add(i, i, 2.);
                c.add(i, i, 1.);
                c.add(i, i, -1.);
            }
            let aa = eliminate(&c, Some(&j)).unwrap();
            assert_eq!(aa.dim(), n);
            for i in 0..n {
                assert_eq!(aa.row(i), &[(i, 2.)]);
                c.add(i, i, 1e-30);
            }
            assert_eq!(eliminate(&c, Some(&j)).unwrap().dim(), 0);
        }
    }

    #[test]
    fn wide_hub_distinguishes_index_two_from_singular() {
        // An algebraic branch constrains two leaves of a floating star.
        // Its difference row vanishes on the common mode of C.
        let hub = 512;
        let branch = 1025;
        let mut c = Matrix::new(branch + 1);
        let mut j = Matrix::new(branch + 1);
        for i in (0..branch).filter(|&i| i != hub) {
            c.add(i, i, 1.);
            c.add(hub, hub, 1.);
            c.add(i, hub, -1.);
            c.add(hub, i, -1.);
            j.add(i, i, 1.);
        }
        for (i, sign) in [(0, 1.), (1, -1.)] {
            j.add(i, branch, sign);
            j.add(branch, i, sign);
        }
        assert_eq!(elimination_order(&c).last(), Some(&hub));
        check_descriptor(&j, &c, false, Ok((1, true)), 6);
        j.replace_row(branch, Vec::new());
        assert_eq!(
            descriptor(&j, &c, false).unwrap_err(),
            "singular projected DC pencil"
        );
    }

    #[test]
    fn floating_capacitor_hub_stays_sparse_and_worker_invariant() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let hub = b.node("hub");
        for i in 0..640 {
            let leaf = b.node(&format!("tap{i}"));
            b.capacitor(hub, leaf, 2_f64.powi(-40));
            b.resistor(leaf, GROUND, 1024.);
            if i == 0 {
                b.current(GROUND, leaf, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
            }
        }
        let circuit = b.build()?;
        let (j, c) = circuit.jacobians(0., &circuit.initial())?;
        assert_eq!((hub.0, c.dim()), (0, 641));
        // Reference the original pivot order once, including both rate probes.
        pencil(&j, &c, &mut Budget::new(2)).unwrap();
        let natural = (0..c.dim()).collect::<Vec<_>>();
        let aa = eliminate_in_order(&c, Some(&j), &natural).unwrap();
        let index_two = !Budget::new(1).full_rank(&aa).unwrap();
        assert!(!index_two);

        let run = |workers| -> Result<_> {
            let mut worker = circuit.worker_clone()?;
            worker.set_osdi_workers(workers);
            let (j, c) = worker.jacobians(0., &worker.initial())?;
            let order = elimination_order(&c);
            // With at most one leaf left at the hub pivot, the star can
            // never form a clique. This bounds fill without a wall clock.
            assert!(order[c.dim() - 2..].contains(&hub.0));
            let report = descriptor(&j, &c, false).unwrap();
            assert_eq!((report.open, report.index_two), (1, index_two));
            let aa = eliminate(&c, Some(&j)).unwrap();
            assert_eq!(aa.dim(), 1);
            assert_eq!(aa.get(0, 0), 640. / 1024.);

            worker.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            assert!(worker.is_charge_row(hub.0));
            let config = Config {
                osdi_workers: workers,
                backend: Backend::Sparse,
                ..Config::default()
            };
            let mut sim = Simulator::new(worker, config, vec![], true)?;
            let mut bits = vec![aa.get(0, 0).to_bits()];
            for t in [0., 5e-10, 1e-9] {
                if t > 0. {
                    sim.advance(t)?;
                }
                bits.extend(sim.x.iter().map(|x| x.to_bits()));
            }
            assert!(sim.voltage(hub) > 0.);
            Ok((order, bits))
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn sparse_pex_pencil_with_two_open_gates_is_worker_invariant() -> Result<()> {
        use crate::circuit::workspace_tests::ALLOCATIONS;

        let mut b = CircuitBuilder::new();
        let wire: Vec<_> = (0..2048).map(|i| b.node(&format!("rc{i}"))).collect();
        b.resistor(wire[0], GROUND, 10.);
        for (i, &node) in wire.iter().enumerate() {
            b.capacitor(node, GROUND, 1e-16);
            if i > 0 {
                b.resistor(wire[i - 1], node, 2.);
                b.capacitor(wire[i - 1], node, 1e-15);
            }
            if i >= 4 {
                b.capacitor(wire[i - 4], node, 2e-16);
            }
        }
        for i in [512, 1536] {
            let gate = b.node(&format!("gate{i}"));
            b.capacitor(gate, wire[i], 2e-15);
            b.capacitor(gate, GROUND, 1e-15);
        }
        let circuit = b.build()?;
        let mut reference = None;
        for workers in [1, 4, 8] {
            circuit.set_osdi_workers(workers);
            let (j, c) = circuit.jacobians(0., &circuit.initial())?;
            assert_eq!(j.dim(), 2050);
            let stamps = [&j, &c].map(|a| {
                (0..a.dim())
                    .flat_map(|i| a.row(i).iter().map(move |&(k, v)| (i, k, v.to_bits())))
                    .collect::<Vec<_>>()
            });
            assert_eq!(reference.get_or_insert_with(|| stamps.clone()), &stamps);
            let mut budget = Budget::new(5);
            let start = std::time::Instant::now();
            ALLOCATIONS.set(Some(0));
            let report = classify(&j, &c, false, &mut budget).unwrap();
            let count = ALLOCATIONS.replace(None).unwrap();
            eprintln!(
                "PEX classify {workers}T {:?}, {count} allocations",
                start.elapsed()
            );
            // Guard against the quadratic carried map fill without a
            // machine-dependent time limit on shared CI runners.
            assert!(count < 64 * j.dim(), "{count} allocations");
            assert_eq!(
                (report.open, report.index_two, budget.remaining),
                (2, false, 0)
            );
        }
        Ok(())
    }

    impl ScaledRows {
        // Before the rank shortcut: independently scatter, search every pivot
        // and solve the zero RHS. The base revision shared one plan per pencil.
        pub(super) fn reference_rank(self, plan: &mut RankSlot, factors: &mut usize) -> Check<()> {
            let Self {
                offsets,
                columns,
                values,
                col,
            } = self;
            let n = col.len();
            if plan
                .as_ref()
                .is_none_or(|p| p.offsets != offsets || p.columns != columns)
            {
                let map = CscPattern::from_csr(n, &offsets, &columns)
                    .map_err(|_| "invalid DC pattern")?;
                let lu =
                    GpLu::analyze(&map.pattern).map_err(|_| "structurally deficient DC matrix")?;
                *plan = Some(Box::new(RankPlan {
                    offsets,
                    columns,
                    source: map.csr_to_csc,
                    lu,
                }));
            }
            let p = plan.as_mut().unwrap();
            let mut numeric = vec![0.; values.len()];
            for ((&slot, &j), v) in p.source.iter().zip(&p.columns).zip(values) {
                numeric[slot] = v / col[j];
            }
            *factors += 1;
            p.lu.load(&numeric)
                .and_then(|()| p.lu.factor_fresh_loaded())
                .map_err(|_| "singular DC pivot")?;
            let mut rhs = vec![0.; n];
            p.lu.solve(&mut rhs, &mut vec![0.; n]);
            if rhs.iter().zip(col).any(|(&d, s)| !(d / s).is_finite()) {
                return Err("non-finite DC correction");
            }
            Ok(())
        }
    }

    fn verdict(
        j: &Matrix,
        c: &Matrix,
        inductive: bool,
        budget: &mut Budget,
    ) -> Check<(usize, bool)> {
        classify(j, c, inductive, budget).map(|r| (r.open, r.index_two))
    }

    #[test]
    fn borderline_rank_and_index_match_uncached_pivots() {
        let mut seed = 0x9f59_2fdf_b079_0001_u64;
        let mut next = || {
            seed ^= seed << 13;
            seed ^= seed >> 7;
            seed ^= seed << 17;
            seed
        };
        let mut reused = Budget::default();
        let mut outcomes = [0; 3];
        for trial in 0..60_000 {
            // Straddle both exact zeros and the 32 epsilon cancellation
            // cutoff. Keep patterns for runs of trials, then change them
            // underneath the same plans. Independent binary scales vary
            // which diagonal passes the pivot threshold.
            let delta = if trial % 8 == 0 {
                0.
            } else {
                (next() as i32 % 36) as f64 * f64::EPSILON
            };
            let x = 1. + delta;
            let y = [0., delta, 1., -1., 0.1 * x][next() as usize % 5];
            let rate = PENCIL_RATES[next() as usize % 2];
            let (mut g, mut cap) = match (trial / 32) % 6 {
                0 => (
                    [[1., -1., y], [-1., x, 0.], [0.; 3]],
                    [[1., -1., 0.], [-1., x, y], [0., 0., 1.]],
                ),
                1 => (
                    [[0., 1., 1.], [1., y, 0.], [0.; 3]],
                    [[0.; 3], [0., 1., 0.], [0., 0., x]],
                ),
                2 => (
                    [[-rate * x, y, 1.], [0., 1., 1.], [0.; 3]],
                    [[1., 0., 0.], [0.; 3], [0., 0., 1.]],
                ),
                3 => (
                    [[1., -1., 1.], [-1., x, 1.], [1., y, 0.]],
                    [[0.; 3], [0.; 3], [0., 0., -1e-6]],
                ),
                4 => (
                    [[0.1 * x, 1., 1.], [1., y, 1.], [-1., 1., y]],
                    [[1., 1., y], [1., x, 0.], [y, 0., 0.]],
                ),
                _ => (
                    [[1., -1., 0.], [-1., x, 0.], [0.; 3]],
                    [[1., -1., 0.], [-1., 2., -1.], [0., -1., x]],
                ),
            };
            let mut scale = || {
                if trial % 5 == 0 {
                    1.
                } else {
                    2_f64.powi((next() as i32 % 48) * 2)
                }
            };
            let columns = [scale(), scale(), scale()];
            for i in 0..3 {
                let row = scale();
                for (k, &col) in columns.iter().enumerate() {
                    g[i][k] *= row * col;
                    cap[i][k] *= row * col;
                }
            }
            let (j, c) = (matrix(g), matrix(cap));
            let inductive = next() & 1 == 0;
            let mut fresh = Budget {
                reference: Reference::Fresh,
                ..Budget::new(32)
            };
            reused.restart(32);
            let expected = verdict(&j, &c, inductive, &mut fresh);
            let actual = verdict(&j, &c, inductive, &mut reused);
            assert_eq!(
                (actual, reused.remaining),
                (expected, fresh.remaining),
                "trial={trial}"
            );
            outcomes[actual.map_or(2, |(_, index)| usize::from(index))] += 1;
            assert_eq!(
                pencil(&j, &c, &mut reused),
                pencil(&j, &c, &mut fresh),
                "trial={trial}"
            );
            assert_eq!(reused.remaining, fresh.remaining);
        }
        eprintln!("60,000 randomized descriptors [index one, index two, rejected] = {outcomes:?}");
        assert!(outcomes.iter().all(|&n| n > 1000));
    }

    #[test]
    fn pex_mesh_rank_work_and_worker_bits() -> Result<()> {
        const WIDTH: usize = 16;
        const N: usize = WIDTH * 160;
        let mut b = CircuitBuilder::new();
        let mesh: Vec<_> = (0..N).map(|_| b.private_node()).collect();
        for (i, &v) in mesh.iter().enumerate() {
            let (x, y) = (i % WIDTH, i / WIDTH);
            b.capacitor(v, GROUND, 2e-16);
            if x != 0 {
                b.resistor(mesh[i - 1], v, if i % 7 == 0 { 2.5 } else { 2. });
                b.capacitor(mesh[i - 1], v, 1e-15);
            }
            if y != 0 {
                b.resistor(mesh[i - WIDTH], v, 4.);
            }
            // Distributed substrate contacts and capacitively coupled
            // floating gates, each one wire segment from a contact.
            if x % 4 == 1 && y % 4 == 1 {
                b.resistor(v, GROUND, 2.);
            }
            if x % 4 == 2 && y % 16 == 1 {
                let gate = b.private_node();
                b.capacitor(gate, v, 2e-15);
                b.capacitor(gate, GROUND, 2e-15);
            }
        }
        let circuit = b.build()?;
        let mut reference = None;
        for workers in [1, 4, 8] {
            circuit.set_osdi_workers(workers);
            let (j, c) = circuit.jacobians(0., &circuit.initial())?;
            assert_eq!(j.dim(), N + 40);
            for rates_only in [false, true] {
                let run = |mode| {
                    let mut budget = Budget {
                        reference: mode,
                        ..Budget::new(5)
                    };
                    let start = std::time::Instant::now();
                    let result = if rates_only {
                        pencil(&j, &c, &mut budget).map(|_| (0, false))
                    } else {
                        verdict(&j, &c, false, &mut budget)
                    };
                    let ms = start.elapsed().as_secs_f64() * 1000.;
                    let expected = if rates_only {
                        (0, false, 3)
                    } else {
                        (40, false, 0)
                    };
                    let (open, index) = result.unwrap();
                    assert_eq!((open, index, budget.remaining), expected);
                    (ms, budget.factors)
                };
                let (fresh, count) = run(Reference::Fresh);
                let (base, old) = run(Reference::Base);
                let (now, new) = run(Reference::Off);
                let name = if rates_only { "pencil" } else { "classify" };
                eprintln!(
                    "PEX 2600 {name} {workers}T LU {old}->{new} fresh={fresh:.3} ms \
                     base={base:.3} ms optimized={now:.3} ms speedup={:.2}x",
                    base / now
                );
                assert_eq!(count, old);
                assert_eq!(old, if rates_only { 2 } else { 3 });
                assert_eq!(new, 0);
            }
            // An active drain controlled by an open gate defeats the
            // dominance test. Exercise full, identical and partial LU.
            let mut active = j.clone();
            active.add(0, N, 2.);
            let mut audit = Budget::default();
            for (step, change) in [0., 0., 0.01].into_iter().enumerate() {
                active.add(0, N, change);
                audit.restart(5);
                let mut fresh = Budget {
                    reference: Reference::Fresh,
                    ..Budget::new(5)
                };
                let start = std::time::Instant::now();
                let expected = verdict(&active, &c, false, &mut fresh);
                let before = start.elapsed().as_secs_f64() * 1000.;
                let factors = audit.factors;
                let start = std::time::Instant::now();
                let actual = verdict(&active, &c, false, &mut audit);
                let after = start.elapsed().as_secs_f64() * 1000.;
                eprintln!(
                    "active {workers}T step={step} LU {}->{} fresh={before:.3} ms \
                     optimized={after:.3} ms speedup={:.2}x",
                    fresh.factors,
                    audit.factors - factors,
                    before / after
                );
                assert_eq!(expected, Ok((40, false)));
                assert_eq!(actual, expected);
                assert_eq!(audit.remaining, fresh.remaining);
                assert_eq!(audit.factors, [3, 3, 6][step]);
            }
            let mut rates = audit.rates.unwrap();
            for plan in rates.iter().chain([&audit.direct]).flatten() {
                let stats = plan.lu.stats;
                assert!(stats.refactor_identity > 0 && stats.refactor_partial > 0);
            }
            let mut bits = Vec::new();
            for (alpha, plan) in PENCIL_RATES.into_iter().zip(&mut rates) {
                let mut a = active.clone();
                a.add_scaled(&c, alpha);
                let mut rhs = vec![0.; a.dim()];
                rhs[0] = 1e-3;
                let mut fresh = rhs.clone();
                solve(&a, &mut fresh).unwrap();
                let previous = plan.as_ref().unwrap().lu.stats.refactor_identity;
                solve_rows(&mut rhs, a.nnz(), |i| a.row(i).iter().copied(), plan).unwrap();
                assert_eq!(
                    plan.as_ref().unwrap().lu.stats.refactor_identity,
                    previous + 1
                );
                assert!(crate::sparse_lu::same_stamp(&rhs, &fresh));
                bits.extend(rhs.into_iter().map(f64::to_bits));
            }
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
        Ok(())
    }

    fn recover(c: &Circuit) -> Result<Vec<f64>> {
        let stop = AtomicBool::new(false);
        let terms = DcTerms::CLEAN;
        let nested = c.nested_dc(0., &Backend::Sparse, terms, &None)?;
        assert_eq!(terms.g, 0.);
        c.accept_dc_root(0., &nested, terms).unwrap();
        for index in 0..LANES {
            // The SCC solver requires nonlinear blocks. The device hold
            // exercises all four variants with the nonlinear channel.
            if index % 5 == 4 && !c.traits().nl_static {
                continue;
            }
            let mut search = DcSearch::new(c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
            let x = search.lane(&c.initial(), index, false)?;
            assert_eq!(search.terms.g, 0.0, "lane {index}");
            c.accept_dc_root(0., &x, search.terms).unwrap();
        }
        ptc(c, &c.initial(), terms)
    }

    fn ptc(c: &Circuit, seed: &[f64], terms: DcTerms) -> Result<Vec<f64>> {
        let stop = AtomicBool::new(false);
        let search = DcSearch::new(c, 0., &Backend::Sparse, terms, &stop);
        let root = search.implicit_ptc(seed, true)?;
        assert_eq!(search.terms.g.to_bits(), 0.0_f64.to_bits());
        c.accept_dc_root(0., &root, terms).unwrap();
        Ok(root)
    }

    #[test]
    fn ptc_cold_root_ignores_prior_samples_and_worker_count() -> Result<()> {
        let mut b = CircuitBuilder::with_mock_model("limit_history")?;
        let p = b.node("p");
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, GROUND], 27.)?;
        b.voltage(p, GROUND, Source::Dc(1.));
        b.capacitor(p, GROUND, 1e-12);
        let c = b.build()?;
        let mut reference = None;
        for workers in [1, 4, 8] {
            c.set_osdi_workers(workers);
            for v in [-2., 3.] {
                let mut seed = c.initial();
                seed[p.0] = v;
                assert!(!c.dc_balanced(0., &seed, DcTerms::CLEAN)?);
                let prior = c.sweep_snapshot().unwrap();
                assert_eq!(prior[0].1.state_values()[0], v);
                let x = ptc(&c, &seed, DcTerms::CLEAN)?;
                assert_eq!(x[p.0], 1.);
                let bits: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
                assert_eq!(*reference.get_or_insert_with(|| bits.clone()), bits);
                let hash = crate::integrate::hash_state(0xcbf29ce484222325, 0., &x);
                eprintln!("cold {workers}T seed={v} hash={hash:016x}");
            }
        }
        Ok(())
    }

    // Only the original solver's deterministic exhaustion is admissible
    // when the recovery implementation is reverted. Any returned vector
    // must pass the independent physical audit, even on that revision.
    fn recovered(c: &Circuit, seed: &[f64]) -> Result<Option<Vec<f64>>> {
        match ptc(c, seed, DcTerms::CLEAN) {
            Ok(x) => Ok(Some(x)),
            Err(e) => {
                let message = e.to_string();
                eprintln!("recovery diagnostic: {message}");
                assert!(
                    message.starts_with("singular sparse pivot at ordered column ")
                        || message == "implicit pseudo-time continuation stalled",
                    "{message}"
                );
                assert_eq!(
                    ptc(c, seed, DcTerms::CLEAN).unwrap_err().to_string(),
                    message
                );
                Ok(None)
            }
        }
    }

    fn cutoff(b: &mut CircuitBuilder, rail: Node, name: &str, gmin: f64) -> Node {
        let d = b.node(name);
        let mut m = Mos1::level1(crate::MosType::Nmos, [d, GROUND, GROUND, GROUND]);
        m.vth = 0.5;
        m.gmin = gmin;
        m.isat = 0.;
        b.mos1(m);
        b.capacitor(d, rail, 1e-12);
        b.capacitor(d, GROUND, 1e-12);
        d
    }

    fn weak_cut(native: bool) -> Result<()> {
        let mut b = CircuitBuilder::new();
        b.set_netlist_gmin(1e-12)?;
        let rail = b.node("rail");
        b.voltage(rail, GROUND, Source::Dc(0.8));
        let d = b.node("d");
        let e = b.node("e");
        b.resistor(d, e, 1.);
        b.resistor(e, rail, 1e15);
        let pins = [d, GROUND, GROUND, GROUND];
        if native {
            let path = std::path::Path::new("bsim_cutoff");
            let mut cache = crate::DeckModelCache::default();
            cache.register_library(path, &CircuitBuilder::mock_osdi_library("bsim_cutoff")?);
            cache.attach_registered(&mut b, path)?;
            b.add_osdi_instance("bsim3v3", &[], &[], &[], &pins, 27.)?;
        } else {
            let mut m = Mos1::level1(crate::MosType::Nmos, pins);
            m.vth = 0.5;
            m.gmin = 1e-12;
            m.isat = 0.;
            b.mos1(m);
        }
        let c = b.build()?;
        if native {
            assert_eq!(c.osdi_mos_terminals(0), Some(pins));
        }
        // The entire leakage is below ABSTOL. The common-mode Newton
        // correction still has to see both crossing conductances.
        let mut bad = c.initial();
        for n in [rail, d, e] {
            bad[n.0] = 0.8;
        }
        assert!(c.dc_balanced(0., &bad, DcTerms::CLEAN)?);
        assert_eq!(
            c.accept_dc_root(0., &bad, DcTerms::CLEAN).unwrap_err(),
            "clean Newton correction exceeds tolerance"
        );
        let expected = 0.8 * 1e-15 / 1.001e-12;
        // Forming 1 S + 1 pS in the direct solve loses low bits of the
        // small pivot. Allow 0.1 uV at the physical endpoint.
        for root in [c.dc(0., &Backend::Sparse)?, ptc(&c, &bad, DcTerms::CLEAN)?] {
            eprintln!("native={native} weak cut {root:?}");
            for n in [d, e] {
                assert!((root[n.0] - expected).abs() < 1e-7, "{root:?}");
            }
            assert_eq!(c.accept_dc_root(0., &root, DcTerms::CLEAN).unwrap().open, 0);
        }
        Ok(())
    }

    #[test]
    fn mos1_leakage_across_a_resolved_weak_cut() -> Result<()> {
        weak_cut(false)
    }

    #[test]
    fn native_mos_leakage_across_a_resolved_weak_cut() -> Result<()> {
        weak_cut(true)
    }

    #[test]
    fn ptc_full_rank_cutoff_retains_its_conductive_root() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        b.voltage(rail, GROUND, Source::Dc(1.8));
        let d = cutoff(&mut b, rail, "d", 1e-12);
        let c = b.build()?;
        let mut root = ptc(&c, &c.initial(), DcTerms::CLEAN)?;
        assert!(root[d.0].abs() < 1e-8, "{root:?}");
        assert_eq!(c.accept_dc_root(0., &root, DcTerms::CLEAN).unwrap().open, 0);
        root[d.0] = 0.9;
        assert!(c.accept_dc_root(0., &root, DcTerms::CLEAN).is_err());
        Ok(())
    }

    // A reverse junction feeds 10 fA into a storage node returned through
    // a much weaker junction. Every voltage below 0.35 V balances within
    // ABSTOL, so only the Newton correction shows that the node must move.
    #[test]
    fn ptc_integrates_a_leakage_fed_node_below_abstol() -> Result<()> {
        let c = parse_netlist(
            "V1 rail 0 1.8
R1 rail far 1m
D1 leak far feed
R2 leak tap 1m
D2 tap 0 return
C1 leak 0 1p
.model feed d(is=1e-14)
.model return d(is=1e-18)
.options gmin=0",
        )?;
        let [leak, tap] = ["leak", "tap"].map(|name| c.node(name).unwrap().0);
        // Cold storage at its start passes the residual test on its own.
        let mut still = c.initial();
        for name in ["rail", "far"] {
            still[c.node(name).unwrap().0] = 1.8;
        }
        assert!(c.dc_balanced(0., &still, DcTerms::CLEAN)?);
        assert!(c.accept_dc_root(0., &still, DcTerms::CLEAN).is_err());
        // The built-in diode uses VT = 25.85 mV unless the card sets it.
        let expected = 0.02585 * f64::ln(1. + 1e4);
        let mut reference = None;
        for workers in [1, 4, 8] {
            c.set_osdi_workers(workers);
            // The helper repeats the clean audit with a literal 0.0 S shunt.
            let x = ptc(&c, &c.initial(), DcTerms::CLEAN)?;
            for i in [leak, tap] {
                assert!((x[i] - expected).abs() < 1e-6, "{} {expected}", x[i]);
            }
            let bits: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
            assert_eq!(*reference.get_or_insert_with(|| bits.clone()), bits);
        }
        Ok(())
    }

    #[test]
    fn ptc_cutoff_pex_drain_has_a_neutral_storage_mode() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("vdd");
        b.voltage(rail, GROUND, Source::Dc(1.8));
        let d = cutoff(&mut b, rail, "xamp.m1_d#", 0.);
        let c = b.build()?;
        if let Some(x) = recovered(&c, &c.initial())? {
            assert!((x[d.0] - 0.9).abs() < 1e-8, "{x:?}");
            let report = c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap();
            assert_eq!(report.open, 1);
            assert!(!report.index_two);
            eprintln!("cutoff clean drain={} V", x[d.0]);
        }
        Ok(())
    }

    #[test]
    fn ptc_passive_charge_equation_survives_the_moving_diagonal() -> Result<()> {
        let mut c = parse_netlist("V1 rail 0 1.8\nC1 rail a 2f\nR1 a b 10\nC2 b 0 1f")?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        let a = c.node("a").unwrap().0;
        assert!(c.is_charge_row(a));
        if let Some(x) = recovered(&c, &c.initial())? {
            assert!((x[a] - 1.2).abs() < 1e-8, "{x:?}");
            c.check_island_charge(&x, &c.charges_at(0., &x)?)?;
            eprintln!("passive clean island={} V", x[a]);
        }
        Ok(())
    }

    fn unused_cmos_pins(count: usize) -> Result<Circuit> {
        use crate::MosType::{Nmos, Pmos};
        let mut b = CircuitBuilder::new();
        let vdd = b.node("vdd");
        b.voltage(vdd, GROUND, Source::Dc(1.8));
        let mut previous = None;
        for i in 0..count {
            let pin = b.node(&format!("xldo.ui_in[{}]", if count == 1 { 2 } else { i }));
            let y = b.node(&format!("out{i}"));
            b.capacitor(pin, vdd, (8. + i as f64) * 1e-15);
            b.capacitor(pin, GROUND, 12e-15);
            if let Some(other) = previous {
                b.capacitor(pin, other, 4e-15);
            }
            previous = Some(pin);
            b.mos1(Mos1::new(Nmos, y, pin, GROUND, GROUND));
            b.mos1(Mos1::new(Pmos, y, pin, vdd, vdd));
            b.capacitor(y, GROUND, 5e-15);
        }
        b.build()
    }

    fn check_unused_cmos_pins(count: usize) -> Result<()> {
        let c = unused_cmos_pins(count)?;
        let gate = c.node("xldo.ui_in[2]").unwrap();
        let q0 = c.charges_at(0., &c.initial())?;
        let mut strict = c.worker_clone()?;
        strict.plan_floats(FloatPolicy::StrictConductive, &[])?;
        assert!(strict.dc_path_witness(true).unwrap().contains("ui_in"));
        assert!(strict.dc(0., &Backend::Sparse).is_err());
        assert!(Simulator::new(strict, Config::default(), vec![], true).is_err());

        let mut reference = None;
        for workers in [1, 4, 8] {
            let mut worker = c.worker_clone()?;
            worker.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            assert!(worker.is_charge_row(gate.0));
            assert_eq!(worker.enable_star_mesh(), 0);
            worker.set_osdi_workers(workers);
            let bias = worker.ac_bias(&Backend::Sparse)?;
            assert_eq!(worker.dc_stats().stage, 7);
            let report = worker.accept_dc_root(0., &bias, DcTerms::CLEAN).unwrap();
            assert_eq!(report.open, count);
            let config = Config {
                osdi_workers: workers,
                backend: Backend::Sparse,
                max_step: 1e-10,
                ..Config::default()
            };
            let mut sim = Simulator::new(worker, config, vec![], true)?;
            let stats = sim.circuit.dc_stats();
            assert_eq!(stats.stage, 7);
            assert_eq!(stats.clean_warning, None);
            assert_eq!(stats.clean_open_modes, count);
            assert!(sim.circuit.dc_clamps().is_empty());
            let terms = DcTerms::FROZEN;
            assert_eq!(terms.g.to_bits(), 0.0_f64.to_bits());
            let report = sim.circuit.accept_dc_root(0., &sim.x, terms).unwrap();
            assert_eq!(report.open, count);
            // The inverter output must be biased by the *released* gate.
            // A post-solve gate projection leaves a conducting channel
            // with an unbalanced drain even when its charge looks correct.
            assert!(sim
                .circuit
                .dc_residual(0., &sim.x)?
                .iter()
                .all(|i| i.abs() < 1e-10));
            let pins = sim
                .circuit
                .named_voltages()
                .filter_map(|(name, n)| name.starts_with("xldo.ui_in").then_some(n.0))
                .collect::<Vec<_>>();
            assert_eq!(pins.len(), count);
            let mut trace = Vec::new();
            for end in [0., 1e-10, 2e-10] {
                if end > 0. {
                    sim.advance(end)?;
                }
                let q = sim.circuit.charges_at(end, &sim.x)?;
                for &i in &pins {
                    assert!(sim.x[i] > 0. && sim.x[i] < 1.8);
                    assert!((bias[i] - sim.x[i]).abs() < 1e-6);
                    assert!((q[i] - q0[i]).abs() < 1e-21, "pin {i}: {:?}", q[i] - q0[i]);
                }
                trace.extend(sim.x.iter().map(|x| x.to_bits()));
            }
            eprintln!(
                "unused pins={count} {workers}T stage={} iterations={} gate={} V",
                stats.stage, stats.iterations, bias[gate.0]
            );
            assert_eq!(*reference.get_or_insert_with(|| trace.clone()), trace);
        }
        Ok(())
    }

    #[test]
    fn unused_cmos_input_with_pex_caps_requires_charge_closure() -> Result<()> {
        check_unused_cmos_pins(1)
    }

    #[test]
    fn eight_capacitively_coupled_unused_cmos_inputs_keep_separate_charges() -> Result<()> {
        check_unused_cmos_pins(8)
    }

    #[test]
    fn inter_pin_capacitor_uses_gate_storage_for_common_mode() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let vdd = b.node("vdd");
        let a = b.node("a");
        let z = b.node("z");
        b.voltage(vdd, GROUND, Source::Pwl(vec![(0., 1.8), (1e-9, 0.9)]));
        b.capacitor(a, z, 1e-15);
        for (gate, rail) in [(a, GROUND), (z, vdd)] {
            let mut m = Mos1::level1(crate::MosType::Nmos, [rail, gate, rail, rail]);
            m.cgbo = 1e-15 / m.l;
            b.mos1(m);
        }
        let mut c = b.build()?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        // Three equal capacitors in series, with only the middle one
        // visible in the explicit parasitic network.
        let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
        for (t, supply) in [(0., 1.8), (1e-9, 0.9)] {
            if t > 0. {
                sim.advance(t)?;
            }
            assert!((sim.voltage(a) - supply / 3.).abs() < 1e-9);
            assert!((sim.voltage(z) - 2. * supply / 3.).abs() < 1e-9);
        }
        Ok(())
    }

    #[test]
    fn native_gate_and_resistive_stub_share_one_charge_target() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let path = std::path::Path::new("bsim_cutoff");
        let mut cache = crate::DeckModelCache::default();
        cache.register_library(path, &CircuitBuilder::mock_osdi_library("bsim_cutoff")?);
        cache.attach_registered(&mut b, path)?;
        let vdd = b.node("vdd");
        let pin = b.node("pin");
        let gate = b.node("gate");
        let stub = b.node("stub");
        b.voltage(vdd, GROUND, Source::Dc(1.8));
        b.add_osdi_instance("bsim3v3", &[], &[], &[], &[vdd, gate, GROUND, GROUND], 27.)?;
        b.resistor(pin, gate, 20.);
        b.capacitor(pin, vdd, 2e-15);
        b.capacitor(gate, stub, 2e-15);
        b.capacitor(stub, GROUND, 2e-15);
        let mut c = b.build()?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        let x = c.ac_bias(&Backend::Sparse)?;
        assert_eq!(c.dc_stats().clean_open_modes, 2);
        // Three equal series capacitors. The resistor is a short only at DC.
        assert!((x[pin.0] - 1.2).abs() < 1e-9);
        assert!((x[gate.0] - 1.2).abs() < 1e-9);
        assert!((x[stub.0] - 0.6).abs() < 1e-9);
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[gate])?;
        assert!(c.charge_closure.is_none());
        Ok(())
    }

    #[test]
    fn undriven_gate_level1_osdi_and_builtin_bsim4_conserve_charge() -> Result<()> {
        let path = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
        let mut oracle = None;
        for (level, osdi) in [(1, false), (54, true), (54, false)] {
            let mut b = CircuitBuilder::new();
            if osdi {
                if !path.is_file() {
                    continue;
                }
                b.attach_bsim4_fixture(&path)?;
            }
            let calls = b.track_native_bsim4();
            let vdd = b.node("vdd");
            let gate = b.node("gate");
            b.voltage(vdd, GROUND, Source::Dc(1.8));
            b.capacitor(gate, vdd, 20e-15);
            b.capacitor(gate, GROUND, 10e-15);
            let pins = [vdd, gate, GROUND, GROUND];
            if level == 1 {
                b.mos1(Mos1::level1(crate::MosType::Nmos, pins));
            } else {
                b.add_osdi_instance(
                    "nmos",
                    &[("level".into(), 54.), ("vth0".into(), 0.45)],
                    &[],
                    &[("l".into(), 160e-9), ("w".into(), 1.1e-6)],
                    &pins,
                    27.,
                )?;
            }
            let c = b.build()?;
            assert_eq!(c.osdi_model_info(0).is_some(), osdi);
            let q0 = c.charges_at(0., &c.initial())?[gate.0];
            let mut reference = None;
            for workers in [1, 4, 8] {
                let mut worker = c.worker_clone()?;
                worker.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
                let config = Config {
                    osdi_workers: workers,
                    backend: Backend::Sparse,
                    max_step: 1e-10,
                    ..Config::default()
                };
                let mut sim = Simulator::new(worker, config, vec![], true)?;
                let v = sim.voltage(gate);
                eprintln!("level={level} osdi={osdi} {workers}T gate={v}");
                assert!(sim.circuit.is_charge_row(gate.0));
                assert_eq!(sim.circuit.dc_stats().clean_open_modes, 1);
                assert_eq!(DcTerms::FROZEN.g.to_bits(), 0.0_f64.to_bits());
                assert!(sim.circuit.dc_clamps().is_empty());
                let (conductance, _) = sim.circuit.jacobians(0., &sim.x)?;
                assert!(conductance.row(gate.0).iter().all(|&(_, g)| g == 0.));
                if level == 1 {
                    assert!((v - 1.2).abs() < 1e-12);
                } else if osdi {
                    oracle = Some(v);
                } else if let Some(expected) = oracle {
                    assert!((v - expected).abs() < 1e-8);
                }
                let mut bits = Vec::new();
                for t in [0., 1e-10, 2e-10] {
                    if t > 0. {
                        sim.advance(t)?;
                    }
                    let q = sim.circuit.charges_at(t, &sim.x)?;
                    assert!((q[gate.0] - q0).abs() < 1e-21);
                    bits.extend(sim.x.iter().chain(&q).map(|x| x.to_bits()));
                }
                assert_eq!(*reference.get_or_insert_with(|| bits.clone()), bits);
            }
            assert_eq!(calls().0 > 0, level == 54 && !osdi);
        }
        Ok(())
    }

    // No resistor, capacitor or source touches the net. Only the charge of
    // the four gates determines its voltage.
    #[test]
    fn net_of_only_bsim4_gates_closes_on_gate_charge() -> Result<()> {
        let path = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
        let mut oracle: Option<Vec<f64>> = None;
        for osdi in [true, false] {
            let mut b = CircuitBuilder::new();
            if osdi {
                if !path.is_file() {
                    continue;
                }
                b.attach_bsim4_fixture(&path)?;
            }
            let calls = b.track_native_bsim4();
            let vdd = b.node("vdd");
            let gate = b.node("gate");
            let supply = vec![(0., 1.8), (1e-9, 1.8), (2e-9, 1.5)];
            b.voltage(vdd, GROUND, Source::Pwl(supply));
            for i in 0..4 {
                let drain = b.node(&format!("d{i}"));
                b.resistor(drain, GROUND, 1e4);
                b.add_osdi_instance(
                    "pmos",
                    &[("level".into(), 54.), ("vth0".into(), -0.45)],
                    &[],
                    &[("l".into(), 160e-9), ("w".into(), 1e-6 * f64::from(i + 1))],
                    &[drain, gate, vdd, vdd],
                    27.,
                )?;
            }
            let mut c = b.build()?;
            assert_eq!(c.osdi_model_info(0).is_some(), osdi);
            assert_eq!(c.unreferenced_nodes(), ["gate"]);
            c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            assert_eq!(c.charge_closure.as_ref().unwrap().components.len(), 1);
            let note = c.charge_closure_note().unwrap();
            assert!(note.contains("(1 floating component(s)"), "{note}");
            assert!(note.contains("artificial shunt 0.0 S"), "{note}");
            let q0 = c.charges_at(0., &c.initial())?[gate.0];
            let mut reference = None;
            for workers in [1, 4, 8] {
                let mut worker = c.worker_clone()?;
                worker.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
                worker.set_osdi_workers(workers);
                let bias = worker.ac_bias(&Backend::Sparse)?;
                let config = Config {
                    osdi_workers: workers,
                    backend: Backend::Sparse,
                    max_step: 5e-11,
                    ..Config::default()
                };
                let mut sim = Simulator::new(worker, config, vec![], true)?;
                assert!(sim.circuit.is_charge_row(gate.0));
                assert_eq!(sim.circuit.dc_stats().clean_open_modes, 1);
                assert_eq!(DcTerms::FROZEN.g.to_bits(), 0.0_f64.to_bits());
                assert!(sim.circuit.dc_clamps().is_empty());
                let (conductance, _) = sim.circuit.jacobians(0., &sim.x)?;
                assert!(conductance.row(gate.0).iter().all(|&(_, g)| g == 0.));
                let mut trace = bias.clone();
                let mut wave = vec![bias[gate.0]];
                for t in [0., 1e-9, 1.5e-9, 2e-9, 3e-9] {
                    if t > 0. {
                        sim.advance(t)?;
                    }
                    let q = sim.circuit.charges_at(t, &sim.x)?;
                    assert!((q[gate.0] - q0).abs() < 1e-19, "{t}: {}", q[gate.0] - q0);
                    trace.extend(sim.x.iter().chain(&q));
                    wave.push(sim.voltage(gate));
                }
                // The supply falls by 300 mV and carries the gate with it.
                assert!((wave[0] - wave[1]).abs() < 1e-9);
                assert!(wave[2] - wave[5] > 0.05, "{wave:?}");
                let bits: Vec<_> = trace.iter().map(|v| v.to_bits()).collect();
                assert_eq!(*reference.get_or_insert_with(|| bits.clone()), bits);
                eprintln!("osdi={osdi} {workers}T gate={wave:?}");
                for (a, b) in oracle.get_or_insert_with(|| wave.clone()).iter().zip(&wave) {
                    assert!((a - b).abs() < 1e-6, "{a} {b}");
                }
            }
            assert_eq!(calls().0 > 0, !osdi);

            // Strict analyses still report the missing conductive reference.
            c.plan_floats(FloatPolicy::StrictConductive, &[])?;
            assert!(c.dc(0., &Backend::Sparse).is_err());
        }
        Ok(())
    }

    #[test]
    fn builtin_bsim4_gate_roles_are_exclusive_across_lanes() -> Result<()> {
        let deck = ".model n nmos level=54 rbodymod=1 tnoimod=1
V1 dd 0 1.8
M1 dd a 0 0 n
M2 dd b 0 0 n
M3 dd a 0 0 n
C1 a dd 1p
C2 b 0 1p";
        let mut c = parse_netlist(deck)?;
        let [a, b] = ["a", "b"].map(|name| c.node(name).unwrap());
        assert_eq!(c.core.bsim4_batches.len(), 1);
        assert_eq!(c.unreferenced_nodes(), ["a", "b"]);
        c.plan_floats(FloatPolicy::StrictConductive, &[])?;
        assert!(c.dc(0., &Backend::Sparse).is_err());
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert!(c.is_charge_row(a.0) && c.is_charge_row(b.0));
        assert_eq!(c.charge_closure.as_ref().unwrap().components.len(), 2);

        for extra in [
            "M4 a dd 0 0 n",
            "M4 dd dd a 0 n",
            "M4 dd dd 0 a n",
            "M4 a a 0 0 n",
            "R1 a 0 1e15",
            "V2 a 0 0.3",
        ] {
            let mut c = parse_netlist(&format!("{deck}\n{extra}"))?;
            c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            assert!(!c.is_charge_row(a.0) && c.is_charge_row(b.0), "{extra}");
        }
        let mut c = parse_netlist(&format!("{deck}\nI1 a 0 1e-18"))?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert!(c.charge_closure.is_none());
        Ok(())
    }

    #[test]
    fn insulated_gate_closure_preserves_real_leakage_and_vetoes_drives() -> Result<()> {
        let deck = "V1 vdd 0 1.8\nM1 y gate 0 0 n\n.model n nmos(level=1 vto=0.4)\nR1 y vdd 1k\nC1 gate vdd 2f\nC2 gate 0 1f";
        for extra in [
            "R2 gate 0 1e15",
            "I1 gate 0 1e-18",
            ".nodeset v(gate)=0",
            ".ic v(gate)=0.3",
        ] {
            let mut c = parse_netlist(&format!("{deck}\n{extra}"))?;
            c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            assert!(c.charge_closure.is_none(), "{extra}");
            if extra.starts_with('R') {
                let x = c.ac_bias(&Backend::Sparse)?;
                assert!(x[c.node("gate").unwrap().0].abs() < 1e-9);
            }
        }
        Ok(())
    }

    #[test]
    fn ptc_cmos_chain_floating_diffusion_and_budget() -> Result<()> {
        use crate::MosType::{Nmos, Pmos};
        let mut b = CircuitBuilder::new();
        let rail = b.node("vdd");
        b.voltage(rail, GROUND, Source::Dc(1.8));
        let mut gate = rail;
        for name in ["a", "b", "out"] {
            let d = b.node(name);
            b.mos1(Mos1::new(Pmos, d, gate, rail, rail));
            b.mos1(Mos1::new(Nmos, d, gate, GROUND, GROUND));
            b.capacitor(d, GROUND, 1e-14);
            gate = d;
        }
        let float = cutoff(&mut b, rail, "bridge.d#", 0.);
        let weak = cutoff(&mut b, rail, "bridge.s#", 1e-12);
        let c = b.build()?;
        let mut reference = None;
        for workers in [1, 4, 8] {
            c.set_osdi_workers(workers);
            for v in [0., 1.8] {
                let mut seed = c.initial();
                seed[gate.0] = v;
                seed[float.0] = v;
                seed[weak.0] = v;
                assert!(!c.dc_balanced(0., &seed, DcTerms::CLEAN)?);
                let bits = recovered(&c, &seed)?.map(|x| {
                    assert!(x[gate.0].abs() < 1e-6);
                    assert!((x[float.0] - 0.9).abs() < 1e-8);
                    assert!(x[weak.0].abs() < 1e-8);
                    let report = c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap();
                    assert_eq!(report.open, 1);
                    assert!(!report.index_two);
                    let hash = crate::integrate::hash_state(0xcbf29ce484222325, 0., &x);
                    eprintln!(
                        "CMOS {workers}T seed={v} hash={hash:016x} weak={} V",
                        x[weak.0]
                    );
                    x.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
                });
                assert_eq!(*reference.get_or_insert_with(|| bits.clone()), bits);
            }
        }
        let result = c.dc(0., &Backend::Sparse);
        match result {
            Ok(x) => {
                assert_eq!(c.dc_stats().stage, 7);
                assert!(x[weak.0].abs() < 1e-8);
                c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap();
                assert!((x[float.0] - 0.9).abs() < 1e-8);
                assert!(c.dc_stats().clean_warning.is_none());
                eprintln!("CMOS clean stage={}", c.dc_stats().stage);
            }
            Err(e) => {
                // A successful explicit recovery must also be reachable
                // through automatic stage 7 on the same cold circuit.
                assert_eq!(reference, Some(None), "{e}");
                let message = e.to_string();
                assert!(
                    message.contains("portfolio exhausted") && !message.contains("PTC"),
                    "{message}"
                );
                assert_eq!(c.dc(0., &Backend::Sparse).unwrap_err().to_string(), message);
            }
        }
        Ok(())
    }

    #[test]
    fn dc_ptc_cold_mos_rank_failure_precedes_static_replays() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        b.voltage(rail, GROUND, Source::Dc(1.8));
        let floating = cutoff(&mut b, rail, "floating", 0.);
        let weak = cutoff(&mut b, rail, "weak", 1e-12);
        // Exercise the large native recovery order with a bank of off
        // transistors. Only the floating drain needs a charge equation.
        let path = std::path::Path::new("bsim_cutoff");
        let mut cache = crate::DeckModelCache::default();
        cache.register_library(path, &CircuitBuilder::mock_osdi_library("bsim_cutoff")?);
        cache.attach_registered(&mut b, path)?;
        for _ in 0..256 {
            let pins = [rail, GROUND, GROUND, GROUND];
            b.add_osdi_instance("bsim3v3", &[], &[], &[], &pins, 27.)?;
        }
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Sparse)?;
            let stats = c.dc_stats();
            assert_eq!(stats.stage, 7);
            assert!(stats.candidates.iter().all(|lane| lane.attempts == 0));
            assert_eq!(c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap().open, 1);
            assert!((x[floating.0] - 0.9).abs() < 1e-8);
            assert!(x[weak.0].abs() < 1e-8);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(8)?);
        Ok(())
    }

    #[test]
    fn ptc_releases_only_temporary_charge_holds() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        b.voltage(rail, GROUND, Source::Dc(1.8));
        let floating = cutoff(&mut b, rail, "floating", 0.);
        let held = cutoff(&mut b, rail, "held", 0.);
        b.spice_ic(held, 0.35);
        let island = b.node("island");
        b.capacitor(island, rail, 2e-15);
        b.capacitor(island, GROUND, 1e-15);
        let mut c = b.build()?;
        c.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
        assert!(c.is_charge_row(island.0));
        let terms = DcTerms {
            clamp_ic: true,
            cold_init: true,
            ..DcTerms::CLEAN
        };
        let result = c.with_charge_closure(terms, |worker, terms| {
            assert_eq!(worker.dc_clamps(), &[held, island]);
            worker.dc_op_with_terms(0., &worker.initial(), &Backend::Sparse, terms)
        });
        assert_eq!(c.dc_clamps(), &[held]);
        match result {
            Ok(x) => {
                assert_eq!(c.dc_stats().stage, 7);
                assert!((x[held.0] - 0.35).abs() < 1e-10);
                assert!((x[island.0] - 1.2).abs() < 1e-8);
                assert!((x[floating.0] - 0.9).abs() < 1e-8);
                assert_eq!(c.accept_dc_root(0., &x, terms).unwrap().open, 2);
            }
            Err(e) => {
                let message = e.to_string();
                assert!(
                    message.contains("portfolio exhausted") && !message.contains("PTC"),
                    "{e}"
                );
                assert!(recovered(&c, &c.initial())?.is_none());
            }
        }
        Ok(())
    }

    #[test]
    fn ptc_rejects_external_injection_and_excess_open_modes() -> Result<()> {
        for (count, injection, reason) in [
            (1, 1e-18, "external current"),
            (65, 0., "64 deficient"),
            (1, 1e-3, "factorization budget exhausted"),
        ] {
            let mut b = CircuitBuilder::new();
            let rail = b.node("rail");
            b.voltage(rail, GROUND, Source::Dc(1.8));
            for i in 0..count {
                let node = cutoff(&mut b, rail, &format!("drain{i}"), 0.);
                if count == 1 {
                    b.current(GROUND, node, Source::Dc(injection));
                }
            }
            let c = b.build()?;
            let failure = || {
                ptc(&c, &c.initial(), DcTerms::CLEAN)
                    .unwrap_err()
                    .to_string()
            };
            let message = failure();
            assert_eq!(message, failure());
            eprintln!("cutoff count={count} diagnostic: {message}");
            assert!(
                message.contains(reason)
                    || message.starts_with("singular sparse pivot at ordered column ")
                    || message == "implicit pseudo-time continuation stalled",
                "{message}"
            );
        }
        Ok(())
    }

    #[test]
    fn stable_latch_scc_releases_all_shunts() -> Result<()> {
        use crate::MosType::{Nmos, Pmos};
        let mut b = CircuitBuilder::new();
        let rail = b.node("vdd");
        b.voltage(rail, GROUND, Source::Dc(1.8));
        let a = b.node("a");
        let z = b.node("z");
        for (d, g) in [(a, z), (z, a)] {
            b.mos1(Mos1::new(Pmos, d, g, rail, rail));
            b.mos1(Mos1::new(Nmos, d, g, GROUND, GROUND));
        }
        let c = b.build()?;
        let stop = AtomicBool::new(false);
        let search = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        let root = search.latch_scc(&c.initial())?;
        assert_eq!(search.terms.g, 0.);
        c.accept_dc_root(0., &root, search.terms).unwrap();
        Ok(())
    }

    fn hold(device: bool) -> Result<(f64, f64)> {
        let mut b = CircuitBuilder::new();
        b.set_netlist_gmin(1e-12)?;
        let rail = b.node("vdd");
        let control = b.node("control");
        let pad = b.node("hold");
        b.voltage(rail, GROUND, Source::Dc(1.8));
        b.voltage(
            control,
            GROUND,
            Source::Pwl(vec![(0., 1.), (1e-6, 1.), (1e-6, 0.)]),
        );
        b.switch(Switch {
            p: rail,
            n: pad,
            control: Some((control, GROUND)),
            ron: 1.,
            roff: f64::INFINITY,
            threshold: 0.5,
            hysteresis: 0.,
            on: true,
        });
        b.capacitor(pad, GROUND, 1e-12);
        if device {
            let mut m = Mos1::level1(crate::MosType::Nmos, [pad, GROUND, GROUND, GROUND]);
            m.gmin = 1e-12;
            m.isat = 0.;
            m.vth = 0.5;
            b.mos1(m);
        }
        let mut c = b.build()?;
        let g = c.core.gmin;
        // Transfer the actual recovered charge to the transient. A second
        // operating point would erase any error in the PTC endpoint.
        Arc::make_mut(&mut c.core).init = recover(&c)?;
        let mut s = Simulator::new(
            c,
            Config {
                max_step: 1e-5,
                ..Config::default()
            },
            vec![],
            false,
        )?;
        s.advance(1e-6)?;
        let start = s.voltage(pad);
        assert!((start - 1.8).abs() < 1e-8);
        s.advance(1e-6 + 1e-3)?;
        assert!(!s.circuit.switches[0].on);
        Ok((start - s.voltage(pad), g))
    }

    #[test]
    fn ideal_switch_hold_after_recovery() -> Result<()> {
        let (drop, _) = hold(false)?;
        eprintln!("ideal droop = {drop:e} V");
        assert!(drop.abs() <= 9e-6);
        Ok(())
    }

    #[test]
    fn device_hold_respects_junction_gmin_budget() -> Result<()> {
        let (drop, gmin) = hold(true)?;
        let paths = 1.;
        let budget = paths * gmin * 1.8 * 1e-3 / 1e-12 + 9e-6;
        eprintln!("device droop = {drop:e} V, budget = {budget:e} V");
        assert!(drop > 1e-3 && drop <= budget);
        Ok(())
    }

    #[test]
    fn oss_spice_bench_step_zero_high_z_hold_after_recovery() -> Result<()> {
        let c = parse_netlist("V1 x 0 1.8\nR1 x y 1k\nC1 y 0 1p")?;
        let x = recover(&c)?;
        let hold = x[c.node("y").unwrap().0];
        assert!((hold - 1.8).abs() < 1e-9);
        // oss-spice-bench verify_v02.py highz_charge_hold_deck.
        let mut b = CircuitBuilder::new();
        let pad = b.node("hold");
        b.capacitor_ic(pad, GROUND, 1e-12, hold)?;
        b.spice_ic(pad, hold);
        let mut s = Simulator::new(
            b.build()?,
            Config {
                uic: true,
                initial_step: 1e-5,
                max_step: 1e-5,
                ..Config::default()
            },
            vec![],
            false,
        )?;
        s.advance(1e-3)?;
        let drop = 1.8 - s.voltage(pad);
        eprintln!("oss-spice-bench droop = {drop:e} V");
        assert!(drop.abs() <= 3e-3);
        Ok(())
    }
}
