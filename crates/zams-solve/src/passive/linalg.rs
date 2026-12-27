//! Small dense systems used only during model construction.
use crate::{error, Complex64 as C, Result};
// Orthogonal similarity by I - 2vv'. The left update starts at the
// bulge column, the right one stops at the last possible nonzero row.
fn reflect(a: &mut [Vec<f64>], v: &mut [f64], w: &mut [f64], k: usize, col: usize, end: usize) {
    let len = v.len();
    let norm = v.iter().fold(0_f64, |s, t| s.hypot(*t));
    if norm == 0. {
        return;
    }
    v[0] += norm.copysign(v[0]);
    let scale = v.iter().fold(0_f64, |s, t| s.hypot(*t));
    for x in v.iter_mut() {
        *x /= scale;
    }
    let v = &*v;
    let w = &mut w[..end - col];
    w.fill(0.);
    for (row, &x) in a[k..k + len].iter().zip(v) {
        if x != 0. {
            subtract(w, &row[col..end], -x);
        }
    }
    for (row, &x) in a[k..k + len].iter_mut().zip(v) {
        if x != 0. {
            subtract(&mut row[col..end], w, 2. * x);
        }
    }
    let rows = &mut a[..end.min(k + len + 1)];
    // The Francis bulge has width three except at the last row. Give the
    // compiler a fixed extent without changing the order of the dot product.
    if let [x, y, z] = *v {
        let v = [x, y, z];
        for row in rows {
            let r = row[k..].first_chunk_mut::<3>().unwrap();
            let t = dot(r, &v);
            subtract(r, &v, 2. * t);
        }
    } else {
        for row in rows {
            let r = &mut row[k..k + len];
            let t = dot(r, v);
            subtract(r, v, 2. * t);
        }
    }
}

#[allow(clippy::needless_range_loop)]
pub(super) fn real_eigen(mut a: Vec<Vec<f64>>, budget: usize) -> Result<Vec<C>> {
    let mut n = a.len();
    let mut roots = Vec::with_capacity(n);
    if a.iter().any(|r| r.len() != n) {
        return Err(error("nonsquare real eigenproblem"));
    }
    if a.iter().flatten().any(|x| !x.is_finite()) {
        return Err(error("nonfinite real eigenproblem"));
    }
    let scratch = if n > 2 { n } else { 0 };
    let mut v = Vec::with_capacity(scratch);
    let mut w = vec![0.; scratch];
    for k in 1..n.saturating_sub(1) {
        if a[k + 1..].iter().all(|r| r[k - 1] == 0.) {
            continue;
        }
        v.clear();
        v.extend(a[k..].iter().map(|r| r[k - 1]));
        reflect(&mut a, &mut v, &mut w, k, k - 1, n);
        for row in &mut a[k + 1..] {
            row[k - 1] = 0.;
        }
    }
    let mut steps = 0;
    while n > 0 {
        let i = n - 1;
        let mut l = i;
        while l > 0 {
            if a[l][l - 1].abs() <= f64::EPSILON * (a[l][l].abs() + a[l - 1][l - 1].abs()) {
                a[l][l - 1] = 0.;
                break;
            }
            l -= 1;
        }
        if i == l {
            roots.push(C::new(a[i][i], 0.));
            n -= 1;
            steps = 0;
            continue;
        }
        let (x, y, z, t) = (a[i - 1][i - 1], a[i - 1][i], a[i][i - 1], a[i][i]);
        if l == i - 1 {
            let center = (x + t) * 0.5;
            let d = ((x - t) * 0.5).powi(2) + y * z;
            if d >= 0. {
                let big = center + d.sqrt().copysign(center);
                roots.push(C::new(big, 0.));
                roots.push(C::new(
                    if big == 0. { 0. } else { (x * t - y * z) / big },
                    0.,
                ));
            } else {
                roots.push(C::new(center, (-d).sqrt()));
                roots.push(C::new(center, -(-d).sqrt()));
            }
            n -= 2;
            steps = 0;
            continue;
        }
        if steps >= budget {
            return Err(error("Francis double-shift QR did not converge"));
        }
        steps += 1;
        // First column of H² - trace(T) H + det(T) I. Occasionally
        // dislodge a stalled trailing pair with an exceptional shift.
        let (s1, s2, cross) = if steps % 16 == 0 {
            let shift = t + 0.75 * (z.abs() + a[i - 1][i - 2].abs());
            (shift, shift, 0.)
        } else {
            (x, t, y * z)
        };
        for k in l..i {
            v.clear();
            if k == l {
                let p = a[l][l];
                v.extend([
                    (p - s1) * (p - s2) - cross + a[l][l + 1] * a[l + 1][l],
                    a[l + 1][l] * ((p - s1) + (a[l + 1][l + 1] - s2)),
                    a[l + 1][l] * a[l + 2][l + 1],
                ]);
            } else {
                v.extend(a[k..n.min(k + 3)].iter().map(|r| r[k - 1]));
            }
            reflect(&mut a, &mut v, &mut w, k, l.max(k.saturating_sub(1)), n);
            if k > l {
                for j in k + 1..n.min(k + 3) {
                    a[j][k - 1] = 0.;
                }
            }
        }
    }
    if roots.iter().all(|z| z.is_finite()) {
        Ok(roots)
    } else {
        Err(error("nonfinite Francis QR roots"))
    }
}

/// Column-pivoted, column-equilibrated modified Gram-Schmidt with a second
/// orthogonalization pass. The same factors serve every matrix element.
pub(super) struct Qr {
    pub q: Vec<Vec<f64>>,
    r: Vec<Vec<f64>>,
    scale: Vec<f64>,
    perm: Vec<usize>,
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn subtract(a: &mut [f64], b: &[f64], x: f64) {
    for (v, &u) in a.iter_mut().zip(b) {
        *v -= x * u;
    }
}
impl Qr {
    // R in original column order and units. For tall systems only these
    // rows participate in the common denominator least squares problem.
    pub fn stack(&self, columns: &mut [Vec<f64>]) {
        for row in &self.r[..self.q.len()] {
            for (&j, &r) in self.perm.iter().zip(row) {
                columns[j].push(r * self.scale[j]);
            }
        }
    }
    pub fn new(mut cols: Vec<Vec<f64>>) -> Self {
        let n = cols.len();
        let scale: Vec<_> = cols
            .iter_mut()
            .map(|c| {
                let s = dot(c, c).sqrt();
                if s > 0. {
                    for v in c {
                        *v /= s;
                    }
                }
                s
            })
            .collect();
        let mut perm: Vec<_> = (0..n).collect();
        let mut q = Vec::with_capacity(n);
        let mut r = vec![vec![0.; n]; n];
        let mut norms: Vec<_> = cols.iter().map(|c| dot(c, c)).collect();
        for k in 0..n {
            let p = (k..n)
                .max_by(|&i, &j| norms[i].total_cmp(&norms[j]))
                .unwrap();
            perm.swap(k, p);
            cols.swap(k, p);
            norms.swap(k, p);
            for row in &mut r[..k] {
                row.swap(k, p);
            }
            let mut v = std::mem::take(&mut cols[k]);
            let norm = norms[k].sqrt();
            if norm < 1e-10 {
                break;
            }
            for t in &mut v {
                *t /= norm;
            }
            r[k][k] = norm;
            for j in k + 1..n {
                let x = dot(&v, &cols[j]);
                subtract(&mut cols[j], &v, x);
                let correction = dot(&v, &cols[j]);
                subtract(&mut cols[j], &v, correction);
                r[k][j] = x + correction;
                norms[j] = dot(&cols[j], &cols[j]);
            }
            q.push(v);
        }
        Self { q, r, scale, perm }
    }
    pub fn project_out(&self, b: &mut [f64]) {
        for v in &self.q {
            let x = dot(v, b);
            subtract(b, v, x);
        }
    }
    pub fn solve(&self, b: &[f64]) -> Vec<f64> {
        let mut x = vec![0.; self.perm.len()];
        for k in (0..self.q.len()).rev() {
            let s: f64 = (k + 1..self.q.len())
                .map(|j| self.r[k][j] * x[self.perm[j]])
                .sum();
            x[self.perm[k]] = (dot(&self.q[k], b) - s) / self.r[k][k];
        }
        for (v, &s) in x.iter_mut().zip(&self.scale) {
            if s > 0. {
                *v /= s;
            }
        }
        x
    }
}

// Osborne balancing in radix two. Each accepted diagonal similarity
// decreases the sum of off-diagonal row and column norms by at least 5%.
fn balance(a: &mut [Vec<C>]) {
    loop {
        let mut changed = false;
        for i in 0..a.len() {
            let (mut row, mut col) = (0., 0.);
            for j in (0..a.len()).filter(|&j| j != i) {
                row += a[i][j].abs();
                col += a[j][i].abs();
            }
            if row == 0. || col == 0. || !row.is_finite() || !col.is_finite() {
                continue;
            }
            let exponent = (0.5 * (row.log2() - col.log2()))
                .round()
                .clamp(-1022., 1022.);
            let factor = 2f64.powi(exponent as i32);
            let norm = row.max(col);
            if (row / factor) / norm + (col * factor) / norm >= 0.95 * (row / norm + col / norm) {
                continue;
            }
            for j in (0..a.len()).filter(|&j| j != i) {
                a[i][j] = a[i][j] * factor.recip();
                a[j][i] = a[j][i] * factor;
            }
            changed = true;
        }
        if !changed {
            break;
        }
    }
}

pub(crate) fn eigen_blocks(a: &[Vec<C>]) -> Vec<Vec<usize>> {
    let mut pattern = crate::sparse_lu::CscPattern {
        n: a.len(),
        col_ptr: vec![0],
        row_idx: Vec::new(),
    };
    // A graph and its transpose have identical strongly connected components.
    for row in a {
        pattern.row_idx.extend(
            row.iter()
                .enumerate()
                .filter_map(|(j, &v)| (v != C::default()).then_some(j)),
        );
        pattern.col_ptr.push(pattern.row_idx.len());
    }
    pattern.diagonal_blocks()
}

// Identical columns give an exact zero eigenvalue. This occurs in
// (G^-1 C)^T when a voltage constraint ties two storage nodes together.
// In coordinates x_i + x_j, x_j the similarity adds row j to row i
// and zeros column j. The block decomposition then isolates the zero
// before balancing or QR can turn it into a small pole of either sign.
fn isolate_equal_columns(a: &mut [Vec<C>]) {
    // Test the original entries, so rounding in a row sum cannot make
    // another pair appear identical. Keep even a one-ulp difference.
    // Sort finite columns to avoid a cubic search on sparse matrices.
    // Stable ordering keeps the first index as the representative.
    let column = |j: usize| a.iter().flat_map(move |row| [row[j].re, row[j].im]);
    let mut order: Vec<_> = (0..a.len())
        .filter(|&j| column(j).any(|x| x != 0.))
        .collect();
    order.sort_by(|&i, &j| column(i).partial_cmp(column(j)).unwrap());
    let mut pairs = Vec::new();
    for group in order.chunk_by(|&i, &j| column(i).eq(column(j))) {
        pairs.extend(group[1..].iter().map(|&j| (group[0], j)));
    }
    for (i, j) in pairs {
        let (before, after) = a.split_at_mut(j);
        // Leave extreme entries to the scaled QR path.
        if before[i]
            .iter()
            .zip(&after[0])
            .any(|(&x, &y)| !(x + y).is_finite())
        {
            continue;
        }
        for (x, &y) in before[i].iter_mut().zip(&after[0]) {
            *x += y;
        }
        for row in &mut *a {
            row[j] = C::default();
        }
    }
}

/// Unitary Hessenberg reduction, then implicit single-shift QR with a
/// trailing 2x2 Wilkinson shift. Used for denominator zeros and small
/// bounded-real Hamiltonian pencils. Input is scaled before iteration.
pub fn eigen(mut a: Vec<Vec<C>>) -> Result<Vec<C>> {
    validate(&a)?;
    isolate_equal_columns(&mut a);
    let blocks = eigen_blocks(&a);
    if blocks.len() == 1 {
        return solve_block(a);
    }
    // Off-block couplings in block triangular form cannot affect the spectrum.
    let mut roots = Vec::with_capacity(a.len());
    for block in blocks {
        if let [i] = block[..] {
            roots.push(a[i][i]);
        } else {
            let sub = block
                .iter()
                .map(|&i| block.iter().map(|&j| a[i][j]).collect())
                .collect();
            roots.extend(solve_block(sub)?);
        }
    }
    Ok(roots)
}

// Before Hessenberg rotations can mix widely separated poles, eliminate the
// fast variables from the slow equations at lambda = 0. For [F B; C D],
// changing coordinates to u = fast + X slow with X = F^-1 B yields diagonal
// blocks F + X C and S = D - C X. The remaining upper coupling is X S.
fn separated_blocks(a: &[Vec<C>]) -> Option<[Vec<Vec<C>>; 2]> {
    let n = a.len();
    let mut indices: Vec<_> = (0..n).collect();
    indices.sort_unstable_by(|&i, &j| a[j][j].abs().total_cmp(&a[i][i].abs()));
    for split in 1..n {
        let (fast, slow) = indices.split_at(split);
        let floor = a[fast[split - 1]][fast[split - 1]].abs();
        if floor == 0. || a[slow[0]][slow[0]].abs() > f64::EPSILON * floor {
            continue;
        }
        // Small diagonals alone need not be slow (e.g. a rotation). Require
        // the slow block and both couplings to be small in balanced units.
        let slow_scale = slow
            .iter()
            .flat_map(|&i| (0..n).map(move |j| a[i][j].abs().max(a[j][i].abs())))
            .fold(0., f64::max);
        if slow_scale > f64::EPSILON.sqrt() * floor {
            continue;
        }
        let ordered = indices
            .iter()
            .map(|&i| indices.iter().map(|&j| a[i][j]).collect())
            .collect();
        return decouple(ordered, split, slow_scale);
    }
    None
}

fn decouple(mut a: Vec<Vec<C>>, split: usize, slow_scale: f64) -> Option<[Vec<Vec<C>>; 2]> {
    let n = a.len();
    let mut transform = vec![vec![C::default(); n - split]; split];
    let mut rows = Vec::new();
    // Each shear leaves X S in the upper-right corner. Iterate until the
    // invariant subspace stops changing componentwise. Even a small residual
    // can open a new feedback path through an off-diagonal entry of S.
    for _ in 0..2 * n + 8 {
        rows.clone_from(&a);
        // Partial pivoting within F simultaneously produces the Schur
        // complement S and the triangular system for X, without an inverse.
        for k in 0..split {
            let p = (k..split).max_by(|&i, &j| rows[i][k].abs().total_cmp(&rows[j][k].abs()))?;
            let pivot_size = rows[p][k].abs();
            if pivot_size == 0.
                || !pivot_size.is_finite()
                || slow_scale > f64::EPSILON.sqrt() * pivot_size
            {
                return None;
            }
            rows.swap(k, p);
            let (pivot, rest) = rows[k..].split_first_mut()?;
            for row in rest {
                let factor = row[k] / pivot[k];
                for j in k + 1..n {
                    row[j] -= factor * pivot[j];
                }
            }
        }

        let mut converged = true;
        for k in (0..split).rev() {
            for j in split..n {
                let mut rhs = rows[k][j];
                for i in k + 1..split {
                    rhs -= rows[k][i] * rows[i][j];
                }
                let x = rhs / rows[k][k];
                if !x.is_finite() || x.abs() > f64::EPSILON.sqrt() {
                    return None;
                }
                rows[k][j] = x;
                let previous = transform[k][j - split];
                transform[k][j - split] += x;
                converged &= previous == transform[k][j - split];
            }
        }
        let (fast, slow) = a.split_at_mut(split);
        for (i, row) in fast.iter_mut().enumerate() {
            row[split..].fill(C::default());
            for (j, &x) in rows[i][split..].iter().enumerate() {
                for (entry, &c) in row[..split].iter_mut().zip(&slow[j]) {
                    *entry += x * c;
                }
                for (entry, &s) in row[split..].iter_mut().zip(&rows[split + j][split..]) {
                    *entry += x * s;
                }
            }
        }
        for (row, updated) in slow.iter_mut().zip(&rows[split..]) {
            row[split..].copy_from_slice(&updated[split..]);
        }
        if converged {
            let f = fast.iter().map(|r| r[..split].to_vec()).collect();
            let s = slow.iter().map(|r| r[split..].to_vec()).collect();
            return Some([f, s]);
        }
    }
    None
}

pub(crate) fn eigen_block(a: Vec<Vec<C>>) -> Result<Vec<C>> {
    validate(&a)?;
    solve_block(a)
}

fn validate(a: &[Vec<C>]) -> Result<()> {
    if a.iter()
        .any(|row| row.len() != a.len() || row.iter().any(|z| !z.is_finite()))
    {
        return Err(error("invalid complex eigenproblem"));
    }
    Ok(())
}

fn solve_block(mut a: Vec<Vec<C>>) -> Result<Vec<C>> {
    let n = a.len();
    balance(&mut a);
    if let Some([fast, slow]) = separated_blocks(&a) {
        let mut roots = eigen(fast)?;
        roots.extend(eigen(slow)?);
        return Ok(roots);
    }
    let scale = a.iter().flatten().map(|z| z.abs()).fold(0., f64::max);
    if !scale.is_finite() {
        return Err(error("nonfinite complex eigenproblem scale"));
    }
    if scale == 0. {
        return Ok(vec![C::default(); n]);
    }
    // Leave headroom for the QR updates, but avoid scaling a large pivot
    // to unity: a representable small eigenvalue could then underflow.
    let scale = if scale > 1. {
        (scale / (f64::MAX / (4. * n as f64))).max(1.)
    } else {
        scale
    };
    if scale != 1. {
        for z in a.iter_mut().flatten() {
            *z = C::new(z.re / scale, z.im / scale);
        }
    }
    for k in 0..n.saturating_sub(2) {
        for i in (k + 2..n).rev() {
            let (c, s) = rotation(a[i - 1][k], a[i][k]);
            similarity(&mut a, i - 1, c, s, k, n, n);
            a[i][k] = C::default();
        }
    }
    let mut m = n;
    let mut roots = Vec::with_capacity(n);
    let mut steps = 0;
    while m > 0 {
        let mut lo = m - 1;
        // Exact zeros from previous splits delimit the active Hessenberg block.
        let block_lo = (1..m)
            .rev()
            .find(|&i| a[i][i - 1] == C::default())
            .unwrap_or(0);
        while lo > block_lo && !can_deflate(&a, block_lo, lo, m) {
            lo -= 1;
        }
        if lo > 0 {
            a[lo][lo - 1] = C::default();
        }
        if lo + 1 == m {
            let root = a[lo][lo] * scale;
            if !root.is_finite() {
                return Err(error("nonfinite complex QR root"));
            }
            roots.push(root);
            m -= 1;
            steps = 0;
            continue;
        }
        let last = a[m - 1][m - 1];
        let d = (a[m - 2][m - 2] - last) * 0.5;
        let sub = a[m - 1][m - 2];
        let sup = a[m - 2][m - 1];
        // Form the discriminant in trailing-block units. Its square can
        // underflow when the original block contains a much larger pivot.
        let local = d.abs().max(sub.abs()).max(sup.abs());
        let unit = |v: C| C::new(v.re / local, v.im / local);
        let delta = unit(d);
        let z = delta * delta + unit(sub) * unit(sup);
        let re = ((z.abs() + z.re) * 0.5).max(0.).sqrt();
        let im = ((z.abs() - z.re) * 0.5).max(0.).sqrt().copysign(z.im);
        let root = C::new(re, im);
        let plus = delta + root;
        let minus = delta - root;
        let mut shift = last
            + if plus.abs() < minus.abs() {
                plus
            } else {
                minus
            } * local;
        steps += 1;
        if steps % 24 == 0 {
            shift = last + C::new(0.75, 0.25) * a[m - 1][m - 2].abs();
        }
        if steps > 240 {
            return Err(error("pole eigenvalue iteration failed to converge"));
        }
        for k in lo..m - 1 {
            let (x, y) = if k == lo {
                (a[k][k] - shift, a[k + 1][k])
            } else {
                (a[k][k - 1], a[k + 1][k - 1])
            };
            let (c, s) = rotation(x, y);
            // The first rotation annihilates (A - shift I)[k+1,k].
            // Form the result of the right rotation from that exact zero:
            // subtracting s*x from y can leave y intact if s underflows.
            let first_sub = (k == lo)
                .then(|| ((a[k + 1][k + 1] - shift) * c - s.conj() * a[k][k + 1]) * s.conj());
            // Below row k+2 both columns are exact Hessenberg zeros.
            similarity(&mut a, k, c, s, k.saturating_sub(1), m, m.min(k + 3));
            if let Some(sub) = first_sub {
                a[k + 1][k] = sub;
            }
            if k > lo {
                a[k + 1][k - 1] = C::default();
            }
        }
    }
    Ok(roots)
}

// The Ahues–Tisseur criterion tests the product of the two couplings too.
// A large diagonal alone cannot justify dropping a subdiagonal, and a
// globally scaled absolute floor could erase an entire small rotation.
fn can_deflate(a: &[Vec<C>], block_lo: usize, i: usize, m: usize) -> bool {
    let sub = a[i][i - 1].abs();
    if sub == 0. {
        return true;
    }
    let prev = a[i - 1][i - 1];
    let curr = a[i][i];
    let tol = 8. * f64::EPSILON;
    let (p, q) = (prev.abs(), curr.abs());
    if sub > tol * (p + q) {
        return false;
    }
    // The subdiagonal is the only lower-left coupling in Hessenberg form.
    // Any entry across the opposite cut can complete a feedback path.
    let gap = (prev - curr).abs();
    let diagonal = p.max(q).max(gap);
    let pair = p.min(q);
    (block_lo..i).all(|row| {
        let start = pair.min(a[row][row].abs());
        (i..m).all(|col| {
            let sup = a[row][col].abs();
            if sup == 0. {
                return true;
            }
            // A remote return path can shift a small pole even when the two
            // diagonals adjacent to the cut are both large. Include the
            // diagonals at the ends of each upper coupling in its error budget.
            let endpoint = start.min(a[col][col].abs());
            if gap < tol * endpoint {
                // Identical or nearly identical nonzero diagonals have a
                // square-root perturbation sqrt(sub * sup) <= tol * endpoint.
                negligible_product(sub, sup, endpoint, tol * endpoint, tol)
            } else {
                negligible_product(sub, sup, endpoint.min(gap), diagonal, tol)
            }
        })
    })
}

fn negligible_product(sub: f64, sup: f64, smaller: f64, diagonal: f64, tol: f64) -> bool {
    if smaller == 0. {
        return false;
    }
    let coupling = sub.max(sup);
    let scale = diagonal.max(coupling);
    let lhs = sub.min(sup) * (coupling / scale);
    let rhs = (tol * smaller) * (diagonal / scale);
    if lhs >= f64::MIN_POSITIVE || rhs >= f64::MIN_POSITIVE {
        return lhs <= rhs;
    }
    // Both scaled products can round to the same subnormal or to zero.
    // Compare the original positive factors without forming either product.
    sub.log2() + sup.log2() <= tol.log2() + smaller.log2() + diagonal.log2()
}

fn rotation(x: C, y: C) -> (f64, C) {
    let a = x.abs();
    let b = y.abs();
    if b == 0. {
        return (1., C::default());
    }
    let phase = if a == 0. {
        C::new(1., 0.)
    } else {
        C::new(x.re / a, x.im / a)
    };
    let norm = a.hypot(b);
    (a / norm, phase * C::new(y.re / norm, -y.im / norm))
}
fn similarity(a: &mut [Vec<C>], k: usize, c: f64, s: C, start: usize, end: usize, rows: usize) {
    let (top, bottom) = a.split_at_mut(k + 1);
    let upper = &mut top[k][start..end];
    let lower = &mut bottom[0][start..end];
    for (x, y) in upper.iter_mut().zip(lower) {
        let (v, w) = (*x, *y);
        *x = v * c + s * w;
        *y = w * c - s.conj() * v;
    }
    for row in &mut a[..rows] {
        let pair = row[k..].first_chunk_mut::<2>().unwrap();
        let [v, w] = *pair;
        *pair = [v * c + w * s.conj(), w * c - v * s];
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn empty_and_invalid_eigenproblems() -> Result<()> {
        assert!(real_eigen(vec![], 0)?.is_empty());
        assert!(eigen(vec![])?.is_empty());
        assert!(real_eigen(vec![vec![]], 0).is_err());
        assert!(eigen(vec![vec![]]).is_err());
        for v in [f64::NAN, f64::INFINITY] {
            let z = C::new(v, 0.);
            assert!(real_eigen(vec![vec![v]], 0).is_err());
            assert!(eigen_block(vec![vec![z]]).is_err());
            assert!(eigen(vec![vec![z, C::default()], vec![C::default(); 2]]).is_err());
        }
        Ok(())
    }

    #[test]
    fn duplicate_columns_isolate_only_exact_zero_modes() -> Result<()> {
        let a = [[1., 1., 3.], [2., 2., -3.], [4., 4., -5.]];
        let mut a = a.map(|row| row.map(|v| C::new(v, 0.)).to_vec()).to_vec();
        let mut roots = eigen(a.clone())?;
        roots.sort_by(|x, y| x.re.total_cmp(&y.re));
        assert_eq!(roots, [-5., 0., 3.].map(|v| C::new(v, 0.)));
        a[2][1].re = 4_f64.next_up();
        let original = a.clone();
        isolate_equal_columns(&mut a);
        assert_eq!(a, original);

        let mut huge = vec![vec![C::new(f64::MAX, 0.); 2]; 2];
        isolate_equal_columns(&mut huge);
        assert!(huge.iter().flatten().all(|z| z.is_finite()));

        let repeated = [1., 2., 5.].map(|v| vec![C::new(v, 0.); 3]).to_vec();
        let roots = eigen(repeated)?;
        assert_eq!(roots.iter().filter(|&&r| r == C::default()).count(), 2);
        assert!(roots.contains(&C::new(8., 0.)));
        Ok(())
    }

    #[test]
    fn nilpotent_block_does_not_deflate_interleaved_rotation() -> Result<()> {
        let a = [
            [0., 0., 1e40, 2.],
            [0., 0., 0., -1.],
            [0., 0., 0., 0.],
            [0., 1., 0., 0.],
        ];
        let roots = eigen(a.map(|row| row.map(|v| C::new(v, 0.)).to_vec()).to_vec())?;
        assert_eq!(roots.iter().filter(|r| **r == C::default()).count(), 2);
        for im in [-1., 1.] {
            assert!(roots.iter().any(|&r| (r - C::new(0., im)).abs() < 1e-14));
        }
        Ok(())
    }

    #[test]
    fn large_pivot_preserves_rotation_in_same_connected_block() -> Result<()> {
        for pivot in [1e40, 1e200] {
            let a = [[pivot, 1., 0.], [1., 0., -1.], [0., 1., 0.]];
            let roots = eigen(a.map(|row| row.map(|v| C::new(v, 0.)).to_vec()).to_vec())?;
            assert!(roots
                .iter()
                .any(|&r| (r / C::new(pivot, 0.) - C::new(1., 0.)).abs() < 1e-14));
            for im in [-1., 1.] {
                assert!(
                    roots.iter().any(|&r| (r - C::new(0., im)).abs() < 1e-14),
                    "{roots:?}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn small_eigenvalue_retains_the_coupling_to_a_large_pivot() -> Result<()> {
        for (a, expected) in [
            ([[1e40, 1.], [1., 0.]], [-1e-40, 1e40]),
            ([[1e200, 1.], [1., 0.]], [-1e-200, 1e200]),
            ([[0.5, 1e20], [-1e20, -1e40]], [-1e40, -0.5]),
        ] {
            let mut roots = eigen(a.map(|row| row.map(|v| C::new(v, 0.)).to_vec()).to_vec())?;
            roots.sort_by(|a, b| a.re.total_cmp(&b.re));
            for (root, want) in roots.into_iter().zip(expected) {
                assert!(
                    (root / C::new(want, 0.) - C::new(1., 0.)).abs() < 1e-14,
                    "{root:?} vs {want}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn remote_upper_coupling_preserves_small_poles() -> Result<()> {
        for (a, small) in [
            (
                [[-0.5, 1e8, 1e8], [2e8, -1e24, 0.], [0., 1e8, -0.5]],
                [-0.5 - 2_f64.sqrt(), -0.5 + 2_f64.sqrt()],
            ),
            ([[-1e24, 0., 1e8], [1e8, 0., 0.], [0., 1e8, 0.]], [-1., 1.]),
        ] {
            let mut roots = eigen(a.map(|row| row.map(|v| C::new(v, 0.)).to_vec()).to_vec())?;
            roots.sort_by(|a, b| a.re.total_cmp(&b.re));
            for (root, want) in roots.iter().zip([-1e24, small[0], small[1]]) {
                assert!(
                    (*root - C::new(want, 0.)).abs() < 1e-7 * want.abs(),
                    "{roots:?}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn three_node_feedback_shifts_the_small_pole_across_zero() -> Result<()> {
        let d = 2f64.powi(162);
        let l = 2f64.powi(108);
        let a = [[-0.25, 0., l], [l, -d, 0.], [0., l, -2. * d]];
        for perm in [
            [0, 1, 2],
            [0, 2, 1],
            [1, 0, 2],
            [1, 2, 0],
            [2, 0, 1],
            [2, 1, 0],
        ] {
            let mut roots = eigen(
                perm.iter()
                    .map(|&i| perm.iter().map(|&j| C::new(a[i][j], 0.)).collect())
                    .collect(),
            )?;
            roots.sort_by(|a, b| a.re.total_cmp(&b.re));
            for (root, want) in roots.iter().zip([-2. * d, -d, 0.25]) {
                assert!(
                    (*root - C::new(want, 0.)).abs() <= 1e-14 * want.abs(),
                    "{perm:?} {roots:?}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn coupled_fast_block_preserves_two_slow_poles_in_any_order() -> Result<()> {
        let d = 2f64.powi(162);
        let l = 2f64.powi(108);
        // Eliminating both fast rows shifts the slow (0,0) entry from
        // -1/4 to +1/4. The remaining slow block has roots +/-sqrt(5)/8.
        let a = [
            [-0.25, 0.125, 0., l],
            [0.125, -0.25, 0., 0.],
            [l, 0., -d, 0.],
            [0., 0., l, -2. * d],
        ];
        for i in 0..4 {
            for j in (0..4).filter(|&j| j != i) {
                for k in (0..4).filter(|&k| k != i && k != j) {
                    let perm = [i, j, k, 6 - i - j - k];
                    let mut roots = eigen(
                        perm.iter()
                            .map(|&r| perm.iter().map(|&c| C::new(a[r][c], 0.)).collect())
                            .collect(),
                    )?;
                    roots.sort_by(|x, y| x.re.total_cmp(&y.re));
                    for (root, expected) in
                        roots
                            .iter()
                            .zip([-2. * d, -d, -5_f64.sqrt() / 8., 5_f64.sqrt() / 8.])
                    {
                        assert!(
                            (*root - C::new(expected, 0.)).abs() <= 1e-14 * expected.abs(),
                            "{perm:?} {roots:?}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn fast_block_with_coupled_diagonals_still_shifts_the_slow_pole() -> Result<()> {
        let d = 2f64.powi(120);
        let l = 2f64.powi(60);
        // The second elimination pivot is 15/64 of the first, still many
        // orders larger than the slow pole or its couplings.
        let a = [[-d, 0.875 * d, l], [0.875 * d, -d, 0.], [l, 0., -4.]];
        let mut roots = eigen(a.map(|row| row.map(|v| C::new(v, 0.)).to_vec()).to_vec())?;
        roots.sort_by(|a, b| a.re.total_cmp(&b.re));
        for (root, expected) in roots.iter().zip([-1.875 * d, -0.125 * d, 4. / 15.]) {
            assert!(
                (*root - C::new(expected, 0.)).abs() < 1e-14 * expected.abs(),
                "{roots:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn slow_feedback_splits_a_repeated_fast_multiplier_across_unity() -> Result<()> {
        // (lambda - 1)^2 lambda = coupling^3. The isolated fast Jordan
        // block has two unit multipliers and would hide the unstable mode.
        let coupling = 2f64.powi(-28);
        let a = [[1., coupling, 0.], [0., 1., coupling], [coupling, 0., 0.]];
        let mut roots = eigen(a.map(|row| row.map(|v| C::new(v, 0.)).to_vec()).to_vec())?;
        roots.sort_by(|x, y| x.re.total_cmp(&y.re));
        let delta = coupling.powf(1.5);
        for (root, expected) in roots.iter().zip([coupling.powi(3), 1. - delta, 1. + delta]) {
            assert!(
                (*root - C::new(expected, 0.)).abs() < 4. * f64::EPSILON * expected,
                "{roots:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn feedback_through_two_slow_rows_reveals_an_unstable_fast_mode() -> Result<()> {
        // lambda^2 (lambda - f)^3 = g^5. All uncoupled fast modes are
        // stable, and B C vanishes: the return path goes through both slow rows.
        let g = 2f64.powi(-27);
        let delta = 2f64.powi(-45);
        let f = 1. - 0.5 * delta;
        let a = [
            [f, g, 0., 0., 0.],
            [0., f, g, 0., 0.],
            [0., 0., f, g, 0.],
            [0., 0., 0., 0., g],
            [g, 0., 0., 0., 0.],
        ];
        let roots = eigen(a.map(|row| row.map(|v| C::new(v, 0.)).to_vec()).to_vec())?;
        let unstable = roots.iter().filter(|v| v.abs() > 1.).collect::<Vec<_>>();
        assert_eq!(unstable.len(), 1, "{roots:?}");
        assert!(
            (*unstable[0] - C::new(f + delta, 0.)).abs() <= 4. * f64::EPSILON,
            "{roots:?}"
        );
        Ok(())
    }

    #[test]
    fn subnormal_coupling_product_does_not_round_into_deflation() {
        let a = [[1., 1e-162], [1e-162, 1e-310]];
        let a = a.map(|row| row.map(|v| C::new(v, 0.)).to_vec());
        assert!(!can_deflate(&a, 0, 1, 2));
    }

    #[test]
    fn qr_recovers_multipliers_in_different_state_units() -> Result<()> {
        for (b, c) in [(1e14, 4e-16), (4e-16, 1e14), (0.2, 0.2)] {
            let real = |x| C::new(x, 0.);
            let mut roots = eigen(vec![vec![real(0.9), real(b)], vec![real(c), real(0.9)]])?;
            roots.sort_by(|x, y| x.re.total_cmp(&y.re));
            for (root, expected) in roots.iter().zip([0.7, 1.1]) {
                assert!((*root - real(expected)).abs() < 2e-15, "{root:?}");
            }
        }
        Ok(())
    }

    #[test]
    fn repeated_unit_cluster_deflates_without_losing_real_split() {
        // Repeated 1.0 cluster with 1e-24 couplings plus a distinct fast mode
        // must converge cleanly instead of stalling at gap == 0.
        let mut a = vec![vec![C::default(); 5]; 5];
        for (i, row) in a.iter_mut().enumerate() {
            row[i] = C::new(if i == 2 { 8.5e-6 } else { 1.0 }, 0.);
        }
        a[0][1] = C::new(1e-27, 0.);
        a[1][0] = C::new(1e-24, 0.);
        a[0][2] = C::new(9.8e-3, 0.);
        a[2][0] = C::new(1e-29, 0.);
        a[3][4] = C::new(1e-23, 0.);
        a[4][3] = C::new(1e-22, 0.);
        a[4][2] = C::new(-0.2, 0.);
        a[2][4] = C::new(-2e-28, 0.);
        let mut roots = eigen(a).expect("clustered eigenvalues converge");
        roots.sort_by(|x, y| x.re.total_cmp(&y.re));
        assert!((roots[0].re - 8.5e-6).abs() < 1e-12);
        for r in &roots[1..] {
            assert!((r.re - 1.0).abs() < 1e-12 && r.im.abs() < 1e-12);
        }

        // A genuine 1e-10 Jordan splitting around 1.0 must not be deflated away.
        let b = vec![
            vec![C::new(1.0, 0.), C::new(1e-10, 0.)],
            vec![C::new(1e-10, 0.), C::new(1.0, 0.)],
        ];
        let mut split = eigen(b).expect("real 1e-10 split converges");
        split.sort_by(|x, y| x.re.total_cmp(&y.re));
        assert!((split[0].re - (1.0 - 1e-10)).abs() < 1e-14);
        assert!((split[1].re - (1.0 + 1e-10)).abs() < 1e-14);
    }
}
