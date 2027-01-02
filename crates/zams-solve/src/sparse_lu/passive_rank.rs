//! Cold proof for a clean, ill-conditioned DC block. Work in original MNA
//! coordinates until the final equilibration. Never form a dense inverse.
use super::*;
use crate::linear::two_sum;
use std::collections::{BTreeMap, BTreeSet};

const MAX_BORDER: usize = 256;

#[derive(Clone, Copy, Default)]
struct Sum(f64, f64);
impl Sum {
    fn add(&mut self, v: f64) {
        let (s, e) = two_sum(self.0, v);
        self.0 = s;
        self.1 += e;
    }
    fn sub_product(&mut self, a: f64, b: f64) {
        let t = -a * b;
        self.add(t);
        self.add((-a).mul_add(b, -t));
    }
    fn value(self) -> f64 {
        self.0 + self.1
    }
}

type Row = BTreeMap<usize, Sum>;
struct Network {
    rows: Vec<Row>,
    rhs: Vec<Sum>,
    keep: BTreeSet<usize>,
    passive: BTreeSet<usize>,
}

struct Pivot {
    i: usize,
    row: Row,
    rhs: Sum,
}

struct Mesh {
    nodes: Vec<usize>,
    matrix: Matrix,
    factor: ldl::Factor,
    border: Vec<(usize, Vec<(usize, f64)>)>,
    rhs: Vec<f64>,
}

fn principal(rows: &[Row], ids: &[usize]) -> Matrix {
    let mut a = Matrix::new(ids.len());
    for (k, &i) in ids.iter().enumerate() {
        for (&j, &v) in &rows[i] {
            if let Ok(l) = ids.binary_search(&j) {
                a.add(k, l, v.value());
            }
        }
    }
    a
}

fn csc(a: &Matrix) -> Option<(CscPattern, Vec<f64>)> {
    let map = CscPattern::from_matrix(a).ok()?;
    let mut values = vec![0.; a.nnz()];
    for (slot, &(_, v)) in map
        .csr_to_csc
        .into_iter()
        .zip((0..a.dim()).flat_map(|i| a.row(i)))
    {
        values[slot] = v;
    }
    Some((map.pattern, values))
}

// A principal submatrix includes the Dirichlet ties in its diagonal.
// Check connected components separately so one shunt cannot hide a float.
fn grounded(a: &Matrix) -> bool {
    let Some((pattern, values)) = csc(a) else {
        return false;
    };
    let pairs = (0..a.dim()).map(|i| (i, i)).collect::<Vec<_>>();
    shunted_conductance_block(a, &pairs, &pattern, &values, f64::EPSILON.sqrt())
}

impl Network {
    fn components(&self) -> Vec<Vec<usize>> {
        let mut pending = self.passive.clone();
        let mut groups = Vec::new();
        while let Some(first) = pending.pop_first() {
            let mut nodes = vec![first];
            let mut k = 0;
            while k < nodes.len() {
                for &j in self.rows[nodes[k]].keys() {
                    if pending.remove(&j) {
                        nodes.push(j);
                    }
                }
                k += 1;
            }
            nodes.sort_unstable();
            groups.push(nodes);
        }
        groups
    }

    // Include an implicit ground edge in the degree. Eliminating one or
    // two neighbours adds at most the series edge, in fixed index order.
    fn peel(&mut self) -> Option<Vec<Pivot>> {
        let mut pending = self.passive.clone();
        let mut pivots = Vec::new();
        while let Some(i) = pending.pop_first() {
            let row = &self.rows[i];
            if row.len() > 3 {
                continue;
            }
            let d = row.get(&i)?.value();
            if !d.is_finite() || d <= 0. {
                return None;
            }
            let mut shunt = Sum::default();
            for v in row.values() {
                shunt.add(v.value());
            }
            if row.len() == 3 && shunt.value() > 8. * f64::EPSILON * d {
                continue;
            }
            let row = std::mem::take(&mut self.rows[i]);
            let rhs = self.rhs[i];
            for (&j, &v) in &row {
                if i == j {
                    continue;
                }
                let w = v.value() / d;
                self.rows[j].remove(&i);
                self.rhs[j].sub_product(w, rhs.value());
                for (&k, &u) in &row {
                    if k != i {
                        let (left, right) = if j <= k {
                            (w, u.value())
                        } else {
                            (u.value() / d, v.value())
                        };
                        self.rows[j].entry(k).or_default().sub_product(left, right);
                    }
                }
                if self.passive.contains(&j) {
                    pending.insert(j);
                }
            }
            self.keep.remove(&i);
            self.passive.remove(&i);
            pivots.push(Pivot { i, row, rhs });
        }
        Some(pivots)
    }

    fn schur(&mut self) -> Option<Vec<Mesh>> {
        let mut meshes = Vec::new();
        for nodes in self.components() {
            let matrix = principal(&self.rows, &nodes);
            if !grounded(&matrix) {
                return None;
            }
            let mut border = BTreeMap::<usize, Vec<_>>::new();
            for (k, &i) in nodes.iter().enumerate() {
                for (&j, &v) in &self.rows[i] {
                    if !self.passive.contains(&j) {
                        border.entry(j).or_default().push((k, v.value()));
                    }
                }
            }
            if border.len() > MAX_BORDER {
                continue;
            }
            let factor = ldl::Plan::build(&matrix, vec![])
                .ok()??
                .factor(&matrix, vec![])?;
            let rhs = nodes
                .iter()
                .map(|&i| self.rhs[i].value())
                .collect::<Vec<_>>();
            let mut work = Vec::new();
            let mut solve = |b: &[f64]| factor.solve(&matrix, b, 1, vec![], &mut work).map(|v| v.0);
            let particular = solve(&rhs)?;
            for (&j, col) in &border {
                let mut b = vec![0.; nodes.len()];
                for &(k, v) in col {
                    self.rhs[j].sub_product(v, particular[k]);
                    b[k] = v;
                }
                let response = solve(&b)?;
                for (&i, row) in &border {
                    let entry = self.rows[i].entry(j).or_default();
                    for &(k, v) in row {
                        entry.sub_product(v, response[k]);
                    }
                }
            }
            for i in &nodes {
                self.keep.remove(i);
            }
            meshes.push(Mesh {
                nodes,
                matrix,
                factor,
                border: border.into_iter().collect(),
                rhs,
            });
        }
        Some(meshes)
    }
}

// Stream a row of R from a transposed solve. Treat its computed binary64
// entries as exact numbers. Outward FMA intervals enclose every term of
// I-RA and Rr, including roundoff, without storing R or assuming accurate LU.
fn verified_contraction(a: &Matrix, b: &[f64], tol: &[f64]) -> Option<f64> {
    let n = a.dim();
    if tol.iter().any(|&v| !v.is_finite() || v <= 0.) {
        return None;
    }
    let (lu, scale, _) = scaled_factor(a)?;
    let mut work = vec![0.; n];
    let mut row = vec![0.; n];
    let mut bounds = vec![(0., 0.); n];
    let mut q = 0_f64;
    let mut correction = 0_f64;
    let enclose = |(lo, hi): (f64, f64), r: f64, v: f64| {
        (r.mul_add(v, lo).next_down(), r.mul_add(v, hi).next_up())
    };
    for i in 0..n {
        row.fill(0.);
        row[i] = 1.;
        multiply(&mut row, &scale.col_scale);
        lu.solve_transpose(&mut row, &mut work);
        multiply(&mut row, &scale.row_scale);
        if !crate::linear::all_finite(&row) {
            return None;
        }
        bounds.fill((0., 0.));
        bounds[i] = (1., 1.);
        let mut rb = (0., 0.);
        for (k, &r) in row.iter().enumerate() {
            rb = enclose(rb, r, b[k]);
            for &(j, v) in a.row(k) {
                bounds[j] = enclose(bounds[j], -r, v);
            }
        }
        let mut sum = 0.;
        for (&(lo, hi), &scale) in bounds.iter().zip(tol) {
            sum = lo.abs().max(hi.abs()).mul_add(scale, sum).next_up();
        }
        let norm = (sum / tol[i]).next_up();
        let drift = (rb.0.abs().max(rb.1.abs()) / tol[i]).next_up();
        if !norm.is_finite() || !drift.is_finite() {
            return None;
        }
        q = q.max(norm);
        correction = correction.max(drift);
        if q >= 1. || correction > (1. - q).next_down() {
            return None;
        }
    }
    Some(q)
}

fn scaled_factor(a: &Matrix) -> Option<(GpLu, ordering::Assignment, f64)> {
    let n = a.dim();
    let (pattern, mut v) = csc(a)?;
    let scale = ordering::weighted(&pattern, &v)?;
    let mut norm = 0_f64;
    for j in 0..n {
        let mut column = 0.;
        for s in pattern.column(j) {
            v[s] *= scale.row_scale[pattern.row_idx[s]];
            v[s] *= scale.col_scale[j];
            column += v[s].abs();
        }
        norm = norm.max(column);
    }
    let mut lu = GpLu::analyze(&pattern).ok()?;
    lu.factor(&v).ok()?;
    Some((lu, scale, norm))
}

fn multiply(z: &mut [f64], d: &[f64]) {
    for (x, s) in z.iter_mut().zip(d) {
        *x *= s;
    }
}

fn reduced_solve(a: &Matrix, b: &mut [f64]) -> Option<f64> {
    let n = a.dim();
    if n == 0 {
        return Some(1.);
    }
    let (lu, scale, norm) = scaled_factor(a)?;
    let mut work = vec![0.; n];
    let inv = inverse_norm_1(&mut vec![0.; n], |z, transpose| {
        if transpose {
            lu.solve_transpose(z, &mut work)
        } else {
            lu.solve(z, &mut work)
        }
    });
    let rcond = (norm * inv).recip();
    if !rcond.is_finite() || rcond <= 0. {
        return None;
    }
    multiply(b, &scale.row_scale);
    lu.solve(b, &mut work);
    multiply(b, &scale.col_scale);
    Some(rcond)
}

pub(crate) fn certify(
    a: &Matrix,
    pairs: &[(usize, usize)],
    passive: &[bool],
    b: &[f64],
    tol: &[f64],
    x: &mut [f64],
) -> Option<(usize, f64)> {
    let keep: BTreeSet<_> = pairs.iter().map(|p| p.0).collect();
    if pairs.iter().any(|p| !keep.contains(&p.1)) {
        return None;
    }
    let mut net = Network {
        passive: keep.iter().copied().filter(|&i| passive[i]).collect(),
        rows: vec![Row::new(); a.dim()],
        rhs: vec![Sum::default(); a.dim()],
        keep,
    };
    if net.passive.is_empty() {
        return None;
    }
    for &i in &net.keep {
        net.rhs[i].add(b[i]);
        for &(j, v) in a.row(i) {
            if net.keep.contains(&j) {
                net.rows[i].insert(j, Sum(v, 0.));
            } else {
                net.rhs[i].sub_product(v, x[j]);
            }
        }
    }
    // Prove the original passive components before any cancellation.
    for nodes in net.components() {
        if !grounded(&principal(&net.rows, &nodes)) {
            return None;
        }
    }

    // A rounded Schur complement can be a well-conditioned scalar even
    // when the original block is exactly singular. Prove contraction on
    // the untouched principal block, before either elimination. With
    // D = diag(tol), ||D^-1 (I - R A) D||_inf < 1 proves invertibility
    // independently of the accuracy of the factors or the reduction.
    {
        let ids: Vec<_> = net.keep.iter().copied().collect();
        let original = principal(&net.rows, &ids);
        let rhs: Vec<_> = ids.iter().map(|&i| net.rhs[i].value()).collect();
        let tolerance: Vec<_> = ids.iter().map(|&i| tol[i]).collect();
        verified_contraction(&original, &rhs, &tolerance)?;
    }

    let pivots = net.peel()?;
    let meshes = net.schur()?;

    let ids: Vec<_> = net.keep.into_iter().collect();
    let s = principal(&net.rows, &ids);
    let mut rhs: Vec<_> = ids.iter().map(|&i| net.rhs[i].value()).collect();
    let rcond = reduced_solve(&s, &mut rhs)?;
    for (&i, d) in ids.iter().zip(rhs) {
        x[i] = d;
    }
    for mesh in meshes {
        let mut b = mesh.rhs;
        for (j, col) in mesh.border {
            for (k, v) in col {
                b[k] = (-v).mul_add(x[j], b[k]);
            }
        }
        let (z, ..) = mesh
            .factor
            .solve(&mesh.matrix, &b, 1, vec![], &mut vec![])?;
        for (i, d) in mesh.nodes.into_iter().zip(z) {
            x[i] = d;
        }
    }
    for Pivot { i, row, mut rhs } in pivots.into_iter().rev() {
        for (&j, &v) in &row {
            if i != j {
                rhs.sub_product(v.value(), x[j]);
            }
        }
        x[i] = rhs.value() / row[&i].value();
    }
    Some((ids.len(), rcond))
}

// A resolved wire may end on a stiff prescribed rail through a small
// conductance (#2288). Prove each wire independently with the rail edge
// *removed*, then prove the rail itself. Adding the reciprocal edges back
// is positive semidefinite. No wire may rely on another wire's ground.
// The caller still projects the signed residual through the full LU.
pub(super) fn grounded_wires(
    a: &Matrix,
    pairs: &[(usize, usize)],
    refs: &[crate::linear::Reference],
) -> bool {
    use crate::linear::Reference;
    let mut rail = None;
    let mut branch = None;
    let mut groups = BTreeMap::<usize, Vec<usize>>::new();
    for &(i, j) in pairs {
        if i != j {
            return false;
        }
        if let Reference::WeakTie(k) = refs[i] {
            groups.entry(k).or_default().push(i);
        } else if a.get(i, i) < 0. {
            if branch.replace(i).is_some() {
                return false;
            }
        } else if rail.replace(i).is_some() {
            return false;
        }
    }
    let Some(rail) = rail else {
        return false;
    };
    let mut rail_shunt = a.get(rail, rail);
    // Small-signal assembly may promote the rail resistor to an
    // explicit branch. Eliminate only a two-terminal, positive R law.
    if let Some(k) = branch {
        let sign = a.get(k, rail);
        if sign.abs() != 1.
            || a.get(rail, k) != sign
            || a.row(k).len() != 3
            || !a
                .row(k)
                .iter()
                .any(|&(j, v)| j != rail && j != k && v == -sign && !pairs.iter().any(|p| p.0 == j))
        {
            return false;
        }
        rail_shunt -= a.get(k, k).recip();
    }
    let mut edges = 0;
    for &(j, v) in a.row(rail) {
        if j == rail || Some(j) == branch {
            continue;
        }
        if v >= 0. || v != a.get(j, rail) {
            return false;
        }
        if matches!(refs[j], Reference::WeakTie(_)) {
            rail_shunt += v;
            edges += 1;
        }
    }
    if !rail_shunt.is_finite()
        || edges != groups.len()
        || rail_shunt <= f64::EPSILON.sqrt() * a.get(rail, rail)
    {
        return false;
    }
    for mut nodes in groups.into_values() {
        nodes.sort_unstable();
        let mut wire = Matrix::new(nodes.len());
        let mut tied = false;
        for (k, &i) in nodes.iter().enumerate() {
            let mut degree = 0;
            for &(j, v) in a.row(i) {
                if j == rail {
                    if tied || v >= 0. || v != a.get(rail, i) {
                        return false;
                    }
                    tied = true;
                    wire.add(k, k, v);
                } else if let Ok(l) = nodes.binary_search(&j) {
                    wire.add(k, l, v);
                } else {
                    return false;
                }
                degree += usize::from(j != i);
            }
            if degree > 2 {
                return false;
            }
        }
        if !tied || !grounded(&wire) {
            return false;
        }
    }
    true
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rounded_scalar_schur_cannot_certify_an_exact_null_vector() {
        let mut a = Matrix::new(3);
        for (i, row) in [[17., 0., -10.], [0., 17., -11.], [-10., -11., 13.]]
            .into_iter()
            .enumerate()
        {
            for (j, v) in row.into_iter().enumerate() {
                a.add(i, j, v / 32768.);
            }
        }
        let pairs = [(0, 0), (1, 1), (2, 2)];
        assert_eq!(a.backward_error(&[10., 11., 17.], &[0.; 3]), 0.);
        assert!(certify(
            &a,
            &pairs,
            &[true, true, false],
            &[0.; 3],
            &[1e-6; 3],
            &mut [0.; 3],
        )
        .is_none());
    }

    #[test]
    fn split_wire_with_active_mos_has_wide_contraction_margin() {
        // 240 ohms, a 2 Gohm rail tie and an active device with its
        // drain and gate at opposite ends (gm = 0.4 nS).
        for split in [false, true] {
            let n = 241 + usize::from(split);
            let mut a = Matrix::new(n);
            for i in 1..n {
                let g = if split && (120..=121).contains(&i) {
                    2.
                } else {
                    1.
                };
                a.add(i - 1, i - 1, g);
                a.add(i, i, g);
                a.add(i, i - 1, -g);
                a.add(i - 1, i, -g);
            }
            a.add(0, 0, 0.5e-9);
            a.add(0, n - 1, 0.4e-9);
            let b = vec![0.; n];
            let tol = vec![1e-6; n];
            let q = verified_contraction(&a, &b, &tol).unwrap();
            assert!(q < 0.01, "split={split}, q={q:e}");
            let pairs: Vec<_> = (0..n).map(|i| (i, i)).collect();
            let passive: Vec<_> = (0..n).map(|i| i > 0 && i < n - 1).collect();
            let (size, _) = certify(&a, &pairs, &passive, &b, &tol, &mut vec![0.; n]).unwrap();
            assert_eq!(size, 2);
        }
    }

    #[test]
    fn oversized_border_requires_determinacy_even_at_zero_rhs() {
        let n = MAX_BORDER + 2;
        let mut a = Matrix::new(n);
        for i in 1..n {
            a.add(0, 0, 1.);
            a.add(i, i, 1.);
            a.add(i, 0, -1.);
            a.add(0, i, -1.);
        }
        let mut passive = vec![false; n];
        passive[0] = true;
        let pairs: Vec<_> = (0..n).map(|i| (i, i)).collect();
        let check = |a: &Matrix, drive: f64| {
            let mut b = vec![0.; n];
            b[1] = drive;
            certify(a, &pairs, &passive, &b, &vec![1e-6; n], &mut vec![0.; n])
        };
        assert!(check(&a, 0.).is_none());
        a.add(1, 1, 1e-9);
        let (size, rcond) = check(&a, 0.).unwrap();
        assert_eq!(size, n);
        assert!(rcond > 0. && rcond <= crate::linear::rank_threshold(size));
        assert!(check(&a, 1e-11).is_none());
    }

    #[test]
    fn a_grounded_component_cannot_certify_a_floating_neighbor() {
        let mut a = Matrix::new(4);
        for i in [0, 2] {
            a.add(i, i, 1.);
            a.add(i + 1, i + 1, 1.);
            a.add(i + 1, i, -1.);
            a.add(i, i + 1, -1.);
        }
        a.add(0, 0, 1.);
        let pairs = [(0, 0), (1, 1), (2, 2), (3, 3)];
        assert!(certify(
            &a,
            &pairs,
            &[false, true, true, true],
            &[0.; 4],
            &[1.; 4],
            &mut [0.; 4]
        )
        .is_none());
    }
}
