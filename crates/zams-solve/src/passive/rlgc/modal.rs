//! Power-dual modal bases. For u = B^T v and I = B i, series matrices
//! transform as B^T Z B and shunt matrices as B^-1 Y B^-T.
use super::{DjordjevicSarkar, RlgcLine, RlgcModel};
use crate::detmath;
use crate::{error, CircuitBuilder, Node, Result, GROUND};

type Matrix = [[f64; 4]; 4];
const TOL: f64 = 64. * f64::EPSILON;

fn identity() -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j)))
}

fn product(a: &Matrix, b: &Matrix, m: usize) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..m).map(|k| a[i][k] * b[k][j]).sum()))
}

fn congruence(a: &Matrix, b: &Matrix, m: usize) -> Matrix {
    let ab = product(a, b, m);
    std::array::from_fn(|i| std::array::from_fn(|j| (0..m).map(|k| b[k][i] * ab[k][j]).sum()))
}

// C is proportional to K K^T. Whitening the shunt capacitance leaves an
// ordinary symmetric eigenproblem for K^T L K.
fn bases(c: &[f64], m: usize) -> Result<(Matrix, Matrix)> {
    let scale = detmath::sqrt((0..m).map(|i| c[i * m + i]).fold(0., f64::max));
    let mut k = Matrix::default();
    let mut dual = identity();
    for i in 0..m {
        for j in 0..=i {
            let entry =
                c[i * m + j] / scale / scale - (0..j).map(|h| k[i][h] * k[j][h]).sum::<f64>();
            k[i][j] = if i == j {
                detmath::sqrt(entry)
            } else {
                entry / k[j][j]
            };
        }
        if !(k[i][i].is_finite() && k[i][i] > 0.) {
            return Err(error("unresolvable RLGC capacitance factor"));
        }
        // Solve K dual^T = I by forward substitution.
        for (j, row) in dual[..=i].iter_mut().enumerate() {
            row[i] = (row[i] - (j..i).map(|h| k[i][h] * row[h]).sum::<f64>()) / k[i][i];
        }
    }
    Ok((k, dual))
}

fn max_abs(a: &Matrix) -> f64 {
    a.iter().flatten().map(|x| x.abs()).fold(0., f64::max)
}

// Rotate only within a still-degenerate subspace. q accumulates the shared
// orthogonal factor for both dual bases. Sorting is unnecessary for Jacobi.
fn jacobi(a: &mut Matrix, q: &mut Matrix, group: &[usize]) -> Result<()> {
    for _ in 0..64 {
        let mut rotated = false;
        for (k, &p) in group.iter().enumerate() {
            for &r in &group[k + 1..] {
                let x = a[p][r];
                if x.abs()
                    <= f64::EPSILON * detmath::sqrt(a[p][p].abs()) * detmath::sqrt(a[r][r].abs())
                {
                    continue;
                }
                let h = 0.5 * a[r][r] - 0.5 * a[p][p];
                let t = x / (h + detmath::hypot(h, x).copysign(h));
                let cos = 1. / detmath::hypot(t, 1.);
                let sin = t * cos;
                a[p][p] -= t * x;
                a[r][r] += t * x;
                a[p][r] = 0.;
                a[r][p] = 0.;
                for &j in group {
                    if j != p && j != r {
                        let (u, v) = (a[j][p], a[j][r]);
                        a[j][p] = cos * u - sin * v;
                        a[j][r] = sin * u + cos * v;
                        a[p][j] = a[j][p];
                        a[r][j] = a[j][r];
                    }
                }
                for row in &mut *q {
                    let (u, v) = (row[p], row[r]);
                    row[p] = cos * u - sin * v;
                    row[r] = sin * u + cos * v;
                }
                rotated = true;
            }
        }
        if !rotated {
            return Ok(());
        }
    }
    Err(error("RLGC modal Jacobi iteration did not converge"))
}

struct Coefficient {
    name: &'static str,
    series: bool,
    physical: Matrix,
    scale: f64,
}

impl Coefficient {
    fn new(name: &'static str, series: bool, values: &[f64], m: usize) -> Self {
        let mut physical = Matrix::default();
        let scale = values.iter().map(|x| x.abs()).fold(0., f64::max);
        for (dst, row) in physical.iter_mut().zip(values.chunks_exact(m)) {
            dst[..m].copy_from_slice(row);
        }
        Self {
            name,
            series,
            physical,
            scale,
        }
    }

    fn loss_diagonal(&self, basis: &Matrix, m: usize) -> Result<[f64; 4]> {
        let physical: Vec<_> = self.physical[..m]
            .iter()
            .flat_map(|row| row[..m].iter().copied())
            .collect();
        let mut diag = [0.; 4];
        let unresolved = || error(format!("unresolvable RLGC modal {} loss", self.name));
        for (i, d) in diag[..m].iter_mut().enumerate() {
            let column = basis.map(|row| row[i]);
            let (v, e) = super::minors::quadratic(&physical, &column[..m]);
            if v == 0. {
                continue;
            }
            // Split the exponent so the intermediate power of two does not
            // underflow before multiplication by the significand.
            let value =
                (v * detmath::powi(2_f64, e.max(-1022))) * detmath::powi(2_f64, (e + 1022).min(0));
            if !(value > 0. && value.is_finite()) {
                return Err(unresolved());
            }
            // A rounded rotation can leak O(eps) amplitude into a loss axis.
            // Bound that amplitude locally, retaining isolated tiny losses.
            let uncertainty: f64 = (0..m)
                .map(|j| TOL * column[j].abs() * detmath::sqrt(self.physical[j][j]))
                .sum();
            if detmath::sqrt(value) > uncertainty {
                *d = value;
            } else {
                // Every physical row must annihilate a proposed null vector
                // to componentwise rounding accuracy, including weak rows.
                for row in &self.physical[..m] {
                    let terms = std::array::from_fn::<_, 4, _>(|j| row[j] * column[j]);
                    let scale: f64 = terms.iter().map(|x| x.abs()).sum();
                    if !scale.is_finite() || terms.iter().sum::<f64>().abs() > TOL * scale {
                        return Err(unresolved());
                    }
                }
            }
        }
        if diag.iter().filter(|&&x| x > 0.).count() != super::minors::rank(&physical, m) {
            return Err(unresolved());
        }
        Ok(diag)
    }

    fn transform(&self, b: &Matrix, dual: &Matrix, m: usize, scale: f64) -> Result<Matrix> {
        let input = self.physical.map(|row| row.map(|x| x / scale));
        let a = congruence(&input, if self.series { b } else { dual }, m);
        if a.iter().flatten().any(|x| !x.is_finite()) {
            return Err(error(format!("unrepresentable RLGC modal {}", self.name)));
        }
        Ok(a)
    }
}

fn coefficients(line: &RlgcLine, ds: Option<&DjordjevicSarkar>, m: usize) -> [Coefficient; 7] {
    [
        ("L", true, line.l.as_slice()),
        ("R", true, &line.r),
        ("Rs", true, line.rs.as_deref().unwrap_or(&[])),
        ("G", false, &line.g),
        ("Gd", false, line.gd.as_deref().unwrap_or(&[])),
        ("delta C", false, ds.map_or(&[][..], |d| &d.delta_c)),
        ("C", false, &line.c),
    ]
    .map(|(name, series, values)| Coefficient::new(name, series, values, m))
}

// L fixes the axes outside repeated flight-time eigenspaces. Within each
// remaining subspace use the largest relative loss eigengap to split it,
// then repeat (a loss matrix may itself have repeated or zero eigenvalues).
fn common_basis(coeffs: &[Coefficient], k: &Matrix, dual: &Matrix, m: usize) -> Result<Matrix> {
    let mut matrices = Vec::new();
    for coeff in coeffs.iter().filter(|a| a.scale > 0.) {
        let mut a = coeff.transform(k, dual, m, coeff.scale)?;
        let scale = max_abs(&a);
        if scale > 0. {
            for x in a.iter_mut().flatten() {
                *x /= scale;
            }
        }
        matrices.push(a);
    }
    let (mut l, loss) = (matrices[0], &matrices[1..]);
    let mut q = identity();
    let mut order: Vec<_> = (0..m).collect();
    jacobi(&mut l, &mut q, &order)?;
    order.sort_by(|&i, &j| l[i][i].total_cmp(&l[j][j]));
    let mut groups = Vec::new();
    let mut rest = order.as_slice();
    while let Some(&first) = rest.first() {
        let end = 1 + rest[1..].partition_point(|&i| l[i][i] - l[first][first] <= TOL * l[i][i]);
        if end > 1 {
            groups.push(rest[..end].to_vec());
        }
        rest = &rest[end..];
    }
    while let Some(group) = groups.pop() {
        let mut best_gap = TOL / m as f64;
        let mut best = None;
        for a in loss {
            let mut restricted = congruence(a, &q, m);
            let mut rotation = q;
            jacobi(&mut restricted, &mut rotation, &group)?;
            let mut order = group.clone();
            order.sort_by(|&i, &j| restricted[i][i].total_cmp(&restricted[j][j]));
            for (j, pair) in order.windows(2).enumerate() {
                let [lo, hi] = [pair[0], pair[1]];
                let gap = restricted[hi][hi] - restricted[lo][lo];
                if gap > best_gap {
                    best_gap = gap;
                    best = Some((rotation, order.clone(), j + 1));
                }
            }
        }
        if let Some((rotation, order, split)) = best {
            q = rotation;
            for block in [&order[..split], &order[split..]] {
                if block.len() > 1 {
                    groups.push(block.to_vec());
                }
            }
        }
    }
    Ok(q)
}

fn decompose(c: &[f64], coeffs: &[Coefficient; 7], m: usize) -> Result<(Matrix, [[f64; 4]; 7])> {
    let mut diag = coeffs
        .each_ref()
        .map(|a| std::array::from_fn(|i| a.physical[i][i]));
    if coeffs
        .iter()
        .all(|a| (0..m).all(|i| (0..i).all(|j| a.physical[i][j] == 0.)))
    {
        return Ok((identity(), diag));
    }
    let (k, dual_k) = bases(c, m)?;
    let q = common_basis(&coeffs[..6], &k, &dual_k, m)?;

    // Certify the actual stamping bases after unit-normalizing the turns.
    let mut b = product(&k, &q, m);
    let mut dual = product(&dual_k, &q, m);
    for i in 0..m {
        let norm = b.iter().fold(0_f64, |s, row| detmath::hypot(s, row[i]));
        for j in 0..m {
            b[j][i] /= norm;
            dual[j][i] *= norm;
        }
    }
    // Project in physical units so widely separated diagonal losses retain
    // their magnitudes even when their ratio underflows.
    for (d, coeff) in diag.iter_mut().zip(coeffs) {
        let a = coeff.transform(&b, &dual, m, 1.)?;
        let tolerance = TOL * max_abs(&a);
        for i in 0..m {
            if (0..m).any(|j| i != j && a[i][j].abs() > tolerance) {
                return Err(error(format!(
                    "RLGC-NONMODAL: {} has modal off-diagonal coupling",
                    coeff.name
                )));
            }
            d[i] = a[i][i];
        }
        if !matches!(coeff.name, "L" | "C") && coeff.scale > 0. {
            *d = coeff.loss_diagonal(if coeff.series { &b } else { &dual }, m)?;
        }
    }

    Ok((b, diag))
}

/// Independently synthesized modes and the transformer at each line end.
#[derive(Clone, Debug)]
pub struct ModalLine {
    modes: Vec<(Vec<f64>, RlgcModel)>,
    dc_through: [bool; 4],
}

impl ModalLine {
    pub(super) fn double_flight(&mut self) {
        for (_, model) in &mut self.modes {
            let RlgcModel::Branin { td, .. } = model else {
                unreachable!()
            };
            *td *= 2.;
        }
    }
    /// Transformer turns and passive scalar model for each mode.
    pub fn modes(&self) -> &[(Vec<f64>, RlgcModel)] {
        &self.modes
    }

    pub(super) fn synthesize(
        line: &RlgcLine,
        ds: Option<&DjordjevicSarkar>,
        m: usize,
        mut scalar: impl FnMut(&RlgcLine, Option<&DjordjevicSarkar>) -> Result<RlgcModel>,
    ) -> Result<RlgcModel> {
        let coeffs = coefficients(line, ds, m);
        let (b, diag) = decompose(&line.c, &coeffs, m)?;
        let [l, r, rs, g, gd, dc, c] = diag;
        let mut modes = Vec::with_capacity(m);
        for i in 0..m {
            if l[i] <= 0. || c[i] <= 0. {
                return Err(error(
                    "unrepresentable RLGC modal inductance or capacitance",
                ));
            }
            let mut mode = RlgcLine::single(line.length, r[i], l[i], g[i], c[i]);
            mode.rs = line.rs.as_ref().map(|_| vec![rs[i]]);
            mode.gd = line.gd.as_ref().map(|_| vec![gd[i]]);
            let dielectric = ds.map(|d| DjordjevicSarkar {
                f_low: d.f_low,
                f_high: d.f_high,
                delta_c: vec![dc[i]],
            });
            let model = scalar(&mode, dielectric.as_ref())?;
            modes.push((b[..m].iter().map(|row| row[i]).collect(), model));
        }
        Ok(RlgcModel::Modal(Self {
            modes,
            dc_through: std::array::from_fn(|i| i < m && r[i] == 0.),
        }))
    }

    // At DC each zero-R mode constrains turns · (Vnear - Vfar) = 0.
    // Pivot on the surviving conductor columns, retaining the strongest
    // independent rows. The other through currents are free circulations.
    pub(super) fn dc_chords(&self, ports: &[(Node, Node)], series: Option<&[f64]>) -> [bool; 4] {
        let m = self.modes.len();
        let tied = |j: usize| {
            let (p, n) = ports[j];
            let (q, r) = ports[j + m];
            ((p == n && q == r) || (p, n) == (q, r)) && series.is_none_or(|a| a[j * m + j] == 0.)
        };
        if !(0..m).any(tied) {
            return [false; 4];
        }
        let mut chords = self.dc_through;
        // The full turns matrix is invertible, so even a weak column is
        // independent. Only a subset of modes can have dependent columns
        // with roundoff left over from the modal rotations.
        let tolerance = if chords[..m].contains(&false) {
            TOL
        } else {
            0.
        };
        let mut rows = Matrix::default();
        for (row, (turns, _)) in rows.iter_mut().zip(&self.modes) {
            row[..m].copy_from_slice(turns);
        }
        for j in (0..m).filter(|&j| !tied(j)) {
            let Some(p) = (0..m)
                .filter(|&i| chords[i])
                .max_by(|&a, &b| rows[a][j].abs().total_cmp(&rows[b][j].abs()))
            else {
                break;
            };
            let pivot = rows[p];
            if pivot[j].abs() <= tolerance {
                continue;
            }
            chords[p] = false;
            for i in 0..m {
                if chords[i] {
                    let scale = rows[i][j] / pivot[j];
                    for k in j + 1..m {
                        rows[i][k] -= scale * pivot[k];
                    }
                }
            }
        }
        chords
    }

    pub(super) fn stamp(&self, b: &mut CircuitBuilder, ports: &[(Node, Node)]) -> Result<()> {
        let m = self.modes.len();
        if !b.valid_line_ports(ports, 2 * m) {
            return Err(error(
                "expected allocated near and far terminal pairs for each RLGC conductor",
            ));
        }
        self.stamp_modes(b, ports, self.dc_chords(ports, None))
    }

    pub(super) fn stamp_modes(
        &self,
        b: &mut CircuitBuilder,
        ports: &[(Node, Node)],
        chords: [bool; 4],
    ) -> Result<()> {
        for ((turns, model), chord) in self.modes.iter().zip(chords) {
            let ends = [0, self.modes.len()].map(|start| {
                let u = b.aux_unknown();
                let i = b.aux_unknown();
                b.vccs(u, GROUND, i, GROUND, -1.);
                b.vccs(i, GROUND, u, GROUND, -1.);
                for (&t, &(p, n)) in turns.iter().zip(&ports[start..]) {
                    if p != n {
                        b.vccs(p, n, i, GROUND, t);
                        b.vccs(i, GROUND, p, n, t);
                    }
                }
                (u, GROUND)
            });
            b.stamp_line_mode(model, &ends, chord)?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn unresolved_positive_loss_cannot_be_promoted_to_a_null_mode() {
        // Gram matrix of (n,1), (n+1,1) has exact determinant one.
        // Both vectors and all four integer products fit exactly in f64.
        let n = 2_f64.powi(25);
        let line = RlgcLine {
            length: 1.,
            l: vec![1., 0., 0., 1.],
            c: vec![1., 0., 0., 1.],
            r: vec![
                n * n + 1.,
                n * (n + 1.) + 1.,
                n * (n + 1.) + 1.,
                (n + 1.).powi(2) + 1.,
            ],
            g: vec![0.; 4],
            rs: None,
            gd: None,
        };
        let err = line.transient_model(None).unwrap_err();
        assert!(
            err.to_string().contains("unresolvable RLGC modal R loss"),
            "{err}"
        );
    }

    #[test]
    fn projection_preserves_an_isolated_weak_loss() -> Result<()> {
        let eye = vec![1., 0., 0., 0., 1., 0., 0., 0., 1.];
        let mut line = RlgcLine {
            length: 1.,
            l: eye.clone(),
            c: eye,
            r: vec![4e150, 0., 0., 0., 4e150, 0., 0., 0., 1e-200],
            g: vec![0.; 9],
            rs: None,
            gd: None,
        };
        for mutual in [0., 1e150] {
            line.r[1] = mutual;
            line.r[3] = mutual;
            let (_, diag) = decompose(&line.c, &coefficients(&line, None, 3), 3)?;
            assert!(diag[1][..3].contains(&1e-200));
        }
        Ok(())
    }
}
