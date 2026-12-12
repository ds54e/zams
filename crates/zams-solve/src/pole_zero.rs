//! Finite roots of the frozen small-signal descriptor pencil.
use super::{Backend, Circuit, FrozenMatrix, Node, XfSource, ONE, SWEEP_CHUNKS, Z};
use crate::{
    adjoint::step_linearize,
    error,
    linear::{parallel, Matrix},
    passive::eigen,
    sparse_lu::SparseLuBackend,
    Result,
};
use std::{collections::BTreeMap, f64::consts::TAU};

type Pair = (Node, Node);

/// Finite roots in the complex s plane (rad/s), including multiplicities.
/// Common factors are retained, including unobservable circuit modes.
#[derive(Clone, Debug)]
pub struct PoleZero {
    pub poles: Vec<Z>,
    /// Empty for poles-only analysis.
    pub zeros: Vec<Z>,
    /// K in H(s) = K ∏(s-z) / ∏(s-p). Absent for poles-only analysis or
    /// when K is outside binary64 range. The check uses log magnitudes.
    pub gain: Option<f64>,
    /// Largest relative complex error against three independent XF samples.
    pub max_relative_error: Option<f64>,
}

impl Circuit {
    /// Linearize at the DC operating point. With a unit XF source, also
    /// extract the zeros of V(output.0) - V(output.1) and verify the transfer.
    /// A zero transfer has a singular bordered pencil and returns an error.
    /// Requires lumped G+sC stamps and at most 2048 finite modes per pencil.
    pub fn pole_zero(&self, input: Option<XfSource>, output: Pair) -> Result<PoleZero> {
        self.pole_zero_with_workers(input, output, SWEEP_CHUNKS)
    }

    /// As [Self::pole_zero], using 1 to 20 workers for independent solves.
    pub fn pole_zero_with_workers(
        &self,
        input: Option<XfSource>,
        output: Pair,
        workers: usize,
    ) -> Result<PoleZero> {
        if !(1..=SWEEP_CHUNKS).contains(&workers) {
            return Err(error("pole-zero analysis requires 1..=20 workers"));
        }
        let selector = self.output_selector(output)?;
        let rhs = input
            .as_ref()
            .map(|s| self.xf_rhs(&[(s.clone(), ONE)]))
            .transpose()?;
        let rows = self.with_lti(&Backend::Auto, |_, _, matrix| pencil(matrix))?;
        let bordered = rhs.map(|b| {
            // det [G+sC -b; y^T 0] = det(G+sC) y^T (G+sC)^-1 b.
            let mut bordered = rows.clone();
            let n = bordered.len();
            let mut last = Row::default();
            for (i, row) in bordered.iter_mut().enumerate() {
                if b[i].re != 0. {
                    row.g.insert(n, -b[i].re);
                }
                if selector[i].re != 0. {
                    last.g.insert(i, selector[i].re);
                }
            }
            bordered.push(last);
            bordered
        });
        let (poles, denominator) = spectrum(rows, workers)?;
        let mut result = PoleZero {
            poles,
            zeros: Vec::new(),
            gain: None,
            max_relative_error: None,
        };
        if let (Some(source), Some(bordered)) = (input, bordered) {
            let (zeros, numerator) = spectrum(bordered, workers)?;
            result.zeros = zeros;
            let log_gain = numerator.log_abs - denominator.log_abs;
            let sign = numerator.sign * denominator.sign;
            let gain = sign * log_gain.exp();
            result.gain = (gain.is_finite() && gain != 0.).then_some(gain);

            let grid = result.check_grid();
            let xf = self.xf_sweep_with_workers(&grid, output, workers, &Backend::Auto)?;
            let index = source.index(&xf.sources)?;
            let mut worst = 0_f64;
            for point in xf.points {
                let s = Z::new(0., TAU * point.frequency_hz);
                let actual = result.evaluate(s, sign, log_gain);
                let reference = point.gains[index];
                let relative = (actual - reference).abs() / reference.abs();
                if !relative.is_finite() || relative > 1e-6 {
                    return Err(error(format!(
                        "pole-zero XF check failed at {} Hz (relative error {relative:e})",
                        point.frequency_hz
                    )));
                }
                worst = worst.max(relative);
            }
            result.max_relative_error = Some(worst);
        }
        Ok(result)
    }
}

impl PoleZero {
    fn check_grid(&self) -> [f64; 3] {
        let mut scales: Vec<_> = self
            .poles
            .iter()
            .chain(&self.zeros)
            .map(|r| r.abs())
            .filter(|&w| w > 0.)
            .collect();
        scales.sort_by(f64::total_cmp);
        let mid = scales.get(scales.len() / 2).copied().unwrap_or(1.);
        [0.13, 0.83, 3.7].map(|ratio| {
            let mut w = mid * ratio;
            // Avoid sampling on imaginary-axis poles and transmission nulls.
            for &scale in &scales {
                if (w - scale).abs() < 1e-4 * scale {
                    w = 1.001 * scale;
                }
            }
            w / TAU
        })
    }

    fn evaluate(&self, s: Z, sign: f64, mut log_abs: f64) -> Z {
        let mut phase = Z::new(sign, 0.);
        for (roots, power) in [(&self.zeros, 1.), (&self.poles, -1.)] {
            for &r in roots {
                let z = s - r;
                let norm = z.abs();
                log_abs += power * norm.ln();
                phase = phase * Z::new(z.re / norm, power * z.im / norm);
            }
        }
        phase * log_abs.exp()
    }
}

type Entries = BTreeMap<usize, f64>;

#[derive(Clone, Default)]
struct Row {
    g: Entries,
    c: Entries,
}

fn pencil(matrix: FrozenMatrix) -> Result<Vec<Row>> {
    if !matrix.channels.is_empty() || !matrix.line_delays.is_empty() {
        return Err(error(
            "pole-zero analysis requires a lumped G+sC model without delays or scattering channels",
        ));
    }
    let mut rows = vec![Row::default(); matrix.pattern.n];
    for (j, col) in matrix.pattern.col_ptr.windows(2).enumerate() {
        for k in col[0]..col[1] {
            let row = &mut rows[matrix.pattern.row_idx[k]];
            let g = matrix.conductance[k];
            let c = matrix.capacitance[k];
            if !g.is_finite() || !c.is_finite() {
                return Err(error("non-finite pole-zero stamp"));
            }
            if g != 0. {
                row.g.insert(j, g);
            }
            if c != 0. {
                row.c.insert(j, c);
            }
        }
    }
    Ok(rows)
}

// Leading coefficient of det(G+sC), including row and column permutations.
// Tracking it through deflation leaves all three XF points independent.
struct Leading {
    sign: f64,
    log_abs: f64,
}

impl Leading {
    fn multiply(&mut self, value: f64) {
        self.sign *= value.signum();
        self.log_abs += value.abs().ln();
    }
}

fn largest(row: &Entries) -> Option<(usize, f64)> {
    row.iter()
        .max_by(|a, b| a.1.abs().total_cmp(&b.1.abs()))
        .map(|(&j, &v)| (j, v))
}

fn subtract(row: &mut Entries, pivot: &Entries, factor: f64) -> Result<()> {
    for (&j, &v) in pivot {
        let old = row.get(&j).copied().unwrap_or(0.);
        let new = (-factor).mul_add(v, old);
        if !new.is_finite() {
            return Err(error("non-finite pole-zero elimination"));
        }
        // Local cancellation test preserves independent tiny capacitors
        // even in a pencil containing much larger inductances.
        if new.abs() <= 16. * f64::EPSILON * old.abs() {
            row.remove(&j);
        } else {
            row.insert(j, new);
        }
    }
    Ok(())
}

// Row operations on both G and C expose the left nullspace of C. Substitute
// each constant constraint into both matrices, removing one infinite mode.
// Repeat because substitution may expose further constraints (notably for
// strictly proper transfers with several zeros at infinity).
fn deflate(rows: &mut Vec<Row>, columns: &mut Vec<usize>) -> Result<Leading> {
    let mut lead = Leading {
        sign: 1.,
        log_abs: 0.,
    };
    loop {
        while let Some(i) = rows.iter().position(|r| r.c.is_empty()) {
            let constraint = rows.remove(i).g;
            let (j, pivot) =
                largest(&constraint).ok_or_else(|| error("singular pole-zero pencil"))?;
            let pos = columns.iter().position(|&col| col == j).unwrap();
            columns.remove(pos);
            lead.multiply(if (i + pos) % 2 == 0 { pivot } else { -pivot });
            for row in &mut *rows {
                for entries in [&mut row.g, &mut row.c] {
                    if let Some(&v) = entries.get(&j) {
                        subtract(entries, &constraint, v / pivot)?;
                        entries.remove(&j);
                    }
                }
            }
        }
        for k in 0..rows.len() {
            let Some((j, _)) = largest(&rows[k].c) else {
                break;
            };
            let p = (k..rows.len())
                .max_by(|&a, &b| {
                    let size = |i: usize| rows[i].c.get(&j).copied().unwrap_or(0.).abs();
                    size(a).total_cmp(&size(b))
                })
                .unwrap();
            if p != k {
                rows.swap(k, p);
                lead.sign = -lead.sign;
            }
            let pos = columns.iter().position(|&col| col == j).unwrap();
            if pos != k {
                columns.swap(pos, k);
                lead.sign = -lead.sign;
            }
            let (pivot, rest) = rows[k..].split_first_mut().unwrap();
            for row in rest {
                if let Some(&v) = row.c.get(&j) {
                    let factor = v / pivot.c[&j];
                    subtract(&mut row.c, &pivot.c, factor)?;
                    row.c.remove(&j);
                    subtract(&mut row.g, &pivot.g, factor)?;
                }
            }
        }
        if rows.iter().all(|r| !r.c.is_empty()) {
            for (row, col) in rows.iter().zip(columns.iter()) {
                lead.multiply(row.c[col]);
            }
            return Ok(lead);
        }
    }
}

fn spectrum(mut rows: Vec<Row>, workers: usize) -> Result<(Vec<Z>, Leading)> {
    let mut columns = (0..rows.len()).collect();
    let lead = deflate(&mut rows, &mut columns)?;
    let order = rows.len();
    if order > 2048 {
        return Err(error("pole-zero dense QR exceeds 2048 finite modes"));
    }
    // Infinity in C+tG corresponds to s=0. Deflate it algebraically too,
    // since QR can split a multiple origin root by O(sqrt(eps) * shift).
    for row in &mut rows {
        std::mem::swap(&mut row.g, &mut row.c);
    }
    deflate(&mut rows, &mut columns)?;
    let n = rows.len();
    if n == 0 {
        return Ok((vec![Z::default(); order], lead));
    }
    let mut g = Matrix::new(n);
    let mut c = Matrix::new(n);
    let mut shift = f64::INFINITY;
    let indices: BTreeMap<_, _> = columns.iter().copied().zip(0..).collect();
    for (i, row) in rows.iter_mut().enumerate() {
        std::mem::swap(&mut row.g, &mut row.c);
        for (&j, &v) in &row.g {
            g.add(i, indices[&j], v);
        }
        for (&j, &v) in &row.c {
            c.add(i, indices[&j], v);
        }
        if let Some((_, v)) = largest(&row.c) {
            shift = shift.min((row.g[&columns[i]] / v).abs() * 0.125);
        }
    }
    if !shift.is_finite() || shift == 0. {
        shift = 1.;
    }
    // Retry away from a coincident root. step_linearize factors G+σC by GpLu.
    let (sigma, lu) = [shift, -shift, 0., 2.5 * shift]
        .into_iter()
        .find_map(|s| step_linearize(&g, &c, s, &[]).ok().map(|lu| (s, lu)))
        .ok_or_else(|| error("no regular pole-zero shift"))?;
    // Store the transpose by columns. Its eigenvalues are identical.
    let mut a = vec![vec![Z::default(); n]; n];
    parallel(&mut a, workers, 1, |j, col| {
        let mut rhs: Vec<_> = (0..n).map(|i| c.get(i, j)).collect();
        lu.solve(&mut rhs, &mut vec![0.; n]);
        for (z, v) in col.iter_mut().zip(rhs) {
            if !v.is_finite() {
                return Err(error("non-finite pole-zero solve"));
            }
            z.re = v;
        }
        Ok(())
    })?;
    let mut roots = eigen(a)?;
    for root in &mut roots {
        *root = Z::new(sigma, 0.) - ONE / *root;
        if !root.is_finite() {
            return Err(error("non-finite pole-zero root"));
        }
    }
    roots.resize(order, Z::default());
    roots.sort_by(|a, b| a.re.total_cmp(&b.re).then(a.im.total_cmp(&b.im)));
    Ok((roots, lead))
}
