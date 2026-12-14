//! A linear network only needs the fundamental. Factor its complex BDF2
//! charge companion once, and leave the DC bias and other harmonics exact.
use super::{Result, TAU, Z};
use zams_solve::{
    linear::{Csc, Matrix},
    sparse_lu::{CscPattern, GpLu, SparseLuBackend},
    Circuit, EnvelopeWork, HarmonicBalance,
};

// Reuse the original-coordinate factors. Scaling the columns independently
// can destroy exact cancellation between a drive and a coupled unknown.
struct Companion {
    pattern: CscPattern,
    values: Vec<f64>,
    lu: GpLu,
    work: Vec<f64>,
    residual: Vec<f64>,
    x: Vec<f64>,
}

impl Companion {
    fn factor(matrix: &Matrix) -> Result<Self> {
        let n = matrix.dim();
        let csc = Csc::from(matrix);
        let pattern = CscPattern {
            n,
            col_ptr: csc.offsets,
            row_idx: csc.row_indices,
        };
        let mut lu = GpLu::analyze(&pattern)?;
        lu.factor(&csc.values)?;
        Ok(Self {
            pattern,
            values: csc.values,
            lu,
            work: vec![0.; n],
            residual: vec![0.; n],
            x: vec![0.; n],
        })
    }

    fn solve(&mut self, rhs: &mut [f64]) -> Result<()> {
        // Leave room for |b| + |A||x| in the refinement check. Scaling
        // the entire RHS by a power of two preserves the relative error.
        let headroom = (rhs.len() + 1).next_power_of_two() as f64;
        let scale = if rhs.iter().any(|v| v.abs() > f64::MAX / headroom) {
            for v in rhs.iter_mut() {
                let scaled = *v / headroom;
                if scaled * headroom != *v {
                    return Err("linear envelope RHS lost precision during scaling".into());
                }
                *v = scaled;
            }
            headroom
        } else {
            1.
        };
        let eta = self.lu.solve_with_refinement(
            &self.pattern,
            &self.values,
            rhs,
            &mut self.x,
            &mut self.work,
            &mut self.residual,
        );
        if !eta.is_finite() || eta > 1e-10 {
            return Err(
                format!("linear envelope solve failed backward error check (eta={eta:e})").into(),
            );
        }
        for (v, &x) in rhs.iter_mut().zip(&self.x) {
            *v = x * scale;
            if !v.is_finite() {
                return Err("non-finite linear envelope solution".into());
            }
        }
        Ok(())
    }
}

pub(super) fn solve(
    c: &Circuit,
    f: f64,
    k: usize,
    dt: f64,
    gains: &[Z],
) -> Result<(Vec<HarmonicBalance>, EnvelopeWork)> {
    // The envelope entry point checks the grid and device restrictions and
    // supplies the stationary solution for a unit drive (including DC).
    let (mut stationary_points, mut counts) = c.hb_envelope_with_work(f, k, dt, &[1.])?;
    let mut unit = stationary_points.remove(0);
    let bias: Vec<_> = unit.harmonics[0].iter().map(|v| v.re).collect();
    let (g, cap) = c.transient_jacobians(0., &bias)?;
    let dim = g.dim();
    let inv = 0.5 / dt;
    let omega = TAU * f;
    let mut matrix = Matrix::new(2 * dim);
    for r in 0..dim {
        for &(col, v) in g.row(r) {
            matrix.add(r, col, v);
            matrix.add(r + dim, col + dim, v);
        }
        for &(col, v) in cap.row(r) {
            matrix.add(r, col, 3. * inv * v);
            matrix.add(r + dim, col + dim, 3. * inv * v);
            matrix.add(r, col + dim, -omega * v);
            matrix.add(r + dim, col, omega * v);
        }
    }
    let mut factor = Companion::factor(&matrix)?;
    let stationary = unit.harmonics[1].clone();
    let mut prev: Vec<_> = stationary.iter().map(|&s| s * gains[0]).collect();
    let mut delta = vec![Z::default(); dim];
    let mut rhs = vec![0.; dim * 2];
    let mut trace = Vec::with_capacity(gains.len());
    for &gain in gains {
        let target = &mut unit.harmonics[1];
        for (x, &s) in target.iter_mut().zip(&stationary) {
            *x = s * gain;
        }
        // Solve for the departure from the frozen steady-state response.
        // (G + (jw+3a)C)(X-target) = a C [delta_prev - 3(target-X_prev)].
        for r in 0..dim {
            let mut z = Z::default();
            for &(col, v) in cap.row(r) {
                z += (delta[col] - (target[col] - prev[col]) * 3.) * (inv * v);
            }
            rhs[r] = z.re;
            rhs[r + dim] = z.im;
        }
        counts.hb_linear_solves += 1;
        factor.solve(&mut rhs)?;
        for r in 0..dim {
            target[r] += Z::new(rhs[r], rhs[r + dim]);
            if !target[r].is_finite() {
                return Err("non-finite linear envelope".into());
            }
            delta[r] = target[r] - prev[r];
        }
        prev.copy_from_slice(target);
        trace.push(unit.clone());
    }
    counts.outer_steps = trace.len() - 1;
    Ok((trace, counts))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn solve_system<const N: usize>(rows: [[f64; N]; N], mut rhs: [f64; N]) -> [f64; N] {
        let mut matrix = Matrix::new(N);
        for (i, row) in rows.into_iter().enumerate() {
            for (j, value) in row.into_iter().enumerate() {
                matrix.add(i, j, value);
            }
        }
        Companion::factor(&matrix).unwrap().solve(&mut rhs).unwrap();
        rhs
    }

    #[test]
    fn sparse_solve_keeps_exact_cancellation() {
        let a = 1e150;
        for ratio in [2., 3., 4., 5., 7., 10.] {
            let b = ratio * a;
            let x = solve_system([[1., 1., 0.], [0., 1., a], [0., 0., b]], [0., a, b]);
            assert_eq!(x, [0., 0., 1.], "{ratio}");
        }
    }

    #[test]
    fn sparse_solve_keeps_finite_large_rhs() {
        let x = solve_system([[2., -2.], [1., 1.]], [0., 1e308]);
        assert_eq!(x, [5e307, 5e307]);
    }

    #[test]
    fn backward_error_accepts_an_exact_solution_when_the_row_norm_overflows() {
        assert_eq!(solve_system([[1.]], [f64::MAX]), [f64::MAX]);
    }
}
