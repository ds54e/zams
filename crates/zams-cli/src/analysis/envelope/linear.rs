//! A linear network only needs the fundamental. Factor its complex BDF2
//! charge companion once, and leave the DC bias and other harmonics exact.
use super::{Result, TAU, Z};
use zams_solve::{
    linear::{Matrix, SparseFactor},
    Circuit, EnvelopeWork, HarmonicBalance,
};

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
    let mut factor = SparseFactor::analyze(&matrix)?;
    factor.factor(&matrix)?;
    let stationary = unit.harmonics[1].clone();
    let mut prev: Vec<_> = stationary.iter().map(|&s| s * gains[0]).collect();
    let mut delta = vec![Z::default(); dim];
    let mut work = vec![0.; dim * 2];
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
        factor.solve(&mut rhs, &mut work);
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
