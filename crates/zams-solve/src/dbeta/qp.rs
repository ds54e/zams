//! Solve the regularized epigraph QP max min_i(b_i + g_i.s) - |s|²/2
//! within the intersection of the trust box and physical design bounds.
use super::{error, Result, Surface};
use crate::linear::{solve, Backend, Matrix};

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}

// Pairwise transfers can zigzag along a narrow ridge. On the current
// simplex face take a joint Newton direction, eliminating one weight so
// the sum stays fixed. Only unclamped coordinates contribute curvature.
fn face_direction(
    weights: &[f64],
    values: &[f64],
    gradients: &[Vec<f64>],
    v: &[f64],
    limits: &[[f64; 2]],
) -> Option<Vec<f64>> {
    let mut support = (0..weights.len()).filter(|&i| weights[i] > 0.);
    let base = support.next()?;
    let indices: Vec<_> = support.collect();
    if indices.len() < 2 {
        return None;
    }
    let rows: Vec<Vec<_>> = indices
        .iter()
        .map(|&i| {
            (0..v.len())
                .filter(|&j| limits[j][0] < v[j] && v[j] < limits[j][1])
                .map(|j| gradients[i][j] - gradients[base][j])
                .collect()
        })
        .collect();
    let mut hessian = Matrix::new(indices.len());
    let mut scale = 0_f64;
    for (i, row) in rows.iter().enumerate() {
        for (j, other) in rows.iter().enumerate() {
            hessian.add(i, j, dot(row, other));
        }
        scale = scale.max(hessian.get(i, i));
    }
    // Clipping can make the Hessian singular. Regularize only the search
    // direction, then minimize the original dual along it.
    for i in 0..indices.len() {
        hessian.add(i, i, 1e-12 * scale.max(1.));
    }
    let rhs: Vec<_> = indices.iter().map(|&i| values[base] - values[i]).collect();
    let (delta, _) = solve(&hessian, &rhs, &Backend::Auto).ok()?;
    let mut direction = vec![0.; weights.len()];
    direction[base] = -delta.iter().sum::<f64>();
    for (i, d) in indices.into_iter().zip(delta) {
        direction[i] = d;
    }
    (dot(&direction, values) < 0.).then_some(direction)
}

pub(super) fn propose(
    active: &[&Surface],
    design: &[f64],
    bounds: &[[f64; 2]],
    radius: f64,
) -> Result<(Vec<f64>, f64)> {
    let width: Vec<_> = bounds.iter().map(|[lo, hi]| hi - lo).collect();
    let limits: Vec<_> = bounds
        .iter()
        .zip(design)
        .zip(&width)
        .map(|(([lo, hi], x), w)| [((lo - x) / w).max(-radius), ((hi - x) / w).min(radius)])
        .collect();
    let gradients: Vec<Vec<_>> = active
        .iter()
        .map(|s| s.gradient.iter().zip(&width).map(|(g, w)| g * w).collect())
        .collect();
    if !gradients.iter().flatten().all(|g| g.is_finite()) {
        return Err(error("overflow scaling beta gradients"));
    }
    // Simplex dual. For a convex combination v of the active gradients,
    // the primal maximizer is clamp(v). Transfer weight from the largest
    // supported dual partial to the smallest, minimizing on that edge.
    let mut weights = vec![0.; active.len()];
    weights[0] = 1.;
    let mut v = gradients[0].clone();
    for iteration in 0..512 {
        let step: Vec<_> = v
            .iter()
            .zip(&limits)
            .map(|(v, [lo, hi])| v.clamp(*lo, *hi))
            .collect();
        let values: Vec<_> = active
            .iter()
            .zip(&gradients)
            .map(|(s, g)| (s.beta - active[0].beta) + dot(g, &step))
            .collect();
        if !values.iter().all(|v| v.is_finite()) {
            return Err(error("non-finite beta QP model"));
        }
        let low = (0..values.len())
            .min_by(|&i, &j| values[i].total_cmp(&values[j]))
            .unwrap();
        let high = (0..values.len())
            .filter(|&i| weights[i] > 0.)
            .max_by(|&i, &j| values[i].total_cmp(&values[j]))
            .unwrap();
        let gap: f64 = weights
            .iter()
            .zip(&values)
            .map(|(w, x)| w * (x - values[low]))
            .sum();
        if gap <= 1e-11 * (1. + values[low].abs()) {
            let trial = design
                .iter()
                .zip(step)
                .zip(&width)
                .zip(bounds)
                .map(|(((x, s), w), [lo, hi])| (x + s * w).clamp(*lo, *hi))
                .collect();
            return Ok((trial, values[low]));
        }
        // Alternate with the edge step so new surfaces can enter the face.
        let joint = if iteration % 2 == 0 {
            face_direction(&weights, &values, &gradients, &v, &limits)
        } else {
            None
        };
        let delta = joint.unwrap_or_else(|| {
            let mut d = vec![0.; weights.len()];
            d[low] = 1.;
            d[high] = -1.;
            d
        });
        let direction: Vec<f64> = (0..v.len())
            .map(|j| delta.iter().zip(&gradients).map(|(d, g)| d * g[j]).sum())
            .collect();
        let slope: f64 = delta
            .iter()
            .zip(active)
            .map(|(d, s)| d * (s.beta - active[0].beta))
            .sum();
        let derivative = |alpha: f64| {
            slope
                + v.iter()
                    .zip(&direction)
                    .zip(&limits)
                    .map(|((v, d), [lo, hi])| d * (v + alpha * d).clamp(*lo, *hi))
                    .sum::<f64>()
        };
        let (leaving, mut upper) = delta
            .iter()
            .enumerate()
            .filter(|(_, d)| **d < 0.)
            .map(|(i, d)| (i, -weights[i] / d))
            .min_by(|a, b| a.1.total_cmp(&b.1))
            .unwrap();
        let hits_boundary = derivative(upper) <= 0.;
        if !hits_boundary {
            let mut lower = 0.;
            for _ in 0..60 {
                let mid = 0.5 * (lower + upper);
                if derivative(mid) > 0. {
                    upper = mid;
                } else {
                    lower = mid;
                }
            }
        }
        for (w, d) in weights.iter_mut().zip(delta) {
            *w = upper.mul_add(d, *w).max(0.);
        }
        if hits_boundary {
            weights[leaving] = 0.;
            for (j, entry) in v.iter_mut().enumerate() {
                *entry = weights.iter().zip(&gradients).map(|(p, g)| p * g[j]).sum();
            }
        } else {
            // Preserve corrections smaller than one ULP of an individual
            // weight when opposing gradients nearly cancel.
            for (entry, d) in v.iter_mut().zip(direction) {
                *entry = upper.mul_add(d, *entry);
            }
        }
    }
    Err(error("active-set beta QP did not converge"))
}
