//! Solve the regularized epigraph QP max min_i(b_i + g_i.s) - |s|²/2
//! within the intersection of the trust box and physical design bounds.
use super::{error, Result, Surface};

fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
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
    for _ in 0..512 {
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
        let gap = dot(&weights, &values) - values[low];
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
        let direction: Vec<_> = gradients[low]
            .iter()
            .zip(&gradients[high])
            .map(|(a, b)| a - b)
            .collect();
        let derivative = |alpha: f64| {
            active[low].beta - active[high].beta
                + v.iter()
                    .zip(&direction)
                    .zip(&limits)
                    .map(|((v, d), [lo, hi])| d * (v + alpha * d).clamp(*lo, *hi))
                    .sum::<f64>()
        };
        let mut upper = weights[high];
        if derivative(upper) > 0. {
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
        weights[high] -= upper;
        weights[low] += upper;
        for (j, entry) in v.iter_mut().enumerate() {
            *entry = weights.iter().zip(&gradients).map(|(p, g)| p * g[j]).sum();
        }
    }
    Err(error("active-set beta QP did not converge"))
}
