//! Equal-weight dual-Dirac model convolved with a common Gaussian.
use crate::{spectre::statistics::normal::survival, Result};

#[derive(Default)]
struct Moments {
    weight: f64,
    mean: f64,
    squares: f64,
}

impl Moments {
    fn add(&mut self, x: f64, weight: f64) {
        if weight > 0. {
            self.weight += weight;
            let delta = x - self.mean;
            self.mean += delta * (weight / self.weight);
            self.squares += weight * delta * (x - self.mean);
        }
    }
}

// Normalize in place while summing in sample order, including the -0.0 seed.
fn normalized_mean(data: &mut [f64], center: f64, scale: f64) -> f64 {
    data.iter_mut()
        .map(|x| {
            *x = (*x - center) / scale;
            *x
        })
        .sum::<f64>()
        / data.len() as f64
}

// EM with fixed component weights and one pooled within-component variance.
// Work in centered, scaled coordinates so even small timing spreads survive
// squaring. Accumulate variance about the new means without subtracting two
// nearly equal second moments (the two-point, zero-RJ limit is common).
pub(super) fn fit(data: &mut [f64]) -> (f64, f64) {
    // Once the extrema differ, any new value distinct from both is a
    // third point, even if it becomes the new minimum or maximum.
    let (mut min, mut max) = (f64::INFINITY, f64::NEG_INFINITY);
    let mut two_point = true;
    for &x in data.iter() {
        if two_point && (x.is_nan() || (min < max && x != min && x != max)) {
            two_point = false;
        }
        min = min.min(x);
        max = max.max(x);
    }
    let scale = max - min;
    if two_point {
        return (scale, 0.);
    }
    let n = data.len() as f64;
    let mean = normalized_mean(data, min.midpoint(max), scale);

    // Match the -0.0 seed and left-to-right order of sum::<f64>() for
    // each moment. Collect the fallback split in this same third pass.
    let (mut squares, mut fourth) = (-0.0, -0.0);
    let (mut lower, mut upper) = (Moments::default(), Moments::default());
    for &x in data.iter() {
        let delta = x - mean;
        squares += delta.powi(2);
        fourth += delta.powi(4);
        if x < mean {
            lower.add(x, 1.);
        } else {
            upper.add(x, 1.);
        }
    }
    let var = squares / n;
    // For a symmetric pair at +/-d the fourth cumulant is -2*d^4.
    let fourth = fourth / n;
    let excess = fourth / var.powi(2) - 3.;
    let resolved_flatness = excess < -(24. / n).sqrt();
    let seed = if resolved_flatness {
        let d = (-0.5 * excess).sqrt().sqrt() * var.sqrt();
        (mean - d, mean + d, (var - d * d).max(var * 1e-12))
    } else {
        // Unequal populations can have positive excess kurtosis. A hard
        // split seeds distinct means and a pooled within-cluster variance.
        (lower.mean, upper.mean, (lower.squares + upper.squares) / n)
    };
    refine(data, scale, var, resolved_flatness, seed)
}

fn refine(
    data: &[f64],
    scale: f64,
    var: f64,
    resolved_flatness: bool,
    (mut left, mut right, mut variance): (f64, f64, f64),
) -> (f64, f64) {
    let n = data.len() as f64;
    for _ in 0..256 {
        if variance == 0. || left == right {
            break;
        }
        let mid = left.midpoint(right);
        let slope = (right - left) / variance;
        let (mut lower, mut upper) = (Moments::default(), Moments::default());
        for &x in data.iter() {
            let odds = (-(x - mid).abs() * slope).exp();
            let minor = odds / (1. + odds);
            let (l, r) = if x < mid {
                (1. - minor, minor)
            } else {
                (minor, 1. - minor)
            };
            lower.add(x, l);
            upper.add(x, r);
        }
        let next = (lower.squares + upper.squares).max(0.) / n;
        let change = (left - lower.mean)
            .abs()
            .max((right - upper.mean).abs())
            .max((variance.sqrt() - next.sqrt()).abs());
        left = lower.mean;
        right = upper.mean;
        variance = next;
        if change < 1e-12 {
            break;
        }
    }
    if !resolved_flatness && variance > 0. {
        // A heavy-tailed single population can also have positive kurtosis.
        // The split fits one additional mean. Use the BIC penalty to avoid
        // declaring a second mode on a sampling-scale likelihood improvement.
        let mid = left.midpoint(right);
        let slope = (right - left) / variance;
        let gain: f64 = data
            .iter()
            .map(|&x| {
                let near = if x < mid { left } else { right };
                (-(x - mid).abs() * slope).exp().ln_1p() - 0.5 * (x - near).powi(2) / variance
            })
            .sum();
        if gain / n + 0.5 * (1. + var.ln() - variance.ln())
            <= std::f64::consts::LN_2 + n.ln() / (2. * n)
        {
            return (0., var.sqrt() * scale);
        }
    }
    ((right - left) * scale, variance.sqrt() * scale)
}

pub(super) fn opening(dj: f64, sigma: f64, ui: f64, rho: f64, target: f64) -> Result<(f64, f64)> {
    // Translate the mixture midpoint to zero. The two roots are then x and
    // UI-x by symmetry. Evaluate both tails directly, including the far wall.
    let half_dj = 0.5 * dj;
    let tail = |x| {
        if sigma == 0. {
            // Right limit at the jump gives the generalized inverse for point masses.
            0.5 * (f64::from(x < -half_dj) + f64::from(x < half_dj))
        } else {
            0.5 * (survival((x - half_dj) / sigma) + survival((x + half_dj) / sigma))
        }
    };
    let ber = |x| rho * (tail(x) + tail(ui - x));
    let (mut lo, mut hi) = (0., ui * 0.5);
    if ber(hi) > target {
        return Err("closed eye at target BER".into());
    }
    if ber(lo) <= target {
        return Ok((0., ui));
    }
    loop {
        let mid = lo.midpoint(hi);
        if mid == lo || mid == hi {
            break;
        }
        if ber(mid) > target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    let tj = 2. * hi;
    Ok((tj, ui - tj))
}

#[cfg(test)]
mod tests {
    use super::super::super::tests::four_way;
    use super::*;

    #[test]
    fn normalized_mean_matches_negative_zero_sum_bits() {
        // Constant samples normally leave fit before the normalization pass.
        let mut data = [-0.0; 65];
        let baseline = data.iter().sum::<f64>() / data.len() as f64;
        let candidate = normalized_mean(&mut data, 0., 0.37);
        assert_eq!(baseline.to_bits(), (-0.0_f64).to_bits());
        assert_eq!(candidate.to_bits(), baseline.to_bits());
    }

    // Preserve the original independent scans through seed selection.
    // Both paths run the same EM iterations and BIC test from there.
    fn baseline_fit(data: &mut [f64]) -> (f64, f64) {
        let min = data.iter().copied().fold(f64::INFINITY, f64::min);
        let max = data.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let scale = max - min;
        if data.iter().all(|&x| x == min || x == max) {
            return (scale, 0.);
        }
        let center = min.midpoint(max);
        let n = data.len() as f64;
        for x in data.iter_mut() {
            *x = (*x - center) / scale;
        }
        let mean = data.iter().sum::<f64>() / n;
        let var = data.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / n;
        // For a symmetric pair at +/-d the fourth cumulant is -2*d^4.
        let fourth = data.iter().map(|x| (x - mean).powi(4)).sum::<f64>() / n;
        let excess = fourth / var.powi(2) - 3.;
        let resolved_flatness = excess < -(24. / n).sqrt();
        let seed = if resolved_flatness {
            let d = (-0.5 * excess).sqrt().sqrt() * var.sqrt();
            (mean - d, mean + d, (var - d * d).max(var * 1e-12))
        } else {
            // Unequal populations can have positive excess kurtosis. A hard
            // split seeds distinct means and a pooled within-cluster variance.
            let (mut lower, mut upper) = (Moments::default(), Moments::default());
            for &x in data.iter() {
                if x < mean {
                    lower.add(x, 1.);
                } else {
                    upper.add(x, 1.);
                }
            }
            (lower.mean, upper.mean, (lower.squares + upper.squares) / n)
        };
        refine(data, scale, var, resolved_flatness, seed)
    }

    #[test]
    fn four_way_fit_bits() {
        four_way(|case, baseline| {
            let mut data: Vec<f64> = match case {
                0 => vec![-0.; 65],
                1 => vec![0., -0., 0., -0.],
                2 => vec![0.13, -0.21, -0.21, 0.13],
                3 => vec![0.13, -0.21, -0.21, 0.13, 0.24],
                4 => vec![1., 1., 0., 1., -1.],
                5 => (0..99)
                    .map(|i| [0., 0., 0., 0., 0., -1., 1.][i % 7])
                    .collect(),
                _ => {
                    let scale = [1., 1e-290, 1e190, 0.037][case % 4];
                    let n = 127 + case * 13;
                    (0..n)
                        .map(|i| {
                            let center = if i.is_multiple_of(2 + case % 3 * 4) {
                                -0.137
                            } else {
                                0.082
                            };
                            let noise = ((i * 97 % 113) as f64 - 56.) * [0.0001, 0.003][case % 2];
                            (center + noise) * scale
                        })
                        .collect()
                }
            };
            let (dj, rj) = if baseline {
                baseline_fit(&mut data)
            } else {
                fit(&mut data)
            };
            // Include the in-place normalization and the unmodified two-point path.
            (
                [dj, rj].map(f64::to_bits),
                data.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            )
        });
    }

    #[test]
    fn kurtosis_within_gaussian_sampling_error_keeps_all_variance_in_rj() {
        // Excess kurtosis of 64/24 - 3 is inside +/-sqrt(24/64).
        let mut samples = [0.; 64];
        samples[..12].fill(-1.);
        samples[12..24].fill(1.);
        assert_eq!(fit(&mut samples), (0., (24_f64 / 64.).sqrt()));
    }

    #[test]
    fn heavy_tails_alone_do_not_justify_bimodal_centers() {
        let mut samples = [0.; 64];
        samples[..4].fill(-1.);
        samples[4..8].fill(1.);
        assert_eq!(fit(&mut samples), (0., (8_f64 / 64.).sqrt()));
    }

    #[test]
    fn unequal_narrow_clusters_converge_from_a_split_initialization() {
        let mut samples: Vec<_> = (0..100)
            .map(|i| f64::from(i % 10 == 0) + (if i % 4 < 2 { 0.001 } else { -0.001 }))
            .collect();
        let (dj, rj) = fit(&mut samples);
        assert!((dj - 1.).abs() < 1e-12);
        assert!((rj - 0.001).abs() < 1e-12);
    }

    #[test]
    fn near_gaussian_kurtosis_can_hide_two_unequally_populated_modes() {
        let mut samples: Vec<_> = (0..1000)
            .map(|i| (if i < 790 { -0.1 } else { 0.1 }) + if i % 2 == 0 { 0.0001 } else { -0.0001 })
            .collect();
        let (dj, rj) = fit(&mut samples);
        assert!((dj - 0.2).abs() < 1e-12);
        assert!((rj - 0.0001).abs() < 1e-12);
    }

    #[test]
    fn unequal_modes_inside_the_kurtosis_threshold_leave_an_open_eye() {
        // In ps, the 80:20 mix has excess kurtosis 0.248 < sqrt(24/100).
        let mut samples: Vec<_> = (0..100)
            .map(|i| (if i % 5 == 0 { 100. } else { -100. }) + if i % 2 == 0 { 5. } else { -5. })
            .collect();
        let (dj, rj) = fit(&mut samples);
        assert!((dj - 200.).abs() < 1e-12);
        assert!((rj - 5.).abs() < 1e-12);
        let (_, width) = opening(dj, rj, 1000., 1., 1e-12).unwrap();
        assert!((width - 730.63).abs() < 0.01);
        assert!(opening(0., 6425_f64.sqrt(), 1000., 1., 1e-12).is_err());
    }

    #[test]
    fn both_walls_contribute_near_the_floor() {
        // Independently evaluated with erfc at both walls and both modes.
        let (_, width) = opening(0.24, 0.18, 1., 0.5, 0.01).unwrap();
        assert!((width - 0.07976639074254543).abs() < 2e-14);
        assert!(opening(0.24, 0.18, 1., 0.5, 0.008).is_err());
        assert_eq!(opening(0.24, 0.18, 1., 0.5, 0.3).unwrap(), (0., 1.));
        assert_eq!(opening(0.25, 0., 1., 0.5, 1e-12).unwrap(), (0.25, 0.75));
    }
}
