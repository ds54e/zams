//! Fixed-budget defensive Gaussian mixtures for joint yield.
use super::{audit::Counter, beta, dot, Moments, Proposal, Reason};
use crate::BranchPool;
use Reason::{LowEss, SolverFailures, UnmodeledRegion, UnsupportedDistribution};

#[derive(Clone, Copy, Debug)]
pub struct MixtureIsConfig<'a> {
    pub samples: usize,
    pub workers: usize,
    /// Both Kish sizes must reach this positive threshold.
    pub min_ess: f64,
    /// Positive relative masses, nominal first, then in proposal center order.
    pub weights: &'a [f64],
    /// One isotropic standard deviation per shifted center.
    pub scales: &'a [f64],
    /// Enable a tighter CI only with a prior guarantee that every failure
    /// satisfies mu.z >= |mu|² for some center. A pilot alone cannot prove it.
    pub half_space_cover: bool,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct MixtureIsReport {
    pub p_union: f64,
    pub beta_union: f64,
    /// Kish size of all p/q ratios.
    pub ess: f64,
    /// Kish size of (p/q) times the union indicator.
    pub failure_ess: f64,
    pub failures: usize,
    pub ci_low: f64,
    pub ci_high: f64,
}

struct Component<'a> {
    mu: &'a [f64],
    scale: f64,
    start: f64,
    log_factor: f64,
}

fn prepare<'a>(
    proposal: &'a Proposal,
    c: MixtureIsConfig<'_>,
) -> Result<(Vec<Component<'a>>, f64, f64), Reason> {
    if let Some(reason) = proposal.veto {
        return Err(reason);
    }
    let centers = &proposal.centers;
    let total = c.weights.iter().sum::<f64>();
    if centers.is_empty()
        || c.samples < 2
        || c.workers == 0
        || !(c.min_ess > 0. && c.min_ess.is_finite())
        || c.scales.len() != centers.len()
        || c.weights.len() != centers.len() + 1
        || c.weights.iter().any(|&w| w <= 0.)
        || !total.is_finite()
    {
        return Err(UnsupportedDistribution);
    }
    // Use the exact same masses for Counter's 52-bit grid and the density.
    let grid = (1_u64 << 52) as f64;
    let cutoff = |sum: f64| (sum / total * grid).round() / grid;
    let mut sum = c.weights[0];
    let nominal = cutoff(sum);
    if nominal == 0. {
        return Err(UnsupportedDistribution);
    }
    let log_nominal = nominal.ln();
    let mut modes = Vec::with_capacity(centers.len());
    let mut log_bound = f64::NEG_INFINITY;
    for (k, mu) in centers.iter().enumerate() {
        let scale = c.scales[k];
        let start = cutoff(sum);
        sum += c.weights[k + 1];
        let mass = cutoff(sum) - start;
        let norm2 = dot(mu, mu);
        if mu.len() != proposal.dimension
            || !norm2.is_normal()
            || centers[..k].contains(mu)
            || mass <= 0.
            || scale <= 0.
            || !(scale * scale).is_normal()
            || mu.iter().any(|&x| x + scale == x)
        {
            return Err(UnsupportedDistribution);
        }
        let log_factor = mass.ln() - mu.len() as f64 * scale.ln();
        // On the covering half-space, |z|² - |z-mu|²/s² >= |mu|² for s >= 1.
        let limit = if c.half_space_cover && scale >= 1. {
            -log_factor - 0.5 * norm2
        } else {
            -log_nominal
        };
        log_bound = log_bound.max(limit);
        modes.push(Component {
            mu,
            scale,
            start,
            log_factor,
        });
    }
    if log_bound < f64::MIN_POSITIVE.ln() {
        return Err(UnsupportedDistribution);
    }
    Ok((modes, log_nominal, log_bound.min(-log_nominal).exp()))
}

/// Estimate P(any g_m(z) < 0) under independent standard normal coordinates.
/// Supply a deterministic, nonempty, fixed-length margin vector per draw.
/// The two-sided 95% Chernoff interval assumes a fixed budget and iid draws.
/// Invalid margins, vetoes and insufficient support withhold the entire report.
pub fn estimate_multi_spec_union_failure<M: AsRef<[f64]>>(
    proposal: &Proposal,
    config: MixtureIsConfig<'_>,
    margins: impl Fn(&[f64]) -> M + Sync,
) -> Result<MixtureIsReport, Reason> {
    let (modes, log_nominal, bound) = prepare(proposal, config)?;
    let draw = |i| {
        let rng = Counter::new(proposal.seed, 0, i);
        let mut z = rng.gaussian(proposal.dimension);
        let u = rng.uniform(z.len());
        if let Some(m) = modes.iter().rev().find(|m| u >= m.start) {
            for (x, mu) in z.iter_mut().zip(m.mu) {
                *x = m.scale * *x + mu;
            }
        }
        let mut log_ratio = log_nominal;
        let norm2 = dot(&z, &z);
        for m in &modes {
            let distance = z
                .iter()
                .zip(m.mu)
                .map(|(x, mu)| ((x - mu) / m.scale).powi(2))
                .sum::<f64>();
            let term = m.log_factor + 0.5 * (norm2 - distance);
            log_ratio = log_ratio.max(term) + (-(term - log_ratio).abs()).exp().ln_1p();
        }
        if !log_ratio.is_finite() || log_ratio > -f64::MIN_POSITIVE.ln() {
            return Err(UnsupportedDistribution);
        }
        let w = (-log_ratio).exp();
        let values = margins(&z);
        let g = values.as_ref();
        if g.is_empty() || g.iter().any(|x| !x.is_finite()) {
            return Err(SolverFailures);
        }
        let failed = g.iter().any(|&x| x < 0.);
        if failed
            && config.half_space_cover
            && !modes.iter().any(|m| dot(m.mu, &z) >= dot(m.mu, m.mu))
        {
            return Err(UnmodeledRegion);
        }
        Ok((w, failed, g.len()))
    };
    let draws = BranchPool::map_sweep(
        config.samples,
        config.workers,
        || Ok(()),
        |_, i| Ok(draw(i)),
    )
    .map_err(|_| SolverFailures)?;
    let (mut ratios, mut event) = (Moments::default(), Moments::default());
    let (mut failures, mut specs) = (0, None);
    for draw in draws {
        let (w, failed, count) = draw?;
        if specs.replace(count).is_some_and(|n| n != count) {
            return Err(SolverFailures);
        }
        ratios.record(w, Some(true));
        event.record(w, Some(failed));
        failures += usize::from(failed);
    }
    let (ess, failure_ess) = (ratios.kish(), event.kish());
    if failures == 0 || !(ess >= config.min_ess && failure_ess >= config.min_ess) {
        return Err(LowEss);
    }
    let n = config.samples as f64;
    let p_union = event.scale * (event.sum / n);
    if !(p_union > 0. && p_union <= 1.) {
        return Err(UnsupportedDistribution);
    }
    // For X in [0,B], log E exp(tX) <= E[X]/B * (exp(tB)-1).
    // The resulting tail exponent for sample mean y and true mean p is
    // n/B * (y ln(y/p)-y+p) >= n/B * (y-p)²/(2 max(y,p)).
    // Invert with 0.025 per tail, using the prior bound, never a sample max.
    let a = bound * 40_f64.ln() / n;
    Ok(MixtureIsReport {
        p_union,
        beta_union: beta(p_union),
        ess,
        failure_ess,
        failures,
        ci_low: (p_union - (2. * a).sqrt() * p_union.sqrt()).max(0.),
        ci_high: (p_union + a + a.sqrt() * (a + 2. * p_union).sqrt()).min(1.),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn config(k: usize) -> MixtureIsConfig<'static> {
        MixtureIsConfig {
            samples: 131_072,
            workers: 4,
            min_ess: 5_000.,
            weights: &[1., 3., 4., 2.][..=k],
            scales: &[1., 1.1, 1.05][..k],
            half_space_cover: true,
        }
    }

    #[test]
    fn orthogonal_and_overlapping_half_spaces() {
        for k in [2, 3] {
            let c = config(k);
            let mut p = Proposal::new(430, 3);
            // Adjacent normals at angle theta add 2 Owen's T(h, tan(theta/2))
            // each. Intersection of the outer two implies the middle failure.
            let (x, y) = (99. / 101., 20. / 101.);
            let correlated = [[1., 0., 0.], [x, y, 0.], [x, -y, 0.]];
            let orthogonal = [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
            let tail = 3.3976731247300604e-6_f64;
            let independent = -(k as f64 * (-tail).ln_1p()).exp_m1();
            let overlap = 1.898956246588772e-8 + (k - 1) as f64 * 2. * 4.076369006981678e-9;
            for (axes, h, exact) in [(orthogonal, 4.5, independent), (correlated, 5.5, overlap)] {
                let axes = &axes[..k];
                p.centers = axes.iter().map(|a| a.map(|v| h * v).to_vec()).collect();
                let r = estimate_multi_spec_union_failure(&p, c, |z| {
                    axes.iter().map(|a| h - dot(z, a)).collect::<Vec<_>>()
                })
                .unwrap();
                eprintln!("k={k} h={h} exact={exact:e} {r:?}");
                assert!(r.ess > c.min_ess && r.failure_ess > c.min_ess);
                assert!(r.ci_low > 0. && (r.ci_low..=r.ci_high).contains(&exact));
                assert!((r.p_union / exact - 1.).abs() < 0.03);
                assert!((r.beta_union - beta(exact)).abs() < 0.01);
            }
        }
    }

    #[test]
    fn six_sigma_replays_every_bit() {
        for seed in [0, 430, u64::MAX] {
            // Even the peak normalized Gaussian density underflows in 1024D.
            let mut p = Proposal::new(seed, 1024);
            p.centers = vec![vec![0.; 1024]; 2];
            p.centers[0][0] = 6.;
            p.centers[1][0] = -6.;
            let run = |workers| {
                let mut c = config(2);
                c.samples = 2048;
                c.workers = workers;
                c.min_ess = 50.;
                c.scales = &[1., 1.];
                let r =
                    estimate_multi_spec_union_failure(&p, c, |z| [6. - z[0], 6. + z[0]]).unwrap();
                let exact = 1.973175290075396e-9;
                assert!((r.ci_low..=r.ci_high).contains(&exact));
                assert!((r.p_union / exact - 1.).abs() < 0.25);
                let bits = [
                    r.p_union,
                    r.beta_union,
                    r.ess,
                    r.failure_ess,
                    r.ci_low,
                    r.ci_high,
                ]
                .map(f64::to_bits);
                (bits, r.failures)
            };
            let reference = run(1);
            assert_eq!(reference, run(4));
            assert_eq!(reference, run(8));
        }
    }

    #[test]
    fn rejects_invalid_and_degenerate_mixtures() {
        let mut p = Proposal::new(17, 1);
        let mut c = config(1);
        c.samples = 1024;
        c.min_ess = 50.;
        let run = |p: &Proposal, c: MixtureIsConfig| {
            estimate_multi_spec_union_failure(p, c, |z| [5. - z[0]])
        };
        let bad = Err(UnsupportedDistribution);
        for mu in [
            vec![],
            vec![0.],
            vec![1., 2.],
            vec![f64::NAN],
            vec![f64::INFINITY],
            vec![60.],
        ] {
            p.centers = vec![mu];
            assert_eq!(run(&p, c), bad);
        }
        p.centers = vec![vec![5.]; 2];
        assert_eq!(run(&p, config(2)), bad);
        p.centers.pop();
        for v in [0., -1., f64::NAN, f64::INFINITY, f64::MIN_POSITIVE] {
            for weights in &[[1., v], [v, 1.]] {
                assert_eq!(run(&p, MixtureIsConfig { weights, ..c }), bad);
            }
            assert_eq!(run(&p, MixtureIsConfig { scales: &[v], ..c }), bad);
        }
        assert_eq!(run(&p, MixtureIsConfig { workers: 0, ..c }), bad);
        assert_eq!(run(&p, MixtureIsConfig { samples: 0, ..c }), bad);
        assert_eq!(run(&p, MixtureIsConfig { weights: &[], ..c }), bad);
        assert_eq!(run(&p, MixtureIsConfig { scales: &[], ..c }), bad);
        c.min_ess = f64::NAN;
        assert_eq!(run(&p, c), bad);
        p.centers.clear();
        assert_eq!(run(&p, config(0)), bad);
    }

    #[test]
    fn no_partial_reports_or_double_counting() {
        let mut p = Proposal::new(17, 1);
        p.centers.push(vec![5.]);
        let mut c = config(1);
        c.samples = 2048;
        c.min_ess = 50.;
        let constant = |g: &[f64]| estimate_multi_spec_union_failure(&p, c, |_| g);
        assert_eq!(constant(&[]), Err(SolverFailures));
        assert_eq!(constant(&[-1., f64::NAN]), Err(SolverFailures));
        assert_eq!(constant(&[-1.]), Err(UnmodeledRegion));
        assert_eq!(constant(&[0., 1.]), Err(LowEss));
        let rare = |c| estimate_multi_spec_union_failure(&p, c, |z| [7. - z[0]]);
        assert_eq!(rare(c), Err(LowEss));
        c.min_ess = 1.;
        let r = rare(c).unwrap();
        assert!(r.ess > 50. && r.failure_ess < 50. && r.failures > 1);
        let shifted = |c| estimate_multi_spec_union_failure(&p, c, |z| [5. - z[0]]);
        c.weights = &[1., 999.];
        let r = shifted(c).unwrap();
        assert!(r.ess < 50. && r.failure_ess > 50.);
        c.min_ess = 50.;
        assert_eq!(shifted(c), Err(LowEss));
        c.weights = &[1., 3.];
        c.half_space_cover = false;
        let both = estimate_multi_spec_union_failure(&p, c, |z| [5. - z[0]; 2]);
        assert_eq!(both.unwrap(), shifted(c).unwrap());
    }
}
