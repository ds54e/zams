//! Fixed-budget defensive Gaussian mixtures for joint yield.
use super::audit::{Counter, Z95};
use super::{beta, dot, Moments, Proposal, Reason};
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
    mixture(proposal, config, margins).map(|(report, _)| report)
}

fn mixture<M: AsRef<[f64]>>(
    proposal: &Proposal,
    config: MixtureIsConfig<'_>,
    margins: impl Fn(&[f64]) -> M + Sync,
) -> Result<(MixtureIsReport, [f64; 2]), Reason> {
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
    let report = MixtureIsReport {
        p_union,
        beta_union: beta(p_union),
        ess,
        failure_ess,
        failures,
        ci_low: (p_union - (2. * a).sqrt() * p_union.sqrt()).max(0.),
        ci_high: (p_union + a + a.sqrt() * (a + 2. * p_union).sqrt()).min(1.),
    };
    // Moments stores each sum in units of its largest contribution.
    Ok((report, [ratios.sum.recip(), event.sum.recip()]))
}

/// Fixed budgets and voltages for a synthetic second-order 6T bitcell.
#[derive(Clone, Copy, Debug)]
pub struct SramHighSigmaAuditConfig {
    pub seed: u64,
    pub workers: usize,
    pub n_mc: usize,
    pub n_is: usize,
    /// Independent |Vth| mismatch in volts, pull-up, pull-down, access on L then R.
    pub sigma_vth: [f64; 6],
    /// Nominal read SNM, write and hold margins in volts.
    pub headroom: [f64; 3],
}

impl MixtureIsConfig<'static> {
    /// Configure an independent brute-force cross-check near four sigma.
    /// Call `MixtureIsConfig::sram_audit(seed, workers).run()` for the defaults.
    pub fn sram_audit(seed: u64, workers: usize) -> SramHighSigmaAuditConfig {
        SramHighSigmaAuditConfig {
            seed,
            workers,
            n_mc: 4_000_000,
            n_is: 4_000,
            sigma_vth: [0.015; 6],
            headroom: [0.100, 0.098, 0.065],
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SramHighSigmaAuditReport {
    pub n_mc: usize,
    pub n_is: usize,
    pub mc_failures: usize,
    /// Read, write and hold hits, including simultaneous violations.
    pub mc_spec_failures: [usize; 3],
    pub p_mc: f64,
    pub wilson95: [f64; 2],
    pub clopper_pearson95: [f64; 2],
    pub importance: MixtureIsReport,
    /// Both diagnostics list all ratios first, then failure contributions.
    pub ess_fraction: [f64; 2],
    pub max_weight_share: [f64; 2],
    /// Estimated number of nominal draws for the same variance of the mean.
    pub n_mc_equiv: f64,
    pub speedup: f64,
}

// Invert P(X <= k) for the two exact binomial limits. Horner's rule on
// successive mass ratios in log space avoids underflow of (1-p)^n.
fn clopper_pearson95(n: usize, hits: usize) -> [f64; 2] {
    let solve = |k: usize, target: f64| {
        let (mut lo, mut hi) = (0_f64, 1_f64);
        for _ in 0..64 {
            let p = (lo + hi) / 2.;
            let odds = p / (1. - p);
            let mut log_sum = 0.;
            for i in (1..=k).rev() {
                let t = log_sum + (odds * (n - i + 1) as f64 / i as f64).ln();
                log_sum = t.max(0.) + (-t.abs()).exp().ln_1p();
            }
            if log_sum + n as f64 * (-p).ln_1p() > target.ln() {
                lo = p;
            } else {
                hi = p;
            }
        }
        (lo + hi) / 2.
    };
    let lower = hits.checked_sub(1).map_or(0., |k| solve(k, 0.975));
    [lower, if hits == n { 1. } else { solve(hits, 0.025) }]
}

impl SramHighSigmaAuditConfig {
    fn cell(self) -> (Proposal, impl Fn(&[f64]) -> [f64; 3]) {
        // A higher |Vth| weakens the device. Read pits the pull-down against
        // access, write pits access against the pull-up. Both see the opposite
        // inverter's trip shift. Hold sees only the differential trip shift.
        let losses = [
            [0., 1., -1., 0.5, -0.5, 0.],
            [-1., 0., 1., 0.5, -0.5, 0.],
            [-0.5, 0.5, 0., 0.5, -0.5, 0.],
        ];
        let slopes: [[[f64; 6]; 2]; 3] = losses.map(|left| {
            let mut right = left;
            right.rotate_left(3);
            [left, right].map(|a| std::array::from_fn(|i| a[i] * self.sigma_vth[i]))
        });
        let mut proposal = Proposal::new(self.seed, 6);
        for (pair, h) in slopes.iter().zip(self.headroom) {
            for a in pair {
                // The nonnegative curvature below makes every failure satisfy
                // a.z > h, hence mu.z > |mu|² for mu = h a / |a|².
                let scale = h / dot(a, a);
                proposal.centers.push(a.map(|x| scale * x).to_vec());
            }
        }
        let margins = move |z: &[f64]| {
            let ([l, r], []) = z.as_chunks::<3>() else {
                return [f64::NAN; 3];
            };
            std::array::from_fn(|k| {
                let [x, y] = slopes[k].map(|a| {
                    let (u, v) = (dot(&a[..3], l), dot(&a[3..], r));
                    // Cross-coupled second-order correction (u-v)² / 1 V.
                    self.headroom[k] - (u + v) + (u - v).powi(2)
                });
                if x.is_finite() && y.is_finite() {
                    x.min(y)
                } else {
                    f64::NAN
                }
            })
        };
        (proposal, margins)
    }

    /// Require both Kish fractions >= 5%, both peak shares <= 1%, overlapping
    /// 95% intervals and >= 50x variance reduction per evaluation.
    pub fn run(self) -> Result<SramHighSigmaAuditReport, Reason> {
        let mut volts = self.sigma_vth.iter().chain(&self.headroom);
        if self.n_mc <= self.n_is || !volts.all(|&v| v > 0. && v.is_finite()) {
            return Err(UnsupportedDistribution);
        }
        let (proposal, margins) = self.cell();
        let config = MixtureIsConfig {
            samples: self.n_is,
            workers: self.workers,
            min_ess: (0.05 * self.n_is as f64).max(50.),
            weights: &[2., 3., 3., 3., 3., 3., 3.],
            scales: &[1.; 6],
            half_space_cover: true,
        };
        let (is, shares) = mixture(&proposal, config, &margins)?;
        if !shares.iter().all(|&s| s > 0. && s <= 0.01) {
            return Err(LowEss);
        }
        // Separate from the mixture and subset levels. Only integer counts
        // cross batch boundaries, independently of worker scheduling.
        const SRAM_MC: u64 = u64::from_be_bytes(*b"SRAM6TMC");
        const BLOCK: usize = 1024;
        let blocks = BranchPool::map_sweep(
            self.n_mc.div_ceil(BLOCK),
            self.workers,
            || Ok(()),
            |_, b| {
                let start = b * BLOCK;
                let mut hits = [0; 4];
                for i in start..start.saturating_add(BLOCK).min(self.n_mc) {
                    let g = margins(&Counter::new(self.seed, SRAM_MC, i).gaussian(6));
                    if !g.iter().all(|v| v.is_finite()) {
                        return Err(crate::error("nonfinite SRAM margin"));
                    }
                    if g.iter().any(|&v| v < 0.) {
                        hits[3] += 1;
                        for (count, v) in hits.iter_mut().zip(g) {
                            *count += usize::from(v < 0.);
                        }
                    }
                }
                Ok(hits)
            },
        )
        .map_err(|_| SolverFailures)?;
        let [read, write, hold, hits] =
            std::array::from_fn(|i| blocks.iter().map(|b| b[i]).sum::<usize>());
        let (n_mc, n_is) = (self.n_mc as f64, self.n_is as f64);
        if hits == 0 || hits == self.n_mc {
            return Err(LowEss);
        }
        let p_mc = hits as f64 / n_mc;
        let z2 = Z95 * Z95;
        let mid = hits as f64 + z2 / 2.;
        let radius = Z95 * (hits as f64 * (1. - p_mc) + z2 / 4.).sqrt();
        let wilson95 = [mid - radius, mid + radius].map(|v| v / (n_mc + z2));
        if !(is.ci_low > 0. && is.ci_low <= wilson95[1] && wilson95[0] <= is.ci_high) {
            return Err(Reason::WideCi);
        }
        // For X = w I(fail), sum X² = (sum X)² / failure_ess.
        let var_mean = is.p_union.powi(2) * (n_is / is.failure_ess - 1.) / (n_is - 1.);
        let n_mc_equiv = p_mc * (1. - p_mc) / var_mean;
        let speedup = n_mc_equiv / n_is;
        if !(speedup >= 50. && n_mc_equiv.is_finite()) {
            return Err(Reason::WideCi);
        }
        Ok(SramHighSigmaAuditReport {
            n_mc: self.n_mc,
            n_is: self.n_is,
            mc_failures: hits,
            mc_spec_failures: [read, write, hold],
            p_mc,
            wilson95,
            clopper_pearson95: clopper_pearson95(self.n_mc, hits),
            importance: is,
            ess_fraction: [is.ess / n_is, is.failure_ess / n_is],
            max_weight_share: shares,
            n_mc_equiv,
            speedup,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sram_four_sigma_calibration_replays_every_bit() -> Result<(), Reason> {
        let run = |workers| MixtureIsConfig::sram_audit(440, workers).run();
        let r = run(1)?;
        eprintln!("{r:?}");
        let is = r.importance;
        assert!(r.n_mc >= 200_000 && r.n_is <= 4_000);
        assert!(r.mc_spec_failures.iter().all(|&hits| hits > 0));
        assert!(r.mc_failures < r.mc_spec_failures.iter().sum::<usize>());
        for sigma in [beta(r.p_mc), is.beta_union] {
            assert!((3.8..=4.).contains(&sigma));
        }
        assert!(is.ci_low <= r.wilson95[1] && r.wilson95[0] <= is.ci_high);
        assert!(is.ci_low <= r.clopper_pearson95[1] && r.clopper_pearson95[0] <= is.ci_high);
        assert!(r.ess_fraction.iter().all(|&e| e >= 0.05));
        assert!(r.max_weight_share.iter().all(|&s| s <= 0.01));
        assert!(r.speedup >= 50. && r.speedup == r.n_mc_equiv / r.n_is as f64);
        let bits = |r: SramHighSigmaAuditReport| {
            let m = r.importance;
            (
                [r.p_mc, r.n_mc_equiv, r.speedup].map(f64::to_bits),
                r.wilson95.map(f64::to_bits),
                r.clopper_pearson95.map(f64::to_bits),
                r.ess_fraction.map(f64::to_bits),
                r.max_weight_share.map(f64::to_bits),
                [m.p_union, m.beta_union, m.ci_low, m.ci_high].map(f64::to_bits),
                [m.ess, m.failure_ess].map(f64::to_bits),
            )
        };
        for workers in [4, 8] {
            let other = run(workers)?;
            assert_eq!(other, r);
            assert_eq!(bits(other), bits(r));
        }
        Ok(())
    }

    #[test]
    fn sram_opposed_cones_and_missing_write_mode() {
        let mut c = MixtureIsConfig::sram_audit(440, 4);
        let (_, g) = c.cell();
        let failed = |z: [f64; 6]| g(&z).map(|v| v < 0.);
        for side in [2, 5] {
            let mut z = [0.; 6];
            z[side] = -7.; // linear read margin fails, curved one passes
            assert_eq!(failed(z), [false; 3]);
            z[side] = -8.;
            assert_eq!(failed(z), [true, false, false]);
            z[side] = 8.;
            assert_eq!(failed(z), [false, true, false]);
        }
        assert_eq!(failed([-2.5, 2.5, 0., 2.5, -2.5, 0.]), [false, false, true]);
        assert_eq!(failed([-4., 4., 0., 4., -4., 0.]), [true; 3]);

        // Make left access dominant. The nominal component exposes the
        // unmodeled positive tail even with a well-populated read cone.
        c.sigma_vth[2] = 0.05;
        let (mut p, g) = c.cell();
        p.centers.remove(2); // omit only the left write mode
        let q = MixtureIsConfig {
            samples: 4000,
            workers: 4,
            min_ess: 50.,
            weights: &[1.; 6],
            scales: &[1.; 5],
            half_space_cover: true,
        };
        assert_eq!(
            estimate_multi_spec_union_failure(&p, q, g),
            Err(UnmodeledRegion)
        );
    }

    #[test]
    fn sram_rejects_bad_inputs_and_insufficient_support() {
        let mut c = MixtureIsConfig::sram_audit(440, 1);
        for v in [0., -0.01, f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for i in 0..6 {
                let mut bad = c;
                bad.sigma_vth[i] = v;
                assert_eq!(bad.run(), Err(UnsupportedDistribution));
            }
            let mut bad = c;
            bad.headroom[2] = v;
            assert_eq!(bad.run(), Err(UnsupportedDistribution));
        }
        c.n_is = 32;
        assert_eq!(c.run(), Err(LowEss));
        c.n_is = 1_000; // sufficient Kish sizes but a failure owns over 1%
        assert_eq!(c.run(), Err(LowEss));
        c.n_is = 4_000;
        c.n_mc = 200_000;
        c.sigma_vth = [0.03; 6]; // common failures erase the 50x gain
        assert_eq!(c.run(), Err(Reason::WideCi));
    }

    #[test]
    fn clopper_pearson_inverts_both_tails() {
        let [lo, hi] = clopper_pearson95(2, 1);
        assert!((hi - 0.975_f64.sqrt()).abs() < 1e-14 && (lo + hi - 1.).abs() < 1e-14);
    }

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
