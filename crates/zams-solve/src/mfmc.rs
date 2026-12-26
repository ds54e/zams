//! Multi-fidelity Monte Carlo for continuous circuit measurements.
//!
//! The pilot alone selects the models, nested sample sizes and signed weights
//! (Peherstorfer, Willcox & Gunzburger, SIAM J. Sci. Comput. 38, 2016,
//! [Theorem 3.4](https://doi.org/10.1137/15M1046472)). Conditional on that
//! pilot, both means in every control difference have the same expectation.
//! Hence even a biased approximation contributes zero in expectation, and
//! averaging over pilots still gives the oracle mean.
//!
//! The search checks only index-ordered tier subsets with strictly decreasing
//! mean costs, a conservative restriction of Theorem 3.4.
use crate::{batched_mc::perturbations, error, BranchPool, Result};

#[derive(Clone, Copy, Debug)]
pub struct MfmcConfig {
    pub seed: u64,
    /// Paired draws at every tier, used exclusively for planning.
    pub n_pilot: usize,
    /// Total work including the pilot, in the units of [Evaluation::cost].
    /// Counts are fixed from pilot averages. Realized work may vary.
    pub budget: f64,
    /// Minimum absolute correlation of the first retained control.
    pub rho_min: f64,
    pub workers: usize,
}

/// One converged scalar measurement and its positive, deterministic work count.
#[derive(Clone, Copy, Debug)]
pub struct Evaluation {
    pub value: f64,
    pub cost: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MfmcMode {
    MultiFidelity,
    FallbackPlainMc,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum FallbackReason {
    NoControl,
    ConstantOracle,
    ConstantControls,
    LowCorrelation { best_abs_rho: f64, rho_min: f64 },
    NoFeasibleHierarchy,
    InsufficientBudget,
    InsufficientGain { expected_speedup: f64 },
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PilotStats {
    pub variance: f64,
    /// Signed correlation with tier zero. Zero for a constant control.
    pub rho: f64,
    pub mean_cost: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Allocation {
    pub tier: usize,
    /// Number of estimation draws, starting at ID `n_pilot`.
    pub samples: usize,
    /// One for the oracle, signed pilot regression coefficient otherwise.
    pub alpha: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MfmcReport {
    pub mode: MfmcMode,
    pub fallback_reason: Option<FallbackReason>,
    /// In original tier order, including any discarded models.
    pub pilot: Vec<PilotStats>,
    /// Retained tiers only, starting with the oracle.
    pub allocation: Vec<Allocation>,
    pub mean: f64,
    /// Unbiased variance estimate of the reported mean, conditional on the pilot.
    pub variance: f64,
    pub standard_error: f64,
    /// Two-sided 95% Student-t interval with `m0 - 1` degrees of freedom
    /// from the shared oracle prefix. Coverage is approximate in general.
    pub ci95: [f64; 2],
    pub pilot_cost: f64,
    pub total_cost: f64,
    /// Estimated cost of plain MC at the same variance divided by total
    /// measured work. Undefined for zero estimated variance.
    pub speedup: Option<f64>,
}

impl MfmcConfig {
    pub fn new(n_pilot: usize, budget: f64) -> Self {
        Self {
            seed: 0,
            n_pilot,
            budget,
            rho_min: 0.90,
            workers: 1,
        }
    }

    /// Estimate a scalar such as delay, gain, offset or static noise margin.
    /// Tier zero is the oracle. Supply cheaper models in decreasing fidelity
    /// order. The callback receives (tier, absolute sample ID, Gaussian
    /// perturbations with the given standard deviations). For each tier it
    /// must implement the same model on all IID draws, including the pilot.
    /// Return deterministic work (e.g. the sum of [crate::Circuit::sparse_calls])
    /// and propagate any solve error or unresolved measurement.
    /// A failure aborts the run. Unbiasedness assumes no reseeding on
    /// failure. Retrying until success is rejection sampling and can bias
    /// the result when failures depend on the draw.
    ///
    /// The pilot and the remaining budget must each cover at least two
    /// oracle draws. A plain MC fallback uses the remaining budget. Neither
    /// branch adjusts counts in response to estimation outcomes or costs.
    pub fn estimate(
        &self,
        tiers: usize,
        sigma: &[f64],
        evaluate: impl Fn(usize, u64, &[f64]) -> Result<Evaluation> + Sync,
    ) -> Result<MfmcReport> {
        if tiers == 0
            || self.workers == 0
            || self.n_pilot < 2
            || !(self.budget.is_finite() && self.budget > 0.)
            || !(0. ..=1.).contains(&self.rho_min)
        {
            return Err(error("invalid MFMC configuration"));
        }
        let draw = |tier, start: usize, count| {
            start
                .checked_add(count)
                .ok_or_else(|| error("MFMC sample ID overflow"))?;
            // map_sweep returns rows in index order irrespective of scheduling.
            BranchPool::map_sweep(
                count,
                self.workers,
                || Ok(()),
                |_, offset| {
                    let id = (start + offset) as u64;
                    let x = perturbations(self.seed, id, sigma)?;
                    let sample = evaluate(tier, id, &x)
                        .map_err(|e| error(format!("MFMC tier {tier} sample {id}: {e}")))?;
                    if !sample.value.is_finite() || !sample.cost.is_finite() || sample.cost <= 0. {
                        return Err(error(format!("invalid MFMC tier {tier} sample {id}")));
                    }
                    Ok(sample)
                },
            )
        };

        // Only pilot statistics cross this boundary. In particular, even a
        // fallback must start afresh after inspecting pilot correlations.
        let (pilot, pilot_cost) = pilot_stats(tiers, |tier| draw(tier, 0, self.n_pilot))?;
        let remaining = self.budget - pilot_cost;
        if remaining < 2. * pilot[0].mean_cost {
            return Err(error("MFMC needs two fresh oracle draws after the pilot"));
        }
        let (allocation, fallback_reason) =
            match allocate(&pilot, self.rho_min, remaining, self.budget) {
                Ok(plan) => (plan, None),
                Err(reason) => (
                    vec![Allocation {
                        tier: 0,
                        samples: (remaining / pilot[0].mean_cost).floor() as usize,
                        alpha: 1.,
                    }],
                    Some(reason),
                ),
            };
        if allocation.iter().any(|a| !a.alpha.is_finite()) {
            return Err(error("non-finite MFMC control weight"));
        }
        let estimate = estimate_fixed(&allocation, |a| draw(a.tier, self.n_pilot, a.samples))?;
        let total_cost = pilot_cost + estimate.cost;
        let variance = estimate.variance;
        let standard_error = variance.sqrt();
        let mean = estimate.mean;
        let radius = student_t_975(allocation[0].samples - 1) * standard_error;
        let ci95 = [mean - radius, mean + radius];
        let speedup = (variance > 0.).then(|| {
            (estimate.oracle_variance / variance) * (estimate.oracle_mean_cost / total_cost)
        });
        if !total_cost.is_finite()
            || ci95.iter().any(|x| !x.is_finite())
            || speedup.is_some_and(|s| !s.is_finite())
        {
            return Err(error("non-finite MFMC statistics"));
        }
        Ok(MfmcReport {
            mode: if fallback_reason.is_some() {
                MfmcMode::FallbackPlainMc
            } else {
                MfmcMode::MultiFidelity
            },
            fallback_reason,
            pilot,
            allocation,
            mean,
            variance,
            standard_error,
            ci95,
            pilot_cost,
            total_cost,
            speedup,
        })
    }
}

fn student_t_975(df: usize) -> f64 {
    // Positive roots of P(-t <= T_df <= t) = 0.95, starting at df = 1.
    #[rustfmt::skip]
    const T: [f64; 60] = [
        12.706204736432095, 4.302652729911275,  3.1824463052837095, 2.7764451051977943,
        2.5705818356363155, 2.44691185114497,   2.3646242515927853, 2.3060041352041667,
        2.2621571627982053, 2.228138851986275,  2.2009851600916397, 2.178812829667229,
        2.1603686564627926, 2.144786687917804,  2.1314495455597755, 2.1199052992212546,
        2.109815577833317,  2.1009220402410387, 2.0930240544083096, 2.085963447265865,
        2.0796138447276804, 2.0738730679040263, 2.0686576104190486, 2.063898561628026,
        2.0595385527532977, 2.055529438642873,  2.0518305164802855, 2.048407141795245,
        2.0452296421327043, 2.042272456301238,  2.0395134463964086, 2.036933343460102,
        2.034515297449339,  2.032244509317719,  2.0301079282503434, 2.028094000980451,
        2.0261924630291097, 2.02439416391197,   2.0226909200367613, 2.0210753903062733,
        2.0195409704413763, 2.018081702818445,  2.0166921992278244, 2.015367574443764,
        2.0141033888808466, 2.012895598919429,  2.011740513729766,  2.0106347576242323,
        2.0095752371292397, 2.008559112100761,  2.007583770315836,  2.0066468050616884,
        2.005745995317869,  2.004879288188057,  2.004044783289146,  2.0032407188478722,
        2.0024654592910074, 2.001717484145236,  2.000995378088268,  2.0002978220142604,
    ];
    if df <= T.len() {
        return T[df - 1];
    }

    // Cornish-Fisher expansion through 1/df^4 at the 0.975 normal quantile.
    let z = 1.959_963_984_540_054;
    let x = z * z;
    let a = (x + 1.) / 4.;
    let b = ((5. * x + 16.) * x + 3.) / 96.;
    let c = (((3. * x + 19.) * x + 17.) * x - 15.) / 384.;
    let d = ((((79. * x + 776.) * x + 1482.) * x - 1920.) * x - 945.) / 92160.;
    let u = 1. / df as f64;
    z * (1. + u * (a + u * (b + u * (c + u * d))))
}

fn cost(rows: &[Evaluation]) -> f64 {
    rows.iter().map(|r| r.cost).sum()
}

// Shift by the first value before summing. The shift cancels between
// nested means, even when the cheap model has a large additive offset.
fn shifted_mean(rows: &[Evaluation]) -> f64 {
    rows.iter().map(|r| r.value - rows[0].value).sum::<f64>() / rows.len() as f64
}

fn centered(rows: &[Evaluation]) -> impl Iterator<Item = f64> + '_ {
    let m = shifted_mean(rows);
    rows.iter().map(move |r| (r.value - rows[0].value) - m)
}

fn sample_variance(rows: &[Evaluation]) -> f64 {
    centered(rows).map(|d| d * d).sum::<f64>() / (rows.len() - 1) as f64
}

fn pilot_stats(
    tiers: usize,
    draw: impl Fn(usize) -> Result<Vec<Evaluation>>,
) -> Result<(Vec<PilotStats>, f64)> {
    let high = draw(0)?;
    let n = high.len() as f64;
    let v0 = sample_variance(&high);
    let mut total = cost(&high);
    let mut pilot = vec![PilotStats {
        variance: v0,
        rho: 1.,
        mean_cost: total / n,
    }];
    for tier in 1..tiers {
        let low = draw(tier)?;
        let variance = sample_variance(&low);
        let work = cost(&low);
        total += work;
        let rho = if v0 == 0. || variance == 0. {
            0.
        } else {
            let covariance = centered(&high)
                .zip(centered(&low))
                .map(|(x, y)| x * y)
                .sum::<f64>()
                / (n - 1.);
            covariance / v0.sqrt() / variance.sqrt()
        };
        if !variance.is_finite() || !rho.is_finite() {
            return Err(error("non-finite MFMC pilot moments"));
        }
        pilot.push(PilotStats {
            variance,
            rho: rho.clamp(-1., 1.),
            mean_cost: work / n,
        });
    }
    if !v0.is_finite() || !total.is_finite() {
        return Err(error("non-finite MFMC pilot statistics"));
    }
    Ok((pilot, total))
}

// A chain's continuous PWG variance is proportional to the square of
// sum sqrt(w_i * (rho_i^2 - rho_next^2)). For each pair (previous, current)
// cache the cheapest feasible continuation. This searches ordered subsets
// without enumerating all 2^(K-1) possibilities.
#[derive(Clone, Copy)]
struct Suffix {
    score: f64,
    next: usize,
}

#[clippy::msrv = "1.81.0"]
fn feasible_suffixes(pilot: &[PilotStats], q: &[f64], rho_min: f64) -> Vec<Vec<Option<Suffix>>> {
    let n = pilot.len();
    let mut suffix = vec![vec![None::<Suffix>; n]; n];
    for i in (0..n - 1).rev() {
        for j in i + 1..n {
            let ordered = if i == 0 {
                pilot[j].rho.abs() >= rho_min
            } else {
                q[j] < q[i]
            };
            if !ordered || q[j] == 0. || pilot[j].mean_cost >= pilot[i].mean_cost {
                continue;
            }
            let mut best = None::<Suffix>;
            for k in j + 1..=n {
                let tail = if k == n {
                    0.
                } else if let Some(path) = suffix[j][k] {
                    path.score
                } else {
                    continue;
                };
                let gap = q[j] - q[k];
                if pilot[i].mean_cost / pilot[j].mean_cost <= (q[i] - q[j]) / gap {
                    continue;
                }
                let score = (pilot[j].mean_cost * gap).sqrt() + tail;
                if best.map_or(true, |b| score < b.score) {
                    best = Some(Suffix { score, next: k });
                }
            }
            suffix[i][j] = best;
        }
    }
    suffix
}

fn allocate(
    pilot: &[PilotStats],
    rho_min: f64,
    remaining: f64,
    budget: f64,
) -> std::result::Result<Vec<Allocation>, FallbackReason> {
    use FallbackReason::*;
    let n = pilot.len();
    if n == 1 {
        return Err(NoControl);
    }
    if pilot[0].variance == 0. {
        return Err(ConstantOracle);
    }
    if pilot[1..].iter().all(|p| p.variance == 0.) {
        return Err(ConstantControls);
    }
    let best_abs_rho = pilot[1..].iter().map(|p| p.rho.abs()).fold(0., f64::max);
    if best_abs_rho < rho_min {
        return Err(LowCorrelation {
            best_abs_rho,
            rho_min,
        });
    }

    let mut q: Vec<_> = pilot.iter().map(|p| p.rho * p.rho).collect();
    q.push(0.); // terminal correlation
    let suffix = feasible_suffixes(pilot, &q, rho_min);
    let mut reason = NoFeasibleHierarchy;
    let mut best = None;
    let mut gain = 0.;
    let w0 = pilot[0].mean_cost;
    for first in 1..n {
        let Some(path) = suffix[0][first] else {
            continue;
        };
        reason = InsufficientBudget;
        let gap = 1. - q[first];
        let mut scale = remaining / ((w0 * gap).sqrt() + path.score);
        // m_i = scale * sqrt(gap_i / w_i). If the oracle hits the
        // two-draw variance floor (including perfect correlation), solve
        // the remaining continuous problem with that cost removed.
        let m0 = (scale * (gap / w0).sqrt()).floor() as usize;
        if m0 < 2 {
            scale = (remaining - 2. * w0) / path.score;
        }
        let mut plan = vec![Allocation {
            tier: 0,
            samples: m0.max(2),
            alpha: 1.,
        }];
        let mut normalized = gap / plan[0].samples as f64;
        let (mut prev, mut cur) = (0, first);
        while cur != n {
            let next = suffix[prev][cur].unwrap().next;
            let gap = q[cur] - q[next];
            let p = pilot[cur];
            let samples = (scale * (gap / p.mean_cost).sqrt()).floor() as usize;
            if samples <= plan.last().unwrap().samples {
                break;
            }
            plan.push(Allocation {
                tier: cur,
                samples,
                alpha: p.rho * pilot[0].variance.sqrt() / p.variance.sqrt(),
            });
            normalized += gap / samples as f64;
            (prev, cur) = (cur, next);
        }
        // Charge even discarded pilot tiers, and compare the rounded plan
        // with plain MC using the entire original budget.
        let expected = (w0 / budget) / normalized;
        if cur == n && expected > gain {
            gain = expected;
            best = Some(plan);
        }
    }
    let plan = best.ok_or(reason)?;
    if gain < 1.1 {
        return Err(InsufficientGain {
            expected_speedup: gain,
        });
    }
    Ok(plan)
}

struct Estimate {
    mean: f64,
    variance: f64,
    oracle_variance: f64,
    oracle_mean_cost: f64,
    cost: f64,
}

fn estimate_fixed(
    plan: &[Allocation],
    draw: impl Fn(&Allocation) -> Result<Vec<Evaluation>>,
) -> Result<Estimate> {
    let high = draw(&plan[0])?;
    let n = high.len();
    let mut work = cost(&high);
    let oracle_mean_cost = work / n as f64;
    let mut mean = high[0].value + shifted_mean(&high);
    let oracle_variance = sample_variance(&high);
    // For nested prefixes Cov(mean_i(a),mean_j(b)) = Cov(i,j)/max(a,b).
    // Distinct control differences are thus uncorrelated. Regrouping gives
    // Var(H)/m_last + sum (1/m_prev - 1/m_k) Var(H - alpha_k L_k).
    // Each variance on the common fresh prefix has denominator m0 - 1.
    // This stays nonnegative and unbiased even for imperfect pilot weights.
    let mut variance = oracle_variance / plan.last().unwrap().samples as f64;
    for pair in plan.windows(2) {
        let prev = pair[0].samples;
        let control = &pair[1];
        let alpha = control.alpha;
        let low = draw(control)?;
        work += cost(&low);
        mean += alpha * (shifted_mean(&low) - shifted_mean(&low[..prev]));
        let residual = centered(&high)
            .zip(centered(&low[..n]))
            .map(|(h, l)| (h - alpha * l).powi(2))
            .sum::<f64>()
            / (n - 1) as f64;
        variance += (1. / prev as f64 - 1. / control.samples as f64) * residual;
    }
    Ok(Estimate {
        mean,
        variance,
        oracle_variance,
        oracle_mean_cost,
        cost: work,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        linear::Backend, CircuitBuilder, Config, Method, Mos1, MosType, Simulator, Source, GROUND,
    };

    #[test]
    fn pwg_skips_dominated_and_out_of_order_tiers() {
        let pilot = [
            (1., 10_000.),
            (0.6, 500.),
            (-0.99, 100.),
            (0.99, 80.),
            (0.8, 1.),
        ]
        .map(|(rho, mean_cost)| PilotStats {
            variance: 1.,
            rho,
            mean_cost,
        });
        let plan = allocate(&pilot, 0.9, 1e6, 1.1e6).unwrap();
        assert_eq!(plan.iter().map(|a| a.tier).collect::<Vec<_>>(), [0, 3, 4]);
        let gap = [1. - 0.99_f64.powi(2), 0.99_f64.powi(2) - 0.64, 0.64];
        let ratio = [
            1.,
            (10_000. * gap[1] / (80. * gap[0])).sqrt(),
            (10_000. * gap[2] / gap[0]).sqrt(),
        ];
        let m0 = 1e6 / (10_000. + 80. * ratio[1] + ratio[2]);
        for (a, r) in plan.iter().zip(ratio) {
            assert_eq!(a.samples, (m0 * r).floor() as usize);
        }
    }

    #[test]
    fn feasibility_and_gain_vetoes_are_distinct() {
        let plan = |rho, w| {
            let pilot = [(1., 100.), (rho, w)].map(|(rho, mean_cost)| PilotStats {
                variance: 1.,
                rho,
                mean_cost,
            });
            allocate(&pilot, 0.4, 10_000., 11_000.)
        };
        assert_eq!(plan(0.5, 40.), Err(FallbackReason::NoFeasibleHierarchy));
        assert!(
            matches!(plan(0.95, 80.), Err(FallbackReason::InsufficientGain { expected_speedup }) if expected_speedup < 1.1)
        );
    }

    #[test]
    fn constant_oracle_and_insufficient_budget() -> Result<()> {
        let run = |budget| {
            MfmcConfig::new(4, budget).estimate(2, &[1.], |k, _, x| {
                Ok(Evaluation {
                    value: [0.3, x[0]][k],
                    cost: [5., 1.][k],
                })
            })
        };
        assert!(run(33.).is_err()); // only one fresh oracle draw fits
        let report = run(34.)?;
        assert_eq!(report.fallback_reason, Some(FallbackReason::ConstantOracle));
        assert_eq!(report.ci95, [0.3, 0.3]);
        assert_eq!(report.speedup, None);
        Ok(())
    }

    #[test]
    fn student_t_critical_values_enclose_95_percent() {
        // Substituting t = sqrt(df) tan(theta) reduces the density to a
        // multiple of cos(theta)^(df-1). Integrate by parts to check both
        // the entire table and the transition to the expansion.
        for df in 1..=128 {
            let integral = |theta: f64| {
                let (s, c) = theta.sin_cos();
                let start = (df - 1) % 2;
                let mut area = if start == 0 { theta } else { s };
                for k in (start + 2..df).step_by(2) {
                    area = (s * c.powi(k as i32 - 1) + (k - 1) as f64 * area) / k as f64;
                }
                area
            };
            let theta = (student_t_975(df) / (df as f64).sqrt()).atan();
            let mass = integral(theta) / integral(std::f64::consts::FRAC_PI_2);
            assert!((mass - 0.95).abs() < 1e-9, "df={df}, mass={mass}");
        }
    }

    #[test]
    fn small_oracle_prefix_ci95_coverage() -> Result<()> {
        // A perfectly correlated control makes the estimate the mean of 40
        // Gaussian draws, but only two estimate its variance. Also check plain MC.
        const TRIALS: u64 = 4096;
        for (tiers, budget, m0) in [(2, 208., 2), (1, 192., 4)] {
            let mut covered = 0;
            for seed in 0..TRIALS {
                let report = MfmcConfig {
                    seed,
                    ..MfmcConfig::new(8, budget)
                }
                .estimate(tiers, &[1.], |tier, _, x| {
                    Ok(Evaluation {
                        value: [x[0], 2. * x[0] + 1.][tier],
                        cost: [16., 1.][tier],
                    })
                })?;
                assert_eq!(report.allocation.len(), tiers);
                assert_eq!(report.allocation[0].samples, m0);
                let [lo, hi] = report.ci95;
                covered += u64::from(lo <= 0. && 0. <= hi);
            }
            let coverage = covered as f64 / TRIALS as f64;
            eprintln!("MFMC seeds 0..{TRIALS}, m0={m0}, CI coverage {covered}/{TRIALS}");
            assert!((0.91..=0.99).contains(&coverage));
        }
        Ok(())
    }

    #[test]
    fn biased_control_recovers_analytic_mean_across_seeds() -> Result<()> {
        let mut trials = Vec::new();
        for seed in 0..128 {
            let report = MfmcConfig {
                seed,
                ..MfmcConfig::new(48, 5_000.)
            }
            .estimate(2, &[1., 1.], |tier, _, x| {
                // E[high] = 2, E[low] = 1.9.
                let high = 2. + x[0] + 0.25 * (x[0] * x[0] - 1.);
                Ok(Evaluation {
                    value: if tier == 0 {
                        high
                    } else {
                        0.7 * high + 0.5 + 0.1 * x[1]
                    },
                    cost: [20., 1.][tier],
                })
            })?;
            assert_eq!(report.mode, MfmcMode::MultiFidelity);
            assert!(report.total_cost <= 5_000.);
            trials.push(report.mean);
        }
        let n = trials.len() as f64;
        let mean = trials.iter().sum::<f64>() / n;
        let se = (trials.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.) / n).sqrt();
        eprintln!("MFMC seeds 0..128, truth 2, biased control mean 1.9, mean {mean}, SE {se}");
        assert!((mean - 2.).abs() < 2. * se);
        Ok(())
    }

    #[test]
    fn only_fresh_ids_contribute_and_pilot_weights_stay_fixed() -> Result<()> {
        let seen = std::sync::Mutex::new([vec![], vec![]]);
        let report = MfmcConfig {
            workers: 4,
            ..MfmcConfig::new(8, 208.)
        }
        .estimate(2, &[], |tier, id, _| {
            seen.lock().unwrap()[tier].push(id);
            // Reverse the regression slope after the pilot. Any refit,
            // pilot reuse or inclusion of the pilot intercept changes the answer.
            let i = id as f64;
            let values = if id < 8 {
                [500. + i, -2. * i]
            } else {
                [2. * (i - 8.), 4. * (i - 8.)]
            };
            Ok(Evaluation {
                value: values[tier],
                cost: [16., 1.][tier],
            })
        })?;
        assert_eq!(report.pilot_cost, 136.);
        assert_eq!(report.total_cost, 208.);
        assert_eq!(report.allocation[0].samples, 2);
        assert_eq!(report.allocation[1].samples, 40);
        assert!((report.allocation[1].alpha + 0.5).abs() < 1e-14);
        assert!((report.mean - (1. - 0.5 * (78. - 2.))).abs() < 1e-12);
        for (mut ids, end) in seen.into_inner().unwrap().into_iter().zip([10, 48]) {
            ids.sort_unstable();
            assert_eq!(ids, (0..end).collect::<Vec<_>>());
        }
        Ok(())
    }

    #[test]
    fn exact_variance_over_all_nested_two_control_draws() -> Result<()> {
        // Enumerate all four IID pairs of fair signs. Weights deliberately
        // differ from the population optima, as can happen with a pilot.
        let plan = [0, 1, 2].map(|tier| Allocation {
            tier,
            samples: tier + 2,
            alpha: [1., 0.5, -1.25][tier],
        });
        let mut mse = 0.;
        let mut variance = 0.;
        for bits in 0..256_u32 {
            let sign = |i| if bits & (1_u32 << i) == 0 { -1. } else { 1. };
            let result = estimate_fixed(&plan, |a| {
                Ok((0..a.samples)
                    .map(|i| {
                        let (x, y) = (sign(2 * i), sign(2 * i + 1));
                        Evaluation {
                            value: [3. + x, 4. + 2. * x + y, y - x][a.tier],
                            cost: 1.,
                        }
                    })
                    .collect())
            })?;
            mse += (result.mean - 3.).powi(2) / 256.;
            variance += result.variance / 256.;
        }
        assert!((variance - mse).abs() < 1e-13);
        Ok(())
    }

    #[test]
    fn weak_control_falls_back_to_fresh_plain_mc() -> Result<()> {
        let report = MfmcConfig {
            workers: 4,
            ..MfmcConfig::new(64, 64. * 5. + 4096. * 4.)
        }
        .estimate(2, &[1., 1.], |tier, _, x| {
            Ok(Evaluation {
                value: 1. + x[tier],
                cost: [4., 1.][tier],
            })
        })?;
        let rho = report.pilot[1].rho.abs();
        assert!(rho < 0.5);
        assert_eq!(report.mode, MfmcMode::FallbackPlainMc);
        assert_eq!(
            report.fallback_reason,
            Some(FallbackReason::LowCorrelation {
                best_abs_rho: rho,
                rho_min: 0.90,
            })
        );
        assert_eq!(
            report.allocation,
            [Allocation {
                tier: 0,
                samples: 4096,
                alpha: 1.
            }]
        );
        let mut sum = 0.;
        for id in 64..64 + 4096 {
            sum += 1. + perturbations(0, id, &[1., 1.])?[0];
        }
        assert!((report.mean - sum / 4096.).abs() < 1e-13);
        assert!((report.mean - 1.).abs() < 3. * report.standard_error);
        assert!(report.ci95.iter().all(|v| v.is_finite()));
        Ok(())
    }

    #[test]
    fn bad_samples_abort_both_phases() {
        let sample = |value, cost| Ok(Evaluation { value, cost });
        for (tier, id, failure) in [
            (0, 2, Err(error("Newton did not converge"))),
            (1, 7, sample(f64::NAN, 1.)),
            (0, 8, sample(f64::INFINITY, 10.)),
            (1, 12, Err(error("unresolved crossing"))),
            (1, 15, sample(1., 0.)),
            (1, 16, sample(1., f64::NAN)),
        ] {
            let err = MfmcConfig {
                workers: 4,
                ..MfmcConfig::new(8, 500.)
            }
            .estimate(2, &[1.], |k, i, x| {
                if (k, i) == (tier, id) {
                    return failure.clone();
                }
                sample(x[0], [10., 1.][k])
            })
            .unwrap_err();
            assert!(err
                .to_string()
                .contains(&format!("tier {tier} sample {id}")));
        }
    }

    // Two loaded CMOS inverters. Share supply variation and four independent
    // threshold mismatches across the fine and coarse transients.
    #[clippy::msrv = "1.81.0"]
    fn inverter_delay(tier: usize, _: u64, x: &[f64]) -> Result<Evaluation> {
        let mut b = CircuitBuilder::new();
        let [vdd, input, mid, out] = ["vdd", "in", "mid", "out"].map(|name| b.node(name));
        let supply = 1.1 + x[0];
        let rise = 80e-12;
        b.voltage(vdd, GROUND, Source::Dc(supply));
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (rise, supply)]));
        for ((gate, drain), dv) in [(input, mid), (mid, out)]
            .into_iter()
            .zip(x[1..].chunks_exact(2))
        {
            let mut n = Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND);
            let mut p = Mos1::new(MosType::Pmos, drain, gate, vdd, vdd);
            n.vth += dv[0];
            p.vth += dv[1];
            b.mos1(n);
            b.mos1(p);
            b.capacitor(drain, GROUND, 30e-15);
        }
        let h = [1e-12, 40e-12][tier];
        let config = Config {
            backend: Backend::Sparse,
            method: [Method::TrBdf2, Method::BackwardEuler][tier],
            adaptive: false,
            initial_step: h,
            max_step: h,
            rtol: [1e-7, 1e-3][tier],
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        let stop = 2e-9;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            if sim.voltage(out) >= 0.5 * supply {
                let mut crossing = step.polynomial(out);
                crossing.c -= 0.5 * supply;
                let u = crossing
                    .roots()
                    .into_iter()
                    .next()
                    .ok_or_else(|| error("missing output crossing"))?;
                let (factors, refactors) = sim.circuit.sparse_calls();
                return Ok(Evaluation {
                    value: step.time_at(u) - 0.5 * rise,
                    cost: (factors + refactors) as f64,
                });
            }
            sim.recycle_step(step);
        }
        Err(error("inverter chain did not switch"))
    }

    #[test]
    fn nonlinear_inverter_delay_work_and_thread_parity() -> Result<()> {
        let sigma = [0.03, 0.02, 0.02, 0.02, 0.02];
        let run = |workers| {
            MfmcConfig {
                seed: 44,
                workers,
                ..MfmcConfig::new(32, 350_000.)
            }
            .estimate(2, &sigma, inverter_delay)
        };
        let one = run(1)?;
        eprintln!(
            "MFMC seed 44, rho {:.8}, delay {:.4} ps, SE {:.4} ps, LU work {} (pilot {}), gain {:.3}x, {:?}",
            one.pilot[1].rho, one.mean * 1e12, one.standard_error * 1e12,
            one.total_cost, one.pilot_cost, one.speedup.unwrap(), one.allocation
        );
        assert_eq!(one.mode, MfmcMode::MultiFidelity);
        assert!(one.pilot[1].rho.abs() >= 0.95);
        assert!(one.speedup.unwrap() >= 5.);
        assert!((500e-12..800e-12).contains(&one.mean));
        for workers in [4, 8] {
            let other = run(workers)?;
            assert_eq!(other.mean.to_bits(), one.mean.to_bits());
            assert_eq!(other.standard_error.to_bits(), one.standard_error.to_bits());
            assert_eq!(other, one);
        }
        // Check the equivalent-accuracy work ratio again with an independent
        // high-only reference. It has no role in either phase of the estimator.
        let plain = BranchPool::map_sweep(
            128,
            8,
            || Ok(()),
            |_, i| {
                let x = perturbations(45, i as u64, &sigma)?;
                inverter_delay(0, i as u64, &x)
            },
        )?;
        let mean = plain.iter().map(|r| r.value).sum::<f64>() / plain.len() as f64;
        let variance = plain.iter().map(|r| (r.value - mean).powi(2)).sum::<f64>()
            / (plain.len() - 1) as f64
            / plain.len() as f64;
        let gain = variance * cost(&plain) / (one.variance * one.total_cost);
        eprintln!(
            "Plain MC seed 45, delay {:.4} ps, SE {:.4} ps, LU work {}, gain {gain:.3}x",
            mean * 1e12,
            variance.sqrt() * 1e12,
            cost(&plain)
        );
        assert!(gain >= 5.);
        assert!((mean - one.mean).abs() < 3. * (variance + one.variance).sqrt());
        Ok(())
    }
}
