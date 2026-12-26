//! Portable calibration of the audited Gaussian estimators. All intervals
//! and equality checks are computed by this build on the current platform.
use std::sync::atomic::{AtomicUsize, Ordering};
use zams_solve::high_sigma::{
    chi_survival, AuditConfig, AuditEstimate, AuditReport, AuditStatus, Classification,
    EvalOutcome, Proposal, Reason, Surrogate, UnverifiedReason, DEFENSIVE_ALPHA,
};
use AuditStatus::{Unverified, Verified};
use EvalOutcome::{Margin, NonConvergent};
use UnverifiedReason::*;

// One-sided standard normal survival at 4, 5 and 6.
const P4: f64 = 3.167_124_183_311_992e-5;
const P5: f64 = 2.866_515_718_791_939e-7;
const P6: f64 = 9.865_876_450_376_98e-10;

fn check(estimate: AuditEstimate, exact: f64, relative: f64) {
    assert_eq!(estimate.status, Verified, "{estimate:?}");
    let [lo, hi] = estimate.log_ci.unwrap();
    assert!((lo..=hi).contains(&exact.ln()), "{exact:e} {estimate:?}");
    assert!(
        (estimate.p / exact - 1.).abs() < relative,
        "{exact:e} {estimate:?}"
    );
}

fn projection(x: &[f64]) -> f64 {
    x.iter().sum::<f64>() / (x.len() as f64).sqrt()
}

fn shifted(seed: u64, d: usize, active: usize, beta: f64) -> Proposal {
    let mut proposal = Proposal::new(seed, d);
    let mut center = vec![0.; d];
    center[..active].fill(beta / (active as f64).sqrt());
    proposal.centers.push(center);
    proposal
}

#[test]
fn independent_linear_and_curved_gaussian_calibration() {
    let config = AuditConfig::new(20_000, 8);
    for (d, beta, curved, exact) in [
        (100, 4., false, P4),
        (100, 4., true, P4),
        (100, 5., false, P5),
        (100, 5., true, P5),
        (500, 6., false, P6),
        (500, 6., true, P6),
    ] {
        let active = if curved { d / 2 } else { d };
        let proposal = shifted(430, d, active, beta);
        let oracle = |x: &[f64]| {
            let a = projection(&x[..active]);
            // Conditional on the last coordinate this is a rotation of two
            // independent N(0,1) projections. Its exact law is still N(0,1).
            let z = if curved {
                let b = projection(&x[active..d - 1]);
                let (s, c) = (0.12 * x[d - 1].tanh()).sin_cos();
                c * a + s * b
            } else {
                a
            };
            Margin(z - beta)
        };
        let report = proposal.audited_estimate(config, oracle, None).unwrap();
        let is = &report.importance;
        let sus = &report.subset;
        eprintln!(
            "d={d} beta={beta} curved={curved} exact={exact:e} IS={:e} SuS={:e}",
            is.estimate.p, sus.estimate.p
        );
        check(is.estimate, exact, 0.08);
        check(sus.estimate, exact, 0.3);
        assert_eq!(report.status, Verified);
        assert_eq!(report.verified_probability(), Some(is.estimate.p));
        assert!(is.ess > 1000. && is.failure_ess > 1000.);
        assert!(is.max_weight <= 1. / DEFENSIVE_ALPHA && is.k_hat <= 0.7);
        let levels = &sus.levels;
        assert_eq!(levels[0].gamma, 0.);
        assert!(levels[1..].iter().any(|l| l.gamma > 1.));
        assert!(levels[1..].iter().all(|l| l.acceptance.unwrap() > 0.05));
        assert!(levels[..levels.len() - 1]
            .iter()
            .all(|l| l.probability == 0.1));
        let mut sum = 0.;
        for level in levels {
            let p = level.probability;
            let cov = ((1. - p) * (1. + level.gamma) / (p * config.samples as f64)).sqrt();
            assert!((cov - level.cov).abs() < 1e-14);
            sum += cov;
        }
        let [lo, hi] = sus.estimate.log_ci.unwrap();
        assert!((hi - lo - 2. * 1.959_963_984_540_054 * sum).abs() < 1e-12);
    }
}

#[test]
fn binary_opposing_slabs_and_nonmonotone_islands() {
    let mut proposal = Proposal::new(43, 2);
    proposal.pilot(|x| Some(x[0].abs() - 4.), |_| None);
    assert_eq!(proposal.veto, Some(Reason::NoGradient));
    let binary = |x: &[f64]| EvalOutcome::from_failure(x[0] < -4. || x[0] > 4.);
    let config = AuditConfig::new(40_000, 4);
    let sus = proposal.subset_simulation(config, binary).unwrap();
    let ds = proposal.directional_sampling(config, binary).unwrap();
    check(sus.estimate, 2. * P4, 0.15);
    check(ds, 2. * P4, 0.04);

    // Non-monotone annulus. Conditional on angle the radial law is chi_2.
    let ring = |x: &[f64]| {
        let r = x[0].hypot(x[1]);
        Margin((r - 3.5).min(5. - r))
    };
    let exact = (-0.5_f64 * 3.5_f64.powi(2)).exp() - (-12.5_f64).exp();
    for reason in [Reason::NonMonotone, Reason::CurvedBoundary] {
        proposal.veto = Some(reason);
        check(
            proposal.subset_simulation(config, ring).unwrap().estimate,
            exact,
            0.12,
        );
    }
    let ds = proposal
        .directional_sampling(AuditConfig::new(100, 4), ring)
        .unwrap();
    assert_eq!(ds.status, Unverified(NonRadialEvent));
}

#[test]
fn zero_angular_variance_keeps_the_radial_bracket() {
    let proposal = Proposal::new(1, 1);
    for (beta, exact) in [(4., P4), (5., P5), (6., P6)] {
        for inclusive in [false, true] {
            let ds = proposal
                .directional_sampling(AuditConfig::new(10_000, 4), |x| {
                    let r = x[0].abs();
                    EvalOutcome::from_failure(if inclusive { r >= beta } else { r > beta })
                })
                .unwrap();
            check(ds, 2. * exact, 1e-13);
            assert_eq!(ds.censored_weight_mass, 0.);
        }
    }
}

#[test]
fn chi_survival_retains_small_tails_and_large_shapes() {
    // Decimal references from exp(-x) sum_{j=0}^{d/2-1} x^j / j!.
    for (d, r, exact) in [
        (1, 6., 2. * P6),
        (2, 10., (-50_f64).exp()),
        (
            3,
            4.,
            2. * P4 + 4. * std::f64::consts::FRAC_2_PI.sqrt() * (-8_f64).exp(),
        ),
        (500, 600_f64.sqrt(), 0.001_377_471_877_528_202),
        (2000, 2000_f64.sqrt(), 0.495_794_755_819_784_5),
        (2000, 2400_f64.sqrt(), 1.288_160_608_628_143_3e-9),
    ] {
        assert!((chi_survival(d, r) / exact - 1.).abs() < 5e-12, "d={d}");
        assert_eq!(chi_survival(d, 0.), 1.);
        assert_eq!(chi_survival(d, f64::INFINITY), 0.);
    }
}

#[test]
fn censoring_gate_uses_weight_and_includes_unknowns_in_upper_limit() {
    let proposal = shifted(77, 1, 1, 6.);
    let config = AuditConfig::new(12_000, 4);
    let large: Vec<_> = (0..config.samples)
        .map(|i| proposal.sample(i as u64))
        .filter(|(_, w)| *w > 9.)
        .take(2)
        .collect();
    let rare = |x: &[f64]| {
        if x == large[0].0 {
            NonConvergent
        } else if x == large[1].0 {
            Margin(f64::NAN)
        } else {
            Margin(x[0] - 6.)
        }
    };
    let estimate = proposal
        .audited_importance(config, rare, None)
        .unwrap()
        .estimate;
    assert_eq!(estimate.censored, 2);
    assert_eq!(estimate.censored_weight_mass, large[0].1 + large[1].1);
    assert_eq!(estimate.status, Unverified(CensoredMassExceeded));
    assert!(
        estimate.log_ci.unwrap()[1].exp()
            >= estimate.p + estimate.censored_weight_mass / config.samples as f64
    );

    let frequent = |x: &[f64]| {
        if x[0] > 7.5 {
            NonConvergent
        } else {
            Margin(x[0] - 6.)
        }
    };
    let estimate = proposal
        .audited_importance(config, frequent, None)
        .unwrap()
        .estimate;
    assert!(estimate.censored > config.samples / 100);
    assert!(estimate.censored_weight_mass < 0.01 * estimate.total_failure_weight_mass);
    assert_eq!(estimate.status, Verified);
    let all = proposal
        .audited_estimate(config, |_| Margin(f64::NAN), None)
        .unwrap();
    assert_eq!(all.status, Unverified(CensoredMassExceeded));
    assert_eq!(all.subset.estimate.censored, config.samples);
    assert_eq!(
        all.subset.estimate.censored_weight_mass,
        config.samples as f64
    );
    assert_eq!(all.subset.estimate.log_ci.unwrap()[1], 0.);
    assert_eq!(all.verified_probability(), None);
}

#[test]
fn inclusive_censor_limit_and_audit_expansion() {
    let proposal = Proposal::new(54, 1);
    let config = AuditConfig::new(1000, 4);
    let mut draws: Vec<_> = (0..1000).map(|i| proposal.sample(i).0[0]).collect();
    draws.sort_unstable_by(f64::total_cmp);
    let exact = |x: &[f64]| {
        if x[0] == draws[100] {
            NonConvergent
        } else {
            EvalOutcome::from_failure(x[0] < draws[100])
        }
    };
    let boundary = proposal
        .audited_importance(config, exact, None)
        .unwrap()
        .estimate;
    assert_eq!(boundary.censored_weight_mass, 1.);
    assert_eq!(boundary.total_failure_weight_mass, 100.);
    assert_eq!(boundary.status, Verified);

    let screen = Surrogate {
        classify: &|_| Classification::SurelyPass,
        rho: 0.25,
    };
    let audited = proposal
        .audited_importance(config, |_| NonConvergent, Some(screen))
        .unwrap();
    let estimate = audited.estimate;
    assert_eq!(estimate.status, Unverified(CensoredMassExceeded));
    assert_eq!(estimate.censored, audited.audited_passes);
    assert_eq!(estimate.censored_weight_mass, 4. * estimate.censored as f64);
    let ds = proposal
        .directional_sampling(config, |x| {
            if x[0] > 0. {
                Margin(f64::INFINITY)
            } else {
                Margin(-x[0] - 4.)
            }
        })
        .unwrap();
    assert_eq!(ds.status, Unverified(CensoredMassExceeded));
    assert_eq!(ds.censored_weight_mass, ds.censored as f64);
    assert!(ds.censored > 0 && ds.censored < config.samples);
}

#[test]
fn heavy_failure_tail_and_missing_mode_are_withheld() {
    // Excessive shift. The nominal component keeps raw ratios bounded, but
    // almost all shifted failures have exponentially small contributions.
    let config = AuditConfig::new(20_000, 8);
    let poor = shifted(100, 100, 100, 10.);
    let report = poor
        .audited_estimate(config, |x| Margin(projection(x) - 4.), None)
        .unwrap();
    let k_hat = report.importance.k_hat;
    assert!(k_hat.is_finite() && k_hat > 0.7);
    assert!(report.importance.max_weight <= 10.);
    assert_eq!(report.status, Unverified(WeightDegeneracy { k_hat }));
    assert!(WeightDegeneracy { k_hat }.recommends_subset());
    check(report.subset.estimate, P4, 0.2);
    assert_eq!(report.verified_probability(), None);

    let single = shifted(123, 2, 1, 5.);
    let report = single
        .audited_estimate(config, |x| Margin(x[0].abs() - 5.), None)
        .unwrap();
    assert_eq!(report.status, Unverified(EstimatorDisagreement));
    assert_eq!(report.verified_probability(), None);
    assert!(
        report.importance.estimate.log_ci.unwrap()[1] < report.subset.estimate.log_ci.unwrap()[0]
    );
    check(report.subset.estimate, 2. * P5, 0.25);
}

#[test]
fn corrupted_screen_audits_every_kind_of_escape_without_bias() {
    let config = AuditConfig::new(10_000, 4);
    let classify = |x: &[f64]| {
        if x[0] > 3.5 {
            Classification::SurelyPass // hides every failure
        } else if x[0] > 0. {
            Classification::Uncertain
        } else {
            Classification::Fail
        }
    };
    let mut sum = 0.;
    let runs = 20;
    for seed in 0..runs {
        let proposal = shifted(seed, 2, 1, 4.);
        let calls = AtomicUsize::new(0);
        let oracle = |x: &[f64]| {
            calls.fetch_add(1, Ordering::Relaxed);
            Margin(x[0] - 4.)
        };
        let screen = Surrogate {
            classify: &classify,
            rho: 0.2,
        };
        let is = proposal
            .audited_importance(config, oracle, Some(screen))
            .unwrap();
        assert_eq!(is.estimate.evaluations, calls.load(Ordering::Relaxed));
        assert!(is.estimate.evaluations < 6000);
        assert!(is.escapes > 500 && is.escapes < is.audited_passes);
        assert_eq!(is.estimate.status, Verified);
        sum += is.estimate.p;
        if seed == 0 {
            let full = proposal.audited_importance(config, oracle, None).unwrap();
            let audited = proposal
                .audited_importance(config, oracle, Some(Surrogate { rho: 1., ..screen }))
                .unwrap();
            assert_eq!(full.estimate, audited.estimate);
            for rho in [0., -0.5, 1.1, f64::NAN] {
                let error =
                    proposal.audited_importance(config, oracle, Some(Surrogate { rho, ..screen }));
                assert!(error.is_err());
            }
        }
    }
    assert!((sum / runs as f64 / P4 - 1.).abs() < 0.05);
}

fn bits(report: &AuditReport, ds: AuditEstimate) -> Vec<u64> {
    let is = &report.importance;
    let mut values = vec![is.ess, is.failure_ess, is.max_weight, is.k_hat];
    for e in [is.estimate, report.subset.estimate, ds] {
        values.extend([e.p, e.censored_weight_mass, e.total_failure_weight_mass]);
        values.extend(e.log_ci.unwrap());
    }
    for l in &report.subset.levels {
        values.extend([
            l.threshold,
            l.probability,
            l.gamma,
            l.cov,
            l.acceptance.unwrap_or(0.),
        ]);
    }
    values.into_iter().map(f64::to_bits).collect()
}

#[test]
fn worker_count_and_lane_order_do_not_change_any_bits() {
    let mut proposal = shifted(911, 3, 1, 4.);
    proposal.centers.push(vec![-4., 0., 0.]);
    let oracle = |x: &[f64]| Margin(x[0].abs() - 4.);
    let classify = |x: &[f64]| {
        if x[0] < 0. {
            Classification::SurelyPass
        } else {
            Classification::Uncertain
        }
    };
    let run = |workers| {
        let config = AuditConfig::new(8_000, workers);
        let screen = Surrogate {
            classify: &classify,
            rho: 0.4,
        };
        let report = proposal
            .audited_estimate(config, oracle, Some(screen))
            .unwrap();
        let ds = proposal.directional_sampling(config, oracle).unwrap();
        let digest = bits(&report, ds);
        (report, ds, digest)
    };
    let baseline = run(1);
    assert_eq!(baseline.0.status, Verified);
    for workers in [4, 8] {
        assert_eq!(run(workers), baseline);
    }
    let draws: Vec<_> = (0..257).map(|i| proposal.sample(i)).collect();
    for i in (0..draws.len()).rev() {
        assert_eq!(proposal.sample(i as u64), draws[i]);
    }
}

#[test]
fn invalid_inputs_or_exhausted_levels_cannot_verify_zero_risk() {
    let proposal = Proposal::new(0, 2);
    let mut config = AuditConfig::new(1000, 4);
    config.max_levels = 2;
    let report = proposal
        .audited_estimate(config, |_| Margin(-1.), None)
        .unwrap();
    assert_eq!(report.subset.estimate.status, Unverified(LevelLimit));
    assert_eq!(
        report.importance.estimate.status,
        Unverified(InsufficientSupport)
    );
    assert_eq!(report.verified_probability(), None);
    config.proposal_width = f64::NAN;
    assert!(proposal
        .subset_simulation(config, |_| NonConvergent)
        .is_err());
    config.workers = 0;
    assert!(proposal
        .directional_sampling(config, |_| NonConvergent)
        .is_err());
}
