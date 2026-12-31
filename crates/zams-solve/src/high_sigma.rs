//! Rare-event estimation in independent standard normal coordinates.
//! The pilot never contributes observations to the estimate.
//!
//! [Proposal::audited_estimate] checks a defensive importance sample against
//! independent subset simulation. [Proposal::directional_sampling] integrates
//! binary events with a single outward crossing on each ray.
//!
//! The caller supplies a deterministic oracle on whitened coordinates and
//! fixes the budget in advance. Individual estimates are diagnostics. Only
//! [AuditReport::verified_probability] requires both engines to agree.
//!
//! ```
//! use zams_solve::high_sigma::{AuditConfig, EvalOutcome, Proposal};
//!
//! let mut proposal = Proposal::new(430, 1);
//! proposal.centers.push(vec![5.]);
//! let report = proposal.audited_estimate(
//!     AuditConfig::new(10_000, 4),
//!     |x| EvalOutcome::Margin(x[0] - 5.),
//!     None,
//! )?;
//! let probability = report.verified_probability();
//! # Ok::<(), zams_solve::api::AmsError>(())
//! ```
use crate::{
    adjoint::RareEventScreen,
    noise::{mix, normal},
    prove::likelihood,
};

mod audit;
mod directional;
mod importance;
mod mixture;
mod subset;
pub use audit::{
    AuditConfig, AuditEstimate, AuditReport, AuditStatus, EvalOutcome, UnverifiedReason,
};
pub use directional::chi_survival;
pub use importance::{Classification, ImportanceReport, Surrogate};
pub use mixture::{estimate_multi_spec_union_failure, MixtureIsConfig, MixtureIsReport};
pub use subset::{SubsetLevel, SubsetReport};

/// Fixed nominal mass of every shifted proposal. This also fixes the density
/// ratio in `prove::likelihood` and bounds every draw's weight by ten.
pub const DEFENSIVE_ALPHA: f64 = 0.1;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Reason {
    NonMonotone,
    CurvedBoundary,
    LowEss,
    WideCi,
    NoGradient,
    UnmodeledRegion,
    SolverFailures,
    UnsupportedDistribution,
}
impl Reason {
    pub fn label(self) -> &'static str {
        match self {
            Self::NonMonotone => "non_monotone",
            Self::CurvedBoundary => "curved_boundary",
            Self::LowEss => "low_ess",
            Self::WideCi => "wide_ci",
            Self::NoGradient => "no_gradient",
            Self::UnmodeledRegion => "unmodeled_region",
            Self::SolverFailures => "solver_failures",
            Self::UnsupportedDistribution => "unsupported_distribution",
        }
    }
}

#[derive(Debug)]
pub struct Proposal {
    pub centers: Vec<Vec<f64>>,
    pub veto: Option<Reason>,
    dimension: usize,
    seed: u64,
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn positive(margin: Option<f64>) -> Option<bool> {
    margin.filter(|v| v.is_finite()).map(|v| v > 0.)
}

impl Proposal {
    pub fn new(seed: u64, dimension: usize) -> Self {
        Self {
            seed,
            dimension,
            centers: Vec::new(),
            veto: None,
        }
    }

    fn draw(&self, run: u64, pilot: bool, scale: f64, x: &mut Vec<f64>) -> f64 {
        // Disjoint counter domains even when the point or worker order changes.
        let key = mix(self.seed ^ mix(run.wrapping_mul(2) + u64::from(pilot)));
        x.clear();
        x.extend((0..self.dimension).map(|i| scale * normal(mix(key.wrapping_add(i as u64 + 1)))));
        if pilot || self.centers.is_empty() {
            return 1.;
        }
        let u = ((mix(key) >> 12) as f64 + 0.5) / (1u64 << 52) as f64;
        if u >= DEFENSIVE_ALPHA {
            let k = (((u - DEFENSIVE_ALPHA) / (1. - DEFENSIVE_ALPHA) * self.centers.len() as f64)
                as usize)
                .min(self.centers.len() - 1);
            for (v, m) in x.iter_mut().zip(&self.centers[k]) {
                *v += m;
            }
        }
        likelihood(x, &self.centers)
    }

    pub fn sample(&self, run: u64) -> (Vec<f64>, f64) {
        let mut x = Vec::with_capacity(self.dimension);
        let weight = self.sample_into(run, &mut x);
        (x, weight)
    }

    /// Overwrite a worker's coordinate buffer and return the importance weight.
    pub fn sample_into(&self, run: u64, x: &mut Vec<f64>) -> f64 {
        self.draw(run, false, 1., x)
    }

    /// Estimate a fixed budget of draws numbered from zero. Each worker owns
    /// its evaluation context. Return None for an unresolved event. Only the
    /// caller records moments, in run order including unresolved draws.
    pub fn estimate_with_workers<W>(
        &self,
        samples: usize,
        workers: usize,
        initialize: impl Fn() -> crate::Result<W> + Sync,
        failed: impl Fn(&mut W, u64, &[f64]) -> Option<bool> + Sync,
    ) -> crate::Result<Estimate> {
        if samples == 0 || workers == 0 {
            return Err(crate::error(
                "importance sampling needs samples and workers",
            ));
        }
        let init = || Ok((initialize()?, Vec::with_capacity(self.dimension)));
        let draw = |(worker, x): &mut (W, Vec<f64>), index: usize| {
            let weight = self.sample_into(index as u64, x);
            (weight, failed(worker, index as u64, x))
        };
        let mut moments = Moments::default();
        if workers == 1 || samples == 1 {
            let mut lane = init()?;
            for index in 0..samples {
                let (weight, event) = draw(&mut lane, index);
                moments.record(weight, event);
            }
        } else {
            // Amortize work-queue contention on cheap events, retaining
            // several jobs per worker for draws with variable solve costs.
            let batch = samples.div_ceil(workers.saturating_mul(8)).min(128);
            let blocks = crate::BranchPool::map_sweep(
                samples.div_ceil(batch),
                workers,
                init,
                |lane, block| {
                    let start = block * batch;
                    let end = start.saturating_add(batch).min(samples);
                    Ok((start..end).map(|i| draw(lane, i)).collect::<Vec<_>>())
                },
            )?;
            for (weight, event) in blocks.into_iter().flatten() {
                moments.record(weight, event);
            }
        }
        Ok(moments.estimate(self.veto))
    }
    pub fn scaled(&self, run: u64, scale: f64) -> Vec<f64> {
        let key = mix(self.seed.wrapping_add(0x5ca1ed) ^ mix(run));
        (0..self.dimension)
            .map(|i| scale * normal(mix(key.wrapping_add(i as u64 + 1))))
            .collect()
    }

    /// The signed margin is positive on the failing side. Re-project the
    /// tangent plane onto the origin, including its nonzero expansion point.
    pub fn pilot(
        &mut self,
        value: impl Fn(&[f64]) -> Option<f64>,
        gradient: impl Fn(&[f64]) -> Option<Vec<f64>>,
    ) {
        self.pilot_with_event(&value, |z| positive(value(z)), gradient);
    }

    /// Search using a continuous margin, but audit the event actually
    /// counted by the estimator, including ties and independent assertions.
    pub fn pilot_with_event(
        &mut self,
        value: impl Fn(&[f64]) -> Option<f64>,
        failed: impl Fn(&[f64]) -> Option<bool>,
        gradient: impl Fn(&[f64]) -> Option<Vec<f64>>,
    ) {
        if let Err(reason) = self.search(value, failed, gradient) {
            if self.veto.is_none() || reason == Reason::SolverFailures {
                self.veto = Some(reason);
            }
        }
    }

    fn search(
        &mut self,
        value: impl Fn(&[f64]) -> Option<f64>,
        failed: impl Fn(&[f64]) -> Option<bool>,
        gradient: impl Fn(&[f64]) -> Option<Vec<f64>>,
    ) -> Result<(), Reason> {
        use Reason::*;
        let mut x = vec![0.; self.dimension];
        let mut converged = false;
        let mut previous_sigma = 0.;
        for _ in 0..16 {
            let Some(g) = value(&x).filter(|v| v.is_finite()) else {
                if dot(&x, &x) > 0. {
                    self.centers.push(x);
                }
                return Err(SolverFailures);
            };
            if previous_sigma > 0. && g.abs() <= 1e-5 * previous_sigma {
                converged = true;
                break;
            }
            let Some(s) = gradient(&x).filter(|s| s.len() == x.len()) else {
                if previous_sigma > 0. {
                    self.centers.push(x);
                    return Err(SolverFailures);
                }
                return Err(NoGradient);
            };
            let screen = RareEventScreen::new(g - dot(&x, &s), s).map_err(|_| NoGradient)?;
            if g.abs() <= 1e-5 * screen.sigma() {
                converged = true;
                break;
            }
            previous_sigma = screen.sigma();
            let next = screen.boundary(0.).map_err(|_| NoGradient)?.shift;
            if dot(&next, &next) > 38. * 38. {
                break;
            }
            x = next;
        }
        if !converged {
            return Err(UnmodeledRegion);
        }
        // Check the whole pilot, including the forward half-space. Keep going
        // after a miss so a later solver failure still takes precedence.
        self.centers.push(x.clone());
        self.audit_event(&x, failed)
    }

    /// Check for failures outside the proposal's modeled half spaces.
    pub fn audit(&self, x: &[f64], value: impl Fn(&[f64]) -> Option<f64>) -> Result<(), Reason> {
        self.audit_event(x, |z| positive(value(z)))
    }

    /// As in `audit`, with explicit failure classification. None is unresolved.
    pub fn audit_event(
        &self,
        x: &[f64],
        failed: impl Fn(&[f64]) -> Option<bool>,
    ) -> Result<(), Reason> {
        use Reason::*;
        let mut result = Ok(());
        // A strict limit can fail on the plane. Its normal can come from
        // paired differences about a nonzero bias. Balancing O(h^2) and
        // O(epsilon/h) gives an O(epsilon^(2/3)) relative resolution, even
        // before the projection. Apply it only to the geometric test.
        let plane_tol = f64::EPSILON.cbrt().powi(2);
        let mut check = |z: &[f64]| {
            let Some(failure) = failed(z) else {
                result = Err(SolverFailures);
                return;
            };
            let modeled = |mu: &[f64]| {
                let boundary = dot(mu, mu);
                dot(mu, z) >= boundary - plane_tol * boundary
            };
            if failure && result.is_ok() && !self.centers.iter().any(|mu| modeled(mu)) {
                result = Err(UnmodeledRegion);
            }
        };
        check(&x.iter().map(|v| -1.25 * v).collect::<Vec<_>>());
        // Bound the number of solves for wide decks. Include a point strictly
        // beyond six sigma for failures with an open boundary.
        let axes = self.dimension.min(32);
        let mut z = vec![0.; self.dimension];
        for i in 0..axes {
            let j = i * self.dimension / axes;
            for radius in [3., 4.5, 6., 6.5] {
                for sign in [-1., 1.] {
                    z[j] = sign * radius;
                    check(&z);
                }
            }
            z[j] = 0.;
        }
        for run in 0..160 {
            let scale = if run < 32 {
                3.
            } else if run % 2 == 0 {
                3.5
            } else {
                5.
            };
            self.draw(run, true, scale, &mut z);
            check(&z);
        }
        result
    }
}

#[derive(Default)]
pub struct Moments {
    n: usize,
    sum: f64,
    scale: f64,
    squares: f64,
    unknown: f64,
    pub failures: usize,
}
#[derive(Debug)]
pub struct Estimate {
    pub p: f64,
    pub upper_bound: f64,
    pub ess: f64,
    pub ci: Option<[f64; 2]>,
    pub beta_width: Option<f64>,
    pub reason: Option<Reason>,
}

impl Moments {
    pub fn record(&mut self, weight: f64, failed: Option<bool>) {
        self.n += 1;
        match failed {
            None => {
                self.failures += 1;
                self.unknown += weight;
            }
            Some(true) if weight > 0. => {
                // Keep both moments in units of the largest failure weight.
                // Squaring a raw likelihood can underflow even near 27 sigma.
                if weight > self.scale {
                    let ratio = self.scale / weight;
                    self.sum *= ratio;
                    self.squares *= ratio * ratio;
                    self.scale = weight;
                }
                let relative = weight / self.scale;
                self.sum += relative;
                self.squares += relative * relative;
            }
            Some(_) => {}
        }
    }
    fn kish(&self) -> f64 {
        if self.squares > 0. {
            self.sum * self.sum / self.squares
        } else {
            0.
        }
    }

    pub fn estimate(&self, veto: Option<Reason>) -> Estimate {
        let n = self.n as f64;
        let p = self.scale * self.sum / n;
        let ess = self.kish();
        let ci = (ess > 0. && n > 1.).then(|| {
            let h = 1.959963984540054 * ((n / ess - 1.).max(0.) / (n - 1.)).sqrt();
            [p * (-h).exp(), p * h.exp()]
        });
        let beta_width = ci
            .filter(|[lo, hi]| *lo > 0. && *hi < 1.)
            .map(|[lo, hi]| beta(lo) - beta(hi));
        let reason = if self.failures != 0 {
            Some(Reason::SolverFailures)
        } else if veto.is_some() {
            veto
        } else if ess < 50. {
            Some(Reason::LowEss)
        } else if !beta_width.is_some_and(|v| v <= 0.25) {
            Some(Reason::WideCi)
        } else {
            None
        };
        Estimate {
            p,
            upper_bound: (self.scale * self.sum + self.unknown) / n,
            ess,
            ci,
            beta_width,
            reason,
        }
    }
}

pub fn beta(p: f64) -> f64 {
    let (mut lo, mut hi) = (0_f64, 39.);
    for _ in 0..64 {
        let mid = (lo + hi) * 0.5;
        if crate::adjoint::normal_tail(mid) > p.min(1. - p) {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    if p > 0.5 {
        -hi
    } else {
        hi
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    const TAIL: f64 = 9.86587645037698e-10;
    fn linear(seed: u64, d: usize, b: f64, both: bool) -> Estimate {
        let a = vec![1. / (d as f64).sqrt(); d];
        let mut proposal = Proposal::new(seed, d);
        for &sign in if both { &[1., -1.][..] } else { &[1.][..] } {
            proposal.pilot(
                |x| Some(sign * dot(x, &a) - b),
                |_| Some(a.iter().map(|s| sign * s).collect()),
            );
        }
        let mut m = Moments::default();
        for r in 0..4096 {
            let (x, w) = proposal.sample(r);
            assert!((0. ..=10.).contains(&w));
            let v = dot(&x, &a);
            m.record(w, Some(v > b || (both && v < -b)));
        }
        m.estimate(proposal.veto)
    }

    #[test]
    fn six_sigma_dimensions_and_two_sides() {
        for (d, both) in [(1, false), (128, false), (512, false), (128, true)] {
            let e = linear(34, d, 6., both);
            assert_eq!(e.reason, None, "{e:?}");
            let exact = if both { 2. * TAIL } else { TAIL };
            assert!((e.p / exact - 1.).abs() < 0.15, "{d} {e:?}");
        }
    }

    #[test]
    fn audit_distinguishes_rounded_axis_ties_from_unmodeled_failures() {
        for radius in [3., 4.5, 6., 6.5] {
            for sign in [-1., 1.] {
                let mut proposal = Proposal::new(1, 2);
                let normal = [0.6 * sign, sign];
                let margin = |z: &[f64]| dot(&normal, z) - radius;
                proposal.pilot_with_event(
                    |z| Some(margin(z)),
                    |z| Some(margin(z) >= 0.),
                    |_| Some(normal.to_vec()),
                );
                assert_eq!(proposal.veto, None);
                // Even a small real gap between the plane and the failed
                // axis probe must still veto the estimate.
                for v in &mut proposal.centers[0] {
                    *v *= 1. + 1e-10;
                }
                assert_eq!(
                    proposal.audit_event(&proposal.centers[0], |z| Some(margin(z) >= 0.)),
                    Err(Reason::UnmodeledRegion)
                );
            }
        }
    }

    #[test]
    fn curved_boundary_and_hidden_regions() {
        let mut proposal = Proposal::new(71, 128);
        let curved = |x: &[f64]| Some(x[0] + 0.01 * x[1].powi(2) + 0.01 * x[0].powi(2) - 6.36);
        proposal.pilot(curved, |x| {
            let mut s = vec![0.; 128];
            s[0] = 1. + 0.02 * x[0];
            s[1] = 0.02 * x[1];
            Some(s)
        });
        assert!((proposal.centers[0][0] - 6.).abs() < 1e-5);
        let mut stats = Moments::default();
        for r in 0..8192 {
            let (x, w) = proposal.sample(r);
            stats.record(w, Some(curved(&x).unwrap() > 0.));
        }
        let e = stats.estimate(proposal.veto);
        assert!(e.reason.is_none() && (e.p / TAIL - 1.).abs() < 0.2, "{e:?}");
        let mut zero = Proposal::new(0, 128);
        zero.pilot(|x| Some(x[0] * x[0] - 36.), |_| Some(vec![0.; 128]));
        assert_eq!(zero.veto, Some(Reason::NoGradient));
        let mut hidden = Proposal::new(0, 128);
        hidden.pilot(
            |x| Some(x[0].max(-x[0] - 0.01) - 6.),
            |_| {
                let mut s = vec![0.; 128];
                s[0] = 1.;
                Some(s)
            },
        );
        assert_eq!(hidden.veto, Some(Reason::UnmodeledRegion));
    }

    #[test]
    fn off_axis_failures_veto_every_seed() {
        for seed in 0..30 {
            for case in 0..5 {
                let mut proposal = Proposal::new(seed, 2);
                proposal.pilot(
                    |z| {
                        let (x, y) = (z[0], z[1]);
                        let response = match case {
                            0 => x.max(y),
                            1 if y > 4. => x + 10.,
                            2 if y > 5. => x + 10.,
                            3 if y > 5. => f64::NAN,
                            4 if y > 5. => return None,
                            _ => x,
                        };
                        Some(response - 6.)
                    },
                    |_| Some(vec![1., 0.]),
                );
                let reason = if case < 3 {
                    Reason::UnmodeledRegion
                } else {
                    Reason::SolverFailures
                };
                assert_eq!(proposal.veto, Some(reason), "seed {seed}, case {case}");
            }
        }
    }

    #[test]
    fn forward_pilot_failure_overrides_an_earlier_miss() {
        let mut proposal = Proposal::new(0, 2);
        proposal.pilot(
            |z| {
                if z[0] > 0. && z[1] > 5. {
                    return None;
                }
                Some(z[0].max(z[1]) - 6.)
            },
            |_| Some(vec![1., 0.]),
        );
        assert_eq!(proposal.veto, Some(Reason::SolverFailures));
    }

    #[test]
    fn nominal_log_interval_coverage() {
        let covered = (0..100)
            .filter(|&seed| {
                let e = linear(seed, 1, 6., false);
                assert_eq!(e.reason, None);
                let [l, h] = e.ci.unwrap();
                (l..=h).contains(&TAIL)
            })
            .count();
        eprintln!("six-sigma coverage {covered}/100");
        assert!(covered >= 90);
    }

    #[test]
    fn brute_force_wilson_cross_check() {
        let estimate = linear(31, 1, 3.719, false);
        let nominal = Proposal::new(137, 1);
        let n = 1_000_000;
        let hits = (0..n).filter(|r| nominal.sample(*r).0[0] > 3.719).count();
        let n = n as f64;
        let p = hits as f64 / n;
        let z = 1.959963984540054;
        let h = z * (p * (1. - p) / n + z * z / (4. * n * n)).sqrt();
        let wilson = |r: f64| (p + z * z / (2. * n) + r * h) / (1. + z * z / n);
        let [lo, hi] = estimate.ci.unwrap();
        assert!(
            lo <= wilson(1.) && hi >= wilson(-1.) && (estimate.p / 1e-4 - 1.).abs() < 0.15,
            "{hits} {estimate:?}"
        );
    }

    #[test]
    fn failed_weight_bounds_and_statistical_vetoes() {
        let mut m = Moments::default();
        m.record(1., Some(false));
        m.record(0.01, Some(true));
        assert_eq!(m.estimate(None).reason, Some(Reason::LowEss));
        for _ in 0..55 {
            m.record(1., Some(true));
            m.record(1., Some(false));
        }
        assert_eq!(m.estimate(None).reason, Some(Reason::WideCi));
        m.record(0.5, None);
        let e = m.estimate(None);
        assert_eq!(e.reason, Some(Reason::SolverFailures));
        assert!(((e.upper_bound - e.p) * 113. - 0.5).abs() < 1e-13);
    }
}
