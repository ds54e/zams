//! Au–Beck subset simulation with p0 = 1/10.
use super::audit::{Counter, Z95};
use super::{
    dot, AuditConfig, AuditEstimate, AuditStatus, EvalOutcome, Proposal, Reason, UnverifiedReason,
};
use crate::{error, BranchPool, Result};

const CHAIN: usize = 10;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SubsetLevel {
    /// Minimum retained margin, zero on the terminal event.
    pub threshold: f64,
    pub probability: f64,
    pub gamma: f64,
    pub cov: f64,
    /// Fraction of conditional proposals that moved. The initial level is iid.
    pub acceptance: Option<f64>,
}

#[derive(Debug, PartialEq)]
pub struct SubsetReport {
    pub estimate: AuditEstimate,
    /// Conditional probabilities and dependence diagnostics for the upper
    /// experiment, in sampling order.
    pub levels: Vec<SubsetLevel>,
}

impl AuditConfig {
    pub(super) fn validate_subset(self, dimension: usize) -> Result<()> {
        self.validate(dimension)?;
        if !self.samples.is_multiple_of(CHAIN)
            || self.max_levels == 0
            || !self.proposal_width.is_finite()
            || self.proposal_width <= 0.
        {
            return Err(error("subset simulation needs a multiple of ten samples, levels and a positive proposal width"));
        }
        Ok(())
    }
}

// A radial ranking within a plateau lets a binary oracle explore outward.
// A uniform auxiliary coordinate splits ties even for repeated chain states.
#[derive(Clone, Copy, PartialEq, PartialOrd)]
struct Rank {
    margin: f64,
    radius2: f64,
    tie: f64,
}

impl Rank {
    fn new(x: &[f64], outcome: EvalOutcome, tie: f64) -> Self {
        Self {
            // Every unknown belongs to the upper event and all prior subsets.
            margin: outcome.margin().unwrap_or(f64::INFINITY),
            radius2: dot(x, x),
            tie,
        }
    }

    fn censored(self) -> bool {
        self.margin == f64::INFINITY
    }
}

#[derive(Clone)]
struct State {
    x: Vec<f64>,
    rank: Rank,
}

// Each marginal kernel is reversible for N(0,1). Take their product *before*
// testing the subset, so a coordinate rejection leaves only that coordinate
// fixed. A failed subset test repeats the whole state, including in the ACF.
fn propose(x: &[f64], width: f64, rng: Counter) -> Vec<f64> {
    x.iter()
        .enumerate()
        .map(|(i, &v)| {
            let y = v + width * (2. * rng.uniform(2 * i) - 1.);
            let log_ratio = 0.5 * (v * v - y * y);
            if log_ratio >= 0. || rng.uniform(2 * i + 1) < log_ratio.exp() {
                y
            } else {
                v
            }
        })
        .collect()
}

fn run_chain(
    initial: &State,
    cutoff: Rank,
    width: f64,
    counter: impl Fn(usize) -> Counter,
    oracle: &impl Fn(&[f64]) -> EvalOutcome,
) -> (Vec<State>, usize, usize) {
    let tie_lane = 2 * initial.x.len();
    let mut states = Vec::with_capacity(CHAIN);
    states.push(initial.clone());
    let (mut accepted, mut unknown) = (0, 0);
    for step in 1..CHAIN {
        let rng = counter(step);
        let previous = &states[step - 1];
        let candidate = propose(&previous.x, width, rng);
        let rank = Rank::new(&candidate, oracle(&candidate), rng.uniform(tie_lane));
        unknown += usize::from(rank.censored());
        let mut state = if rank >= cutoff {
            accepted += usize::from(candidate != previous.x);
            State { x: candidate, rank }
        } else {
            previous.clone()
        };
        // Refresh the tie conditional on membership, also after
        // rejection so duplicates can seed distinct descendants.
        let floor = if state.rank.margin == cutoff.margin && state.rank.radius2 == cutoff.radius2 {
            cutoff.tie
        } else {
            0.
        };
        state.rank.tie = floor + (1. - floor) * rng.uniform(tie_lane + 1);
        states.push(state);
    }
    (states, accepted, unknown)
}

// Au & Beck (2001), eqs. 25–29. Count only pairs from the same chain,
// using all N_c (m-k) available pairs at each lag, before selecting seeds.
fn conditional(flags: &[bool], m: usize) -> (f64, f64, f64) {
    let n = flags.len();
    let p = flags.iter().filter(|&&b| b).count() as f64 / n as f64;
    if p == 0. || p == 1. {
        return (p, 0., 0.);
    }
    let mut gamma = 0.;
    for k in 1..m {
        let pairs = flags
            .chunks_exact(m)
            .map(|chain| (0..m - k).filter(|&i| chain[i] && chain[i + k]).count())
            .sum::<usize>();
        let joint = pairs as f64 / ((n / m) * (m - k)) as f64;
        let rho = (joint - p * p) / (p * (1. - p));
        gamma += 2. * (1. - k as f64 / m as f64) * rho;
    }
    let cov = ((1. - p) * (1. + gamma).max(0.) / (p * n as f64)).sqrt();
    (p, gamma, cov)
}

impl Proposal {
    /// Gradient-free simulation in the nominal coordinates. Each level selects
    /// exactly the best tenth. A graded passing margin is preferable when
    /// radius alone is a poor guide to a discontinuous event.
    pub fn subset_simulation(
        &self,
        config: AuditConfig,
        oracle: impl Fn(&[f64]) -> EvalOutcome + Sync,
    ) -> Result<SubsetReport> {
        config.validate_subset(self.dimension)?;
        let n = config.samples;
        let seeds = n / CHAIN;
        let mut population = BranchPool::map_sweep(
            n,
            config.workers,
            || Ok(()),
            |_, i| {
                let rng = Counter::new(self.seed, Counter::SUBSET, i);
                let x = rng.gaussian(self.dimension);
                let rank = Rank::new(&x, oracle(&x), rng.uniform(self.dimension));
                Ok(State { x, rank })
            },
        )?;
        let mut evaluations = n;
        let mut censored = population.iter().filter(|s| s.rank.censored()).count();
        let mut levels = Vec::new();
        let mut log_prefix = 0.;
        let mut error_prefix = 0.;
        let mut acceptance = None;

        loop {
            let m = if levels.is_empty() { 1 } else { CHAIN };
            let mut selected: Vec<_> = population.iter().map(|s| s.rank.margin > 0.).collect();
            let hits = selected.iter().filter(|&&b| b).count();
            if hits >= seeds || levels.len() + 1 == config.max_levels {
                let (p, gamma, cov) = conditional(&selected, m);
                levels.push(SubsetLevel {
                    threshold: 0.,
                    probability: p,
                    gamma,
                    cov,
                    acceptance,
                });
                // Remove unknowns only in the terminal indicator. They have
                // already been propagated as members of every enclosing set.
                for (flag, state) in selected.iter_mut().zip(&population) {
                    *flag &= !state.rank.censored();
                }
                let (confirmed, _, lower_cov) = conditional(&selected, m);
                let failures = selected.iter().filter(|&&b| b).count();
                let prefix = f64::exp(log_prefix);
                let log_ci = (hits > 0).then(|| {
                    let lo = log_prefix + confirmed.ln() - Z95 * (error_prefix + lower_cov);
                    let hi = log_prefix + p.ln() + Z95 * (error_prefix + cov);
                    [lo, hi.min(0.)]
                });
                let mut estimate = AuditEstimate {
                    p: prefix * confirmed,
                    log_ci,
                    total_failure_weight_mass: prefix * failures as f64,
                    censored_weight_mass: prefix * (hits - failures) as f64,
                    evaluations,
                    censored,
                    status: AuditStatus::Verified,
                };
                let veto = if hits < seeds {
                    Some(UnverifiedReason::LevelLimit)
                } else if self.veto == Some(Reason::UnsupportedDistribution) {
                    Some(UnverifiedReason::PilotVeto(Reason::UnsupportedDistribution))
                } else if failures < 50 || levels.iter().any(|l| l.acceptance == Some(0.)) {
                    Some(UnverifiedReason::InsufficientSupport)
                } else {
                    None
                };
                estimate.qualify(veto);
                return Ok(SubsetReport { estimate, levels });
            }

            let mut indices: Vec<_> = (0..n).collect();
            indices.select_nth_unstable_by(seeds - 1, |&i, &j| {
                population[j]
                    .rank
                    .partial_cmp(&population[i].rank)
                    .unwrap()
                    .then_with(|| i.cmp(&j))
            });
            indices.truncate(seeds);
            let cutoff = population[indices[seeds - 1]].rank;
            // Chain identifiers must not depend on the partition algorithm.
            indices.sort_unstable();
            selected.fill(false);
            for &i in &indices {
                selected[i] = true;
            }
            let (probability, gamma, cov) = conditional(&selected, m);
            levels.push(SubsetLevel {
                threshold: cutoff.margin,
                probability,
                gamma,
                cov,
                acceptance,
            });
            log_prefix += probability.ln();
            // The same seeds link adjacent levels. Use the conservative
            // first-order CoV bound (Au–Beck, eq. 34) in the log interval.
            error_prefix += cov;

            let stream = Counter::SUBSET + levels.len() as u64;
            let chains = BranchPool::map_sweep(
                seeds,
                config.workers,
                || Ok(()),
                |_, chain| {
                    Ok(run_chain(
                        &population[indices[chain]],
                        cutoff,
                        config.proposal_width,
                        |step| Counter::new(self.seed, stream, chain * CHAIN + step),
                        &oracle,
                    ))
                },
            )?;
            population.clear();
            let mut accepted = 0;
            for (states, count, unknown) in chains {
                accepted += count;
                censored += unknown;
                population.extend(states);
            }
            evaluations += n - seeds;
            acceptance = Some(accepted as f64 / (n - seeds) as f64);
        }
    }
}

#[test]
fn lag_correction_uses_only_within_chain_pairs() {
    // Four chains 1111, 1011, 0100, 0000 have p=1/2. Their joint success
    // rates at lags 1, 2 and 3 are 4/12, 3/8 and 2/4, respectively.
    let flags = *b"1111101101000000";
    let (p, gamma, cov) = conditional(&flags.map(|b| b == b'1'), 4);
    assert_eq!(p, 0.5);
    assert!((gamma - 1.5).abs() < 1e-14);
    assert!((cov - (2.5_f64 / 16.).sqrt()).abs() < 1e-14);
}
