//! Independent rare-event estimates for a finite sequence of Gaussian innovations.
//! A samples whole paths from a defensive mixture. B samples nominal continuations
//! from joint analog/digital checkpoints. Both use the same deterministic transition.
use crate::noise::{mix, normal};
use crate::sar_zoom::{SarZoomController, SarZoomSnapshot};
use crate::{error, PortableCheckpoint, Result, Simulator};

mod strongarm;
pub use strongarm::StrongArmSar;

/// Twenty independent run means give 19 degrees of freedom for each Student interval.
const RUNS: usize = 20;
const T95: f64 = 2.093_024_054;
const FLOOR: f64 = 1e-9;

#[derive(Clone, Debug)]
pub struct CoSimCheckpoint {
    analog: PortableCheckpoint,
    digital: SarZoomSnapshot,
}

impl CoSimCheckpoint {
    pub fn capture(sim: &Simulator, sar: &SarZoomController) -> Result<Self> {
        Ok(Self {
            analog: sim.checkpoint(&[])?,
            digital: sar.snapshot(),
        })
    }

    pub fn restore(&self, sim: &mut Simulator, sar: &mut SarZoomController) -> Result<()> {
        sim.resume(&self.analog)?;
        sar.restore(self.digital);
        Ok(())
    }
}

/// A terminal verdict must be determined by the simulated prefix. A continuing
/// path can be placed in either stratum without changing its probability mass.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Outcome {
    Continue { promising: bool },
    Failed,
    Safe,
}

#[derive(Clone, Debug)]
pub struct ProveConfig {
    pub seed: u64,
    /// IS draws and splitting population per independent run.
    pub population: usize,
    /// One mean vector per failure mode, one coordinate per stage. An
    /// unshifted N(0,I) component always receives 10% of proposal mass.
    pub shifts: Vec<Vec<f64>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Tier {
    /// Both estimates are at least 1e-6 and pass the overlap and ESS gates.
    Verified,
    /// Both estimates are at least 1e-9 and pass the overlap and ESS gates.
    CrossChecked,
    /// No publishable probability.
    Withheld,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum WithholdReason {
    BelowFloor,
    DisjointIntervals,
    LowEss,
    InvalidEstimate,
}

/// Only a deterministic failure can have a point interval at one.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QualifiedEstimate {
    probability: f64,
    ci95: Option<[f64; 2]>,
}

impl QualifiedEstimate {
    pub fn probability(&self) -> f64 {
        self.probability
    }
    pub fn ci95(&self) -> Option<[f64; 2]> {
        self.ci95
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Probability {
    Qualified {
        mixture: QualifiedEstimate,
        splitting: QualifiedEstimate,
    },
    Withheld(WithholdReason),
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ProveReport {
    tier: Tier,
    probability: Probability,
    ess_fraction: f64,
}

impl ProveReport {
    pub fn tier(&self) -> Tier {
        self.tier
    }
    pub fn probability(&self) -> Probability {
        self.probability
    }
    /// Kish ESS of the failure contributions w * 1_fail, divided by total draws.
    pub fn ess_fraction(&self) -> f64 {
        self.ess_fraction
    }
}

#[derive(Clone, Copy)]
struct Estimate {
    mean: f64,
    ci: [f64; 2],
}

impl Estimate {
    fn from_runs(samples: &[f64; RUNS]) -> Self {
        let mean = samples.iter().sum::<f64>() / RUNS as f64;
        let ss = samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>();
        let radius = T95 * (ss / (RUNS * (RUNS - 1)) as f64).sqrt();
        // For independent nonnegative run estimates with expectation p,
        // P(all runs >= 1) <= p^RUNS by Markov's inequality. Invert this
        // test at the lower 2.5% tail when the Student interval collapses.
        // Counting resampled descendants as independent would overstate n.
        let lower = if mean == 1. && mean - radius == 1. {
            0.025_f64.powf(1. / RUNS as f64)
        } else {
            (mean - radius).max(0.)
        };
        Self {
            mean,
            ci: [lower, (mean + radius).min(1.)],
        }
    }

    fn qualified(self) -> QualifiedEstimate {
        QualifiedEstimate {
            probability: self.mean,
            ci95: Some(self.ci),
        }
    }
}

fn qualify(a: Estimate, b: Estimate, ess: f64) -> ProveReport {
    let threshold = a.mean.min(b.mean);
    let reason = if ![a, b].iter().all(|x| {
        (0.0..=1.).contains(&x.mean)
            && (0.0..=x.mean).contains(&x.ci[0])
            && (x.mean..=1.).contains(&x.ci[1])
    }) || !(0.0..=1.).contains(&ess)
    {
        Some(WithholdReason::InvalidEstimate)
    } else if a.ci[0].min(b.ci[0]) < FLOOR {
        Some(WithholdReason::BelowFloor)
    } else if a.ci[1].min(b.ci[1]) <= a.ci[0].max(b.ci[0])
        && !(a.ci == [1., 1.] && b.ci == [1., 1.])
    {
        Some(WithholdReason::DisjointIntervals)
    } else if ess < 0.1 {
        Some(WithholdReason::LowEss)
    } else {
        None
    };
    if let Some(reason) = reason {
        return ProveReport {
            tier: Tier::Withheld,
            probability: Probability::Withheld(reason),
            ess_fraction: ess,
        };
    }
    ProveReport {
        tier: if threshold >= 1e-6 {
            Tier::Verified
        } else {
            Tier::CrossChecked
        },
        probability: Probability::Qualified {
            mixture: a.qualified(),
            splitting: b.qualified(),
        },
        ess_fraction: ess,
    }
}

struct Stream(u64);
impl Stream {
    fn key(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        mix(self.0)
    }
    fn uniform(&mut self) -> f64 {
        ((self.key() >> 12) as f64 + 0.5) / (1u64 << 52) as f64
    }
}

// q(z)/p(z) = 0.1 + sum_k 0.9/K * exp(mu_k.z - |mu_k|^2/2).
// Log-sum-exp keeps well-separated modes from overflowing the density ratio.
pub(crate) fn likelihood(z: &[f64], shifts: &[Vec<f64>]) -> f64 {
    // An unshifted prefix has exactly unit weight, including when several
    // proposal components differ only after the terminal strobe.
    if shifts.iter().all(|s| s[..z.len()].iter().all(|&m| m == 0.)) {
        return 1.;
    }
    let log_mass = (0.9 / shifts.len() as f64).ln();
    let mut log_ratio = 0.1_f64.ln();
    for shift in shifts {
        let term = log_mass
            + z.iter()
                .zip(shift)
                .map(|(&x, &m)| m * (x - 0.5 * m))
                .sum::<f64>();
        let max = term.max(log_ratio);
        log_ratio = max + (-(term - log_ratio).abs()).exp().ln_1p();
    }
    (-log_ratio).exp()
}

type Transition<'a> =
    dyn Fn(&mut Simulator, &mut SarZoomController, usize, f64) -> Result<Outcome> + 'a;

struct Experiment<'a> {
    sim: Simulator,
    sar: SarZoomController,
    root: CoSimCheckpoint,
    advance: &'a Transition<'a>,
    stages: usize,
}

impl Experiment<'_> {
    fn step(&mut self, stage: usize, z: f64, rng: &mut Stream) -> Result<Outcome> {
        // Fork future innovations while preserving a partially consumed noise
        // cell. Restore the base seed before portable compatibility checks.
        let base = self.sim.config.white_noise_seed;
        self.sim
            .set_continuation_seed(base.map(|seed| mix(seed ^ rng.key())));
        let result = (self.advance)(&mut self.sim, &mut self.sar, stage, z);
        self.sim.set_continuation_seed(base);
        let outcome = result?;
        if stage + 1 == self.stages && matches!(outcome, Outcome::Continue { .. }) {
            return Err(error("prove path has no final verdict"));
        }
        Ok(outcome)
    }

    fn mixture(&mut self, cfg: &ProveConfig, rng: &mut Stream) -> Result<(f64, f64)> {
        let mut sum = 0.;
        let mut squares = 0.;
        let mut path = vec![0.; self.stages];
        for _ in 0..cfg.population {
            self.root.restore(&mut self.sim, &mut self.sar)?;
            let shifted = rng.uniform() >= 0.1;
            let k = (rng.uniform() * cfg.shifts.len() as f64) as usize;
            for (z, &m) in path.iter_mut().zip(&cfg.shifts[k]) {
                *z = normal(rng.key()) + if shifted { m } else { 0. };
            }
            for (stage, &z) in path.iter().enumerate() {
                match self.step(stage, z, rng)? {
                    Outcome::Continue { .. } => continue,
                    Outcome::Failed => {
                        let w = likelihood(&path[..=stage], &cfg.shifts);
                        sum += w;
                        squares += w * w;
                    }
                    Outcome::Safe => (),
                }
                break;
            }
        }
        Ok((sum, squares))
    }

    fn split(&mut self, population: usize, rng: &mut Stream) -> Result<f64> {
        // Within each stratum all children have equal mass. Systematic
        // resampling chooses parents proportional to their incoming mass.
        let mut strata = [vec![(self.root.clone(), 1.)], vec![]];
        let mut failure_mass = 0.;
        let mut all_failed = true;
        for stage in 0..self.stages {
            let occupied = strata.iter().filter(|s| !s.is_empty()).count();
            if occupied == 0 {
                break;
            }
            let mut next = [vec![], vec![]];
            for (bin, parents) in strata.iter().enumerate().filter(|(_, p)| !p.is_empty()) {
                let n = population / occupied + usize::from(bin < population % occupied);
                let mass = parents.iter().map(|(_, w)| w).sum::<f64>();
                let weight = mass / n as f64;
                let offset = rng.uniform();
                let mut index = 0;
                let mut cumulative = parents[0].1;
                for i in 0..n {
                    let target = (i as f64 + offset) * weight;
                    while target >= cumulative && index + 1 < parents.len() {
                        index += 1;
                        cumulative += parents[index].1;
                    }
                    parents[index].0.restore(&mut self.sim, &mut self.sar)?;
                    let z = normal(rng.key());
                    match self.step(stage, z, rng)? {
                        Outcome::Failed => failure_mass += weight,
                        Outcome::Safe => all_failed = false,
                        Outcome::Continue { promising } => {
                            next[usize::from(promising)]
                                .push((CoSimCheckpoint::capture(&self.sim, &self.sar)?, weight));
                        }
                    }
                }
            }
            strata = next;
        }
        // Resampling preserves total mass. Adding e.g. seven 1/7 weights
        // can otherwise move an all-failure run below the endpoint.
        Ok(if all_failed { 1. } else { failure_mass.min(1.) })
    }
}

/// Run both estimators from the same accepted state on a private worker. Each
/// transition consumes one independent standard normal under the nominal law.
/// Keep all evolving model state in the simulator and SAR controller. When
/// transient noise is enabled, future innovations are independent for each
/// continuation. A held noise cell and its flicker history belong to the prefix.
pub fn prove(
    sim: &Simulator,
    sar: &SarZoomController,
    cfg: &ProveConfig,
    advance: impl Fn(&mut Simulator, &mut SarZoomController, usize, f64) -> Result<Outcome>,
) -> Result<ProveReport> {
    run_experiment(sim, sar, cfg, false, &advance)
}

fn run_experiment(
    sim: &Simulator,
    sar: &SarZoomController,
    cfg: &ProveConfig,
    deterministic: bool,
    advance: &Transition<'_>,
) -> Result<ProveReport> {
    let stages = cfg.shifts.first().map_or(0, Vec::len);
    if stages == 0
        || cfg.population < 2
        || cfg.population.checked_mul(RUNS).is_none()
        || cfg
            .shifts
            .iter()
            .any(|s| s.len() != stages || !s.iter().map(|x| x * x).sum::<f64>().is_finite())
    {
        return Err(error("invalid prove population or Gaussian shift vectors"));
    }
    let root = CoSimCheckpoint::capture(sim, sar)?;
    let mut run = Experiment {
        sim: sim.worker_clone(&root.analog)?,
        sar: SarZoomController::from_snapshot(root.digital),
        root,
        stages,
        advance,
    };
    if deterministic {
        // The comparator has neither input offsets nor device noise.
        // A single unperturbed trajectory determines the verdict.
        let mut rng = Stream(cfg.seed);
        for stage in 0..stages {
            let mean = match run.step(stage, 0., &mut rng)? {
                Outcome::Continue { .. } => continue,
                Outcome::Failed => 1.,
                Outcome::Safe => 0.,
            };
            let exact = Estimate {
                mean,
                ci: [mean; 2],
            };
            return Ok(qualify(exact, exact, mean));
        }
        return Err(error("prove path has no final verdict"));
    }
    let mut a = [0.; RUNS];
    let mut b = [0.; RUNS];
    let mut sum = 0.;
    let mut squares = 0.;
    for i in 0..RUNS {
        let key = |domain| Stream(mix(cfg.seed ^ mix(2 * i as u64 + domain)));
        let (w, w2) = run.mixture(cfg, &mut key(0))?;
        sum += w;
        squares += w2;
        a[i] = w / cfg.population as f64;
        b[i] = run.split(cfg.population, &mut key(1))?;
    }
    let ess = if squares == 0. {
        0.
    } else {
        (sum * sum / squares / (RUNS * cfg.population) as f64).min(1.)
    };
    Ok(qualify(
        Estimate::from_runs(&a),
        Estimate::from_runs(&b),
        ess,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn exact(mean: f64) -> Estimate {
        Estimate {
            mean,
            ci: [mean; 2],
        }
    }

    #[test]
    fn sampled_gaussian_all_hits_have_a_nontrivial_interval() -> Result<()> {
        let circuit = crate::parse_netlist("R1 n 0 1")?;
        let sar = SarZoomController::new(Default::default(), 0.6)?;
        let cfg = ProveConfig {
            seed: 295027,
            population: 4,
            shifts: vec![vec![0.]],
        };
        let run = |osdi_workers| {
            let config = crate::Config {
                osdi_workers,
                ..Default::default()
            };
            let sim = Simulator::new(circuit.clone(), config, vec![], true)?;
            prove(&sim, &sar, &cfg, |_, _, _, z| {
                Ok(if z < 1.5 {
                    Outcome::Failed
                } else {
                    Outcome::Safe
                })
            })
        };
        let report = run(1)?;
        assert_eq!(report, run(20)?);
        let Probability::Qualified { mixture, splitting } = report.probability() else {
            panic!("{report:?}");
        };
        for estimate in [mixture, splitting] {
            assert_eq!(estimate.probability(), 1.);
            let [lo, hi] = estimate.ci95().unwrap();
            assert!(lo > 0. && lo < 0.933193 && hi == 1.);
        }
        Ok(())
    }

    #[test]
    fn publication_boundaries_are_inclusive_and_both_estimators_must_qualify() {
        for (p, tier) in [
            (1e-6, Tier::Verified),
            (1e-6_f64.next_down(), Tier::CrossChecked),
            (1e-9, Tier::CrossChecked),
            (1e-9_f64.next_down(), Tier::Withheld),
            (1e-12, Tier::Withheld),
            (0., Tier::Withheld),
        ] {
            let estimate = Estimate {
                mean: p,
                ci: [p, p.next_up()],
            };
            let report = qualify(estimate, estimate, 0.1);
            assert_eq!(report.tier(), tier);
            if tier == Tier::Withheld {
                assert_eq!(
                    report.probability,
                    Probability::Withheld(WithholdReason::BelowFloor)
                );
            }
        }
        let low = Estimate {
            mean: FLOOR,
            ci: [1e-12, 1e-6],
        };
        let report = qualify(exact(1e-6), low, 1.);
        assert_eq!(
            report.probability(),
            Probability::Withheld(WithholdReason::BelowFloor)
        );

        // One hit in 320 nominal paths gives B a zero lower bound even though
        // its interval contains all of the much smaller mixture interval.
        let mut runs = [0.; RUNS];
        runs[0] = 1. / 16.;
        let one_hit = Estimate::from_runs(&runs);
        let mixture = Estimate {
            mean: 3e-7,
            ci: [2e-7, 4e-7],
        };
        assert_eq!(one_hit.ci[0], 0.);
        for (a, b) in [(mixture, one_hit), (one_hit, mixture)] {
            assert_eq!(qualify(a, b, 1.).tier(), Tier::Withheld);
        }
        let touching = Estimate {
            mean: 5e-7,
            ci: [4e-7, 6e-7],
        };
        assert_eq!(
            qualify(mixture, touching, 1.).probability(),
            Probability::Withheld(WithholdReason::DisjointIntervals)
        );
        for (a, b, ess, reason) in [
            (
                exact(1e-3),
                exact(1e-2),
                1.,
                WithholdReason::DisjointIntervals,
            ),
            (
                mixture,
                mixture,
                0.1_f64.next_down(),
                WithholdReason::LowEss,
            ),
            (exact(f64::NAN), low, 1., WithholdReason::InvalidEstimate),
            (low, exact(1e-12), 1., WithholdReason::BelowFloor),
        ] {
            let report = qualify(a, b, ess);
            assert_eq!(report.tier(), Tier::Withheld);
            assert_eq!(report.probability, Probability::Withheld(reason));
        }
    }

    #[test]
    fn only_matching_unit_intervals_bypass_positive_width_overlap() {
        let unit = exact(1.);
        let near = Estimate {
            mean: 0.99,
            ci: [0.98, 1.],
        };
        for (a, b) in [(unit, near), (near, unit), (exact(0.5), exact(0.5))] {
            assert_eq!(
                qualify(a, b, 1.).probability(),
                Probability::Withheld(WithholdReason::DisjointIntervals)
            );
        }
        assert_eq!(
            qualify(unit, unit, 0.09).probability(),
            Probability::Withheld(WithholdReason::LowEss)
        );
    }

    #[test]
    fn likelihood_includes_all_modes_and_marginalizes_unused_coordinates() {
        let shifts = vec![vec![-3., -1000.], vec![2., 1000.]];
        let denominator = 0.1 + 0.45 * ((-7.5_f64).exp() + (0_f64).exp());
        assert!((likelihood(&[1.], &shifts) * denominator - 1.).abs() < 1e-14);
        assert_eq!(likelihood(&[1., 1000.], &shifts), 0.);
    }
}
