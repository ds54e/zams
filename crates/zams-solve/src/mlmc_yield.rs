//! Giles multilevel Monte Carlo for a fixed finest transient model.
//!
//! Conditional on the pilot, counts are fixed and the fresh level means
//! are independent. With `D₀ = Y₀` and `Dₗ = Yₗ − Yₗ₋₁` on a common draw,
//! `E[sum mean(Dₗ) | pilot] = E[Y_L]` by cancellation. The conditional
//! variance is `sum Var(Dₗ)/Nₗ`. Replacing each variance by its unbiased
//! sample estimate also works after averaging over pilots, since the
//! conditional mean is constant. The finest model's discretization error
//! relative to continuous time remains outside this estimate.

pub use crate::mfmc::Evaluation;
use crate::{batched_mc::perturbations, error, BranchPool, Result};
#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps its portable SHA-256 module private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

/// Both limits must be positive and non-increasing from coarse to fine.
/// At least one must tighten at each refinement.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Level {
    pub max_step: f64,
    pub rtol: f64,
}

#[derive(Clone, Copy, Debug)]
pub enum Target {
    /// Total work including all pilot solves. Counts use pilot mean costs,
    /// so draw-dependent costs can change realized work.
    Budget(f64),
    /// Target sampling RMSE in units of the measurement, planned using
    /// pilot variances. This is not a bound on the realized error.
    Rmse(f64),
}

#[derive(Clone, Copy, Debug)]
pub struct MlmcConfig {
    pub seed: u64,
    /// Independent planning draws per level, at least four.
    pub pilot_n: usize,
    pub target: Target,
    pub workers: usize,
}

/// Statistics of Y₀ or of the *paired difference* at a correction level.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct SampleStats {
    pub samples: usize,
    pub mean: f64,
    /// Sample variance with denominator n − 1.
    pub variance: f64,
    /// Total measured work, including both solves of each pair.
    pub cost: f64,
}

impl SampleStats {
    pub fn mean_cost(&self) -> f64 {
        self.cost / self.samples as f64
    }

    pub fn mean_variance(&self) -> f64 {
        self.variance / self.samples as f64
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LevelReport {
    pub level: Level,
    pub pilot: SampleStats,
    pub main: SampleStats,
}

#[derive(Clone, Debug, PartialEq)]
pub struct MlmcReport {
    /// In coarse-to-fine order. Each main sample count is fixed by the pilot.
    pub levels: Vec<LevelReport>,
    pub mean: f64,
    /// Estimated variance of the telescoping mean.
    pub variance: f64,
    pub standard_error: f64,
    /// Welch–Satterthwaite degrees of freedom, absent at zero variance.
    pub degrees_of_freedom: Option<f64>,
    /// Approximate two-sided 95% Student interval. A point interval means
    /// no variation was observed. Rare events can be missed altogether.
    pub ci95: [f64; 2],
    pub pilot_cost: f64,
    pub total_cost: f64,
}

impl MlmcReport {
    /// SHA-256 of the ordered report, including all floating-point bits and
    /// allocation counts, independent of the worker budget.
    pub fn sha256(&self) -> String {
        portable_sha::hex(&portable_sha::sha256_bytes(&self.encoded()))
    }

    fn encoded(&self) -> Vec<u8> {
        let mut bytes = b"zams.mlmc_yield/1".to_vec();
        bytes.extend((self.levels.len() as u64).to_le_bytes());
        for l in &self.levels {
            bytes.extend(l.level.max_step.to_le_bytes());
            bytes.extend(l.level.rtol.to_le_bytes());
            for stats in [l.pilot, l.main] {
                bytes.extend((stats.samples as u64).to_le_bytes());
                for x in [stats.mean, stats.variance, stats.cost] {
                    bytes.extend(x.to_le_bytes());
                }
            }
        }
        // Zero cannot be a valid degree of freedom.
        for x in [
            self.mean,
            self.variance,
            self.standard_error,
            self.degrees_of_freedom.unwrap_or(0.),
            self.ci95[0],
            self.ci95[1],
            self.pilot_cost,
            self.total_cost,
        ] {
            bytes.extend(x.to_le_bytes());
        }
        bytes
    }
}

#[derive(Clone, Copy, Debug)]
enum Phase {
    Pilot = 0,
    Main = 1,
}

fn positive(x: f64) -> bool {
    x.is_finite() && x > 0.
}

impl MlmcConfig {
    pub fn new(pilot_n: usize, target: Target) -> Self {
        Self {
            seed: 0,
            pilot_n,
            target,
            workers: 1,
        }
    }

    /// Estimate a finest-level mean from two or more ordered levels.
    /// Return a pass indicator (0 or 1) for yield, or a power of a measurement
    /// for a raw moment. Apply the same observable separately at every fidelity.
    /// Yield estimates are left unclipped to preserve the telescoping identity.
    ///
    /// The callback receives the model limits, absolute Philox sample ID
    /// and independent Gaussian perturbations with standard deviations
    /// `sigma`. Both sides of a correction receive the same ID and slice.
    /// Use the same deterministic model at a given fidelity in both phases
    /// and all pairs. Report positive work (e.g. accepted steps) per solve.
    /// Propagate missing measurements and solve failures without resampling.
    /// Each phase supports up to `u32::MAX` draws per level. Even a zero
    /// pilot variance retains two fresh samples for the corresponding term.
    pub fn estimate(
        &self,
        levels: &[Level],
        sigma: &[f64],
        evaluate: impl Fn(Level, u64, &[f64]) -> Result<Evaluation> + Sync,
    ) -> Result<MlmcReport> {
        if self.workers == 0 || !(4..=u32::MAX as usize).contains(&self.pilot_n) {
            return Err(error("invalid MLMC worker or pilot count"));
        }
        if !(2..=1 << 31).contains(&levels.len())
            || levels
                .iter()
                .any(|l| !positive(l.max_step) || !positive(l.rtol))
            || levels
                .windows(2)
                .any(|p| p[1].max_step > p[0].max_step || p[1].rtol > p[0].rtol || p[0] == p[1])
        {
            return Err(error("MLMC needs distinct, ordered coarse-to-fine levels"));
        }
        match self.target {
            Target::Budget(b) if !positive(b) => return Err(error("invalid MLMC budget")),
            Target::Rmse(e) if !positive(e) || !positive(e * e) => {
                return Err(error("invalid MLMC target RMSE"));
            }
            _ => {}
        }

        let sample = |phase: Phase, l: usize, n: usize| {
            // Disjoint Philox counter fields: 31 level bits, one phase bit
            // and 32 bits for the index. The block half remains available
            // to perturbations for arbitrarily many parameter coordinates.
            let prefix = ((l as u64) << 33) | ((phase as u64) << 32);
            let draw = |i: usize| {
                let id = prefix | i as u64;
                let theta = perturbations(self.seed, id, sigma)?;
                let solve = |model: usize| {
                    let row = evaluate(levels[model], id, &theta).map_err(|e| {
                        error(format!(
                            "MLMC {phase:?} level {l} sample {i} model {model}: {e}"
                        ))
                    })?;
                    if !row.value.is_finite() || !positive(row.cost) {
                        return Err(error(format!(
                            "invalid MLMC {phase:?} level {l} sample {i} model {model}"
                        )));
                    }
                    Ok(row)
                };
                let mut row = solve(l)?;
                if l > 0 {
                    let coarse = solve(l - 1)?;
                    row.value -= coarse.value;
                    row.cost += coarse.cost;
                }
                Ok(row)
            };
            sample_stats(n, self.workers, draw)
        };

        let pilot = (0..levels.len())
            .map(|l| sample(Phase::Pilot, l, self.pilot_n))
            .collect::<Result<Vec<_>>>()?;
        let pilot_cost = pilot.iter().map(|p| p.cost).sum::<f64>();
        if !positive(pilot_cost) {
            return Err(error("non-finite MLMC pilot cost"));
        }
        let counts = allocate(&pilot, pilot_cost, self.target)?;
        let mut reports = Vec::with_capacity(levels.len());
        for (l, samples) in counts.into_iter().enumerate() {
            reports.push(LevelReport {
                level: levels[l],
                pilot: pilot[l],
                main: sample(Phase::Main, l, samples)?,
            });
        }
        summarize(reports, pilot_cost)
    }
}

fn sample_stats(
    samples: usize,
    workers: usize,
    draw: impl Fn(usize) -> Result<Evaluation> + Sync,
) -> Result<SampleStats> {
    // Bound storage even for large yield sweeps. Welford updates follow
    // absolute sample order regardless of which lane finished first.
    const BATCH: usize = 8192;
    let (mut origin, mut mean, mut m2, mut cost) = (0., 0., 0., 0.);
    for start in (0..samples).step_by(BATCH) {
        let rows = BranchPool::map_sweep(
            BATCH.min(samples - start),
            workers,
            || Ok(()),
            |_, i| draw(start + i),
        )?;
        for (i, row) in rows.into_iter().enumerate() {
            // Shift first so a large DC offset cannot round away mean updates.
            let n = start + i + 1;
            if n == 1 {
                origin = row.value;
            }
            let x = row.value - origin;
            let delta = x - mean;
            mean += delta / n as f64;
            m2 += delta * (x - mean);
            cost += row.cost;
        }
        if !(origin + mean).is_finite() || !m2.is_finite() || m2 < 0. || !positive(cost) {
            return Err(error("invalid MLMC sample statistics"));
        }
    }
    Ok(SampleStats {
        samples,
        mean: origin + mean,
        variance: m2 / (samples - 1) as f64,
        cost,
    })
}

// Giles/Neyman allocation N_l = k sqrt(V_l / C_l). On the free levels,
// k = available work / sum sqrt(VC) or sum sqrt(VC) / available variance.
// Pin binding two-draw floors and re-solve before integer rounding.
fn allocate(pilot: &[SampleStats], pilot_cost: f64, target: Target) -> Result<Vec<usize>> {
    let mut remaining = match target {
        Target::Budget(b) => {
            let minimum = pilot.iter().map(|p| 2. * p.mean_cost()).sum::<f64>();
            if b - pilot_cost < minimum {
                return Err(error(
                    "MLMC needs two fresh draws per level after the pilot",
                ));
            }
            b - pilot_cost
        }
        Target::Rmse(e) => e * e,
    };
    let mut counts = vec![0; pilot.len()];
    loop {
        let weight = pilot
            .iter()
            .zip(&counts)
            .filter(|(_, n)| **n == 0)
            .map(|(p, _)| p.variance.sqrt() * p.mean_cost().sqrt())
            .sum::<f64>();
        if weight == 0. {
            counts.fill(2);
            return Ok(counts);
        }
        let scale = match target {
            Target::Budget(_) => remaining / weight,
            Target::Rmse(_) => weight / remaining,
        };
        if !positive(weight) || !positive(scale) {
            return Err(error("unrepresentable MLMC allocation"));
        }
        let optimal = |p: &SampleStats| scale * (p.variance.sqrt() / p.mean_cost().sqrt());
        let mut pinned = false;
        for (p, n) in pilot.iter().zip(&mut counts) {
            if *n == 0 && optimal(p) < 2. {
                *n = 2;
                remaining -= match target {
                    Target::Budget(_) => 2. * p.mean_cost(),
                    Target::Rmse(_) => p.variance / 2.,
                };
                pinned = true;
            }
        }
        if pinned {
            continue;
        }
        for (p, n) in pilot.iter().zip(&mut counts) {
            if *n == 0 {
                let count = match target {
                    Target::Budget(_) => optimal(p).floor(),
                    Target::Rmse(_) => optimal(p).ceil(),
                };
                if !(2. ..=u32::MAX as f64).contains(&count) {
                    return Err(error("MLMC sample count out of range"));
                }
                *n = count as usize;
            }
        }
        return Ok(counts);
    }
}

fn summarize(levels: Vec<LevelReport>, pilot_cost: f64) -> Result<MlmcReport> {
    let mean = levels.iter().map(|l| l.main.mean).sum::<f64>();
    let total_cost = pilot_cost + levels.iter().map(|l| l.main.cost).sum::<f64>();
    let variance = levels.iter().map(|l| l.main.mean_variance()).sum::<f64>();
    if !mean.is_finite() || !total_cost.is_finite() || !variance.is_finite() {
        return Err(error("non-finite MLMC estimate"));
    }
    let standard_error = variance.sqrt();
    let degrees_of_freedom = (variance > 0.).then(|| {
        // Normalize before squaring for measurements in small SI units.
        let inverse_df = levels
            .iter()
            .map(|l| {
                let fraction = l.main.mean_variance() / variance;
                fraction * fraction / (l.main.samples - 1) as f64
            })
            .sum::<f64>();
        1. / inverse_df
    });
    let radius = degrees_of_freedom.map_or(0., student_t_975) * standard_error;
    let ci95 = [mean - radius, mean + radius];
    if ci95.iter().any(|x| !x.is_finite()) {
        return Err(error("non-finite MLMC interval"));
    }
    Ok(MlmcReport {
        levels,
        mean,
        variance,
        standard_error,
        degrees_of_freedom,
        ci95,
        pilot_cost,
        total_cost,
    })
}

// Invert the Student tail without rounding fractional degrees of freedom.
// Substitute x = t + exp(u) in the unnormalized integral from t to infinity.
// The integrand decays at least exponentially on both ends for df >= 1.
// On the log grid [-36, 36] the common mesh width and density normalizer
// cancel in tail(t) / tail(0). The df=1 (Cauchy) quantile is below 13.
fn student_t_975(df: f64) -> f64 {
    let grid: [f64; 433] = std::array::from_fn(|i| (i as f64 / 6. - 36.).exp());
    let tail = |t: f64| {
        grid.iter()
            .map(|&u| {
                let x = t + u;
                u * (-0.5 * (df + 1.) * (x * x / df).ln_1p()).exp()
            })
            .sum::<f64>()
    };
    let target = 0.05 * tail(0.);
    let (mut lo, mut hi) = (0., 13.);
    for _ in 0..48 {
        let mid = 0.5 * (lo + hi);
        if tail(mid) > target {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config, Method, Mos1, MosType, Simulator, Source, GROUND};

    const LEVELS: [Level; 3] = [
        Level {
            max_step: 40e-12,
            rtol: 1e-5,
        },
        Level {
            max_step: 10e-12,
            rtol: 1e-6,
        },
        Level {
            max_step: 2.5e-12,
            rtol: 1e-7,
        },
    ];
    const SIGMA: [f64; 5] = [0.03, 0.02, 0.02, 0.02, 0.02];

    // Two loaded CMOS inverters, one perturbed supply and four independent
    // threshold mismatches. Stop when both requested measurements are known.
    fn inverter(level: Level, x: &[f64]) -> Result<[Evaluation; 2]> {
        let mut b = CircuitBuilder::new();
        let [vdd, input, mid, out] = ["vdd", "in", "mid", "out"].map(|s| b.node(s));
        let supply = 1.1 + x[0];
        let rise = 80e-12;
        b.voltage(vdd, GROUND, Source::Dc(supply));
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (rise, supply)]));
        for ((gate, drain), dv) in [(input, mid), (mid, out)]
            .into_iter()
            .zip(x[1..].as_chunks::<2>().0)
        {
            let mut n = Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND);
            let mut p = Mos1::new(MosType::Pmos, drain, gate, vdd, vdd);
            n.vth += dv[0];
            p.vth += dv[1];
            b.mos1(n);
            b.mos1(p);
            b.capacitor(drain, GROUND, 30e-15);
        }
        let config = Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: level.max_step,
            max_step: level.max_step,
            rtol: level.rtol,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        let (mut delay, mut voltage) = (None, None);
        let sample_time = 680e-12;
        let stop = 2e-9;
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            if delay.is_none() && sim.voltage(out) >= 0.5 * supply {
                let mut crossing = step.polynomial(out);
                crossing.c -= 0.5 * supply;
                let u = crossing
                    .roots()
                    .into_iter()
                    .next()
                    .ok_or_else(|| error("missing CMOS output crossing"))?;
                delay = Some(step.time_at(u) - 0.5 * rise);
            }
            if voltage.is_none() && step.end >= sample_time {
                voltage =
                    Some(step.node_at(out, (sample_time - step.start) / (step.end - step.start)));
            }
            if let (Some(d), Some(v)) = (delay, voltage) {
                let cost = sim.stats.accepted as f64;
                return Ok([d, v].map(|value| Evaluation { value, cost }));
            }
            sim.recycle_step(step);
        }
        Err(error("CMOS chain did not switch"))
    }

    #[test]
    fn inverter_means_variance_decay_work_and_coverage() -> Result<()> {
        const REFERENCE: usize = 4096;
        const TRIALS: usize = 128;
        let plain = BranchPool::map_sweep(
            REFERENCE,
            8,
            || Ok(()),
            |_, i| inverter(LEVELS[2], &perturbations(9001, i as u64, &SIGMA)?),
        )?;
        for (k, name) in ["delay (s)", "V(out) (V)"].into_iter().enumerate() {
            let reference = sample_stats(REFERENCE, 1, |i| Ok(plain[i][k]))?;
            let run =
                |seed, workers, pilot_n, budget| {
                    MlmcConfig {
                        seed,
                        workers,
                        ..MlmcConfig::new(pilot_n, Target::Budget(budget))
                    }
                    .estimate(&LEVELS, &SIGMA, |level, _, x| Ok(inverter(level, x)?[k]))
                };
            let report = run(2026, 4, 48, 80_000.)?;
            let levels: [LevelReport; 3] = report.levels[..].try_into().unwrap();
            let pilot = levels.map(|l| l.pilot.variance);
            let main = levels.map(|l| l.main.variance);
            let counts = levels.map(|l| l.main.samples);
            // The independent fine sample supplies *both* plain MC factors.
            // Compare at equal SE, charging all pilot and paired steps.
            let equal_se_work = reference.variance / report.variance * reference.mean_cost();
            let gain = equal_se_work / report.total_cost;
            eprintln!(
                "{name} fine seed 9001 n={REFERENCE} mean={:.7e} SE={:.3e}, \
                 MLMC seed 2026 n={counts:?} mean={:.7e} SE={:.3e}, \
                 pilot V={pilot:?} main V={main:?}, steps={} (pilot {}), \
                 plain at equal SE={equal_se_work:.0}, gain={gain:.2}x",
                reference.mean,
                reference.mean_variance().sqrt(),
                report.mean,
                report.standard_error,
                report.total_cost,
                report.pilot_cost
            );
            for v in [pilot, main] {
                assert!(v[2] > 0. && v[2] < 0.1 * v[1] && v[1] < 0.1 * v[0]);
            }
            assert!(gain >= 4.);
            let [base, first, second] = levels;
            let sum = base.main.mean + first.main.mean + second.main.mean;
            assert_eq!(sum, report.mean);
            assert!(
                (sum - reference.mean).abs()
                    < 3. * (reference.mean_variance() + report.variance).sqrt()
            );

            let trials =
                BranchPool::map_sweep(TRIALS, 8, || Ok(()), |_, i| run(i as u64, 1, 4, 6000.))?;
            let covered = trials
                .iter()
                .filter(|r| r.ci95[0] <= reference.mean && reference.mean <= r.ci95[1])
                .count();
            let means = sample_stats(TRIALS, 1, |i| {
                Ok(Evaluation {
                    value: trials[i].mean,
                    cost: trials[i].total_cost,
                })
            })?;
            let predicted = trials.iter().map(|t| t.variance).sum::<f64>() / TRIALS as f64;
            let bias = means.mean - reference.mean;
            let se = (means.mean_variance() + reference.mean_variance()).sqrt();
            // Repeat the comparison using only empirical variances and
            // average measured work, independent of the reported MLMC SE.
            let observed_gain =
                reference.variance * reference.mean_cost() / (means.variance * means.mean_cost());
            eprintln!(
                "{name} seeds 0..{TRIALS} bias={bias:.3e} combined SE={se:.3e}, \
                 variance observed/predicted={:.3}, CI coverage={covered}/{TRIALS}, \
                 observed gain={observed_gain:.2}x",
                means.variance / predicted
            );
            assert!(observed_gain >= 4.);
            assert!(bias.abs() < 3. * se);
            assert!((0.6..1.4).contains(&(means.variance / predicted)));
            assert!((0.89..0.99).contains(&(covered as f64 / TRIALS as f64)));
        }
        Ok(())
    }

    #[test]
    fn inverter_one_and_four_workers_match_bit_for_bit() -> Result<()> {
        let run = |workers| {
            MlmcConfig {
                seed: 217,
                workers,
                ..MlmcConfig::new(12, Target::Rmse(2e-12))
            }
            .estimate(&LEVELS, &SIGMA, |level, _, x| Ok(inverter(level, x)?[0]))
        };
        let one = run(1)?;
        let four = run(4)?;
        eprintln!("CMOS delay seed 217, 1T vs 4T, SHA-256 {}", one.sha256());
        // Include signed zeros as well as equality of all public fields.
        assert_eq!(one, four);
        assert_eq!(one.encoded(), four.encoded());
        assert_eq!(one.sha256(), four.sha256());
        Ok(())
    }

    #[test]
    fn giles_counts_round_in_the_safe_direction_and_rebalance_floors() -> Result<()> {
        // sqrt(VC) = 4 at each level, sqrt(V/C) = [4, 1, 1/4].
        let pilot = [(16., 1.), (4., 4.), (1., 16.)].map(|(variance, c)| SampleStats {
            samples: 4,
            mean: 0.,
            variance,
            cost: 4. * c,
        });
        let plan = |target| allocate(&pilot, 84., target);
        assert_eq!(plan(Target::Budget(276.))?, [64, 16, 4]);
        assert_eq!(plan(Target::Budget(128.))?, [4, 2, 2]);
        assert!(plan(Target::Budget(125.)).is_err());
        assert_eq!(plan(Target::Rmse(0.7))?, [98, 25, 7]);
        assert_eq!(plan(Target::Rmse(2.))?, [10, 3, 2]);
        assert!(plan(Target::Rmse(1e-12)).is_err());
        Ok(())
    }

    #[test]
    fn philox_ids_couple_only_the_two_solves_of_each_pair() -> Result<()> {
        use std::{collections::BTreeMap, sync::Mutex};
        let visits = Mutex::new(BTreeMap::<u64, Vec<usize>>::new());
        let seed = u64::MAX;
        let config = MlmcConfig {
            seed,
            workers: 4,
            ..MlmcConfig::new(8, Target::Budget(1000.))
        };
        let report = config.estimate(&LEVELS, &SIGMA, |level, id, x| {
            let model = LEVELS.iter().position(|&l| l == level).unwrap();
            visits.lock().unwrap().entry(id).or_default().push(model);
            assert_eq!(x, perturbations(seed, id, &SIGMA)?);
            // Give the pilot deliberately incompatible means to expose leakage.
            let value = if id & (1 << 32) == 0 {
                (1000. + x[0]) * (model + 1) as f64
            } else {
                [5., 1., 3.][model]
            };
            Ok(Evaluation {
                value,
                cost: [1., 3., 13.][model],
            })
        })?;
        let mut visits = visits.into_inner().unwrap();
        for (l, result) in report.levels.iter().enumerate() {
            for (phase, stats) in [result.pilot, result.main].into_iter().enumerate() {
                assert_eq!(stats.mean_cost(), [1., 4., 16.][l]);
                for i in 0..stats.samples {
                    let id = (((2 * l + phase) as u64) << 32) + i as u64;
                    let solves = visits.remove(&id).unwrap();
                    assert_eq!(solves, if l == 0 { vec![0] } else { vec![l, l - 1] });
                }
            }
        }
        assert!(visits.is_empty());
        assert_eq!(report.mean, 3.);
        assert_eq!(report.variance, 0.);
        assert_eq!(report.degrees_of_freedom, None);
        assert_eq!(report.ci95, [3., 3.]);
        assert!(report.total_cost <= 1000.);
        Ok(())
    }

    #[test]
    fn exact_yield_and_second_moment_over_every_independent_main_draw() -> Result<()> {
        // The entire main sample space consists of six independent fair
        // signs (two per level). Use large, oppositely signed corrections
        // so that clipping a yield estimate would break the variance test.
        let config = MlmcConfig::new(4, Target::Budget(30.));
        for (moment, truth, variance) in [(false, 0.5, 1.125), (true, 5., 12.)] {
            let (mut mean, mut mse, mut estimated) = (0., 0., 0.);
            for bits in 0..64_u64 {
                let report = config.estimate(&LEVELS, &[], |level, id, _| {
                    let model = LEVELS.iter().position(|&l| l == level).unwrap();
                    let index = id & u32::MAX as u64;
                    let bit = if id & (1 << 32) == 0 {
                        index % 2
                    } else {
                        (bits >> (2 * (id >> 33) + index)) & 1
                    };
                    let sign: f64 = if bit == 0 { -1. } else { 1. };
                    let value = if moment {
                        [-1. + sign, 1. + sign, 2. + sign][model].powi(2)
                    } else {
                        f64::from([sign, -sign, sign][model] > 0.)
                    };
                    Ok(Evaluation { value, cost: 1. })
                })?;
                assert!(report.levels.iter().all(|l| l.main.samples == 2));
                mean += report.mean / 64.;
                mse += (report.mean - truth).powi(2) / 64.;
                estimated += report.variance / 64.;
            }
            assert_eq!(mean, truth);
            assert_eq!(mse, variance);
            assert_eq!(estimated, mse);
        }
        Ok(())
    }

    #[test]
    fn adaptive_coverage_against_known_gaussian_mean() -> Result<()> {
        // Y(h) = h + (1 - h/16) Z. The finest mean is exactly 1 and
        // the four independent terms have standard deviations 2^(-1-l).
        const TRIALS: u64 = 2048;
        let levels = [8., 4., 2., 1.].map(|max_step| Level {
            max_step,
            rtol: 1e-6,
        });
        let (mut bias, mut variance, mut estimated, mut covered) = (0., 0., 0., 0);
        for seed in 0..TRIALS {
            let report = MlmcConfig {
                seed,
                ..MlmcConfig::new(12, Target::Rmse(0.05))
            }
            .estimate(&levels, &[1.], |level, _, x| {
                let h = level.max_step;
                Ok(Evaluation {
                    value: h + (1. - h / 16.) * x[0],
                    cost: 8. / h,
                })
            })?;
            bias += report.mean - 1.;
            for (l, sigma) in report.levels.iter().zip([0.5, 0.25, 0.125, 0.0625]) {
                variance += sigma * sigma / l.main.samples as f64;
            }
            estimated += report.variance;
            covered += u64::from(report.ci95[0] <= 1. && 1. <= report.ci95[1]);
        }
        eprintln!("Gaussian seeds 0..{TRIALS} bias={:.3e}, estimated/exact variance={:.4}, coverage={covered}/{TRIALS}",
            bias / TRIALS as f64, estimated / variance);
        assert!(bias.abs() < 3. * variance.sqrt());
        assert!((0.95..1.05).contains(&(estimated / variance)));
        assert!((0.93..0.97).contains(&(covered as f64 / TRIALS as f64)));
        Ok(())
    }

    #[test]
    fn fractional_student_quantiles_and_welch_weights() -> Result<()> {
        for (df, t) in [
            (1., (0.475 * std::f64::consts::PI).tan()),
            (1.5, 6.016_663_104_427_93),
            (2.5, 3.574_654_842_003_69),
            (10., 2.228_138_851_986_27),
            (1e15, 1.959_963_984_540_054),
        ] {
            assert!((student_t_975(df) - t).abs() < 1e-10);
        }
        // Contributions 1, 2, 0 with one degree of freedom each.
        let levels = LEVELS
            .into_iter()
            .zip([2., 4., 0.])
            .map(|(level, variance)| {
                let main = SampleStats {
                    samples: 2,
                    mean: 1.,
                    cost: 2.,
                    variance,
                };
                LevelReport {
                    level,
                    pilot: main,
                    main,
                }
            })
            .collect();
        let r = summarize(levels, 6.)?;
        assert_eq!(r.variance, 3.);
        assert_eq!(r.standard_error, 3_f64.sqrt());
        assert!((r.degrees_of_freedom.unwrap() - 9. / 5.).abs() < 1e-14);
        let radius = student_t_975(1.8) * 3_f64.sqrt();
        assert!((r.ci95[0] - (3. - radius)).abs() < 1e-12);
        assert!((r.ci95[1] - (3. + radius)).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn rejects_invalid_plans_and_failed_or_nonfinite_solves() {
        let config = MlmcConfig::new(4, Target::Budget(100.));
        let reject = |cfg: MlmcConfig, levels: &[Level]| {
            assert!(cfg
                .estimate(levels, &[], |_, _, _| panic!("invalid plan reached solver"))
                .is_err());
        };
        reject(config, &[]);
        reject(config, &LEVELS[..1]);
        reject(config, &[LEVELS[0], LEVELS[0], LEVELS[2]]);
        reject(config, &[LEVELS[1], LEVELS[0], LEVELS[2]]);
        reject(
            config,
            &[
                LEVELS[0],
                Level {
                    rtol: 1e-3,
                    ..LEVELS[1]
                },
                LEVELS[2],
            ],
        );
        reject(
            MlmcConfig {
                pilot_n: 3,
                ..config
            },
            &LEVELS,
        );
        reject(
            MlmcConfig {
                workers: 0,
                ..config
            },
            &LEVELS,
        );
        for x in [0., -1., f64::INFINITY, f64::NAN] {
            for target in [Target::Budget(x), Target::Rmse(x)] {
                reject(MlmcConfig { target, ..config }, &LEVELS);
            }
            let mut levels = LEVELS;
            levels[2].max_step = x;
            reject(config, &levels);
            levels[2] = Level {
                rtol: x,
                ..LEVELS[2]
            };
            reject(config, &levels);
        }
        let row = |value, cost| Ok(Evaluation { value, cost });
        assert!(MlmcConfig::new(4, Target::Budget(29.))
            .estimate(&LEVELS, &[], |_, _, _| row(1., 1.))
            .is_err());
        assert!(config
            .estimate(&LEVELS, &[-1.], |_, _, _| row(1., 1.))
            .is_err());
        // Fail the coarse member only. A positive sum of costs or a good
        // pilot cannot mask a bad solve at either stage.
        for phase in 0..=1 {
            for bad in [
                row(f64::NAN, 1.),
                row(f64::INFINITY, 1.),
                row(1., 0.),
                row(1., -0.5),
                row(1., f64::NAN),
                row(1., f64::INFINITY),
                Err(error("unresolved crossing")),
            ] {
                let err = config
                    .estimate(&LEVELS, &[], |level, id, _| {
                        if id >> 32 == 4 + phase && level == LEVELS[1] {
                            return bad.clone();
                        }
                        row(1., 1.)
                    })
                    .unwrap_err();
                assert!(err.to_string().contains("level 2 sample 0 model 1"));
            }
        }
        assert!(config
            .estimate(&LEVELS, &[], |level, _, _| {
                row(
                    if level == LEVELS[0] {
                        -f64::MAX
                    } else {
                        f64::MAX
                    },
                    1.,
                )
            })
            .is_err());
    }
}
