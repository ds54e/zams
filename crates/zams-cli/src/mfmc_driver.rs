//! Two-fidelity transient Monte Carlo. The CLI supplies its usual deck draws
//! by absolute trial ID. Standalone SPICE callers can instead give root
//! parameter means and standard deviations for the solver's Philox draws.
//!
//! `zams mc --analysis tran --runs N --mfmc-budget B` uses N pilot pairs
//! per corner. B includes all pilot and estimation work in units of numeric
//! factorizations and refactorizations. The pilot fixes sample counts,
//! so realized work can differ from B.

use zams_api::AmsError::ProtocolViolation;
use zams_solve::linear::Backend;
use zams_solve::mfmc::{Evaluation, FallbackReason, MfmcConfig, MfmcReport};
use zams_solve::{CircuitBuilder, Config, ErrPreset, Method, Result, Simulator, SpiceTemplate};

pub const BUDGET_FLAG: &str = "--mfmc-budget";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Fidelity {
    Reference,
    Coarse,
}

impl Fidelity {
    // Relax by up to a decade. Never tighten an already looser setting.
    fn relax(value: f64, limit: f64) -> f64 {
        value.max((10. * value).min(limit))
    }

    /// Reference keeps the sampled deck's Newton policy intact.
    pub fn configure_builder(self, builder: &mut CircuitBuilder) -> Result<()> {
        if self == Self::Coarse {
            let [rel, abs, volt] = builder.newton_tolerances();
            builder.set_newton_tolerances(
                Self::relax(rel, 1e-3),
                Self::relax(abs, 1e-12),
                Self::relax(volt, 1e-6),
            )?;
        }
        Ok(())
    }

    pub fn configure_steps(self, config: &mut Config) {
        if self == Self::Coarse {
            // Implicit Euler still solves the entire nonlinear deck and
            // honors source breakpoints and the original stop time.
            config.method = Method::BackwardEuler;
            config.adaptive = false;
            config.tral = None;
            config.max_step *= 32.;
            config.initial_step = config.max_step;
            config.rtol = Self::relax(config.rtol, 1e-3);
            config.atol = Self::relax(config.atol, 1e-6);
            config.errpreset = ErrPreset::Liberal;
        }
    }
}

/// Only a successful solve at the requested endpoint can produce a sample.
/// A missing crossing, partial trace or solver error aborts the whole run.
pub struct CompletedSample(Evaluation);

impl CompletedSample {
    pub fn new(sim: &Simulator, stop: f64, value: Option<f64>) -> Result<Self> {
        if !stop.is_finite() || stop <= 0. || sim.time != stop {
            return Err(ProtocolViolation("incomplete MFMC transient".into()));
        }
        let value = value
            .filter(|v| v.is_finite())
            .ok_or_else(|| ProtocolViolation("unresolved MFMC measurement".into()))?;
        Ok(Self(Evaluation {
            value,
            cost: sim.circuit.factorization_calls() as f64,
        }))
    }
}

#[derive(Debug, PartialEq)]
pub enum MfmcOutcome {
    MultiFidelity(MfmcReport),
    StandardMcFallback {
        reason: FallbackReason,
        report: MfmcReport,
    },
}

impl MfmcOutcome {
    pub fn report(&self) -> &MfmcReport {
        match self {
            Self::MultiFidelity(report) | Self::StandardMcFallback { report, .. } => report,
        }
    }
}

pub struct MfmcCircuitDriver {
    pub config: MfmcConfig,
}

impl MfmcCircuitDriver {
    /// The callback must elaborate both fidelities with the same draw. The
    /// solver owns the pilot split, signed weights, nested counts, fallback
    /// and Student-t interval (m0 - 1 degrees of freedom) on fresh samples.
    pub fn estimate(
        &self,
        sigma: &[f64],
        solve: impl Fn(Fidelity, u64, &[f64]) -> Result<CompletedSample> + Sync,
    ) -> Result<MfmcOutcome> {
        let report = self.config.estimate(2, sigma, |tier, id, x| {
            let fidelity = [Fidelity::Reference, Fidelity::Coarse][tier];
            Ok(solve(fidelity, id, x)?.0)
        })?;
        Ok(match report.fallback_reason {
            Some(reason) => MfmcOutcome::StandardMcFallback { reason, report },
            None => MfmcOutcome::MultiFidelity(report),
        })
    }

    /// Final voltage of a single-point .tran deck. Each tuple specifies
    /// (root parameter, mean, standard deviation) in SPICE base units.
    /// An optional reduced deck shares exactly the same named perturbations.
    pub fn estimate_spice(
        &self,
        deck: &SpiceTemplate,
        control: Option<&SpiceTemplate>,
        parameters: &[(&str, f64, f64)],
        output: &str,
    ) -> Result<MfmcOutcome> {
        let control = control.unwrap_or(deck);
        if deck.grid().point_count() != 1 || control.grid().point_count() != 1 {
            return Err(ProtocolViolation("MFMC requires one deck point".into()));
        }
        for (i, &(name, _, _)) in parameters.iter().enumerate() {
            if parameters[..i]
                .iter()
                .any(|p| p.0.eq_ignore_ascii_case(name))
            {
                return Err(ProtocolViolation(format!(
                    "duplicate MFMC parameter {name}"
                )));
            }
        }
        let sigma: Vec<_> = parameters.iter().map(|p| p.2).collect();
        self.estimate(&sigma, |fidelity, _, x| {
            let model = match fidelity {
                Fidelity::Reference => deck,
                Fidelity::Coarse => control,
            };
            let values: Vec<_> = parameters
                .iter()
                .zip(x)
                .map(|(&(name, mean, _), delta)| (name, mean + delta))
                .collect();
            transient(model, fidelity, &values, output)
        })
    }
}

fn transient(
    template: &SpiceTemplate,
    fidelity: Fidelity,
    values: &[(&str, f64)],
    output: &str,
) -> Result<CompletedSample> {
    // apply_parameters_with replaces the entire empty circuit and lets
    // us bind the sampled .tran card and Newton policy in one elaboration.
    let mut circuit = CircuitBuilder::new().build()?;
    let mut settings = None;
    circuit.apply_parameters_with(template, 0, values, &Default::default(), |deck, builder| {
        let mut config = deck.transient_config()?;
        // Standalone SPICE runs use one sparse worker. CLI trials retain
        // ordinary MC's automatic backend and measurement configuration.
        config.backend = Backend::Sparse;
        config.osdi_workers = 1;
        fidelity.configure_steps(&mut config);
        settings = deck
            .tran
            .map(|(_, stop)| (config, stop, !deck.ic.is_empty()));
        fidelity.configure_builder(builder)
    })?;
    let (config, stop, has_ic) =
        settings.ok_or_else(|| ProtocolViolation("missing .tran".into()))?;
    let node = circuit
        .node(output)
        .ok_or_else(|| ProtocolViolation(format!("unknown MFMC output {output}")))?;
    let release = has_ic && !config.uic;
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    if release {
        sim.release_initial_clamps()?;
    }
    while sim.time < stop {
        let (step, _) = sim.step(stop)?;
        sim.recycle_step(step);
    }
    sim.finish_transient()?;
    CompletedSample::new(&sim, stop, Some(sim.voltage(node)))
}

#[cfg(test)]
mod tests {
    use super::*;
    use zams_solve::batched_mc::perturbations;
    use zams_solve::mfmc::MfmcMode;

    const PARAMETERS: [(&str, f64, f64); 2] = [("vtn", 0.4, 0.025), ("vtp", -0.4, 0.02)];
    const SEED: u64 = 44;
    const PILOT: usize = 32;
    const BUDGET: f64 = 200_000.;

    // Sample on the falling edge, before the output has settled to a rail.
    const INVERTER: &str = "* Loaded CMOS inverter
.param vtn=0.4 vtp=-0.4
Vdd vdd 0 1.2
Vin in 0 PWL(0 0 80p 1.2)
Mn out in 0 0 nch W=2u L=1u
Mp out in vdd vdd pch W=4u L=1u
.model nch nmos level=1 vto={vtn} kp=100u lambda=0.02
.model pch pmos level=1 vto={vtp} kp=50u lambda=0.02
Cload out 0 40f
.options method=trbdf2 reltol=1e-7 abstol=1e-14 vntol=1e-9 errpreset=conservative
.tran 2p 450p
.end";

    fn deck(text: &str) -> Result<SpiceTemplate> {
        SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))
    }

    fn driver(workers: usize) -> MfmcCircuitDriver {
        MfmcCircuitDriver {
            config: MfmcConfig {
                seed: SEED,
                workers,
                ..MfmcConfig::new(PILOT, BUDGET)
            },
        }
    }

    fn inverter_draw(
        template: &SpiceTemplate,
        tier: Fidelity,
        seed: u64,
        id: u64,
    ) -> Result<Evaluation> {
        let x = perturbations(seed, id, &PARAMETERS.map(|p| p.2))?;
        let values = [("vtn", 0.4 + x[0]), ("vtp", -0.4 + x[1])];
        Ok(transient(template, tier, &values, "out")?.0)
    }

    fn plain_stats(rows: &[Evaluation]) -> (f64, f64, f64) {
        let n = rows.len() as f64;
        let mean = rows.iter().map(|r| r.value).sum::<f64>() / n;
        let variance = rows.iter().map(|r| (r.value - mean).powi(2)).sum::<f64>() / (n - 1.) / n;
        (mean, variance, rows.iter().map(|r| r.cost).sum())
    }

    #[test]
    fn reference_preserves_solver_settings_and_control_only_relaxes() -> Result<()> {
        for (base, coarse) in [
            ([2e-6, 3e-15, 4e-9], [10. * 2e-6, 10. * 3e-15, 10. * 4e-9]),
            ([2e-3, 3e-11, 4e-5], [2e-3, 3e-11, 4e-5]),
        ] {
            let mut builder = CircuitBuilder::new();
            builder.set_newton_tolerances(base[0], base[1], base[2])?;
            let mut config = Config {
                rtol: base[0],
                atol: base[2],
                errpreset: ErrPreset::Moderate,
                method: Method::Gear2,
                max_step: 2e-11,
                spd_ldlt: true,
                tral: Some(Default::default()),
                ..Default::default()
            };
            Fidelity::Reference.configure_builder(&mut builder)?;
            Fidelity::Reference.configure_steps(&mut config);
            assert_eq!(builder.newton_tolerances(), base);
            assert_eq!((config.rtol, config.atol), (base[0], base[2]));
            assert_eq!(config.errpreset, ErrPreset::Moderate);
            assert_eq!(config.method, Method::Gear2);
            assert_eq!(config.backend, Backend::Auto);
            assert!(config.adaptive && config.spd_ldlt && config.tral.is_some());
            assert_eq!(config.max_step, 2e-11);
            Fidelity::Coarse.configure_builder(&mut builder)?;
            Fidelity::Coarse.configure_steps(&mut config);
            assert_eq!(builder.newton_tolerances(), coarse);
            assert_eq!((config.rtol, config.atol), (coarse[0], coarse[2]));
            assert_eq!(config.method, Method::BackwardEuler);
            assert_eq!(config.max_step, 32. * 2e-11);
        }
        Ok(())
    }

    #[test]
    fn automatic_backend_charges_builds_once_across_cached_solves() -> Result<()> {
        for spd_ldlt in [false, true] {
            let circuit = zams_solve::parse_netlist("R1 a 0 1\nC1 a 0 1")?;
            let config = Config {
                spd_ldlt,
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 0.125,
                max_step: 0.125,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit, config, vec![], true)?;
            let before = sim.circuit.factorization_calls();
            sim.advance(0.5)?;
            assert_eq!(sim.circuit.linear_lu_hits(), 3);
            assert_eq!(sim.circuit.ldlt_stats().0, if spd_ldlt { 4 } else { 0 });
            let sample = CompletedSample::new(&sim, 0.5, Some(0.))?;
            assert_eq!(sample.0.cost, (before + 1) as f64);
        }
        Ok(())
    }

    #[test]
    fn correlated_inverter_matches_standard_mc() -> Result<()> {
        let template = deck(INVERTER)?;
        let result = driver(4).estimate_spice(&template, None, &PARAMETERS, "out")?;
        let report = result.report();
        assert_eq!(report.mode, MfmcMode::MultiFidelity);
        assert!(report.pilot[1].rho.abs() >= 0.95);
        assert!((0.5..0.65).contains(&report.mean));
        // Independent, fixed-size standard MC on the full circuit. Compare
        // both equal budgets and a larger budget at the same precision.
        let plain = zams_solve::BranchPool::map_sweep(
            4096,
            4,
            || Ok(()),
            |_, i| inverter_draw(&template, Fidelity::Reference, SEED + 1, i as u64),
        )?;
        let (mean, variance, cost) = plain_stats(&plain[..256]);
        let (_, matched_variance, matched_cost) = plain_stats(&plain[..2560]);
        let (reference, _, _) = plain_stats(&plain);
        // Two-sided 95% Student-t critical values, df 255 and 2559.
        let radius = 1.969310569849879 * variance.sqrt();
        let matched_radius = 1.9608914462791445 * matched_variance.sqrt();
        let half = (report.ci95[1] - report.ci95[0]) / 2.;
        let gain = (radius / half).powi(2) * cost / report.total_cost;
        eprintln!(
            "MFMC seed {SEED}, 4T, rho {}, mean {} ± {half} V, LU {} (pilot {}), {:?}",
            report.pilot[1].rho,
            report.mean,
            report.total_cost,
            report.pilot_cost,
            report.allocation
        );
        eprintln!(
            "Standard MC seed {}, 4T, 256 draws {mean} ± {radius} V at LU {cost}, \
             normalized gain {gain:.3}x, 2560 draws ± {matched_radius} V at LU {matched_cost}, \
             4096-draw reference {reference} V",
            SEED + 1
        );
        assert!((cost / report.total_cost - 1.).abs() < 0.05);
        assert!((report.mean - mean).abs() <= radius);
        assert!((report.mean - reference).abs() <= half);
        // The small shared prefix requires t(17).
        assert_eq!(report.allocation[0].samples, 18);
        assert!((half / report.standard_error - 2.109815577833317).abs() < 1e-12);
        assert!(gain >= 3.);
        assert!(variance * cost >= 3. * report.variance * report.total_cost);
        assert!((matched_radius / half - 1.).abs() < 0.1);
        assert!(matched_cost >= 3. * report.total_cost && half <= matched_radius);
        Ok(())
    }

    #[test]
    fn weak_control_falls_back_to_fresh_standard_mc() -> Result<()> {
        let template = deck(INVERTER)?;
        // The coarse inverter incorrectly ties n-threshold variation to
        // the independent p-threshold. Both still receive the same die.
        let weak = deck(&INVERTER.replace("vto={vtn}", "vto={-vtp}"))?;
        let result = driver(4).estimate_spice(&template, Some(&weak), &PARAMETERS, "out")?;
        let MfmcOutcome::StandardMcFallback { reason, report } = result else {
            panic!("expected low correlation fallback");
        };
        let rho = report.pilot[1].rho.abs();
        assert!(rho < 0.90);
        assert_eq!(
            reason,
            FallbackReason::LowCorrelation {
                best_abs_rho: rho,
                rho_min: 0.90
            }
        );
        assert_eq!(report.allocation.len(), 1);
        let count = report.allocation[0].samples;
        let plain = (PILOT..PILOT + count)
            .map(|id| inverter_draw(&template, Fidelity::Reference, SEED, id as u64))
            .collect::<Result<Vec<_>>>()?;
        let (mean, variance, cost) = plain_stats(&plain);
        eprintln!("MFMC seed {SEED}, 4T, {reason:?}, {count} fresh MC draws, mean {mean} V");
        let first = plain[0].value;
        let shifted = plain.iter().map(|r| r.value - first).sum::<f64>() / count as f64;
        assert_eq!((first + shifted).to_bits(), report.mean.to_bits());
        assert!((variance / report.variance - 1.).abs() < 1e-13);
        assert_eq!(report.pilot_cost + cost, report.total_cost);
        Ok(())
    }

    #[test]
    fn inconsistent_high_fidelity_bias_aborts_both_phases() -> Result<()> {
        let good = deck(INVERTER)?;
        let bad = deck(&INVERTER.replace(".end", "Vconflict vdd 0 1.8\n.end"))?;
        for failed in [0, PILOT as u64] {
            let err = driver(4)
                .estimate(&[0.025], |tier, id, x| {
                    let template = if tier == Fidelity::Reference && id == failed {
                        &bad
                    } else {
                        &good
                    };
                    transient(template, tier, &[("vtn", 0.4 + x[0])], "out")
                })
                .unwrap_err();
            assert!(err
                .to_string()
                .contains(&format!("tier 0 sample {failed}:")));
        }
        Ok(())
    }

    #[test]
    fn bit_exact_across_workers() -> Result<()> {
        let template = deck(INVERTER)?;
        let run = |workers| driver(workers).estimate_spice(&template, None, &PARAMETERS, "out");
        let (one, four) = (run(1)?, run(4)?);
        let bits = |outcome: &MfmcOutcome| {
            let r = outcome.report();
            [
                r.mean,
                r.ci95[0],
                r.ci95[1],
                r.pilot[1].rho,
                r.allocation[1].alpha,
            ]
            .map(f64::to_bits)
        };
        assert_eq!(bits(&one), bits(&four));
        assert_eq!(one, four);

        // Independently replay the two disjoint ranges using the physical
        // draws. Fit only on [0, PILOT), then reconstruct the estimate.
        let report = one.report();
        let m0 = report.allocation[0].samples;
        let m1 = report.allocation[1].samples;
        let replay = |tier, count| {
            (0..PILOT + count)
                .map(|id| inverter_draw(&template, tier, SEED, id as u64))
                .collect::<Result<Vec<_>>>()
        };
        let high = replay(Fidelity::Reference, m0)?;
        let low = replay(Fidelity::Coarse, m1)?;
        let (pilot_h, h) = high.split_at(PILOT);
        let (pilot_l, l) = low.split_at(PILOT);
        let (mh, _, ch) = plain_stats(pilot_h);
        let (ml, _, cl) = plain_stats(pilot_l);
        let cross = pilot_h
            .iter()
            .zip(pilot_l)
            .map(|(a, b)| (a.value - mh) * (b.value - ml))
            .sum::<f64>();
        let alpha = cross / pilot_l.iter().map(|b| (b.value - ml).powi(2)).sum::<f64>();
        assert!((alpha - report.allocation[1].alpha).abs() < 1e-13);
        assert_eq!(ch + cl, report.pilot_cost);
        let mean = plain_stats(h).0 + alpha * (plain_stats(l).0 - plain_stats(&l[..m0]).0);
        assert!((report.mean - mean).abs() < 1e-13);
        Ok(())
    }
}
