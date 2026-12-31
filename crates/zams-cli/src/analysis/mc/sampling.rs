//! Expectation estimates on a replayable, parameterized SPICE deck.
//! The solvers own all random streams, pairing, allocation and reductions.
use super::*;
use crate::{
    front::{DrawKey, DrawLedger, DrawSites},
    probe_core::voltage_difference,
};
use zams_solve::{
    mlmc_yield::{Evaluation, Level, MlmcConfig, Target},
    qmc_sobol::{self, Limit, RqmcConfig, YieldSpec},
};

pub(super) struct Method {
    pub(super) runs: u64,
    estimator: Estimator,
}

enum Estimator {
    Sobol { replicates: usize },
    Multilevel { levels: usize, pilot: usize },
}

impl Method {
    pub(super) fn parse(flags: &Flags) -> Result<Option<Self>> {
        let method = flags.get("--method").map(String::as_str);
        for (key, owner) in [
            ("--replicates", "qmc"),
            ("--levels", "mlmc"),
            ("--pilot", "mlmc"),
        ] {
            if flags.contains_key(key) && method != Some(owner) {
                return Err(format!("{key} requires --method {owner}").into());
            }
        }
        let name = match method {
            None | Some("ais" | "sorm") => return Ok(None),
            Some(name @ ("qmc" | "mlmc")) => name,
            _ => return Err("mc --method requires ais, sorm, qmc or mlmc".into()),
        };
        if flags
            .get("--analysis")
            .is_some_and(|s| !matches!(s.as_str(), "op" | "dc" | "tran"))
            || flags.contains_key("--autonomous")
        {
            return Err(format!("mc --method {name} requires --analysis op, dc or tran").into());
        }
        for key in [
            "--raw-out",
            "-o",
            "--phase-counters",
            "--min-yield",
            BUDGET_FLAG,
        ] {
            if flags.contains_key(key) {
                return Err(format!("mc --method {name} cannot be combined with {key}").into());
            }
        }
        if flags.keys().any(|k| k.starts_with("--noise-")) {
            return Err(format!("mc --method {name} does not support transient noise").into());
        }
        if flags.get("--report").is_some_and(|s| s != "summary") {
            return Err("mc --method supports only --report summary".into());
        }
        let runs = count(flags, "--runs")?;
        let option = |key: &str, default| {
            if flags.contains_key(key) {
                count(flags, key)
            } else {
                Ok(default)
            }
        };
        let estimator = if name == "qmc" {
            if flags.get("--spec").is_some_and(|s| s.contains('\0')) {
                return Err("QMC accepts at most one --spec".into());
            }
            let r = option("--replicates", 8)?;
            if r < 2 || !runs.is_multiple_of(r) || runs / r < 2 || !(runs / r).is_power_of_two() {
                return Err("QMC needs --replicates >= 2 and --runs split evenly into power-of-two nets of at least two points".into());
            }
            Estimator::Sobol {
                replicates: usize::try_from(r)?,
            }
        } else {
            if flags.contains_key("--spec") {
                return Err("MLMC estimates a scalar mean and does not take --spec".into());
            }
            let levels = option("--levels", 3)?;
            let pilot = option("--pilot", 8)?;
            if !(2..=6).contains(&levels) {
                return Err("MLMC requires --levels from 2 through 6".into());
            }
            if pilot < 4 || runs < pilot + 3 {
                return Err("MLMC requires --pilot >= 4 and --runs covering calibration, pilot and fresh draws".into());
            }
            Estimator::Multilevel {
                levels: levels as usize,
                pilot: usize::try_from(pilot)?,
            }
        };
        Ok(Some(Self { runs, estimator }))
    }

    pub(super) fn run(
        self,
        plan: &DeckPlan,
        point: usize,
        flags: &Flags,
        table: &mut Table,
        spool: &Spool,
        distribution: &Distribution,
    ) -> Result<()> {
        let model = Model {
            plan,
            point: plan
                .template
                .dc_curve(point)?
                .map_or(point, |(_, range)| range.end - 1),
            flags,
            source: distribution.source.as_ref(),
        };
        let ledger = DrawLedger::reliability(Default::default());
        let nominal = model.deck(&ledger)?;
        let sites = ledger.sites();
        if matches!(self.estimator, Estimator::Sobol { .. })
            && sites.labels.len() > qmc_sobol::MAX_DIM
        {
            return Err(format!(
                "QMC supports at most {} independent draws",
                qmc_sobol::MAX_DIM
            )
            .into());
        }
        let draws = Draws::new(sites)?;
        let spec = spool.specs.first();
        let metric = Metric::new(&nominal, flags, spec)?;
        let sigma = vec![1.; draws.keys.len()];
        let solve = |level, x: &[f64]| {
            let trial = || {
                let ledger = draws.inject(x);
                let deck = model.deck(&ledger)?;
                if !ledger.matches(&draws.sites) {
                    return Err("draw changed active statistical sites or correlation".into());
                }
                metric.solve(&deck, flags, level)
            };
            trial().map_err(|e| zams_api::AmsError::ProtocolViolation(e.to_string()))
        };
        let seed = distribution.sampling_seed(plan, draws.keys.len());
        let workers = spool.workers;
        match self.estimator {
            Estimator::Sobol { replicates } => {
                let mut config = RqmcConfig::new(seed, self.runs as usize / replicates, replicates);
                config.workers = workers;
                qmc(
                    config,
                    &sigma,
                    &metric.name,
                    spec,
                    |x| Ok(solve(None, x)?.value),
                    table,
                )
            }
            Estimator::Multilevel { levels, pilot } => {
                let hierarchy = metric.levels(&nominal, flags, levels)?;
                let fine = hierarchy[levels - 1];
                // Price the requested budget in nominal fine solves. Charge this
                // calibration too, but never include its value in any estimate.
                let nominal = metric
                    .solve(&nominal, flags, None)
                    .map_err(crate::outcome::execution)?;
                if !nominal.value.is_finite() || nominal.cost <= 0. {
                    return Err(crate::outcome::execution("invalid MLMC calibration solve"));
                }
                let calibration = nominal.cost;
                let config = MlmcConfig {
                    seed,
                    workers,
                    pilot_n: pilot,
                    target: Target::Budget((self.runs - 1) as f64 * calibration),
                };
                mlmc(
                    config,
                    &hierarchy,
                    &sigma,
                    &metric,
                    calibration,
                    |level, x| solve(Some((fine, level)), x),
                    table,
                )
            }
        }
    }
}

struct Model<'a> {
    plan: &'a DeckPlan<'a>,
    point: usize,
    flags: &'a Flags,
    source: Option<&'a (String, f64, f64)>,
}

impl Model<'_> {
    fn deck(&self, ledger: &DrawLedger) -> Result<LoadedDeck> {
        let mut deck = self.plan.latent_trial(self.point, ledger)?;
        crate::sim::noise::reject_unsupported(&deck, "QMC and MLMC")?;
        if deck.soa.iter().any(|m| m.assertion) {
            return Err("QMC and MLMC do not support deck assertions".into());
        }
        if let Some((name, mean, sigma)) = self.source {
            if !sigma.is_finite() || *sigma <= 0. {
                return Err("mc --method requires a finite positive --sigma".into());
            }
            let z = DrawKey::default()
                .frozen(ledger)
                .named("MC source")
                .named(name)
                .gaussian(0);
            deck.set_dc_source(name, sigma.mul_add(z, *mean))?;
        }
        // Like AIS/SORM, solve just the final bias, from a cold start.
        if self.flags["--analysis"] == "dc" {
            let axis = if let Some(row) = self.plan.template.dc_row(self.point)? {
                Some((deck.element_name(row.source)?.to_owned(), row.value))
            } else {
                match dc_sweep(&deck, &Flags::new())? {
                    Some(SourceSweep::Nested { .. }) => {
                        return Err("MC requires a single DC axis".into())
                    }
                    Some(SourceSweep::Single { source, values, .. }) => {
                        Some((source, *values.last().ok_or("empty DC sweep")?))
                    }
                    None => None,
                }
            };
            if let Some((name, value)) = axis {
                if self
                    .source
                    .is_some_and(|(s, _, _)| name.eq_ignore_ascii_case(s))
                {
                    return Err("MC --source is also the .dc sweep axis".into());
                }
                deck.set_dc_source(&name, value)?;
            }
        }
        Ok(deck)
    }
}

struct Draws {
    sites: DrawSites,
    keys: Vec<u64>,
    lower: Option<Vec<Vec<f64>>>,
}

impl Draws {
    fn new(sites: DrawSites) -> Result<Self> {
        if sites.labels.is_empty() {
            return Err("MC requires statistical draws or --source, --mean and --sigma".into());
        }
        if sites.unsupported() {
            return Err("unsupported MC distribution or incomplete correlation group".into());
        }
        let mut keys: Vec<_> = sites.labels.keys().copied().collect();
        keys.sort_by_key(|k| &sites.labels[k]);
        let lower = if sites.edges.is_empty() {
            None
        } else {
            let l = crate::spectre::statistics::cholesky(keys.len(), |i, j| {
                sites.edges.get(&(keys[i], keys[j])).copied().unwrap_or(0.)
            })
            .ok_or("invalid MC correlation matrix")?;
            Some(l)
        };
        Ok(Self { sites, keys, lower })
    }

    fn inject(&self, x: &[f64]) -> DrawLedger {
        let coordinates = self
            .keys
            .iter()
            .enumerate()
            .map(|(i, &key)| {
                let z = self
                    .lower
                    .as_ref()
                    .map_or(x[i], |l| l[i].iter().zip(x).map(|(a, b)| a * b).sum());
                (key, z)
            })
            .collect();
        DrawLedger::reliability(coordinates)
    }
}

struct Metric {
    name: String,
    transient: bool,
    measurement: bool,
}

impl Metric {
    fn new(deck: &LoadedDeck, flags: &Flags, spec: Option<&summary::Spec>) -> Result<Self> {
        let transient = flags["--analysis"] == "tran";
        let probe = flags.get("--probe");
        let mut measures = deck
            .measures
            .iter()
            .filter(|m| transient && m.analysis == "tran");
        let name = match (probe, spec) {
            (Some(p), Some(s)) if !s.name.eq_ignore_ascii_case(p) => {
                return Err("QMC --spec must match --probe".into())
            }
            (Some(p), _) => p.clone(),
            (None, Some(s)) => s.name.clone(),
            (None, None) => match (measures.next(), measures.next()) {
                (Some(m), None) => m.name.clone(),
                _ => return Err("provide a single --probe or one .meas tran".into()),
            },
        };
        let measurement = transient
            && probe.is_none()
            && deck
                .measures
                .iter()
                .any(|m| m.analysis == "tran" && m.name.eq_ignore_ascii_case(&name));
        if !measurement {
            Probe::parse_pair(&name)?;
        }
        Ok(Self {
            name,
            transient,
            measurement,
        })
    }

    fn levels(&self, deck: &LoadedDeck, flags: &Flags, n: usize) -> Result<Vec<Level>> {
        let fine = if self.transient {
            let (_, stop) = deck.tran.ok_or("missing .tran")?;
            let config = crate::solver_options::Surface::McTran
                .measurement_config(deck, &deck.circuit()?, flags, stop)?
                .0;
            Level {
                max_step: config.max_step,
                rtol: config.rtol,
            }
        } else {
            // DC has no step limit. Use RELTOL to index the Newton settings.
            Level {
                max_step: 1.,
                rtol: deck.builder()?.newton_tolerances()[0],
            }
        };
        let mut levels = Vec::with_capacity(n);
        for k in (0..n).rev() {
            let scale = 4_f64.powi(k as i32);
            let mut level = fine;
            if self.transient {
                level.max_step *= scale;
            } else {
                level.rtol *= scale;
            }
            if !(level.max_step > 0.
                && level.max_step.is_finite()
                && level.rtol > 0.
                && level.rtol < 1.)
            {
                return Err("invalid MLMC hierarchy, reduce --levels or tighten reltol".into());
            }
            levels.push(level);
        }
        Ok(levels)
    }

    // Never overwrite a sampled change to the requested fine model with
    // the nominal settings used for allocation.
    fn solve(
        &self,
        deck: &LoadedDeck,
        flags: &Flags,
        level: Option<(Level, Level)>,
    ) -> Result<Evaluation> {
        let mut builder = deck.builder()?;
        if let Some((fine, model)) = level.filter(|_| !self.transient) {
            let [rel, abs, volt] = builder.newton_tolerances();
            if rel != fine.rtol {
                return Err("MLMC draw changed the fine DC tolerance".into());
            }
            // The DC residual check also uses the absolute current floor.
            // Scale all three tolerances, preserving their ratios per draw.
            let scale = model.rtol / fine.rtol;
            builder.set_newton_tolerances(model.rtol, scale * abs, scale * volt)?;
        }
        let mut c = deck.finish_circuit(builder)?;
        c.set_osdi_workers(1);
        if !self.transient {
            let pair = deck.resolve_pair(&self.name, &c)?;
            let state = deck
                .resistances(&c)?
                .operating_point(&mut c, 0., None, None)?;
            deck.check_swept_bias(&c, &state)?;
            return Ok(Evaluation {
                value: voltage_difference(&state, pair),
                cost: c.dc_stats().iterations.max(1) as f64,
            });
        }
        let (_, stop) = deck.tran.ok_or("missing .tran")?;
        let (mut config, _) =
            crate::solver_options::Surface::McTran.measurement_config(deck, &c, flags, stop)?;
        config.osdi_workers = 1;
        if let Some((fine, model)) = level {
            if config.max_step != fine.max_step || config.rtol != fine.rtol {
                return Err("MLMC draw changed the fine transient settings".into());
            }
            config.max_step = model.max_step;
        }
        let mut readings = Vec::new();
        let pair = if self.measurement {
            let mut measures = deck.measures.iter().filter(|m| m.analysis == "tran");
            let (Some(m), None) = (measures.next(), measures.next()) else {
                return Err("expected one .meas tran on every draw".into());
            };
            if !m.name.eq_ignore_ascii_case(&self.name) {
                return Err("draw changed .meas tran".into());
            }
            readings = crate::measure::start_deck(deck, "tran", &c)?;
            None
        } else {
            Some(deck.resolve_pair(&self.name, &c)?)
        };
        let resistances = deck.resistances(&c)?;
        let mut sim = crate::sim::start_transient(deck, c, config, &resistances)?;
        crate::measure::track_terminals(&mut sim, &readings)?;
        crate::measure::sample_at(&mut readings, &sim.circuit, sim.time, &sim.x)?;
        let jumps = crate::sim::prepare_transient(&mut sim, deck, &resistances)?;
        crate::sim::advance(
            &mut sim,
            deck,
            stop,
            &jumps,
            &resistances,
            &mut readings,
            |_, _, _, _| Ok(()),
        )?;
        if sim.time != stop {
            return Err("incomplete MC transient".into());
        }
        let value = match pair {
            Some(nodes) => voltage_difference(&sim.x, nodes),
            None => readings[0].value().ok_or("unresolved MC measurement")?,
        };
        Ok(Evaluation {
            value,
            cost: sim.stats.accepted as f64,
        })
    }
}

fn qmc(
    config: RqmcConfig,
    sigma: &[f64],
    name: &str,
    spec: Option<&summary::Spec>,
    solve: impl Fn(&[f64]) -> zams_solve::Result<f64> + Sync,
    table: &mut Table,
) -> Result<()> {
    // Sobol limits include equality. Move strict bounds by exactly one
    // representable value so discrete outputs at the threshold still fail.
    let limit = spec.map_or(Limit::Upper(f64::MAX), |s| {
        let t = s.threshold;
        let inclusive = s.sample_margin(t) > 0.;
        if s.sign() < 0. {
            Limit::Upper(if inclusive { t } else { t.next_down() })
        } else {
            Limit::Lower(if inclusive { t } else { t.next_up() })
        }
    });
    let count = config.n_per_rep * config.replicates;
    let values: Vec<_> = (0..count).map(|_| OnceLock::new()).collect();
    let target = YieldSpec {
        limit,
        quantile: 0.99,
        control: None,
    };
    let [report] = config
        .estimate(sigma, &[target], |id, x| {
            let value = solve(x)?;
            values[id].set(value).unwrap();
            Ok([value])
        })
        .map_err(crate::outcome::execution)?;
    // Preserve trial order for MC moments and use the ordinary summary's
    // interpolated percentiles alongside the solver's empirical tail quantile.
    let mut values: Vec<_> = values
        .into_iter()
        .map(|v| v.into_inner().unwrap())
        .collect();
    let [_, std, p05, p50, p95] = summary::statistics(&mut values);
    let se = report.mean.standard_error;
    // E[mean(Y²) - mean(Y)²] = Var(Y) - Var(mean(Y)). Correct with
    // the independent-net SE, since points in one net are dependent.
    let mc_se = std.unwrap().hypot(se) / (count as f64).sqrt();
    let vrf = (se > 0.)
        .then(|| (mc_se / se).powi(2))
        .filter(|r| r.is_finite());
    let tail = spec.map(|_| report.failure_probability);
    let json = table.json;
    let missing = table.missing();
    let number = |x: Option<f64>| x.map_or_else(|| missing.to_owned(), |v| v.to_string());
    row(
        table,
        [
            ("method", hb::quoted("qmc", json)),
            ("metric", hb::quoted(name, json)),
            ("replicates", config.replicates.to_string()),
            ("points_per_replicate", config.n_per_rep.to_string()),
            ("spice_solves", count.to_string()),
            ("mean", report.mean.value.to_string()),
            ("standard_error", se.to_string()),
            ("p05", number(p05)),
            ("p50", number(p50)),
            ("p95", number(p95)),
            ("p99", report.quantile.to_string()),
            ("p_fail", number(tail.map(|p| p.value))),
            ("p_fail_se", number(tail.map(|p| p.standard_error))),
            ("mc_standard_error", mc_se.to_string()),
            ("vrf", number(vrf)),
        ],
    )
}

fn mlmc(
    config: MlmcConfig,
    levels: &[Level],
    sigma: &[f64],
    metric: &Metric,
    calibration: f64,
    solve: impl Fn(Level, &[f64]) -> zams_solve::Result<Evaluation> + Sync,
    table: &mut Table,
) -> Result<()> {
    // All pilots finish before any main draw. Keep the unmodified fine side
    // of the last pilot, in absolute ID order, as the plain MC reference.
    let fine = *levels.last().unwrap();
    let reference = Mutex::new(BTreeMap::new());
    let report = config
        .estimate(levels, sigma, |level, id, x| {
            let row = solve(level, x)?;
            if level == fine {
                let mut rows = reference.lock().unwrap();
                if rows.len() < config.pilot_n {
                    rows.insert(id, row);
                }
            }
            Ok(row)
        })
        .map_err(crate::outcome::execution)?;
    let pilot = reference.into_inner().unwrap();
    let n = pilot.len() as f64;
    let fine_cost = pilot.values().map(|r| r.cost).sum::<f64>() / n;
    let mut values: Vec<_> = pilot.values().map(|r| r.value).collect();
    let fine_variance = summary::statistics(&mut values)[1].unwrap().powi(2) * (n / (n - 1.));
    let total_cost = calibration + report.total_cost;
    if !fine_variance.is_finite() || !total_cost.is_finite() {
        return Err(crate::outcome::execution("non-finite MLMC comparison"));
    }
    let speedup = (report.variance > 0.)
        .then(|| fine_variance / report.variance * (fine_cost / total_cost))
        .filter(|s| s.is_finite());
    let solves = 1 + report
        .levels
        .iter()
        .enumerate()
        .map(|(i, l)| (l.pilot.samples as u64 + l.main.samples as u64) * if i == 0 { 1 } else { 2 })
        .sum::<u64>();
    let last = report.levels.last().unwrap().main;
    let weak_error = last.mean.abs();
    let (unit, limit) = if metric.transient {
        ("accepted_steps", "level_max_steps")
    } else {
        ("dc_iterations", "level_reltols")
    };
    let json = table.json;
    let missing = table.missing();
    let array = |s: String| if json { s } else { hb::quoted(&s, false) };
    let limits: Vec<_> = levels
        .iter()
        .map(|l| if metric.transient { l.max_step } else { l.rtol })
        .collect();
    let counts: Vec<_> = report.levels.iter().map(|l| l.main.samples).collect();
    let series = |value: fn(&zams_solve::mlmc_yield::LevelReport) -> f64| {
        let values: Vec<_> = report.levels.iter().map(value).collect();
        array(format!("{values:?}"))
    };
    row(
        table,
        [
            ("method", hb::quoted("mlmc", json)),
            ("metric", hb::quoted(&metric.name, json)),
            ("mean", report.mean.to_string()),
            ("standard_error", report.standard_error.to_string()),
            ("ci95_low", report.ci95[0].to_string()),
            ("ci95_high", report.ci95[1].to_string()),
            ("spice_solves", solves.to_string()),
            ("levels", levels.len().to_string()),
            (limit, array(format!("{limits:?}"))),
            ("pilot_per_level", config.pilot_n.to_string()),
            ("pilot_variances", series(|l| l.pilot.variance)),
            ("level_samples", array(format!("{counts:?}"))),
            ("level_means", series(|l| l.main.mean)),
            ("level_variances", series(|l| l.main.variance)),
            ("level_costs", series(|l| l.main.cost)),
            ("weak_error", weak_error.to_string()),
            ("weak_error_se", last.mean_variance().sqrt().to_string()),
            (
                "weak_error_within_se",
                u8::from(weak_error <= report.standard_error).to_string(),
            ),
            ("cost_unit", hb::quoted(unit, json)),
            ("calibration_cost", calibration.to_string()),
            ("pilot_cost", report.pilot_cost.to_string()),
            ("total_cost", total_cost.to_string()),
            ("fine_variance", fine_variance.to_string()),
            ("fine_mean_cost", fine_cost.to_string()),
            (
                "estimated_speedup",
                speedup.map_or_else(|| missing.to_owned(), |v| v.to_string()),
            ),
        ],
    )
}

// Each method publishes one complete, ordered summary per corner.
fn row<const N: usize>(table: &mut Table, cells: [(&str, String); N]) -> Result<()> {
    table.columns(cells.iter().map(|(name, _)| (*name).to_owned()))?;
    table.row(&cells.map(|(_, value)| value).join(","));
    Ok(())
}
