//! Reuse the compiled peer across trials and deck corners.
//! Each trial owns its analog state, child process and temporary files.
use super::*;
use crate::{
    cosim::{self as boundary, Session},
    deck::ModelCache,
    digital::{PeerStartError, PreparedSv},
    outcome::{self, Check, Exit},
};

type Decks = Vec<(String, LoadedDeck)>;

pub(super) struct CompletedTrial {
    pub hashes: [u64; 2],
    pub verdict: Exit,
    pub unresolved: bool,
}

#[derive(Default)]
struct MapChecks {
    violations: AtomicU64,
    inconclusive: AtomicU64,
}

impl MapChecks {
    fn record(
        &self,
        writer: &mut Writer<'_>,
        run: u64,
        checks: Vec<Check>,
    ) -> std::result::Result<Exit, String> {
        let mut verdict = Exit::Ok;
        for mut check in checks {
            check.point = Some(writer.first_trial + run as usize);
            if check.binding {
                verdict = verdict.merge(check.exit);
            }
            if check.kind != "measurement" && check.exit != Exit::Ok {
                let counter = match check.exit {
                    Exit::Fail => &self.violations,
                    _ => &self.inconclusive,
                };
                counter.fetch_add(1, Ordering::Relaxed);
                writeln!(
                    writer.diagnostics,
                    "MC run {run}: {}[{}] {}{}",
                    check.kind,
                    check.name,
                    check.exit.status(true),
                    if check.binding { "" } else { " (report only)" }
                )
                .map_err(|e| e.to_string())?;
            }
            outcome::check(check);
        }
        Ok(verdict)
    }
}

#[derive(Clone)]
struct Batch<'a> {
    plans: &'a [(String, DeckPlan<'a>)],
    axes: &'a [String],
    session: Session,
    runner: PreparedSv,
    flags: &'a Flags,
    include_dirs: &'a [PathBuf],
}

fn load_point(
    plans: &[(String, DeckPlan)],
    mut point: usize,
    run: Option<u64>,
    cache: &ModelCache,
) -> Result<Decks> {
    plans
        .iter()
        .map(|(name, plan)| {
            let count = plan.template.point_count();
            let index = point % count;
            point /= count;
            let deck = match run {
                Some(run) => plan.point_for_run(index, run, cache)?,
                None => plan.point(index, cache)?,
            };
            Ok((name.clone(), deck))
        })
        .collect()
}

impl Batch<'_> {
    // A qualified source selects its named island. Otherwise use the
    // unnamed netlist, or the sole deck, as for unqualified voltage probes.
    fn set_draw(decks: &mut Decks, source: &str, value: f64) -> Result<()> {
        let (i, local) = boundary::address(
            decks.iter().map(|(name, _)| name.as_str()),
            source,
            None,
            |i, local| decks[i].1.has_dc_source(local),
        )
        .map_err(|e| format!("--source: {e}"))?;
        decks[i].1.set_dc_source(local, value)
    }

    fn use_session(&mut self, session: Session) -> Result<()> {
        if self.session.end != session.end && !self.runner.retime_harness(session.stop_fs()) {
            self.runner = session.prepare_sv(self.flags, self.include_dirs)?;
        }
        self.session = session;
        Ok(())
    }

    fn corner(&self, decks: &Decks, json: bool) -> Table {
        let mut table = Table {
            json,
            ..Default::default()
        };
        for ((_, deck), (_, plan)) in decks.iter().zip(self.plans) {
            table
                .prefix
                .push_str(&table.coordinate_prefix(&plan.template.axes(), &deck.coordinates));
        }
        table
    }

    fn columns(
        &self,
        table: &mut Table,
        mut columns: Vec<String>,
        scalars: &[String],
    ) -> Result<()> {
        columns.extend_from_slice(scalars);
        columns.extend(["committed_trajectory_hash".into(), "event_log_hash".into()]);
        boundary::check_columns(self.axes.iter().chain(&columns))?;
        if !table.json {
            for label in &mut columns {
                if label.contains([',', '"', '\n', '\r']) {
                    *label = format!("\"{}\"", label.replace('"', "\"\""));
                }
            }
        }
        table.columns(columns)
    }

    fn trials(
        &self,
        point: usize,
        template: Decks,
        mut table: Table,
        spool: &Spool,
        (runs, distribution): (u64, &Distribution),
        checks: &MapChecks,
    ) -> Result<Table> {
        table.run = point;
        let mut scalars = self.session.scalar_labels(&template, self.flags);
        let mut columns = vec!["run".to_owned()];
        if distribution.source.is_some() {
            columns.push("source_value".into());
        }
        columns.push("status".into());
        self.columns(&mut table, columns, &scalars)?;
        table.counters = self
            .flags
            .contains_key("--phase-counters")
            .then(PhaseCounters::default);
        let resample = self.plans.iter().any(|(_, plan)| plan.resample_params);
        let batches = spool.batches(
            point,
            runs,
            &mut table,
            &mut scalars,
            resample,
            |trials, writer| {
                let cache = ModelCache::default();
                // Workers share the compiled image but own their peer stop arguments.
                let mut worker = self.clone();
                for run in trials {
                    let draw = distribution.draw(run);
                    let build = || -> Result<(Decks, Session)> {
                        let mut decks = load_point(self.plans, point, Some(run), &cache)?;

                        if let (Some((source, _, _)), Some(value)) = (&distribution.source, draw) {
                            Self::set_draw(&mut decks, source, value)?;
                        }
                        let session = worker.session.for_decks(&mut decks)?;
                        Ok((decks, session))
                    };
                    let result = match build() {
                        Ok((decks, session)) => {
                            writer.trial_prefix =
                                Some(self.corner(&decks, writer.table.json).prefix);
                            writer
                                .trial_columns(run, &session.scalar_labels(&decks, self.flags))?;
                            worker
                                .use_session(session)
                                .map_err(|e| format!("MC run {run}: {e}"))?;
                            match worker.session.bind(&decks, self.flags, false, run) {
                                Ok(trial) => worker.session.run(&worker.runner, trial, None),
                                Err(e) if e.is::<boundary::TrialCircuitError>() => Err(e),
                                Err(e) => return Err(format!("MC run {run}: {e}")),
                            }
                        }
                        Err(e) => Err(e),
                    };
                    let (values, completed) = match result {
                        Ok(r) => {
                            let verdict = checks.record(writer, run, r.checks)?;
                            if let (Some(counts), Some(trial)) = (&mut writer.counters, r.counters)
                            {
                                counts.merge(trial);
                            }
                            (
                                Ok(r.values.into_iter().map(|(_, v)| v).collect()),
                                Some(CompletedTrial {
                                    hashes: [r.trajectory_hash, r.event_hash],
                                    verdict,
                                    unresolved: r.unresolved_scalars,
                                }),
                            )
                        }
                        #[cfg(unix)]
                        Err(e) if e.is::<boundary::PeerStartError>() => return Err(e.to_string()),
                        Err(e) if e.is::<PeerStartError>() => return Err(e.to_string()),
                        // Digital peer and readout errors are local to this trial.
                        // Analog solver errors also determine the command status.
                        Err(e)
                            if e.is::<zams_api::AmsError>()
                                || e.downcast_ref::<boundary::TrialCircuitError>()
                                    .is_some_and(|err| err.numerical()) =>
                        {
                            (Err(e), None)
                        }
                        Err(e) => (Err(TrialInputError(e).into()), None),
                    };
                    writer.scalar_row(run, draw, values, completed)?;
                }
                Ok(())
            },
        )?;
        table.mc_files = batches.paths;
        Ok(table)
    }
}

/// Prefer the unsampled deck for the schema. Native SPICE parameters can still
/// draw during elaboration, so recover from a bad template using a loadable die.
/// Every actual draw is evaluated by the worker and keeps its original row.
fn prepare_corner(
    plans: &[(String, DeckPlan)],
    point: usize,
    settings: &Session,
    cache: &ModelCache,
    flags: &Flags,
    mc: Option<(u64, &Distribution)>,
) -> Result<(Decks, Session)> {
    let load = |candidate| -> Result<_> {
        let mut decks = load_point(plans, point, candidate, cache)?;
        let session = settings.for_decks(&mut decks)?;
        Ok((decks, session))
    };
    let Some((runs, distribution)) = mc else {
        return load(Some(0));
    };
    let mut first_error = None;
    let retries = if plans.iter().any(|(_, plan)| plan.resample_params) {
        runs
    } else {
        0
    };
    for candidate in std::iter::once(None).chain((0..retries).map(Some)) {
        let err = match load(candidate) {
            Ok((mut decks, session)) => {
                if let Some((source, mean, _)) = &distribution.source {
                    Batch::set_draw(&mut decks, source, *mean)?;
                }
                let validation = session
                    .bind(&decks, flags, false, candidate.unwrap_or(0))
                    .map(drop);
                match validation {
                    Ok(()) => return Ok((decks, session)),
                    Err(e) => match e.downcast_ref::<boundary::TrialCircuitError>() {
                        Some(err) if err.numerical() => return Ok((decks, session)),
                        Some(_) => e,
                        None => return Err(e),
                    },
                }
            }
            Err(e) => e,
        };
        first_error.get_or_insert(err);
    }
    Err(first_error.expect("nominal deck was attempted"))
}

fn grid(
    flags: &Flags,
    json: bool,
    include_dirs: &[PathBuf],
    mc: Option<(u64, &Distribution)>,
    mut evaluate: impl FnMut(&Batch, usize, Decks, Table) -> Result<Table>,
) -> Result<()> {
    sweep::write_mc_tables(json, mc.is_none(), |emit| {
        let clock = boundary::Clock::from_flags(flags)?;
        let deck_flags = boundary::deck_flags(flags);
        let (map, inputs) = boundary::read_project(
            flags,
            include_dirs,
            &deck_flags,
            |island, (cards, rc), map, needs_probe| {
                let config = cards.cosim_config.clone();
                let probe = if needs_probe {
                    DeckPlan::new(&cards, &deck_flags, rc.clone())
                        .ok()
                        .and_then(|plan| plan.point_for_run(0, 0, &plan.models).ok())
                        .and_then(|deck| {
                            deck.node_probe(island, |name, builder| {
                                map.bind_drivers(name, builder, 0)?;
                                Ok(())
                            })
                            .ok()
                        })
                } else {
                    None
                };
                Ok(((cards, rc), config, probe))
            },
        )?;
        let plans = inputs
            .iter()
            .map(|(name, (cards, rc))| {
                Ok((name.clone(), DeckPlan::new(cards, &deck_flags, rc.clone())?))
            })
            .collect::<Result<Vec<_>>>()?;
        let points = plans.iter().try_fold(1usize, |n, (_, p)| {
            n.checked_mul(p.template.point_count())
                .ok_or("cosim sweep point count overflow")
        })?;
        crate::limits::trials(points, mc.map_or(1, |(runs, _)| runs))?;
        let axes: Vec<_> = plans
            .iter()
            .flat_map(|(name, plan)| {
                plan.template
                    .axes()
                    .into_iter()
                    .map(|a| boundary::qualified(name, &a))
            })
            .collect();
        let cache = ModelCache::default();
        // The peer is retimed to each actual trial. Its initial configuration
        // and the scalar schema do not require draw zero to have a valid stop.
        let settings = Session::new(flags, map, clock.quantum.seconds(), clock)?;
        settings.prepare_vector_labels(flags, include_dirs)?;
        let mut corners =
            (0..points).map(|point| prepare_corner(&plans, point, &settings, &cache, flags, mc));
        let first = corners.next().ok_or("empty cosim sweep")??;
        let mut batch = Batch {
            plans: &plans,
            axes: &axes,
            runner: first.1.prepare_sv(flags, include_dirs)?,
            include_dirs,
            session: first.1.clone(),
            flags,
        };
        for (point, corner) in std::iter::once(Ok(first)).chain(corners).enumerate() {
            let (decks, session) = corner?;
            batch.use_session(session)?;
            let table = batch.corner(&decks, json);
            let table = evaluate(&batch, point, decks, table).map_err(|e| {
                outcome::classify(e.as_ref()).error(format!("cosim sweep point {point}: {e}"))
            })?;
            emit(table)?;
        }
        Ok(axes)
    })
}

pub(in crate::analysis) fn run(flags: &Flags, json: bool) -> Result<()> {
    let spool = Spool::new(mc_workers(flags)?, flags)?;
    let runs = count(flags, "--runs")?;
    let distribution = Distribution::new(flags)?;
    let checks = MapChecks::default();
    // The thread budget is spent on independent digital/analog trials.
    let mut flags = flags.clone();
    flags.insert("--threads".into(), "1".into());
    grid(
        &flags,
        json,
        &[],
        Some((runs, &distribution)),
        |batch, point, decks, table| {
            batch.trials(point, decks, table, &spool, (runs, &distribution), &checks)
        },
    )?;
    outcome::field("map_violations", checks.violations.into_inner().to_string());
    outcome::field(
        "map_inconclusive",
        checks.inconclusive.into_inner().to_string(),
    );
    spool.status()
}

/// A standalone sweep evaluates the same die as ordinary cosim at every corner.
pub(in crate::analysis) fn scalar_sweep(
    flags: &Flags,
    json: bool,
    include_dirs: &[PathBuf],
) -> Result<()> {
    grid(
        flags,
        json,
        include_dirs,
        None,
        |batch, point, decks, mut table| {
            let verify = flags.contains_key("--verify-timing");
            let mut labels = batch.session.scalar_labels(&decks, flags);
            let trial = batch.session.bind(&decks, flags, false, 0)?;
            if verify {
                labels.extend(trial.uncertainty_labels());
            }
            batch.columns(&mut table, vec!["point".into()], &labels)?;
            // Only the serial sweep owns the phase. MC trials share the session.
            outcome::phase(Exit::Exec);
            let mut result = batch.session.run(&batch.runner, trial, None)?;
            if verify {
                batch
                    .session
                    .verify_timing(&decks, flags, &batch.runner, &mut result)?;
            }
            result.verdicts(Some(point));
            if result
                .values
                .iter()
                .any(|(_, value)| value.is_some_and(|v| !v.is_finite()))
            {
                return Err(format!("non-finite scalar in sweep point {point}").into());
            }
            outcome::phase(Exit::Input);
            let missing = table.missing();
            let quote = if json { "\"" } else { "" };
            table.row_with(|out| {
                write!(out, "{point}").unwrap();
                let checks = if verify { result.timing_checks() } else { &[] };
                let scalars = result.values.iter().map(|(_, v)| *v);
                for value in scalars.chain(checks.iter().map(|c| c.uncertainty)) {
                    match value {
                        Some(v) => write!(out, ",{v}").unwrap(),
                        None => write!(out, ",{missing}").unwrap(),
                    }
                }
                for hash in [result.trajectory_hash, result.event_hash] {
                    write!(out, ",{quote}{hash:016x}{quote}").unwrap();
                }
            });
            Ok(table)
        },
    )
}
