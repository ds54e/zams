//! In-process CX transients with no file outputs. The ordinary front end still selects
//! conditional cards and resolves all expressions for each distinct point.
use super::Corner;
use crate::deck::{DeckPlan, LoadedDeck, ModelCache, Probe};
use crate::probe_core::{waveform_labels, PrintGrid, PrintSample};
use crate::wave::raw::{bind_signal, BoundSignal};
use crate::{measure, sim, Result};
use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::Path;
use std::process::Output;
use std::sync::atomic::{AtomicUsize, Ordering};
use zams_solve::{BranchPool, Circuit};

type Flags = BTreeMap<String, String>;

fn options(corner: &Corner) -> Option<Flags> {
    let args = ["--netlist".into(), corner.file.clone()]
        .into_iter()
        .chain(corner.args().cloned());
    let mut flags = crate::parse_flags(
        args,
        &[
            "--netlist",
            "--probe",
            "--set",
            "--temp",
            "--param-seed",
            "--threads",
            "--json",
            "--osdi",
        ],
    )
    .ok()??;
    if crate::outcome::json() {
        flags.insert("--json".into(), String::new());
    }
    flags.insert("info command".into(), "sim".into());
    Some(flags)
}

fn load(flags: &Flags) -> Option<crate::cards::Cards> {
    let (cards, _) =
        crate::deck::load_inputs(Path::new(&flags["--netlist"]), flags, false, Some("tran"))
            .ok()?;
    if cards.control.present
        || cards.saves_for("tran").requested()
        || !cards.spectre.is_empty()
        || cards.has_control_output
    {
        return None;
    }
    Some(cards)
}

fn supported(d: &LoadedDeck) -> bool {
    d.extra.is_empty()
        && d.typed.is_empty()
        && d.nports.is_empty()
        && d.rf.lines.is_empty()
        && d.rf.ports.is_empty()
        && d.soa.is_empty()
        && d.four.is_empty()
        && d.info.is_none()
        && !d.save_currents()
        && !d.options.contains_key("chgtol")
        && !d.uic
        && d.osdi_warnings(true).next().is_none()
}

struct Template {
    deck: LoadedDeck,
    circuit: Circuit,
    // Stage only bounded CSV previews before committing to this path.
    csv_budget: AtomicUsize,
}

impl Template {
    fn new(plan: &DeckPlan<'_>) -> Option<Self> {
        let deck = plan.point(0, &plan.models).ok()?;
        if !supported(&deck) {
            return None;
        }
        let circuit = deck.circuit().ok()?;
        Some(Self {
            deck,
            circuit,
            csv_budget: AtomicUsize::new(64 << 20),
        })
    }

    fn bind(&self, deck: &LoadedDeck) -> Result<Circuit> {
        let base = &self.deck;
        if std::ptr::eq(base, deck) {
            // Simulator::new creates a fresh workspace and native arenas.
            return Ok(self.circuit.clone());
        }
        if base.same_non_element_state(deck) {
            if let Some(worker) = base.replay_sweep_edits(&self.circuit, deck) {
                return Ok(worker);
            }
        }
        if !base.same_sweep_topology(deck) {
            return deck.circuit();
        }
        // Temperature, model and passive edits must go through the ordinary
        // stamp laws. Only the topology and symbolic schedule may survive.
        match self.circuit.restamp_sweep(deck.builder()?) {
            Ok(worker) => Ok(worker),
            Err(_) => deck.circuit(),
        }
    }
}

struct Row {
    evidence: Option<(
        zams_api::result_v3::ResolvedPolicy,
        zams_api::result_v3::Determinism,
    )>,
    body: String,
    log: Vec<u8>,
}

fn transient(
    template: &Template,
    deck: &LoadedDeck,
    flags: &Flags,
    axes: &[String],
    index: usize,
) -> Result<Row> {
    if !supported(deck) {
        return Err("requires independent sim".into());
    }
    let circuit = template.bind(deck)?;
    let json = flags.contains_key("--json");
    let mut labels = waveform_labels(axes);
    let mut signals = Vec::new();
    if let Some(list) = flags.get("--probe") {
        for name in crate::deck::probe::list(list) {
            let label = Probe::waveform(name)?.to_string();
            signals.push(bind_signal(deck, &circuit, &label)?);
            labels.push(label);
        }
    }
    if !json && signals.is_empty() && !deck.measures.iter().any(|m| m.analysis == "tran") {
        return Err("missing --probe".into());
    }
    let (dt, stop) = deck.tran.ok_or("missing .tran")?;
    let csv = !json && !signals.is_empty();
    let mut body = String::new();
    let mut line = String::new();
    if csv {
        let count = ((stop - deck.tran_start) / dt).ceil() as usize;
        let bytes = count
            .saturating_add(2)
            .saturating_mul(labels.len())
            .saturating_mul(32);
        template
            .csv_budget
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |budget| {
                budget.checked_sub(bytes)
            })
            .map_err(|_| "waveform needs streaming output")?;
        if index == 0 {
            for (i, label) in labels.iter().enumerate() {
                if i != 0 {
                    body.push(',');
                }
                if label.contains([',', '"', '\r', '\n']) {
                    write!(body, "\"{}\"", label.replace('"', "\"\""))?;
                } else {
                    body.push_str(label);
                }
            }
            body.push('\n');
        }
        let coords = axes
            .iter()
            .map(|name| deck.coordinates.get(name).copied().unwrap_or(f64::NAN))
            .collect::<Vec<_>>();
        sim::append_csv_fields(&mut line, &coords);
    }
    let (mut config, _) =
        crate::solver_options::Surface::Study.measurement_config(deck, &circuit, flags, stop)?;
    if config.noise_fmax.is_some() {
        return Err("requires independent noise stream".into());
    }
    config.osdi_workers = if flags.contains_key("--threads") {
        crate::analysis::threads(flags)?
    } else {
        1
    };
    config.observe_trajectory_hash = crate::outcome::json();
    let resistances = deck.resistances(&circuit)?;
    let mut sim = sim::start_transient(deck, circuit, config, &resistances)?;
    // Probes on purely algebraic decks request projection on the print
    // grid. Leave that operation, including peak tracking, to the writer.
    if flags.contains_key("--probe") && sim::project_algebraic(deck, &sim) {
        return Err("requires algebraic print grid".into());
    }
    let mut readings = measure::start(&deck.measures, "tran", &sim.circuit)?;
    measure::sample_state(&mut readings, 0., &sim.x);
    let jumps = sim::prepare_transient(&mut sim, deck, &resistances)?;
    let grid = PrintGrid::new(deck.tran_start, dt, stop);
    let mut cursor = grid.first_index();
    let mut complete = false;
    let prefix = line.len();
    sim::advance(
        &mut sim,
        deck,
        stop,
        &jumps,
        &resistances,
        &mut readings,
        |sim, step, _, landing| {
            while !complete {
                let (time, label) = grid.sample(cursor, &sim.config, &jumps);
                if time > step.end {
                    break;
                }
                let sample = PrintSample::at(
                    sim,
                    step,
                    time,
                    landing == sim::Landing::ModulationJump,
                    None,
                )?;
                if csv {
                    line.truncate(prefix);
                    sim::append_csv_fields(&mut line, &[label]);
                }
                // Behavioral voltage drives are excluded by supported().
                for &BoundSignal(p, n, law) in &signals {
                    let v = law.value(sample.node(p, None) - sample.node(n, None));
                    if !v.is_finite() {
                        return Err("non-finite sample".into());
                    }
                    if csv {
                        sim::append_csv_fields(&mut line, &[v]);
                    }
                }
                if csv {
                    body.push_str(&line);
                    body.push('\n');
                }
                complete = label == stop;
                cursor = cursor.checked_add(1).ok_or("print grid overflow")?;
            }
            Ok(())
        },
    )?;
    if !complete {
        return Err("missing final sample".into());
    }
    let mut measures = measure::Measurements::default();
    measures.record(&readings);
    measure::status(measures.diagnostics().next().is_some())?;
    let mut log = Vec::new();
    let mut metadata = String::new();
    if !axes.is_empty() {
        let mut coords = String::new();
        for name in axes {
            if let Some(value) = deck.coordinates.get(name).filter(|v| v.is_finite()) {
                if !coords.is_empty() {
                    coords.push(',');
                }
                zams_cli::append_json_string(&mut coords, name);
                write!(coords, ":{value:e}")?;
            }
        }
        if !deck.measures.is_empty() {
            log.extend_from_slice(format!("sweep {index} {{{coords}}}\n").as_bytes());
        }
        write!(metadata, r#","step":{index},"parameters":{{{coords}}}"#)?;
    }
    measures.report(&mut log)?;
    if !json {
        return Ok(Row {
            body,
            log,
            evidence: None,
        });
    }
    let evidence = if crate::outcome::json() {
        let policy = sim::append_run_policy(&mut metadata, &sim, false, 0)?;
        sim::append_ordering(&mut metadata, &sim);
        Some((policy, sim::determinism(&sim)))
    } else {
        None
    };
    let stats = sim.tral_stats();
    let body = format!(
        r#"{{"tstop":{stop:e},"t_last":{stop:e},"tral_enabled":{},"latent_hits":{},"active_evals":{}{metadata}{}}}"#,
        sim.config.tral.is_some(),
        stats.latent_hits,
        stats.active_evals,
        measures.fields()
    );
    Ok(Row {
        body,
        log,
        evidence,
    })
}

fn report(rows: Vec<Row>, json: bool) -> Option<Output> {
    let mut log = Vec::new();
    let mut body = String::new();
    if json {
        body.push_str(r#"{"runs":["#);
    }
    let mut outcome = crate::outcome::Outcome::default();
    for (i, row) in rows.into_iter().enumerate() {
        if let Some((policy, d)) = row.evidence {
            outcome.observe(Some(policy), d);
        }
        if json && i != 0 {
            body.push(',');
        }
        body.push_str(&row.body);
        log.extend(row.log);
    }
    if json {
        body.push_str("]}");
        body = crate::machine::render("sim", &body, &outcome, false).ok()?;
    }
    Some(Output {
        status: Default::default(),
        stdout: body.into_bytes(),
        stderr: log,
    })
}

// Preserve point order and the full, untruncated per-corner report. No
// solver results are memoized, including for repeated corner filenames.
pub(super) fn reports(corners: &[Corner], jobs: usize) -> Option<Vec<Output>> {
    let flags = corners.iter().map(options).collect::<Option<Vec<_>>>()?;
    let first = &flags[0];
    let cards = load(first)?;
    let plan = DeckPlan::new(&cards, first, None).ok()?;
    if corners.len() == 1 && plan.template.point_count() == 1 {
        return None;
    }
    let template = Template::new(&plan)?;
    let solve = |plan: &DeckPlan<'_>, flags: &Flags, workers, original| {
        let axes = plan.template.axes();
        let rows = BranchPool::map_sweep(
            plan.template.point_count(),
            workers,
            || Ok(ModelCache::default()),
            |cache, i| {
                let die;
                let deck = if original && i == 0 {
                    &template.deck
                } else {
                    let Ok(point) = plan.point(i, cache) else {
                        return Ok(None);
                    };
                    die = point;
                    &die
                };
                Ok(transient(&template, deck, flags, &axes, i).ok())
            },
        )
        .ok()?;
        report(
            rows.into_iter().collect::<Option<_>>()?,
            flags.contains_key("--json"),
        )
    };
    if corners.len() == 1 {
        return Some(vec![solve(&plan, first, jobs, true)?]);
    }
    let corner = |options: &Flags| {
        if options == first {
            return solve(&plan, first, 1, true);
        }
        // The seed belongs to the elaboration key, not the input reader.
        // Reuse parsed cards for independent Gaussian parameter draws.
        let local;
        let inputs = if ["--netlist", "--temp", "--set", "--osdi"]
            .iter()
            .all(|key| options.get(*key) == first.get(*key))
        {
            &cards
        } else {
            local = load(options)?;
            &local
        };
        let plan = DeckPlan::new(inputs, options, None).ok()?;
        solve(&plan, options, 1, false)
    };
    BranchPool::map_sweep(corners.len(), jobs, || Ok(()), |_, i| Ok(corner(&flags[i])))
        .ok()?
        .into_iter()
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[cfg(unix)]
    #[test]
    fn pvt_corners_replay_after_failed_qualification() -> Result<()> {
        use crate::deck::trial_audit as audit;
        use crate::{outcome, Exit};

        crate::command_tests::isolated(&[], || {
            let dir = crate::Scratch::new()?;
            let libraries = audit::libraries(&dir.0)?;
            let mut corners = Vec::new();
            for (name, temp, supply, offset, mode) in [
                ("ff", -40, 1.9, -0.02, 0),
                ("ss", 125, 1.5, 0.05, 2),
                ("bad", 65, 1.7, 0.003, 0),
            ] {
                let file = dir.0.join(format!("{name}.sp"));
                std::fs::write(
                    &file,
                    format!(
                        "corner {name}
.param vcc=1.8
.model dut mos4 delvto={offset}
N1 out gate 0 0 dut rd=10 stateful_mode={mode}
Vdd dd 0 {{vcc}}
{}",
                        audit::LOAD
                    ),
                )?;
                corners.push(Corner {
                    name: name.into(),
                    file: file.display().to_string(),
                    options: vec![
                        ("--probe".into(), "v(out),v(dd)".into()),
                        ("--osdi".into(), libraries.clone()),
                        ("--temp".into(), temp.to_string()),
                        ("--set".into(), format!("vcc={supply}")),
                    ],
                });
            }
            let flags: Vec<_> = corners.iter().map(|c| options(c).unwrap()).collect();
            let cards: Vec<_> = flags.iter().map(|f| load(f).unwrap()).collect();
            let plans = || {
                cards
                    .iter()
                    .zip(&flags)
                    .map(|(c, f)| DeckPlan::new(c, f, None))
                    .collect::<Result<Vec<_>>>()
            };
            // As in sim, native setup runs during input qualification.
            outcome::phase(Exit::Input);
            let mut cold = Vec::new();
            let mut previews = Vec::new();
            for (i, plan) in plans()?.into_iter().enumerate() {
                let deck = plan.point(0, &plan.models)?;
                cold.push(audit::observe(&deck, deck.circuit(), outcome::classify)?);
                if cold[i].exit == Exit::Ok {
                    let t = Template::new(&plan).unwrap();
                    let row = transient(&t, &t.deck, &flags[i], &plan.template.axes(), 0)?;
                    previews.push(row);
                }
            }
            audit::check_references(&cold, Exit::Input);
            assert_ne!(cold[0].qualification(), cold[1].qualification());
            for workers in [1, 4, 8] {
                for order in audit::ORDERS {
                    let plans = plans()?;
                    let template = Template::new(&plans[0]).unwrap();
                    // reports() discards the entire preview on a failed bind.
                    // Inspect every point before that reduction, including
                    // the next X on the very same worker and cache.
                    BranchPool::map_sweep(
                        8,
                        workers,
                        || Ok(ModelCache::default()),
                        |cache, _| {
                            for i in order {
                                let deck = plans[i].point(0, cache).unwrap();
                                let actual =
                                    audit::observe(&deck, template.bind(&deck), outcome::classify)
                                        .unwrap();
                                assert_eq!(actual, cold[i], "{workers}T {order:?} corner {i}");
                            }
                            Ok(())
                        },
                    )?;
                    let mut sweep: Vec<_> = order
                        .into_iter()
                        .cycle()
                        .take(8)
                        .enumerate()
                        .map(|(step, i)| Corner {
                            name: format!("{}-{step}", corners[i].name),
                            file: corners[i].file.clone(),
                            options: corners[i].options.clone(),
                        })
                        .collect();
                    assert!(reports(&sweep, workers).is_none());
                    // The same study without the bad corner must take the
                    // in-process path and publish every waveform and log.
                    sweep.retain(|c| c.file != corners[2].file);
                    let rows = reports(&sweep, workers).unwrap();
                    assert_eq!(rows.len(), sweep.len());
                    for (row, corner) in rows.iter().zip(&sweep) {
                        let expected = &previews[usize::from(corner.file == corners[1].file)];
                        assert!(row.status.success());
                        let body = if flags[0].contains_key("--json") {
                            let mut report = outcome::Outcome::default();
                            let (policy, d) = expected.evidence.clone().unwrap();
                            report.observe(Some(policy), d);
                            crate::machine::render(
                                "sim",
                                &format!(r#"{{"runs":[{}]}}"#, expected.body),
                                &report,
                                false,
                            )?
                        } else {
                            expected.body.clone()
                        };
                        assert_eq!(row.stdout, body.as_bytes());
                        assert_eq!(row.stderr, expected.log);
                    }
                }
            }
            Ok(())
        })
    }

    #[test]
    fn supported_grid_is_solved_in_process_and_file_outputs_are_deferred() -> Result<()> {
        let scratch = crate::Scratch::new()?;
        let path = scratch.0.join("grid.sp");
        std::fs::write(&path, "RC sweep\n.param vcc=1\nVdd x 0 {vcc}\nR1 x out 1k\nC1 out 0 1p\n.tran 1n 5n\n.meas tran vfinal find v(out) at=5n\n.end")?;
        let mut corners = [Corner {
            name: "tt".into(),
            file: path.to_str().unwrap().to_owned(),
            options: vec![
                ("--probe".into(), "v(out)".into()),
                ("--set".into(), "vcc=1,1.1".into()),
                ("--temp".into(), "-20,85".into()),
                ("--json".into(), String::new()),
            ],
        }];
        let shared = reports(&corners, 4).expect("supported in-process sweep");
        let body = std::str::from_utf8(&shared[0].stdout)?;
        assert_eq!(body.matches("\"measurements\"").count(), 4);
        corners[0]
            .options
            .push(("--raw-out".into(), "data.raw".into()));
        assert!(reports(&corners, 4).is_none());
        Ok(())
    }
}
