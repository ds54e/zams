pub(super) mod cosim;
mod high_sigma;
#[cfg(test)]
mod mfmc_tests;
mod sampling;
pub(super) mod scalar;
pub(super) mod summary;
use super::*;
use scalar::{mc_range, ScalarRequest};
use zams_cli::mfmc_driver::{
    CompletedSample, Fidelity, MfmcCircuitDriver, MfmcOutcome, BUDGET_FLAG,
};
use zams_solve::mfmc::{FallbackReason, MfmcConfig};

use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::{Mutex, OnceLock};
use std::{fs::File, io::BufWriter, path::PathBuf};

pub(super) fn check_budget(flags: &Flags, corners: usize) -> Result<()> {
    if flags.contains_key("--firstrun")
        && (flags.contains_key("--method")
            || flags.contains_key(BUDGET_FLAG)
            || flags.get("--analysis").is_some_and(|s| s == "cosim"))
    {
        return Err("--firstrun requires ordinary scalar Monte Carlo".into());
    }
    if let Some(method) = sampling::Method::parse(flags).map_err(crate::usage_error)? {
        return crate::limits::trials(corners, method.runs).map_err(crate::usage_error);
    }
    if let Some(method) = flags.get("--method") {
        return high_sigma::validate(method, flags, corners).map_err(crate::usage_error);
    }
    let range = mc_range(flags)?;
    crate::limits::trials(corners, range.end - range.start)
}

// Only ordinary scalar DC trials replay Spectre curves. Explicit restart=no
// on an arbitrary parameter block would require a separate replay policy.
pub(super) fn check_sweeps(cards: &crate::cards::Cards, flags: &Flags) -> Result<()> {
    let replay =
        cards.scalar_dc && !flags.contains_key("--method") && !flags.contains_key(BUDGET_FLAG);
    for rows in cards.spectre.iter().filter_map(|t| t.rows.as_ref()) {
        let axis = rows.innermost();
        if axis.restart_no && !(replay && axis.dc_operating_points) {
            return Err(format!(
                "{}: MC restart=no requires ordinary --analysis dc with a replayable innermost DC source sweep",
                axis.origin
            )
            .into());
        }
        if axis.dc_parameter && cards.scalar_dc && !replay {
            return Err(format!(
                "{}: an inline dc param= curve requires ordinary scalar Monte Carlo",
                axis.origin
            )
            .into());
        }
    }
    Ok(())
}

pub(super) fn min_yield(flags: &Flags) -> Result<Option<f64>> {
    let Some(pct) = flags.get("--min-yield") else {
        return Ok(None);
    };
    if !flags.contains_key("--spec") {
        return Err("--min-yield requires --spec".into());
    }
    let target = pct
        .parse::<f64>()
        .ok()
        .filter(|n| (0.0..=100.0).contains(n))
        .ok_or("--min-yield requires a percentage from 0 through 100")?;
    Ok(Some(target))
}

fn emit_stb_warning(message: &str) {
    let _ = writeln!(std::io::stderr(), "{message}");
    if crate::outcome::json() {
        crate::outcome::report().diagnostic("STB_PROBE_ORIENTATION", "warning", message);
    }
}

pub(super) struct Spool {
    directory: crate::Scratch,
    workers: usize,
    summary: bool,
    autonomous: bool,
    raw: bool,
    specs: Vec<summary::Spec>,
    failures: AtomicU64,
    assertions: AtomicU64,
    min_yield_pct: Option<f64>,
    below_target: AtomicU64,
    stb_warning: Mutex<Option<(usize, u64, String)>>,
}

#[derive(Default)]
struct Batches {
    run_offset: u64,
    paths: Vec<PathBuf>,
    bound: bool,
    binding_error: bool,
    samples: Vec<raw::Sample>,
}

impl Batches {
    fn write_trials(
        &self,
        file: RawOutput<'_>,
        labels: &[String],
        probes: usize,
        analysis: &str,
    ) -> Result<()> {
        // MC reduces each run to a single scalar snapshot. There is no
        // time or frequency sweep axis in that report.
        let name = match analysis {
            "op" => "Operating Point",
            "dc" => "DC Analysis",
            "tran" => "Transient Analysis",
            "ac" => "AC Analysis (final magnitude)",
            "stb" => "Stability Analysis",
            "hb" => "Harmonic Balance Analysis",
            _ => return Err(format!("unsupported MC RAW analysis {analysis}").into()),
        };
        let signals: Vec<_> = labels.iter().map(String::as_str).collect();
        let rows: Vec<_> = self.samples.chunks_exact(signals.len()).collect();
        let trials: Vec<_> = rows
            .iter()
            .map(|row| raw::RawPlot {
                title: "Zams Monte Carlo",
                analysis: raw::RawAnalysis::Snapshot { probes, name },
                encoding: file.encoding,
                signals: &signals,
                rows: std::slice::from_ref(row),
            })
            .collect();
        file.publish(|path| raw::mc_multi_plot_from(path, &trials, self.run_offset))
    }
}

// Binding failures on a conditional topology can be local to a trial.
// Compact OP reports cannot express an invalid input in a status column.
#[derive(Debug)]
pub(super) struct TrialInputError(pub(super) Box<dyn std::error::Error>);

impl std::fmt::Display for TrialInputError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}

impl std::error::Error for TrialInputError {}

fn source_error(
    die: &LoadedDeck,
    name: &str,
    value: f64,
    error: Box<dyn std::error::Error>,
) -> Box<dyn std::error::Error> {
    // A finite draw can overflow after applying M. Keep numerical failures
    // distinct from a sampled branch losing its independent source.
    if !value.is_finite()
        || die
            .current_multiplier(name)
            .is_some_and(|m| !(m * value).is_finite())
    {
        error
    } else {
        Box::new(TrialInputError(error))
    }
}

enum Report {
    Rows(BufWriter<File>),
    Summary(summary::Samples),
}

struct Writer<'a> {
    table: &'a Table,
    metrics: &'a [String],
    autonomous: bool,
    positions: Option<Vec<usize>>,
    counters: Option<PhaseCounters>,
    first_trial: usize,
    run_offset: u64,
    trial_prefix: Option<String>,
    report: Report,
    failures: u64,
    assertions: &'a AtomicU64,
    diagnostics: BufWriter<File>,
    first: bool,
    bound: bool,
    binding_error: bool,
    raw_width: usize,
    samples: Vec<raw::Sample>,
}

impl Writer<'_> {
    // Checks index this report's rows, even if the absolute run exceeds usize.
    fn trial_point(&self, run: u64) -> std::result::Result<usize, String> {
        run.checked_sub(self.run_offset)
            .and_then(|local| usize::try_from(local).ok())
            .and_then(|local| self.first_trial.checked_add(local))
            .ok_or_else(|| "MC trial index overflow".into())
    }

    // A conditional .meas card can disappear on a draw. Leave its cell
    // unresolved without shifting any later values into the wrong spec.
    fn trial_columns(&mut self, run: u64, labels: &[String]) -> std::result::Result<(), String> {
        self.positions = if labels == self.metrics {
            None
        } else {
            let mut positions = Vec::with_capacity(labels.len());
            for label in labels {
                let Some(index) = self
                    .metrics
                    .iter()
                    .position(|s| crate::cosim::scalar_matches(s, label))
                else {
                    return Err(format!("MC run {run} changed the measurement columns"));
                };
                if positions.contains(&index) {
                    return Err(format!("MC run {run} repeated measurement {label}"));
                }
                positions.push(index);
            }
            Some(positions)
        };
        if let Report::Summary(samples) = &mut self.report {
            samples.observe_columns(self.positions.as_deref());
        }
        Ok(())
    }

    fn row(
        &mut self,
        draw: Option<f64>,
        values: &[Option<f64>],
        unresolved: bool,
        fields: impl std::fmt::Display,
    ) -> std::result::Result<(), String> {
        // Record before the summary reduction. A failed run still occupies
        // its original trial number, with the same missing fields as CSV.
        for i in 0..self.raw_width {
            let value = values.get(i).copied().flatten().unwrap_or(f64::NAN);
            self.samples.push(raw::Sample::Real(value));
        }
        let rows = match &mut self.report {
            Report::Rows(rows) => rows,
            Report::Summary(samples) => {
                samples.record(draw, values, unresolved);
                return Ok(());
            }
        };
        let (open, close) = self.table.delimiters(self.first);
        let prefix = self.trial_prefix.take();
        let prefix = prefix.as_ref().unwrap_or(&self.table.prefix);
        writeln!(rows, "{open}{prefix}{fields}{close}").map_err(|e| e.to_string())?;
        self.first = false;
        Ok(())
    }

    fn scalar_row(
        &mut self,
        run: u64,
        draw: Option<f64>,
        result: Result<Vec<Option<f64>>>,
        cosim: Option<cosim::CompletedTrial>,
    ) -> std::result::Result<(), String> {
        let missing = self.table.missing();
        // A finite mean and sigma can still overflow on a particular trial.
        // Keep the source diagnostic even if a card setter caught it first.
        let overflow = draw.is_some_and(|x| !x.is_finite());
        let result = result.and_then(|mut values| {
            let width = self.positions.as_ref().map_or(self.metrics.len(), Vec::len);
            if values.len() != width {
                return Err("unexpected MC scalar count".into());
            }
            if let Some(positions) = &self.positions {
                let mut aligned = vec![None; self.metrics.len()];
                for (&index, value) in positions.iter().zip(values) {
                    aligned[index] = value;
                }
                values = aligned;
            }
            if !overflow && values.iter().flatten().all(|v| v.is_finite()) {
                Ok(values)
            } else {
                Err("non-finite scalar result".into())
            }
        });
        let status_column = self
            .table
            .columns
            .get(1 + usize::from(draw.is_some()))
            .is_some_and(|key| key == "status");
        let solved = result.is_ok();
        let verdict = cosim.as_ref().map_or(crate::Exit::Ok, |c| c.verdict);
        let values = match result {
            Ok(values) => values,
            Err(e) => {
                if crate::orbit_diagnostic(&e.to_string()).is_some() {
                    return Err(format!("MC run {run}: {e}"));
                }
                // Binding assertions already contributed their verdict.
                let assertion = matches!(
                    crate::outcome::classify(e.as_ref()),
                    crate::Exit::Fail | crate::Exit::Inconclusive
                );
                if !assertion {
                    if overflow
                        || matches!(self.report, Report::Summary(_))
                        || !e.is::<TrialInputError>()
                    {
                        self.failures += 1;
                    } else if !status_column {
                        // Compact OP rows have no status field to report an invalid draw.
                        return Err(format!("MC run {run}: {e}"));
                    }
                }
                writeln!(self.diagnostics, "MC run {run}: {e}").map_err(|e| e.to_string())?;
                let cells = if assertion {
                    self.assertions.fetch_add(1, Ordering::Relaxed);
                    self.metrics.len()
                } else {
                    0
                };
                vec![None; cells]
            }
        };
        // A missing conditional column still counts even when a cosim
        // trial has a verdict for every scalar it actually produced.
        let unresolved = match &cosim {
            Some(info) if solved => {
                info.unresolved
                    || self
                        .positions
                        .as_ref()
                        .is_some_and(|p| p.len() < values.len())
            }
            _ => values.contains(&None),
        };
        // Binding map verdicts have already been recorded. Keep the
        // scalar values and hashes of a completed run even on a failure.
        let status = if !solved || verdict == crate::Exit::Fail {
            "failed"
        } else if verdict == crate::Exit::Inconclusive {
            "unresolved"
        } else if !self.autonomous && unresolved {
            let mut check = crate::outcome::Check::new(
                "unresolved measurement",
                "measure",
                crate::Exit::Inconclusive,
            );
            check.point = Some(self.trial_point(run)?);
            crate::outcome::check(check);
            "unresolved"
        } else {
            "ok"
        };
        let width = self.table.columns.len();
        let quote = if self.table.json { "\"" } else { "" };
        let fields = std::fmt::from_fn(|out| {
            write!(out, "{run}")?;
            if let Some(v) = draw {
                if v.is_finite() {
                    write!(out, ",{v}")?;
                } else {
                    write!(out, ",{missing}")?;
                }
            }
            if status_column {
                write!(out, ",{quote}{status}{quote}")?;
            }
            if !solved {
                let written = 1 + usize::from(status_column) + usize::from(draw.is_some());
                for _ in written..width {
                    write!(out, ",{missing}")?;
                }
            } else {
                for value in &values {
                    match value {
                        Some(v) => write!(out, ",{v}")?,
                        None => write!(out, ",{missing}")?,
                    }
                }
                if let Some(trial) = &cosim {
                    for hash in trial.hashes {
                        write!(out, ",{quote}{hash:016x}{quote}")?;
                    }
                }
            }
            Ok(())
        });
        self.row(draw, &values, unresolved, fields)
    }
}

impl Spool {
    pub(super) fn new(workers: usize, flags: &Flags) -> Result<Self> {
        let specs = flags
            .get("--spec")
            .into_iter()
            .flat_map(|s| s.split('\0'))
            .map(summary::Spec::parse)
            .collect::<Result<Vec<_>>>()?;
        Ok(Self {
            raw: flags.contains_key("--raw-out") || flags.contains_key("-o"),
            autonomous: flags.contains_key("--autonomous"),
            summary: hb::summary::requested(flags)? || !specs.is_empty(),
            specs,
            failures: AtomicU64::default(),
            assertions: AtomicU64::default(),
            min_yield_pct: min_yield(flags)?,
            below_target: AtomicU64::default(),
            stb_warning: Mutex::default(),
            directory: crate::Scratch::new()?,
            workers,
        })
    }

    // Report failures only after every corner's summary has been published.
    pub(super) fn status(&self) -> Result<()> {
        if let Some((_, _, message)) = self.stb_warning.lock().unwrap().take() {
            emit_stb_warning(&message);
        }
        let assertions = self.assertions.load(Ordering::Relaxed);
        if assertions > 0 {
            let _ = writeln!(
                std::io::stderr(),
                "MC failed or unknown assertions: {assertions}"
            );
        }
        let failed = self.failures.load(Ordering::Relaxed);
        if failed > 0 {
            return Err(crate::outcome::execution(format!(
                "MC solver failures: {failed}"
            )));
        }
        if let Some(target) = self.min_yield_pct {
            let missed = self.below_target.load(Ordering::Relaxed);
            if missed > 0 {
                return Err(crate::Exit::Fail.error(format!(
                    "MC joint yield below --min-yield {target}% at {missed} corner(s)"
                )));
            }
        }
        Ok(())
    }

    // Stage ordered worker ranges on disk so even a late schema failure
    // leaves stdout empty. Only an explicit summary retains samples for
    // exact quantiles. Never round a partial sum at a worker boundary.
    fn batches(
        &self,
        point: usize,
        range: std::ops::Range<u64>,
        table: &mut Table,
        metrics: &mut Vec<String>,
        resample: bool,
        solve: impl Fn(std::ops::Range<u64>, &mut Writer<'_>) -> Result<()> + Sync,
    ) -> Result<Batches> {
        // Conditional cards may be absent from the nominal deck. Reserve
        // their slots before dispatch so RAW and summary use the same columns.
        let nominal = metrics.len();
        let limits = self
            .specs
            .iter()
            .map(|spec| spec.bind(metrics, nominal, resample))
            .collect::<Result<Vec<_>>>()?;
        let metrics = metrics.as_slice();
        let mut samples: Option<summary::Samples> = None;
        let runs = range.end - range.start;
        let first_trial = table
            .run
            .checked_mul(usize::try_from(runs)?)
            .ok_or("MC trial index overflow")?;
        let batches = trial_batches(runs, self.workers, |trials| {
            let path = self.directory.0.join(format!("{point}-{}", trials.start));
            let file = |p| File::create(p).map(BufWriter::new);
            let mut writer = Writer {
                autonomous: self.autonomous,
                table,
                raw_width: if self.raw { metrics.len() } else { 0 },
                samples: Vec::new(),
                metrics,
                positions: None,
                counters: table.counters.as_ref().map(|_| PhaseCounters::default()),
                first_trial,
                run_offset: range.start,
                trial_prefix: None,
                first: true,
                failures: 0,
                assertions: &self.assertions,
                report: if self.summary {
                    Report::Summary(summary::Samples::new(
                        metrics.len(),
                        &limits,
                        self.autonomous,
                    ))
                } else {
                    Report::Rows(file(path.clone())?)
                },
                bound: false,
                binding_error: false,
                diagnostics: file(path.with_extension("err"))?,
            };
            // Partition locally, then use the absolute index for every draw,
            // circuit rebuild, noise seed and output row in the worker.
            solve(
                range.start + trials.start..range.start + trials.end,
                &mut writer,
            )?;
            let samples = match writer.report {
                Report::Rows(mut rows) => {
                    rows.flush()?;
                    None
                }
                Report::Summary(samples) => Some(samples),
            };
            writer.diagnostics.flush()?;
            Ok((
                path,
                writer.counters,
                writer.failures,
                samples,
                writer.bound,
                writer.binding_error,
                writer.samples,
            ))
        })?;
        let mut result = Batches {
            run_offset: range.start,
            ..Default::default()
        };
        let mut failed = 0;
        for (path, counters, failures, batch, bound, binding_error, raw) in batches {
            failed += failures;
            result.samples.extend(raw);
            result.bound |= bound;
            result.binding_error |= binding_error;
            if let Some(batch) = batch {
                match &mut samples {
                    Some(all) => all.append(batch),
                    None => samples = Some(batch),
                }
            }
            if let Some(counts) = counters {
                table.counters.get_or_insert_default().merge(counts);
            }
            result.paths.push(path);
        }
        if let Some(samples) = samples {
            let passed = samples.write(table, metrics, runs, failed, self.min_yield_pct)?;
            if let Some(target) = self.min_yield_pct {
                let actual = 100. * passed as f64 / (runs as f64);
                let verdict = if actual < target {
                    self.below_target.fetch_add(1, Ordering::Relaxed);
                    crate::Exit::Fail
                } else {
                    crate::Exit::Ok
                };
                let mut check = crate::outcome::Check::new("joint yield", "min_yield", verdict);
                check.point = Some(point);
                check.min = Some(target);
                check.unit = Some("%");
                check.value = Some(actual);
                check.margin = Some(actual - target);
                crate::outcome::check(check);
            }
        }
        self.failures.fetch_add(failed, Ordering::Relaxed);
        Ok(result)
    }
}

struct Distribution {
    source: Option<(String, f64, f64)>,
    seed: u64,
}

impl Distribution {
    fn new(flags: &Flags) -> Result<Self> {
        let source = if !["--source", "--mean", "--sigma"]
            .iter()
            .any(|k| flags.contains_key(*k))
        {
            None
        } else {
            let name = required(flags, "--source")?.to_owned();
            let mean = scalar(flags, "--mean")?;
            let sigma = scalar(flags, "--sigma")?;
            if sigma < 0. {
                return Err("--sigma must be nonnegative".into());
            }
            Some((name, mean, sigma))
        };
        let seed = flags
            .get("--seed")
            .map(|s| crate::integer::<u64>(s))
            .transpose()
            .map_err(|_| "--seed requires an unsigned 64-bit integer")?
            .unwrap_or(0);
        Ok(Self { source, seed })
    }

    // The estimators replace the deck draws with one joint sample, including
    // an optional source coordinate. Only a source alone uses the trial seed.
    fn sampling_seed(&self, plan: &DeckPlan, dimensions: usize) -> u64 {
        if self.source.is_some() && dimensions == 1 {
            self.seed
        } else {
            plan.template.parameter_seed()
        }
    }

    fn draw(&self, run: u64) -> Option<f64> {
        self.source.as_ref().map(|(_, mean, sigma)| {
            // The absolute run addresses the same two SplitMix counters at
            // every corner. A point mass keeps even the sign of its mean.
            if *sigma == 0. {
                *mean
            } else {
                sigma.mul_add(normal_at(self.seed, run), *mean)
            }
        })
    }
}

// A statistical law can be invalid even at its mean. In that case use
// the first loadable trial for metadata only. Workers still own every row.
pub(super) fn schema_deck(
    plan: &DeckPlan,
    point: usize,
    flags: &Flags,
    cache: &crate::deck::ModelCache,
) -> Result<LoadedDeck> {
    if flags.contains_key("--method") {
        return plan.nominal_point(point, cache);
    }
    plan.nominal_point(point, cache).or_else(|nominal_error| {
        mc_schema_runs(flags)?
            .find_map(|run| plan.point_for_run(point, run, cache).ok())
            .ok_or(nominal_error)
    })
}

fn mc_columns(table: &mut Table, mut columns: Vec<String>) -> Result<()> {
    if !table.json {
        for label in &mut columns {
            if label.contains([',', '"', '\r', '\n']) {
                *label = hb::quoted(label, false);
            }
        }
    }
    table.columns(columns)
}

#[derive(Clone, Copy, PartialEq)]
struct Baseline {
    tolerances: [f64; 3],
    preset: zams_solve::ErrPreset,
    method: zams_solve::Method,
}

fn trial_exit(error: &(dyn std::error::Error + 'static)) -> crate::Exit {
    use crate::{outcome, Exit};
    if error.is::<TrialInputError>() {
        return Exit::Input;
    }
    // Untyped numerical errors must not inherit the deck loader's phase.
    // Keep explicit assertion, noise and other coded verdicts.
    match outcome::classify(error) {
        Exit::Input | Exit::Usage
            if !error.is::<outcome::CliError>() && !error.is::<outcome::CodedError>() =>
        {
            Exit::Exec
        }
        code => code,
    }
}

// zams mc --analysis tran --runs N --mfmc-budget B uses N paired
// pilot draws and a budget of B numeric factorizations per corner. Only the solver
// decides which fresh draws to use, including on a plain MC fallback.
fn run_mfmc(
    plan: &DeckPlan,
    point: usize,
    deck: &LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    spool: &Spool,
    distribution: &Distribution,
) -> Result<()> {
    if required(flags, "--analysis")? != "tran" {
        return Err("--mfmc-budget requires --analysis tran".into());
    }
    if spool.raw || !spool.specs.is_empty() || flags.get("--report").is_some_and(|v| v == "full") {
        return Err(
            "MFMC estimates one mean and cannot supply RAW, spec or full trial rows".into(),
        );
    }
    let request = ScalarRequest::new("tran", deck, flags)?;
    let labels = request.labels(deck);
    let [label] = labels.as_slice() else {
        return Err("MFMC requires exactly one probe or .meas tran".into());
    };
    let pilot = usize::try_from(count(flags, "--runs")?)?;
    if pilot < 2 {
        return Err("MFMC requires --runs of at least 2 for the paired pilot".into());
    }
    let budget = count(flags, BUDGET_FLAG)? as f64;
    let driver = MfmcCircuitDriver {
        config: MfmcConfig {
            workers: spool.workers,
            seed: distribution.seed,
            ..MfmcConfig::new(pilot, budget)
        },
    };
    // Publish counters only with a complete row, even on a late failure.
    let totals = table
        .counters
        .as_ref()
        .map(|_| Mutex::new(PhaseCounters::default()));
    let baseline = OnceLock::new();
    let varies = AtomicBool::new(false);
    let solve = |tier: Fidelity, id| -> Result<_> {
        // Use the ordinary MC counters for deck, source and transient noise.
        // Each tier gets an independent solver workspace, even for paired IDs.
        let mut die = plan
            .point_for_run(point, id, &plan.models)
            .map_err(TrialInputError)?;
        if let Some(((name, _, _), value)) = distribution.source.as_ref().zip(distribution.draw(id))
        {
            die.set_dc_source(name, value)
                .map_err(|e| source_error(&die, name, value, e))?;
        }
        if request.labels(&die) != labels {
            return Err(TrialInputError("MFMC draw changed the measurement".into()).into());
        }
        let (_, stop) = die
            .tran
            .ok_or_else(|| TrialInputError("missing .tran".into()))?;
        crate::soa::check_assertions(&die, crate::soa::Scope::Trial(id as usize))?;
        let mut builder = die.builder()?;
        tier.configure_builder(&mut builder)?;
        let circuit = die.finish_circuit(builder)?;
        let (nodes, mut readings) = request.bind(&die, &circuit).map_err(TrialInputError)?;
        let mut counters = totals.as_ref().map(|_| PhaseCounters::default());
        let sim = request.transient(&die, circuit, &mut readings, id, &mut counters, tier)?;
        if tier == Fidelity::Reference {
            let actual = Baseline {
                tolerances: sim.circuit.newton_tolerances(),
                preset: sim.config.errpreset,
                method: sim.config.method,
            };
            // Conditional options can change across draws. Never present one
            // worker's settings as the baseline for the entire corner.
            if baseline.get_or_init(|| actual) != &actual {
                varies.store(true, Ordering::Relaxed);
            }
        }
        if let (Some(totals), Some(counts)) = (&totals, counters) {
            totals.lock().unwrap().merge(counts);
        }
        let value = match (nodes.as_slice(), readings.as_slice()) {
            ([node], []) => Some(sim.voltage(*node)),
            ([], [reading]) => reading.value(),
            _ => return Err("unexpected MFMC scalar count".into()),
        };
        Ok(CompletedSample::new(&sim, stop, value)?)
    };
    // The solver adds tier/sample context through its AmsError interface.
    // Save the CLI verdict before crossing it. BranchPool reports the lowest
    // failing absolute ID in the failing batch, regardless of worker order.
    let failure = Mutex::new(None);
    let outcome = driver
        .estimate(&[], |tier, id, _| {
            solve(tier, id).map_err(|e| {
                let mut first = failure.lock().unwrap();
                if first.is_none_or(|(previous, _)| id < previous) {
                    *first = Some((id, trial_exit(e.as_ref())));
                }
                match e.downcast::<zams_api::AmsError>() {
                    Ok(solver) => *solver,
                    Err(other) => zams_api::AmsError::ProtocolViolation(other.to_string()),
                }
            })
        })
        .map_err(|e| {
            let exit = failure
                .into_inner()
                .unwrap()
                .map_or(crate::Exit::Exec, |(_, exit)| exit);
            exit.error(e)
        })?;
    write_mfmc(
        table,
        label,
        pilot,
        &outcome,
        baseline.into_inner().filter(|_| !varies.into_inner()),
    )?;
    if let (Some(counts), Some(totals)) = (&mut table.counters, totals) {
        counts.merge(totals.into_inner().unwrap());
    }
    Ok(())
}

fn write_mfmc(
    table: &mut Table,
    label: &str,
    pilot: usize,
    outcome: &MfmcOutcome,
    baseline: Option<Baseline>,
) -> Result<()> {
    let json = table.json;
    let missing = table.missing();
    let (mode, reason) = match outcome {
        MfmcOutcome::MultiFidelity(_) => ("mfmc", missing.to_owned()),
        MfmcOutcome::StandardMcFallback { reason, .. } => {
            let diagnostic = match reason {
                FallbackReason::LowCorrelation {
                    best_abs_rho,
                    rho_min,
                } => format!("pilot |rho| {best_abs_rho} below {rho_min}"),
                FallbackReason::ConstantOracle => "constant reference in pilot".into(),
                FallbackReason::ConstantControls => "constant control in pilot".into(),
                FallbackReason::NoControl => "no control model".into(),
                FallbackReason::NoFeasibleHierarchy => "no feasible control allocation".into(),
                FallbackReason::InsufficientBudget => "insufficient control budget".into(),
                FallbackReason::InsufficientGain { expected_speedup } => {
                    format!("insufficient expected gain of {expected_speedup}x")
                }
            };
            ("standard_mc_fallback", hb::quoted(&diagnostic, json))
        }
    };
    let r = outcome.report();
    let control = r.allocation.get(1);
    let rho = r
        .pilot
        .get(1)
        .filter(|p| r.pilot[0].variance > 0. && p.variance > 0. && p.rho.is_finite())
        .map(|p| p.rho);
    table.columns(
        [
            "metric",
            "mode",
            "fallback_reason",
            "pilot_pairs",
            "high_samples",
            "low_samples",
            "pilot_rho",
            "alpha",
            "mean",
            "standard_error",
            "ci95_low",
            "ci95_high",
            "pilot_lu",
            "total_lu",
            "estimated_speedup",
            "baseline_fidelity",
            "baseline_reltol",
            "baseline_abstol",
            "baseline_vntol",
            "baseline_errpreset",
            "baseline_method",
        ]
        .map(String::from),
    )?;
    table.row_with(|out| {
        write!(
            out,
            "{},{},{reason},{pilot},{},{},",
            hb::quoted(label, json),
            hb::quoted(mode, json),
            r.allocation[0].samples,
            control.map_or(0, |a| a.samples)
        )
        .unwrap();
        write_numbers(
            out,
            [
                rho,
                control.map(|a| a.alpha),
                Some(r.mean),
                Some(r.standard_error),
                Some(r.ci95[0]),
                Some(r.ci95[1]),
                Some(r.pilot_cost),
                Some(r.total_cost),
                r.speedup,
            ],
            missing,
        );
        if let Some(base) = baseline {
            write!(out, ",{},", hb::quoted("ordinary_mc", json)).unwrap();
            write_numbers(out, base.tolerances.map(Some), missing);
            write!(
                out,
                ",{},{}",
                hb::quoted(&format!("{:?}", base.preset).to_ascii_lowercase(), json),
                hb::quoted(&format!("{:?}", base.method), json)
            )
            .unwrap();
        } else {
            write!(
                out,
                ",{},{missing},{missing},{missing},{missing},{missing}",
                hb::quoted("ordinary_mc_per_draw", json)
            )
            .unwrap();
        }
    });
    Ok(())
}

// LoadedDeck::validate_models and the solver expose these two descriptor
// diagnostics as text, either bare or qualified by a SourceLine. Strip the
// rightmost "path:line: " first, even when the path itself starts with a
// diagnostic. Only the leading diagnostic can invalidate the whole campaign.
// Other setup errors, including numerical failures, belong to the trial.
fn missing_descriptor(message: &str) -> bool {
    let diagnostic = message
        .rmatch_indices(": ")
        .find_map(|(i, _)| {
            let (path, line) = message[..i].rsplit_once(':')?;
            (!path.is_empty() && !line.is_empty() && line.bytes().all(|b| b.is_ascii_digit()))
                .then_some(&message[i + 2..])
        })
        .unwrap_or(message);
    diagnostic.starts_with("unknown OSDI model ") || diagnostic.starts_with("MODEL_UNAVAILABLE: ")
}

pub(super) fn run(
    plan: &DeckPlan,
    point: usize,
    mut deck: LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    spool: &Spool,
) -> Result<Vec<PathBuf>> {
    let output = raw_output(&deck, flags)?;
    if output.is_some()
        && plan.template.point_count() != 1
        && plan
            .template
            .dc_curve(point)?
            .is_none_or(|(_, r)| r.len() != plan.template.point_count())
    {
        return Err("MC --raw-out requires a single deck point".into());
    }
    let analysis = flags.get("--analysis").map_or("op", String::as_str);
    let mut distribution = Distribution::new(flags)?;
    // A device row is already bound before the trial, even for probe-only
    // MC. Compare resolved source identities, not synthesized column names.
    if let Some((name, _, _)) = &mut distribution.source {
        *name = deck.element_name(name)?.to_owned();
        // The DC setter also accepts the temperature sweep pseudo-source.
        // MC requires a real independent source on the schema deck.
        if !deck.has_dc_source(name)? {
            return Err(format!("MC --source: unknown independent source '{name}'").into());
        }
        if let Some(rows) = plan
            .template
            .spectre_at(point)?
            .and_then(|t| t.rows.as_ref())
        {
            for axis in rows.axes().filter_map(|r| r.dc_source.as_deref()) {
                if name.eq_ignore_ascii_case(deck.element_name(axis)?) {
                    return Err(format!("MC --source {name} is also the .dc sweep axis").into());
                }
            }
        }
    }
    if let Some(method) = sampling::Method::parse(flags)? {
        method.run(plan, point, flags, table, spool, &distribution)?;
        return Ok(Vec::new());
    }
    if let Some(method) = flags.get("--method") {
        high_sigma::run(method, plan, point, flags, table, spool, &distribution)?;
        return Ok(Vec::new());
    }
    if flags.contains_key(BUDGET_FLAG) {
        run_mfmc(plan, point, &deck, flags, table, spool, &distribution)?;
        return Ok(Vec::new());
    }
    let source = distribution
        .source
        .as_ref()
        .map(|(name, _, _)| name.as_str());
    let axes = plan.template.scalar_axes();
    let runs = mc_range(flags)?;
    let mut columns = vec!["run".into()];
    if source.is_some() {
        columns.push("source_value".into());
    }
    let sampled = |i| source.zip(distribution.draw(i));
    let mut request = ScalarRequest::new(analysis, &deck, flags)?;
    // Select the first affected trial in deck order, independent of scheduling.
    let warn_stb = |run, message| {
        let mut first = spool.stb_warning.lock().unwrap();
        if first
            .as_ref()
            .is_none_or(|(p, r, _)| (point, run) < (*p, *r))
        {
            *first = Some((point, run, message));
        }
    };
    request.warn_stb = Some(&warn_stb);
    if analysis == "dc" {
        request.dc_grid(plan, point, &[])?;
    }
    // An unswept OP can supply .meas dc at its singleton coordinate. Once
    // the deck declares an axis, only a DC run can supply that curve.
    let check_op = |die: &LoadedDeck| -> Result<()> {
        if analysis == "op"
            && request.has_measures(die)
            && (die.dc.is_some()
                || die.dc_list.is_some()
                || die.dc2.is_some()
                || plan.template.dc_curve(point)?.is_some()
                || plan.template.dc_row(point)?.is_some()
                || plan.template.parameter_curve(point, true)?.is_some())
        {
            return Err(crate::outcome::input(
                "MC op cannot evaluate .meas dc on a sweep. Use --analysis dc.",
            ));
        }
        Ok(())
    };
    check_op(&deck)?;
    // Preserve the compact probe-only OP rows for both spellings of OP.
    let compact = analysis == "op" && !request.has_measures(&deck);
    if !compact {
        columns.push("status".into());
    }
    let mut labels = request.labels(&deck);
    columns.extend_from_slice(&labels);
    let mut seen = std::collections::BTreeSet::new();
    for name in axes.iter().chain(&columns) {
        if !seen.insert(name.to_ascii_lowercase()) {
            return Err(format!("duplicate MC output column {name:?}").into());
        }
    }
    mc_columns(table, columns)?;
    let set_sample = |die: &mut LoadedDeck, name: &str, value| -> Result<()> {
        if analysis == "dc"
            && die
                .dc
                .iter()
                .chain(&die.dc2)
                .map(|dc| &dc.source)
                .chain(die.dc_list.iter().map(|list| &list.source))
                .any(|axis| name.eq_ignore_ascii_case(axis))
        {
            return Err(format!("MC --source {name} is also the .dc sweep axis").into());
        }
        if analysis == "hb" {
            return die.set_hb_source(name, value);
        }
        die.set_dc_source(name, value)
    };
    if let Some(name) = source {
        set_sample(&mut deck, name, 0.)?;
    }
    let unswept = |d: &LoadedDeck| {
        analysis == "op"
            || (analysis == "dc"
                && request.dc_row.is_none()
                && !matches!(
                    request.rebuilt,
                    Some((_, scalar::RebuiltCurve::Parameter(_)))
                )
                && d.dc.is_none()
                && d.dc_list.is_none()
                && d.dc2.is_none())
    };
    // When only the independent DC source varies, keep its zero-valued
    // card and pass the replacement directly to the operating point.
    // A transient limit uses the sampled source card before set_dc_start
    // replaces it. Do not cache a deck with the sweep start written into it.
    let dc_limits = analysis == "dc" && !deck.soa.is_empty();
    let fixed = !dc_limits
        && !plan.resample_params
        && (source.is_none()
            || (unswept(&deck)
                && deck.typed.is_empty()
                && deck.libraries.is_empty()
                && deck.soa.is_empty()))
        && (analysis != "dc" || deck.set_dc_start().is_ok());
    let batches = spool.batches(
        point,
        runs,
        table,
        &mut labels,
        plan.resample_params,
        |trials, batch| {
            // Forking a circuit reads its mutable workspace. Keep even the
            // recipe template private to this range, including lazy setup.
            let template = crate::deck::TrialCircuit::new(&deck);
            let cache = crate::deck::ModelCache::default();
            // Other source-only analyses need a real card edit. Keep the
            // mutable deck local to this range and overwrite the bias in full.
            let mut reusable = None;
            for i in trials {
                let draw = sampled(i);
                let scope = crate::soa::Scope::Trial(batch.trial_point(i)?);
                let mut build = || -> Result<_> {
                    if fixed {
                        crate::soa::check_assertions(&deck, scope)?;
                        let bias = draw.map(|(name, value)| deck.source_bias(name, value));
                        return Ok((None, template.build(&deck, false)?.0, bias));
                    }
                    let mut die = match reusable.take() {
                        Some(die) => die,
                        None => plan
                            .point_for_run(point, i, &cache)
                            .inspect_err(|_| {
                                if !axes.is_empty() {
                                    batch.trial_prefix = plan
                                        .template
                                        .trial_coordinates(point, i, plan.variation)
                                        .ok()
                                        .map(|coords| {
                                            batch.table.coordinate_prefix(&axes, &coords)
                                        });
                                }
                            })
                            .map_err(|e| {
                                // An invalid sampled deck is an unsolved trial in
                                // both reports. Keep compact OP's input error.
                                if compact {
                                    Box::new(TrialInputError(e))
                                } else {
                                    crate::outcome::execution(e)
                                }
                            })?,
                    };
                    batch.trial_prefix =
                        Some(batch.table.coordinate_prefix(&axes, &die.coordinates));
                    if let Some((name, value)) = draw {
                        set_sample(&mut die, name, value)
                            .map_err(|e| source_error(&die, name, value, e))?;
                    }
                    crate::soa::check_assertions(&die, scope)?;
                    if analysis == "dc" {
                        die.set_dc_start().map_err(TrialInputError)?;
                    }
                    // A rebuilt curve reserves the bias override for --source
                    // at every sample. Bake parameter draws into its first circuit.
                    let (c, bias) =
                        template.build(&die, unswept(&die) && request.rebuilt.is_none())?;
                    Ok((Some(die), c, bias))
                };
                let result = match build() {
                    Ok((sample, c, bias)) => {
                        let die = sample.as_ref().unwrap_or(&deck);
                        if !fixed {
                            // Conditional cards may first appear on a draw.
                            check_op(die)?;
                            batch.trial_columns(i, &request.labels(die))?;
                        }
                        // Sampled branches can remove a measurement node or
                        // probe without changing the requested columns.
                        let result = match request.bind(die, &c) {
                            Ok(bound) => {
                                batch.bound = true;
                                let bias = if request.rebuilt.is_some() {
                                    draw
                                } else {
                                    bias
                                };
                                request.solve(
                                    die,
                                    c,
                                    bound,
                                    i,
                                    bias.map(scalar::TrialOverride::Source),
                                    &mut batch.counters,
                                )
                            }
                            Err(e) if plan.resample_params => {
                                batch.binding_error = true;
                                Err(TrialInputError(e).into())
                            }
                            Err(e) => return Err(format!("MC run {i}: {e}").into()),
                        };
                        if !plan.resample_params && !dc_limits {
                            reusable = sample;
                        }
                        result
                    }
                    // A missing model invalidates the run before publication.
                    // Numerical device initialization failures remain per trial.
                    Err(e) if missing_descriptor(&e.to_string()) => {
                        return Err(crate::outcome::input(e));
                    }
                    Err(e) => Err(e),
                };
                batch.scalar_row(i, draw.map(|(_, v)| v), result, None)?;
            }
            Ok(())
        },
    )?;
    // A typo that binds neither on the schema deck nor on any sampled
    // topology is a request error. Keep stdout empty in that case.
    if batches.binding_error && !batches.bound {
        if let Ok(c) = deck.circuit() {
            request.bind(&deck, &c)?;
        }
    }
    if let Some(file) = output {
        batches.write_trials(file, &labels, request.probe_count(), analysis)?;
    }
    Ok(batches.paths)
}

// Worker ranges and joins both follow absolute index order. No callback
// depends on a worker ID, the number of workers or completion order.
pub(super) fn trial_batches<T: Send>(
    runs: u64,
    budget: usize,
    solve: impl Fn(std::ops::Range<u64>) -> Result<T> + Sync,
) -> Result<Vec<T>> {
    if runs == 0 {
        return Ok(Vec::new());
    }
    let workers = runs.min(budget.max(1) as u64);
    if workers == 1 {
        return Ok(vec![solve(0..runs)?]);
    }
    let boundary = |worker: u64| worker * (runs / workers) + worker.min(runs % workers);
    let work = |worker| solve(boundary(worker)..boundary(worker + 1));
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for worker in 1..workers {
            let work = &work;
            // The boxed CLI error need not be Send. Carry its exit kind
            // alongside the diagnostic across the worker boundary.
            handles.push(std::thread::Builder::new().spawn_scoped(scope, move || {
                work(worker).map_err(|e| (crate::outcome::classify(e.as_ref()), e.to_string()))
            })?);
        }
        let mut batches = vec![work(0)?];
        for handle in handles {
            batches.push(
                handle
                    .join()
                    .map_err(|_| "MC worker panicked")?
                    .map_err(|(exit, message)| exit.error(message))?,
            );
        }
        Ok(batches)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deck::load_deck;

    #[test]
    fn mfmc_driver_uses_keyed_deck_draws_and_requires_resolved_measurements() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("fall.sp");
        let discharge = "NMOS discharge
.param vt=agauss(0.4,0.02,1)
Vin in 0 PWL(0 0 80p 1.2)
Vdd vdd 0 1.2
Rload vdd out 100k
Mn out in 0 0 nch W=2u L=1u
.model nch nmos level=1 vto={vt} kp=100u lambda=0.02
Cload out 0 40f
.tran 2p 800p
.meas tran fall when v(out)=0.6 fall=1
.end";
        let run_case = |workers, text: &str| -> Result<_> {
            std::fs::write(&path, text)?;
            let flags = Flags::from([
                ("--analysis".into(), "tran".into()),
                ("--param-seed".into(), "44".into()),
                ("--runs".into(), "8".into()),
                (BUDGET_FLAG.into(), "50000".into()),
            ]);
            let (cards, rc) = crate::deck::load_inputs(&path, &flags, false, Some("tran"))?;
            let plan = DeckPlan::new(&cards, &flags, rc)?;
            let spool = Spool::new(workers, &flags)?;
            let mut table = Table {
                json: true,
                ..Default::default()
            };
            run(
                &plan,
                0,
                plan.nominal_point(0, &plan.models)?,
                &flags,
                &mut table,
                &spool,
            )?;
            Ok(table.rows)
        };
        let row = run_case(1, discharge)?;
        assert!(row.starts_with(r#"["fall","mfmc",null,8,"#), "{row}");
        assert_eq!(row, run_case(4, discharge)?);
        let error = run_case(4, &discharge.replace("=0.6", "=2"))
            .unwrap_err()
            .to_string();
        assert!(error.contains("unresolved MFMC measurement"));

        // A single coarse Euler step sees only the end of the ramp. The
        // fine trace is dominated by variation at its independent start.
        let ramp = "NMOS ramp
.param vfirst=agauss(1.0,0.07,1) vlast=agauss(1.0,0.005,1)
Vin in 0 PWL(0 {vfirst} 40p {vlast})
Vdd vdd 0 1.2
Rload vdd out 100k
Mn out in 0 0 nch W=2u L=1u
.model nch nmos level=1 vto=0.4 kp=100u lambda=0.02
Cload out 0 40f
.ic v(out)=1.2
.tran 2p 40p uic
.meas tran final_out find v(out) at=40p
.end";
        let fallback = run_case(4, ramp)?;
        assert!(fallback.starts_with(r#"["final_out","standard_mc_fallback","pilot |rho|"#));
        assert!(fallback.contains("below 0.9"));
        Ok(())
    }

    #[test]
    fn raw_trials_follow_inverter_draws_across_worker_ranges() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let input = dir.0.join("inverter.sp");
        std::fs::write(
            &input,
            "CMOS inverter
Vdd vdd 0 1.8
Vin in 0 0.9
Mn out in 0 0 nmos W=5u L=1u
Mp out in vdd vdd pmos W=10u L=1u
.model nmos nmos level=1 vto=0.4 kp=100u lambda=0.05
.model pmos pmos level=1 vto=-0.4 kp=50u lambda=0.05
.end",
        )?;
        let export = |workers| -> Result<_> {
            let path = dir.0.join(format!("trials-{workers}.raw"));
            let flags = Flags::from([
                ("--raw-out".into(), path.display().to_string()),
                ("--source".into(), "Vin".into()),
                ("--mean".into(), "0.9".into()),
                ("--sigma".into(), "0.04".into()),
                ("--probe".into(), "V(Out)".into()),
                ("--runs".into(), "7".into()),
            ]);
            let (cards, rc) = crate::deck::load_inputs(&input, &flags, false, Some("dc"))?;
            let plan = DeckPlan::new(&cards, &flags, rc)?;
            let spool = Spool::new(workers, &flags)?;
            let mut table = Table::default();
            table.mc_files = run(
                &plan,
                0,
                plan.point(0, &plan.models)?,
                &flags,
                &mut table,
                &spool,
            )?;
            let mut csv = Vec::new();
            table.write(&mut csv)?;
            Ok((std::fs::read(path)?, String::from_utf8(csv)?))
        };
        let serial = export(1)?;
        assert_eq!(serial, export(4)?);
        let mut input = serial.0.as_slice();
        assert_eq!(serial.1.lines().count(), 8);
        for (i, line) in serial.1.lines().skip(1).enumerate() {
            let marker = b"Binary:\n";
            let end = input
                .windows(marker.len())
                .position(|w| w == marker)
                .unwrap()
                + marker.len();
            let header = std::str::from_utf8(&input[..end])?;
            assert!(header.contains(&format!(
                "Plotname: Monte Carlo Operating Point Trial {i}\n"
            )));
            assert!(header.contains("Flags: real\nNo. Variables: 1\n"));
            assert!(header.contains("\tv(out)\tvoltage\n"));
            let (_, value) = line.rsplit_once(',').unwrap();
            assert_eq!(input[end..end + 8], value.parse::<f64>()?.to_le_bytes());
            input = &input[end + 8..];
        }
        assert!(input.is_empty());
        Ok(())
    }

    #[test]
    fn ordinary_mc_escapes_csv_headers_only() -> Result<()> {
        let labels = ["run", "a,b", "say\"hi", "a\rb", "x\ny"].map(String::from);
        for json in [false, true] {
            let mut table = Table {
                json,
                ..Default::default()
            };
            mc_columns(&mut table, labels.to_vec())?;
            if json {
                assert_eq!(table.columns, labels);
            } else {
                assert_eq!(
                    table.columns,
                    ["run", "\"a,b\"", "\"say\"\"hi\"", "\"a\rb\"", "\"x\ny\""]
                );
            }
        }
        Ok(())
    }

    #[test]
    fn mc_measurement_draws_and_headers_replay_across_workers() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("delay.sp");
        let sample = |workers, json, expression: &str| -> Result<String> {
            std::fs::write(
                &path,
                format!(
                    "random delay
V1 out 0 1
R1 out 0 1k
.dc V1 0 10 1
.meas dc delay(a,b) trig at={expression} targ at={expression}
.end"
                ),
            )?;
            let flags = Flags::from([
                ("--analysis".into(), "dc".into()),
                ("--runs".into(), "21".into()),
            ]);
            let (cards, rc) = crate::deck::load_inputs(&path, &flags, false, Some("dc"))?;
            let plan = DeckPlan::new(&cards, &flags, rc)?;
            let spool = Spool::new(workers, &flags)?;
            let mut table = Table {
                json,
                ..Default::default()
            };
            table.mc_files = run(
                &plan,
                0,
                plan.point(0, &plan.models)?,
                &flags,
                &mut table,
                &spool,
            )?;
            let mut bytes = Vec::new();
            table.write(&mut bytes)?;
            Ok(String::from_utf8(bytes)?)
        };
        for json in [false, true] {
            let serial = sample(1, json, "{agauss(5,1,3)}")?;
            assert_eq!(serial, sample(20, json, "{ AGAUSS(5.0, 1, 3) }")?);
            if json {
                assert!(serial.contains(r#""columns":["run","status","delay(a,b)"]"#));
            } else {
                let mut rows = serial.lines();
                assert_eq!(rows.next(), Some("run,status,\"delay(a,b)\""));
                let delays = rows
                    .map(|row| row.split_once(",ok,").unwrap().1.parse::<f64>())
                    .collect::<std::result::Result<Vec<_>, _>>()?;
                assert_eq!(delays.len(), 21);
                assert!(delays[0] != 0. && delays[0] != delays[1]);
            }
        }
        Ok(())
    }

    #[test]
    fn missing_descriptor_only_matches_the_primary_diagnostic() {
        for (message, missing) in [
            ("unknown OSDI model psp103va", true),
            ("cell.sp:27: unknown OSDI model psp103va", true),
            ("MODEL_UNAVAILABLE: missing bsim3v32.osdi", true),
            (
                "lib:tt/cell.sp:4: MODEL_UNAVAILABLE: missing bsim3v32.osdi",
                true,
            ),
            ("unknown OSDI model data/cell.sp:8: invalid bias", false),
            ("MODEL_UNAVAILABLE: archive/cell.sp:8: invalid bias", false),
            (
                "lib:2: unknown OSDI model data/cell.sp:8: invalid bias",
                false,
            ),
            ("cell.sp:+4: unknown OSDI model psp103va", false),
            (
                "cell.sp:7: OSDI initialization failed: non-finite drain current",
                false,
            ),
            ("OSDI initialization failed: non-finite conductance", false),
        ] {
            assert_eq!(missing_descriptor(message), missing, "{message}");
        }
    }

    #[test]
    fn tost_10000_correlated_divider_and_rc() -> Result<()> {
        use crate::front::DrawKey;
        use crate::spectre::statistics::{Trial, Variation};

        const N: usize = 10_000;
        let mut cards = crate::cards::Cards::default();
        crate::spectre::Template::read(
            "statistics {
               process { vary x dist=gauss std=.2 vary y dist=lnorm std=.1 }
               correlate param=[x y] cc=.6
             }
             simulator lang=spice
             .end",
            Path::new("divider.scs"),
            Path::new("."),
            &mut cards,
        )?;
        let stats = cards.statistics.as_ref().unwrap();
        let sample = |first: usize, runs: usize, workers| -> Result<_> {
            // Capture both the raw binary64 samples and the actual MC summary in one pass.
            let flags = Flags::from([
                ("--firstrun".into(), (first + 1).to_string()),
                ("--runs".into(), runs.to_string()),
                ("--report".into(), "summary".into()),
                ("--raw-out".into(), "unused.raw".into()),
            ]);
            let spool = Spool::new(workers, &flags)?;
            let mut table = Table::default();
            let mut labels = vec!["out".into(), "tau".into()];
            let batch = spool.batches(
                0,
                mc_range(&flags)?,
                &mut table,
                &mut labels,
                false,
                |range, writer| {
                    for run in range {
                        let trial = Trial::new(stats, Variation::All);
                        let key = DrawKey::new(42, run);
                        let draw = |name, nominal| {
                            let law = stats.laws(name).unwrap().process.as_ref().unwrap();
                            trial.draw(name, None, law, nominal, key, &mut |s| Ok(s.parse()?))
                        };
                        // Equal resistors halve X volts. Y kohm times 1 nF gives tau in us.
                        let out = draw("x", 1.)? * 0.5;
                        let tau = draw("y", 2.)?;
                        writer.scalar_row(run, None, Ok(vec![Some(out), Some(tau)]), None)?;
                    }
                    Ok(())
                },
            )?;
            spool.status()?;
            assert_eq!(batch.samples.len(), runs * 2);
            let (pairs, _) = batch.samples.as_chunks::<2>();
            let rows = pairs
                .iter()
                .map(|row| {
                    let [raw::Sample::Real(x), raw::Sample::Real(y)] = row else {
                        panic!("expected real samples")
                    };
                    assert!(x.is_finite() && y.is_finite() && *y > 0.);
                    [x.to_bits(), y.to_bits()]
                })
                .collect::<Vec<_>>();
            Ok((rows, table.rows))
        };

        // The CLI reports through p95. Also compare the type 7 p99 in bits.
        let p99 = |rows: &[[u64; 2]]| {
            [0, 1].map(|column| {
                let mut values: Vec<_> = rows.iter().map(|r| f64::from_bits(r[column])).collect();
                values.sort_unstable_by(f64::total_cmp);
                let rank = (values.len() - 1) * 99;
                let i = rank / 100;
                (values[i] + (rank % 100) as f64 / 100. * (values[i + 1] - values[i])).to_bits()
            })
        };
        let (reference, report) = sample(0, N, 1)?;
        let tail = p99(&reference);
        let compare = |rows: &[[u64; 2]]| {
            assert_eq!(rows.len(), N);
            for (i, row) in rows.iter().enumerate() {
                assert_eq!(*row, reference[i], "trial {i}");
            }
            assert_eq!(p99(rows), tail);
        };
        for workers in [4, 8] {
            let (rows, summary) = sample(0, N, workers)?;
            compare(&rows);
            assert_eq!(summary, report);
        }

        // Reassemble independent --firstrun ranges in global trial order. Quantiles
        // and compensated sums require the samples, not averages of shard summaries.
        let mut merged = summary::Samples::new(2, &[], false);
        let mut rows = Vec::new();
        for shard in 0..4 {
            let (part, _) = sample(shard * (N / 4), N / 4, 4)?;
            let mut chunk = summary::Samples::new(2, &[], false);
            for pair in &part {
                chunk.record(None, &pair.map(|x| Some(f64::from_bits(x))), false);
            }
            merged.append(chunk);
            rows.extend(part);
        }
        compare(&rows);
        let mut table = Table::default();
        merged.write(&mut table, &["out".into(), "tau".into()], N as u64, 0, None)?;
        assert_eq!(table.rows, report);

        assert_divider_rc_equivalence(&reference, &table, tail.map(f64::from_bits));
        Ok(())
    }

    fn assert_divider_rc_equivalence(reference: &[[u64; 2]], table: &Table, p99: [f64; 2]) {
        use crate::spectre::statistics::normal::survival;
        use zams_solve::high_sigma::chi_survival;

        // Both one-sided boundary tests must reject at alpha=.001.
        // Ordinary independent MC only. Scrambled nets and antithetic pairs
        // would require a different sampling distribution.
        let tost = |name: &str, value: f64, lower: f64, upper: f64| {
            eprintln!("{name} estimate={value} p_lower={lower:e} p_upper={upper:e}");
            assert!(
                (0.0..0.001).contains(&lower) && (0.0..0.001).contains(&upper),
                "{name}: {lower}, {upper}"
            );
        };
        let n = reference.len() as f64;
        let x: Vec<_> = reference.iter().map(|r| f64::from_bits(r[0])).collect();
        let y: Vec<_> = reference.iter().map(|r| f64::from_bits(r[1])).collect();
        let log_y: Vec<_> = y.iter().map(|v| (v / 2.).ln()).collect();
        let gaussian = |name, values: &[f64], center: f64| {
            let [mean, sd, ..] = summary::statistics(&mut values.to_vec()).map(Option::unwrap);
            // Both Gaussian coordinates have sigma=.1. Margins are .05 sigma
            // on location and 3% on scale. MC uses population variance (divisor N).
            let z = (mean - center) / 0.1;
            tost(
                &format!("{name}.mean"),
                mean,
                survival((0.05 + z) * n.sqrt()),
                survival((0.05 - z) * n.sqrt()),
            );
            let tail = |sigma| chi_survival(reference.len() - 1, n.sqrt() * sd / sigma);
            tost(&format!("{name}.std"), sd, tail(0.097), 1. - tail(0.103));
            (mean, sd)
        };
        let (mx, sx) = gaussian("out", &x, 0.5);
        let (my, sy) = gaussian("log_tau", &log_y, 0.);
        // Spectre cc is defined before exponentiation. Fisher's z has asymptotic
        // standard error 1/sqrt(N-3). Transform each endpoint of .6 +/- .035.
        let rho = x
            .iter()
            .zip(&log_y)
            .map(|(a, b)| (a - mx) * (b - my))
            .sum::<f64>()
            / (n * sx * sy);
        let z = |bound: f64| (rho.atanh() - bound.atanh()) * (n - 3.).sqrt();
        tost("rho", rho, survival(z(0.565)), survival(-z(0.635)));

        // Check the physical log-normal moments too. The delta-method SE of
        // the sample SD is sigma * sqrt((kurtosis - 1)/(4N)).
        let k = 0.01_f64.exp();
        let mu = 2. * k.sqrt();
        let sigma = mu * (k - 1.).sqrt();
        let kurtosis = k.powi(4) + 2. * k.powi(3) + 3. * k.powi(2) - 3.;
        let [mean, sd, ..] = summary::statistics(&mut y.clone()).map(Option::unwrap);
        for (name, value, target, margin, se) in [
            ("tau.mean", mean, mu, 0.05, 1.),
            ("tau.std", sd, sigma, 0.03, ((kurtosis - 1.) / 4.).sqrt()),
        ] {
            let d = (value - target) / sigma;
            tost(
                name,
                value,
                survival((margin + d) * n.sqrt() / se),
                survival((margin - d) * n.sqrt() / se),
            );
        }
        // Type 7 p95 and p99. In normal coordinates, four asymptotic standard
        // errors (sqrt(p(1-p)/N) / density(z_p)) are .085 and .149.
        let fields: std::collections::BTreeMap<_, _> = table
            .columns
            .iter()
            .zip(
                table
                    .rows
                    .trim()
                    .split(',')
                    .map(|s| s.parse::<f64>().unwrap()),
            )
            .collect();
        for ((name, mut values), p99) in [("out", x), ("tau", y)].into_iter().zip(p99) {
            let stats = summary::statistics(&mut values).map(Option::unwrap);
            assert_eq!(fields[&format!("{name}_count")], n);
            for (suffix, expected) in ["mean", "std", "p05", "p50", "p95"].into_iter().zip(stats) {
                let key = format!("{name}_{suffix}");
                assert_eq!(fields[&key].to_bits(), expected.to_bits(), "{key}");
            }
            let p95 = stats[4];
            eprintln!("{name} p95={p95} p99={p99}");
            for (q, target, tolerance) in [
                (p95, 1.6448536269514722, 0.09),
                (p99, 2.3263478740408408, 0.15),
            ] {
                let z = if name == "out" {
                    (q - 0.5) / 0.1
                } else {
                    (q / 2.).ln() / 0.1
                };
                assert!((z - target).abs() < tolerance, "{name} quantile {q}, z={z}");
            }
        }
    }

    #[test]
    fn correlation_65536_trials() -> Result<()> {
        use crate::front::DrawKey;
        use crate::spectre::statistics::{Trial, Variation};

        const N: u64 = 65_536;
        for rho in [-0.8, 0.0, 0.8] {
            let sample = |reversed, workers, seed, firstrun: u64, runs: u64| -> Result<_> {
                let range = mc_range(&Flags::from([
                    ("--firstrun".into(), firstrun.to_string()),
                    ("--runs".into(), runs.to_string()),
                ]))?;
                let p = "vary p dist=gauss std=1";
                let q = "vary q dist=lnorm std=.5";
                let block = if reversed {
                    format!(
                        "correlate dev=[b a] cc={rho} mismatch {{ {q} }}
                             correlate param=[q p] cc={rho} process {{ {q} {p} }}"
                    )
                } else {
                    format!(
                        "process {{ {p} {q} }} correlate param=[p q] cc={rho}
                             mismatch {{ {q} }} correlate dev=[a b] cc={rho}"
                    )
                };
                let mut cards = crate::cards::Cards::default();
                crate::spectre::Template::read(
                    &format!("statistics {{ {block} }}\nsimulator lang=spice\n.end"),
                    Path::new("correlation.scs"),
                    Path::new("."),
                    &mut cards,
                )?;
                let stats = cards.statistics.as_ref().unwrap();
                let p = stats.laws("p").unwrap().process.as_ref().unwrap();
                let q = stats.laws("q").unwrap();
                let device = q.mismatch.as_ref().unwrap();
                let coordinates = [
                    ("p", None, p, 0.),
                    ("q", None, q.process.as_ref().unwrap(), 1.),
                    ("q", Some(("a", 1.)), device, 1.),
                    ("q", Some(("b", 1.)), device, 1.),
                ];
                let order = if reversed { [3, 2, 1, 0] } else { [0, 1, 2, 3] };
                let batches = trial_batches(runs, workers, |indices| {
                    indices
                        .map(|local_index| {
                            let trial = Trial::new(stats, Variation::All);
                            let key = DrawKey::new(seed, range.start + local_index);
                            let mut bits = [0; 4];
                            for i in order {
                                let (name, path, law, nominal) = coordinates[i];
                                bits[i] = trial
                                    .draw(name, path, law, nominal, key, &mut |s| Ok(s.parse()?))
                                    .map_err(|e| e.to_string())?
                                    .to_bits();
                            }
                            Ok(bits)
                        })
                        .collect::<std::result::Result<Vec<_>, _>>()
                })?;
                Ok(batches.into_iter().flatten().collect::<Vec<_>>())
            };
            let reference = sample(false, 1, 42, 1, N)?;
            assert_eq!(reference.len(), N as usize);
            for workers in [1, 4, 8] {
                let full = sample(false, workers, 42, 1, 200)?;
                assert_eq!(full, reference[..200]);
                for start in [0, 50, 100, 150] {
                    let chunk = sample(false, workers, 42, start as u64 + 1, 50)?;
                    assert_eq!(chunk, full[start..start + 50]);
                }
            }
            assert_ne!(sample(false, 1, 43, 1, 200)?, reference[..200]);
            for (reversed, workers) in [(false, 20), (true, 1), (true, 20)] {
                let replay = sample(reversed, workers, 42, 1, N)?;
                assert_eq!(reference.len(), replay.len());
                for (run, (a, b)) in reference.iter().zip(replay).enumerate() {
                    assert_eq!(
                        *a, b,
                        "rho={rho} reversed={reversed} workers={workers} run={run}"
                    );
                }
            }
            for (scope, pair) in [("process", 0), ("mismatch", 2)] {
                let (mut sx, mut sy, mut sxx, mut sxy, mut syy) = (0., 0., 0., 0., 0.);
                for row in &reference {
                    let x = f64::from_bits(row[pair]);
                    let x = if pair == 0 { x } else { x.ln() };
                    let y = f64::from_bits(row[pair + 1]).ln();
                    sx += x;
                    sy += y;
                    sxx += x * x;
                    sxy += x * y;
                    syy += y * y;
                }
                let n = N as f64;
                let estimate =
                    (sxy - sx * sy / n) / ((sxx - sx * sx / n) * (syy - sy * sy / n)).sqrt();
                eprintln!("{scope} N={N} rho={rho} estimate={estimate:.6}");
                assert!(
                    (estimate - rho).abs() <= 0.015,
                    "{scope} rho={rho} estimate={estimate}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn phase_counters_sum_lte_rejections_across_uneven_batches() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let file = dir.0.join("rc.sp");
        std::fs::write(
            &file,
            "RC
V1 in 0 PULSE(0 1 1n 10p 10p 1n 2n)
R1 in out 1k
C1 out 0 1p
.tran 50p 4n
.end",
        )?;
        let sample = |runs: u64, workers| -> Result<PhaseCounters> {
            let flags = Flags::from([
                ("--analysis".into(), "tran".into()),
                ("--probe".into(), "v(out)".into()),
                ("--runs".into(), runs.to_string()),
            ]);
            let (cards, rc) = crate::deck::load_inputs(&file, &flags, false, Some("tran"))?;
            let plan = DeckPlan::new(&cards, &flags, rc)?;
            let mut table = Table {
                json: true,
                counters: Some(PhaseCounters::default()),
                ..Default::default()
            };
            run(
                &plan,
                0,
                plan.point(0, &Default::default())?,
                &flags,
                &mut table,
                &Spool::new(workers, &flags)?,
            )?;
            Ok(table.counters.unwrap())
        };
        let one = sample(1, 1)?;
        assert!(one.lte_rejections > 0);
        let many = sample(7, 3)?;
        assert_eq!(many.lte_rejections, 7 * one.lte_rejections);
        assert_eq!(many, sample(7, 1)?);
        Ok(())
    }

    #[test]
    fn sweep_and_trial_workers_share_the_thread_budget() -> Result<()> {
        let auto = std::thread::available_parallelism()
            .map_or(1, |n| n.get())
            .min(8);
        let mut flags = Flags::from([("--threads".into(), "auto".into())]);
        assert_eq!(threads(&flags)?, auto);
        flags.insert("--threads".into(), "32".into());
        for (jobs, expected) in [("auto", auto), ("4", 4), ("256", 32)] {
            flags.insert("--jobs".into(), jobs.into());
            assert_eq!(mc_workers(&flags)?, expected);
        }
        flags.insert("--jobs".into(), "257".into());
        assert!(mc_workers(&flags).is_err());
        flags.insert("--jobs".into(), "1".into());
        assert_eq!(mc_workers(&flags)?, 1);
        for (points, budget, expected_outer, expected_trials) in
            [(1, 20, 1, 20), (20, 20, 20, 1), (40, 2, 2, 1), (2, 1, 1, 1)]
        {
            let (outer, inner) = super::super::sweep::worker_counts(points, budget);
            let ranges = trial_batches(43, inner, Ok)?;
            assert_eq!((outer, ranges.len()), (expected_outer, expected_trials));
            assert_eq!(
                ranges.into_iter().flatten().collect::<Vec<_>>(),
                (0..43).collect::<Vec<_>>()
            );
        }
        Ok(())
    }

    #[cfg(unix)]
    fn shuffled_native_trials(
        variation: &str,
        file: &str,
        cards: &str,
        ids: [u64; 3],
    ) -> Result<()> {
        use crate::deck::{trial_audit as audit, ModelCache, TrialCircuit};
        let dir = crate::Scratch::new()?;
        let path = dir.0.join(file);
        std::fs::write(&path, format!("{cards}\nVdd dd 0 1.8\n{}", audit::LOAD))?;
        let flags = Flags::from([
            ("--analysis".into(), "tran".into()),
            ("--variation".into(), variation.into()),
            ("--param-seed".into(), "8732".into()),
            ("--osdi".into(), audit::libraries(&dir.0)?),
        ]);
        let (cards, _) = crate::deck::load_inputs(&path, &flags, false, Some("tran"))?;
        let cold = ids
            .into_iter()
            .map(|id| -> Result<_> {
                let plan = DeckPlan::new(&cards, &flags, None)?;
                let die = plan.point_for_run(0, id, &plan.models)?;
                audit::observe(&die, die.circuit(), trial_exit)
            })
            .collect::<Result<Vec<_>>>()?;
        audit::check_references(&cold, crate::Exit::Exec);
        if variation == "mismatch" {
            // The first instance has bias history, the second is pure.
            assert_ne!(cold[0].qualification(), cold[1].qualification());
        }

        for workers in [1, 4, 8] {
            for order in audit::ORDERS {
                let plan = DeckPlan::new(&cards, &flags, None)?;
                let base = plan.nominal_point(0, &plan.models)?;
                // Give even the eighth worker a complete sequence. Reuse
                // the nominal deck across ranges just as run() does.
                let batches = trial_batches(32, workers, |range| {
                    let template = TrialCircuit::new(&base);
                    let cache = ModelCache::default();
                    for i in range {
                        let case = order[i as usize % order.len()];
                        let die = plan.point_for_run(0, ids[case], &cache)?;
                        let circuit = template.build(&die, false).map(|(c, _)| c);
                        let actual = audit::observe(&die, circuit, trial_exit)?;
                        assert_eq!(
                            actual, cold[case],
                            "{variation} {workers}T {order:?} trial {i}"
                        );
                    }
                    Ok(audit::counts(&cache))
                })?;
                // Mismatch forks qualify the edited instances through the
                // nominal recipe. Process draws rebuild on each range's cache.
                if variation == "mismatch" {
                    assert_eq!(audit::counts(&plan.models), (1, 3));
                    assert_eq!(batches, vec![(0, 0); workers]);
                } else {
                    assert_eq!(audit::counts(&plan.models), (0, 0));
                    assert_eq!(batches, vec![(2, 2); workers]);
                }
            }
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn mismatch_trials_replay_after_failed_qualification() -> Result<()> {
        shuffled_native_trials(
            "mismatch",
            "mismatch.sp",
            "local threshold
.param z=agauss(0,1,1)
.model dut mos4
N1 out gate 0 0 dut rd=10 stateful_mode={if(z< -0.4,2,0)} delvto={if(z>0.5,0.003,0.02*z)}",
            [0, 1, 2],
        )
    }

    #[cfg(unix)]
    #[test]
    fn process_model_trials_replay_after_failed_qualification() -> Result<()> {
        shuffled_native_trials(
            "process",
            "process.scs",
            "simulator lang=spectre
parameters z=0
statistics { process { vary z dist=gauss std=1 } }
simulator lang=spice
.model dut mos4 delvto={if(z>0.5,0.003,0.02*z)}
N1 out gate 0 0 dut rd=10",
            [0, 1, 7],
        )
    }

    #[cfg(unix)]
    #[test]
    fn sampled_subcircuit_tnom_rebuilds_the_native_model() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("scoped.sp");
        std::fs::write(
            &path,
            "scoped tnom
.param z=agauss(0,1,1)
.subckt cell p
.option tnom={if(z>0,77,27)}
.model rcell resistor
N1 p 0 rcell
.ends
Vdd dd 0 1.8
R1 dd out 1k
Xcell out cell
.end",
        )?;
        let library = crate::deck::trial_audit::build(&dir.0, "resistor", &["-DTNOM_NOISE"])?;
        let flags = Flags::from([
            ("--analysis".into(), "op".into()),
            ("--osdi".into(), library),
            ("--probe".into(), "v(out)".into()),
            ("--param-seed".into(), "8732".into()),
            ("--runs".into(), "12".into()),
        ]);
        let (cards, _) = crate::deck::load_inputs(&path, &flags, false, Some("dc"))?;
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let mut cold = String::new();
        for i in mc_range(&flags)? {
            let die = plan.point_for_run(0, i, &Default::default())?;
            let mut c = die.circuit()?;
            let x = c.operating_point(None, None, &Backend::Auto)?;
            let v = voltage(&x, c.node("out").unwrap());
            writeln!(cold, "{i},{v}")?;
        }
        // The fixture draws 1.5 kohm at 27 C and 1 kohm at 77 C.
        assert!(cold.contains(",1.08\n") && cold.contains(",0.9\n"));
        for workers in [1, 4, 8] {
            let spool = Spool::new(workers, &flags)?;
            let rows = run(
                &plan,
                0,
                schema_deck(&plan, 0, &flags, &plan.models)?,
                &flags,
                &mut Table::default(),
                &spool,
            )?
            .into_iter()
            .map(std::fs::read_to_string)
            .collect::<std::io::Result<String>>()?;
            spool.status()?;
            assert_eq!(rows, cold, "{workers}T");
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn unique_model_cards_stay_bounded_and_match_cold_trials() -> Result<()> {
        use crate::deck::{trial_audit as audit, ModelCache};
        const LIMIT: usize = 1024;
        const RUNS: usize = LIMIT + 32;
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("burst.sp");
        std::fs::write(
            &path,
            format!(
                "unique process draws
.param shift=agauss(0,0.01,1)
.model dut mos4 delvto={{shift}}
N1 out gate 0 0 dut rd=10
Vdd dd 0 1.8
{}",
                audit::LOAD
            ),
        )?;
        let flags = Flags::from([
            ("--param-seed".into(), "8732".into()),
            ("--osdi".into(), audit::libraries(&dir.0)?),
        ]);
        let (cards, _) = crate::deck::load_inputs(&path, &flags, false, Some("tran"))?;
        let plan = DeckPlan::new(&cards, &flags, None)?;
        let mut cold = Vec::new();
        let mut tuples = std::collections::BTreeSet::new();
        for run in 0..RUNS {
            let die = plan.point_for_run(0, run as u64, &ModelCache::default())?;
            assert!(tuples.insert(die.models["dut"].numeric[0].1.to_bits()));
            cold.push(audit::observe(&die, die.circuit(), trial_exit)?);
            assert_eq!(cold[run].exit, crate::Exit::Ok);
        }
        for workers in [1, 4, 8] {
            // Share the budget across all ranges so every worker count
            // exercises admission at capacity, including concurrent misses.
            let cache = ModelCache::default();
            let check = |run: usize| -> Result<_> {
                let die = plan.point_for_run(0, run as u64, &cache)?;
                let actual = audit::observe(&die, die.circuit(), trial_exit)?;
                assert_eq!(actual, cold[run], "{workers}T run {run}");
                let counts = audit::counts(&cache);
                assert!(counts.0 <= LIMIT && counts.1 <= LIMIT, "{counts:?}");
                Ok(counts)
            };
            trial_batches(RUNS as u64, workers, |range| {
                for i in range {
                    let counts = check(i as usize)?;
                    if workers == 1 {
                        let expected = LIMIT.min(i as usize + 1);
                        assert_eq!(counts, (expected, expected));
                    }
                }
                Ok(())
            })?;
            for run in [0, LIMIT - 1, LIMIT, RUNS - 1] {
                assert_eq!(check(run)?, (LIMIT, LIMIT));
            }
        }
        Ok(())
    }

    // G-INV-2. The shared draw must reach both devices with their own
    // widths, regardless of which device occupies the first native slot.
    #[cfg(unix)]
    #[test]
    fn osdi_mc_draws_and_yield_survive_card_permutation_and_rename() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let library = crate::deck::trial_audit::build(&dir.0, "mos4", &[])?;
        let file = dir.0.join("draws.sp");
        let mut reference = None;
        // Use plain numeric literals so the worker can replay the full recipe.
        for (wide, narrow, reverse) in [
            ("M9", "M10", false),
            ("M9", "M10", true),
            ("M10", "M9", false),
            ("M2", "M1", false),
        ] {
            let mut cards = [
                format!("{wide} d2 g 0 0 nm w=40e-6 l=1e-6 delvto={{dv}}"),
                format!("{narrow} d1 g 0 0 nm w=10e-6 l=1e-6 delvto={{dv}}"),
            ];
            if reverse {
                cards.reverse();
            }
            std::fs::write(
                &file,
                format!(
                    "two native MOS devices
.param dv=agauss(0,1m,1)
.model nm mos4
Vg g 0 0.8
V1 d1 0 1
V2 d2 0 1
{}
.op
.end",
                    cards.join("\n")
                ),
            )?;
            for workers in [1, 4] {
                let flags = Flags::from([
                    ("--osdi".into(), library.clone()),
                    ("--probe".into(), "i(v1),i(v2)".into()),
                    ("--runs".into(), "12".into()),
                    ("--param-seed".into(), "8732".into()),
                ]);
                let (inputs, rc) = crate::deck::load_inputs(&file, &flags, false, Some("op"))?;
                let plan = DeckPlan::new(&inputs, &flags, rc)?;
                let simulate = |flags: &Flags| -> Result<_> {
                    let spool = Spool::new(workers, flags)?;
                    let mut table = Table::default();
                    let paths = run(
                        &plan,
                        0,
                        plan.nominal_point(0, &plan.models)?,
                        flags,
                        &mut table,
                        &spool,
                    )?;
                    spool.status()?;
                    if flags.contains_key("--spec") {
                        assert_eq!(table.columns.last().unwrap(), "yield");
                        return Ok(table.rows);
                    }
                    Ok(paths
                        .into_iter()
                        .map(std::fs::read_to_string)
                        .collect::<std::io::Result<String>>()?)
                };
                let draws = simulate(&flags)?;
                assert_eq!(draws.lines().count(), 12);
                let mut currents = std::collections::BTreeSet::new();
                for row in draws.lines() {
                    let mut columns = row.rsplit(',');
                    let large: f64 = columns.next().unwrap().parse()?;
                    let small: f64 = columns.next().unwrap().parse()?;
                    assert!((-0.009..-0.007).contains(&small), "{row}");
                    assert_eq!(large, 4. * small);
                    currents.insert(small.to_bits());
                }
                assert_eq!(currents.len(), 12);
                let mut summary_flags = flags.clone();
                summary_flags.insert("--spec".into(), "i(v1) > -10m".into());
                let summary = simulate(&summary_flags)?;
                assert_eq!(summary.trim().rsplit(',').next(), Some("1"));
                let result = (draws, summary);
                assert_eq!(&result, reference.get_or_insert_with(|| result.clone()));
            }
        }
        Ok(())
    }

    #[cfg(unix)]
    #[test]
    fn parameter_trials_match_cold_builds_across_layout_and_branch_changes() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let library = dir.0.join("mos4.osdi");
        let fixture =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_mos4.c");
        assert!(std::process::Command::new("cc")
            .args(["-shared", "-fPIC"])
            .arg(fixture)
            .args(["-lm", "-o"])
            .arg(&library)
            .status()?
            .success());
        let file = dir.0.join("trials.sp");
        let flags = Flags::from([
            ("--analysis".into(), "dc".into()),
            ("--osdi".into(), library.display().to_string()),
            ("--probe".into(), "v(out)".into()),
            ("--runs".into(), "64".into()),
            ("--param-seed".into(), "8732".into()),
        ]);
        std::fs::write(
            &file,
            "sampled device
.param z=agauss(0,1,1)
.model dut mos4
Vdd dd 0 1.8
Vg gate 0 {0.75+0.01*max(z,0)}
.if z > 1
R1 dd mid 10
R2 mid out 90
.else
R1 dd out 100
.endif
N1 out gate 0 0 dut rd={if(z < -0.5,10,0)} delvto={0.02*z}
.end",
        )?;
        let (cards, rc) = crate::deck::load_inputs(&file, &flags, false, Some("dc"))?;
        let plan = DeckPlan::new(&cards, &flags, rc)?;
        let cache = crate::deck::ModelCache::default();
        let mut expected = String::new();
        let mut sizes = std::collections::BTreeSet::new();
        for i in 0..64 {
            let die = plan.point_for_run(0, i, &cache)?;
            let mut c = die.circuit()?;
            let x = c.operating_point(None, None, &Backend::Auto)?;
            sizes.insert((die.elements().len(), x.len()));
            let v = voltage(&x, c.node("out").unwrap());
            expected.push_str(&format!("{i},ok,{v}\n"));
        }
        assert_eq!(sizes.len(), 3);
        for workers in [1, 20] {
            let spool = Spool::new(workers, &flags)?;
            let paths = run(
                &plan,
                0,
                schema_deck(&plan, 0, &flags, &cache)?,
                &flags,
                &mut Table::default(),
                &spool,
            )?;
            let rows = paths
                .into_iter()
                .map(std::fs::read_to_string)
                .collect::<std::io::Result<String>>()?;
            assert_eq!(rows, expected, "{workers} workers");
        }
        Ok(())
    }

    #[test]
    fn trial_bits_match_sequential_draws_and_cold_rebuilds() -> Result<()> {
        for (file, source, mean, sigma, seed) in [
            ("switch.sp", "vGate", 0.5, 0.4_f64, u64::MAX),
            ("diode.sp", "Ibias", 0.001, 0.0001, 0),
        ] {
            let path = Path::new(env!("CARGO_MANIFEST_DIR"))
                .join("tests/analysis")
                .join(file);
            let flags = Flags::from([
                ("--probe".into(), "v(out)".into()),
                ("--source".into(), source.into()),
                ("--mean".into(), mean.to_string()),
                ("--sigma".into(), sigma.to_string()),
                ("--runs".into(), "127".into()),
                ("--seed".into(), seed.to_string()),
            ]);
            let probe = Probe::parse("v(out)")?;
            let mut deck = load_deck(&path, &flags)?;
            let mut sequential = seed;
            let mut expected = Vec::new();
            for i in 0..127 {
                let draw = sigma.mul_add(standard_normal(&mut sequential), mean);
                deck.set_dc_source(source, draw)?;
                let mut c = circuit(&deck)?;
                let x = c.operating_point(None, None, &Backend::Auto)?;
                let value = voltage(&x, deck.resolve(&probe, &c)?);
                expected.push([i as f64, draw, value].map(f64::to_bits));
            }
            for threads in [1, 20] {
                let mut table = Table::default();
                let (cards, rc) = crate::deck::load_inputs(&path, &flags, false, None)?;
                let plan = DeckPlan::new(&cards, &flags, rc)?;
                let spool = Spool::new(threads, &flags)?;
                let batches = run(
                    &plan,
                    0,
                    plan.point(0, &Default::default())?,
                    &flags,
                    &mut table,
                    &spool,
                )?;
                let rows = batches
                    .into_iter()
                    .map(std::fs::read_to_string)
                    .collect::<std::io::Result<String>>()?;
                assert_eq!(rows.lines().count(), expected.len());
                for (line, reference) in rows.lines().zip(&expected) {
                    let bits: Vec<_> = line
                        .split(',')
                        .map(|v| v.parse::<f64>().unwrap().to_bits())
                        .collect();
                    assert_eq!(&bits, reference, "{file} {threads} threads: {line}");
                }
            }
        }
        Ok(())
    }
}
