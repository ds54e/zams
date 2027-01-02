//! CLI bridge to the library's single-writer campaign ledger.
#[path = "study.rs"]
pub(crate) mod study;
use std::io::Write as _;
#[path = "corner.rs"]
mod corner;
#[path = "high.rs"]
mod high;
#[path = "report.rs"]
mod report;
mod shard;
pub(crate) use shard::conflicts as shard_conflicts;
#[path = "stop.rs"]
mod stop;

use super::{
    mc::{
        scalar::{ScalarRequest, TrialOverride},
        summary::{Limit as MetricLimit, Spec},
    },
    DeckPlan, Flags, Result,
};
use crate::deck::ModelCache;
use std::{
    collections::{BTreeMap, BTreeSet},
    path::{Path, PathBuf},
    sync::{
        atomic::{AtomicUsize, Ordering},
        mpsc,
    },
    thread,
};
use zams_cli::campaign::{
    binary_identity, select_spot_check_chunk, Campaign, CampaignError, CampaignFingerprint,
    LedgerReader, PointFingerprint, StartMode, Trial, TrialStatus, CHUNK_TRIALS,
};

const HELP: &str = "Usage: zams study mc --netlist FILE [--corner NAME=FILE ...]
    [--temp -40,27,125] [--set NAME=VALUE[,VALUE...] ...]
    --analysis dc|ac|tran [--preset cx|ax] [--probe 'v(out)'] --runs N --seed N
    [--variation all|mismatch|process] [--spec 'metric < 100p' ...]
    --campaign DIR [--resume] [--threads N] [--rank-top-k K]
    [--auto-stop --min-yield P [--alpha 0.05]]
    [--high-sigma [--scaled-sigma]] [--threshold V [--trigger EXPR]]
    [--shard K/M] [--json]
       zams study mc --merge-shards PART... [--campaign DIR] [--threads N] [--json]
Use a distinct --campaign DIR for each shard. K and M are integers, 1 <= K <= M.
Case i is the zero-based PVT point in campaign order, including all its MC trials.
Shard K/M takes i = K-1, K-1+M, ... with the original seed and trial numbers.
shard.json records shard_index, shard_count, total_cases, global_case_indices
and campaign_fingerprint. Keep it with campaign.json and trials.zlg.
Supply all M directories or shard.json paths in any order, or their parent
directory. Include empty tail shards. Merge checks coverage before reporting.
Shard exit 0 means capture succeeded. Merge evaluates specs and stopping rules
across the full matrix. With --auto-stop, each shard samples up to --runs.
Merge writes report.json and report.csv in a new --campaign DIR or prints
the report without DIR. Match --threads for identical --json provenance.
Merged trials.zlg matches a fresh, unsharded serial run (--threads 1) byte for byte.
Auto-stop compares joint yield to P (0 < P < 1). Looks double from 64 to --runs.
Use --alpha for the total error budget across all points (default 0.05).
High-sigma uses fixed N defensive mixture IS. Scaled sigma is extrapolation only.
For transient timing use one voltage probe and the crossing options of tranmatch.
Each corner file is a SPICE include before the root deck's first card.
Without --corner, run the base deck. Use Spectre statistics for process variation.
Each point gets N independent cold starts. Probes use the last sample (AC magnitude).
Matching .meas cards are also recorded. All specs must pass for joint yield.
Resume verifies one stored chunk per point and reuses matching trials.
Reports use population sigma. Worst point means lowest joint yield, then first index.";

pub(super) struct Corner {
    pub(super) name: String,
    pub(super) flags: Flags,
}

struct Point<'a> {
    corner: &'a Corner,
    plan: &'a DeckPlan<'a>,
    index: usize,
    selected: bool,
    // The probe and its adjoint both refer to the final bias on the curve.
    probe_index: usize,
    request: ScalarRequest<'a>,
    temperature: f64,
    overrides: BTreeMap<String, String>,
    source: &'a crate::cards::Cards,
    inputs: BTreeSet<PathBuf>,
    libraries: Vec<PathBuf>,
    sampling: Option<high::Sampling>,
}

// A rebuilt temperature curve starts at the scheduling coordinate, but
// scalar probes read its last actual sample (also for descending sweeps).
fn dc_probe_temperature(plan: &DeckPlan, index: usize) -> Result<Option<f64>> {
    let Some(("temp", range)) = plan.template.dc_curve(index)? else {
        return Ok(None);
    };
    let coordinates = plan.template.point_parameters(range.end - 1)?;
    Ok(Some(
        *coordinates.get("temp").ok_or("missing DC temperature")?,
    ))
}

fn ordered_inputs(
    corner: &Corner,
    source: &crate::cards::Cards,
    inputs: &BTreeSet<PathBuf>,
    libraries: &[PathBuf],
) -> Result<Vec<PathBuf>> {
    // Keep the root and corner first, independent of their filesystem names.
    let mut files = Vec::new();
    let mut remaining = inputs.clone();
    for key in ["--netlist", "--corner"] {
        if let Some(path) = corner.flags.get(key) {
            let path = PathBuf::from(path);
            remaining.remove(&crate::source_text::canonicalize_input(&path)?);
            files.push(path);
        }
    }
    // Preserve the loader's first-use order for nested SPICE includes.
    for path in source.campaign_includes.iter().flatten() {
        if remaining.remove(path) {
            files.push(path.clone());
        }
    }
    files.extend(remaining.into_iter().filter(|p| !libraries.contains(p)));
    Ok(files)
}
// Both study modes must persist the same verdict for a sampled deck. Do
// not emit checks here: a worker may be solving padding or a spot check.
fn assertion_failure(deck: &crate::deck::LoadedDeck) -> Result<Option<Trial>> {
    let Err(e) = crate::soa::check_assertions(deck, crate::soa::Scope::Campaign) else {
        return Ok(None);
    };
    let status = match crate::outcome::classify(e.as_ref()) {
        crate::Exit::Fail => TrialStatus::AssertionFailed(e.to_string()),
        crate::Exit::Inconclusive => TrialStatus::AssertionUnknown(e.to_string()),
        crate::Exit::Exec => TrialStatus::SolverFailed {
            code: 4,
            message: e.to_string(),
        },
        _ => return Err(super::mc::TrialInputError(e).into()),
    };
    Ok(Some(Trial {
        status,
        metric_bits: Vec::new(),
    }))
}

// A sampled expression or device can be invalid before the first solve.
// Store the diagnostic even in the padded tail of a reusable chunk. Reports
// and exit status are reduced only over the requested prefix.
fn failed_sample(error: Box<dyn std::error::Error>) -> Result<Trial> {
    if fatal_error(error.as_ref()) {
        return Err(error);
    }
    Ok(Trial {
        status: TrialStatus::SolverFailed {
            code: 1,
            message: error.to_string(),
        },
        metric_bits: Vec::new(),
    })
}

impl Point<'_> {
    fn fingerprint(&self) -> Result<PointFingerprint> {
        let files = ordered_inputs(self.corner, self.source, &self.inputs, &self.libraries)?;
        let fingerprint = PointFingerprint::compute(
            &files,
            &self.libraries,
            &self.corner.name,
            self.temperature,
            &self.overrides,
        )?;
        self.source.verify_campaign_sources(&fingerprint)?;
        Ok(fingerprint)
    }

    fn trial(&self, run: u64, metrics: &[String]) -> Result<Trial> {
        // Only the immutable elaboration plan is shared. Never fork a solved
        // circuit or reuse mutable model state, even within a single chunk.
        if let Some(s) = &self.sampling {
            let (x, _) = s.draw(run);
            return self.injected(s, &x, run, metrics).or_else(failed_sample);
        }
        let deck = match self
            .plan
            .point_for_run(self.index, run, &ModelCache::default())
        {
            Err(e) if self.plan.resample_params => return failed_sample(e),
            result => result?,
        };
        self.evaluate(deck, run, metrics, None)
    }

    fn evaluate(
        &self,
        mut deck: crate::deck::LoadedDeck,
        run: u64,
        metrics: &[String],
        ledger: Option<&crate::front::DrawLedger>,
    ) -> Result<Trial> {
        if deck.inputs != self.inputs || deck.libraries != self.libraries {
            return Err("MC draw changed campaign input dependencies".into());
        }
        // Check the sampled transient bias before changing the DC source.
        let assertion = assertion_failure(&deck)?;
        if let Some(trial) = assertion.as_ref() {
            if matches!(trial.status, TrialStatus::SolverFailed { .. })
                || self.corner.flags.contains_key("--threshold")
            {
                return Ok(assertion.unwrap());
            }
        }
        let mut build = || {
            if self.corner.flags["--analysis"] == "dc" {
                deck.set_dc_start()?;
            }
            deck.circuit()
        };
        let circuit = match build() {
            Err(e) if self.plan.resample_params => return failed_sample(e),
            result => result?,
        };
        let request = &self.request;
        let labels = request.labels(&deck);
        circuit.set_osdi_workers(1);
        if self.corner.flags.contains_key("--threshold") {
            return self.timing(&deck, circuit);
        }
        let bound = request.bind(&deck, &circuit)?;
        let draw = ledger.map(TrialOverride::Latent);
        let values = match request.solve(&deck, circuit, bound, run, draw, &mut None) {
            Ok(values) => values,
            Err(e) => return failed_sample(e),
        };
        // Injected draws check finiteness against the active limits below
        // the search or estimator, so an unrelated .meas cannot veto them.
        if ledger.is_none() && values.iter().flatten().any(|v| !v.is_finite()) {
            return failed_sample("non-finite scalar result".into());
        }
        // A missing conditional measurement is unresolved. Preserve the
        // other metrics and fail only specs that need the missing value.
        let mut bits = vec![f64::NAN.to_bits(); metrics.len()];
        for (label, value) in labels.iter().zip(values) {
            let i = metrics
                .iter()
                .position(|m| m.eq_ignore_ascii_case(label))
                .ok_or_else(|| format!("unexpected campaign metric {label}"))?;
            bits[i] = value.unwrap_or(f64::NAN).to_bits();
        }
        Ok(Trial {
            status: assertion.map_or(TrialStatus::Ok, |t| t.status),
            metric_bits: bits,
        })
    }
}

trait Work: Sync {
    fn supported(&self) -> bool {
        true
    }
    fn check_resume(&self) -> bool {
        true
    }
    fn chunk(&self, id: u32, metrics: &[String]) -> Result<Vec<Trial>>;
}
impl Work for Point<'_> {
    fn supported(&self) -> bool {
        self.selected
            && !self
                .sampling
                .as_ref()
                .is_some_and(high::Sampling::unsupported)
    }
    fn chunk(&self, id: u32, metrics: &[String]) -> Result<Vec<Trial>> {
        let first = u64::from(id) * CHUNK_TRIALS as u64;
        (first..first + CHUNK_TRIALS as u64)
            .map(|i| self.trial(i, metrics))
            .collect()
    }
}

// The solver API also carries fallible allocation and internal worker
// errors as protocol violations. Those must never become reusable samples.
fn fatal_error(mut error: &(dyn std::error::Error + 'static)) -> bool {
    loop {
        if error.is::<std::io::Error>()
            || error.is::<std::collections::TryReserveError>()
            || error.is::<super::mc::TrialInputError>()
        {
            return true;
        }
        let message = error.to_string();
        if [
            // The mismatch workers add draw context and forward errors as
            // strings, including OS diagnostics and TryReserveError messages.
            " (os error ",
            "failed to allocate",
            "sweep exceeds available storage",
            "insufficient sparse factor capacity",
            "worker panicked",
            "out of memory",
            "allocation failed",
        ]
        .iter()
        .any(|text| message.contains(text))
        {
            return true;
        }
        let Some(source) = error.source() else {
            return false;
        };
        error = source;
    }
}

// A replacement can break path resolution or parsing before append checks
// the inputs. Only a confirmed edit should supersede the chunk diagnostic.
fn chunk_error(
    campaign: &Campaign,
    original: Box<dyn std::error::Error>,
) -> Box<dyn std::error::Error> {
    match campaign.verify_inputs_unchanged() {
        Err(changed @ CampaignError::InputChanged(_)) => changed.into(),
        _ => original,
    }
}

// One shared queue across all points. The bounded channel gives the writer
// backpressure and disconnects workers on the first fatal error.
fn solve(
    campaign: &mut Campaign,
    points: &[impl Work],
    metrics: &[String],
    runs: u64,
    threads: usize,
    spot_check: bool,
) -> Result<()> {
    let chunks = runs.div_ceil(CHUNK_TRIALS as u64) as u32;
    let mut jobs = Vec::new();
    let mut checks = 0;
    let mut scheduled = 0;
    for (i, point) in points.iter().enumerate() {
        if !point.supported() {
            continue;
        }
        scheduled += chunks as usize;
        let index = i as u32;
        let reader = campaign.reader();
        if let Some(id) = select_spot_check_chunk(reader.point_chunks(index))
            .filter(|_| spot_check && point.check_resume())
        {
            let trials = point
                .chunk(id, metrics)
                .map_err(|e| chunk_error(campaign, e))?;
            if reader.chunk(index, id) != Some(trials.as_slice()) {
                return Err(CampaignError::Nondeterminism {
                    point_index: index,
                    chunk_id: id,
                }
                .into());
            }
            checks += 1;
        }
        jobs.extend(
            (0..chunks)
                .filter(|&id| reader.chunk(index, id).is_none())
                .map(|id| (index, id)),
        );
    }
    let next = AtomicUsize::new(0);
    let workers = threads.min(jobs.len());
    thread::scope(|scope| -> Result<()> {
        let (send, recv) = mpsc::sync_channel(workers);
        let mut handles = Vec::new();
        for _ in 0..workers {
            let (send, next, jobs) = (send.clone(), &next, &jobs);
            handles.push(thread::Builder::new().spawn_scoped(scope, move || {
                while let Some(&(i, id)) = jobs.get(next.fetch_add(1, Ordering::Relaxed)) {
                    let result = points[i as usize]
                        .chunk(id, metrics)
                        .map_err(|e| format!("point {i}, chunk {id}: {e}"));
                    let failed = result.is_err();
                    if send.send((i, id, result)).is_err() || failed {
                        break;
                    }
                }
            })?);
        }
        drop(send);
        for (i, id, result) in recv {
            let trials = result.map_err(|e| chunk_error(campaign, e.into()))?;
            campaign.append(i, id, &trials)?;
        }
        for worker in handles {
            worker.join().map_err(|_| "campaign worker panicked")?;
        }
        Ok(())
    })?;
    writeln!(
        std::io::stderr(),
        "campaign: solved_chunks={} reused_chunks={} spot_checks={} invalidated_points={:?}",
        jobs.len(),
        scheduled - jobs.len(),
        checks,
        campaign.invalidated_points()
    )?;
    Ok(())
}

pub(super) fn parse_corners(flags: &Flags, corners: Vec<String>) -> Result<Vec<Corner>> {
    let mut names = BTreeSet::new();
    let mut sources = Vec::new();
    for pair in corners {
        let (name, file) = crate::pvt::parse_corner(&pair, &mut names)?;
        let mut options = flags.clone();
        options.insert("--corner".into(), file);
        sources.push(Corner {
            name,
            flags: options,
        });
    }
    if sources.is_empty() {
        sources.push(Corner {
            name: "default".into(),
            flags: flags.clone(),
        });
    }
    Ok(sources)
}

// A resumed ledger is also an input. Preserve structured fingerprint and
// corruption errors for the resume path, including study replacement.
fn campaign_error(e: CampaignError, resume: bool) -> Box<dyn std::error::Error> {
    use std::io::ErrorKind;
    match &e {
        // A fresh campaign owns its destination. Refusing to overwrite an
        // existing path is a publication failure even before the first write.
        CampaignError::AlreadyExists(_) => crate::outcome::output(e),
        CampaignError::Io(io)
            if !resume
                || matches!(
                    io.kind(),
                    ErrorKind::PermissionDenied
                        | ErrorKind::ReadOnlyFilesystem
                        | ErrorKind::StorageFull
                        | ErrorKind::QuotaExceeded
                ) =>
        {
            crate::outcome::output(e)
        }
        _ if resume => crate::outcome::input(e),
        _ => Box::new(e),
    }
}

pub(crate) fn run(extract: bool, args: impl IntoIterator<Item = String>) -> Result<()> {
    let args: Vec<_> = args.into_iter().collect();
    if !extract {
        if let Some(start) = args.iter().position(|arg| arg == "--merge-shards") {
            return shard::merge(args, start);
        }
    }
    let mut specs = Vec::new();
    let mut corners = Vec::new();
    let Some(mut flags) = crate::parse_flags_with(
        args,
        &[
            "--extract",
            "--beta",
            "--replay",
            "--out",
            "--netlist",
            "--corner",
            "--temp",
            "--set",
            "--analysis",
            "--preset",
            "--probe",
            "--runs",
            "--seed",
            "--variation",
            "--spec",
            "--campaign",
            "--shard",
            "--resume",
            "--auto-stop",
            "--alpha",
            "--min-yield",
            "--high-sigma",
            "--scaled-sigma",
            "--threshold",
            "--direction",
            "--occurrence",
            "--trigger",
            "--trigger-threshold",
            "--trigger-direction",
            "--trigger-occurrence",
            "--threads",
            "--rank-top-k",
        ],
        |key, value| {
            match key {
                "--spec" => specs.push(value.to_owned()),
                "--corner" => corners.push(value.to_owned()),
                _ => return false,
            }
            true
        },
    )?
    else {
        writeln!(
            std::io::stdout(),
            "{}",
            if extract { corner::HELP } else { HELP }
        )?;
        return Ok(());
    };
    let shard = flags
        .remove("--shard")
        .as_deref()
        .map(shard::Shard::parse)
        .transpose()?;
    let request = if extract {
        if shard.is_some() {
            return Err("--shard requires study mc".into());
        }
        Some(corner::Request::parse(&mut flags, &mut specs)?)
    } else {
        if ["--extract", "--beta", "--replay", "--out"]
            .iter()
            .any(|&s| flags.contains_key(s))
        {
            return Err("use study corner for extraction".into());
        }
        None
    };
    let dir = PathBuf::from(super::required(&flags, "--campaign")?);
    let resume = flags.remove("--resume").is_some();
    let mut settings = std::collections::BTreeMap::<String, String>::new();
    let analysis = super::required(&flags, "--analysis")?.to_owned();
    if !matches!(analysis.as_str(), "dc" | "ac" | "tran") {
        return Err("--analysis requires dc, ac or tran".into());
    }
    if flags.contains_key("--preset") {
        if extract || analysis != "tran" {
            return Err(crate::Exit::Usage.error("--preset requires study mc --analysis tran"));
        }
        crate::solver_options::Surface::McTran.resolve(&flags)?;
    }
    let scaled = flags.contains_key("--scaled-sigma");
    let high = scaled || flags.contains_key("--high-sigma");
    if high && (specs.is_empty() || flags.contains_key("--rank-top-k")) {
        return Err("high-sigma requires --spec and does not support --rank-top-k".into());
    }
    let timing = flags.contains_key("--threshold");
    if let Some(flag) = flags
        .keys()
        .find(|k| super::tranmatch::FLAGS[1..].contains(&k.as_str()))
    {
        if !(timing && (high || extract) && analysis == "tran" && flags.contains_key("--probe")) {
            return Err(crate::Exit::Input.error(format!(
                "{flag} requires --analysis tran, --threshold and --probe with study corner or --high-sigma"
            )));
        }
    }
    let runs = super::count(&flags, "--runs")?;
    let rule = stop::parse(&flags, high, &specs, runs)?;
    let seed = crate::integer::<u64>(super::required(&flags, "--seed")?)?;
    let threads = super::threads(&flags)?;
    let top = flags
        .contains_key("--rank-top-k")
        .then(|| super::count(&flags, "--rank-top-k"))
        .transpose()?;
    let variation = flags.remove("--variation").unwrap_or_else(|| "all".into());
    if variation != "all" {
        flags.insert("--variation".into(), variation.clone());
    }
    // The outer trial pool owns the worker budget. Each individual solve
    // stays serial, independent of how the campaign was partitioned.
    if crate::outcome::json() {
        crate::outcome::report().threads = Some(threads);
    }
    flags.insert("--threads".into(), "1".into());
    flags.insert("--param-seed".into(), seed.to_string());
    let path = Path::new(super::required(&flags, "--netlist")?);
    let sources = parse_corners(&flags, corners)?;
    crate::limits::trials(sources.len(), runs)?;
    // The existing SPICE frontend expands temperature lists and repeated
    // --set axes as a Cartesian product, also honoring native deck sweeps.
    crate::outcome::phase(crate::Exit::Input);
    let cards = sources
        .iter()
        .map(|src| {
            let (mut cards, rc) =
                crate::deck::load_inputs(path, &src.flags, false, Some(&analysis))?;
            cards.scalar_dc = analysis == "dc";
            Ok((cards, rc))
        })
        .collect::<Result<Vec<_>>>()?;
    let plans = sources
        .iter()
        .zip(&cards)
        .map(|(src, (cards, rc))| DeckPlan::new(cards, &src.flags, rc.clone()))
        .collect::<Result<Vec<_>>>()?;
    let mut points = Vec::new();
    let mut metrics = Vec::<String>::new();
    for ((corner, plan), (source, _)) in sources.iter().zip(&plans).zip(&cards) {
        let indices = plan.template.scalar_points()?;
        crate::limits::trials(points.len() + indices.len(), runs)?;
        for index in indices {
            let curve = plan.template.dc_curve(index)?;
            let deck = plan.nominal_point(index, &plan.models)?;
            let temperature = match dc_probe_temperature(plan, index)? {
                Some(temp) => temp,
                None => deck
                    .options
                    .get("temp")
                    .map_or(Ok(27.), |s| crate::expr::scalar(s))?,
            };
            // The frontend has already normalized units and parameter names.
            // Replace the initial value with this point's swept coordinate.
            let mut overrides: BTreeMap<_, _> = source
                .sets
                .iter()
                .map(|set| (set.name.clone(), set.initial.to_string()))
                .collect();
            for (key, value) in &deck.coordinates {
                if key != "temp" && !curve.as_ref().is_some_and(|(axis, _)| key == axis) {
                    // A synthetic ordinal is independent of --set alter=...
                    // The leading dot cannot occur in a parameter identifier.
                    let axis = if key == "alter" && plan.template.has_alter_ordinal() {
                        ".alter"
                    } else {
                        key
                    };
                    overrides.insert(axis.to_owned(), value.to_string());
                }
            }
            let mut request = ScalarRequest::new(&analysis, &deck, &corner.flags)?;
            if analysis == "dc" {
                request.dc_grid(plan, index, &[])?;
            }
            let circuit = deck.circuit()?;
            request.bind(&deck, &circuit)?;
            let labels = request.labels(&deck);
            if timing {
                if labels.len() != 1 || request.probe_count() != 1 || deck.uic {
                    return Err(
                        "timing requires one voltage probe with DC initialization and no .meas"
                            .into(),
                    );
                }
                super::tranmatch::crossings(
                    &deck,
                    &circuit,
                    &corner.flags["--probe"],
                    &corner.flags,
                )?;
            }
            if analysis == "tran" && !extract {
                // Bind each nominal circuit using the trial's own config path.
                // Timing measurements use the forced TR-BDF2 mesh.
                let policy = if timing {
                    super::tranmatch::mesh(&deck, &circuit, Some(&corner.flags))?
                        .policy(&circuit)?
                } else {
                    circuit.resolved_policy(&request.transient_config(&deck, &circuit)?)?
                };
                let key = if points.is_empty() {
                    "solver_policy".into()
                } else {
                    format!("solver_policy.{}", points.len())
                };
                // Point::fingerprint binds the deck, libraries, temperature and
                // overrides. Only solver settings belong in the campaign lock:
                // the assembled matrix and model identities vary per point.
                let settings_policy = zams_api::ResolvedSolverPolicy {
                    topology_digest: [0; 32],
                    artifact_digest: [0; 32],
                    ..policy
                };
                settings.insert(key, zams_cli::pdk_install::hex(&settings_policy.digest()?));
            }
            let point = Point {
                sampling: None,
                selected: shard.is_none_or(|s| s.contains(points.len())),
                corner,
                plan,
                index,
                probe_index: curve.map_or(index, |(_, range)| range.end - 1),
                request,
                temperature,
                overrides,
                source,
                inputs: deck.inputs,
                libraries: deck.base.libraries,
            };
            if metrics.is_empty() {
                if labels
                    .iter()
                    .map(|s| s.to_ascii_lowercase())
                    .collect::<BTreeSet<_>>()
                    .len()
                    != labels.len()
                {
                    return Err("duplicate campaign metric".into());
                }
                metrics = labels;
            } else if metrics != labels {
                return Err("campaign points must have the same metric names".into());
            }
            points.push(point);
        }
    }
    let limits = bind_specs(&specs, &mut metrics)?;
    if let Some(request) = request {
        return request.run(&points, &metrics, &specs, &limits, seed, threads);
    }
    if high {
        settings.insert(
            "method".into(),
            if scaled {
                "scaled_sigma_extrapolation"
            } else {
                "defensive_mixture_is"
            }
            .into(),
        );
        settings.insert("runs".into(), runs.to_string());
        settings.insert("specs".into(), format!("{specs:?}"));
        for &key in super::tranmatch::FLAGS {
            if let Some(v) = flags.get(key) {
                settings.insert(key.into(), v.clone());
            }
        }
        for (i, p) in points.iter_mut().enumerate() {
            if !p.selected {
                continue;
            }
            p.prepare(&metrics, &limits, seed, scaled)?;
            if shard.is_none() {
                lock_proposal(&mut settings, i, &p.sampling.as_ref().unwrap().proposal);
            }
        }
    }
    if let Some(rule) = &rule {
        rule.lock(&mut settings, &specs, points.len());
    }
    if analysis == "tran" {
        settings.insert("solver_policy_schema".into(), "SOLVPOL2".into());
    }
    let mut fp = CampaignFingerprint {
        binary_identity: binary_identity()?.into(),
        analysis_kind: analysis.clone(),
        solver_flags: BTreeMap::from([("threads".into(), "1".into())]),
        settings,
        base_seed: seed,
        variation_mode: variation,
        metric_names: metrics,
        start_mode: StartMode::Cold,
    };
    let fingerprints = points
        .iter()
        .map(Point::fingerprint)
        .collect::<Result<Vec<_>>>()?;
    let recipe = Recipe { runs, specs, top };
    if let Some(part) = shard {
        part.bind(&mut fp, &fingerprints, &recipe);
    }
    if !resume {
        if let Some(parent) = dir.parent() {
            std::fs::create_dir_all(parent).map_err(crate::outcome::output)?;
        }
    }
    let mut ledger =
        Campaign::open(&dir, &fp, &fingerprints, resume).map_err(|e| campaign_error(e, resume))?;
    if let Some(part) = shard {
        solve(&mut ledger, &points, &fp.metric_names, runs, threads, true)?;
        return part.publish(&dir, ledger, &points, &fp, &recipe, rule.as_ref());
    }
    let (runs, metadata) = if let Some(rule) = rule {
        rule.run(&mut ledger, points.len(), &limits, |ledger, n, first| {
            solve(ledger, &points, &fp.metric_names, n, threads, first)?;
            Ok(ledger.reader())
        })?
    } else {
        solve(&mut ledger, &points, &fp.metric_names, runs, threads, true)?;
        (runs, String::new())
    };
    let result = recipe.render(ledger.reader(), &points, &fp, &limits, runs, &metadata)?;
    publish(Some(ledger), result)
}

fn bind_specs(specs: &[String], metrics: &mut Vec<String>) -> Result<Vec<MetricLimit>> {
    specs
        .iter()
        .map(|spec| Spec::parse(spec)?.bind(metrics, metrics.len(), false))
        .collect()
}

fn lock_proposal(settings: &mut Flags, i: usize, proposal: &zams_solve::high_sigma::Proposal) {
    settings.insert(
        format!("proposal.{i}"),
        format!("defensive=0.1 scales={:?} {proposal:?}", high::SCALES),
    );
}

fn is_high_sigma(fp: &CampaignFingerprint) -> bool {
    matches!(
        fp.settings.get("method").map(String::as_str),
        Some("defensive_mixture_is" | "scaled_sigma_extrapolation")
    )
}

type Report = (String, String, Option<&'static str>);

#[derive(Clone, PartialEq, Eq)]
struct Recipe {
    runs: u64,
    specs: Vec<String>,
    top: Option<u64>,
}

impl Recipe {
    fn render(
        &self,
        reader: &LedgerReader,
        points: &[impl report::Case],
        fp: &CampaignFingerprint,
        limits: &[MetricLimit],
        runs: u64,
        metadata: &str,
    ) -> Result<Report> {
        if is_high_sigma(fp) {
            return report::high_sigma(reader, points, fp, runs, &self.specs, limits);
        }
        let (csv, mut json) =
            report::render(reader, points, fp, runs, &self.specs, limits, self.top)?;
        json.insert_str(1, metadata);
        Ok((csv, json, None))
    }
}

// Hash the flushed state and the files published by this invocation while
// the campaign lock still excludes other writers, including on resume.
fn record_artifacts(ledger: &Campaign, published: &[&str]) -> Result<()> {
    for name in ["campaign.json", "trials.zlg"].iter().chain(published) {
        let path = ledger.directory().join(name);
        crate::outcome::artifact(&path, &path, true).map_err(crate::outcome::output)?;
    }
    Ok(())
}

fn publish(mut ledger: Option<Campaign>, (csv, json, reason): Report) -> Result<()> {
    if let Some(ledger) = &mut ledger {
        ledger
            .publish_reports(&csv, &json)
            .map_err(crate::outcome::output)?;
        record_artifacts(ledger, &["report.csv", "report.json"])?;
    }
    if crate::outcome::json() {
        writeln!(crate::outcome::stdout(), "{json}")?;
    } else if ledger.is_none() {
        write!(std::io::stdout(), "{json}")?;
    }
    if let Some(ledger) = ledger {
        ledger.close().map_err(crate::outcome::output)?;
    }
    if let Some(reason) = reason {
        return Err(crate::Exit::Inconclusive.error(format!("inconclusive: {reason}")));
    }
    Ok(())
}

#[test]
fn failed_chunk_reports_only_confirmed_input_changes() -> Result<()> {
    struct FailedRead;
    impl Work for FailedRead {
        fn chunk(&self, _: u32, _: &[String]) -> Result<Vec<Trial>> {
            Err(std::io::Error::from(std::io::ErrorKind::NotFound).into())
        }
    }

    let dir = crate::Scratch::new()?;
    let input = dir.0.join("load.s1p");
    std::fs::write(&input, "# Hz S RI\n0 .25 0\n")?;
    let point = PointFingerprint::compute(
        std::slice::from_ref(&input),
        &[],
        "tt",
        25.,
        &BTreeMap::new(),
    )?;
    let fp = CampaignFingerprint {
        binary_identity: "test".into(),
        analysis_kind: "ac".into(),
        solver_flags: BTreeMap::new(),
        settings: BTreeMap::new(),
        base_seed: 1,
        variation_mode: "process".into(),
        metric_names: vec!["gain".into()],
        start_mode: StartMode::Cold,
    };
    let mut campaign = Campaign::open(&dir.0.join("run"), &fp, &[point], false)?;
    let fail = |campaign: &mut Campaign| {
        solve(campaign, &[FailedRead], &fp.metric_names, 1, 1, false).unwrap_err()
    };
    let original = fail(&mut campaign).to_string();
    assert!(original.starts_with("point 0, chunk 0: "));

    std::fs::write(&input, "# Hz S RI\n0 .75 0\n")?;
    assert!(matches!(
        fail(&mut campaign).downcast_ref::<CampaignError>(),
        Some(CampaignError::InputChanged(path)) if path == &input
    ));
    std::fs::remove_file(input)?;
    assert_eq!(fail(&mut campaign).to_string(), original);
    assert!(campaign.reader().collect_ordered().is_empty());
    Ok(())
}
