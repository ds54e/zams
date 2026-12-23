//! CLI bridge to the library's single-writer campaign ledger.
use std::io::Write as _;
#[path = "high.rs"]
mod high;
#[path = "report.rs"]
mod report;

use super::{
    mc::{scalar::ScalarRequest, summary::Spec},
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
    PointFingerprint, StartMode, Trial, TrialStatus, CHUNK_TRIALS,
};

const HELP: &str = "Usage: zams pvt mc --netlist FILE [--corner NAME=FILE ...]
    [--temp -40,27,125] [--set NAME=VALUE[,VALUE...] ...]
    --analysis dc|ac|tran [--probe 'v(out)'] --runs N --seed N
    [--variation all|mismatch|process] [--spec 'metric < 100p' ...]
    --campaign DIR [--resume] [--threads N] [--rank-top-k K]
    [--high-sigma [--scaled-sigma]] [--threshold V [--trigger EXPR]]
High-sigma uses fixed N defensive mixture IS. Scaled sigma is extrapolation only.
For transient timing use one voltage probe and the crossing options of tranmatch.
Each corner file is a SPICE include before the root deck's first card.
Without --corner, run the base deck. Use Spectre statistics for process variation.
Each point gets N independent cold starts. Probes use the last sample (AC magnitude).
Matching .meas cards are also recorded. All specs must pass for joint yield.
Resume verifies one stored chunk per point and reuses matching trials.
Reports use population sigma. Worst point means lowest joint yield, then first index.";

struct Corner {
    name: String,
    flags: Flags,
}

struct Point<'a> {
    corner: &'a Corner,
    plan: &'a DeckPlan<'a>,
    index: usize,
    request: ScalarRequest<'a>,
    temperature: f64,
    overrides: BTreeMap<String, String>,
    source: &'a crate::cards::Cards,
    inputs: BTreeSet<PathBuf>,
    libraries: Vec<PathBuf>,
    sampling: Option<high::Sampling>,
}

impl Point<'_> {
    fn fingerprint(&self) -> Result<PointFingerprint> {
        // Keep the root and corner first, independent of their filesystem names.
        let mut files = Vec::new();
        let mut remaining = self.inputs.clone();
        for key in ["--netlist", "--corner"] {
            if let Some(path) = self.corner.flags.get(key) {
                let path = PathBuf::from(path);
                remaining.remove(&path.canonicalize()?);
                files.push(path);
            }
        }
        // Preserve the loader's first-use order for nested SPICE includes.
        for path in self.source.campaign_includes.iter().flatten() {
            if remaining.remove(path) {
                files.push(path.clone());
            }
        }
        files.extend(
            remaining
                .into_iter()
                .filter(|p| !self.libraries.contains(p)),
        );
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
            return match self.injected(s, &x, run, metrics) {
                Ok(t) => Ok(t),
                Err(e) if fatal_error(e.as_ref()) => Err(e),
                Err(e) => Ok(Trial {
                    status: TrialStatus::SolverFailed {
                        code: 1,
                        message: e.to_string(),
                    },
                    metric_bits: Vec::new(),
                }),
            };
        }
        let deck = self
            .plan
            .point_for_run(self.index, run, &ModelCache::default())?;
        self.evaluate(deck, run, metrics)
    }

    fn evaluate(
        &self,
        mut deck: crate::deck::LoadedDeck,
        run: u64,
        metrics: &[String],
    ) -> Result<Trial> {
        if deck.inputs != self.inputs || deck.libraries != self.libraries {
            return Err("MC draw changed campaign input dependencies".into());
        }
        if self.corner.flags["--analysis"] == "dc" {
            deck.set_dc_start()?;
        }
        // Preserve the scalar values for statistics, individual specs and
        // the high-sigma pilot even when a mandatory monitor fails.
        let status = if self.corner.flags["--analysis"] == "tran" {
            match crate::soa::assess(&deck, false)?.1 {
                crate::soa::Verdict::Pass => TrialStatus::Ok,
                crate::soa::Verdict::Violated => TrialStatus::AssertionViolated,
                crate::soa::Verdict::Unknown => TrialStatus::AssertionUnknown,
            }
        } else {
            TrialStatus::Ok
        };
        let request = &self.request;
        let labels = request.labels(&deck);
        let circuit = deck.circuit()?;
        circuit.set_osdi_workers(1);
        if self.corner.flags.contains_key("--threshold") {
            let mut trial = self.timing(&deck, circuit)?;
            trial.status = status;
            return Ok(trial);
        }
        let bound = request.bind(&deck, &circuit)?;
        // Loading, elaboration and binding errors above are fatal. Only the
        // in-memory numerical solve can contribute a solver failure.
        let failure = |message| Trial {
            status: TrialStatus::SolverFailed { code: 1, message },
            metric_bits: Vec::new(),
        };
        let values = match request.solve(&deck, circuit, bound, run, None, &mut None) {
            Ok(values) => values,
            Err(e) if fatal_error(e.as_ref()) => return Err(e),
            Err(e) => return Ok(failure(e.to_string())),
        };
        if values.iter().flatten().any(|v| !v.is_finite()) {
            return Ok(failure("non-finite scalar result".into()));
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
            status,
            metric_bits: bits,
        })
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

// One shared queue across all points. The bounded channel gives the writer
// backpressure and disconnects workers on the first fatal error.
fn solve(
    campaign: &mut Campaign,
    points: &[Point],
    metrics: &[String],
    runs: u64,
    threads: usize,
) -> Result<()> {
    let chunks = runs.div_ceil(CHUNK_TRIALS as u64) as u32;
    let mut jobs = Vec::new();
    let mut checks = 0;
    let mut scheduled = 0;
    for (i, point) in points.iter().enumerate() {
        if point
            .sampling
            .as_ref()
            .is_some_and(high::Sampling::unsupported)
        {
            continue;
        }
        scheduled += chunks as usize;
        let index = i as u32;
        let reader = campaign.reader();
        if let Some(id) = select_spot_check_chunk(reader.point_chunks(index)) {
            if reader.chunk(index, id) != Some(point.chunk(id, metrics)?.as_slice()) {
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
            campaign.append(i, id, &result?)?;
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

fn parse_corners(flags: &Flags, corners: Vec<String>) -> Result<Vec<Corner>> {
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

pub(crate) fn run(args: impl IntoIterator<Item = String>) -> Result<()> {
    let mut specs = Vec::new();
    let mut corners = Vec::new();
    let Some(mut flags) = crate::parse_flags_with(
        args,
        &[
            "--netlist",
            "--corner",
            "--temp",
            "--set",
            "--analysis",
            "--probe",
            "--runs",
            "--seed",
            "--variation",
            "--spec",
            "--campaign",
            "--resume",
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
        writeln!(std::io::stdout(), "{HELP}")?;
        return Ok(());
    };
    let dir = PathBuf::from(super::required(&flags, "--campaign")?);
    let resume = flags.remove("--resume").is_some();
    let (_, mut settings) = crate::sim::check_solver_environment()?;
    let analysis = super::required(&flags, "--analysis")?.to_owned();
    if !matches!(analysis.as_str(), "dc" | "ac" | "tran") {
        return Err("--analysis requires dc, ac or tran".into());
    }
    let scaled = flags.contains_key("--scaled-sigma");
    let high = scaled || flags.contains_key("--high-sigma");
    if high && (specs.is_empty() || flags.contains_key("--rank-top-k")) {
        return Err("high-sigma requires --spec and does not support --rank-top-k".into());
    }
    let timing = flags.contains_key("--threshold");
    if flags
        .keys()
        .any(|k| super::tranmatch::FLAGS[1..].contains(&k.as_str()))
        && !(timing && high && analysis == "tran" && flags.contains_key("--probe"))
    {
        return Err("timing requires --high-sigma --analysis tran --threshold and --probe".into());
    }
    let runs = super::count(&flags, "--runs")?;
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
    flags.insert("--threads".into(), "1".into());
    flags.insert("--param-seed".into(), seed.to_string());
    let path = Path::new(super::required(&flags, "--netlist")?);
    let sources = parse_corners(&flags, corners)?;
    crate::limits::trials(sources.len(), runs)?;
    // The existing SPICE frontend expands temperature lists and repeated
    // --set axes as a Cartesian product, also honoring native deck sweeps.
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
            let temperature = deck
                .options
                .get("temp")
                .map_or(Ok(27.), |s| crate::expr::scalar(s))?;
            // The frontend has already normalized units and parameter names.
            // Replace the initial value with this point's swept coordinate.
            let mut overrides: BTreeMap<_, _> = source
                .sets
                .iter()
                .map(|set| (set.name.clone(), set.initial.to_string()))
                .collect();
            for (key, value) in &deck.coordinates {
                if key != "temp" && !curve.as_ref().is_some_and(|(axis, _)| key == axis) {
                    overrides.insert(key.clone(), value.to_string());
                }
            }
            let mut request = ScalarRequest::new(&analysis, &deck, &corner.flags)?;
            if analysis == "dc" {
                request.dc_grid(plan, index)?;
            }
            request.bind(&deck, &deck.circuit()?)?;
            let labels = request.labels(&deck);
            if timing && (labels.len() != 1 || request.probe_count() != 1 || deck.uic) {
                return Err(
                    "timing requires one voltage probe with DC initialization and no .meas".into(),
                );
            }
            let point = Point {
                sampling: None,
                corner,
                plan,
                index,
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
    let mut limits = Vec::new();
    for spec in &specs {
        let n = metrics.len();
        limits.push(Spec::parse(spec)?.bind(&mut metrics, n, false)?);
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
            p.prepare(&metrics, &limits, seed, scaled)?;
            let proposal = &p.sampling.as_ref().unwrap().proposal;
            settings.insert(
                format!("proposal.{i}"),
                format!("defensive=0.1 scales={:?} {proposal:?}", high::SCALES),
            );
        }
    }
    let fp = CampaignFingerprint {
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
    if !resume {
        if let Some(parent) = dir.parent() {
            std::fs::create_dir_all(parent)?;
        }
    }
    let mut ledger = Campaign::open(&dir, &fp, &fingerprints, resume)?;
    solve(&mut ledger, &points, &fp.metric_names, runs, threads)?;
    let reports = if high {
        report::high_sigma(ledger.reader(), &points, &fp, runs, &specs, &limits)?
    } else {
        report::render(ledger.reader(), &points, &fp, runs, &specs, &limits, top)?
    };
    ledger.publish_reports(&reports.csv, &reports.json)?;
    ledger.close()?;
    if reports.assertion_failed {
        return Err("campaign .assert violated or UNKNOWN (see report.json)".into());
    }
    if let Some(reason) = reports.inconclusive {
        return Err(format!("inconclusive: {reason}").into());
    }
    Ok(())
}
