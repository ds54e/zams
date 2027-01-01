//! Shared-draw studies with raw capture ledgers and read-only reduction.
use super::*;
use zams_cli::cosim_config::reader::Json;
#[path = "study/branches.rs"]
mod branches;
#[path = "study/manifest.rs"]
mod manifest;
#[path = "study/pmic.rs"]
mod pmic;
#[path = "study/power_fsm.rs"]
mod power_fsm;
use manifest::*;
#[path = "study/calc.rs"]
mod calc;
#[path = "study/capture.rs"]
mod capture;
#[path = "study/center_cli.rs"]
mod center_cli;
#[path = "study/equiv.rs"]
mod equiv;
#[path = "study/equiv_cli.rs"]
mod equiv_cli;
#[path = "study/faults_cli.rs"]
mod faults_cli;
#[path = "study/reduce.rs"]
mod reduce;
#[path = "study/rfic.rs"]
mod rfic;
#[path = "study/sram_cli.rs"]
mod sram_cli;
#[path = "study/storage.rs"]
mod storage;
#[path = "study/trim_cli.rs"]
mod trim_cli;
use crate::{cosim::Session, quoted};
use std::{fs, process::ExitCode};
use storage::{Location, Snapshot};
use zams_cli::campaign::LedgerReader;

const HELP: &str = "Usage: zams study run STUDY.json --out DIR [--resume] [--threads N]
       zams study sim|pss --corner NAME=FILE.sp [OPTIONS]
       zams study mc --netlist FILE --analysis dc|ac|tran --runs N --seed N --campaign DIR [OPTIONS]
       zams study corner --netlist FILE --analysis dc|ac|tran [OPTIONS]
       zams study branches MANIFEST --out DIR [--threads N] [--json]
       zams study pmic MANIFEST.json [--threads N] [--json]
       zams study rfic PLAN.json [--threads N] [--osdi FILE] [--json]
       zams study center PLAN.json [--out FILE] [--json] [--adjoint]
       zams study power-fsm FSM.json [--out TIMELINE.ptl] [--json]
       zams study trim PLAN.json [--json]
       zams study sram PLAN.json [--json]
       zams study faults PLAN.json [--json]
       zams study equiv --pvt MANIFEST.json --epsilon-v V --delta-t T
                        --glitch-min-width T --glitch-min-amp V
       zams study report DIR [--specs FILE]
       zams study replay DIR --test T --point P --run R
Run a zams.study/1 manifest with shared process and mismatch draws.
Faults compares op or final DC probe values. See zams study faults --help.
Equiv compares waveform pairs across corners. See zams study equiv --help for
single-pair input (--a FILE.zwf --b FILE.zwf) and comparison modes.
Report reads locked captures without solving. Supply a spec array or revised manifest.
Replay compares one zero-based trial, including its status and binary64 words.
Center optimizes a zams.center/1 linearized WCD surrogate or a deck within the plan's
step and evaluation budgets. For a deck, supply one surface with spec_name
\"deck:targets.json\", surface_id 0, beta 0 and a zero gradient (one entry per axis).
Resolve targets.json relative to the plan and the deck relative to targets.json.
Specify deck, analysis (op, dc, ac or tran), optional corners and specs with a
metric (final probe or .meas name) and min, max or both. Each corner solve counts
as one evaluation. For SPICE decks, --adjoint supports final OP/DC probes,
final AC magnitudes and fixed AC FIND measurements (real, imaginary, magnitude
or dB). Other margins use finite differences. Read summary.center.gradient_provenance
for the latest surfaces' methods, fallback reasons and total solve counts.
Forward solves include finite differences and the bias or AC solves for adjoints.
Power-fsm replays zams.power_fsm/1 rail samples (integer fs) through each domain's
OFF/RAMP/ON/BROWNOUT machine, checks optional expected final states and can write
the zams.ptl/1 state timeline. Inputs are regular files of at most 64 MiB.
Exit 0 for pass, 1 for failed specs, 2 for usage, 3 for input and 5 for unresolved results.";

type Grids = Vec<Vec<f64>>;
// The deck's own sweep per capture, with its source for DC. Explicit capture
// grids and added mask breakpoints are not part of it.
type Sweep = Vec<(Option<String>, Vec<f64>)>;
struct Bench {
    deck_flags: Flags,
    corner: Corner,
    inputs: Vec<(String, crate::deck::Inputs)>,
    netlist_island: Option<usize>,
    session: Option<Session>,
}
struct Job<'a> {
    test: &'a Test,
    bench: &'a Bench,
    plans: &'a [DeckPlan<'a>],
    indices: Vec<usize>,
    grids: Grids,
    noise_grid: Vec<f64>,
    sweep: Sweep,
    params: storage::Parameters,
    inputs: BTreeSet<PathBuf>,
    peer: Option<(Session, crate::digital::PreparedSv)>,
}

fn path(base: &Path, name: &str) -> Result<String> {
    Ok(base
        .join(name)
        .to_str()
        .ok_or("non-UTF8 input path")?
        .to_owned())
}

// Use the same half-LSB as Settling::new. Finite endpoints can still
// overflow on subtraction or underflow to a zero-width band.
fn valid_settling(c: &Capture) -> bool {
    if !(1..=52).contains(&c.bits) {
        return false;
    }
    let band = (c.target - c.initial).abs() * 2f64.powi(-(c.bits as i32 + 1));
    band.is_finite() && band > 0.
}

// Validate the declared axes before loading even the first corner. An
// omitted or empty corner list selects the base deck.
fn validate_plan(s: &Study) -> Result<()> {
    crate::limits::trials(s.corners.len().max(1), s.runs)?;
    for pair in &s.corners {
        let (_, file) = pair.split_once('=').ok_or("expected NAME=FILE corner")?;
        if file.trim().is_empty() {
            return Err(format!("empty study corner file in {pair:?}").into());
        }
    }
    for test in &s.tests {
        for c in &test.capture {
            if c.kind == "settling" && !valid_settling(c) {
                return Err(format!("invalid settling band for {}.{}", test.name, c.name).into());
            }
        }
    }
    for limit in &s.specs {
        if limit.min.zip(limit.max).is_some_and(|(lo, hi)| lo >= hi) {
            return Err(
                format!("invalid spec limits for {}: expected min < max", limit.name).into(),
            );
        }
    }
    Ok(())
}

// Reduction exposes a raw capture by name only when it has one word.
// Check this before creating campaigns or replacing a lock on resume.
fn validate_spec_inputs(s: &Study, snapshots: &[Snapshot]) -> Result<()> {
    let mut needs_calc = BTreeSet::new();
    for (test, snapshot) in s.tests.iter().zip(snapshots) {
        for (c, grid) in test.capture.iter().zip(&snapshot.grids) {
            if !c.direct_scalar(grid) {
                needs_calc.insert((&test.name, &c.name));
            }
        }
    }
    for limit in &s.specs {
        if needs_calc.contains(&(&limit.test, &limit.calc)) {
            return Err(format!("spec requires a scalar calculator: {}", limit.name).into());
        }
    }
    Ok(())
}

fn load(s: &Study, t: &Test, base: &Path) -> Result<Vec<Bench>> {
    let mut flags = t.options.clone();
    for key in [
        "--parasitics",
        "--sv",
        "--veryl",
        "--config",
        "--connect",
        "-f",
        "--digital-bin",
    ] {
        if let Some(v) = flags.get_mut(key) {
            *v = path(base, v)?
        }
    }
    flags.insert("--netlist".into(), path(base, &t.netlist)?);
    flags.insert("--campaign".into(), String::new());
    flags.insert("--analysis".into(), t.analysis.clone());
    flags.insert("--param-seed".into(), s.seed.to_string());
    flags.insert("--threads".into(), "1".into());
    if s.variation != "all" {
        flags.insert("--variation".into(), s.variation.clone());
    }
    if !s.temps.is_empty() {
        flags.insert(
            "--temp".into(),
            s.temps
                .iter()
                .map(ToString::to_string)
                .collect::<Vec<_>>()
                .join(","),
        );
    }
    for (key, values) in &s.sets {
        crate::collect_override(
            &mut flags,
            "--set".into(),
            &format!("{key}={}", values.join(",")),
        )?;
    }
    // Register the targets through --set for the frozen validation deck.
    // The trial always replaces these nominal values before rendering, and
    // keep_defaults() lets a declaration in the deck replace the placeholder.
    for (name, b) in &t.params {
        let value = b.nominal.unwrap_or(1.);
        crate::collect_override(&mut flags, "--set".into(), &format!("{name}={value}"))?;
    }
    let corners = s
        .corners
        .iter()
        .map(|pair| {
            let (name, file) = pair.split_once('=').ok_or("expected NAME=FILE corner")?;
            Ok(format!("{name}={}", path(base, file)?))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut benches = Vec::new();
    for mut corner in parse_corners(&flags, corners)? {
        let flags = &mut corner.flags;
        let mut deck_flags = flags.clone();
        deck_flags.remove("--top");
        let mut netlist_island = None;
        let (inputs, session) = if t.analysis == "cosim" {
            let probes = t
                .capture
                .iter()
                .filter(|c| c.kind == "scalar")
                .map(|c| c.probe.as_str())
                .collect::<Vec<_>>();
            if !probes.is_empty() {
                flags.insert("--probe".into(), probes.join(","));
            }
            let clock = crate::cosim::Clock::from_flags(flags)?;
            let netlist = crate::source_text::canonicalize_input(Path::new(&flags["--netlist"]))?;
            let mut matches = Vec::new();
            let (map, inputs) = crate::cosim::read_project(
                flags,
                &[],
                &deck_flags,
                |island, path, (mut cards, rc), map, needs| {
                    if path == netlist {
                        matches.push(island.to_owned());
                    }
                    keep_defaults(&mut cards, t);
                    let config = cards.cosim_config.clone();
                    let probe = if needs {
                        let plan = DeckPlan::new(&cards, &deck_flags, rc.clone())?;
                        let deck = plan.nominal_point(0, &plan.models)?;
                        Some(deck.node_probe(island, |name, builder| {
                            map.bind_drivers(name, builder, 0)?;
                            Ok(())
                        })?)
                    } else {
                        None
                    };
                    Ok(((cards, rc), config, probe))
                },
            )?;
            // Multiple named islands can instantiate the same file. In that
            // case a device capture needs an explicit island qualifier.
            if let [root] = matches.as_slice() {
                netlist_island = inputs.iter().position(|(name, _)| name == root);
            }
            let session = Session::new(flags, map, clock.quantum.seconds(), clock)?;
            (inputs, Some(session))
        } else {
            let analysis = if t.analysis == "pss" {
                "tran"
            } else {
                &t.analysis
            };
            let (mut cards, rc) = crate::deck::load_inputs_preserving_dc(
                Path::new(&flags["--netlist"]),
                flags,
                analysis,
            )?;
            cards.scalar_dc = analysis == "dc";
            keep_defaults(&mut cards, t);
            (vec![(String::new(), (cards, rc))], None)
        };
        benches.push(Bench {
            deck_flags,
            corner,
            inputs,
            netlist_island,
            session,
        });
    }
    Ok(benches)
}

// EM/IR and PMIC have no sampling context. Keep the ordinary expression
// evaluator (including validation of the spread) and freeze draws at zero.
pub(crate) fn nominal_power_point(
    (cards, rc): &mut crate::deck::Inputs,
    flags: &Flags,
) -> Result<crate::deck::LoadedDeck> {
    // The SPICE evaluator takes a spread and a sigma divisor. In the
    // two-argument form the spread already represents one sigma.
    for line in &mut cards.lines {
        let (cmd, args) = crate::cards::split(&line.text);
        if crate::cards::is_include(cmd) {
            continue;
        }
        let mut ends = Vec::new();
        for (name, rest) in crate::front::function_sites(args) {
            if name.eq_ignore_ascii_case("agauss") {
                if let Ok((fields, tail)) = crate::front::function_arguments(name, rest) {
                    if fields.len() == 2 {
                        ends.push(line.text.len() - tail.len() - 1);
                    }
                }
            }
        }
        ends.sort_unstable();
        for end in ends.into_iter().rev() {
            line.text.insert_str(end, ",1");
        }
    }
    let plan = DeckPlan::new(cards, flags, rc.clone())?;
    if plan.template.point_count() != 1 {
        return Err("this command requires a single deck point".into());
    }
    plan.nominal_point(0, &plan.models)
}

// Validate at the deck's own default when the manifest gives no nominal.
fn keep_defaults(cards: &mut crate::cards::Cards, t: &Test) {
    for set in &mut cards.sets {
        set.fallback = t.params.get(&set.name).is_some_and(|b| b.nominal.is_none());
    }
}

// Defaults can depend on the scheduled point. Draws in a default take their
// mean and add no draw site because no trial evaluates it.
fn defaults(
    cards: &crate::cards::Cards,
    plan: &DeckPlan,
    index: usize,
) -> Result<Vec<(String, f64)>> {
    let names: Vec<_> = cards.sets.iter().filter(|s| s.fallback).collect();
    if names.is_empty() {
        return Ok(vec![]);
    }
    let deck = plan.nominal_point(index, &plan.models)?;
    names
        .into_iter()
        .map(|set| {
            let name = &set.name;
            let value = deck
                .parameters
                .get(name)
                .copied()
                .filter(|v| v.is_finite())
                .ok_or_else(|| format!("cannot resolve default for study parameter {name}"))?;
            Ok((name.clone(), value))
        })
        .collect()
}

type Sites = BTreeMap<u64, String>;
fn prepare<'a>(
    s: &Study,
    t: &'a Test,
    b: &'a Bench,
    plans: &'a [DeckPlan<'a>],
    indices: Vec<usize>,
    sites: &mut Option<Sites>,
) -> Result<(Job<'a>, Location)> {
    let mut decks = vec![];
    let mut inputs = BTreeSet::new();
    let mut libraries = Vec::new();
    let mut found = Sites::new();
    let prefix = format!("{}.", s.dut);
    let mut has_dut = false;
    for ((plan, (name, (cards, _))), &at) in plans.iter().zip(&b.inputs).zip(&indices) {
        let ledger = crate::front::DrawLedger::default();
        let params = defaults(cards, plan, at)?;
        let deck = plan.frozen_study_trial(at, &ledger, &params)?;
        let draws = ledger.sites();
        has_dut |= draws
            .device_owner
            .values()
            .any(|owner| owner == &s.dut || owner.starts_with(&prefix));
        has_dut |= deck.element_names().any(|e| e.starts_with(&prefix));
        // Global parameters and process draws can feed the DUT without
        // having a device owner. Compare their keys across benches too.
        found.extend(draws.labels);
        inputs.extend(deck.inputs.iter().cloned());
        libraries.extend(deck.libraries.iter().cloned());
        decks.push((name.clone(), deck));
    }
    if !has_dut || sites.as_ref().is_some_and(|expected| *expected != found) {
        return Err(format!(
            "{}: missing DUT {} or differing draw site keys: {found:?}",
            t.name, s.dut
        )
        .into());
    }
    sites.get_or_insert(found);
    let deck = &decks[0].1;
    let temperature = deck
        .options
        .get("temp")
        .map_or(Ok(27.), |v| crate::expr::scalar(v))?;
    // Let a sweep replace only its own island's initial value.
    let mut values = BTreeMap::<_, BTreeMap<_, _>>::new();
    for (i, ((name, (source, _)), (_, deck))) in b.inputs.iter().zip(&decks).enumerate() {
        for set in &source.sets {
            if !t.params.contains_key(&set.name) {
                values
                    .entry(&set.name)
                    .or_default()
                    .insert(name, set.initial);
            }
        }
        for (key, value) in &deck.coordinates {
            if (key != "temp" || i != 0)
                && !t.params.contains_key(key)
                && !plans[i]
                    .template
                    .dc_curve(indices[i])?
                    .is_some_and(|(axis, _)| key == axis)
            {
                values.entry(key).or_default().insert(name, *value);
            }
        }
    }
    let mut overrides = BTreeMap::new();
    for (key, islands) in values {
        // Unique unqualified axes still join with ordinary analog tests.
        let shared = islands.len() > 1;
        for (name, value) in islands {
            let qualified = crate::cosim::qualified(name, key);
            let label = if shared || key == "temp" || s.sets.contains_key(&qualified) {
                qualified
            } else {
                key.clone()
            };
            overrides.insert(label, value.to_string());
        }
    }
    let (_, (source, _)) = &b.inputs[0];
    let mut files = ordered_inputs(&b.corner, source, &inputs, &libraries)?;
    let (grids, noise_grid) = t.grids(&decks, b.netlist_island)?;
    let sweep = if t.params.is_empty() {
        Sweep::new()
    } else {
        t.sweep(deck)?
    };
    let flags = &b.corner.flags;
    let sv_sha256 = if let Some(session) = &b.session {
        let (inputs, digest) = session.study_inputs(flags)?;
        files.extend(inputs);
        digest
    } else {
        None
    };
    let fp =
        PointFingerprint::compute(&files, &libraries, &b.corner.name, temperature, &overrides)?;
    for (_, (source, _)) in &b.inputs {
        source.verify_campaign_sources(&fp)?;
    }
    let location = Location {
        corner: b.corner.name.clone(),
        temperature,
        probe_temp: dc_probe_temperature(&plans[0], indices[0])?,
        overrides,
        files: fp.input_hashes().to_vec(),
        sv_sha256,
        libraries: libraries.len(),
    };
    let peer = if let Some(settings) = &b.session {
        let session = settings.for_decks(&mut decks)?;
        // The nominal probes and the compiled harness must use the same
        // packed port bounds, including the direction of the LSB-first map.
        session.prepare_vector_labels(flags, &[])?;
        session.bind(&decks, flags, false, 0)?;
        let runner = session.prepare_sv(flags, &[])?;
        Some((session, runner))
    } else {
        None
    };
    inputs.extend(libraries);
    Ok((
        Job {
            test: t,
            bench: b,
            plans,
            indices,
            grids,
            noise_grid,
            sweep,
            params: Default::default(),
            inputs,
            peer,
        },
        location,
    ))
}

struct Replay<'a> {
    name: &'a str,
    point: usize,
    run: u64,
    result: &'a mut Option<Trial>,
    grids: &'a Grids,
    params: storage::Parameters,
}

fn execute(
    s: &Study,
    path: &Path,
    src: &str,
    dir: &Path,
    resume: bool,
    threads: usize,
    replay: Option<Replay>,
) -> Result<(Vec<Snapshot>, Option<Vec<LedgerReader>>)> {
    let base = path.parent().ok_or("missing study path")?;
    let tests = s
        .tests
        .iter()
        .filter(|t| replay.as_ref().is_none_or(|r| r.name == t.name))
        .collect::<Vec<_>>();
    let benches = tests
        .iter()
        .map(|t| load(s, t, base))
        .collect::<Result<Vec<_>>>()?;
    let plans = benches
        .iter()
        .flatten()
        .map(|b| {
            b.inputs
                .iter()
                .map(|(_, (cards, rc))| DeckPlan::new(cards, &b.deck_flags, rc.clone()))
                .collect::<Result<Vec<_>>>()
        })
        .collect::<Result<Vec<_>>>()?;
    let mut plans = plans.iter();
    let mut batches = vec![];
    let mut snapshots = vec![];
    let mut sites = None;
    let mut words = 0u64;
    // Finish cross-test validation before the first campaign is opened.
    for (test, benches) in tests.iter().zip(&benches) {
        let mut jobs = vec![];
        let mut snapshot = Snapshot::default();
        for b in benches {
            let p = plans.next().unwrap();
            let axes = p
                .iter()
                .map(|plan| plan.template.scalar_points())
                .collect::<Result<Vec<_>>>()?;
            let count = axes
                .iter()
                .fold(1usize, |n, axis| n.saturating_mul(axis.len()));
            crate::limits::trials(jobs.len().saturating_add(count), s.runs)?;
            // Match cosim --sweep order, with the first island varying fastest.
            for mut point in 0..count {
                let indices = axes
                    .iter()
                    .map(|axis| {
                        let index = axis[point % axis.len()];
                        point /= axis.len();
                        index
                    })
                    .collect();
                let (job, location) = prepare(s, test, b, p, indices, &mut sites)?;
                if jobs.is_empty() {
                    snapshot.grids = job.grids.clone();
                    snapshot.noise_grid = job.noise_grid.clone();
                } else if snapshot.grids != job.grids || snapshot.noise_grid != job.noise_grid {
                    return Err("capture grid differs across points".into());
                }
                let width = test.validate_grids(&snapshot)?;
                words += (width + test.params.len()) as u64
                    * s.runs.next_multiple_of(CHUNK_TRIALS as u64);
                if words > 1 << 26 {
                    return Err("study exceeds 2^26 capture words".into());
                }
                jobs.push(job);
                snapshot.points.push(location);
            }
        }
        snapshots.push(snapshot);
        batches.push(jobs);
    }
    let maps = storage::coordinates(&snapshots)?;
    if let Some(r) = replay {
        let job = batches[0].get_mut(r.point).ok_or("unknown point")?;
        job.grids.clone_from(r.grids);
        job.params = r.params;
        *r.result = Some(job.trial(r.run)?);
        return Ok((snapshots, None));
    }
    // A symlink or environment variable can redirect an include or PWL
    // file while all previously hashed paths remain unchanged. Compare
    // the freshly elaborated dependencies before reusing a complete run.
    if resume && dir.join("study.lock.json").exists() {
        let (previous, old, saved) = storage::read(dir)?;
        if path == previous
            && same_inputs(&old, s)
            && saved
                .iter()
                .map(|t| &t.points)
                .eq(snapshots.iter().map(|t| &t.points))
            // The new plan already passed validation on its own grids. Only
            // rescore if the saved grids also cover every requested mask.
            // A missing breakpoint needs the normal fingerprint/rebuild path.
            && s.tests
                .iter()
                .zip(&saved)
                .all(|(test, snapshot)| test.validate_grids(snapshot).is_ok())
        {
            if let Some(readers) = storage::complete_readers(dir, s, &saved)? {
                validate_spec_inputs(s, &saved)?;
                for t in &s.tests {
                    writeln!(
                        std::io::stderr(),
                        "study {}: solved_chunks=0 spot_checks=0",
                        t.name
                    )?;
                }
                if old != *s {
                    storage::save(dir, path, src, &saved)?;
                }
                return Ok((saved, Some(readers)));
            }
        }
    }
    validate_spec_inputs(s, &snapshots)?;
    // An oversized lock must not cost a solve or leave campaigns behind.
    storage::lock(path, src, &snapshots)?;
    fs::create_dir_all(dir.join("tests")).map_err(crate::outcome::output)?;
    let chained = tests.iter().any(|t| !t.params.is_empty());
    let mut readers = Vec::new();
    for ((test, mut jobs), snapshot) in tests.iter().zip(batches).zip(&snapshots) {
        let path = dir.join("tests").join(&test.name);
        let params = snapshot
            .points
            .iter()
            .map(|point| storage::parameters(s, test, point, &snapshots, &maps, &readers))
            .collect::<Result<Vec<_>>>()?;
        let fp = snapshot.fingerprint(s, test, &params)?;
        for (job, values) in jobs.iter_mut().zip(params) {
            job.params = values;
        }
        let points = snapshot.verify()?;
        let existing = resume && path.join("campaign.json").exists();
        let run = |path: &Path, resume: bool| -> Result<()> {
            let mut campaign = Campaign::open(path, &fp, &points, resume).map_err(|e| {
                // Study can stage a fresh campaign for a changed capture or
                // recipe. Keep the typed error until the replacement decision
                // below. Plain MC resumes still reject stale inputs.
                match e {
                    CampaignError::FingerprintChanged(_) => {
                        Box::new(e) as Box<dyn std::error::Error>
                    }
                    _ => campaign_error(e, resume),
                }
            })?;
            solve(
                &mut campaign,
                &jobs,
                &fp.metric_names,
                s.runs,
                threads,
                true,
            )?;
            campaign.verify_inputs_unchanged()?;
            campaign.close().map_err(crate::outcome::output)
        };
        match run(&path, existing) {
            Err(e)
                if existing
                    && matches!(
                        e.downcast_ref::<CampaignError>(),
                        Some(CampaignError::FingerprintChanged(_))
                    ) =>
            {
                // Capture schema changes require a fresh campaign. Keep the
                // previous one intact until the replacement has been synced.
                for entry in fs::read_dir(&path)? {
                    let entry = entry?;
                    if !entry.file_type()?.is_file()
                        || !matches!(
                            entry.file_name().to_str(),
                            Some("trials.zlg" | "campaign.json" | ".campaign.lock")
                        )
                    {
                        return Err("cannot replace a campaign containing unrelated files".into());
                    }
                }
                let stage = crate::Scratch::in_dir(path.parent().unwrap())?;
                let new = stage.0.join("new");
                run(&new, false)?;
                let old = stage.0.join("old");
                fs::rename(&path, &old)?;
                if let Err(e) = fs::rename(new, &path) {
                    fs::rename(old, &path)?;
                    return Err(e.into());
                }
            }
            result => result?,
        }
        if chained {
            readers.push(LedgerReader::read_only(&path, &fp, &points)?);
        }
    }
    Ok((snapshots, None))
}

fn same_inputs(a: &Study, b: &Study) -> bool {
    a.seed == b.seed
        && a.runs == b.runs
        && a.variation == b.variation
        && a.dut == b.dut
        && a.temps == b.temps
        && a.corners == b.corners
        && a.sets == b.sets
        && a.tests.len() == b.tests.len()
        && a.tests
            .iter()
            .flat_map(|t| t.params.values())
            .all(|binding| binding.calculator(a) == binding.calculator(b))
        && a.tests.iter().zip(&b.tests).all(|(a, b)| {
            a.name == b.name
                && a.netlist == b.netlist
                && a.analysis == b.analysis
                && a.capture == b.capture
                && a.options == b.options
                && a.params == b.params
        })
}

fn revised(mut original: Study, src: &str) -> Result<Study> {
    let mut j = Json::new(src, "study specs");
    if j.rest().starts_with('[') {
        original.specs = limits(&mut j)?;
    } else {
        let mut full = false;
        let mut extra = false;
        let mut specs = None;
        j.object(|k, j| {
            match k {
                "schema" => {
                    full = true;
                    j.string()?;
                }
                "specs" => specs = Some(limits(j)?),
                _ => {
                    extra = true;
                    j.skip_value(16)?
                }
            }
            Ok(())
        })?;
        if full {
            let updated = Study::parse(src)?;
            if !same_inputs(&original, &updated) {
                return Err("study inputs or captures changed, use study run --resume".into());
            }
            return Ok(updated);
        }
        if extra {
            return Err("unknown specs field".into());
        }
        original.specs = specs.ok_or("missing specs")?;
    }
    if !j.rest().is_empty() {
        return Err("trailing data after study specs".into());
    }
    original.validate_specs()?;
    Ok(original)
}

// Grid snapping permits a single fixed coordinate. A design axis needs
// a finite positive span, even for a linearized center plan.
fn check_center_bounds(input: &Path) -> Result<()> {
    use crate::source_text::{read_bounded_regular_string, MAX_CONFIG_BYTES};
    let src = read_bounded_regular_string(input, MAX_CONFIG_BYTES).map_err(|e| {
        if e.kind() == std::io::ErrorKind::FileTooLarge {
            "center plan exceeds 64 MiB".to_owned()
        } else {
            e.to_string()
        }
    })?;
    Json::new(&src, "center plan").object(|key, j| {
        if key != "bounds" {
            return j.skip_value(16);
        }
        j.array(|j| match j.array(|j| j.finite())?.as_slice() {
            [lo, hi] if lo < hi && (hi - lo).is_finite() => Ok(()),
            [_, _] => Err("study center: BOUNDS_VIOLATION".into()),
            _ => Err("each center bound must be [LO, HI]".into()),
        })?;
        Ok(())
    })
}

pub(crate) fn run(args: &[String]) -> Result<ExitCode> {
    if let [cmd, rest @ ..] = args {
        if cmd == "rfic" {
            return rfic::run(rest);
        }
        if cmd == "sram" {
            return sram_cli::run(rest);
        }
        if cmd == "branches" {
            return branches::run(rest);
        }
        if cmd == "trim" {
            return trim_cli::run(rest);
        }
        if cmd == "faults" {
            return faults_cli::run(rest);
        }
        if cmd == "equiv" {
            return equiv_cli::run(rest);
        }
    }
    if args.iter().any(|a| crate::help::is_help(a)) {
        writeln!(
            crate::outcome::stdout(),
            "{HELP}\n\nUse study sim|pss|mc --help for corners and campaigns.\nSee zams study corner --help for WCD and WCC extraction or replay."
        )?;
        return Ok(ExitCode::SUCCESS);
    }
    let [cmd, input, rest @ ..] = args else {
        return Err(HELP.into());
    };
    if cmd == "pmic" {
        return pmic::run(Path::new(input), rest);
    }
    if cmd == "center" {
        if input == "--measure-point" {
            return center_cli::measure_point(rest);
        }
        let flags = crate::parse_flags_with_inputs(
            args[1..].iter().cloned(),
            &["--out", "--adjoint"],
            |_, _| false,
            |_| Ok("plan"),
        )?
        .ok_or(HELP)?;
        let input = flags.get("plan").ok_or(HELP)?;
        crate::outcome::phase(crate::Exit::Input);
        check_center_bounds(Path::new(input)).map_err(|e| format!("{input}: {e}"))?;
        return center_cli::run(Path::new(input), &flags);
    }
    if cmd == "power-fsm" {
        let (input, rest) = match input.as_str() {
            "--" => rest.split_first().ok_or(HELP)?,
            flag if flag.starts_with('-') => return Err(HELP.into()),
            _ => (input, rest),
        };
        return power_fsm::run(Path::new(input), rest, HELP);
    }
    let allowed: &[&str] = match cmd.as_str() {
        "run" => &["--out", "--resume", "--threads"],
        "report" => &["--specs"],
        "replay" => &["--test", "--point", "--run"],
        _ => return Err(HELP.into()),
    };
    let flags = crate::parse_flags(rest.iter().cloned(), allowed)?.ok_or(HELP)?;
    let get = |k| flags.get(k).ok_or_else(|| format!("missing {k}"));
    let dir = Path::new(if cmd == "run" { get("--out")? } else { input });
    crate::outcome::phase(crate::Exit::Input);
    let (path, mut s, snapshots) = if cmd == "run" {
        let (path, target) = crate::source_text::input_paths(Path::new(input))?;
        let src =
            crate::source_text::read_input_text(&target, crate::source_text::MAX_CONFIG_BYTES)?;
        let study = Study::parse(&src)?;
        validate_plan(&study)?;
        let resume = flags.contains_key("--resume");
        if !resume && dir.join("study.lock.json").exists() {
            return Err("study exists, use --resume".into());
        }
        let threads = crate::analysis::threads(&flags)?;
        let (snapshots, cached) = execute(&study, &path, &src, dir, resume, threads, None)?;
        if let Some(readers) = cached {
            return reduce::report(&study, &snapshots, &readers, dir, &path);
        }
        storage::save(dir, &path, &src, &snapshots)?;
        (path, study, snapshots)
    } else {
        storage::read(dir)?
    };
    if cmd == "report" {
        if path.exists() {
            s = revised(
                s,
                &crate::source_text::read_input_text(&path, crate::source_text::MAX_CONFIG_BYTES)?,
            )?;
        }
        if let Some(specs) = flags.get("--specs") {
            s = revised(
                s,
                &crate::source_text::read_input_text(
                    Path::new(specs),
                    crate::source_text::MAX_CONFIG_BYTES,
                )?,
            )?;
        }
        validate_plan(&s)?;
        validate_spec_inputs(&s, &snapshots)?;
        writeln!(
            std::io::stderr(),
            "study: elaborations=0 solves=0 solved_chunks=0 spot_checks=0"
        )?;
    }
    let readers = storage::readers(dir, &s, &snapshots)?;
    if cmd == "replay" {
        let name = get("--test")?;
        let i = s
            .tests
            .iter()
            .position(|t| t.name == *name)
            .ok_or("unknown test")?;
        let point = crate::integer(get("--point")?)?;
        let run = crate::integer(get("--run")?)?;
        if run >= s.runs || point >= snapshots[i].points.len() {
            return Err("invalid replay coordinates".into());
        }
        let trial = stored(&readers[i], point, run)?;
        let mut result = None;
        execute(
            &s,
            &path,
            "",
            dir,
            false,
            1,
            Some(Replay {
                name,
                point,
                run,
                result: &mut result,
                grids: &snapshots[i].grids,
                params: storage::parameters(
                    &s,
                    &s.tests[i],
                    &snapshots[i].points[point],
                    &snapshots,
                    &storage::coordinates(&snapshots)?,
                    &readers,
                )?,
            }),
        )?;
        if result.as_ref() != Some(trial) {
            writeln!(
                std::io::stderr(),
                "study replay: trial mismatch for {name} point {point} run {run}"
            )?;
            return Ok(crate::outcome::Exit::Fail.code());
        }
        writeln!(
            crate::outcome::stdout(),
            "replay matched status={:?} words={}",
            trial.status,
            trial.metric_bits.len()
        )?;
        return Ok(ExitCode::SUCCESS);
    }
    reduce::report(&s, &snapshots, &readers, dir, &path)
}
fn stored(reader: &LedgerReader, p: usize, r: u64) -> Result<&Trial> {
    let n = CHUNK_TRIALS as u64;
    reader
        .chunk(p as u32, (r / n) as u32)
        .and_then(|chunk| chunk.get((r % n) as usize))
        .ok_or_else(|| "missing requested trial".into())
}

pub(in crate::analysis) fn settling(deck: &crate::deck::LoadedDeck, flags: &Flags) -> Result<f64> {
    use crate::probe_core::voltage_difference;
    let scalar =
        |k: &str, default: f64| flags.get(k).map_or(Ok(default), |v| crate::expr::scalar(v));
    let cap = Capture {
        initial: scalar("--initial", 0.)?,
        target: scalar("--target", 1.)?,
        start: scalar("--start", 0.)?,
        bits: flags.get("--bits").map_or(Ok(8), |v| crate::integer(v))?,
        ..Capture::default()
    };
    let stop = deck.tran.ok_or("missing .tran")?.1;
    if !valid_settling(&cap) || !(0. ..stop).contains(&cap.start) {
        return Err("invalid settling window, target or bits".into());
    }
    let c = deck.circuit()?;
    let pair = deck.resolve_pair(flags.get("--probe").ok_or("settling requires --probe")?, &c)?;
    let r = deck.resistances(&c)?;
    let (config, _) =
        crate::solver_options::Surface::Study.measurement_config(deck, &c, flags, stop)?;
    let mut sim = crate::sim::start_transient(deck, c, config, &r)?;
    let jumps = crate::sim::prepare_transient(&mut sim, deck, &r)?;
    r.advance(&mut sim, cap.start)?;
    let mut settling = calc::Settling::new(&cap, voltage_difference(&sim.x, pair));
    crate::sim::advance(&mut sim, deck, stop, &jumps, &r, &mut [], |sim, _, _, _| {
        settling.sample(sim.time, voltage_difference(&sim.x, pair));
        Ok(())
    })?;
    Ok(settling.finish())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn spectrum_folds_harmonics_without_integer_differencing() -> Result<()> {
        let x = (0..256)
            .map(|k| {
                let p = f64::from(k) * std::f64::consts::TAU / 256.;
                4. + 0.25 * (61. * p).sin() + 0.00025 * (73. * p).cos()
            })
            .collect::<Vec<_>>();
        let mut c = Calc {
            bin: 61,
            harmonics: 5,
            ..Default::default()
        };
        let capture = Capture {
            kind: "samples".into(),
            ..Default::default()
        };
        for window in ["rect", "hann", "bh4"] {
            c.window = window.into();
            for (op, db) in [
                ("sndr", 60.),
                ("sfdr", 60.),
                ("thd", -60.),
                ("enob", (60. - 1.76) / 6.02),
            ] {
                c.op = op.into();
                assert!((c.evaluate(&capture, &[], &x)? - db).abs() <= 1e-6);
            }
        }
        c.bin = 3;
        assert!(c.validate(&capture, &x).is_err());
        c.bin = 60;
        assert!(c.validate(&capture, &x).is_err());
        Ok(())
    }
    #[test]
    fn adc_dnl_uses_only_widths_between_transitions() -> Result<()> {
        let cap = Capture {
            kind: "levels".into(),
            ..Default::default()
        };
        let mut c = Calc {
            op: "dnl".into(),
            mode: "adc".into(),
            lsb: 1.,
            bits: 3,
            ..Default::default()
        };
        for (lo, hi, offset) in [(-2, 10, 0.), (0, 7, 0.5)] {
            let grid = (lo * 64..=hi * 64)
                .map(|i| f64::from(i) / 64.)
                .collect::<Vec<_>>();
            let codes = grid
                .iter()
                .map(|v| (v + offset).floor().clamp(0., 7.))
                .collect::<Vec<_>>();
            for fit in ["endpoint", "best-fit"] {
                c.fit = fit.into();
                for index in [None, Some(1), Some(6)] {
                    c.index = index;
                    c.validate(&cap, &grid)?;
                    let error = c.evaluate(&cap, &grid, &codes)?;
                    assert!(error.abs() <= 1e-9, "{fit} {lo}..{hi} {index:?}: {error}");
                }
                for index in [0, 7] {
                    c.index = Some(index);
                    assert!(c.validate(&cap, &grid).is_err());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn adc_missing_code_and_compensated_ladder() -> Result<()> {
        let cap = Capture {
            kind: "levels".into(),
            ..Default::default()
        };
        let mut c = Calc {
            op: "dnl".into(),
            mode: "adc".into(),
            lsb: 1.,
            bits: 2,
            fit: "endpoint".into(),
            index: Some(2),
            ..Default::default()
        };
        let grid = (0..=256).map(|i| f64::from(i) / 64.).collect::<Vec<_>>();
        let x = grid
            .iter()
            .map(|&v| {
                if v < 1. {
                    0.
                } else if v < 2. {
                    1.
                } else {
                    3.
                }
            })
            .collect::<Vec<_>>();
        c.validate(&cap, &grid)?;
        assert_eq!(c.evaluate(&cap, &grid, &x)?, -1.);
        assert!(c.validate(&cap, &[0., 0.02]).is_err());
        c.mode = "dac".into();
        c.fit = "best-fit".into();
        c.index = None;
        c.bits = 10;
        let x = (0..1024)
            .map(|i| 1e6 + f64::from(i) / 1024.)
            .collect::<Vec<_>>();
        for op in ["inl", "dnl"] {
            c.op = op.into();
            assert!(c.evaluate(&cap, &[], &x)?.abs() <= 1e-9);
        }
        Ok(())
    }

    #[test]
    fn settling_reentry_and_null_rejection() -> Result<()> {
        let c = Capture {
            bits: 1,
            start: 1.,
            target: 1.,
            ..Default::default()
        };
        let mut samples = vec![(1., 0.), (2., 1.), (4., 1.5), (6., 1.), (11., 1.)];
        let settle = |samples: &[(f64, f64)]| {
            let mut s = calc::Settling::new(&c, samples[0].1);
            for &(t, v) in &samples[1..] {
                s.sample(t, v)
            }
            s.finish()
        };
        assert_eq!(settle(&samples), 4.);
        samples.extend([(12., 0.), (13., 1.)]);
        assert!(settle(&samples).is_nan());
        for op in ["psrr", "cmrr"] {
            let calc = Calc {
                op: op.into(),
                ..Default::default()
            };
            assert_eq!(calc.evaluate(&c, &[], &[0., 0.001])?, 60.);
            assert!(calc.evaluate(&c, &[], &[-0., 0.])?.is_nan());
        }
        Ok(())
    }

    #[test]
    fn psd_scalar_calculators_use_each_bins_declared_density() -> Result<()> {
        for (unit, carrier, samples) in [
            ("V²/Hz", None, [1., 9.]),
            ("V/sqrt(Hz)", None, [1., 3.]),
            ("dBc/Hz", Some(10.), [-10., 10. * 0.9_f64.log10()]),
        ] {
            let capture = Capture {
                kind: "psd".into(),
                unit: unit.into(),
                ..Default::default()
            };
            for (op, expected) in [
                ("min", samples[0]),
                ("max", samples[1]),
                ("mean", (samples[0] + samples[1]) / 2.),
                ("last", samples[1]),
                ("value", samples[0]),
            ] {
                let calc = Calc {
                    op: op.into(),
                    index: (op == "value").then_some(0),
                    carrier,
                    ..Default::default()
                };
                calc.validate(&capture, &[1., 2.])?;
                let result = calc.evaluate(&capture, &[1., 2.], &[1., 9.])?;
                assert!((result - expected).abs() < 1e-12, "{unit} {op}: {result}");
            }
        }
        Ok(())
    }

    #[test]
    fn log_mask_requires_solved_breakpoints_and_units() -> Result<()> {
        let c = Capture {
            kind: "psd".into(),
            unit: "V^2/Hz".into(),
            ..Default::default()
        };
        let mut calc = Calc {
            op: "mask".into(),
            unit: c.unit.clone(),
            mask: vec![[1., -60.], [100., -40.]],
            ..Default::default()
        };
        let g = [1., 10., 100.];
        calc.validate(&c, &g)?;
        assert!((calc.evaluate(&c, &g, &[1e-7, 1e-5, 1e-6])?).abs() < 1e-10);
        calc.mask.insert(1, [2., -50.]);
        assert!(calc.validate(&c, &g).is_err());
        calc.mask.remove(1);
        calc.unit = "dBc/Hz".into();
        assert!(calc.validate(&c, &g).is_err());
        Ok(())
    }
}
