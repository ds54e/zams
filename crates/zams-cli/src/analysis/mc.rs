pub(super) mod cosim;
mod scalar;
mod summary;
use super::*;
use scalar::ScalarRequest;

use std::{fs::File, io::BufWriter, path::PathBuf};

pub(super) struct Spool {
    directory: crate::Scratch,
    workers: usize,
    summary: bool,
}

#[derive(Default)]
struct Batches {
    paths: Vec<PathBuf>,
    bound: bool,
    binding_error: bool,
}

enum Report {
    Rows(BufWriter<File>),
    Summary(summary::Samples),
}

struct Writer<'a> {
    table: &'a Table,
    counters: Option<PhaseCounters>,
    trial_prefix: Option<String>,
    report: Report,
    diagnostics: BufWriter<File>,
    first: bool,
    bound: bool,
    binding_error: bool,
}

impl Writer<'_> {
    fn row(
        &mut self,
        draw: Option<f64>,
        values: &[Option<f64>],
        fields: impl std::fmt::Display,
    ) -> std::result::Result<(), String> {
        let rows = match &mut self.report {
            Report::Rows(rows) => rows,
            Report::Summary(samples) => {
                samples.record(draw, values);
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
        hashes: Option<[u64; 2]>,
    ) -> std::result::Result<(), String> {
        let missing = self.table.missing();
        let result = result.and_then(|values| {
            if values.iter().flatten().all(|v| v.is_finite()) {
                Ok(values)
            } else {
                Err("non-finite scalar result".into())
            }
        });
        let (status, values) = match result {
            Ok(values) if values.contains(&None) => ("unresolved", values),
            Ok(values) => ("ok", values),
            Err(e) => {
                writeln!(self.diagnostics, "MC run {run}: {e}").map_err(|e| e.to_string())?;
                ("failed", Vec::new())
            }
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
            write!(out, ",{quote}{status}{quote}")?;
            if status == "failed" {
                let written = 2 + usize::from(draw.is_some());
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
                if let Some(pair) = hashes {
                    for hash in pair {
                        write!(out, ",{quote}{hash:016x}{quote}")?;
                    }
                }
            }
            Ok(())
        });
        self.row(draw, &values, fields)
    }
}

impl Spool {
    pub(super) fn new(workers: usize, flags: &Flags) -> Result<Self> {
        Ok(Self {
            summary: hb::summary::requested(flags)?,
            directory: crate::Scratch::new()?,
            workers,
        })
    }

    // Stage ordered worker ranges on disk so even a late schema failure
    // leaves stdout empty. Only an explicit summary retains samples for
    // exact quantiles. Never round a partial sum at a worker boundary.
    fn batches(
        &self,
        point: usize,
        runs: u64,
        table: &mut Table,
        metrics: &[String],
        solve: impl Fn(std::ops::Range<u64>, &mut Writer<'_>) -> std::result::Result<(), String> + Sync,
    ) -> Result<Batches> {
        let mut samples: Option<summary::Samples> = None;
        let batches = trial_batches(runs, self.workers, |trials| {
            let path = self.directory.0.join(format!("{point}-{}", trials.start));
            let file = |p| {
                File::create(p)
                    .map(BufWriter::new)
                    .map_err(|e| e.to_string())
            };
            let mut writer = Writer {
                table,
                counters: table.counters.as_ref().map(|_| PhaseCounters::default()),
                trial_prefix: None,
                first: true,
                report: if self.summary {
                    Report::Summary(summary::Samples::new(metrics.len()))
                } else {
                    Report::Rows(file(path.clone())?)
                },
                bound: false,
                binding_error: false,
                diagnostics: file(path.with_extension("err"))?,
            };
            solve(trials, &mut writer)?;
            let samples = match writer.report {
                Report::Rows(mut rows) => {
                    rows.flush().map_err(|e| e.to_string())?;
                    None
                }
                Report::Summary(samples) => Some(samples),
            };
            writer.diagnostics.flush().map_err(|e| e.to_string())?;
            Ok((
                path,
                writer.counters,
                samples,
                writer.bound,
                writer.binding_error,
            ))
        })?;
        let mut result = Batches::default();
        for (path, counters, batch, bound, binding_error) in batches {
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
            samples.write(table, metrics, runs)?;
        }
        Ok(result)
    }
}

struct Distribution {
    source: Option<(String, f64, f64)>,
    seed: u64,
}

impl Distribution {
    fn new(flags: &Flags, optional: bool) -> Result<Self> {
        let source = if optional
            && !["--source", "--mean", "--sigma"]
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
    plan.nominal_point(point, cache).or_else(|nominal_error| {
        (0..count(flags, "--runs")?)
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

pub(super) fn run(
    plan: &DeckPlan,
    point: usize,
    mut deck: LoadedDeck,
    flags: &Flags,
    table: &mut Table,
    spool: &Spool,
) -> Result<Vec<PathBuf>> {
    let analysis = flags.get("--analysis").map(String::as_str);
    let distribution = Distribution::new(flags, plan.resample_params || analysis.is_some())?;
    let source = distribution
        .source
        .as_ref()
        .map(|(s, _, _)| deck.element_name(s).map(str::to_owned))
        .transpose()?;
    // A device row is already bound before the trial, even for probe-only
    // MC. Compare resolved source identities, not synthesized column names.
    if let Some(name) = &source {
        let swept = plan
            .template
            .spectre_at(point)?
            .and_then(|t| t.rows.as_ref())
            .and_then(|rows| rows.dc_source.as_deref());
        if swept
            .map(|axis| deck.element_name(axis))
            .transpose()?
            .is_some_and(|axis| name.eq_ignore_ascii_case(axis))
        {
            return Err(format!("MC --source {name} is also the .dc sweep axis").into());
        }
    }
    let axes = plan.template.axes();
    let runs = count(flags, "--runs")?;
    let mut columns = vec!["run".into()];
    if source.is_some() {
        columns.push("source_value".into());
    }
    let sampled = |i| source.as_deref().zip(distribution.draw(i));
    if let Some(analysis) = analysis {
        let mut request = ScalarRequest::new(analysis, &deck, flags)?;
        if analysis == "dc" {
            request.dc_row = plan.template.dc_row(point)?;
        }
        columns.push("status".into());
        let labels = request.labels(&deck);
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
            die.set_dc_source(name, value)
        };
        if let Some(name) = &source {
            set_sample(&mut deck, name, 0.)?;
        }
        let unswept = |d: &LoadedDeck| {
            analysis == "dc"
                && request.dc_row.is_none()
                && d.dc.is_none()
                && d.dc_list.is_none()
                && d.dc2.is_none()
        };
        // When only the independent DC source varies, keep its zero-valued
        // card and pass the replacement directly to the operating point.
        let fixed = !plan.resample_params
            && (source.is_none()
                || (unswept(&deck) && deck.typed.is_empty() && deck.libraries.is_empty()))
            && (analysis != "dc" || deck.set_dc_start().is_ok());
        let batches = spool.batches(point, runs, table, &labels, |trials, batch| {
            // Forking a circuit reads its mutable workspace. Keep even the
            // recipe template private to this range, including lazy setup.
            let template = crate::deck::TrialCircuit::new(&deck);
            let cache = crate::deck::ModelCache::default();
            // Other source-only analyses need a real card edit. Keep the
            // mutable deck local to this range and overwrite the bias in full.
            let mut reusable = None;
            for i in trials {
                let draw = sampled(i);
                let mut build = || -> Result<_> {
                    if fixed {
                        let bias = draw.map(|(name, value)| deck.source_bias(name, value));
                        return Ok((None, template.build(&deck, false)?.0, bias));
                    }
                    let mut die = match reusable.take() {
                        Some(die) => die,
                        None => plan.point_for_run(point, i, &cache).inspect_err(|_| {
                            if !axes.is_empty() {
                                batch.trial_prefix = plan
                                    .template
                                    .trial_coordinates(point, i, plan.variation)
                                    .ok()
                                    .map(|coords| batch.table.coordinate_prefix(&axes, &coords));
                            }
                        })?,
                    };
                    batch.trial_prefix =
                        Some(batch.table.coordinate_prefix(&axes, &die.coordinates));
                    if let Some((name, value)) = draw {
                        set_sample(&mut die, name, value)?;
                    }
                    if analysis == "dc" {
                        die.set_dc_start()?;
                    }
                    let (c, bias) = template.build(&die, unswept(&die))?;
                    Ok((Some(die), c, bias))
                };
                let result = match build() {
                    Ok((sample, c, bias)) => {
                        let die = sample.as_ref().unwrap_or(&deck);
                        if !fixed && request.labels(die) != labels {
                            return Err(format!("MC run {i} changed the measurement columns"));
                        }
                        // Sampled branches can remove a measurement node or
                        // probe without changing the requested columns.
                        let result = match request.bind(die, &c) {
                            Ok(bound) => {
                                batch.bound = true;
                                request.solve(die, c, bound, i, bias, &mut batch.counters)
                            }
                            Err(e) if plan.resample_params => {
                                batch.binding_error = true;
                                Err(e)
                            }
                            Err(e) => return Err(format!("MC run {i}: {e}")),
                        };
                        if !plan.resample_params {
                            reusable = sample;
                        }
                        result
                    }
                    Err(e) => Err(e),
                };
                batch.scalar_row(i, draw.map(|(_, v)| v), result, None)?;
            }
            Ok(())
        })?;
        // A typo that binds neither on the schema deck nor on any sampled
        // topology is a request error. Keep stdout empty in that case.
        if batches.binding_error && !batches.bound {
            if let Ok(c) = deck.circuit() {
                request.bind(&deck, &c)?;
            }
        }
        return Ok(batches.paths);
    }
    let probe = Probe::parse(required(flags, "--probe")?)?;
    let fixed = if plan.resample_params {
        None
    } else {
        deck.set_dc_source(source.as_ref().expect("source-only MC"), 0.)?;
        let template = circuit(&deck)?;
        let node = deck.resolve(&probe, &template)?;
        let resistances = deck.resistances(&template)?;
        Some((template, node, resistances))
    };
    let labels = [probe.to_string()];
    columns.extend_from_slice(&labels);
    mc_columns(table, columns)?;

    let batches = spool.batches(point, runs, table, &labels, |trials, batch| {
        let template = crate::deck::TrialCircuit::new(&deck);
        // Only the initial fork reads the shared circuit workspace. Linear
        // trials can reuse private assembly buffers with the original switches.
        let worker = fixed
            .as_ref()
            .map(|(c, node, checks)| {
                let traits = c.traits();
                let linear =
                    !(traits.nl_static || traits.nl_charge || traits.osdi || traits.smooth_src);
                c.worker_clone().map(|c| (c, linear, *node, checks))
            })
            .transpose()
            .map_err(|e| e.to_string())?;
        let cache = crate::deck::ModelCache::default();
        for i in trials {
            let sampled = sampled(i);
            let sampled_checks;
            let applied =
                |die: &LoadedDeck| sampled.map(|(name, value)| die.source_bias(name, value));
            let (mut trial, node, checks, bias) = match &worker {
                Some((local, linear, node, checks)) => {
                    let c = if *linear {
                        local.clone()
                    } else {
                        local.worker_clone().map_err(|e| e.to_string())?
                    };
                    (c, *node, *checks, applied(&deck))
                }
                None => {
                    let mut build = || -> Result<_> {
                        let mut die = plan.point_for_run(point, i, &cache)?;
                        batch.trial_prefix =
                            Some(batch.table.coordinate_prefix(&axes, &die.coordinates));
                        if let Some((name, _)) = sampled {
                            die.set_dc_source(name, 0.)?;
                        }
                        let (c, bias) = template.build(&die, sampled.is_none())?;
                        let node = die.resolve(&probe, &c)?;
                        let checks = die.resistances(&c)?;
                        Ok((c, node, checks, applied(&die), bias))
                    };
                    let (c, node, checks, bias, replacement) =
                        build().map_err(|e| format!("MC run {i}: {e}"))?;
                    sampled_checks = checks;
                    (c, node, &sampled_checks, bias.or(replacement))
                }
            };
            let x = counted_dc(&mut trial, &mut batch.counters, |c| {
                checks.operating_point(c, 0., None, bias)
            })
            .map_err(|e| format!("MC run {i}: {e}"))?;
            let result = voltage(&x, node);
            if !result.is_finite() {
                return Err(format!("non-finite analysis result at MC run {i}"));
            }
            if let Some((_, value)) = sampled {
                batch.row(
                    Some(value),
                    &[Some(result)],
                    format_args!("{i},{value},{result}"),
                )?;
            } else {
                batch.row(None, &[Some(result)], format_args!("{i},{result}"))?;
            }
        }
        Ok(())
    })?;
    Ok(batches.paths)
}

// Worker ranges and joins both follow absolute index order. No callback
// depends on a worker ID, the number of workers or completion order.
pub(super) fn trial_batches<T: Send>(
    runs: u64,
    budget: usize,
    solve: impl Fn(std::ops::Range<u64>) -> std::result::Result<T, String> + Sync,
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
            handles.push(std::thread::Builder::new().spawn_scoped(scope, move || work(worker))?);
        }
        let mut batches = vec![work(0)?];
        for handle in handles {
            batches.push(handle.join().map_err(|_| "MC worker panicked")??);
        }
        Ok(batches)
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::deck::load_deck;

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
    fn correlation_65536_trials() -> Result<()> {
        use crate::front::DrawKey;
        use crate::spectre::statistics::{Trial, Variation};

        const N: u64 = 65_536;
        for rho in [-0.8, 0.0, 0.8] {
            let sample = |reversed, workers| -> Result<Vec<[u64; 4]>> {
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
                let batches = trial_batches(N, workers, |runs| {
                    runs.map(|run| {
                        let trial = Trial::new(stats, Variation::All);
                        let seed = DrawKey::new(42, run);
                        let mut bits = [0; 4];
                        for i in order {
                            let (name, path, law, nominal) = coordinates[i];
                            bits[i] = trial
                                .draw(name, path, law, nominal, seed, &mut |s| Ok(s.parse()?))
                                .map_err(|e| e.to_string())?
                                .to_bits();
                        }
                        Ok(bits)
                    })
                    .collect::<std::result::Result<Vec<_>, _>>()
                })?;
                Ok(batches.into_iter().flatten().collect())
            };
            let reference = sample(false, 1)?;
            assert_eq!(reference.len(), N as usize);
            for (reversed, workers) in [(false, 20), (true, 1), (true, 20)] {
                let replay = sample(reversed, workers)?;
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
