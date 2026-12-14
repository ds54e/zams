pub(super) mod cosim;
mod scalar;
use super::*;
use scalar::ScalarRequest;

use std::{fs::File, io::BufWriter, path::PathBuf};

pub(super) struct Spool {
    directory: crate::Scratch,
    workers: usize,
}

struct Writer<'a> {
    table: &'a Table,
    trial_prefix: Option<String>,
    rows: BufWriter<File>,
    diagnostics: BufWriter<File>,
    first: bool,
}

impl Writer<'_> {
    fn row(&mut self, fields: &str) -> std::result::Result<(), String> {
        let (open, close) = self.table.delimiters(self.first);
        let prefix = self.trial_prefix.take();
        let prefix = prefix.as_ref().unwrap_or(&self.table.prefix);
        writeln!(self.rows, "{open}{prefix}{fields}{close}").map_err(|e| e.to_string())?;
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
        let string = |s: &str| {
            if self.table.json {
                crate::quoted(s)
            } else {
                s.into()
            }
        };
        let number = |v: Option<f64>| v.map_or_else(|| missing.into(), |v| v.to_string());
        let mut fields = vec![run.to_string()];
        if let Some(v) = draw {
            fields.push(number(v.is_finite().then_some(v)));
        }
        fields.push(string(status));
        fields.extend(values.into_iter().map(number));
        if status == "failed" {
            fields.resize(self.table.columns.len(), missing.into());
        } else if let Some(pair) = hashes {
            fields.extend(pair.map(|h| string(&format!("{h:016x}"))));
        }
        self.row(&fields.join(","))
    }
}

impl Spool {
    pub(super) fn new(workers: usize) -> Result<Self> {
        Ok(Self {
            directory: crate::Scratch::new()?,
            workers,
        })
    }

    // Stage ordered worker ranges on disk so even a late schema failure
    // leaves stdout empty. Each worker buffers only the current scalar row.
    fn batches(
        &self,
        point: usize,
        runs: u64,
        table: &Table,
        solve: impl Fn(std::ops::Range<u64>, &mut Writer<'_>) -> std::result::Result<(), String> + Sync,
    ) -> Result<Vec<PathBuf>> {
        trial_batches(runs, self.workers, |trials| {
            let path = self.directory.0.join(format!("{point}-{}", trials.start));
            let file = |p| {
                File::create(p)
                    .map(BufWriter::new)
                    .map_err(|e| e.to_string())
            };
            let mut writer = Writer {
                table,
                trial_prefix: None,
                first: true,
                rows: file(path.clone())?,
                diagnostics: file(path.with_extension("err"))?,
            };
            solve(trials, &mut writer)?;
            writer
                .rows
                .flush()
                .and_then(|()| writer.diagnostics.flush())
                .map_err(|e| e.to_string())?;
            Ok(path)
        })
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
        self.source
            .as_ref()
            .map(|(_, mean, sigma)| sigma.mul_add(normal_at(self.seed, run), *mean))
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
        if swept.is_some_and(|axis| name.eq_ignore_ascii_case(deck.name(axis))) {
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
        let request = ScalarRequest::new(analysis, &deck, flags)?;
        columns.push("status".into());
        let labels = request.labels(&deck);
        columns.extend_from_slice(&labels);
        let mut seen = std::collections::BTreeSet::new();
        for name in axes.iter().chain(&columns) {
            if !seen.insert(name.to_ascii_lowercase()) {
                return Err(format!("duplicate MC output column {name:?}").into());
            }
        }
        table.columns(columns)?;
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
        return spool.batches(point, runs, table, |trials, batch| {
            let cache = crate::deck::ModelCache::default();
            for i in trials {
                let draw = sampled(i);
                let mut build = || -> Result<_> {
                    let mut die = plan.point_for_run(point, i, &cache).inspect_err(|_| {
                        if !axes.is_empty() {
                            batch.trial_prefix = plan
                                .template
                                .trial_coordinates(point, i)
                                .ok()
                                .map(|coords| table.coordinate_prefix(&axes, &coords));
                        }
                    })?;
                    batch.trial_prefix = Some(table.coordinate_prefix(&axes, &die.coordinates));
                    if let Some((name, value)) = draw {
                        set_sample(&mut die, name, value)?;
                    }
                    if analysis == "dc" {
                        die.set_dc_start()?;
                    }
                    let c = die.circuit()?;
                    Ok((die, c))
                };
                let result = match build() {
                    Ok((die, c)) => {
                        if request.labels(&die) != labels {
                            return Err(format!("MC run {i} changed the measurement columns"));
                        }
                        let (nodes, measures) = request
                            .bind(&die, &c)
                            .map_err(|e| format!("MC run {i}: {e}"))?;
                        request.solve(&die, c, nodes, measures)
                    }
                    Err(e) => Err(e),
                };
                batch.scalar_row(i, draw.map(|(_, v)| v), result, None)?;
            }
            Ok(())
        });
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
    columns.push(probe.to_string());
    table.columns(columns)?;

    spool.batches(point, runs, table, |trials, batch| {
        // Linear DC solves can reuse the worker's assembly buffers. Keep the
        // original copy-on-write switch settings for the start of each trial.
        let linear_worker = fixed
            .as_ref()
            .and_then(|(c, _, _)| {
                let traits = c.traits();
                (!(traits.nl_static || traits.nl_charge || traits.osdi || traits.smooth_src))
                    .then(|| c.worker_clone())
            })
            .transpose()
            .map_err(|e| e.to_string())?;
        let cache = crate::deck::ModelCache::default();
        for i in trials {
            let sampled = sampled(i);
            let sampled_checks;
            let (mut trial, node, checks) = match &fixed {
                Some((template, node, checks)) => {
                    let c = match &linear_worker {
                        Some(worker) => worker.clone(),
                        None => template.worker_clone().map_err(|e| e.to_string())?,
                    };
                    (c, *node, checks)
                }
                None => {
                    let mut build = || -> Result<_> {
                        let mut die = plan.point_for_run(point, i, &cache)?;
                        batch.trial_prefix = Some(table.coordinate_prefix(&axes, &die.coordinates));
                        if let Some((name, _)) = sampled {
                            die.set_dc_source(name, 0.)?;
                        }
                        let c = circuit(&die)?;
                        let node = die.resolve(&probe, &c)?;
                        let checks = die.resistances(&c)?;
                        Ok((c, node, checks))
                    };
                    let (c, node, checks) = build().map_err(|e| format!("MC run {i}: {e}"))?;
                    sampled_checks = checks;
                    (c, node, &sampled_checks)
                }
            };
            let x = checks
                .operating_point(&mut trial, 0., None, sampled)
                .map_err(|e| format!("MC run {i}: {e}"))?;
            let result = voltage(&x, node);
            if !result.is_finite() {
                return Err(format!("non-finite analysis result at MC run {i}"));
            }
            if let Some((_, value)) = sampled {
                batch.row(&format!("{i},{value},{result}"))?;
            } else {
                batch.row(&format!("{i},{result}"))?;
            }
        }
        Ok(())
    })
}

pub(super) fn trial_batches<T: Send>(
    runs: u64,
    budget: usize,
    solve: impl Fn(std::ops::Range<u64>) -> std::result::Result<T, String> + Sync,
) -> Result<Vec<T>> {
    let workers = runs.min(budget as u64);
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
                let spool = Spool::new(threads)?;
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
