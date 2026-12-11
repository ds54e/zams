use super::*;

pub(super) fn run(
    plan: &DeckPlan,
    point: usize,
    mut deck: LoadedDeck,
    probe: &Probe,
    flags: &Flags,
    table: &mut Table,
    budget: usize,
) -> Result<()> {
    let source = if plan.resample_params
        && !["--source", "--mean", "--sigma"]
            .iter()
            .any(|k| flags.contains_key(*k))
    {
        None
    } else {
        let name = deck.name(required(flags, "--source")?).to_owned();
        let mean = scalar(flags, "--mean")?;
        let sigma = scalar(flags, "--sigma")?;
        if sigma < 0. {
            return Err("--sigma must be nonnegative".into());
        }
        Some((name, mean, sigma))
    };
    let runs = count(flags, "--runs")?;
    let seed = flags
        .get("--seed")
        .map(|s| s.parse::<u64>())
        .transpose()
        .map_err(|_| "--seed requires an unsigned 64-bit integer")?
        .unwrap_or(0);
    let fixed = if plan.resample_params {
        None
    } else {
        deck.set_dc_source(&source.as_ref().expect("source-only MC").0, 0.)?;
        let template = circuit(&deck)?;
        let node = deck.resolve(probe, &template)?;
        let resistances = deck.resistances(&template)?;
        Some((template, node, resistances))
    };
    let mut columns = vec!["run".into()];
    if source.is_some() {
        columns.push("source_value".into());
    }
    columns.push(probe.to_string());
    table.columns(columns)?;

    let batches = trial_batches(runs, budget, |trials| {
        let mut batch = Table {
            json: table.json,
            prefix: table.prefix.clone(),
            ..Default::default()
        };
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
            let sampled = source.as_ref().map(|(name, mean, sigma)| {
                (name.as_str(), sigma.mul_add(normal_at(seed, i), *mean))
            });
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
                    let build = || -> Result<_> {
                        let mut die = plan.point_for_run(point, i, &cache)?;
                        if let Some((name, _)) = sampled {
                            die.set_dc_source(name, 0.)?;
                        }
                        let c = circuit(&die)?;
                        let node = die.resolve(probe, &c)?;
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
                batch.row(&format!("{i},{value},{result}"));
            } else {
                batch.row(&format!("{i},{result}"));
            }
        }
        Ok(batch.rows)
    })?;
    for batch in batches {
        if table.json && !table.rows.is_empty() {
            table.rows.push(',');
        }
        table.rows.push_str(&batch);
    }
    Ok(())
}

fn trial_batches<T: Send>(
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
                    ("q", Some("a"), device, 1.),
                    ("q", Some("b"), device, 1.),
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
                let (cards, rc) = crate::deck::load_inputs(&path, &flags)?;
                let plan = DeckPlan::new(&cards, &flags, rc)?;
                run(
                    &plan,
                    0,
                    plan.point(0, &Default::default())?,
                    &probe,
                    &flags,
                    &mut table,
                    threads,
                )?;
                assert_eq!(table.rows.lines().count(), expected.len());
                for (line, reference) in table.rows.lines().zip(&expected) {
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
