//! Join independent campaign ledgers in coordinate/run order. Only calculated
//! scalars enter the statistics. Unresolved samples stay in every denominator.
use super::*;

fn number(v: f64) -> String {
    if v.is_finite() {
        v.to_string()
    } else {
        "null".into()
    }
}

#[derive(Default, Clone)]
struct Stats {
    trials: u64,
    passed: u64,
    unresolved: u64,
    mean: f64,
    m2: f64,
    margin: Option<f64>,
}
impl Stats {
    fn sample(&mut self, x: f64) -> bool {
        self.trials += 1;
        if !x.is_finite() {
            self.unresolved += 1;
            return false;
        }
        let delta = x - self.mean;
        self.mean += delta / (self.trials - self.unresolved) as f64;
        self.m2 += delta * (x - self.mean);
        true
    }
    fn add(&mut self, l: &Limit, x: f64) -> bool {
        if !self.sample(x) {
            return false;
        }
        let margin = l
            .min
            .map_or(f64::INFINITY, |lo| x - lo)
            .min(l.max.map_or(f64::INFINITY, |hi| hi - x));
        self.margin = Some(self.margin.map_or(margin, |m| m.min(margin)));
        self.passed += u64::from(margin >= 0.);
        margin >= 0.
    }
    fn worst_margin(&self) -> f64 {
        if self.unresolved > 0 {
            f64::NEG_INFINITY
        } else {
            self.margin.unwrap_or(f64::NEG_INFINITY)
        }
    }
    fn summary(&self) -> String {
        let n = self.trials - self.unresolved;
        let mean = if n == 0 {
            "null".into()
        } else {
            number(self.mean)
        };
        let sigma = number((self.m2 / n as f64).sqrt());
        format!(r#""count":{n},"mean":{mean},"sigma":{sigma}"#)
    }
    fn json(&self, l: &Limit) -> String {
        let n = self.trials - self.unresolved;
        let sigma = (self.m2 / n as f64).sqrt();
        let stddev = sigma * (n as f64 / (n as f64 - 1.)).sqrt();
        let distance = l
            .min
            .map_or(f64::INFINITY, |lo| self.mean - lo)
            .min(l.max.map_or(f64::INFINITY, |hi| hi - self.mean));
        let cpk = distance / (3. * stddev);
        let reason = if self.unresolved != 0 {
            Some("failed or unresolved trials")
        } else if n < 2 {
            Some("n < 2")
        } else if stddev == 0. {
            Some("zero variance")
        } else if !cpk.is_finite() || !stddev.is_finite() {
            Some("nonfinite statistics")
        } else {
            None
        };
        let capability = if reason.is_some() {
            "null".into()
        } else {
            number(cpk)
        };
        let why = reason.map_or_else(|| "null".into(), quoted);
        format!(
            r#""name":{},"test":{},"calc":{},"trials":{},"passed":{},"yield":{},"unresolved":{},{},"cpk":{capability},"cpk_reason":{why},"worst_margin":{}"#,
            quoted(&l.name),
            quoted(&l.test),
            quoted(&l.calc),
            self.trials,
            self.passed,
            self.passed as f64 / self.trials as f64,
            self.unresolved,
            self.summary(),
            number(self.worst_margin())
        )
    }
}

fn evaluate<'a>(test: &'a Test, grids: &Grids, trial: &Trial) -> Result<BTreeMap<&'a str, f64>> {
    let mut results = BTreeMap::new();
    if trial.status != TrialStatus::Ok {
        return Ok(results);
    }
    let mut words = trial.metric_bits.as_slice();
    for (c, g) in test.capture.iter().zip(grids) {
        let (raw, tail) = words.split_at_checked(c.width(g)).ok_or("short capture")?;
        words = tail;
        let values = raw
            .iter()
            .map(|&bits| f64::from_bits(bits))
            .collect::<Vec<_>>();
        if values.len() == 1 {
            results.insert(c.name.as_str(), values[0]);
        }
        for calc in test.calc.iter().filter(|x| x.input == c.name) {
            results.insert(calc.name.as_str(), calc.evaluate(c, g, &values)?);
        }
    }
    if !words.is_empty() {
        return Err("unexpected capture words".into());
    }
    Ok(results)
}

pub(super) fn report(
    s: &Study,
    snapshots: &[Snapshot],
    readers: &[LedgerReader],
    dir: &Path,
) -> Result<ExitCode> {
    let maps = storage::coordinates(snapshots)?;
    let mut overall = vec![Stats::default(); s.specs.len()];
    let mut worst = vec![None::<(u64, f64, usize)>; s.specs.len()];
    let mut points = vec![];
    let mut total = 0;
    let mut exit = crate::Exit::Ok;
    let mut worst_point = (u64::MAX, 0);
    let mut csv = String::from("point,trials,passed,joint_yield,solver_failed,unresolved\n");
    for (i, p) in snapshots[0].points.iter().enumerate() {
        let key = p.coordinate();
        let indices = maps.iter().map(|m| m[&key]).collect::<Vec<_>>();
        let mut metrics = s
            .tests
            .iter()
            .map(|t| vec![Stats::default(); t.calc.len()])
            .collect::<Vec<_>>();
        let mut stats = vec![Stats::default(); s.specs.len()];
        let (mut passed, mut failed, mut unresolved) = (0, 0, 0);
        for run in 0..s.runs {
            let mut data = BTreeMap::new();
            let (mut failure, mut missing, mut violation) = (false, false, false);
            for (j, t) in s.tests.iter().enumerate() {
                let trial = stored(&readers[j], indices[j], run)?;
                match &trial.status {
                    TrialStatus::Ok => {}
                    TrialStatus::SolverFailed { .. } => failure = true,
                    TrialStatus::AssertionFailed(_) | TrialStatus::AssertionUnknown(_) => {
                        super::super::report::assertion(trial, i, run, s.runs, Some(&t.name));
                        if matches!(trial.status, TrialStatus::AssertionFailed(_)) {
                            violation = true;
                        } else {
                            missing = true;
                        }
                    }
                }
                let values = evaluate(t, &snapshots[j].grids, trial)?;
                missing |= trial
                    .metric_bits
                    .iter()
                    .any(|&v| !f64::from_bits(v).is_finite())
                    || values.values().any(|v| !v.is_finite());
                for (calc, stats) in t.calc.iter().zip(&mut metrics[j]) {
                    stats.sample(values.get(calc.name.as_str()).copied().unwrap_or(f64::NAN));
                }
                data.insert(&t.name, values);
            }
            failed += u64::from(failure);
            unresolved += u64::from(missing && !failure && !violation);
            let available = !failure && !missing && !violation;
            let mut ok = available;
            for (j, l) in s.specs.iter().enumerate() {
                let x = if !available {
                    f64::NAN
                } else {
                    *data[&l.test]
                        .get(l.calc.as_str())
                        .ok_or("spec requires a scalar calculator")?
                };
                overall[j].add(l, x);
                ok &= stats[j].add(l, x);
            }
            passed += u64::from(ok);
        }
        let verdict = if passed + failed + unresolved < s.runs {
            crate::Exit::Fail
        } else if passed < s.runs {
            crate::Exit::Inconclusive
        } else {
            crate::Exit::Ok
        };
        exit = exit.merge(verdict);
        let mut check = crate::outcome::Check::new(format!("point {i}"), "study", verdict);
        check.point = Some(i);
        crate::outcome::check(check);
        let mut specs = vec![];
        for (j, (v, l)) in stats.iter().zip(&s.specs).enumerate() {
            let score = (v.passed, v.worst_margin(), i);
            if worst[j].is_none_or(|old| score < old) {
                worst[j] = Some(score)
            }
            specs.push(format!("{{{}}}", v.json(l)));
        }
        let metrics = s
            .tests
            .iter()
            .zip(metrics)
            .flat_map(|(t, stats)| {
                t.calc.iter().zip(stats).map(move |(c, m)| {
                    format!(
                        r#"{{"test":{},"name":{},{}}}"#,
                        quoted(&t.name),
                        quoted(&c.name),
                        m.summary()
                    )
                })
            })
            .collect::<Vec<_>>()
            .join(",");
        let yield_rate = passed as f64 / s.runs as f64;
        worst_point = worst_point.min((passed, i));
        total += passed;
        csv.push_str(&format!(
            "{i},{},{passed},{yield_rate},{failed},{unresolved}\n",
            s.runs
        ));
        points.push(format!(r#"{{"point":{i},"coordinate":{key},"trials":{},"passed":{passed},"joint_yield":{yield_rate},"solver_failed":{failed},"unresolved":{unresolved},"metrics":[{metrics}],"specs":[{}]}}"#,s.runs,specs.join(",")));
    }
    let specs = overall
        .iter()
        .zip(&s.specs)
        .zip(worst)
        .map(|((v, l), w)| {
            let i = w.unwrap().2;
            format!(
                r#"{{{},"worst_point":{i},"worst_corner":{}}}"#,
                v.json(l),
                quoted(&snapshots[0].points[i].corner)
            )
        })
        .collect::<Vec<_>>();
    let trials = s.runs * points.len() as u64;
    let json = format!(
        r#"{{"schema":"zams.study.report/1","overall":{{"trials":{trials},"passed":{total},"joint_yield":{},"worst_point":{},"specs":[{}]}},"points":[{}]}}"#,
        total as f64 / trials as f64,
        worst_point.1,
        specs.join(","),
        points.join(",")
    );
    for snapshot in snapshots {
        snapshot.verify()?;
    }
    for (file, data) in [("report.csv", &csv), ("report.json", &json)] {
        let path = dir.join(file);
        zams_cli::publish::write_atomic_synced(&path, data.as_bytes())
            .map_err(crate::outcome::output)?;
        crate::outcome::artifact(&path, &path, true).map_err(crate::outcome::output)?;
    }
    writeln!(crate::outcome::stdout(), "{json}")?;
    Ok(ExitCode::from(exit as u8))
}
