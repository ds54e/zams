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

// Only scalar probes (or calculations on them) read the final bias.
// A .meas can refer to an entirely different part of the curve.
fn sample_temp(t: &Test, point: &Location, name: &str) -> Option<f64> {
    let temp = point.probe_temp?;
    let input = t
        .calc
        .iter()
        .find(|c| c.name == name)
        .map_or(name, |c| &c.input);
    t.capture
        .iter()
        .any(|c| c.name == input && c.kind == "scalar")
        .then_some(temp)
}

fn sample_field(temp: Option<f64>) -> String {
    temp.map_or_else(String::new, |v| format!(r#","sample_temp":{v}"#))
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

// A binding map check can fail after a successful capture. Keep those
// measurements for individual specifications and downstream tests.
fn has_capture(trial: &Trial) -> bool {
    match trial.status {
        TrialStatus::Ok => true,
        TrialStatus::SolverFailed { .. } => false,
        TrialStatus::AssertionFailed(_) | TrialStatus::AssertionUnknown(_) => {
            !trial.metric_bits.is_empty()
        }
    }
}

pub(super) fn evaluate<'a>(
    test: &'a Test,
    snapshot: &Snapshot,
    trial: &Trial,
) -> Result<BTreeMap<&'a str, f64>> {
    let mut results = BTreeMap::new();
    if !has_capture(trial) {
        return Ok(results);
    }
    let mut words = trial.metric_bits.as_slice();
    for (c, g) in test.capture.iter().zip(&snapshot.grids) {
        let (raw, tail) = words.split_at_checked(c.width(g)).ok_or("short capture")?;
        words = tail;
        let values = raw
            .iter()
            .map(|&bits| f64::from_bits(bits))
            .collect::<Vec<_>>();
        if c.direct_scalar(g) {
            results.insert(c.name.as_str(), c.sample(values[0], None));
        }
        let base = snapshot.capture_grid(c, g);
        for calc in test.calc.iter().filter(|x| x.input == c.name) {
            // The ledger holds the union of all requested frequencies, including
            // breakpoints from other masks and earlier revisions of this study.
            let value = if base.len() == g.len() {
                calc.evaluate(c, g, &values)?
            } else {
                let (grid, samples): (Vec<_>, Vec<_>) = g
                    .iter()
                    .copied()
                    .zip(values.iter().copied())
                    .filter(|(f, _)| {
                        base.binary_search_by(|v| v.total_cmp(f)).is_ok()
                            || calc.op == "mask"
                                && calc.mask.binary_search_by(|p| p[0].total_cmp(f)).is_ok()
                    })
                    .unzip();
                calc.evaluate(c, &grid, &samples)?
            };
            results.insert(calc.name.as_str(), value);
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
    manifest: &Path,
) -> Result<ExitCode> {
    let layouts = s
        .tests
        .iter()
        .map(|test| {
            test.options
                .get("--parasitics")
                .map(|file| zams_api::clean_canonicalize(&manifest.with_file_name(file)))
                .transpose()
        })
        .collect::<std::io::Result<Vec<_>>>()?;
    let matrix_path = dir.join("spec_matrix.csv");
    let json_output = crate::outcome::json();
    let publish_matrix = json_output || matrix_path.try_exists().map_err(crate::outcome::output)?;
    let mut matrix = Vec::new();
    let columns="point,corner,temp_c,spec,min,max,trials,passed,yield,ci_lo,ci_hi,confidence,mean,sigma,cpk,worst_margin,unresolved,coverage,soa,layout,verdict";
    let mut matrix_csv = format!("{columns}\n");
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
        let mut any_violation = false;
        let mut cosim_checks = BTreeMap::new();
        for run in 0..s.runs {
            let mut data = BTreeMap::new();
            let (mut failure, mut missing, mut violation) = (false, false, false);
            let mut joint = true;
            for (j, t) in s.tests.iter().enumerate() {
                let trial = stored(&readers[j], indices[j], run)?;
                joint &= trial.status == TrialStatus::Ok;
                match &trial.status {
                    TrialStatus::Ok => {}
                    TrialStatus::SolverFailed { .. } => failure = true,
                    TrialStatus::AssertionFailed(message)
                    | TrialStatus::AssertionUnknown(message) => {
                        super::super::report::assertion(
                            trial,
                            i,
                            run,
                            s.runs,
                            Some((&t.name, &t.analysis)),
                        );
                        let violated = matches!(trial.status, TrialStatus::AssertionFailed(_));
                        violation |= violated;
                        missing |= !violated;
                        if t.analysis == "cosim" {
                            let status = if violated { "FAIL" } else { "INCONCLUSIVE" };
                            *cosim_checks
                                .entry((&t.name, status, message))
                                .or_insert(0u64) += 1;
                        }
                    }
                }
                let values = evaluate(t, &snapshots[j], trial)?;
                missing |= trial
                    .metric_bits
                    .iter()
                    .any(|&v| !f64::from_bits(v).is_finite())
                    || values.values().any(|v| !v.is_finite());
                for (calc, stats) in t.calc.iter().zip(&mut metrics[j]) {
                    stats.sample(values.get(calc.name.as_str()).copied().unwrap_or(f64::NAN));
                }
                data.insert(&t.name, has_capture(trial).then_some(values));
            }
            // Each marginal uses its own observation. A missing result
            // elsewhere cannot erase a measured pass or violation.
            for (j, l) in s.specs.iter().enumerate() {
                let x = match &data[&l.test] {
                    None => f64::NAN,
                    Some(values) => *values
                        .get(l.calc.as_str())
                        .ok_or("spec requires a scalar calculator")?,
                };
                overall[j].add(l, x);
                let pass = stats[j].add(l, x);
                joint &= pass;
                violation |= x.is_finite() && !pass;
            }
            any_violation |= violation;
            failed += u64::from(failure);
            unresolved += u64::from(missing && !failure && !violation);
            // A missing diagnostic is still reported, but only the limits
            // and mandatory trial statuses determine joint yield.
            passed += u64::from(joint);
        }
        let verdict = if any_violation {
            crate::Exit::Fail
        } else if passed < s.runs || unresolved != 0 {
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
            let test = s
                .tests
                .iter()
                .position(|t| t.name == l.test)
                .ok_or("missing test")?;
            let location = &snapshots[test].points[indices[test]];
            let temp = sample_temp(&s.tests[test], location, &l.calc);
            let summary = format!("{{{}{}}}", v.json(l), sample_field(temp));
            if publish_matrix {
                let fields = crate::machine::object(&summary)?;
                let [lo, hi] = super::super::stop::interval(v.trials, v.passed, v.unresolved, 0.05);
                let verdict = if v.passed + v.unresolved < v.trials {
                    "FAIL"
                } else if v.unresolved != 0 {
                    "INCONCLUSIVE"
                } else {
                    "PASS"
                };
                let layout = match &layouts[test] {
                    None => "schematic",
                    Some(path) => location
                        .files
                        .iter()
                        .find(|(p, _)| p == path)
                        .map(|(_, hash)| hash.as_str())
                        .ok_or("missing extraction fingerprint")?,
                };
                let row = |json| {
                    let quote = |s: &str| crate::analysis::hb::quoted(s, json);
                    let cell = |s: &str| {
                        if !json && s == "null" {
                            String::new()
                        } else {
                            s.to_owned()
                        }
                    };
                    [
                        i.to_string(),
                        quote(&p.corner),
                        temp.unwrap_or(p.temperature).to_string(),
                        quote(&l.name),
                        cell(&crate::json_number(l.min)),
                        cell(&crate::json_number(l.max)),
                        v.trials.to_string(),
                        v.passed.to_string(),
                        fields["yield"].into(),
                        lo.to_string(),
                        hi.to_string(),
                        "0.95".into(),
                        cell(fields["mean"]),
                        cell(fields["sigma"]),
                        cell(fields["cpk"]),
                        cell(fields["worst_margin"]),
                        v.unresolved.to_string(),
                        ((v.trials - v.unresolved) as f64 / v.trials as f64).to_string(),
                        quote("not_checked"),
                        quote(layout),
                        quote(verdict),
                    ]
                    .join(",")
                };
                if json_output {
                    matrix.push(format!("[{}]", row(true)));
                }
                matrix_csv.push_str(&row(false));
                matrix_csv.push('\n');
            }
            specs.push(summary);
        }
        let metrics = s
            .tests
            .iter()
            .zip(metrics)
            .enumerate()
            .flat_map(|(j, (t, stats))| {
                let location = &snapshots[j].points[indices[j]];
                t.calc.iter().zip(stats).map(move |(c, m)| {
                    let unit = t
                        .capture
                        .iter()
                        .find(|x| x.name == c.input && x.kind == "psd")
                        .map_or_else(String::new, |x| {
                            let unit = match c.op.as_str() {
                                "mask" => "dB",
                                "db" if x.unit != "dBc/Hz" => "dB",
                                _ => &x.unit,
                            };
                            format!(r#","unit":{}"#, quoted(unit))
                        });
                    format!(
                        r#"{{"test":{},"name":{}{unit},{}{}}}"#,
                        quoted(&t.name),
                        quoted(&c.name),
                        m.summary(),
                        sample_field(sample_temp(t, location, &c.name))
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
        let mut checks = String::new();
        if !cosim_checks.is_empty() {
            let rows = cosim_checks
                .into_iter()
                .map(|((test, status, reason), trials)| {
                    format!(
                        r#"{{"test":{},"status":"{status}","reason":{},"trials":{trials}}}"#,
                        quoted(test),
                        quoted(reason)
                    )
                })
                .collect::<Vec<_>>();
            checks = format!(r#","cosim_checks":[{}]"#, rows.join(","));
        }
        points.push(format!(r#"{{"point":{i},"coordinate":{key},"trials":{},"passed":{passed},"joint_yield":{yield_rate},"solver_failed":{failed},"unresolved":{unresolved},"metrics":[{metrics}],"specs":[{}]{checks}}}"#,s.runs,specs.join(",")));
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
    let mut dependencies = Vec::new();
    for t in &s.tests {
        for (name, b) in &t.params {
            dependencies.push(format!(
                r#"{{"test":{},"param":{},"from_test":{},"calc":{}}}"#,
                quoted(&t.name),
                quoted(name),
                quoted(&b.from_test),
                quoted(&b.calc)
            ));
        }
    }
    let provenance = if dependencies.is_empty() {
        String::new()
    } else {
        format!(r#","dependencies":[{}]"#, dependencies.join(","))
    };
    let json = format!(
        r#"{{"schema":"zams.study.report/1","overall":{{"trials":{trials},"passed":{total},"joint_yield":{},"worst_point":{},"specs":[{}]}},"points":[{}]{provenance}}}"#,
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
    if publish_matrix {
        zams_cli::publish::write_atomic_synced(&matrix_path, matrix_csv.as_bytes())
            .map_err(crate::outcome::output)?;
        crate::outcome::artifact(&matrix_path, &matrix_path, true)
            .map_err(crate::outcome::output)?;
    }
    if json_output {
        writeln!(
            crate::outcome::stdout(),
            r#"{},"runs":[{{"analysis":"spec_matrix","columns":[{}],"rows":[{}]}}]}}"#,
            &json[..json.len() - 1],
            crate::quoted_list(columns.split(',')),
            matrix.join(",")
        )?;
    } else {
        writeln!(crate::outcome::stdout(), "{json}")?;
    }
    Ok(ExitCode::from(exit as u8))
}
