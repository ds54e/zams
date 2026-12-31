//! Reduce only the requested prefix of each point, in ledger key order.
use super::{CampaignFingerprint, Point, Result, Trial, TrialStatus};
use crate::{
    analysis::{
        dcmatch, hb,
        mc::summary::{statistics, Limit},
        screening::campaign_rank::{RankSpec, RankStatus, Ranking},
        Table,
    },
    front::DrawLedger,
    quoted,
};
use std::{fmt::Write, io::Write as _};
use zams_cli::campaign::LedgerReader;
use zams_solve::high_sigma::Proposal;

/// A completed shard supplies the same coordinates and deck-dependent
/// quantities as a live point. All trial reductions use the common reader.
pub(super) trait Case {
    fn coordinates(&self) -> (&str, f64, &super::Flags);
    fn proposal(&self) -> Option<&Proposal>;
    fn rank(
        &self,
        name: &str,
        column: usize,
        sigma: Option<f64>,
        count: usize,
        top: usize,
        runs: u64,
    ) -> Result<String>;
}

impl Case for Point<'_> {
    fn coordinates(&self) -> (&str, f64, &super::Flags) {
        (&self.corner.name, self.temperature, &self.overrides)
    }

    fn proposal(&self) -> Option<&Proposal> {
        self.sampling.as_ref().map(|s| &s.proposal)
    }

    fn rank(
        &self,
        name: &str,
        column: usize,
        sigma: Option<f64>,
        count: usize,
        top: usize,
        _: u64,
    ) -> Result<String> {
        let result = match ranking(self, name, column, sigma, count) {
            Ok(rank) => rank,
            Err(e) if super::fatal_error(e.as_ref()) => return Err(e),
            Err(e) => Ranking::unranked(e.to_string()),
        };
        Ok(rank_json(result, top))
    }
}

fn ranking(
    point: &Point,
    name: &str,
    column: usize,
    sigma: Option<f64>,
    n: usize,
) -> Result<Ranking> {
    let Some(campaign_sigma) = sigma else {
        return Ok(Ranking::unranked("no finite samples"));
    };
    let flags = &point.corner.flags;
    let cmd = match flags["--analysis"].as_str() {
        "dc" => "dcmatch",
        "ac" => "acmatch",
        _ => return Ok(Ranking::unranked("no transient scalar adjoint")),
    };
    if flags.get("--variation").is_some_and(|s| s == "process") {
        return Ok(Ranking::unranked("process draws have no device owner"));
    }
    if column >= point.request.probe_count() {
        return Ok(Ranking::unranked("no matching measurement adjoint"));
    }
    let ledger = DrawLedger::default();
    let elaborate = |side: &DrawLedger| point.plan.frozen_trial(point.probe_index, side);
    let mut deck = elaborate(&ledger)?;
    let spec = RankSpec {
        spec_name: name.into(),
        corner: point.corner.name.clone(),
        campaign_sigma,
        n_runs: n as u64,
    };
    let mut table = Table {
        run: point.probe_index,
        campaign_rank: Some((spec, None)),
        ..Default::default()
    };
    dcmatch::run(
        &mut deck,
        ledger,
        dcmatch::Readout {
            probe: name,
            flags,
            command: cmd,
        },
        &mut table,
        1,
        elaborate,
    )?;
    Ok(table
        .campaign_rank
        .and_then(|(_, last)| last)
        .unwrap_or_else(|| Ranking::unranked("empty sweep")))
}

fn rank_json(result: Ranking, top: usize) -> String {
    let status = match result.status {
        RankStatus::Ranked => r#""status":"ranked""#.into(),
        RankStatus::Unranked { reason } => {
            format!(r#""status":"unranked","reason":{}"#, quoted(&reason))
        }
        RankStatus::Nonlinear {
            adjoint_sigma,
            campaign_sigma,
            threshold,
        } => format!(
            r#""status":"nonlinear","adjoint_sigma":{adjoint_sigma},"campaign_sigma":{campaign_sigma},"threshold":{threshold}"#
        ),
    };
    let rows = result.rows.iter().take(top).map(|row| {
        let path = quoted(&row.device_path);
        let share = row.signed_share;
        let cumulative = row.cumulative_share;
        let sigma = row.sigma_contribution;
        format!(
            r#"{{"device_path":{path},"signed_share":{share},"cumulative_share":{cumulative},"sigma_contribution":{sigma}}}"#
        )
    }).collect::<Vec<_>>();
    format!(r#"{{{status},"devices":[{}]}}"#, rows.join(","))
}

pub(super) fn assertion(
    trial: &Trial,
    point: usize,
    run: u64,
    runs: u64,
    test: Option<(&str, &str)>,
) {
    use crate::{outcome, Exit};
    let (exit, message) = match &trial.status {
        TrialStatus::AssertionFailed(message) => (Exit::Fail, message),
        TrialStatus::AssertionUnknown(message) => (Exit::Inconclusive, message),
        _ => return,
    };
    let mut name = format!("point {point}");
    if let Some((test, _)) = test {
        write!(name, " {test}").unwrap();
    }
    let _ = writeln!(std::io::stderr(), "{name} trial {run}: {message}");
    let mut check = if matches!(test, Some((_, "cosim"))) {
        let mut check = outcome::Check::new(format!("{name} cosim"), "cosim", exit);
        check.reason = Some(message.clone());
        check
    } else {
        outcome::Check::new(format!("{name} .assert"), "assert", exit)
    };
    check.point = Some(point * runs as usize + run as usize);
    outcome::check(check);
}

// A single known violation settles the joint event even if another
// measurement or the assertion replay was unresolved.
pub(super) fn joint_failure(trial: &Trial, limits: &[Limit]) -> Option<bool> {
    let mut unknown = match trial.status {
        TrialStatus::AssertionFailed(_) => return Some(true),
        TrialStatus::SolverFailed { .. } => return None,
        TrialStatus::AssertionUnknown(_) => true,
        TrialStatus::Ok => false,
    };
    for limit in limits {
        let Some(&bits) = trial.metric_bits.get(limit.axis().0) else {
            unknown = true;
            continue;
        };
        let value = f64::from_bits(bits);
        if !value.is_finite() {
            unknown = true;
        } else if !limit.accepts(value) {
            return Some(true);
        }
    }
    (!unknown).then_some(false)
}

fn solver_failures(point: usize, failed: u64, runs: u64) {
    if failed != 0 {
        let reason = format!("point {point}: MC solver failures: {failed} of {runs}");
        let _ = writeln!(std::io::stderr(), "{reason}");
        crate::outcome::report().record(crate::Exit::Exec, &reason);
    }
}

struct Samples {
    assertions: u64,
    unknown: u64,
    trials: u64,
    failed: u64,
    unresolved: u64,
    passed: u64,
    specs: Vec<u64>,
    columns: Vec<Vec<f64>>,
}

impl Samples {
    fn new(width: usize, specs: usize) -> Self {
        Self {
            assertions: 0,
            unknown: 0,
            trials: 0,
            failed: 0,
            unresolved: 0,
            passed: 0,
            specs: vec![0; specs],
            columns: vec![Vec::new(); width],
        }
    }

    fn record(&mut self, trial: &Trial, limits: &[Limit]) {
        self.trials += 1;
        if trial.status != TrialStatus::Ok {
            if matches!(trial.status, TrialStatus::SolverFailed { .. }) {
                self.failed += 1;
            } else {
                self.assertions += 1;
                self.unknown += u64::from(matches!(trial.status, TrialStatus::AssertionUnknown(_)));
            }
            if trial.metric_bits.is_empty() {
                return;
            }
        } else if trial
            .metric_bits
            .iter()
            .any(|&v| !f64::from_bits(v).is_finite())
        {
            // Count a trial only once, retaining its other finite metrics.
            self.unresolved += 1;
        }
        let mut joint = trial.status == TrialStatus::Ok;
        for (limit, passed) in limits.iter().zip(&mut self.specs) {
            let pass = limit.passes(&trial.metric_bits);
            *passed += u64::from(pass);
            joint &= pass;
        }
        self.passed += u64::from(joint);
        for (&bits, column) in trial.metric_bits.iter().zip(&mut self.columns) {
            let v = f64::from_bits(bits);
            if v.is_finite() {
                column.push(v);
            }
        }
    }

    fn emit(
        &mut self,
        csv: &mut String,
        point: Option<(usize, &dyn Case)>,
        names: &[String],
        top: Option<usize>,
    ) -> Result<String> {
        let quote = |s: &str| hb::quoted(s, false);
        let (mut json, prefix) = if let Some((index, p)) = point {
            let (corner, temp, overrides) = p.coordinates();
            let axes = overrides
                .iter()
                .map(|(k, v)| format!("{}:{v}", quoted(k)))
                .collect::<Vec<_>>()
                .join(",");
            let axes = format!("{{{axes}}}");
            (
                format!(
                    r#""point_index":{index},"corner":{},"temperature":{temp},"overrides":{axes},"#,
                    quoted(corner)
                ),
                format!("{index},{},{temp},{}", quote(corner), quote(&axes)),
            )
        } else {
            (String::new(), "overall,,,".into())
        };
        let fraction = |n: u64| n as f64 / self.trials as f64;
        let (runs, failed, passed, yield_fraction) =
            (self.trials, self.failed, self.passed, fraction(self.passed));
        let violations = self.assertions - self.unknown;
        write!(
            json,
            r#""assertion_failures":{violations},"assertion_unknown":{},"unresolved":{},"#,
            self.unknown, self.unresolved
        )
        .unwrap();
        let specs = self
            .specs
            .iter()
            .map(|&n| format!(r#"{{"passed":{n},"yield":{}}}"#, fraction(n)))
            .collect::<Vec<_>>()
            .join(",");
        write!(json,
            r#""trials":{runs},"solver_failures":{failed},"passed":{passed},"yield":{yield_fraction},"specs":[{specs}],"metrics":["#).unwrap();
        for (i, (name, values)) in names.iter().zip(&mut self.columns).enumerate() {
            let [mean, sigma, p05, p50, p95] = statistics(values);
            let count = values.len();
            if i != 0 {
                json.push(',');
            }
            write!(json, r#"{{"name":{},"count":{count}"#, quoted(name)).unwrap();
            write!(
                csv,
                "{prefix},{runs},{failed},{passed},{yield_fraction},{},{count}",
                quote(name)
            )
            .unwrap();
            for (key, value) in [
                ("mean", mean),
                ("sigma", sigma),
                ("min", values.first().copied()),
                ("max", values.last().copied()),
                ("p05", p05),
                ("p50", p50),
                ("p95", p95),
            ] {
                csv.push(',');
                if let Some(v) = value {
                    write!(json, r#","{key}":{v}"#).unwrap();
                    write!(csv, "{v}").unwrap();
                } else {
                    write!(json, r#","{key}":null"#).unwrap();
                }
            }
            for &n in &self.specs {
                write!(csv, ",{n},{}", fraction(n)).unwrap();
            }
            if let Some(k) = top {
                csv.push(',');
                if let Some((_, p)) = point {
                    // The adjoint can be undefined even when every MC draw solved.
                    let rank = p.rank(name, i, sigma, count, k, runs)?;
                    write!(json, r#","ranking":{rank}"#).unwrap();
                    csv.push_str(&quote(&rank));
                }
            }
            json.push('}');
            writeln!(csv, ",{violations},{},{}", self.unknown, self.unresolved).unwrap();
        }
        Ok(format!("{{{json}]}}"))
    }
}

pub(super) fn render(
    reader: &LedgerReader,
    points: &[impl Case],
    fp: &CampaignFingerprint,
    runs: u64,
    specs: &[String],
    limits: &[Limit],
    top: Option<u64>,
) -> Result<(String, String)> {
    let names = &fp.metric_names;
    let top = top.map(|n| n as usize);
    let mut csv = "point_index,corner,temperature,overrides,trials,solver_failures,passed,yield,metric,count,mean,sigma,min,max,p05,p50,p95".to_owned();
    for i in 1..=specs.len() {
        write!(csv, ",spec_{i}_passed,spec_{i}_yield").unwrap();
    }
    if top.is_some() {
        csv.push_str(",ranking");
    }
    csv.push_str(",assertion_failures,assertion_unknown,unresolved\n");
    let specs = crate::quoted_list(specs);
    let mut json = format!(
        r#"{{"schema_version":1,"schema":"zams.campaign/1","analysis":{},"seed":{},"variation":{},"runs":{runs},"specs":[{specs}],"points":["#,
        quoted(&fp.analysis_kind),
        fp.base_seed,
        quoted(&fp.variation_mode)
    );
    let samples = || Samples::new(names.len(), limits.len());
    let mut overall = samples();
    let mut worst = (u64::MAX, 0);
    let mut trials = reader
        .collect_ordered()
        .into_iter()
        .filter(|row| row.trial_index < runs);
    for (i, point) in points.iter().enumerate() {
        let mut local = samples();
        for run in 0..runs {
            let row = trials
                .next()
                .filter(|row| row.point_index as usize == i && row.trial_index == run)
                .ok_or("incomplete campaign ledger")?;
            assertion(row.trial, i, run, runs, None);
            local.record(row.trial, limits);
            overall.record(row.trial, limits);
        }
        solver_failures(i, local.failed, runs);
        if local.unresolved != 0 {
            use crate::{outcome, Exit};
            let reason = format!(
                "point {i}: unresolved measurements in {} of {runs} trials",
                local.unresolved
            );
            let _ = writeln!(std::io::stderr(), "{reason}");
            let mut check =
                outcome::Check::new("unresolved measurements", "measurement", Exit::Inconclusive);
            check.point = Some(i);
            check.reason = Some(reason);
            outcome::check(check);
        }
        // Sequential campaigns already emitted a confidence-bound verdict.
        // Zero observed passes alone cannot decide unresolved trials.
        if !fp.settings.contains_key("min_yield")
            && !limits.is_empty()
            && local.trials > local.failed + local.assertions
        {
            use crate::{outcome, Exit};
            let exit = if local.passed == 0 {
                Exit::Fail
            } else {
                Exit::Ok
            };
            let mut check = outcome::Check::new("joint yield", "spec", exit);
            check.point = Some(i);
            check.value = Some(local.passed as f64 / runs as f64);
            check.unit = Some("1");
            outcome::check(check);
        }
        worst = worst.min((local.passed, i));
        if i != 0 {
            json.push(',');
        }
        json.push_str(&local.emit(&mut csv, Some((i, point)), names, top)?);
    }
    let total = overall.emit(&mut csv, None, names, None)?;
    writeln!(json, r#"],"overall":{total},"worst_point":{}}}"#, worst.1).unwrap();
    Ok((csv, json))
}

// Exactly three scales. Subtract the first row to eliminate the intercept.
fn extrapolate(p: [f64; 3]) -> Option<[f64; 3]> {
    if p.iter().any(|v| !v.is_finite() || *v <= 0.) {
        return None;
    }
    let s = super::high::SCALES;
    let row = |i: usize| {
        [
            (s[i] / s[0]).ln(),
            s[0].powi(-2) - s[i].powi(-2),
            (p[i] / p[0]).ln(),
        ]
    };
    let [x, y, z] = row(1);
    let [u, v, w] = row(2);
    let b = (z * v - w * y) / (x * v - u * y);
    let c = (x * w - u * z) / (x * v - u * y);
    let a = p[0].ln() - b * s[0].ln() + c / s[0].powi(2);
    Some([a, b, c])
}

pub(super) fn high_sigma(
    reader: &LedgerReader,
    points: &[impl Case],
    fp: &CampaignFingerprint,
    runs: u64,
    specs: &[String],
    limits: &[Limit],
) -> Result<(String, String, Option<&'static str>)> {
    use zams_solve::high_sigma::{Moments, Reason};
    let method = &fp.settings["method"];
    let scaled = method == "scaled_sigma_extrapolation";
    let mut csv = "point_index,method,status,reason,p_hat,solver_failures,assertion_failures,assertion_unknown\n".to_string();
    let mut rows = Vec::new();
    let mut veto = None;
    let mut trials = reader
        .collect_ordered()
        .into_iter()
        .filter(|r| r.trial_index < runs);
    use crate::json_number as number;
    for (i, p) in points.iter().enumerate() {
        let (corner, temperature, _) = p.coordinates();
        let prop = p.proposal().ok_or("missing high-sigma proposal")?;
        if prop.veto == Some(Reason::UnsupportedDistribution) {
            let reason = Reason::UnsupportedDistribution.label();
            veto.get_or_insert(reason);
            rows.push(format!(r#"{{"point_index":{i},"corner":{},"temperature":{temperature},"status":"inconclusive","reason":"{reason}","p_hat":null,"trials":0}}"#,quoted(corner)));
            writeln!(csv, "{i},{method},inconclusive,{reason},null,0,0,0").unwrap();
            continue;
        }
        let mut joint = Moments::default();
        let mut marginal: Vec<_> = limits.iter().map(|_| Moments::default()).collect();
        let mut bins = [[0_usize; 3]; 3];
        // The estimator also counts unresolved assertions as unknown draws.
        // Only actual solver failures warrant an execution error.
        let mut solver_failed = 0;
        let mut violations = 0_u64;
        let mut unknown = 0_u64;
        for run in 0..runs {
            let trial = trials
                .next()
                .filter(|r| r.point_index as usize == i && r.trial_index == run)
                .ok_or("incomplete high-sigma ledger")?
                .trial;
            assertion(trial, i, run, runs, None);
            solver_failed += u64::from(matches!(trial.status, TrialStatus::SolverFailed { .. }));
            let violated = matches!(trial.status, TrialStatus::AssertionFailed(_));
            violations += u64::from(violated);
            unknown += u64::from(matches!(trial.status, TrialStatus::AssertionUnknown(_)));
            let failed = joint_failure(trial, limits);
            let w = if scaled { 1. } else { prop.sample(run).1 };
            joint.record(w, failed);
            for (m, l) in marginal.iter_mut().zip(limits) {
                m.record(
                    w,
                    (!trial.metric_bits.is_empty()).then(|| !l.passes(&trial.metric_bits)),
                );
            }
            let bin = &mut bins[run as usize % 3];
            bin[0] += 1;
            bin[1] += usize::from(failed == Some(true));
            bin[2] += usize::from(failed.is_none());
        }
        solver_failures(i, solver_failed, runs);
        let estimate = joint.estimate(prop.veto);
        let failures = joint.failures;
        let (probability, reason, detail) = if scaled {
            let rates = bins.map(|[n, k, _]| k as f64 / n as f64);
            let fit = extrapolate(rates).filter(|_| failures == 0 && prop.veto.is_none());
            let probability = fit.map(|[a, _, c]| (a - c).exp()).filter(|v| *v <= 1.);
            let reason = if failures > 0 {
                Reason::SolverFailures
            } else {
                prop.veto.unwrap_or(Reason::UnmodeledRegion)
            };
            let coeff = fit.map_or_else(|| "null".into(), |f| format!("{f:?}"));
            (
                probability,
                Some(reason),
                format!(
                    r#""scales":{:?},"counts_total_fail_unknown":{bins:?},"fit_abc":{coeff}"#,
                    super::high::SCALES
                ),
            )
        } else {
            let ci = estimate
                .ci
                .map_or_else(|| "null".into(), |v| format!("{v:?}"));
            let mut reason = estimate.reason;
            let per_spec = marginal
                .iter()
                .map(|m| {
                    let e = m.estimate(prop.veto);
                    reason = reason.or(e.reason);
                    format!(
                        r#"{{"p_hat":{},"ess":{},"p_all_fail":{}}}"#,
                        e.p, e.ess, e.upper_bound
                    )
                })
                .collect::<Vec<_>>()
                .join(",");
            let detail = format!(
                r#""ess":{},"ci95":{ci},"beta_width":{},"p_all_pass":{},"p_all_fail":{},"centers":{:?},"per_spec":[{per_spec}]"#,
                estimate.ess,
                number(estimate.beta_width),
                estimate.p,
                estimate.upper_bound,
                prop.centers
            );
            (Some(estimate.p), reason, detail)
        };
        let status = if reason.is_some() {
            "inconclusive"
        } else {
            "verified"
        };
        let why = reason.map(Reason::label);
        veto = veto.or(why);
        let probability = number(probability);
        writeln!(
            csv,
            "{i},{method},{status},{},{probability},{solver_failed},{violations},{unknown}",
            why.unwrap_or("")
        )
        .unwrap();
        rows.push(format!(r#"{{"point_index":{i},"corner":{},"temperature":{temperature},"status":"{status}","reason":{},"p_hat":{probability},"solver_failures":{solver_failed},"assertion_failures":{violations},"assertion_unknown":{unknown},{detail}}}"#,quoted(corner),why.map_or_else(||"null".into(),quoted)));
    }
    let specs = crate::quoted_list(specs);
    let status = if veto.is_some() {
        "inconclusive"
    } else {
        "verified"
    };
    let json = format!(
        r#"{{"schema":"zams.high_sigma/1","method":"{method}","extrapolated":{scaled},"status":"{status}","analysis":{},"seed":{},"runs":{runs},"specs":[{specs}],"points":[{}]}}"#,
        quoted(&fp.analysis_kind),
        fp.base_seed,
        rows.join(",")
    );
    Ok((csv, json, veto))
}
