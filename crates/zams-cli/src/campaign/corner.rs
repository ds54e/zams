//! Per-spec design points in independent normal coordinates.
use super::{high::Sampling, *};
use crate::analysis::mc::{self, summary::Limit};
use crate::{
    machine::{array, object},
    outcome, quoted, Exit,
};
use zams_cli::{cosim_config::reader::Json, publish};
use zams_solve::high_sigma::{
    beta, Moments, Proposal,
    Reason::{self, *},
};

pub(super) const HELP: &str =
    "Usage: zams study corner --netlist FILE --analysis dc|ac|tran [--probe EXPR]
    (--extract wcd|wcc --spec 'metric < limit' ... | --replay FILE)
    [--beta 3] [--seed 0] [--threads N] [--out corner.json]
Use --beta for the WCC sphere radius. WCD confirms each spec with 4096 independent IS trials.
Supports the corner, temperature, parameter and variation options of study mc.";

type Search<T> = std::result::Result<T, Reason>;
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn norm(x: &[f64]) -> f64 {
    dot(x, x).sqrt()
}
fn scale(x: &[f64], t: f64) -> Vec<f64> {
    x.iter().map(|v| t * v).collect()
}

struct Surface<'a> {
    point: &'a Point<'a>,
    sampling: &'a Sampling,
    metrics: &'a [String],
    limit: &'a Limit,
    // A trial can have a valid metric and still fail a mandatory check.
    // Publish one deterministic diagnostic after the parallel audit.
    assertion: std::sync::Mutex<Option<(Exit, String)>>,
}
impl Surface<'_> {
    fn metric(&self, x: &[f64]) -> Search<f64> {
        let col = self.limit.axis().0;
        let trial = self
            .point
            .injected(self.sampling, x, 0, self.metrics)
            .map_err(|_| SolverFailures)?;
        let verdict = match trial.status {
            TrialStatus::Ok => None,
            TrialStatus::SolverFailed { .. } => return Err(SolverFailures),
            TrialStatus::AssertionFailed(message) => Some((Exit::Fail, message)),
            TrialStatus::AssertionUnknown(message) => Some((Exit::Inconclusive, message)),
        };
        if let Some((exit, message)) = verdict {
            let mut assertion = self.assertion.lock().unwrap();
            if assertion.as_ref().is_none_or(|(old, text)| {
                old.merge(exit) != *old || (*old == exit && message < *text)
            }) {
                *assertion = Some((exit, message));
            }
        }
        trial
            .metric_bits
            .get(col)
            .map(|&bits| f64::from_bits(bits))
            .filter(|v| v.is_finite())
            .ok_or(SolverFailures)
    }
    // A clipped response may put finite probability on the boundary.
    // Keep the continuous margin for optimization and score ties by spec.
    fn sample(&self, x: &[f64]) -> Search<(f64, bool)> {
        let (_, b, sign) = self.limit.axis();
        let v = self.metric(x)?;
        let g = sign * (v - b);
        g.is_finite()
            .then_some((g, !self.limit.accepts(v)))
            .ok_or(SolverFailures)
    }
    fn value(&self, x: &[f64]) -> Search<f64> {
        Ok(self.sample(x)?.0)
    }
    fn gradient(&self, x: &[f64]) -> Search<Vec<f64>> {
        let (col, _, sign) = self.limit.axis();
        if col < self.point.request.probe_count() {
            if let Ok(s) = self.point.adjoint(self.sampling, x, &self.metrics[col]) {
                return Ok(scale(&s, sign));
            }
        }
        let mut z = x.to_vec();
        let h = 0.001;
        (0..x.len())
            .map(|i| {
                z[i] = x[i] + h;
                let plus = self.value(&z)?;
                z[i] = x[i] - h;
                let minus = self.value(&z)?;
                z[i] = x[i];
                Ok((plus - minus) / (2. * h))
            })
            .collect()
    }
    fn design_point(&self, mut x: Vec<f64>) -> Search<Vec<f64>> {
        for _ in 0..32 {
            let g = self.value(&x)?;
            let s = self.gradient(&x)?;
            let sigma = norm(&s);
            if sigma == 0. || !sigma.is_finite() {
                return Err(NoGradient);
            }
            let r = norm(&x);
            if g.abs() <= 1e-5 * sigma && dot(&x, &s) >= 0.999 * r * sigma && r > 0. {
                return Ok(x);
            }
            let target = scale(&s, (dot(&x, &s) - g) / (sigma * sigma));
            let penalty = (1. + 2. * norm(&target)) / sigma;
            let merit = |z: &[f64], v: f64| 0.5 * dot(z, z) + penalty * v.abs();
            let mut t = 1.;
            x = (0..24)
                .find_map(|_| {
                    let z: Vec<_> = x
                        .iter()
                        .zip(&target)
                        .map(|(a, b)| a + t * (b - a))
                        .collect();
                    t *= 0.5;
                    (norm(&z) <= 38. && merit(&z, self.value(&z).ok()?) < merit(&x, g)).then_some(z)
                })
                .ok_or(CurvedBoundary)?;
        }
        Err(CurvedBoundary)
    }
    fn wcc(&self, p: &Proposal, r: f64) -> Search<Vec<f64>> {
        let mut x = vec![0.; self.sampling.keys.len()];
        for _ in 0..32 {
            let s = self.gradient(&x)?;
            let m = norm(&s);
            if m == 0. || !m.is_finite() {
                return Err(NoGradient);
            }
            let next: Vec<_> = s.iter().map(|v| r * (v / m)).collect();
            if dot(&x, &next) >= r * r * (1. - 1e-12) {
                let best = self.value(&next)?;
                for i in 0..160 {
                    let z = p.scaled(i, 1.);
                    let unit = norm(&z);
                    let candidate: Vec<_> = z.iter().map(|v| r * (v / unit)).collect();
                    let v = self.value(&candidate)?;
                    if v > best {
                        return Err(CurvedBoundary);
                    }
                }
                return Ok(next);
            }
            x = next;
        }
        Err(CurvedBoundary)
    }
    fn confirm(&self, mut p: Proposal, x: &[f64], seed: u64, threads: usize) -> Search<String> {
        p.centers.push(x.to_vec());
        let failed = |z: &[f64]| self.sample(z).ok().map(|(_, failure)| failure);
        p.audit_event(x, failed)?;
        let mut last = f64::NEG_INFINITY;
        for t in [0., 0.25, 0.5, 0.75, 0.9, 1.1, 1.25, 1.5] {
            let (g, failure) = self.sample(&scale(x, t))?;
            if g < last || failure != (t > 1.) {
                return Err(NonMonotone);
            }
            last = g;
        }
        let r = norm(x);
        for i in 0..4 {
            let y = self.design_point(p.scaled(i, 1.))?;
            if norm(&y) <= r + 0.5 && dot(&y, x) < 0.9 * r * norm(&y) {
                return Err(UnmodeledRegion);
            }
        }
        let mut independent = Proposal::new(seed ^ 0x29c0_f17a_3e51_6a09, x.len());
        independent.centers = p.centers;
        let batches = mc::trial_batches(4096, threads, |runs| {
            Ok(runs
                .map(|run| {
                    let (z, w) = independent.sample(run);
                    (w, failed(&z))
                })
                .collect::<Vec<_>>())
        })
        .map_err(|_| SolverFailures)?;
        let mut moments = Moments::default();
        for (w, failed) in batches.into_iter().flatten() {
            moments.record(w, failed)
        }
        let e = moments.estimate(None);
        if let Some(reason) = e.reason {
            return Err(reason);
        }
        let b = beta(e.p);
        let width = e.beta_width.ok_or(WideCi)?;
        if (b - r).abs() + width / 2. > 0.2 {
            return Err(CurvedBoundary);
        }
        Ok(format!(
            r#","confirmation_runs":4096,"beta_is":{b},"beta_width":{width},"ess":{},"p_hat":{}"#,
            e.ess, e.p
        ))
    }
}

pub(super) struct Request {
    mode: String,
    radius: f64,
    path: PathBuf,
    replay: Option<String>,
}
impl Request {
    pub fn parse(flags: &mut Flags, specs: &mut Vec<String>) -> Result<Self> {
        if [
            "--runs",
            "--resume",
            "--rank-top-k",
            "--auto-stop",
            "--high-sigma",
            "--scaled-sigma",
        ]
        .iter()
        .any(|&s| flags.contains_key(s))
        {
            return Err("unsupported MC option for study corner".into());
        }
        let dir = flags.entry("--campaign".into()).or_default();
        let mut path = Path::new(dir).join("corner.json");
        if let Some(name) = flags.get("--out") {
            path = PathBuf::from(name);
            if path.extension().is_none() {
                path.push("corner.json")
            }
        }
        flags.insert("--runs".into(), "1".into());
        let replay = flags
            .get("--replay")
            .map(std::fs::read_to_string)
            .transpose()?;
        if let Some(text) = &replay {
            let data = object(text)?;
            if data.get("schema") != Some(&r#""zams.corner/1""#) || flags.contains_key("--extract")
            {
                return Err("expected --replay zams.corner/1 alone".into());
            }
            if specs.is_empty() {
                *specs = Json::new(data.get("specs").ok_or("missing specs")?, "specs")
                    .array(|j| j.string())?;
            }
            flags.insert("--extract".into(), "replay".into());
        }
        let mode = super::super::required(flags, "--extract")?.to_owned();
        if !(matches!(mode.as_str(), "wcc" | "wcd") || replay.is_some()) || specs.is_empty() {
            return Err("expected --extract wcd|wcc and --spec".into());
        }
        let radius = flags
            .get("--beta")
            .map_or("3", String::as_str)
            .parse::<f64>()?;
        if !radius.is_finite() || radius <= 0. || (mode != "wcc" && flags.contains_key("--beta")) {
            return Err("--beta requires a positive WCC radius".into());
        }
        flags.entry("--seed".into()).or_insert_with(|| "0".into());
        Ok(Self {
            mode,
            radius,
            path,
            replay,
        })
    }
    pub fn run(
        &self,
        points: &[Point],
        metrics: &[String],
        specs: &[String],
        limits: &[Limit],
        seed: u64,
        threads: usize,
    ) -> Result<()> {
        let saved = self
            .replay
            .as_deref()
            .map(|text| array(object(text)?.get("results").ok_or("missing results")?))
            .transpose()?;
        if saved
            .as_ref()
            .is_some_and(|v| v.len() != points.len() * limits.len())
        {
            return Err("replay point/spec count changed".into());
        }
        let mut rows = Vec::new();
        for (i, point) in points.iter().enumerate() {
            let fp = point.fingerprint()?;
            let flags = &point.corner.flags;
            let timing: Vec<_> = super::super::tranmatch::FLAGS
                .iter()
                .map(|&key| flags.get(key))
                .collect();
            let identity = format!(
                "{:?}:{}:{:?}:{metrics:?}:{timing:?}",
                fp.digest(),
                flags["--analysis"],
                flags.get("--variation")
            );
            let fingerprint = zams_cli::pdk_install::hex(&zams_cli::pdk_install::sha256_bytes(
                identity.as_bytes(),
            ));
            let sampling = point.distribution(seed, false)?;
            let labels: Vec<_> = sampling
                .keys
                .iter()
                .map(|k| &sampling.sites.labels[k])
                .collect();
            if labels.windows(2).any(|p| p[0] == p[1]) {
                return Err("ambiguous draw labels".into());
            }
            for (limit, spec) in limits.iter().zip(specs) {
                let surface = Surface {
                    point,
                    sampling: &sampling,
                    metrics,
                    limit,
                    assertion: Default::default(),
                };
                let mut x = vec![0.; labels.len()];
                let mut exit = Exit::Ok;
                let mut extra = String::new();
                let mut reason = None;
                let mut value = None;
                if let Some(saved) = &saved {
                    let row = object(saved[rows.len()])?;
                    if row.get("fingerprint") != Some(&quoted(&fingerprint).as_str())
                        || row.get("spec") != Some(&quoted(spec).as_str())
                    {
                        return Err("corner fingerprint or spec mismatch".into());
                    }
                    let draws = object(row.get("draws").ok_or("missing draws")?)?;
                    if draws.len() != labels.len() {
                        return Err("changed draw count".into());
                    }
                    for (v, key) in x.iter_mut().zip(&labels) {
                        *v = Json::new(draws.get(*key).ok_or("missing draw label")?, "draw")
                            .finite()?;
                    }
                    if !norm(&x).is_finite() {
                        return Err("nonfinite replay radius".into());
                    }
                    // A replay samples one point. It cannot repeat the search audit
                    // or infer its verdict from a value on the WCD boundary.
                    exit = match row.get("status").copied() {
                        Some(r#""PASS""#) => Exit::Ok,
                        Some(r#""FAIL""#) => {
                            if let Some(token) = row.get("reason").filter(|&&s| s != "null") {
                                reason = Some(Json::new(token, "reason").string()?);
                            }
                            Exit::Fail
                        }
                        Some(r#""INCONCLUSIVE""#) => {
                            let token = row.get("reason").ok_or("missing corner reason")?;
                            reason = Some(Json::new(token, "reason").string()?);
                            Exit::Inconclusive
                        }
                        _ => return Err("invalid replay status".into()),
                    };
                } else {
                    let mut search = || -> Search<()> {
                        if sampling.unsupported() {
                            return Err(UnsupportedDistribution);
                        }
                        let nominal = surface.metric(&x)?;
                        if self.mode == "wcd" && !limit.accepts(nominal) {
                            exit = Exit::Fail;
                        }
                        if exit == Exit::Fail || surface.assertion.lock().unwrap().is_some() {
                            value = Some(nominal);
                            return Ok(());
                        }
                        let proposal = Proposal::new(seed, x.len());
                        if self.mode == "wcc" {
                            x = surface.wcc(&proposal, self.radius)?;
                        } else {
                            x = surface.design_point(x.clone())?;
                            extra = surface.confirm(proposal, &x, seed, threads)?;
                        }
                        Ok(())
                    };
                    if let Err(r) = search() {
                        exit = Exit::Inconclusive;
                        reason = Some(r.label().to_owned())
                    }
                }
                if self.mode == "wcd" && norm(&x) > 0. {
                    extra.push_str(&format!(r#","beta_search":{}"#, norm(&x)));
                }
                let draws = labels
                    .iter()
                    .zip(&x)
                    .map(|(k, v)| format!("{}:{v}", quoted(k)))
                    .collect::<Vec<_>>()
                    .join(",");
                let value = value.or_else(|| surface.metric(&x).ok());
                let (_, threshold, sign) = limit.axis();
                let g = value.map(|v| sign * (v - threshold));
                if let Some((status, message)) = surface.assertion.into_inner().unwrap() {
                    writeln!(std::io::stderr(), "point {i} {spec}: {message}")?;
                    exit = exit.merge(status);
                    reason = Some(message);
                } else if saved.is_some()
                    && exit != Exit::Inconclusive
                    && !g.is_some_and(f64::is_finite)
                {
                    return Err(SolverFailures.label().into());
                }
                let mut check = outcome::Check::new(format!("{i} {spec}"), "corner", exit);
                check.reason = reason;
                let reason = check.reason.as_deref().map_or("null".into(), quoted);
                outcome::check(check);
                let corner = quoted(&point.corner.name);
                let spec = quoted(spec);
                let status = exit.status(true);
                let radius = crate::json_number(Some(norm(&x)));
                let value = crate::json_number(value);
                let g = crate::json_number(g);
                rows.push(format!(
                    r#"{{"point":{i},"corner":{corner},"fingerprint":"{fingerprint}","spec":{spec},"status":"{status}","reason":{reason},"beta":{radius},"value":{value},"g":{g},"draws":{{{draws}}}{extra}}}"#
                ));
            }
            fp.verify_inputs_unchanged()?;
        }
        let text = format!(
            r#"{{"schema":"zams.corner/1","extract":"{}","specs":[{}],"results":[{}]}}"#,
            self.mode,
            crate::quoted_list(specs),
            rows.join(",")
        );
        if saved.is_none() {
            if let Some(parent) = self.path.parent() {
                std::fs::create_dir_all(parent).map_err(outcome::output)?
            }
            let path = publish::regular_output_path(&self.path).map_err(outcome::output)?;
            if points.iter().any(|p| p.inputs.contains(&path)) {
                return Err("corner output aliases input".into());
            }
            publish::write_atomic_synced(&path, text.as_bytes()).map_err(outcome::output)?;
            outcome::artifact(&self.path, &path, true).map_err(outcome::output)?;
        }
        writeln!(outcome::stdout(), "{text}")?;
        Ok(())
    }
}
