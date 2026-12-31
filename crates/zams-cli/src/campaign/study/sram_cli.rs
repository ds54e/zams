//! DC butterfly and falling-bitline sweeps, with trial-aligned yield.
use super::*;
use crate::{
    analysis::mc::summary::statistics,
    deck::{LoadedDeck, Probe},
    json_number,
    outcome::{self, Check, Exit},
    probe_core::voltage_difference,
};
use std::io::Read;

const USAGE: &str = "Usage: zams study sram PLAN.json [--json]";
const MAX_BYTES: u64 = 16 << 20;

fn read_plan(path: &Path) -> Result<String> {
    let check = |m: fs::Metadata| -> Result<()> {
        if !m.is_file() || m.len() > MAX_BYTES {
            return Err("expected a regular SRAM plan of at most 16 MiB".into());
        }
        Ok(())
    };
    check(fs::metadata(path)?)?;
    let mut options = fs::OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        // O_NONBLOCK prevents a swapped-in FIFO from blocking before fstat.
        let nonblock = if cfg!(any(target_os = "linux", target_os = "android")) {
            0o4000
        } else if cfg!(any(target_os = "solaris", target_os = "illumos")) {
            0x80
        } else {
            4 // Darwin and BSD
        };
        options.custom_flags(nonblock);
    }
    let file = options.open(path)?;
    check(file.metadata()?)?;
    let mut text = String::new();
    if file.take(MAX_BYTES + 1).read_to_string(&mut text)? as u64 > MAX_BYTES {
        return Err("SRAM plan exceeds 16 MiB".into());
    }
    Ok(text)
}

struct Mode {
    metric: &'static str,
    deck: String,
    source: String,
    q: String,
    qb: String,
    limit: f64,
}

impl Mode {
    fn parse(j: &mut Json, metric: &'static str) -> Result<Self> {
        let mut m = Self {
            metric,
            deck: String::new(),
            source: String::new(),
            q: String::new(),
            qb: String::new(),
            limit: 0.,
        };
        let bound = if m.write() {
            "min_margin_v"
        } else {
            "min_snm_v"
        };
        j.object(|key, j| {
            match key {
                "deck" => m.deck = j.string()?,
                "sweep_source" => m.source = j.string()?,
                "probe_q" => m.q = j.string()?,
                "probe_qb" => m.qb = j.string()?,
                k if k == bound => m.limit = j.number()?.parse()?,
                _ => return Err(format!("unknown {metric} field {key}").into()),
            }
            Ok(())
        })?;
        if [&m.deck, &m.source, &m.q, &m.qb]
            .iter()
            .any(|s| s.trim().is_empty())
            || !m.limit.is_finite()
            || m.limit < 0.
        {
            return Err(format!("{metric} requires deck, sweep_source, probe_q, probe_qb and a finite nonnegative limit").into());
        }
        for label in [&m.q, &m.qb] {
            if !matches!(Probe::parse_pair(label)?.0, Probe::Voltage(_)) {
                return Err(format!("expected a voltage probe, got {label}").into());
            }
        }
        Ok(m)
    }
    fn write(&self) -> bool {
        self.metric == "write_margin_v"
    }
}

struct Plan {
    vdd: f64,
    points: usize,
    seed: u64,
    runs: usize,
    variation: String,
    modes: Vec<Mode>,
}

impl Plan {
    fn parse(src: &str) -> Result<Self> {
        let mut j = Json::new(src, "SRAM plan");
        let mut p = Self {
            vdd: 0.,
            points: 51,
            seed: 1,
            runs: 1,
            variation: String::new(),
            modes: vec![],
        };
        let mut variation = None;
        j.object(|key, j| {
            match key {
                "vdd" => p.vdd = j.number()?.parse()?,
                "sweep_points" => p.points = j.number()?.parse()?,
                "seed" => p.seed = j.number()?.parse()?,
                "runs" => p.runs = j.number()?.parse()?,
                "variation" => variation = Some(j.string()?),
                "hold" => p.modes.push(Mode::parse(j, "hold_snm_v")?),
                "read" => p.modes.push(Mode::parse(j, "read_snm_v")?),
                "write" => p.modes.push(Mode::parse(j, "write_margin_v")?),
                _ => return Err(format!("unknown SRAM plan field {key}").into()),
            }
            Ok(())
        })?;
        p.variation =
            variation.unwrap_or_else(|| if p.runs == 1 { "none" } else { "mismatch" }.into());
        if !j.rest().is_empty()
            || p.modes.is_empty()
            || !p.vdd.is_finite()
            || p.vdd <= 0.
            || !(5..=1001).contains(&p.points)
            || !(1..=4096).contains(&p.runs)
            || !matches!(
                p.variation.as_str(),
                "none" | "process" | "mismatch" | "both"
            )
        {
            return Err("expected positive finite vdd, 5..1001 sweep_points, 1..4096 runs, variation none/process/mismatch/both and at least one of hold/read/write".into());
        }
        Ok(p)
    }
}

type Sample = (f64, f64, f64);

// Scale both rotated coordinates by sqrt(2). The vertical gap divided by
// two is then the side of the square. Between consecutive knots of either
// polyline the gap is affine, so these are all the extrema candidates.
fn butterfly(samples: &[Sample], symmetric: bool) -> Option<f64> {
    let a: Vec<_> = samples.iter().map(|&(x, q, _)| (x - q, x + q)).collect();
    let b: Vec<_> = samples
        .iter()
        .rev()
        .map(|&(x, q, qb)| {
            let y = if symmetric { q } else { qb };
            (y - x, y + x)
        })
        .collect();
    for curve in [&a, &b] {
        if curve.iter().any(|(u, v)| !u.is_finite() || !v.is_finite())
            || curve.windows(2).any(|w| w[0].0 >= w[1].0)
        {
            return None;
        }
    }
    let mut gaps = Vec::with_capacity(a.len() + b.len());
    for (first, other, sign) in [(&a, &b, 1.), (&b, &a, -1.)] {
        let mut i = 0;
        for &(u, v) in first {
            while i + 1 < other.len() && other[i + 1].0 < u {
                i += 1;
            }
            if i + 1 == other.len() {
                break;
            }
            let (lo, y) = other[i];
            if u < lo {
                continue;
            }
            let (hi, z) = other[i + 1];
            let diff = v - (y + (z - y) * ((u - lo) / (hi - lo)));
            // The rotated sums and interpolation can differ by a few
            // ulps on coincident curves. Such gaps cannot establish a lobe.
            let roundoff = 4. * f64::EPSILON * v.abs().max(y.abs()).max(z.abs());
            if diff.abs() > roundoff {
                gaps.push((u, sign * diff));
            }
        }
    }
    // The eyes of a bistable cell are a positive gap followed by a negative
    // one. A single crossing gives the opposite order and has no margin.
    gaps.sort_by(|a, b| a.0.total_cmp(&b.0));
    let (mut hi, mut best) = (0_f64, 0_f64);
    for (_, d) in gaps {
        hi = hi.max(d);
        best = best.max(hi.min(-d));
    }
    Some(0.5 * best)
}

// The first sample must hold the written one (Q high). A metastable or
// opposite start has no write margin, so the trial is unresolved.
fn write_margin(samples: &[Sample], vdd: f64) -> Option<f64> {
    let &(x, q, qb) = samples.first()?;
    let mut previous = (x, q - qb);
    if previous.1.partial_cmp(&(0.5 * vdd)) != Some(std::cmp::Ordering::Greater) {
        return None;
    }
    let mut zero = None;
    for &(x, q, qb) in &samples[1..] {
        let d = q - qb;
        if d < 0. {
            // Equality at a grid point counts only if the cell changes state.
            let (y, a) = previous;
            return Some(zero.unwrap_or_else(|| y + (x - y) * (a / (a - d))));
        }
        if d == 0. {
            zero.get_or_insert(x);
        } else {
            previous = (x, d);
            zero = None;
        }
    }
    Some(0.)
}

impl Mode {
    fn sweep(&self, mut deck: LoadedDeck, p: &Plan, validate_only: bool) -> Result<Option<f64>> {
        let source = deck.element_name(&self.source)?.to_owned();
        if !deck
            .independent_sources()
            .any(|(name, voltage, _)| voltage && name.eq_ignore_ascii_case(&source))
        {
            return Err(format!("expected independent voltage source {}", self.source).into());
        }
        deck.set_dc_source(&source, if self.write() { p.vdd } else { 0. })?;
        let mut c = deck.circuit()?;
        c.set_osdi_workers(1);
        let q = deck.resolve_pair(&self.q, &c)?;
        let qb = deck.resolve_pair(&self.qb, &c)?;
        let r = deck.resistances(&c)?;
        if validate_only {
            return Ok(None);
        }
        let mut samples = Vec::with_capacity(p.points);
        let (mut prev, mut prev_bias) = (None, None);
        let last = p.points - 1;
        for i in 0..=last {
            let k = if self.write() { last - i } else { i };
            let v = p.vdd * (k as f64 / last as f64);
            let bias = deck.source_bias(&source, v);
            let Ok(x) = r.operating_point_with_prev_bias(
                &mut c,
                0.,
                prev.as_deref(),
                Some(bias),
                prev_bias,
            ) else {
                return Ok(None);
            };
            if deck.check_swept_bias(&c, &x).is_err() {
                return Ok(None);
            }
            let (a, b) = (voltage_difference(&x, q), voltage_difference(&x, qb));
            if !(a - b).is_finite() {
                return Ok(None);
            }
            samples.push((v, a, b));
            prev = Some(x);
            prev_bias = Some(bias.1);
        }
        Ok(if self.write() {
            write_margin(&samples, p.vdd)
        } else {
            // A clamp can have a small series drop. Require QB to track
            // the entire sweep within 0.1% of the rail and a quarter step,
            // so adjacent input windows cannot overlap. Mirror the transfer
            // at the measured input voltage, including the drop.
            let tolerance = (0.001 * p.vdd).min(0.25 * p.vdd / last as f64);
            let symmetric = samples.iter().all(|&(x, _, b)| (b - x).abs() <= tolerance);
            if symmetric {
                for (x, _, qb) in &mut samples {
                    *x = *qb;
                }
            }
            butterfly(&samples, symmetric)
        })
    }

    fn trials(&self, base: &Path, p: &Plan) -> Result<Vec<Option<f64>>> {
        let path = base.join(&self.deck);
        if !fs::metadata(&path)?.is_file() {
            return Err("expected regular SRAM deck".into());
        }
        let mut flags = Flags::from([
            ("--param-seed".into(), p.seed.to_string()),
            ("--analysis".into(), "dc".into()),
            ("--threads".into(), "1".into()),
        ]);
        let (mut cards, rc) = crate::deck::load_inputs(&path, &flags, false, Some("dc"))?;
        cards.scalar_dc = true;
        // Zams classifies SPICE random expressions as mismatch. Only Spectre
        // statistics provide a separate process distribution.
        if p.variation == "process" && cards.statistics.is_none() {
            return Err(format!(
                "{}: variation process requires a deck with a statistics block",
                self.deck
            )
            .into());
        }
        let nominal = p.variation == "none";
        if cards.statistics.is_some() && matches!(p.variation.as_str(), "process" | "mismatch") {
            flags.insert("--variation".into(), p.variation.clone());
        }
        let plan = DeckPlan::new(&cards, &flags, rc)?;
        if plan.template.point_count() != 1 {
            return Err("SRAM requires a single deck operating condition".into());
        }
        let deck = plan.nominal_point(0, &plan.models)?;
        if nominal {
            crate::soa::check_assertions(&deck, crate::soa::Scope::Point(0))?;
            return Ok(vec![self.sweep(deck, p, false)?; p.runs]);
        }
        self.sweep(deck, p, true)?;
        (0..p.runs)
            .map(|i| {
                let Ok(d) = plan.point_for_run(0, i as u64, &plan.models) else {
                    return Ok(None);
                };
                if assertion_failure(&d)?.is_some() {
                    return Ok(None);
                }
                Ok(self.sweep(d, p, false).unwrap_or(None))
            })
            .collect()
    }

    fn report(&self, values: Vec<Option<f64>>, joint: &mut [bool]) -> Result<String> {
        let runs = values.len();
        let mut passed = 0;
        let mut valid = Vec::new();
        for (value, all) in values.into_iter().zip(joint) {
            // Zero means a collapsed eye or no flip, even without a limit.
            let pass = value.is_some_and(|v| v > 0. && v >= self.limit);
            *all &= pass;
            passed += usize::from(pass);
            valid.extend(value);
        }
        let failed = runs - passed;
        let missing = runs - valid.len();
        let fraction = passed as f64 / runs as f64;
        let [mean, sigma, ..] = statistics(&mut valid);
        let min = valid.first().copied();
        let max = valid.last().copied();
        let cpk = mean
            .zip(sigma)
            .filter(|&(_, s)| missing == 0 && s > 0.)
            .map(|(m, s)| (m - self.limit) / s / 3.);
        let exit = if failed == 0 { Exit::Ok } else { Exit::Fail };
        let name = self.metric;
        let limit = self.limit;
        let mut check = Check::new(name, "sram", exit);
        check.min = Some(limit);
        check.unit = Some("V");
        if missing == 0 {
            check.value = min;
            check.margin = min.map(|v| v - limit);
        } else {
            check.reason = Some(format!("{missing} of {runs} trials unresolved"));
        }
        outcome::check(check);
        if !outcome::json() {
            let fmt = |v: Option<f64>| v.map_or_else(|| "-".into(), |x| format!("{x:.6}"));
            writeln!(
                outcome::stdout(),
                "{name:<16} {:>10} {:>10} {:>10} {:>10} {limit:>10.6} {passed:>5}/{runs:<5} {:>7.2}% {:>10} {}",
                fmt(mean), fmt(sigma), fmt(min), fmt(max), 100.*fraction,
                fmt(cpk), exit.status(true)
            )?;
        }
        let [mean, sigma, min, max, cpk] = [mean, sigma, min, max, cpk].map(json_number);
        Ok(format!(
            r#""{name}":{{"limit":{limit},"mean":{mean},"sigma":{sigma},"min":{min},"max":{max},"passed":{passed},"failed":{failed},"unresolved":{missing},"yield_fraction":{fraction},"cpk":{cpk}}}"#
        ))
    }
}

pub(super) fn run(args: &[String]) -> Result<ExitCode> {
    if args.iter().any(|a| crate::help::is_help(a)) {
        writeln!(
            outcome::stdout(),
            "{USAGE}
Supply vdd and hold, read or write decks with sweep_source, probe_q and probe_qb.
Use min_snm_v for hold/read and min_margin_v for write. Paths are relative to PLAN.json.
Defaults: sweep_points 51, seed 1, runs 1, variation none (mismatch for multiple runs)."
        )?;
        return Ok(ExitCode::SUCCESS);
    }
    let [input] = args else {
        return Err(USAGE.into());
    };
    if input.starts_with('-') {
        return Err(USAGE.into());
    }
    outcome::phase(Exit::Input);
    let path = Path::new(input);
    let p = Plan::parse(&read_plan(path)?)?;
    let base = path.parent().unwrap_or(Path::new("."));
    let results = p
        .modes
        .iter()
        .map(|m| m.trials(base, &p))
        .collect::<Result<Vec<_>>>()?;
    let mut joint = vec![true; p.runs];
    let mut fields = Vec::new();
    if !outcome::json() {
        writeln!(outcome::stdout(),"Metric (V)             Mean      Sigma        Min        Max      Limit  Pass/Trials   Yield        Cpk Status")?;
    }
    for (mode, values) in p.modes.iter().zip(results) {
        fields.push(mode.report(values, &mut joint)?);
    }
    let passed = joint.iter().filter(|&&b| b).count();
    let fraction = passed as f64 / p.runs as f64;
    if !outcome::json() {
        writeln!(
            outcome::stdout(),
            "Joint yield {passed}/{} ({:.2}%)",
            p.runs,
            100. * fraction
        )?;
    }
    outcome::field(
        "sram_yield",
        format!(
            r#"{{"runs":{},"seed":{},"variation":"{}","sweep_points":{},"vdd":{},"joint_yield":{fraction},{}}}"#,
            p.runs,
            p.seed,
            p.variation,
            p.points,
            p.vdd,
            fields.join(",")
        ),
    );
    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn sram_exact_butterfly() {
        // Unit rails with knees at 0.4 and 0.6. The square touches
        // (0,0.6) and (0.4,1), and the opposite lobe is identical.
        let half = [(0., 1., 0.), (0.4, 1., 0.4), (0.6, 0., 0.6), (1., 0., 1.)];
        assert!((butterfly(&half, true).unwrap() - 0.4).abs() < 1e-12);
        // Opposite skew gives side lengths 0.3 and 0.4. Swapping the
        // two VTCs changes which lobe limits the noise margin.
        let pair = [
            (0., 1., 1.),
            (0.3, 1., 1.),
            (0.4, 2. / 3., 1.),
            (0.6, 0., 1. / 3.),
            (0.7, 0., 0.),
            (1., 0., 0.),
        ];
        for samples in [pair, pair.map(|(x, q, b)| (x, b, q))] {
            assert!((butterfly(&samples, false).unwrap() - 0.3).abs() < 1e-12);
        }
    }

    #[test]
    fn sram_monostable_butterfly_is_zero() {
        let sample = |f: &dyn Fn(f64) -> (f64, f64)| -> Vec<Sample> {
            (0..=50)
                .map(|i| {
                    let x = f64::from(i) / 50.;
                    let (q, qb) = f(x);
                    (x, q, qb)
                })
                .collect()
        };
        let vtc = |k: f64, mid: f64, x: f64| 0.5 * (1. - (k * (x - mid)).tanh());
        let line = sample(&|x| (0.75 - 0.5 * x, x));
        assert_eq!(butterfly(&line, true), Some(0.));
        let soft = sample(&|x| (vtc(1., 0.5, x), x));
        assert_eq!(butterfly(&soft, true), Some(0.));
        // Both inverters have gain, but their trip points are too far
        // apart to leave a second eye.
        for (m, n) in [(0.1, 0.4), (0.9, 0.6)] {
            let skew = sample(&|x| (vtc(4., m, x), vtc(4., n, x)));
            assert_eq!(butterfly(&skew, false), Some(0.));
        }
        let cell = sample(&|x| (vtc(18., 0.5, x), x));
        let snm = butterfly(&cell, true).unwrap();
        assert!((0.35..0.45).contains(&snm), "{snm}");
    }

    #[test]
    fn sram_flip_interpolates_in_both_directions() {
        let mut samples = [(1., 1., 0.), (0.6, 0.8, 0.2), (0.2, 0.4, 0.6), (0., 0., 1.)];
        assert_eq!(write_margin(&samples[..2], 1.), Some(0.));
        let equal = (0.5, 0.5, 0.5);
        let held = [samples[0], equal, samples[1]];
        assert_eq!(write_margin(&held, 1.), Some(0.));
        let flipped = [samples[0], equal, samples[3]];
        assert_eq!(write_margin(&flipped, 1.), Some(0.5));
        assert!((write_margin(&samples, 1.).unwrap() - 0.3).abs() < 1e-12);
        // Only a high-to-low flip from the written state is a write.
        samples.reverse();
        assert_eq!(write_margin(&samples, 1.), None);
        for start in [equal, (1., 0.75, 0.25), (1., f64::NAN, 0.)] {
            assert_eq!(write_margin(&[start, samples[0]], 1.), None);
        }
        assert_eq!(write_margin(&[], 1.), None);
    }
}
