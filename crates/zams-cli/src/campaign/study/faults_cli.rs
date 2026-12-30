//! Single-fault experiments on one nominal SPICE deck.
use super::*;
use crate::{
    analysis::{dc_bias, dc_circuit, dc_sweep, single_dc, RebuiltDc, SourceSweep},
    deck::{self, LoadedDeck, Probe},
    outcome::{self, Exit},
    probe_core::voltage_difference,
};
use std::io::Read;

const HELP: &str = "Usage: zams study faults PLAN.json [--json]
Supply deck (relative to PLAN), analysis (op or dc), probe and 1..2048 named faults.
Kinds: short_to_gnd (node), bridge (node_a, node_b), param (param, value).
Set r_short_ohm for shorts and bridges (default 0.001).
Use detect_delta for absolute probe change from nominal, or supply detect_probe,
detect_threshold and detect_polarity (high >= or low <=). The delta must be positive,
and the golden circuit must not meet the rule. DC needs a .dc card and uses its last point.
Solve errors count as missed. Exit 1 below min_coverage, otherwise 0 after reporting.
Omit min_coverage to report only. Exit 2 for usage, 3 for input, 4 for golden solve failure.";

const LIMIT: u64 = 16 * 1024 * 1024;
const RESISTOR: &str = "R_ZAMS_FAULT";

fn read_plan(path: &Path) -> Result<String> {
    let check = |m: fs::Metadata| -> Result<()> {
        if !m.is_file() || m.len() > LIMIT {
            return Err("expected a regular fault plan of at most 16 MiB".into());
        }
        Ok(())
    };
    check(path.metadata()?)?;
    let mut options = fs::OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        // O_NONBLOCK prevents a FIFO substituted between stat and open from hanging us.
        #[cfg(any(target_os = "linux", target_os = "android"))]
        const NONBLOCK: i32 = 0x800;
        #[cfg(not(any(target_os = "linux", target_os = "android")))]
        const NONBLOCK: i32 = 4;
        options.custom_flags(NONBLOCK);
    }
    let file = options.open(path)?;
    check(file.metadata()?)?;
    let mut text = String::new();
    if file.take(LIMIT + 1).read_to_string(&mut text)? as u64 > LIMIT {
        return Err("fault plan exceeds 16 MiB".into());
    }
    Ok(text)
}

enum Injection {
    Resistor(String, String),
    Param(String, f64),
}

struct Fault {
    name: String,
    injection: Injection,
}

fn node(s: &str) -> bool {
    !s.is_empty() && s.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
}

fn probe_label(j: &mut Json) -> Result<String> {
    let label = j.string()?;
    if !label
        .bytes()
        .all(|b| b.is_ascii_alphanumeric() || b"_(),".contains(&b))
    {
        return Err("invalid fault study probe".into());
    }
    Probe::parse_pair(&label)?;
    Ok(label)
}

fn fault(j: &mut Json) -> Result<Fault> {
    let mut name = String::new();
    let mut kind = String::new();
    let (mut shunt, mut a, mut b, mut param, mut value) = (None, None, None, None, None);
    j.object(|key, j| {
        match key {
            "name" => name = j.string()?,
            "kind" => kind = j.string()?,
            "node" => shunt = Some(j.string()?),
            "node_a" => a = Some(j.string()?),
            "node_b" => b = Some(j.string()?),
            "param" => param = Some(j.string()?),
            "value" => value = Some(j.finite()?),
            _ => return Err(format!("unknown fault field {key:?}").into()),
        }
        Ok(())
    })?;
    if name.trim().is_empty() || name.chars().any(char::is_control) {
        return Err("invalid fault name".into());
    }
    let injection = match (kind.as_str(), shunt, a, b, param, value) {
        ("short_to_gnd", Some(n), None, None, None, None) if node(&n) && n != "0" => {
            Injection::Resistor(n, "0".into())
        }
        ("bridge", None, Some(a), Some(b), None, None)
            if node(&a) && node(&b) && !a.eq_ignore_ascii_case(&b) =>
        {
            Injection::Resistor(a, b)
        }
        ("param", None, None, None, Some(p), Some(v))
            if crate::front::parameters::ordinary_parameter(&p) =>
        {
            Injection::Param(p.to_ascii_lowercase(), v)
        }
        _ => return Err(format!("invalid kind or fields for fault {name:?}").into()),
    };
    Ok(Fault { name, injection })
}

enum Detection {
    Delta(f64),
    Threshold {
        probe: String,
        threshold: f64,
        high: bool,
    },
}

struct Plan {
    deck: String,
    analysis: String,
    probe: String,
    rule: Detection,
    minimum: Option<f64>,
    resistance: f64,
    faults: Vec<Fault>,
}

fn parse(text: &str) -> Result<Plan> {
    let mut j = Json::new(text, "fault plan");
    let (mut deck, mut analysis, mut probe) = (String::new(), String::new(), String::new());
    let (mut detector, mut threshold, mut polarity, mut delta) = (None, None, None, None);
    let mut faults = Vec::new();
    let mut minimum = None;
    let mut resistance = 1e-3;
    j.object(|key, j| {
        match key {
            "deck" => deck = j.string()?,
            "analysis" => analysis = j.string()?,
            "probe" => probe = probe_label(j)?,
            "detect_probe" => detector = Some(probe_label(j)?),
            "detect_threshold" => threshold = Some(j.finite()?),
            "detect_polarity" => polarity = Some(j.string()?),
            "detect_delta" => {
                let d = j.finite()?;
                if d <= 0. {
                    return Err("detect_delta must be positive".into());
                }
                delta = Some(d);
            }
            "min_coverage" => minimum = Some(j.finite()?),
            "r_short_ohm" => resistance = j.resistance()?,
            "r_open_ohm" => {
                j.resistance()?;
            }
            "faults" => {
                let mut names = BTreeSet::new();
                faults = j.array(|j| {
                    if names.len() >= 2048 {
                        return Err("at most 2048 faults allowed".into());
                    }
                    let f = fault(j)?;
                    if !names.insert(f.name.clone()) {
                        return Err(format!("duplicate fault {:?}", f.name).into());
                    }
                    Ok(f)
                })?;
            }
            _ => return Err(format!("unknown fault plan field {key:?}").into()),
        }
        Ok(())
    })?;
    if !j.rest().is_empty()
        || deck.is_empty()
        || probe.is_empty()
        || faults.is_empty()
        || !matches!(analysis.as_str(), "op" | "dc")
        || minimum.is_some_and(|v| !(0.0..=1.0).contains(&v))
    {
        return Err("invalid fault plan: require deck, analysis, probe, nonempty faults and optional min_coverage in [0,1]".into());
    }
    let rule = match (delta, detector, threshold, polarity.as_deref()) {
        (Some(d), None, None, None) => Detection::Delta(d),
        (None, Some(probe), Some(threshold), Some(p @ ("high" | "low"))) => Detection::Threshold {
            probe,
            threshold,
            high: p == "high",
        },
        _ => return Err("provide detect_delta or a complete threshold rule".into()),
    };
    Ok(Plan {
        deck,
        analysis,
        probe,
        rule,
        minimum,
        resistance,
        faults,
    })
}

#[derive(Clone, Copy)]
struct Sample {
    value: f64,
    detector: f64,
}

impl Plan {
    fn detected(&self, golden: Sample, sample: Sample) -> bool {
        match self.rule {
            Detection::Delta(d) => (sample.value - golden.value).abs() >= d,
            Detection::Threshold {
                threshold, high, ..
            } => {
                if high {
                    sample.detector >= threshold
                } else {
                    sample.detector <= threshold
                }
            }
        }
    }

    fn solve(&self, inputs: &deck::Inputs, golden: bool) -> Result<Sample> {
        let flags = Flags::new();
        let plan = DeckPlan::new(&inputs.0, &flags, inputs.1.clone())?;
        if plan.template.scalar_points()?.len() != 1 {
            return Err("faults requires one deck point".into());
        }
        // A temperature or resistance curve is one experiment. Rebuild at every
        // nominal bias, retaining continuation only within this fault's sweep.
        if let Some((_, points)) = plan.template.dc_curve(0)? {
            let mut history = RebuiltDc::default();
            let mut last = None;
            for i in points {
                let deck = plan.nominal_point(i, &plan.models)?;
                last = Some(self.solve_point(deck, golden, i, Some(&mut history))?);
            }
            return last.ok_or_else(|| "empty DC sweep".into());
        }
        self.solve_point(plan.nominal_point(0, &plan.models)?, golden, 0, None)
    }

    fn solve_point(
        &self,
        mut deck: LoadedDeck,
        golden: bool,
        index: usize,
        history: Option<&mut RebuiltDc>,
    ) -> Result<Sample> {
        if golden {
            crate::soa::check_assertions(&deck, crate::soa::Scope::Point(index))?;
        }
        let sweep = if self.analysis == "dc" && history.is_none() {
            Some(dc_sweep(&deck, &Flags::new())?.ok_or("dc fault analysis requires a .dc card")?)
        } else {
            None
        };
        if let Some(axis) = &sweep {
            axis.set_start(&mut deck)?;
        }
        let mut c = dc_circuit(&deck, 1)?;
        if golden {
            for f in &self.faults {
                if let Injection::Resistor(a, b) = &f.injection {
                    let terminal = |n: &str| {
                        c.probe_node(n)
                            .ok_or_else(|| format!("unknown fault node {n:?}"))
                    };
                    if terminal(a)? == terminal(b)? {
                        return Err(format!("fault {:?} connects a node to itself", f.name).into());
                    }
                }
            }
        }
        let main = deck.resolve_pair(&self.probe, &c)?;
        let detector = match &self.rule {
            Detection::Delta(_) => main,
            Detection::Threshold { probe, .. } => deck.resolve_pair(probe, &c)?,
        };
        let sample = |x: &[f64]| -> Result<Sample> {
            let value = voltage_difference(x, main);
            let detector = voltage_difference(x, detector);
            if !value.is_finite() || !detector.is_finite() {
                return Err(outcome::execution("non-finite fault study sample"));
            }
            Ok(Sample { value, detector })
        };
        if let Some(history) = history {
            let x = history
                .solve(&deck, &mut c, None, &mut None)
                .map_err(outcome::execution)?;
            deck.check_swept_bias(&c, &x)?;
            return sample(&x);
        }
        match sweep {
            None => sample(&dc_bias(&deck, &mut c, &mut None)?),
            Some(SourceSweep::Single { source, values, .. }) => {
                let r = deck.resistances(&c)?;
                let mut last = None;
                single_dc(&deck, &mut c, &r, &source, &values, &mut None, |_, x, _| {
                    last = Some(sample(x)?);
                    Ok(())
                })
                .map_err(outcome::execution)?;
                last.ok_or_else(|| "empty DC sweep".into())
            }
            Some(SourceSweep::Nested { .. }) => Err("faults requires a single DC axis".into()),
        }
    }

    fn simulate(&self, base: &Path) -> Result<(Sample, Vec<Option<Sample>>)> {
        let path = base.join(&self.deck);
        if !path.metadata()?.is_file() {
            return Err("expected a regular SPICE deck".into());
        }
        let mut inputs = deck::load_inputs(&path, &Flags::new(), false, Some(&self.analysis))?;
        inputs.0.materialize_runs();
        inputs.0.scalar_dc = self.analysis == "dc";
        if inputs.0.spice_lines()?.iter().any(|l| {
            crate::cards::split(&l.text)
                .0
                .eq_ignore_ascii_case(RESISTOR)
        }) {
            return Err("deck already defines R_ZAMS_FAULT".into());
        }
        let golden = self.solve(&inputs, true)?;
        // A rule that trips without a fault cannot tell a fault from nominal.
        if self.detected(golden, golden) {
            return Err("golden circuit already satisfies the detection rule".into());
        }
        let mut samples = Vec::new();
        let original = inputs.0.lines.len();
        // A scalar override also writes through to matching .data columns.
        let rows = inputs.0.rows.clone();
        for f in &self.faults {
            let cards = &mut inputs.0;
            cards.lines.truncate(original);
            cards.sets.clear();
            cards.rows.clone_from(&rows);
            match &f.injection {
                // The card reader stops at .end, so appending here preserves include origins.
                Injection::Resistor(a, b) => cards.lines.push(zams_solve::SpiceLine {
                    text: format!("{RESISTOR} {a} {b} {:e}", self.resistance),
                    source: None,
                }),
                Injection::Param(p, v) => {
                    let mut flags = Flags::new();
                    flags.insert("--set".into(), format!("{p}={v:e}"));
                    deck::apply_overrides(cards, &flags)?;
                }
            }
            // Only numerical failures are misses. A malformed override must not
            // produce a coverage claim, even when the plan has no minimum.
            samples.push(match self.solve(&inputs, false) {
                Ok(sample) => Some(sample),
                Err(e) if outcome::classify(e.as_ref()) == Exit::Exec => None,
                Err(e) => return Err(outcome::context(format!("fault {:?}", f.name), e)),
            });
        }
        Ok((golden, samples))
    }

    fn report(&self, golden: Sample, samples: Vec<Option<Sample>>) -> Result<()> {
        let mut out = outcome::stdout();
        let mut rows = Vec::new();
        let (mut detected, mut errors) = (0, 0);
        if !outcome::json() {
            writeln!(
                out,
                "Golden {} = {}\n{:<24} {:<12} {:>14} {:>14}",
                self.probe, golden.value, "Fault", "Status", "Value", "Detector"
            )?;
        }
        for (f, s) in self.faults.iter().zip(samples) {
            let status = match s {
                Some(x) if self.detected(golden, x) => {
                    detected += 1;
                    "detected"
                }
                Some(_) => "undetected",
                None => {
                    errors += 1;
                    "solve_error"
                }
            };
            let value = crate::json_number(s.map(|x| x.value));
            let detector = crate::json_number(s.map(|x| x.detector));
            if outcome::json() {
                rows.push(format!(
                    r#"{{"name":{},"status":"{status}","value":{value},"detect_value":{detector}}}"#,
                    quoted(&f.name)
                ));
            } else {
                writeln!(
                    out,
                    "{:<24} {status:<12} {value:>14} {detector:>14}",
                    f.name
                )?;
            }
        }
        let total = self.faults.len();
        let undetected = total - detected - errors;
        let coverage = detected as f64 / total as f64;
        if let Some(min) = self.minimum {
            outcome::limit("min_coverage", "coverage", Some(coverage), min, true);
        }
        if outcome::json() {
            outcome::field("faults", format!("[{}]", rows.join(",")));
            outcome::field(
                "fault_summary",
                format!(
                    r#"{{"total":{total},"detected":{detected},"undetected":{undetected},"solve_errors":{errors},"coverage":{coverage},"min_coverage":{},"golden_value":{}}}"#,
                    crate::json_number(self.minimum),
                    golden.value
                ),
            );
        } else {
            writeln!(
                out,
                "Coverage: {detected}/{total} ({:.2}%), {undetected} undetected, {errors} solve errors",
                coverage*100.
            )?;
            if let Some(min) = self.minimum {
                writeln!(
                    out,
                    "Minimum coverage {min}: {}",
                    if coverage >= min { "PASS" } else { "FAIL" }
                )?;
            }
        }
        Ok(())
    }
}

pub(super) fn run(args: &[String]) -> Result<ExitCode> {
    if matches!(args,[arg] if crate::help::is_help(arg)) {
        writeln!(outcome::stdout(), "{HELP}")?;
        return Ok(ExitCode::SUCCESS);
    }
    let [input] = args else {
        return Err(HELP.into());
    };
    if input.starts_with('-') || input.is_empty() {
        return Err(HELP.into());
    }
    outcome::phase(Exit::Input);
    let path = Path::new(input);
    let plan = parse(&read_plan(path)?)?;
    let (golden, samples) = plan.simulate(path.parent().unwrap_or(Path::new(".")))?;
    plan.report(golden, samples)?;
    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn faults_bound_and_validate_rules() {
        let cases = (0..2049)
            .map(|i| format!(r#"{{"name":"f{i}","kind":"short_to_gnd","node":"out"}}"#))
            .collect::<Vec<_>>();
        let plan = |count, rule: &str| {
            format!(
                r#"{{"deck":"d.sp","analysis":"op","probe":"v(out)",{rule}"faults":[{}]}}"#,
                cases[..count].join(",")
            )
        };
        let delta = r#""detect_delta":0.5,"#;
        assert!(parse(&plan(2048, delta)).is_ok());
        assert!(parse(&plan(2049, delta)).is_err());
        for rule in [
            "",
            r#""detect_delta":-1,"#,
            r#""detect_delta":0,"#,
            r#""detect_delta":1e999,"#,
            r#""detect_delta":1,"detect_probe":"v(x)","#,
        ] {
            assert!(parse(&plan(1, rule)).is_err());
        }
        let nominal = Sample {
            value: 1.,
            detector: 1.,
        };
        let changed = Sample {
            value: 0.5,
            detector: 0.,
        };
        assert!(parse(&plan(1, delta)).unwrap().detected(nominal, changed));
        for polarity in ["high", "low"] {
            let rule = format!(
                r#""detect_probe":"v(x)","detect_threshold":0,"detect_polarity":"{polarity}","#
            );
            assert!(parse(&plan(1, &rule)).unwrap().detected(nominal, changed));
        }
    }
}
