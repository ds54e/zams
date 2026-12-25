//! Discrete SPICE parameter trim at independent operating points.
use super::{quoted, DeckPlan, Flags, Json, Result};
use crate::deck::LoadedDeck;
use crate::outcome::{self, Exit};
use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    io::{Read, Write},
    path::{Path, PathBuf},
    process::ExitCode,
};

const HELP: &str = r#"Usage: zams study trim PLAN.json [--json]
{"deck":"bandgap.sp","analysis":"op","probe":"v(vref)","code_param":"trim_code",
 "code_min":0,"code_max":31,"code_step":1,"target":1.2,"tol":0.005,"search":"binary",
 "corners":[{"name":"tt","temp_c":27,"params":{"rscale":1}}]}
Deck paths are relative to the plan. Use op or dc (at the sweep start).
Omit corners for nominal. Up to 512 corners and 4096 codes, default step 1.
Binary search (default) requires a strictly monotone response in either direction.
Only sampled steps are checked. Use exhaustive for arbitrary responses.
Ties favor the lower code. Exit 1 if any absolute error exceeds tol, 4 if an operating point fails."#;

fn read_plan(path: &Path) -> Result<String> {
    const LIMIT: u64 = 16 << 20;
    let check = |m: fs::Metadata| -> Result<()> {
        if !m.is_file() || m.len() > LIMIT {
            return Err("expected a regular trim plan of at most 16 MiB".into());
        }
        Ok(())
    };
    check(fs::metadata(path)?)?;
    let mut options = fs::OpenOptions::new();
    options.read(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        // O_NONBLOCK prevents a FIFO substituted between stat and open from hanging us.
        #[cfg(any(target_os = "linux", target_os = "android"))]
        const NONBLOCK: i32 = if cfg!(any(target_arch = "sparc", target_arch = "sparc64")) {
            0x4000
        } else if cfg!(any(
            target_arch = "mips",
            target_arch = "mips64",
            target_arch = "mips32r6",
            target_arch = "mips64r6"
        )) {
            0x80
        } else {
            0x800
        };
        #[cfg(any(target_os = "solaris", target_os = "illumos"))]
        const NONBLOCK: i32 = 0x80;
        #[cfg(not(any(
            target_os = "linux",
            target_os = "android",
            target_os = "solaris",
            target_os = "illumos"
        )))]
        const NONBLOCK: i32 = 4;
        options.custom_flags(NONBLOCK);
    }
    let file = options.open(path)?;
    check(file.metadata()?)?;
    let mut text = String::new();
    file.take(LIMIT + 1).read_to_string(&mut text)?;
    if text.len() as u64 > LIMIT {
        return Err("trim plan exceeds 16 MiB".into());
    }
    Ok(text)
}

#[derive(Default)]
struct Corner {
    name: String,
    temp: Option<f64>,
    params: BTreeMap<String, f64>,
}

fn parameter(key: &str) -> Result<String> {
    if !crate::front::parameters::ordinary_parameter(key) {
        return Err(format!("invalid trim parameter {key:?}").into());
    }
    Ok(key.to_ascii_lowercase())
}

fn corner(j: &mut Json<'_>) -> Result<Corner> {
    let mut c = Corner::default();
    j.object(|key, j| {
        match key {
            "name" => c.name = j.string()?,
            "temp_c" => c.temp = Some(j.finite()?),
            "params" => j.object(|k, j| {
                if c.params.insert(parameter(k)?, j.finite()?).is_some() {
                    return Err(format!("duplicate corner parameter {k}").into());
                }
                Ok(())
            })?,
            _ => return Err(format!("unknown trim corner field {key:?}").into()),
        }
        Ok(())
    })?;
    if c.name.trim().is_empty() || c.name.chars().any(char::is_control) {
        return Err("expected a printable corner name".into());
    }
    Ok(c)
}

struct Plan {
    deck: PathBuf,
    analysis: String,
    probe: String,
    param: String,
    min: i64,
    max: i64,
    step: i64,
    target: f64,
    tol: f64,
    binary: bool,
    corners: Vec<Corner>,
}

impl Plan {
    fn parse(text: &str, base: &Path) -> Result<Self> {
        let mut j = Json::new(text, "trim plan");
        let (mut deck, mut analysis, mut probe, mut param) = Default::default();
        let (mut min, mut max, mut target, mut tol, mut corners) = (None, None, None, None, None);
        let mut step = 1;
        let mut binary = true;
        j.object(|key, j| {
            match key {
                "deck" => deck = j.string()?,
                "analysis" => analysis = j.string()?,
                "probe" => probe = j.string()?,
                "code_param" => param = parameter(&j.string()?)?,
                "code_min" => min = Some(j.number()?.parse::<i64>()?),
                "code_max" => max = Some(j.number()?.parse::<i64>()?),
                "code_step" => step = j.number()?.parse::<i64>()?,
                "target" => target = Some(j.finite()?),
                "tol" => tol = Some(j.nonnegative()?),
                "search" => {
                    binary = match j.string()?.as_str() {
                        "binary" => true,
                        "exhaustive" => false,
                        _ => return Err("expected binary or exhaustive search".into()),
                    }
                }
                "corners" => {
                    let mut names = BTreeSet::new();
                    corners = Some(j.array(|j| {
                        if names.len() >= 512 {
                            return Err("at most 512 trim corners".into());
                        }
                        let c = corner(j)?;
                        if !names.insert(c.name.clone()) {
                            return Err(format!("duplicate trim corner {:?}", c.name).into());
                        }
                        Ok(c)
                    })?);
                }
                _ => return Err(format!("unknown trim field {key:?}").into()),
            }
            Ok(())
        })?;
        if !j.rest().is_empty() {
            return Err("trailing data after trim plan".into());
        }
        if !matches!(analysis.as_str(), "op" | "dc")
            || deck.trim().is_empty()
            || probe.trim().is_empty()
            || param.is_empty()
        {
            return Err("trim requires deck, analysis (op or dc), probe and code_param".into());
        }
        let min = min.ok_or("missing code_min")?;
        let max = max.ok_or("missing code_max")?;
        // SPICE binds parameters as binary64. Keep consecutive codes distinguishable.
        if min < -(1 << 53) || max > 1 << 53 || min > max || step < 1 || (max - min) / step >= 4096
        {
            return Err("expected 1..4096 codes within ±2^53 and code_step >= 1".into());
        }
        let corners = corners.unwrap_or_else(|| {
            vec![Corner {
                name: "nominal".into(),
                ..Default::default()
            }]
        });
        if corners.is_empty() || corners.iter().any(|c| c.params.contains_key(&param)) {
            return Err("expected nonempty corners without code_param overrides".into());
        }
        Ok(Self {
            deck: base.join(deck),
            analysis,
            probe,
            param,
            min,
            max,
            step,
            target: target.ok_or("missing target")?,
            tol: tol.ok_or("missing tol")?,
            binary,
            corners,
        })
    }

    /// The last code on the grid, below `max` unless `step` divides the range.
    fn top(&self) -> i64 {
        self.min + (self.max - self.min) / self.step * self.step
    }

    fn elaborate(&self, corner: &Corner, code: i64) -> Result<LoadedDeck> {
        let mut flags = Flags::new();
        if let Some(t) = corner.temp {
            flags.insert("--temp".into(), t.to_string());
        }
        for (k, v) in &corner.params {
            crate::collect_override(&mut flags, "--set".into(), &format!("{k}={v}"))?;
        }
        crate::collect_override(
            &mut flags,
            "--set".into(),
            &format!("{}={code}", self.param),
        )?;
        let (mut cards, rc) =
            crate::deck::load_inputs(&self.deck, &flags, false, Some(&self.analysis))?;
        cards.scalar_dc = self.analysis == "dc";
        let plan = DeckPlan::new(&cards, &flags, rc)?;
        if plan.template.point_count() != 1 {
            return Err("trim needs a single deck point per code".into());
        }
        plan.nominal_point(0, &plan.models)
    }

    fn measure(&self, mut deck: LoadedDeck) -> Result<f64> {
        if self.analysis == "dc" {
            deck.set_dc_start()?;
        }
        let mut circuit = deck.circuit()?;
        circuit.set_osdi_workers(1);
        let pair = deck.resolve_pair(&self.probe, &circuit)?;
        let state = deck
            .resistances(&circuit)?
            .operating_point(&mut circuit, 0., None, None)
            .map_err(outcome::execution)?;
        deck.check_swept_bias(&circuit, &state)?;
        Ok(crate::probe_core::voltage_difference(&state, pair))
    }
}

#[derive(Clone, Copy)]
struct Sample {
    code: i64,
    measured: f64,
    error: f64,
}

impl Plan {
    fn search(&self, mut measure: impl FnMut(i64) -> Result<f64>) -> Result<(Sample, usize)> {
        let mut best: Option<Sample> = None;
        let mut evals = 0;
        let mut sample = |index| -> Result<f64> {
            let code = self.min + index * self.step;
            let measured = measure(code)?;
            let error = measured - self.target;
            if !error.is_finite() {
                return Err("nonfinite trim error".into());
            }
            evals += 1;
            if best.is_none_or(|b| (error.abs(), code) < (b.error.abs(), b.code)) {
                best = Some(Sample {
                    code,
                    measured,
                    error,
                });
            }
            Ok(measured)
        };
        let last = (self.max - self.min) / self.step;
        if self.binary && last > 0 {
            let (mut lo, mut hi) = (0, last);
            let (mut a, mut b) = (sample(lo)?, sample(hi)?);
            let increasing = a < b;
            let invalid = "nonmonotonic trim response; use exhaustive search";
            if a == b {
                return Err(invalid.into());
            }
            // Maintain a bracket in grid indices, including for descending DACs.
            while hi - lo > 1 && self.target > a.min(b) && self.target < a.max(b) {
                let mid = lo + (hi - lo) / 2;
                let v = sample(mid)?;
                if v <= a.min(b) || v >= a.max(b) {
                    return Err(invalid.into());
                }
                if (v < self.target) == increasing {
                    (lo, a) = (mid, v);
                } else {
                    (hi, b) = (mid, v);
                }
            }
        } else {
            for i in 0..=last {
                sample(i)?;
            }
        }
        Ok((best.expect("nonempty code grid"), evals))
    }
}

/// Keep source diagnostics and the exit class of a failed solve.
fn context(prefix: String, mut e: Box<dyn std::error::Error>) -> Box<dyn std::error::Error> {
    if let Some(coded) = e.downcast_mut::<outcome::CodedError>() {
        coded.message = format!("{prefix}: {}", coded.message);
        return e;
    }
    let exit = e
        .downcast_ref::<outcome::CliError>()
        .map_or(Exit::Input, |e| e.0);
    exit.error(format!("{prefix}: {e}"))
}

fn evaluate(path: &Path) -> Result<()> {
    let plan = Plan::parse(&read_plan(path)?, path.parent().ok_or("invalid plan path")?)?;
    if !plan.deck.is_file() {
        return Err(format!("expected a regular deck file: {}", plan.deck.display()).into());
    }
    let mut results = Vec::new();
    for (index, c) in plan.corners.iter().enumerate() {
        let (best, evals) = plan
            .search(|code| {
                plan.elaborate(c, code)
                    .and_then(|deck| plan.measure(deck))
                    .map_err(|e| context(format!("code {code}"), e))
            })
            .map_err(|e| context(format!("trim corner {:?}", c.name), e))?;
        // Check only the chosen code, with the original transient sources
        // before measure changes them to the DC sweep start.
        plan.elaborate(c, best.code)
            .and_then(|deck| crate::soa::check_assertions(&deck, crate::soa::Scope::Point(index)))
            .map_err(|e| context(format!("trim corner {:?}: code {}", c.name, best.code), e))?;
        results.push((&c.name, best, evals));
    }
    let total = results.len();
    let mut passed = 0;
    let mut saturated_count = 0;
    let mut worst = 0_f64;
    let mut rows = Vec::new();
    let mut out = outcome::stdout();
    if !outcome::json() {
        writeln!(
            out,
            "corner\tbest_code\tmeasured\terror\twithin_tol\tsaturated\tevals"
        )?;
    }
    for (
        name,
        Sample {
            code,
            measured,
            error,
        },
        evals,
    ) in results
    {
        let within = error.abs() <= plan.tol;
        let saturated = !within && (code == plan.min || code == plan.top());
        passed += usize::from(within);
        saturated_count += usize::from(saturated);
        worst = worst.max(error.abs());
        outcome::limit(name, "trim", Some(error.abs()), plan.tol, false);
        if outcome::json() {
            rows.push(format!(r#"{{"name":{},"best_code":{code},"measured":{measured},"error":{error},"within_tol":{within},"saturated":{saturated},"evals":{evals}}}"#,quoted(name)));
        } else {
            writeln!(
                out,
                "{name}\t{code}\t{measured}\t{error:+}\t{within}\t{saturated}\t{evals}"
            )?;
        }
    }
    let failed = total - passed;
    if outcome::json() {
        outcome::field("corners", format!("[{}]", rows.join(",")));
        outcome::field(
            "trim_summary",
            format!(
                r#"{{"total_corners":{total},"passed_corners":{passed},"failed_corners":{failed},"saturated_corners":{saturated_count},"worst_abs_error":{worst}}}"#
            ),
        );
    } else {
        writeln!(out,"{passed}/{total} passed, {failed} failed, {saturated_count} saturated, worst absolute error {worst}")?;
    }
    Ok(())
}

pub(super) fn run(args: &[String]) -> Result<ExitCode> {
    let [path] = args else {
        return Err(Exit::Usage.error(HELP));
    };
    if crate::help::is_help(path) {
        writeln!(outcome::stdout(), "{HELP}")?;
    } else if path.starts_with('-') || path.is_empty() {
        return Err(Exit::Usage.error(HELP));
    } else {
        outcome::phase(Exit::Input);
        evaluate(Path::new(path))?;
    }
    Ok(ExitCode::SUCCESS)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn plan() -> Plan {
        Plan::parse(
            r#"{"deck":"test.sp","analysis":"op","probe":"v(out)",
            "code_param":"code","code_min":-4,"code_max":9,"code_step":2,
            "target":1,"tol":0}"#,
            Path::new("."),
        )
        .unwrap()
    }

    #[test]
    fn trim_descending_tie_and_single_code() -> Result<()> {
        let mut p = plan();
        for binary in [true, false] {
            p.binary = binary;
            let (best, _) = p.search(|code| Ok(-code as f64))?;
            assert_eq!(best.code, -2);
        }
        p.max = p.min;
        p.binary = true;
        let (best, evals) = p.search(|code| Ok(code as f64))?;
        assert_eq!((best.code, evals), (-4, 1));
        Ok(())
    }

    #[test]
    fn trim_rejects_sampled_reversal_and_flat_endpoints() {
        let p = plan();
        assert!(p.search(|_| Ok(1.)).is_err());
        assert!(p
            .search(|code| Ok(if code == 2 { 10. } else { code as f64 }))
            .is_err());
    }
}
