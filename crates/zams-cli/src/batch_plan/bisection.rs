//! A single OPT parameter and a scalar measurement on a fresh deck per trial.
use super::*;
use crate::{
    cards::{split, take_scalar_option},
    expr::scalar,
    front::{located, model_parts, param_defs},
};

pub(super) struct Search {
    parameter: String,
    index: usize,
    measurement: String,
    goal: f64,
    lo: f64,
    hi: f64,
    relin: f64,
    relout: f64,
    iterations: usize,
    site: String,
}
impl Search {
    pub(super) fn take(lines: &mut [SpiceLine]) -> Result<Option<Self>> {
        let Some(index) = lines.iter().position(|l| {
            matches!(Directive::line(&l.text), Directive::Execute(_))
                && l.text.to_ascii_lowercase().contains("optimize")
                && l.text.contains('=')
        }) else {
            return Ok(None);
        };
        let anchor = lines[index].clone();
        let mut parse = || -> Result<Self> {
            let (remaining, group) = take_scalar_option(&anchor.text, "optimize")?;
            let group = group.ok_or("expected sweep optimize=OPT1")?;
            let (remaining, result) = take_scalar_option(&remaining, "results")?;
            let result = result
                .ok_or("missing results=MEASURE")?
                .to_ascii_lowercase();
            let (remaining, model) = take_scalar_option(&remaining, "model")?;
            let model = model.ok_or("missing model=NAME")?;
            let body = remaining.trim();
            let body = body
                .strip_suffix(split_last(body))
                .filter(|_| split_last(body).eq_ignore_ascii_case("sweep"))
                .ok_or("expected sweep optimize")?
                .trim_end();
            lines[index].text = if body.eq_ignore_ascii_case(".dc") {
                ".op".into()
            } else {
                body.into()
            };
            let mut parameter = None;
            let mut config = None;
            let mut target = None;
            for (i, l) in lines.iter_mut().enumerate() {
                let (cmd, args) = split(&l.text);
                match cmd.to_ascii_lowercase().as_str() {
                    ".param"
                        if args
                            .to_ascii_lowercase()
                            .contains(&format!("{}(", group.to_ascii_lowercase())) =>
                    {
                        let (name, expr) = args
                            .split_once('=')
                            .ok_or("expected NAME=OPT1(initial,lower,upper)")?;
                        let (kind, values) = expr
                            .trim()
                            .split_once('(')
                            .ok_or("invalid optimization parameter")?;
                        if !kind.eq_ignore_ascii_case(group) || parameter.is_some() {
                            return Err("expected one optimization parameter".into());
                        }
                        let values = values
                            .strip_suffix(')')
                            .ok_or("invalid optimization bounds")?
                            .split(',')
                            .map(|s| scalar(s.trim()))
                            .collect::<Result<Vec<_>>>()?;
                        let [initial, lo, hi] = values[..] else {
                            return Err("expected initial,lower,upper".into());
                        };
                        if !(lo < hi && (lo..=hi).contains(&initial) && (hi - lo).is_finite()) {
                            return Err(format!("invalid bisection bounds [{lo}, {hi}]").into());
                        }
                        parameter = Some((i, name.trim().to_ascii_lowercase(), lo, hi));
                        l.text = format!(".param {}={initial}", name.trim());
                    }
                    ".model" if split(args).0.eq_ignore_ascii_case(model) => {
                        let (kind, settings) = model_parts(args);
                        if !kind.eq_ignore_ascii_case("opt") || config.is_some() {
                            return Err("expected one OPT model".into());
                        }
                        config = Some(param_defs(settings.trim_matches(['(', ')']))?);
                        l.text.clear();
                    }
                    ".meas" | ".measure"
                        if split(split(args).1).0.eq_ignore_ascii_case(&result) =>
                    {
                        let (text, goal) = take_scalar_option(&l.text, "goal")?;
                        if target.is_some() {
                            return Err("ambiguous bisection result".into());
                        }
                        target = Some(scalar(goal.ok_or("missing measurement GOAL")?)?);
                        l.text = text.into_owned();
                    }
                    _ => {}
                }
            }
            let (index, parameter, lo, hi) = parameter.ok_or("missing optimization parameter")?;
            let mut settings = config.ok_or("missing OPT model")?;
            if !settings
                .remove("method")
                .is_some_and(|s| s.eq_ignore_ascii_case("bisection"))
            {
                return Err("expected method=bisection".into());
            }
            let relin = scalar(&settings.remove("relin").unwrap_or("1e-3".into()))?;
            let relout = scalar(&settings.remove("relout").unwrap_or("1e-3".into()))?;
            let iterations = settings.remove("itropt").unwrap_or("30".into()).parse()?;
            if !settings.is_empty()
                || relin < 0.
                || relout < 0.
                || !(1..=10000).contains(&iterations)
            {
                return Err("invalid bisection options".into());
            }
            Ok(Self {
                parameter,
                index,
                lo,
                hi,
                goal: target.ok_or("missing bisection measurement")?,
                measurement: result,
                relin,
                relout,
                iterations,
                site: located(&anchor, format!("bisection endpoints [{lo}, {hi}]")),
            })
        };
        parse().map(Some).map_err(|e| located(&anchor, e).into())
    }

    pub(super) fn solve(
        &self,
        plan: &mut BatchPlan,
        lines: &mut [SpiceLine],
        report: &mut Report,
        plots: &mut Vec<Plot>,
    ) -> Result<()> {
        let mut trial = |value: f64| -> Result<(f64, Run, Vec<Plot>)> {
            lines[self.index].text = format!(".param {}={value}", self.parameter);
            let mut staged = Report::new("batch");
            let mut waves = Vec::new();
            plan.execute_step(0, lines, &mut staged, &mut waves, None)?;
            if staged.runs.len() != 1 || !staged.diagnostics.is_empty() {
                return Err(format!(
                    "expected a resolved scalar measure: {:?}",
                    staged.diagnostics
                )
                .into());
            }
            let mut run = staged.runs.pop().unwrap();
            let y = run
                .measurements
                .resolved()
                .find(|(k, _)| *k == self.measurement)
                .ok_or("unresolved bisection measurement")?
                .1;
            let residual = y - self.goal;
            if !residual.is_finite() {
                return Err("non-finite bisection residual".into());
            }
            run.results.push((self.parameter.clone(), value));
            Ok((residual, run, waves))
        };
        let mut search = || -> Result<_> {
            let (mut lo, mut hi) = (self.lo, self.hi);
            let left = trial(lo)?;
            let right = trial(hi)?;
            if left.0 == 0. {
                return Ok(left);
            }
            if right.0 == 0. {
                return Ok(right);
            }
            let sign = left.0.is_sign_negative();
            if sign == right.0.is_sign_negative() {
                return Err("unbracketed goal".into());
            }
            drop((left, right));
            for _ in 0..self.iterations {
                let x = lo.midpoint(hi);
                let sample = trial(x)?;
                if sample.0 == 0.
                    || ((hi - lo) * 0.5 <= self.relin * (self.hi - self.lo)
                        && sample.0.abs() <= self.relout * self.goal.abs())
                {
                    return Ok(sample);
                }
                if x == lo || x == hi {
                    break;
                }
                if sample.0.is_sign_negative() == sign {
                    lo = x
                } else {
                    hi = x
                }
            }
            Err("itropt exhausted without convergence".into())
        };
        let (_, run, waves) = search().map_err(|e| format!("{}: {e}", self.site))?;
        report.runs.push(run);
        plots.extend(waves);
        Ok(())
    }
}
fn split_last(s: &str) -> &str {
    s.split_whitespace().next_back().unwrap_or_default()
}
