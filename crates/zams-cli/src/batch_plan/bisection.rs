//! A single OPT parameter and a scalar measurement on a fresh deck per trial.
use super::*;
use crate::{
    cards::{split, take_scalar_option},
    expr::scalar,
    front::{bound_value, function_arguments, located, model_parts, param_defs},
};

pub(super) struct Search {
    parameter: String,
    measurement: String,
    goal: String,
    lower: String,
    upper: String,
    relin: f64,
    relout: f64,
    iterations: usize,
    anchor: SpiceLine,
}

pub(super) struct Bracket {
    lo: f64,
    hi: f64,
    goal: f64,
}

impl Search {
    pub(super) fn take(cards: &mut Cards) -> Result<Option<Self>> {
        let lines = &mut cards.lines;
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
            for l in lines.iter_mut() {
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
                        let (fields, tail) = function_arguments(group, values)?;
                        if !tail.trim().is_empty() {
                            return Err("invalid optimization bounds".into());
                        }
                        let [initial, lower, upper] = fields.as_slice() else {
                            return Err("expected initial,lower,upper".into());
                        };
                        for field in &fields {
                            if field.parse::<f64>().is_ok_and(|x| !x.is_finite()) {
                                return Err(format!("non-finite scalar {field}").into());
                            }
                        }
                        let name = name.trim().to_ascii_lowercase();
                        parameter = Some((name.clone(), (*lower).to_owned(), (*upper).to_owned()));
                        l.text = format!(".param {name}={initial}");
                        // Register this parameter for trial overrides. The deck's
                        // own declaration binds the initial value at each point.
                        if cards.sets.iter().any(|set| set.name == name) {
                            return Err(format!(
                                "cannot override optimization parameter {name} with --set"
                            )
                            .into());
                        }
                        cards.sets.push(cards::ParameterOverride {
                            name,
                            initial: 0.,
                            card: l.clone(),
                            fallback: true,
                        });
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
                        target = Some(goal.ok_or("missing measurement GOAL")?.to_owned());
                        l.text = text.into_owned();
                    }
                    _ => {}
                }
            }
            let (parameter, lower, upper) = parameter.ok_or("missing optimization parameter")?;
            if lines.iter().any(|line| {
                let (cmd, args) = split(&line.text);
                cmd.eq_ignore_ascii_case(".step")
                    && crate::front::step_name(args)
                        .is_some_and(|axis| axis.eq_ignore_ascii_case(&parameter))
            }) {
                return Err(format!("cannot also step optimization parameter {parameter}").into());
            }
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
                lower,
                upper,
                goal: target.ok_or("missing bisection measurement")?,
                measurement: result,
                relin,
                relout,
                iterations,
                anchor: anchor.clone(),
            })
        };
        parse().map(Some).map_err(|e| located(&anchor, e).into())
    }

    pub(super) fn bind(&self, deck: &LoadedDeck) -> Result<Bracket> {
        let eval = |s: &str| bound_value(s, &deck.parameters).map_err(|e| located(&self.anchor, e));
        let initial = eval(&self.parameter)?;
        let lo = eval(&self.lower)?;
        let hi = eval(&self.upper)?;
        if !(lo < hi && (lo..=hi).contains(&initial) && (hi - lo).is_finite()) {
            return Err(located(
                &self.anchor,
                format!("invalid bisection bounds [{lo}, {hi}]"),
            )
            .into());
        }
        Ok(Bracket {
            lo,
            hi,
            goal: eval(&self.goal)?,
        })
    }

    pub(super) fn solve(
        &self,
        bracket: Bracket,
        plan: &DeckPlan,
        point: usize,
        monte: Option<u64>,
        mut evaluate: impl FnMut(LoadedDeck, &mut Vec<Plot>) -> Result<Option<(Run, LoadedDeck)>>,
    ) -> Result<((Run, LoadedDeck), Vec<Plot>)> {
        let mut trial = |value: f64| -> Result<_> {
            // Rebind the existing point, including its .alter, temperature
            // and any dependent parameters. The optimized value is a result,
            // so it must not appear as another outer sweep coordinate.
            let parameter = (self.parameter.clone(), value);
            let mut sample = plan
                .study_trial(point, monte.unwrap_or(0), &[parameter], &plan.models)
                .map_err(|e| {
                    if e.to_string() == crate::front::STUDY_GRID_CHANGED {
                        format!(
                            "optimization parameter {} changes the sweep grid",
                            self.parameter
                        )
                        .into()
                    } else {
                        e
                    }
                })?;
            sample.coordinates.remove(&self.parameter);
            if let Some(trial) = monte {
                sample.coordinates.insert("monte".into(), trial as f64);
            }
            let mut waves = Vec::new();
            let (mut run, deck) =
                evaluate(sample, &mut waves)?.ok_or("bisection requires a single run per point")?;
            let y = run
                .measurements
                .resolved()
                .find(|(k, _)| *k == self.measurement)
                .ok_or_else(|| format!("unresolved bisection measurement {}", self.measurement))?
                .1;
            let residual = y - bracket.goal;
            if !residual.is_finite() {
                return Err("non-finite bisection residual".into());
            }
            run.results.push((self.parameter.clone(), value));
            Ok((residual, (run, deck), waves))
        };
        let mut search = || -> Result<_> {
            let (mut lo, mut hi) = (bracket.lo, bracket.hi);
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
            // A zero target has no output scale of its own. Use the larger
            // initial excursion, fixed as the bracket shrinks, in the same
            // units as the measurement. relout=0 still requires an exact hit.
            let scale = if bracket.goal == 0. {
                left.0.abs().max(right.0.abs())
            } else {
                bracket.goal.abs()
            };
            drop((left, right));
            for _ in 0..self.iterations {
                let x = lo.midpoint(hi);
                let sample = trial(x)?;
                if sample.0 == 0.
                    || ((hi - lo) * 0.5 <= self.relin * (bracket.hi - bracket.lo)
                        && sample.0.abs() <= self.relout * scale)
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
        let (_, run, waves) = search().map_err(|e| {
            located(
                &self.anchor,
                format!("bisection endpoints [{}, {}]: {e}", bracket.lo, bracket.hi),
            )
        })?;
        Ok((run, waves))
    }
}
fn split_last(s: &str) -> &str {
    s.split_whitespace().next_back().unwrap_or_default()
}
