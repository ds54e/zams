//! Reduce SPICE model-backed capacitors to scalar C cards after geometry scale is known.
use super::*;

pub(super) struct Geometry {
    model: String,
    cap: Option<f64>,
    default_width: f64,
    short: f64,
    narrow: f64,
    length: f64,
    width: Option<f64>,
    cj: f64,
    cjsw: f64,
    multiplier: f64,
    ic: Option<f64>,
}

pub(super) fn model_field(field: &str) -> Result<&str> {
    Ok(match field {
        "cox" => "cj",
        "capsw" => "cjsw",
        "w" => "defw",
        "cap" | "cj" | "cjsw" | "tc1" | "tc2" | "tnom" | "defw" | "short" | "narrow" => field,
        _ => return Err(format!("unsupported capacitor model parameter {field}").into()),
    })
}

// A positional capacitance may appear on either side of the model name.
pub(super) fn instance_override(
    fields: &mut Vec<&str>,
    pins: usize,
    frames: &[Frame<'_, '_>],
    seed: DrawKey,
) -> Result<Option<(usize, String, SpiceLine)>> {
    let end = fields
        .windows(2)
        .position(|w| w[1] == "=")
        .unwrap_or(fields.len());
    let find = |i: usize| {
        let name = fields[i].to_ascii_lowercase();
        let (index, line) = frames
            .iter()
            .enumerate()
            .rev()
            .find_map(|(i, f)| f.declarations.get(&name).map(|line| (i, *line)))?;
        model_parts(split(&line.text).1)
            .0
            .eq_ignore_ascii_case("c")
            .then_some((index, name, line))
    };
    let (model, positional) = match end.checked_sub(pins) {
        Some(2) => match find(pins) {
            Some(model) => (Some(model), Some(pins + 1)),
            None => (find(pins + 1), Some(pins)),
        },
        Some(1) if end < fields.len() => (find(pins), None),
        _ => return Ok(None),
    };
    let Some((index, name, line)) = model else {
        return Ok(None);
    };
    let named = take_passive_parameter(fields, &["c", "cap"])?;
    let expr = match (positional, named.as_deref()) {
        (Some(i), None) => fields.remove(i),
        (None, Some(expr)) => expr,
        (None, None) => return Ok(None),
        _ => return Err("expected one instance capacitance".into()),
    };
    let value = frames.last().unwrap().scope.value(expr, seed.named("c"))?;
    Ok(Some((index, name, with_cap(line, value)?)))
}

// Specialize only the nominal value. The remaining expressions (including
// TC1, TC2 and TNOM) must still be evaluated in the declaring scope.
fn with_cap(line: &SpiceLine, value: f64) -> Result<SpiceLine> {
    let args = split(&line.text).1;
    let mut text = format!(".model {} C cap={value:e}", split(args).0);
    visit_model_params(model_parts(args).1, |key, expr| {
        if !key.eq_ignore_ascii_case("cap") {
            write!(text, " {key}={}", expr.join(" "))?;
        }
        Ok(())
    })?;
    Ok(SpiceLine {
        text,
        source: line.source.clone(),
    })
}

impl Geometry {
    pub fn bind(
        cmd: &str,
        name: &str,
        model: &Env,
        instance: &Env,
        multiplier: f64,
        ic: Option<f64>,
    ) -> Result<Self> {
        let length = *instance.get("l").unwrap_or(&0.);
        let width = instance.get("w").copied();
        let cap = model.get("cap").copied();
        let cj = *model.get("cj").unwrap_or(&0.);
        let cjsw = *model.get("cjsw").unwrap_or(&0.);
        for (field, x) in [
            ("l", length),
            ("cap", cap.unwrap_or(0.)),
            ("cj", cj),
            ("cjsw", cjsw),
        ] {
            if x < 0. {
                return Err(format!("{cmd}: {field} must be nonnegative").into());
            }
        }
        let default_width = *model.get("defw").unwrap_or(&10e-6);
        if width.unwrap_or(default_width) <= 0. {
            return Err(format!("{cmd}: w must be finite and positive").into());
        }
        Ok(Self {
            model: name.into(),
            cap,
            default_width,
            short: *model.get("short").unwrap_or(&0.),
            narrow: *model.get("narrow").unwrap_or(&0.),
            length,
            width,
            cj,
            cjsw,
            ic,
            multiplier,
        })
    }

    fn nominal(&self, line: &SpiceLine, scale: f64) -> Result<f64> {
        if let Some(cap) = self.cap {
            return Ok(cap);
        }
        let cmd = split(&line.text).0;
        let l = self.length * scale - self.short;
        let w = self.width.map_or(self.default_width, |drawn| drawn * scale) - self.narrow;
        for (field, x) in [("effective length", l), ("effective width", w)] {
            if !x.is_finite() || x < 0. {
                return Err(located(
                    line,
                    format!("{cmd}: {field} must be finite and nonnegative"),
                )
                .into());
            }
        }
        Ok(self.cj * l * w + 2. * self.cjsw * (l + w))
    }

    pub fn finish(&self, line: &mut SpiceLine, scale: f64, reference: bool) -> Result<()> {
        let c = self.nominal(line, scale)? * self.multiplier;
        if !c.is_finite() || c < 0. {
            return Err(located(line, "invalid model capacitance").into());
        }
        if c == 0. {
            // The native model-backed C keeps the terminals and sensitivity
            // index for an open circuit without adding a charge stamp.
            write!(line.text, " {} m={c}", self.model)?;
        } else {
            write!(line.text, " {c:e}")?;
        }
        if let Some(ic) = self.ic.filter(|_| reference) {
            write!(line.text, " ic={ic:e}")?;
        }
        Ok(())
    }
}
