//! Reduce SPICE model-backed capacitors to scalar C cards after geometry scale is known.
use super::*;

pub(super) struct Geometry {
    model: String,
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

pub(super) fn initial_voltage(
    text: &mut String,
    ic: Option<f64>,
    reference: bool,
    name: &str,
) -> Result<()> {
    if let Some(ic) = ic {
        if reference {
            write!(text, " ic={ic:e}")?;
        } else {
            eprintln!(
                "{name}: capacitor ic={ic:e} is unused with DC operating-point initialization"
            );
        }
    }
    Ok(())
}

pub(super) fn model_field(field: &str) -> Result<&str> {
    Ok(match field {
        "cox" => "cj",
        "capsw" => "cjsw",
        "w" => "defw",
        "cj" | "cjsw" | "tc1" | "tc2" | "tnom" | "defw" | "short" | "narrow" => field,
        _ => return Err(format!("unsupported capacitor model parameter {field}").into()),
    })
}

impl Geometry {
    pub fn bind(
        cmd: &str,
        name: &str,
        model: &Env,
        instance: &Env,
        multiplier: f64,
    ) -> Result<Self> {
        let length = *instance.get("l").unwrap_or(&0.);
        let width = instance.get("w").copied();
        let cj = *model.get("cj").unwrap_or(&0.);
        let cjsw = *model.get("cjsw").unwrap_or(&0.);
        for (field, x) in [("l", length), ("cj", cj), ("cjsw", cjsw)] {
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
            default_width,
            short: *model.get("short").unwrap_or(&0.),
            narrow: *model.get("narrow").unwrap_or(&0.),
            length,
            width,
            cj,
            cjsw,
            ic: instance.get("ic").copied(),
            multiplier,
        })
    }

    pub fn finish(&self, line: &mut SpiceLine, scale: f64, reference: bool) -> Result<()> {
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
        let c = (self.cj * l * w + 2. * self.cjsw * (l + w)) * self.multiplier;
        if !c.is_finite() || c < 0. {
            return Err(located(line, "invalid model capacitance").into());
        }
        let name = cmd.to_owned();
        if c == 0. {
            // The native model-backed C keeps the terminals and sensitivity
            // index for an open circuit without adding a charge stamp.
            write!(line.text, " {} m=0", self.model)?;
        } else {
            write!(line.text, " {c:e}")?;
        }
        initial_voltage(&mut line.text, self.ic, reference, &name)
    }
}
