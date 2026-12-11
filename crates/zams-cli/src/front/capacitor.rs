//! Reduce SPICE model-backed capacitors to scalar C cards after geometry scale is known.
use super::*;

#[derive(Default)]
pub(super) struct Capacitors(BTreeMap<String, BTreeMap<String, Geometry>>);

struct Geometry {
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

pub(super) fn check_names(lines: &[SpiceLine]) -> Result<()> {
    let mut scopes = vec![BTreeSet::new()];
    for line in lines {
        let (cmd, _) = split(&line.text);
        if cmd.eq_ignore_ascii_case(".subckt") {
            scopes.push(BTreeSet::new());
        } else if cmd.eq_ignore_ascii_case(".ends") {
            scopes.pop();
        } else if cmd.starts_with(['C', 'c'])
            && scopes
                .last_mut()
                .is_some_and(|names| !names.insert(cmd.to_ascii_lowercase()))
        {
            return Err(located(line, format!("duplicate capacitor {cmd}")).into());
        }
    }
    Ok(())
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

impl Capacitors {
    /// The model sees its declaring scope. L, W and SCALE see the instance scope.
    pub fn bind(
        &mut self,
        cmd: &str,
        args: &str,
        frames: &[Frame<'_, '_>],
        seed: DrawKey,
        instance_key: DrawKey,
    ) -> Result<Option<String>> {
        if frames.iter().all(|f| f.declarations.is_empty()) {
            return Ok(None);
        }
        let (pos, params) = instance::device_header(args)?;
        let [p, n, name] = pos.as_slice() else {
            return Ok(None);
        };
        let Some((frame, line)) = frames
            .iter()
            .rev()
            .find_map(|f| f.declarations.get(name).map(|l| (f, l)))
        else {
            return Ok(None);
        };
        let (kind, fields) = model_parts(split(&line.text).1);
        if !kind.eq_ignore_ascii_case("c") {
            return Ok(None);
        }
        let mut model = Env::new();
        let key = seed.named(&frame.scope.path).named(name);
        visit_model_params(fields, |field, expr| {
            let field = field.to_ascii_lowercase();
            if !matches!(
                field.as_str(),
                "cj" | "cjsw" | "tc1" | "tc2" | "tnom" | "defw" | "short" | "narrow"
            ) {
                return Err(format!("unsupported capacitor model parameter {field}").into());
            }
            let x = value(&expr.join(" "), &frame.scope.env, key.named(&field))?;
            model.insert(field, x);
            Ok(())
        })
        .map_err(|e| located(line, e))?;
        let scope = frames.last().unwrap().scope;
        let mut instance = Env::new();
        for (field, expr) in params {
            if !matches!(
                field.as_str(),
                "l" | "w" | "scale" | "m" | "tc1" | "tc2" | "ic"
            ) {
                return Err(format!("unsupported {cmd} parameter {field}").into());
            }
            instance.insert(
                field.clone(),
                value(&expr, &scope.env, instance_key.named(&field))?,
            );
        }
        let temp = lookup(&scope.env, "temper")? - model.get("tnom").copied().unwrap_or(scope.tnom);
        let tc = |k| {
            instance
                .get(k)
                .or_else(|| model.get(k))
                .copied()
                .unwrap_or(0.)
        };
        let factor = 1. + temp * (tc("tc1") + temp * tc("tc2"));
        let length = *instance.get("l").unwrap_or(&0.);
        let width = instance.get("w").copied();
        let scale = *instance.get("scale").unwrap_or(&1.);
        let m = *instance.get("m").unwrap_or(&1.);
        let cj = *model.get("cj").unwrap_or(&0.);
        let cjsw = *model.get("cjsw").unwrap_or(&0.);
        for (field, x) in [("l", length), ("m", m), ("cj", cj), ("cjsw", cjsw)] {
            if x < 0. {
                return Err(format!("{cmd}: {field} must be nonnegative").into());
            }
        }
        let default_width = *model.get("defw").unwrap_or(&10e-6);
        for (field, x) in [
            ("w", width.unwrap_or(default_width)),
            ("scale", scale),
            ("temperature factor", factor),
        ] {
            if !x.is_finite() || x <= 0. {
                return Err(format!("{cmd}: {field} must be finite and positive").into());
            }
        }
        let geometry = Geometry {
            model: name.clone(),
            default_width,
            short: *model.get("short").unwrap_or(&0.),
            narrow: *model.get("narrow").unwrap_or(&0.),
            length,
            width,
            cj,
            cjsw,
            ic: instance.get("ic").copied(),
            multiplier: factor * scale * m,
        };
        self.0
            .entry(scope.definition.clone())
            .or_default()
            .insert(cmd.into(), geometry);
        Ok(Some(format!("{cmd} {p} {n}")))
    }

    pub fn finish(&self, lines: &mut [SpiceLine], scale: f64, reference: bool) -> Result<()> {
        check_names(lines)?;
        if self.0.is_empty() {
            return Ok(());
        }
        let mut scopes = vec![String::new()];
        for line in lines {
            let (cmd, args) = split(&line.text);
            match cmd {
                ".subckt" => scopes.push(split(args).0.to_owned()),
                ".ends" => {
                    scopes.pop();
                }
                _ if cmd.starts_with('c') => {
                    if let Some(g) = self
                        .0
                        .get(scopes.last().unwrap())
                        .and_then(|caps| caps.get(cmd))
                    {
                        let l = g.length * scale - g.short;
                        let w = g.width.map_or(g.default_width, |drawn| drawn * scale) - g.narrow;
                        for (field, x) in [("effective length", l), ("effective width", w)] {
                            if !x.is_finite() || x < 0. {
                                return Err(located(
                                    line,
                                    format!("{cmd}: {field} must be finite and nonnegative"),
                                )
                                .into());
                            }
                        }
                        let c = (g.cj * l * w + 2. * g.cjsw * (l + w)) * g.multiplier;
                        if !c.is_finite() || c < 0. {
                            return Err(located(line, "invalid model capacitance").into());
                        }
                        let name = cmd.to_owned();
                        if c == 0. {
                            // The native model-backed C keeps the terminals and sensitivity
                            // index for an open circuit without adding a charge stamp.
                            write!(line.text, " {} m=0", g.model)?;
                        } else {
                            write!(line.text, " {c:e}")?;
                        }
                        initial_voltage(&mut line.text, g.ic, reference, &name)?;
                    }
                }
                _ => (),
            }
        }
        Ok(())
    }
}
