//! Apply the final deck scale to passive devices and rectangular junctions.
use super::*;

pub(super) fn model_kind(kind: &str) -> Option<&'static str> {
    if kind.eq_ignore_ascii_case("c") {
        Some("C")
    } else if kind.eq_ignore_ascii_case("r") || kind.eq_ignore_ascii_case("res") {
        Some("R")
    } else {
        None
    }
}

#[derive(Default)]
pub(super) struct Models {
    devices: BTreeMap<String, BTreeMap<String, Geometry>>,
    pub(super) resistor_offsets_per_side: bool,
}

enum Geometry {
    C(capacitor::Geometry),
    D(diode::Rectangle),
    R(resistor::Geometry),
}

impl Models {
    pub fn diode(&mut self, definition: &str, cmd: &str, rect: diode::Rectangle) {
        self.devices
            .entry(definition.into())
            .or_default()
            .insert(cmd.into(), Geometry::D(rect));
    }

    pub fn bind(
        &mut self,
        cmd: &str,
        fields: &[&str],
        frames: &[Frame<'_, '_>],
        seed: DrawKey,
        instance_key: DrawKey,
        ic: Option<f64>,
    ) -> Result<Option<String>> {
        let (pos, mut params) = instance::device_fields(fields)?;
        let resistor = cmd.starts_with('r');
        let (p, n, name) = match pos.as_slice() {
            [p, n, name] => (p, n, name),
            // SPICE also permits the nominal resistance before the model.
            [p, n, nominal, name] if resistor => {
                if params.iter().any(|(k, _)| k == "r") {
                    return Err(format!("expected one r value on {cmd}").into());
                }
                params.push(("r".into(), nominal.clone()));
                (p, n, name)
            }
            _ => return Ok(None),
        };
        let Some((frame, line)) = frames
            .iter()
            .rev()
            .find_map(|f| f.declarations.get(name).map(|l| (f, l)))
        else {
            return Ok(None);
        };
        let (kind, fields) = model_parts(split(&line.text).1);
        let expected = if resistor { "R" } else { "C" };
        if model_kind(kind) != Some(expected) {
            return Ok(None);
        }
        // Model expressions and statistical draws belong to the declaration.
        let mut model = Env::new();
        let key = seed.named(&frame.scope.path).named(name);
        visit_model_params(fields, |field, expr| {
            let field = field.to_ascii_lowercase();
            let field = if resistor {
                resistor::model_field(&field)?
            } else {
                capacitor::model_field(&field)?
            };
            let x = frame.scope.value(&expr.join(" "), key.named(field))?;
            model.insert(field.into(), x);
            Ok(())
        })
        .map_err(|e| located(line, e))?;

        let scope = frames.last().unwrap().scope;
        let mut instance = Env::new();
        for (field, expr) in params {
            let field = match field.as_str() {
                "tc1r" if resistor => "tc1",
                "tc2r" if resistor => "tc2",
                "r" if resistor => "r",
                k @ ("l" | "w" | "scale" | "m" | "tc1" | "tc2") => k,
                _ => return Err(format!("unsupported {cmd} parameter {field}").into()),
            };
            let x = scope.value(&expr, instance_key.named(field))?;
            instance.insert(field.into(), x);
        }
        let temp = lookup(&frames[0].scope.env, "temper")?
            - model.get("tnom").copied().unwrap_or(scope.tnom);
        let tc = |k| {
            instance
                .get(k)
                .or_else(|| model.get(k))
                .copied()
                .unwrap_or(0.)
        };
        let factor = 1. + temp * (tc("tc1") + temp * tc("tc2"));
        let scale = *instance.get("scale").unwrap_or(&1.);
        let m = *instance.get("m").unwrap_or(&1.);
        for (field, x) in [("scale", scale), ("temperature factor", factor)] {
            if !x.is_finite() || x <= 0. {
                return Err(format!("{cmd}: {field} must be finite and positive").into());
            }
        }
        let geometry = if resistor {
            if m <= 0. {
                return Err(format!("{cmd}: m must be positive").into());
            }
            Geometry::R(resistor::Geometry::bind(
                cmd,
                &model,
                &instance,
                factor * scale / m,
            )?)
        } else {
            if m < 0. {
                return Err(format!("{cmd}: m must be nonnegative").into());
            }
            Geometry::C(capacitor::Geometry::bind(
                cmd,
                name,
                &model,
                &instance,
                factor * scale * m,
                ic,
            )?)
        };
        self.devices
            .entry(scope.definition.clone())
            .or_default()
            .insert(cmd.into(), geometry);
        Ok(Some(format!("{cmd} {p} {n}")))
    }

    pub fn finish(&self, lines: &mut [SpiceLine], scale: f64, reference: bool) -> Result<()> {
        if self.devices.is_empty() {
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
                _ if cmd.starts_with(['c', 'd', 'r']) => {
                    let Some(geometry) = self
                        .devices
                        .get(scopes.last().unwrap())
                        .and_then(|map| map.get(cmd))
                    else {
                        continue;
                    };
                    match geometry {
                        Geometry::R(g) => {
                            let r = g
                                .resistance(scale, self.resistor_offsets_per_side)
                                .map_err(|e| located(line, format!("{cmd}: {e}")))?;
                            write!(line.text, " {r:e}")?;
                        }
                        Geometry::C(g) => g.finish(line, scale, reference)?,
                        Geometry::D(g) => g.finish(line, scale)?,
                    }
                }
                _ => (),
            }
        }
        Ok(())
    }
}
