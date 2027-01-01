//! Apply the final deck scale to passive devices and rectangular junctions.
use super::*;

// Only the nominal expression belongs to the sweep. After removing any
// model and modifiers, it must still be one complete operand.
pub(super) fn stepped_value<'a>(nominal: &'a str, step: Option<&'a str>) -> Result<&'a str> {
    if let Some(value) = step {
        Expr::check_syntax(nominal)?;
        Ok(value)
    } else {
        Ok(nominal)
    }
}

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
    pub(super) noise: BTreeMap<String, resistor::Noise>,
    pub(super) passive_tc: BTreeMap<String, f64>,
    pub(super) resistor_nominals: BTreeMap<String, (f64, f64)>,
    pub(super) capacitor_nominals: BTreeMap<String, (f64, f64)>,
    devices: BTreeMap<String, BTreeMap<String, Geometry>>,
    pub(super) warnings: BTreeSet<String>,
    pub(super) legacy_resistor_offsets: bool,
}

pub(super) enum Binding {
    Geometry(String),
    Resistance { law: String, factor: f64 },
}

enum Geometry {
    C(capacitor::Geometry),
    D(diode::Rectangle),
    R(resistor::Geometry, Option<(String, f64)>),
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
        device: &SpiceLine,
        fields: &[&str],
        frames: &[Frame<'_, '_>],
        (seed, instance_key): (DrawKey, DrawKey),
        (ic, stepped): (Option<f64>, Option<&str>),
        ngspice: bool,
    ) -> Result<Option<Binding>> {
        let name = lowercase(split(&device.text).0);
        let cmd = name.as_ref();
        let (pos, mut params) = instance::device_fields(fields)?;
        let resistor = cmd.starts_with('r');
        let expected = if resistor { "R" } else { "C" };
        let lookup_model = |name: &str| {
            let (frame, line) = frames
                .iter()
                .rev()
                .find_map(|f| f.declarations.get(name).map(|l| (f, l)))?;
            let (kind, fields) = model_parts(split(&line.text).1);
            (model_kind(kind) == Some(expected)).then_some((frame, line, fields))
        };
        let (p, n, name, declaration) = match pos.as_slice() {
            [p, n, name] => (p, n, name, lookup_model(name)),
            // Resolve the model before evaluating the other field in the
            // instance scope. Both R ... value model and R ... model value
            // are legal, including when the value is a braced expression.
            [p, n, a, b] if resistor => {
                let (name, nominal, declaration) = match lookup_model(b) {
                    Some(model) => (b, a, Some(model)),
                    None => (a, b, lookup_model(a)),
                };
                if params.iter().any(|(k, _)| k == "r") {
                    return Err(format!("expected one r value on {cmd}").into());
                }
                params.push(("r".into(), nominal.clone()));
                (p, n, name, declaration)
            }
            _ => return Ok(None),
        };
        let Some((frame, line, fields)) = declaration else {
            return Ok(None);
        };
        // Both positional and named resistance values are now an instance
        // parameter. Replace only that nominal, before applying model factors.
        // An explicit capacitance was already specialized by instance_override.
        if let Some(value) = stepped {
            let Some((_, r)) = params.iter_mut().find(|(k, _)| resistor && k == "r") else {
                return Err(format!("cannot .step geometry-derived value of {cmd}").into());
            };
            Expr::check_syntax(r)?;
            value.clone_into(r);
        }
        // Model expressions and statistical draws belong to the declaration.
        let mut model = Env::new();
        let key = seed.named(&frame.scope.path).named(name);
        let mut ignored = Vec::new();
        let mut assignments = Vec::new();
        visit_model_params(fields, |field, expr| {
            assignments.push((field.to_ascii_lowercase(), expr.join(" ")));
            Ok(())
        })
        .map_err(|e| located(line, e))?;
        if resistor && zams_solve::ResistorGeometry::select(&mut assignments) {
            let warning = located(
                line,
                format!(
                    ".model {name}: {}",
                    zams_solve::ResistorGeometry::DL_WARNING
                ),
            );
            self.warnings.insert(warning);
        }
        assignments
            .into_iter()
            .try_for_each(|(field, expr)| -> Result<()> {
                if resistor && resistor::VOLTAGE_COEFFICIENTS.contains(&field.as_str()) {
                    // ngspice does not evaluate these SKY130 model extensions.
                    ignored.push(field);
                    return Ok(());
                }
                let kind = if resistor { "r" } else { "c" };
                let Some((field, ty)) = zams_solve::passive_parameter(kind, &field) else {
                    // Unknown operands remain on the declaration, never in the numeric environment.
                    return Ok(());
                };
                let x = frame
                    .scope
                    .value(zams_solve::ModelToken::lex(&expr).text(), key.named(field))?;
                let x = ty
                    .numeric(x)
                    .ok_or_else(|| format!("expected integer model parameter {field}, got {x}"))?;
                model.insert(field.into(), x);
                Ok(())
            })
            .map_err(|e| located(line, e))?;
        if !ignored.is_empty() {
            let warning = located(
                line,
                format!(
                    ".model {name} ignoring unsupported resistor voltage coefficients {}",
                    ignored.join(", ")
                ),
            );
            self.warnings.insert(warning);
        }

        let scope = frames.last().unwrap().scope;
        let mut instance = Env::new();
        let mut law = None;
        for (field, expr) in params {
            let field = match field.as_str() {
                "tc1r" if resistor => "tc1",
                "tc2r" if resistor => "tc2",
                "r" if resistor => "r",
                "noisy" if resistor => {
                    let value = scope.value(&expr, instance_key.named("noisy"))?;
                    binary_flag(value)?;
                    model.insert("isnoisy".into(), value);
                    continue;
                }
                k @ ("l" | "w" | "scale" | "m" | "tc1" | "tc2") => k,
                _ => {
                    return Err(format!(
                        "unsupported {cmd} parameter {field}{}",
                        if field.starts_with('$') {
                            "; use .dspf_include for DSPF"
                        } else {
                            ""
                        }
                    )
                    .into())
                }
            };
            if field == "r" && behavioral_resistance(&expr) {
                law = Some(expr);
                continue;
            }
            let x = scope.value(&expr, instance_key.named(field))?;
            instance.insert(field.into(), x);
        }
        // A model inherits TNOM where it is declared, even when the
        // instance supplies its own geometry or temperature coefficients.
        let temp = lookup(&frames[0].scope.env, "temper")?
            - model.get("tnom").copied().unwrap_or(frame.scope.tnom);
        let tc = |k| {
            instance
                .get(k)
                .or_else(|| model.get(k))
                .copied()
                .unwrap_or(0.)
        };
        let factor = 1. + temp * (tc("tc1") + temp * tc("tc2"));
        if tc("tc1") != 0. || tc("tc2") != 0. {
            self.passive_tc.insert(
                scope.name(cmd),
                (tc("tc1") + 2. * temp * tc("tc2")) / factor,
            );
        }
        let scale = *instance.get("scale").unwrap_or(&1.);
        let m = *instance.get("m").unwrap_or(&1.);
        instance_key.audit_copies(&scope.name(cmd), m);
        for (field, x) in [("scale", scale), ("temperature factor", factor)] {
            if !x.is_finite() || x <= 0. {
                return Err(format!("{cmd}: {field} must be finite and positive").into());
            }
        }
        // Native hierarchy applies the enclosing copies after geometry
        // binding. The ngspice reference has no implicit X multiplier.
        let copies = if ngspice { scope.multiplier } else { 1. };
        let geometry = if resistor {
            if m <= 0. {
                return Err(format!("{cmd}: m must be positive").into());
            }
            if let Some(noise) =
                resistor::Noise::bind(&model, &instance, m * scope.multiplier, device)
            {
                self.noise.insert(scope.name(cmd), noise);
            }
            if let Some(law) = law {
                return Ok(Some(Binding::Resistance {
                    law,
                    factor: factor * scale / m,
                }));
            }
            let multiplier = factor * scale / m;
            let geometry = resistor::Geometry::bind(cmd, &model, &instance, multiplier / copies)?;
            // Sheet resistance needs the final deck scale and offset convention.
            let axis = (multiplier != 1. || scope.multiplier != 1.)
                .then(|| (scope.name(cmd), multiplier / scope.multiplier));
            Geometry::R(geometry, axis)
        } else {
            if m < 0. {
                return Err(format!("{cmd}: m must be nonnegative").into());
            }
            let multiplier = factor * scale * m;
            if let Some(&nominal) = model.get("cap") {
                let total = multiplier * scope.multiplier;
                if total != 1. {
                    self.capacitor_nominals
                        .insert(scope.name(cmd), (nominal, total));
                }
            }
            Geometry::C(capacitor::Geometry::bind(
                cmd,
                name,
                &model,
                &instance,
                multiplier * copies,
                ic,
            )?)
        };
        self.devices
            .entry(scope.definition.clone())
            .or_default()
            .insert(cmd.into(), geometry);
        Ok(Some(Binding::Geometry(format!("{cmd} {p} {n}"))))
    }

    pub fn finish(&mut self, lines: &mut [SpiceLine], scale: f64, reference: bool) -> Result<()> {
        let devices = std::mem::take(&mut self.devices);
        if devices.is_empty() {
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
                    let Some(geometry) = devices
                        .get(scopes.last().unwrap())
                        .and_then(|map| map.get(cmd))
                    else {
                        continue;
                    };
                    match geometry {
                        Geometry::R(g, axis) => {
                            let (r, nominal) = g
                                .resistance(scale, self.legacy_resistor_offsets)
                                .map_err(|e| located(line, format!("{cmd}: {e}")))?;
                            if let Some((name, factor)) = axis {
                                self.resistor_nominals
                                    .insert(name.clone(), (nominal, *factor));
                            }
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
