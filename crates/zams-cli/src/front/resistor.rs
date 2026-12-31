//! Lower a nominal or sheet resistor to one linear resistance in ohms.
use super::*;

// A sub-ohm series resistor amplifies the common-mode voltage in each
// of the two G*V terms. The HB roundoff allowance on those terms can
// exceed the entire load current. Use Vp - Vn = R*I instead, so the
// terminal KCL equations contain the branch current directly.
pub(super) fn hb_branch(
    text: &str,
    scope: &Scope,
    globals: &BTreeSet<String>,
    key: DrawKey,
) -> Option<Extra> {
    let fields = tokens(text).ok()?;
    let [cmd, p, n, r] = fields.as_slice() else {
        return None;
    };
    let r = scope.value(r, key).ok()? / scope.multiplier;
    if !(r > 0. && r < 1. && r.recip().is_finite()) {
        return None;
    }
    let [p, n] = [p, n].map(|pin| scope.node(pin, globals));
    if p == "0" || n == "0" || p == n {
        return None;
    }
    // A self-controlled CCVS gives exactly the resistor branch law.
    let name = format!(" hb {}", scope.name(cmd));
    Some(Extra::Linear {
        control: crate::devices::Control::Current(name.clone()),
        name,
        p,
        n,
        voltage: true,
        gain: r,
    })
}

pub(super) const VOLTAGE_COEFFICIENTS: [&str; 4] = ["p2", "q2", "p3", "q3"];
const NOISE_FIELDS: [&str; 6] = ["af", "kf", "ef", "noise", "sw_et", "isnoisy"];

pub(super) fn model_field(field: &str) -> Result<&str> {
    Ok(match field {
        "tc1r" => "tc1",
        "tc2r" => "tc2",
        "tref" => "tnom",
        "narrow" | "short" => field,
        "dlr" => "dl",
        "w" => "defw",
        "r" => "res",
        "noisy" => "isnoisy",
        "rsh" | "res" | "dw" | "dl" | "defw" | "tc1" | "tc2" | "tnom" => field,
        _ if NOISE_FIELDS.contains(&field) || VOLTAGE_COEFFICIENTS.contains(&field) => field,
        _ => return Err(format!("unsupported resistor model parameter {field}").into()),
    })
}

// Retain the drawn dimensions until the final scale and offset convention
// are known, including for a behavioral R with explicit L and W.
pub(super) struct Noise {
    model: Env,
    length: Option<f64>,
    width: Option<f64>,
    copies: f64,
    origin: Option<SourceLine>,
}

impl Noise {
    pub fn disabled(copies: f64, device: &SpiceLine) -> Self {
        Self {
            model: Env::from([("isnoisy".into(), 0.)]),
            length: None,
            width: None,
            copies,
            origin: device.source.clone(),
        }
    }

    pub fn bind(model: &Env, instance: &Env, copies: f64, device: &SpiceLine) -> Option<Self> {
        NOISE_FIELDS
            .iter()
            .any(|k| model.contains_key(*k))
            .then(|| Self {
                model: model.clone(),
                length: instance.get("l").copied(),
                width: instance.get("w").copied(),
                copies,
                origin: device.source.clone(),
            })
    }

    pub fn resolve(&self, scale: f64, per_side: bool) -> Result<Option<zams_solve::ResistorNoise>> {
        let model = &self.model;
        let (l, w) = if self.length.is_some() || self.width.is_some() {
            (
                self.length.map_or(10e-6, |x| x * scale)
                    - Offset::bind(model, "short", "dl").total(per_side),
                self.width
                    .map_or(*model.get("defw").unwrap_or(&10e-6), |x| x * scale)
                    - Offset::bind(model, "narrow", "dw").total(per_side),
            )
        } else {
            (1., 1.)
        };
        zams_solve::ResistorNoise::from_model(|k| model.get(k).copied(), l, w, self.copies)
            .map_err(|e| located_at(self.origin.as_ref(), e).into())
    }
}

// SPICE narrow/short apply at each edge. Only the deck's dw/dl
// convention depends on the final res2dw option.
pub(super) enum Offset {
    PerSide(f64),
    Deck(f64),
}

impl Offset {
    fn bind(model: &Env, edge: &str, deck: &str) -> Self {
        match model.get(edge) {
            Some(&x) => Self::PerSide(x),
            None => Self::Deck(*model.get(deck).unwrap_or(&0.)),
        }
    }

    fn total(&self, per_side: bool) -> f64 {
        match *self {
            Self::Deck(x) if !per_side => x,
            Self::Deck(x) | Self::PerSide(x) => 2. * x,
        }
    }
}

pub(super) enum Geometry {
    Fixed {
        nominal: f64,
        multiplier: f64,
    },
    Sheet {
        ohms_per_square: f64,
        multiplier: f64,
        length: f64,
        width: Option<f64>,
        default_width: f64,
        dl: Offset,
        dw: Offset,
    },
}

impl Geometry {
    pub fn bind(cmd: &str, model: &Env, instance: &Env, multiplier: f64) -> Result<Self> {
        if let Some(r) = instance.get("r").or_else(|| {
            model.get("res").filter(|_| {
                model.get("rsh").copied().unwrap_or(0.) == 0. || !instance.contains_key("l")
            })
        }) {
            return Ok(Self::Fixed {
                nominal: *r,
                multiplier,
            });
        }
        let rsh = model
            .get("rsh")
            .ok_or_else(|| format!("{cmd}: missing r, res or rsh"))?;
        let length = *instance
            .get("l")
            .ok_or_else(|| format!("{cmd}: sheet resistance requires l"))?;
        let width = instance.get("w").copied();
        let default_width = *model.get("defw").unwrap_or(&10e-6);
        if length <= 0. || width.unwrap_or(default_width) <= 0. {
            return Err(format!("{cmd}: drawn length and width must be positive").into());
        }
        Ok(Self::Sheet {
            ohms_per_square: *rsh,
            multiplier,
            length,
            width,
            default_width,
            dl: Offset::bind(model, "short", "dl"),
            dw: Offset::bind(model, "narrow", "dw"),
        })
    }

    // Return the stamped resistance and the nominal resistance of one copy.
    pub fn resistance(&self, scale: f64, per_side: bool) -> Result<(f64, f64)> {
        let (r, nominal) = match *self {
            Self::Fixed {
                nominal,
                multiplier,
            } => (nominal * multiplier, nominal),
            Self::Sheet {
                ohms_per_square,
                multiplier,
                length,
                width,
                default_width,
                ref dl,
                ref dw,
            } => {
                // Only drawn dimensions are in deck units. Model offsets and
                // the model's default width are already in metres.
                let l = length * scale - dl.total(per_side);
                let w = width.map_or(default_width, |drawn| drawn * scale) - dw.total(per_side);
                for (field, x) in [("effective length", l), ("effective width", w)] {
                    if !x.is_finite() || x <= 0. {
                        return Err(format!("{field} must be finite and positive").into());
                    }
                }
                let squares = l / w;
                (
                    ohms_per_square * multiplier * squares,
                    ohms_per_square * squares,
                )
            }
        };
        if !r.is_finite() || r <= 0. {
            return Err("model resistance must be finite and positive".into());
        }
        Ok((r, nominal))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn noise_metadata_survives_fixed_and_sheet_binding() -> Result<()> {
        for (model, fields) in [("RES=200", ""), ("RSH=100", "l=4 w=2")] {
            let dir = crate::Scratch::new()?;
            let path = dir.0.join("resistor.sp");
            std::fs::write(&path, format!(
                "noise test\n.model film R({model} af=1 kf=1e-25 noise=-1)\nV1 a 0 AC 1\nR1 a 0 film {fields} m=2\n.end"
            ))?;
            for analysis in ["dc", "tran", "noise", "pnoise"] {
                let cards = Cards::load_for_analysis(&path, false, Some(analysis), false, None)?;
                let result = Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new());
                let deck = result?.0;
                assert_eq!(crate::expr::scalar(&deck.elements()[1].args[0])?, 100.);
            }
        }
        Ok(())
    }

    #[test]
    fn noise_cards_reject_each_nonzero_resistor_coefficient() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("resistor.sp");
        for (analysis, model, instance) in [
            (".noise V(a) V1 lin 1 1k 1k", "RES=200", ""),
            (".pnoise V(a) lin 1 1k 1k", "RSH=100", "l=4 w=2"),
        ] {
            let load = |params: &str| -> Result<SpiceDeck> {
                std::fs::write(&path, format!(
                    "noise test\n.param z=0\n.model film R({model} {params})\nV1 a 0 AC 1\nR1 a 0 film {instance}\n{analysis}\n.end"
                ))?;
                let cards = Cards::load_for_analysis(
                    &path,
                    false,
                    Some(split(analysis).0.trim_start_matches('.')),
                    false,
                    None,
                )?;
                Ok(Template::new(&cards, 0)?
                    .elaborate(0, &mut BTreeSet::new())?
                    .0)
            };
            let deck = load("AF={z} Kf=0 NOISE=-0")?;
            assert_eq!(crate::expr::scalar(&deck.elements()[1].args[0])?, 200.);
            for params in ["AF={1+z}", "Noise=-1", "AF=1.79 noise=1 kf=0"] {
                load(params)?;
            }
            load("KF=1e-25")?;
            let err = load("KF=-1e-25").unwrap_err().to_string();
            assert!(
                err.contains("resistor.sp:5:") && err.contains("KF") && err.contains("noise"),
                "{err}"
            );
        }
        Ok(())
    }
}
