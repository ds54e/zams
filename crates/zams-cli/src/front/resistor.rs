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

const NOISE_FIELDS: [&str; 3] = ["af", "kf", "noise"];

pub(super) fn model_field(field: &str) -> Result<&str> {
    Ok(match field {
        "tc1r" => "tc1",
        "tc2r" => "tc2",
        "tref" => "tnom",
        "narrow" => "dw",
        "short" | "dlr" => "dl",
        "w" => "defw",
        "r" => "res",
        "rsh" | "res" | "dw" | "dl" | "defw" | "tc1" | "tc2" | "tnom" => field,
        _ if NOISE_FIELDS.contains(&field) => field,
        _ => return Err(format!("unsupported resistor model parameter {field}").into()),
    })
}

pub(super) struct Geometry {
    nominal: Nominal,
    noise: [f64; NOISE_FIELDS.len()],
}

enum Nominal {
    Fixed(f64),
    Sheet {
        ohms_per_square: f64,
        length: f64,
        width: Option<f64>,
        default_width: f64,
        dl: f64,
        dw: f64,
    },
}

impl Geometry {
    pub fn bind(cmd: &str, model: &Env, instance: &Env, multiplier: f64) -> Result<Self> {
        Ok(Self {
            nominal: Nominal::bind(cmd, model, instance, multiplier)?,
            noise: NOISE_FIELDS.map(|key| model.get(key).copied().unwrap_or_default()),
        })
    }

    pub fn resistance(&self, scale: f64, per_side: bool) -> Result<f64> {
        // The CLI runs one command per process. The passive lowering API
        // supplies no analysis context, so commands that might select noise
        // (including HB with an implicit readout) must fail closed.
        static COMMAND: std::sync::LazyLock<Option<String>> =
            std::sync::LazyLock::new(|| std::env::args_os().nth(1)?.into_string().ok());
        self.resistance_for(scale, per_side, COMMAND.as_deref())
    }

    fn resistance_for(&self, scale: f64, per_side: bool, analysis: Option<&str>) -> Result<f64> {
        if !matches!(
            analysis,
            Some("op" | "dc" | "ac" | "tf" | "xf" | "pz" | "stb" | "gm-id" | "pss" | "pac")
        ) {
            for (key, x) in NOISE_FIELDS.into_iter().zip(self.noise) {
                if x != 0. {
                    return Err(format!(
                        "unsupported resistor model {key}={x:e} for noise analysis (.noise or pnoise)"
                    ).into());
                }
            }
        }
        self.nominal.resistance(scale, per_side)
    }
}

impl Nominal {
    fn bind(cmd: &str, model: &Env, instance: &Env, multiplier: f64) -> Result<Self> {
        if let Some(r) = instance.get("r").or_else(|| model.get("res")) {
            return Ok(Self::Fixed(r * multiplier));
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
            ohms_per_square: rsh * multiplier,
            length,
            width,
            default_width,
            dl: *model.get("dl").unwrap_or(&0.),
            dw: *model.get("dw").unwrap_or(&0.),
        })
    }

    fn resistance(&self, scale: f64, per_side: bool) -> Result<f64> {
        let r = match *self {
            Self::Fixed(r) => r,
            Self::Sheet {
                ohms_per_square,
                length,
                width,
                default_width,
                dl,
                dw,
            } => {
                // Only drawn dimensions are in deck units. Model offsets and
                // the model's default width are already in metres.
                let sides = if per_side { 2. } else { 1. };
                let l = length * scale - sides * dl;
                let w = width.map_or(default_width, |drawn| drawn * scale) - sides * dw;
                for (field, x) in [("effective length", l), ("effective width", w)] {
                    if !x.is_finite() || x <= 0. {
                        return Err(format!("{field} must be finite and positive").into());
                    }
                }
                ohms_per_square * (l / w)
            }
        };
        if !r.is_finite() || r <= 0. {
            return Err("model resistance must be finite and positive".into());
        }
        Ok(r)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn noise_metadata_survives_fixed_and_sheet_binding() -> Result<()> {
        for (field, value) in [("res", 200.), ("rsh", 100.)] {
            let model = Env::from([
                (field.into(), value),
                ("af".into(), 1.),
                ("kf".into(), 1e-25),
                ("noise".into(), -1.),
            ]);
            let instance = Env::from([("l".into(), 4.), ("w".into(), 2.)]);
            let g = Geometry::bind("r1", &model, &instance, 0.5)?;
            assert_eq!(g.noise, [1., 1e-25, -1.]);
            assert_eq!(g.resistance_for(1., false, Some("dc"))?, 100.);
            for analysis in [Some("noise"), Some("pnoise"), Some("hb"), None] {
                assert!(g.resistance_for(1., false, analysis).is_err());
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
                let cards = Cards::load(&path)?;
                Ok(Template::new(&cards, 0)?
                    .elaborate(0, &mut BTreeSet::new())?
                    .0)
            };
            let deck = load("AF={z} Kf=0 NOISE=-0")?;
            assert_eq!(crate::expr::scalar(&deck.elements()[1].args[0])?, 200.);
            for (field, params) in [
                ("af", "AF={1+z}"),
                ("kf", "KF=1e-25"),
                ("noise", "Noise=-1"),
            ] {
                let err = load(params).unwrap_err().to_string();
                assert!(
                    err.contains("resistor.sp:5:")
                        && err.contains(&format!("{field}="))
                        && err.contains("noise"),
                    "{err}"
                );
            }
        }
        Ok(())
    }
}
