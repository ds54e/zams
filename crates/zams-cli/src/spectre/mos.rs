use crate::{devices::Extra, expr::scalar, Result};
use zams_solve::{ModelCard, Mos1, MosType, SpiceElement, GROUND};

pub(super) fn scale(deck: &zams_solve::SpiceDeck) -> Result<f64> {
    let scale = deck.options.get("scale").map_or(Ok(1.), |s| scalar(s))?;
    if !scale.is_finite() || scale <= 0. {
        return Err("scale must be finite and positive".into());
    }
    Ok(scale)
}

pub(super) fn device(
    e: &SpiceElement,
    card: &ModelCard,
    gmin: Option<&str>,
    scale: f64,
) -> Result<Extra> {
    let pins: &[String; 4] = e
        .nodes
        .as_slice()
        .try_into()
        .map_err(|_| "MOS1 requires four terminals (D G S B)")?;
    let kind = if card.model_type == "__cli_pmos1" {
        MosType::Pmos
    } else {
        MosType::Nmos
    };
    let mut m = Mos1::new(kind, GROUND, GROUND, GROUND, GROUND);
    if let Some((name, _)) = card.strings.first() {
        return Err(format!("invalid MOS1 parameter {name}").into());
    }
    if let Some(value) = gmin {
        m.gmin = scalar(value)?;
    }
    let mut threshold = None;
    for (key, x) in &card.numeric {
        match key.as_str() {
            "vto" | "vt0" | "vth" => {
                if let Some(previous) = threshold.replace(key) {
                    return Err(format!(
                        "conflicting MOS1 threshold parameters {previous} and {key}"
                    )
                    .into());
                }
                // vto is a signed gate-to-source voltage. vth uses the
                // device's polarity-normalized threshold convention.
                m.vth = match (key.as_str(), kind) {
                    ("vth", _) => *x,
                    (_, MosType::Pmos) => -*x,
                    (_, MosType::Nmos) => *x,
                };
            }
            "kp" => m.kp = *x,
            "tnom" => m.tnom = Some(*x),
            "phi" => m.phi = *x,
            "gamma" => m.gamma = *x,
            "is" => m.isat = *x,
            "js" => m.js = *x,
            "tox" if *x > 0. && !card.numeric.iter().any(|(key, _)| key == "cox") => {
                m.cox = 3.9 * 8.854214871e-12 / x
            }
            "tox" => return Err("MOS1 tox must be positive and cannot be combined with cox".into()),
            "lambda" => m.lambda = *x,
            "cox" => m.cox = *x,
            "xqc" => m.xqc = *x,
            "cgso" => m.cgso = *x,
            "cgdo" => m.cgdo = *x,
            "cgbo" => m.cgbo = *x,
            "cj" => m.cj = *x,
            "mj" => m.mj = *x,
            "pb" => m.pb = *x,
            "gmin" => m.gmin = *x,
            _ => return Err(format!("unsupported MOS1 model parameter {key}").into()),
        }
    }
    let mut multiplier = None;
    for pair in e.args[1..].as_chunks::<2>().0 {
        let v = scalar(&pair[1])?;
        match pair[0].as_str() {
            "w" => m.w = v * scale,
            "l" => m.l = v * scale,
            "ad" => m.ad = v * scale * scale,
            "as" => m.asrc = v * scale * scale,
            "m" | "$mfactor" => {
                if multiplier.replace(v).is_some() {
                    return Err("duplicate MOS1 instance multiplier".into());
                }
            }
            k => return Err(format!("unsupported MOS1 instance parameter {k}").into()),
        }
    }
    // Parallel instances add their channel current, charge and leakage.
    let multiplier = multiplier.unwrap_or(1.);
    m.kp *= multiplier;
    m.isat *= multiplier;
    m.js *= multiplier;
    m.cox *= multiplier;
    m.cgso *= multiplier;
    m.cgdo *= multiplier;
    m.cgbo *= multiplier;
    m.cj *= multiplier;
    if multiplier <= 0.
        || !m.w.is_finite()
        || !m.l.is_finite()
        || m.w <= 0.
        || m.l <= 0.
        || m.pb <= 0.
        || m.phi <= 0.
        || m.tnom.is_some_and(|t| t <= -273.15)
        || [
            m.gamma, m.isat, m.js, m.ad, m.asrc, m.kp, m.cox, m.cgso, m.cgdo, m.cgbo, m.cj, m.gmin,
        ]
        .iter()
        .any(|&v| !v.is_finite() || v < 0.)
    {
        return Err(format!("invalid MOS1 parameters for {}", e.name).into());
    }
    Ok(Extra::Mos1(
        pins.clone(),
        Box::new(m),
        e.name.clone(),
        e.args[0].clone(),
    ))
}
