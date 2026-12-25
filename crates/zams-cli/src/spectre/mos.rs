use crate::{
    devices::{Extra, SpectreMos1},
    expr::scalar,
    Result,
};
use zams_solve::{ModelCard, Mos1, MosType, SpiceElement, GROUND};

#[derive(Clone, Copy)]
pub(super) struct Scale {
    length: f64,
    temp: f64,
    tnom: f64,
}

impl PartialEq<f64> for Scale {
    fn eq(&self, length: &f64) -> bool {
        self.length == *length
    }
}

pub(super) fn scale(deck: &zams_solve::SpiceDeck) -> Result<Scale> {
    let scale = deck.options.get("scale").map_or(Ok(1.), |s| scalar(s))?;
    if !scale.is_finite() || scale <= 0. {
        return Err("scale must be finite and positive".into());
    }
    Ok(Scale {
        length: scale,
        temp: deck.options.get("temp").map_or(Ok(27.), |s| scalar(s))?,
        tnom: deck.options.get("tnom").map_or(Ok(27.), |s| scalar(s))?,
    })
}

pub(super) fn device(
    e: &SpiceElement,
    card: &ModelCard,
    gmin: Option<&str>,
    options: Scale,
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
    let mut m = Mos1::level1(kind, [GROUND; 4]);
    if let Some((name, _)) = card.strings.first() {
        return Err(format!("invalid MOS1 parameter {name}").into());
    }
    if let Some(value) = gmin {
        m.gmin = scalar(value)?;
    }
    let mut threshold = None;
    let mut cj = 0.;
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
            "cj" if x.is_finite() && *x >= 0. => cj = *x,
            "cj" => return Err("invalid MOS1 cj".into()),
            "mj" => m.mj = *x,
            "pb" => m.pb = *x,
            "gmin" => m.gmin = *x,
            _ => return Err(format!("unsupported MOS1 model parameter {key}").into()),
        }
    }
    let scale = options.length;
    // Match the multiplication order of the CLI's SPICE scale_geometry.
    let area_scale = scale * scale;
    let mut multiplier = None;
    for pair in e.args[1..].as_chunks::<2>().0 {
        let v = scalar(&pair[1])?;
        match pair[0].as_str() {
            "w" => m.w = v * scale,
            "l" => m.l = v * scale,
            "ad" => m.ad = v * area_scale,
            "as" => m.asrc = v * area_scale,
            "m" | "$mfactor" => {
                if multiplier.replace(v).is_some() {
                    return Err("duplicate MOS1 instance multiplier".into());
                }
            }
            k => return Err(format!("unsupported MOS1 instance parameter {k}").into()),
        }
    }
    let mut junctions = [0.; 2];
    if cj != 0. {
        let [drain, _, source, bulk] = pins;
        // Keep the intrinsic stamp (including device reports and sensitivities)
        // when one capacitance describes every active diffusion.
        if drain == bulk {
            m.cj = cj * m.asrc;
        } else if source == bulk || m.ad == m.asrc {
            m.cj = cj * m.ad;
        } else {
            junctions = [cj * m.ad, cj * m.asrc];
        }
    }
    let multiplier = multiplier.unwrap_or(1.);
    let stamp_kp = if junctions == [0.; 2] {
        // Preserve the original single-device binding for common junctions.
        m.isat *= multiplier;
        m.js *= multiplier;
        m.cox *= multiplier;
        m.cgso *= multiplier;
        m.cgdo *= multiplier;
        m.cgbo *= multiplier;
        m.cj *= multiplier;
        m.kp * multiplier
    } else {
        // SPICE multiplies the completed per-copy channel and junction stamps.
        m.multiplier = multiplier;
        m.kp
    };
    m.kp *= multiplier;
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
    // SPICE corrects each per-copy capacitance after applying the area.
    let nominal = m.tnom.unwrap_or(options.tnom);
    let pb = m.pb;
    for cap in &mut junctions {
        if *cap == 0. {
            continue;
        }
        let junction = Mos1 {
            cj: *cap,
            pb,
            tnom: Some(nominal),
            ..m.clone()
        }
        .at_temperature(options.temp);
        if junction.cj == 0. {
            return Err(format!("invalid MOS1 junction capacitance for {}", e.name).into());
        }
        *cap = junction.cj;
        m.pb = junction.pb;
    }
    Ok(Extra::Mos1(
        pins.clone(),
        Box::new(SpectreMos1 {
            model: m,
            stamp_kp,
            junctions,
        }),
        e.name.clone(),
        e.args[0].clone(),
    ))
}

#[cfg(test)]
mod tests {
    use crate::{deck::load_deck, Result, Scratch};
    use zams_solve::{linear::Backend, Circuit, Complex64};

    fn circuit(text: &str) -> Result<Circuit> {
        let dir = Scratch::new()?;
        let path = dir.0.join("mos.sp");
        std::fs::write(&path, text)?;
        load_deck(&path, &Default::default())?.circuit()
    }

    #[test]
    fn spectre_mos1_dc_and_unloaded_gate_match_spice() -> Result<()> {
        for (model, current) in [("vto=1 kp=100u", 500e-6), ("", 400e-6)] {
            let spectre = circuit(&format!(
                "simulator lang=spectre
                 Vd (d 0) vsource dc=5
                 Vin (in 0) vsource dc=2 mag=1
                 R1 (in g) resistor r=1M
                 M1 (d g 0 0) nm w=10u l=1u
                 model nm mos1 type=n {model}"
            ))?;
            let spice = circuit(&format!(
                "* Level one
                 Vd d 0 5
                 Vin in 0 DC 2 AC 1
                 R1 in g 1meg
                 M1 d g 0 0 nm w=10u l=1u
                 .model nm nmos level=1 {model}"
            ))?;
            let measure = |c: &Circuit| -> Result<_> {
                let vd = c.branch("vd").unwrap().0;
                let g = c.node("g").unwrap().0;
                let sweep = c.dc_sweep_values("vd", &[2., 3., 4., 5.], &Backend::Auto)?;
                let mut currents = vec![];
                for p in sweep {
                    // The saturated channel is flat. Only IS and GMIN add leakage.
                    let expected = -(current + 1e-14 + p.value * 1e-12);
                    assert!((p.x[vd] - expected).abs() < 1e-17, "{:?}", p.x);
                    currents.push(p.x[vd]);
                }
                let gate = c.map_ac_frequencies(&[1e7], None, 1, &Backend::Auto, |p| p.x[g])?;
                assert_eq!(gate[0], Complex64::new(1., 0.));
                Ok((currents, gate))
            };
            assert_eq!(measure(&spectre)?, measure(&spice)?);
        }
        Ok(())
    }

    #[test]
    fn spectre_mos1_junction_pole_matches_spice() -> Result<()> {
        let response = |c: Circuit| -> Result<_> {
            let d = c.node("d").unwrap().0;
            Ok(c.map_ac_frequencies(&[1e3, 159_154_943.], None, 1, &Backend::Auto, |p| p.x[d])?)
        };
        for (pins, geometry) in [
            ("d 0 0 0", "ad=10p as=10p"),
            ("d 0 0 0", "ad=10p as=20p m=3"),
            ("0 0 d 0", "ad=10p as=20p m=3"),
            ("d 0 0 0", "as=10p"),
            ("0 0 d 0", "ad=10p"),
            ("d 0 0 0", ""),
        ] {
            let spectre = circuit(&format!(
                "simulator lang=spectre
                 Vin (in 0) vsource dc=0 mag=1
                 R1 (in d) resistor r=1M
                 M1 ({pins}) nm w=10u l=1u {geometry}
                 model nm mos1 type=n vto=1 kp=100u cj=1e-4"
            ))?;
            let spice = circuit(&format!(
                "* Level one
                 Vin in 0 DC 0 AC 1
                 R1 in d 1meg
                 M1 {pins} nm w=10u l=1u {geometry}
                 .model nm nmos level=1 vto=1 kp=100u cj=1e-4"
            ))?;
            let ac = response(spectre)?;
            assert_eq!(ac, response(spice)?, "{pins} {geometry}");
            if geometry == "ad=10p as=10p" {
                // 1 MΩ and 1 fF put the pole at 1 / (2π ns).
                assert!((ac[0].re - 0.9999986).abs() < 1e-7);
                assert!((ac[1].re - 0.5).abs() < 1e-6);
                assert!((ac[1].im + 0.5).abs() < 1e-6);
            }
        }
        Ok(())
    }
}
