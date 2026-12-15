//! Bind a SPICE M card to a level-one model lowered by the Spectre reader.
use super::{error, instance_values, ModelCard, Result};
use crate::{device::positive_parameter, DeviceEval, Mos1, MosType, Node};

impl ModelCard {
    pub(super) fn mos1(
        &self,
        terminals: &[Node],
        args: &[&str],
        gmin: f64,
        scale: f64,
    ) -> Result<Mos1> {
        let &[d, g, s, b] = terminals else {
            return Err(error("MOS1 requires four terminals (D G S B)"));
        };
        let kind = if self.model_type == "__cli_pmos1" {
            MosType::Pmos
        } else {
            MosType::Nmos
        };
        let mut m = Mos1::new(kind, d, g, s, b);
        m.gmin = gmin;
        if let Some((key, _)) = self.strings.first() {
            return Err(error(format!("invalid MOS1 parameter {key}")));
        }
        let mut threshold = None;
        for (key, v) in &self.numeric {
            let (key, v) = (key.as_str(), *v);
            match key {
                "vto" | "vt0" | "vth" => {
                    if threshold.replace(key).is_some() {
                        return Err(error("conflicting MOS1 threshold parameters"));
                    }
                    // VTO is signed, VTH is already polarity normalized.
                    m.vth = if kind == MosType::Pmos && key != "vth" {
                        -v
                    } else {
                        v
                    };
                }
                "kp" => m.kp = v,
                "tnom" => m.tnom = Some(v),
                "phi" => m.phi = v,
                "gamma" => m.gamma = v,
                "is" => m.isat = v,
                "js" => m.js = v,
                "tox" if v > 0. && self.value("cox").is_none() => m.cox = 3.9 * 8.854214871e-12 / v,
                "tox" => {
                    return Err(error(
                        "MOS1 tox must be positive and cannot be combined with cox",
                    ))
                }
                "lambda" => m.lambda = v,
                "cox" => m.cox = v,
                "cgso" => m.cgso = v,
                "cgdo" => m.cgdo = v,
                "cgbo" => m.cgbo = v,
                "cj" => m.cj = v,
                "mj" => m.mj = v,
                "pb" => m.pb = v,
                "gmin" => m.gmin = v,
                _ => return Err(error(format!("unsupported MOS1 model parameter {key}"))),
            }
        }
        let params = instance_values(args, &["w", "l", "ad", "as", "m", "$mfactor"])?;
        if params.contains_key("m") && params.contains_key("$mfactor") {
            return Err(error("duplicate MOS1 instance multiplier"));
        }
        let copies = params
            .get("m")
            .or_else(|| params.get("$mfactor"))
            .copied()
            .unwrap_or(1.);
        positive_parameter("MOS1 multiplier", "m", copies)?;
        positive_parameter("MOS1", "scale", scale)?;
        if let Some(w) = params.get("w") {
            m.w = w * scale;
        }
        if let Some(l) = params.get("l") {
            m.l = l * scale;
        }
        m.validate_parameters()?;
        m.ad = params.get("ad").copied().unwrap_or(0.) * scale * scale;
        m.asrc = params.get("as").copied().unwrap_or(0.) * scale * scale;
        // Parallel copies add channel current, charge and leakage.
        for value in [
            &mut m.kp,
            &mut m.isat,
            &mut m.js,
            &mut m.cox,
            &mut m.cgso,
            &mut m.cgdo,
            &mut m.cgbo,
            &mut m.cj,
            &mut m.gmin,
        ] {
            *value *= copies;
        }
        if [m.pb, m.phi].iter().any(|v| !v.is_finite() || *v <= 0.)
            || m.tnom.is_some_and(|t| t <= -273.15)
            || [
                m.gamma, m.isat, m.js, m.ad, m.asrc, m.kp, m.cox, m.cgso, m.cgdo, m.cgbo, m.cj,
                m.gmin,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(error("invalid MOS1 parameters"));
        }
        Ok(m)
    }
}

#[cfg(test)]
mod tests {
    use crate::{linear::Backend, parse_netlist, Result};

    #[test]
    fn mos1_rejects_negative_cold_junction_capacitance() -> Result<()> {
        let deck = |temp: i32, pb: f64| {
            parse_netlist(&format!(
                "simulator lang=spectre
                 opts options temp={temp} tnom=27
                 model dut mos1 cj=1p pb={pb} mj=0.5 cox=0 cgdo=0 cgso=0 cgbo=0
                 M1 (d 0 s 0) dut
                 simulator lang=spice
                 Vd d 0 0.5 ac 1
                 Vs s 0 0"
            ))
        };
        // The nominal CJ is positive, but the temperature factor is negative.
        deck(27, 0.1)?;
        let err = deck(-40, 0.1).expect_err("negative scaled CJ must fail at build");
        assert!(
            err.to_string().contains("MOS1 junction capacitance"),
            "{err}"
        );

        let c = deck(-40, 0.8)?;
        let frequencies: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e3).collect();
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            let d = c.node("d").unwrap().0;
            let s = c.node("s").unwrap().0;
            let cap = c.ac_jacobians(0., &x)?.1;
            let q = c.charges(&x)?;
            assert!(cap.get(d, d) > 0. && cap.get(s, s) > 0. && q[d] > 0.);
            let junctions = [cap.get(d, d), cap.get(s, s), q[d], q[s]].map(f64::to_bits);
            let sweep = c.map_ac_frequencies(&frequencies, None, workers, &Backend::Auto, |p| {
                p.x.iter()
                    .map(|z| (z.re.to_bits(), z.im.to_bits()))
                    .collect::<Vec<_>>()
            })?;
            Ok((junctions, sweep))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn spectre_mos1_local_tnom_defaults_only_the_declared_model() -> Result<()> {
        let c = parse_netlist(
            "simulator lang=spectre
             opts options temp=60 tnom=27
             subckt cell (d)
             model local mos1 vto=0.5 kp=100u lambda=0 is=0 gmin=0
             model fixed mos1 vto=0.5 kp=100u lambda=0 is=0 gmin=0 tnom=27
             M1 (d d 0 0) local w=2u l=1u
             M2 (d d 0 0) fixed w=2u l=1u
             corner options tnom=60
             ends cell
             X1 (p) cell
             model outer mos1 vto=0.5 kp=100u lambda=0 is=0 gmin=0
             M3 (q q 0 0) outer w=2u l=1u
             Vp (p 0) vsource dc=1
             Vq (q 0) vsource dc=1",
        )?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            let local = x[c.branch("vp").unwrap().0] - x[c.branch("vq").unwrap().0];
            // At TEMP = TNOM, Id = (KP/2) (W/L) (Vgs - Vto)^2.
            assert!((local + 25e-6).abs() < 1e-14, "{local}");
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn spice_m_uses_spectre_mos1_in_both_polarities() -> Result<()> {
        for (polarity, sign) in [("n", 1.), ("p", -1.)] {
            let text = format!(
                "simulator lang=spectre
model local mos1 type={polarity} vto={} kp=100u lambda=0 is=0 gmin=0
simulator lang=spice
Vd d 0 {sign}
Vg g 0 {sign}
M1 d g 0 0 local W=2u L=1u m=3
.end",
                sign * 0.5
            );
            let run = |workers| -> Result<_> {
                let c = parse_netlist(&text)?;
                assert!(!c.traits().osdi);
                c.set_osdi_workers(workers);
                let x = c.dc(0., &Backend::Auto)?;
                let current = x[c.branch("vd").unwrap().0];
                assert!((current + sign * 75e-6).abs() < 1e-14, "{current}");
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }
}
