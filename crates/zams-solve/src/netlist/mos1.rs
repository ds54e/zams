//! Bind explicit SPICE level-one cards and models lowered by the Spectre reader.
use super::{error, instance_values, ModelCard, Result};
use crate::detmath;
use crate::{device::positive_parameter, DeviceEval, Mos1, MosType, Node};

// Collect the setup values that are not stored on the intrinsic transistor
// during validation. Like ModelCard::value, keep the first occurrence of each.
#[derive(Default)]
struct Mos1Setup {
    spice: bool,
    has_kp: bool,
    delvto: Option<f64>,
    delvt0: Option<f64>,
    ld: Option<f64>,
    nsub: Option<f64>,
    tox: Option<f64>,
    rd: Option<f64>,
    rs: Option<f64>,
    rsh: Option<f64>,
    fc: Option<f64>,
    cj: Option<f64>,
    cjsw: Option<f64>,
    mjsw: Option<f64>,
    cbd: Option<f64>,
    cbs: Option<f64>,
}

impl ModelCard {
    pub(super) fn mos1_model(&mut self, pins: [Node; 4], gmin: f64) -> Result<Mos1> {
        let (m, setup) = self.mos1_parameters(pins, gmin)?;
        // Spectre transient sensitivity recovers M from the scaled KP and
        // the per-copy value on the bound card. SPICE needs KP to remain
        // absent when it can be derived from mobility and oxide thickness.
        if !setup.spice && !setup.has_kp {
            self.numeric.push(("kp".into(), m.kp));
        }
        Ok(m)
    }

    fn mos1_parameters(&self, pins: [Node; 4], gmin: f64) -> Result<(Mos1, Mos1Setup)> {
        let (kind, spice) = match self.model_type.as_str() {
            "nmos" => (MosType::Nmos, true),
            "pmos" => (MosType::Pmos, true),
            "__cli_nmos1" => (MosType::Nmos, false),
            "__cli_pmos1" => (MosType::Pmos, false),
            ty => return Err(error(format!("unsupported MOS1 model type {ty}"))),
        };
        let mut setup = Mos1Setup {
            spice,
            ..Default::default()
        };
        let mut m = Mos1::level1(kind, pins);
        m.gmin = gmin;
        if let Some((key, _)) = self.strings.first() {
            return Err(error(format!("invalid MOS1 parameter {key}")));
        }
        let mut threshold = None;
        for (key, v) in &self.numeric {
            let (key, v) = (key.as_str(), *v);
            let nonnegative = || {
                if !v.is_finite() || v < 0. {
                    return Err(error(format!("invalid MOS1 {key}")));
                }
                Ok(())
            };
            let store = |slot: &mut Option<f64>| -> Result<()> {
                nonnegative()?;
                slot.get_or_insert(v);
                Ok(())
            };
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
                "kp" => {
                    setup.has_kp = true;
                    m.kp = v;
                }
                // Applied after any oxide-derived threshold, with instance shifts.
                "delvto" => {
                    setup.delvto.get_or_insert(v);
                }
                "delvt0" => {
                    setup.delvt0.get_or_insert(v);
                }
                "kf" => m.kf = v,
                "af" if spice && v < 0. => return Err(error("invalid MOS1 af")),
                "af" => m.af = v,
                "nlev" if matches!(v, 0. | 1. | 2.) => m.nlev = v as u8,
                "nlev" => return Err(error("expected MOS1 NLEV 0, 1 or 2")),
                "tnom" => m.tnom = Some(v),
                "phi" => m.phi = v,
                "gamma" => m.gamma = v,
                "is" => m.isat = v,
                "js" => m.js = v,
                "tox" if v > 0. && self.value("cox").is_none() => {
                    setup.tox.get_or_insert(v);
                    m.cox = 3.9 * 8.854214871e-12 / v;
                }
                "tox" => {
                    return Err(error(
                        "MOS1 tox must be positive and cannot be combined with cox",
                    ))
                }
                "lambda" => m.lambda = v,
                "cox" => m.cox = v,
                "xqc" => m.xqc = v,
                "cgso" => m.cgso = v,
                "cgdo" => m.cgdo = v,
                "cgbo" => m.cgbo = v,
                "level" if spice && v == 1. => (),
                "fc" if spice && (0. ..1.).contains(&v) => {
                    setup.fc.get_or_insert(v);
                }
                "tpg" if spice && matches!(v, -1. | 0. | 1.) => (),
                // ngspice level 1 ignores WD, including its sign.
                "wd" if spice => (),
                "cj" => store(&mut setup.cj)?,
                "cjsw" if spice => store(&mut setup.cjsw)?,
                "cbd" if spice => store(&mut setup.cbd)?,
                "cbs" if spice => store(&mut setup.cbs)?,
                "mjsw" if spice => store(&mut setup.mjsw)?,
                "ld" if spice => store(&mut setup.ld)?,
                "rd" if spice => store(&mut setup.rd)?,
                "rs" if spice => store(&mut setup.rs)?,
                "rsh" if spice => store(&mut setup.rsh)?,
                "nsub" if spice => store(&mut setup.nsub)?,
                // XJ is accepted for compatibility. Level 1 has no depth correction.
                "xj" | "uo" | "u0" | "nss" if spice => nonnegative()?,
                "mj" => m.mj = v,
                "pb" => m.pb = v,
                "gmin" => m.gmin = v,
                _ => return Err(error(format!("unsupported MOS1 model parameter {key}"))),
            }
        }
        Ok((m, setup))
    }

    pub(super) fn stamp_mos1(
        &self,
        builder: &mut crate::CircuitBuilder,
        name: &str,
        terminals: &[Node],
        args: &[&str],
        scale: f64,
        meyer: bool,
    ) -> Result<()> {
        let &[d, g, s, b] = terminals else {
            return Err(error("MOS1 requires four terminals (D G S B)"));
        };
        let (mut m, setup) = self.mos1_parameters(
            [d, g, s, b],
            builder.gmin.unwrap_or(crate::CircuitBuilder::DEFAULT_GMIN),
        )?;
        let spice = setup.spice;
        let kind = m.kind;
        if spice {
            m.w = builder.defw.unwrap_or(m.w);
        }
        let params = instance_values(
            args,
            &[
                "w", "l", "ad", "as", "pd", "ps", "m", "$mfactor", "temp", "dtemp", "nrd", "nrs",
                "delvto", "delvt0",
            ],
        )?;
        let [w, l, ad, asrc, pd, ps, mult, mfactor, _, _, nrd, nrs, delvto, delvt0] = params.values;
        let temp = super::instance_temperature(&params, builder.temp_c.unwrap_or(27.))?;
        m.tnom = m.tnom.or(builder.tnom);
        if mult.is_some() && mfactor.is_some() {
            return Err(error("duplicate MOS1 instance multiplier"));
        }
        let copies = mult.or(mfactor).unwrap_or(1.);
        positive_parameter("MOS1 multiplier", "m", copies)?;
        positive_parameter("MOS1", "scale", scale)?;
        if let Some(w) = w {
            m.w = w * scale;
        }
        if let Some(l) = l {
            m.l = l * scale;
        }
        let mut oxide = crate::device::Oxide::default();
        if spice {
            // Selection uses drawn L. The channel and gate use effective L.
            m.l -= 2. * setup.ld.unwrap_or(0.);
            if let Some(nsub) = setup.nsub.filter(|_| m.cox > 0.) {
                const Q: f64 = 1.6021766208e-19;
                let t = m.tnom.unwrap_or(27.) + 273.15;
                if nsub <= 1.45e10 {
                    return Err(error("MOS1 nsub must exceed intrinsic carrier density"));
                }
                if self.value("phi").is_none() {
                    m.phi = (2. * 1.38064852e-23 / Q * t * detmath::log(nsub / 1.45e10)).max(0.1);
                }
                if self.value("gamma").is_none() {
                    oxide.derived_gamma = true;
                    m.gamma = detmath::sqrt(2. * 1.035943139907e-10 * Q * nsub * 1e6) / m.cox;
                }
                if ["vto", "vt0", "vth"]
                    .iter()
                    .all(|key| self.value(key).is_none())
                {
                    let sign = if kind == MosType::Nmos { 1. } else { -1. };
                    let eg = 1.16 - 7.02e-4 * t * t / (t + 1108.);
                    let gate = match self.get("tpg", 1.) {
                        0. => -0.05 - 0.5 * eg,
                        tpg => -sign * tpg * 0.5 * eg,
                    };
                    let offset = self.get("nss", 0.) * 1e4 * Q / m.cox;
                    oxide.threshold_slope = -sign * offset;
                    if oxide.derived_gamma {
                        oxide.threshold_slope += m.gamma * detmath::sqrt(m.phi);
                    }
                    m.vth = sign * (gate - offset) + 0.5 * m.phi + m.gamma * detmath::sqrt(m.phi);
                }
            }
            if !setup.has_kp && m.cox != 0. {
                let mobility = self.get("uo", self.get("u0", 600.));
                oxide.derived_kp = true;
                m.kp = mobility * 1e-4 * m.cox;
            }
        }
        for (model, instance) in [(setup.delvto, delvto), (setup.delvt0, delvt0)] {
            let delta = model.unwrap_or(0.) + instance.unwrap_or(0.);
            m.vth += if kind == MosType::Pmos { -delta } else { delta };
        }
        m.validate_parameters()?;
        m.ad = ad.unwrap_or(0.) * scale * scale;
        m.asrc = asrc.unwrap_or(0.) * scale * scale;
        m.multiplier = copies;
        if [m.pb, m.phi].iter().any(|v| !v.is_finite() || *v <= 0.)
            || m.tnom.is_some_and(|t| !t.is_finite() || t <= -273.15)
            || [
                m.gamma, m.isat, m.js, m.ad, m.asrc, m.kp, m.cox, m.cgso, m.cgdo, m.cgbo, m.cj,
                m.gmin,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(error("invalid MOS1 parameters"));
        }
        let mut gate = None;
        let mut series_count = 0;
        if spice {
            for (i, r, squares, count) in [(0, setup.rd, "nrd", nrd), (2, setup.rs, "nrs", nrs)] {
                let count = count.unwrap_or(1.);
                if count < 0. || !count.is_finite() {
                    return Err(error(format!("invalid MOS1 {squares}")));
                }
                let resistance = r.unwrap_or(setup.rsh.unwrap_or(0.) * count) / copies;
                if resistance > 0. {
                    let internal = builder.private_node();
                    builder.series_resistor(m.terminals[i], internal, resistance, temp + 273.15);
                    m.terminals[i] = internal;
                    series_count += 1;
                }
            }
            // Explicit COX is the Ward–Dutton extension used by charge sensitivities.
            if let Some(tox) = setup.tox.filter(|_| meyer) {
                // Meyer cards default to gate-referred flicker (AF on
                // frequency). An explicit NLEV always selects the noise law.
                if self.value("nlev").is_none() {
                    m.nlev = 2;
                }
                oxide.tox = tox;
                gate = Some(m.stamp_meyer(builder, temp, oxide)?);
            }
        } else if pd.is_some() || ps.is_some() {
            return Err(error("unsupported MOS1 perimeter parameter"));
        }

        // CJ is a density in both dialects. Keep charge on each physical
        // diffusion when the channel reverses. Only SPICE allows sidewalls
        // and explicit CBD/CBS overrides.
        let [d, _, s, _] = m.terminals;
        let mut junctions = [0; 2];
        let temperatures = (temp + 273.15, m.tnom.unwrap_or(27.) + 273.15);
        let fc = setup.fc.unwrap_or(0.5);
        let cj = setup.cj.unwrap_or(0.);
        for (i, (pin, area, perimeter, length, fixed)) in [
            (d, m.ad, "pd", pd, setup.cbd),
            (s, m.asrc, "ps", ps, setup.cbs),
        ]
        .into_iter()
        .enumerate()
        {
            let length = length.unwrap_or(0.) * scale;
            if !length.is_finite() || length < 0. {
                return Err(error(format!("invalid MOS1 {perimeter}")));
            }
            for (cap, grading) in [
                (fixed.unwrap_or(cj * area), m.mj),
                (setup.cjsw.unwrap_or(0.) * length, setup.mjsw.unwrap_or(0.5)),
            ] {
                if cap == 0. {
                    continue;
                }
                let nodes = if kind == MosType::Nmos {
                    [b, pin]
                } else {
                    [pin, b]
                };
                let charge = crate::device::DiodeCharge::mos_junction(
                    nodes,
                    copies,
                    cap,
                    m.pb,
                    grading,
                    fc,
                    temperatures,
                )
                .map_err(|e| error(format!("invalid MOS1 junction capacitance for {name}: {e}")))?;
                builder.register_diode_charge(charge);
                junctions[i] += 1;
            }
        }
        builder.named_mos1_at(name, m, temp, gate, series_count, junctions);
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use crate::{linear::Backend, parse_netlist, parse_spice_str, Result};

    #[test]
    fn spectre_mos1_card_retains_unit_kp_for_multiplier_sensitivity() -> Result<()> {
        let deck = parse_spice_str(
            "simulator lang=spectre
             model bare mos1 type=n
             model explicit mos1 type=p kp=55u
             simulator lang=spice
             .model derived nmos level=1 tox=10n",
            None,
        )?;
        assert_eq!(deck.models["bare"].value("kp"), Some(20e-6));
        assert_eq!(deck.models["explicit"].value("kp"), Some(55e-6));
        assert_eq!(deck.models["derived"].value("kp"), None);
        Ok(())
    }

    #[test]
    fn spectre_mos1_defaults_match_level_one_for_both_polarities() -> Result<()> {
        for (kind, sign) in [("n", 1.), ("p", -1.)] {
            let spectre = parse_netlist(&format!(
                "simulator lang=spectre
                 model dut mos1 type={kind}
                 M1 (d g 0 0) dut
                 Vd (d 0) vsource dc={}
                 Vg (g 0) vsource dc={}",
                sign * 5.,
                sign * 2.
            ))?;
            let spice = parse_netlist(&format!(
                "* Level one
                 .model dut {kind}mos level=1
                 M1 d g 0 0 dut
                 Vd d 0 {}
                 Vg g 0 {}",
                sign * 5.,
                sign * 2.
            ))?;
            let mos = spectre.mos1_instance("m1").unwrap();
            assert_eq!(mos, spice.mos1_instance("m1").unwrap());
            assert_eq!((mos.w, mos.l, mos.vth, mos.kp), (100e-6, 100e-6, 0., 20e-6));
            let x = spectre.dc(0., &Backend::Auto)?;
            assert_eq!(x, spice.dc(0., &Backend::Auto)?);
            assert!((x[spectre.branch("vd").unwrap().0] + sign * 40e-6).abs() < 6e-12);
        }
        Ok(())
    }

    #[test]
    fn spectre_mos1_junctions_match_spice_on_each_physical_pin() -> Result<()> {
        for (kind, sign) in [("n", 1.), ("p", -1.)] {
            for (geometry, expected) in [
                ("ad=10 as=20", [3e-15, 6e-15]),
                ("ad=10", [3e-15, 0.]),
                ("as=20", [0., 6e-15]),
                ("", [0., 0.]),
            ] {
                let model = "cj=1e-4 mj=0.3 pb=0.7";
                let spectre = parse_netlist(&format!(
                    "simulator lang=spectre
                     model dut mos1 type={kind} {model}
                     M1 (d 0 s b) dut m=3 {geometry}
                     simulator lang=spice
                     .options scale=1u"
                ))?;
                let spice = parse_netlist(&format!(
                    "* Level one
                     .options scale=1u
                     .model dut {kind}mos level=1 {model}
                     M1 d 0 s b dut m=3 {geometry}"
                ))?;
                for (drain, source) in [(0., 0.), (0.1, 0.6), (0.6, 0.1)] {
                    let measure = |c: &crate::Circuit| -> Result<_> {
                        let [d, s, b] = ["d", "s", "b"].map(|pin| c.node(pin).unwrap().0);
                        let mut x = c.initial();
                        x[d] = sign * drain;
                        x[s] = sign * source;
                        let cap = c.ac_jacobians(0., &x)?.1;
                        let q = c.charges(&x)?;
                        Ok(([-cap.get(d, b), -cap.get(s, b)], [q[d], q[s], q[b]]))
                    };
                    let actual = measure(&spectre)?;
                    assert_eq!(actual, measure(&spice)?);
                    for ((cap, c0), bias) in actual.0.into_iter().zip(expected).zip([drain, source])
                    {
                        let want = c0 / (1. + bias / 0.7).powf(0.3);
                        assert!(
                            (cap - want).abs() < 1e-28,
                            "{kind} {geometry} {cap:e} vs {want:e}"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn spectre_mos1_rejects_spice_only_junction_parameters() {
        for (model, instance) in [
            ("cjsw=1p", ""),
            ("cbd=1p", ""),
            ("cbs=1p", ""),
            ("", "pd=1u"),
            ("", "ps=1u"),
        ] {
            let err = parse_netlist(&format!(
                "simulator lang=spectre\nmodel dut mos1 {model}\nM1 (d g 0 0) dut {instance}"
            ))
            .unwrap_err();
            assert!(err.to_string().contains("unsupported MOS1"), "{err}");
        }
    }

    #[test]
    fn tr1um_scaled_geometry_matches_si_for_both_polarities_zero_ulp() -> Result<()> {
        for (kind, sign) in [("nmos", 1.), ("pmos", -1.)] {
            let run = |workers, geometry: &str, scale: &str| -> Result<_> {
                let c = parse_netlist(&format!(
                    "* TR-1um synthetic level-one transistor
.options temp=27 scale={scale}
.model tr {kind} level=1 tnom=27 vto={} kp=100u cj=.001 cjsw=1e-10 mj=0 mjsw=0
Vd d 0 {sign}
Vg g 0 {sign} AC 1
Vs s 0 0
Vb b 0 0
M1 d g s b tr {geometry} m=2",
                    0.5 * sign
                ))?;
                c.set_osdi_workers(workers);
                let x = c.dc(0., &Backend::Auto)?;
                let id = -sign * x[c.branch("vd").unwrap().0];
                assert!((id - 100e-6).abs() < 1e-10, "{kind} {id:e}");
                let cap = c.ac_jacobians(0., &x)?.1;
                let bulk = c.node("b").unwrap().0;
                // Constant junction capacitance is m * (CJ * area + CJSW * perimeter).
                for (pin, expected) in [("d", 4.8e-15), ("s", 9.6e-15)] {
                    let value = -cap.get(c.node(pin).unwrap().0, bulk);
                    assert!((value - expected).abs() < 1e-28, "{kind} {pin} {value:e}");
                }
                let grid: Vec<_> = (1..=41).map(|n| f64::from(n) * 1e6).collect();
                let ac = c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |point| {
                    point
                        .x
                        .iter()
                        .flat_map(|v| [v.re, v.im])
                        .collect::<Vec<_>>()
                })?;
                let q = c.charges(&x)?;
                Ok(x.into_iter()
                    .chain(q)
                    .chain(ac.into_iter().flatten())
                    .map(f64::to_bits)
                    .collect::<Vec<_>>())
            };
            let si = "l=1u w=4u ad=2p as=4p pd=4u ps=8u";
            let scaled = "l=1 w=4 ad=2 as=4 pd=4 ps=8";
            let reference = run(1, si, "1")?;
            for workers in [1, 20] {
                assert_eq!(run(workers, scaled, "1u")?, reference);
            }
        }
        Ok(())
    }

    #[test]
    fn mos1_rejects_negative_cold_junction_capacitance() -> Result<()> {
        let deck = |temp: i32, pb: f64| {
            parse_netlist(&format!(
                "simulator lang=spectre
                 opts options temp={temp} tnom=27
                 model dut mos1 cj=0.1 pb={pb} mj=0.5 cox=0 cgdo=0 cgso=0 cgbo=0
                 M1 (d 0 s 0) dut ad=10p as=10p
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
