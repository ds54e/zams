//! Adapt geometric D cards to the solver's separate bottom and sidewall junctions.
use super::*;

pub(super) fn current_limit(key: &str) -> bool {
    key.eq_ignore_ascii_case("imax") || key.eq_ignore_ascii_case("imelt")
}

pub(super) fn needs_lowering(kind: &str, params: &str) -> bool {
    kind.eq_ignore_ascii_case("d")
        && params
            .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
            .any(current_limit)
}

fn candidate(args: &str) -> bool {
    let (kind, params) = model_parts(args);
    kind.eq_ignore_ascii_case("d")
        && (has_model_level(params)
            || params
                .split(|c: char| !c.is_ascii_alphanumeric() && c != '_')
                .any(|word| {
                    word.eq_ignore_ascii_case("jtun")
                        || word.eq_ignore_ascii_case("jtunsw")
                        || word.eq_ignore_ascii_case("ln")
                }))
}

pub(super) struct Model {
    pub text: String,
    pub has_tnom: bool,
    has_perim: bool,
    level3: bool,
    xw: f64,
    pub(super) invalid: Option<String>,
}

impl Model {
    fn invalid(line: &SpiceLine, message: &str) -> Self {
        let model = split(split(&line.text).1).0;
        Self {
            text: format!(".model {model} __cli_invalid_d"),
            invalid: Some(located(line, format!("{model}: {message}"))),
            level3: false,
            has_tnom: false,
            has_perim: false,
            xw: 0.,
        }
    }

    pub fn read(
        line: &SpiceLine,
        env: &ScopedEnv,
        seed: DrawKey,
        ngspice: bool,
    ) -> Result<Option<Self>> {
        if !candidate(split(&line.text).1) {
            return Ok(None);
        }
        // A foundry subcircuit can declare both sides of a piecewise law.
        // Check before native_model folds unquoted expressions. Defer a
        // domain error until an instance actually selects that declaration.
        let args = split(&line.text).1;
        if function_calls(args).any(|f| f.eq_ignore_ascii_case("ln")) {
            let mut invalid = None;
            visit_model_params(model_parts(args).1, |name, fields| {
                let expr = fields.join(" ");
                if function_calls(&expr).any(|f| f.eq_ignore_ascii_case("ln")) {
                    if let Err(e) = value(&expr, env, seed.named(&name.to_ascii_lowercase())) {
                        if !e.to_string().contains("non-finite") {
                            return Err(e);
                        }
                        invalid = Some(format!(
                            "invalid {name}={expr}, ln requires a positive argument"
                        ));
                    }
                }
                Ok(())
            })?;
            if let Some(message) = invalid {
                return Ok(Some(Self::invalid(line, &message)));
            }
        }
        // Use the same expression and draw keys as ordinary native cards.
        let rendered = native_model(line, env, seed, None)?;
        let args = split(&rendered).1;
        let mut fields = OrderedParams::new();
        visit_model_params(model_parts(args).1, |name, expr| {
            fields.push((
                name.to_ascii_lowercase(),
                zams_solve::ModelToken::lex(&expr.join(" ")).text().into(),
            ));
            Ok(())
        })?;
        let numeric = |key: &str| {
            fields
                .iter()
                .find(|(k, _)| k == key)
                .map(|(_, expr)| value(expr, env, seed.named(key)))
                .transpose()
        };
        let level3 = numeric("level")? == Some(3.);
        let model = split(args).0;
        let jtun = numeric("jtun")?.unwrap_or_default();
        let jtunsw = numeric("jtunsw")?.unwrap_or_default();
        if !level3 && jtun == 0. && jtunsw == 0. {
            return Ok(None);
        }

        let variable_gap = level3 && numeric("tlev")? == Some(2.);
        if level3 && !ngspice {
            // ngspice adds the mask offset to BOTH scaled dimensions.
            // Even a zero-by-zero drawing then has an offset-squared area.
            for (layer, width, length, mask) in [
                ("metal", "wm", "lm", "xm"),
                ("polysilicon", "wp", "lp", "xp"),
            ] {
                let w = numeric(width)?.unwrap_or(0.);
                let l = numeric(length)?.unwrap_or(0.);
                let offset = numeric(mask)?.unwrap_or(0.);
                if offset != 0. || (w != 0. && l != 0.) {
                    return Err(format!(
                        "unsupported Level-3 diode {layer} overlap capacitance ({width}={w}, {length}={l}, {mask}={offset})"
                    ).into());
                }
            }
        }
        if level3 && !ngspice {
            if let Some(x) = numeric("ikr")?.filter(|&x| x < 0.) {
                return Ok(Some(Self::invalid(
                    line,
                    &format!("unsupported Level-3 diode ikr={x}"),
                )));
            }
        }
        let mut text = format!(".model {model} d");
        let tnom = fields.iter().any(|(k, _)| k == "tnom");
        let has_tnom = tnom || fields.iter().any(|(k, _)| k == "tref");
        let has_perim = fields.iter().any(|(k, _)| k == "perim");
        let mut xw = 0.;
        for (name, expr) in fields {
            let key = match name.as_str() {
                "jtun" | "jtunsw" | "ntun" | "xtitun" | "keg"
                    if !ngspice && jtun == 0. && jtunsw == 0. =>
                {
                    continue
                }
                "bv" | "vb"
                    if level3 && !ngspice && value(&expr, env, seed.named(&name))? == 0. =>
                {
                    continue
                }
                key if !level3 => key,
                // IS and CJO are densities here. The native D stamp sums
                // JS*AREA + JSW*PJ and CJ*AREA + CJSW*PJ, applying M once
                // and retaining independent temperature and depletion laws.
                "js" => "is",
                "minr" if !ngspice => {
                    let _ = writeln!(
                        std::io::stderr(),
                        "warning: {}",
                        located(line, "ignoring unrecognized diode minr as in ngspice")
                    );
                    continue;
                }
                "ikr" if !ngspice && value(&expr, env, seed.named(&name))? <= 1e-30 => {
                    if value(&expr, env, seed.named(&name))? != 0. {
                        let _ = writeln!(
                            std::io::stderr(),
                            "warning: {}",
                            located(line, "diode IKR too small, reverse knee disabled")
                        );
                    }
                    continue;
                }
                "vb" => "bv",
                "pj" if has_perim => continue,
                "perim" => "pj",
                "tref" if tnom => continue,
                "tref" => "tnom",
                "xw" => {
                    xw = value(&expr, env, seed.named(&name))?;
                    continue;
                }
                "shrink" | "gap1" | "gap2" | "jt" | "jtsw" | "trise" | "ttt1" | "ttt2" | "tm1"
                | "tm2"
                    if !ngspice =>
                {
                    let x = value(&expr, env, seed.named(&name))?;
                    // ngspice-47 only uses GAP1/GAP2 for TLEV=2. The native
                    // bandgap law fixes both coefficients at their defaults.
                    let supported = match name.as_str() {
                        "shrink" => 1.,
                        "gap1" if variable_gap => 7.02e-4,
                        "gap2" if variable_gap => 1108.,
                        "gap1" | "gap2" => continue,
                        _ => 0.,
                    };
                    if x != supported {
                        return Err(format!(
                            "unsupported Level-3 diode {name}={x} (only {supported} is supported)"
                        )
                        .into());
                    }
                    continue;
                }
                "lm" | "lp" | "wm" | "wp" | "xm" | "xp" if !ngspice => continue,
                // Oxide coefficients have no effect without overlap area.
                "xoi" | "xom" | "scalm" if !ngspice => {
                    value(&expr, env, seed.named(&name))?;
                    continue;
                }
                // The solver handles CJ, CJSW, MJ, PB and IKF aliases and
                // diagnoses unknown fields and conflicting native aliases.
                key => key,
            };
            write!(text, " {key}={expr}")?;
        }
        Ok(Some(Self {
            text,
            has_tnom,
            has_perim,
            level3,
            xw,
            invalid: None,
        }))
    }
}

pub(super) struct Rectangle {
    width: f64,
    length: f64,
}

impl Model {
    pub fn geometry(
        &self,
        params: &mut OrderedParams,
        env: &ScopedEnv,
        seed: DrawKey,
    ) -> Result<Option<Rectangle>> {
        if let Some(error) = &self.invalid {
            return Err(error.clone().into());
        }
        if !self.level3 {
            return Ok(None);
        }
        let (mut w, mut l) = (None, None);
        for (key, expr) in &mut *params {
            let dim = match key.as_str() {
                "perim" => {
                    *key = "pj".into();
                    continue;
                }
                "w" => &mut w,
                "l" => &mut l,
                _ => continue,
            };
            let x = value(expr, env, seed.named(key))? + self.xw;
            if !x.is_finite() || x < 0. {
                return Err(format!("invalid effective diode {key}").into());
            }
            if dim.replace(x).is_some() {
                return Err(format!("duplicate diode parameter {key}").into());
            }
        }
        if w.is_none() && l.is_none() {
            return Ok(None);
        }
        params.retain(|(k, _)| !matches!(k.as_str(), "w" | "l"));
        let (Some(width), Some(length)) = (w, l) else {
            // One dimension suppresses the model AREA and PJ defaults.
            // ngspice-47 still applies a model PERIM as an instance default.
            if !params.iter().any(|(k, _)| k == "area") {
                params.push(("area".into(), "1".into()));
            }
            if !self.has_perim && !params.iter().any(|(k, _)| k == "pj") {
                params.push(("pj".into(), "0".into()));
            }
            return Ok(None);
        };
        // ngspice-47 scales only drawn dimensions. A complete W/L pair
        // replaces both explicit geometry values, regardless of field order.
        for (key, expr) in params
            .iter()
            .filter(|(k, _)| matches!(k.as_str(), "area" | "pj"))
        {
            value(expr, env, seed.named(key))?;
        }
        params.retain(|(k, _)| !matches!(k.as_str(), "area" | "pj"));
        Ok(Some(Rectangle { width, length }))
    }
}

impl Rectangle {
    pub fn finish(&self, line: &mut SpiceLine, scale: f64) -> Result<()> {
        // Match ngspice-47's rounding by scaling the product and sum.
        let area = self.width * self.length * scale * scale;
        let pj = 2. * (self.width + self.length) * scale;
        for (key, x) in [("area", area), ("pj", pj)] {
            if !x.is_finite() {
                return Err(located(line, format!("non-finite diode {key}")).into());
            }
            write!(line.text, " {key}={x:e}")?;
        }
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::f64::consts::{E, TAU};
    use zams_solve::linear::Backend;

    fn deck(body: &str) -> Result<SpiceDeck> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("junction.sp");
        std::fs::write(&path, format!("geometric diode\n{body}\n.end\n"))?;
        let cards = Cards::load(&path)?;
        Ok(Template::new(&cards, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0)
    }

    fn close(actual: f64, expected: f64) {
        assert!(
            (actual - expected).abs() <= 2e-12 * expected.abs(),
            "{actual:e} vs {expected:e}"
        );
    }

    const GEOMETRIES: &[(&str, f64, f64, f64)] = &[
        ("area=2 pj=0", 2., 0., 1.),
        ("area=0 perim=3 m=2", 0., 3., 2.),
        ("area={1+2} off pj=7 m=1.5", 3., 7., 1.5),
        ("w=2 l=3 m=4", 6., 10., 4.),
        ("w=2u l=3u area=4p perim=9u", 6e-12, 10e-6, 1.),
    ];

    #[test]
    fn ngspice47_scale_only_applies_to_rectangular_geometry() -> Result<()> {
        // ngspice-47, "set numdgt=17" then "print @d1[area] @d1[pj]" after op.
        let rectangle = (6e-12, 9.999999999999999e-6);
        for (geometry, expected) in [
            ("area=2 pj=7", (2., 7.)),
            ("area={1+1} perim=7", (2., 7.)),
            ("area=1e12 pj=4e6", (1e12, 4e6)),
            ("w=1e6 l=1e6", (1., 4.)),
            ("2 pj=7", (2., 7.)),
            ("2 w=2", (2., 13.)),
            ("w=2 area=2 pj=7", (2., 7.)),
            ("l=3 area=2", (2., 13.)),
            ("w=2", (1., 13.)),
            ("perim=7", (12., 7.)),
            ("w=2 l=3", rectangle),
            ("w=3 l=7", (2.1e-11, 1.9999999999999998e-5)),
            ("w=2u l=3u", (5.999999999999999e-24, 1e-11)),
            ("area=2 pj=7 w=2 l=3", rectangle),
            ("w=2 l=3 area=2 perim=7", rectangle),
            ("2 w=2 l=3", rectangle),
        ] {
            let deck = deck(&format!(
                ".model j d(level=3 js=1p area=12 perim=13)\nD1 a 0 j {geometry}\n.option scale=1u"
            ))?;
            let args = &deck.elements()[0].args;
            let (params, rest) = args[1..].as_chunks::<2>();
            assert!(rest.is_empty(), "{geometry}: {args:?}");
            let model = &deck.models["j"].numeric;
            let get = |key: &str| {
                params
                    .iter()
                    .find(|[k, _]| k == key)
                    .map(|[_, v]| v.parse::<f64>().unwrap())
                    .unwrap_or_else(|| model.iter().find(|(k, _)| k == key).unwrap().1)
            };
            assert_eq!((get("area"), get("pj")), expected, "{geometry}");
            assert!(model.contains(&("area".into(), 12.)));
            assert!(model.contains(&("pj".into(), 13.)));
        }
        let deck = deck(".model j d(level=3 area=12 pj=13)\nD1 a 0 j l=3\n.option scale=1u")?;
        assert_eq!(deck.elements()[0].args, ["j", "area", "1", "pj", "0"]);
        Ok(())
    }

    #[test]
    fn rejects_unsupported_level3_geometry_and_bandgap_values() -> Result<()> {
        for (field, params) in [
            ("shrink", "shrink={1-.1}"),
            ("gap1", "gap1=.00047 tlev={1+1}"),
            ("gap2", "tlev=2 gap2=1110"),
        ] {
            let err = deck(&format!(".model j d(level=3 {params})\nD1 a 0 j")).unwrap_err();
            let message = err.to_string();
            assert!(
                message.contains("junction.sp") && message.contains(field),
                "{message}"
            );
        }
        deck(".model j d(level=3 shrink=1 gap1=.000702 gap2=1108 tlev=2)\nD1 a 0 j")?;
        // With TLEV=1 these PDK coefficients do not enter either junction law.
        deck(".model j d(level=3 tlev=1 gap1=.00047 gap2=1110)\nD1 a 0 j")?;
        Ok(())
    }

    #[test]
    fn library_jtun_is_rejected_only_for_a_bound_diode() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("test.sp");
        std::fs::write(
            dir.0.join("process.lib"),
            ".lib tt
.param tunnel=-1p
.model well D(level=3 JS=1p JTUN={tunnel})
.model ordinary D(level=3 JS=1p JTUN={tunnel-tunnel})
.model other D(IS=1p JTUN=-1p)
.endl tt",
        )?;
        let build = |body: &str| -> Result<()> {
            std::fs::write(
                &path,
                format!("library diodes\n.lib process.lib tt\nV1 a 0 0\n{body}\n.end"),
            )?;
            crate::deck::load_deck(&path, &Default::default())?.circuit()?;
            Ok(())
        };
        build(
            "D1 a 0 ordinary area=1
.subckt cell p
.model well D(level=3 JS=2p)
D2 p 0 well
.ends
X1 a cell",
        )?;
        for instance in [
            "D1 a 0 WELL area=1",
            "D1 a 0 well w=2 l=3",
            "D1 a 0 well",
            "D1 a 0 well 2",
            "D1 a 0 other",
            ".subckt cell p\nD1 p 0 well\n.ends\nX1 a cell",
        ] {
            let err = build(instance).unwrap_err().to_string();
            assert!(err.contains("test.sp:") && err.contains("jtun"), "{err}");
        }
        Ok(())
    }

    #[test]
    fn forward_and_reverse_dc_follow_area_and_sidewall_currents() -> Result<()> {
        let vt = 1.2 * (1.380649e-23 / 1.602176634e-19) * 300.15;
        for &(geometry, area, pj, m) in GEOMETRIES {
            let deck = deck(&format!(
                ".options gmin=1e-30
V1 a 0 0
D1 a 0 well {geometry}
.model well D(LEVEL=3 JS=2p JSW=5p N=1.2 TREF=27)"
            ))?;
            // Only built-in devices are present.
            let c = unsafe { deck.build_circuit()? };
            let i = c.branch("v1").unwrap().0;
            let isat = (2e-12 * area + 5e-12 * pj) * m;
            for point in c.dc_sweep_values("v1", &[-0.6, -0.04, 0.31], &Backend::Auto)? {
                let v = point.value;
                let ratio = if v < -3. * vt {
                    // SPICE's cubic continuation below the reverse cutoff.
                    -(1. + (3. * vt / (E * v)).powi(3))
                } else {
                    (v / vt).exp_m1()
                };
                close(-point.x[i], isat * ratio);
            }
        }
        Ok(())
    }

    #[test]
    fn zero_bias_capacitance_keeps_distinct_temperature_coefficients() -> Result<()> {
        let frequencies = (1..=40).map(|i| i as f64 * 1e3).collect::<Vec<_>>();
        for &(geometry, area, pj, m) in GEOMETRIES {
            for dt in [0., 50.] {
                let deck = deck(&format!(
                    ".temp {}
V1 a 0 0 AC 1
D1 a 0 well {geometry}
.model well d level=3 js=1p cj=3p cjsw=4p mj=.45 mjsw=.23 pb=.55 php=.62
+ tlevc=1 cta=.001 ctp=.003 tref=30",
                    30. + dt
                ))?;
                let c = unsafe { deck.build_circuit()? };
                let i = c.branch("v1").unwrap().0;
                let sweep = |workers| {
                    c.map_ac_frequencies(&frequencies, None, workers, &Backend::Auto, |p| {
                        let y = p.x[i];
                        (y.re.to_bits(), y.im.to_bits())
                    })
                };
                let serial = sweep(1)?;
                assert_eq!(serial, sweep(20)?);
                let cjo = m * (3e-12 * area * (1. + 0.001 * dt) + 4e-12 * pj * (1. + 0.003 * dt));
                for ((_, im), hz) in serial.into_iter().zip(&frequencies) {
                    close(-f64::from_bits(im) / (TAU * hz), cjo);
                }
            }
        }
        Ok(())
    }

    #[test]
    fn lexical_geometry_scales_once_and_never_rewrites_transistor_fields() -> Result<()> {
        let deck = deck(
            ".model diode_ps2nw nmos(level=54 js=7 cj=8)
.subckt cell p width=1
D1 p 0 diode_ps2nw w={width} l=3 m=2
.model diode_ps2nw d(level={1+2} js=2p xw=.5)
.ends
X1 a cell width=1 m=3
X2 b cell width=2
.option scale=2",
        )?;
        let mos = &deck.models["diode_ps2nw"];
        assert_eq!(mos.model_type, "bsim4_ecl");
        assert!(mos.numeric.contains(&("js".into(), 7.)));
        assert!(mos.numeric.contains(&("cj".into(), 8.)));
        let instances = deck.elements();
        assert_eq!(instances.len(), 2);
        for (d, width, m) in [(&instances[0], 3., 6.), (&instances[1], 5., 2.)] {
            let card = &deck.models[&d.args[0]];
            assert_eq!(card.model_type, "d");
            assert!(card.numeric.contains(&("is".into(), 2e-12)));
            let (params, rest) = d.args[1..].as_chunks::<2>();
            assert!(rest.is_empty());
            let get = |key: &str| params.iter().find(|[k, _]| k == key).unwrap()[1].parse::<f64>();
            assert_eq!(get("area")?, width * 7.);
            assert_eq!(get("pj")?, 2. * (width + 7.));
            assert_eq!(get("m")?, m);
        }
        Ok(())
    }

    #[test]
    fn plain_model_cards_use_the_same_lowering_in_direct_loads() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("direct.sp");
        let body = "D1 a 0 j\n.model j D(level=3 js=1p tref=30 tnom=35 ikr=0)";
        std::fs::write(&path, format!("direct\n{body}\n.end"))?;
        let direct = parse_spice_file(&path)?;
        let model = &direct.models["j"];
        assert_eq!(model.numeric, deck(body)?.models["j"].numeric);
        assert!(model.numeric.contains(&("tnom".into(), 35.)));
        assert!(model.numeric.contains(&("is".into(), 1e-12)));
        for model in ["level=1 js=1p", "level=3 js_typo=1p"] {
            let err = deck(&format!(".model j d({model})\nD1 a 0 j")).unwrap_err();
            assert!(
                err.to_string().contains("unknown diode model parameter"),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn geometric_dc_sweep_is_bit_exact_across_twenty_workers() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("sweep.sp");
        std::fs::write(
            &path,
            "junction sweep
.step param b list -.5 -.4 -.3 -.2 -.1 0 .05 .1 .15 .2
.step temp list 27 80
.options gmin=1e-30
V1 a 0 {b}
D1 a 0 well
.model well d(level=3 area=2 pj=5 js=2p jsw=3p n=1.1 xti=3 tref=27)
.end",
        )?;
        let cards = Cards::load(&path)?;
        let template = Template::new(&cards, 0)?;
        assert_eq!(template.point_count(), 20);
        let run = |i| -> Result<u64> {
            let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
            let c = unsafe { deck.build_circuit()? };
            let current = c.dc(0., &Backend::Auto)?[c.branch("v1").unwrap().0];
            Ok(current.to_bits())
        };
        let serial = (0..20).map(run).collect::<Result<Vec<_>>>()?;
        assert_ne!(serial[0], serial[19]);
        std::thread::scope(|scope| {
            let jobs = (0..20)
                .map(|i| scope.spawn(move || run(i).unwrap()))
                .collect::<Vec<_>>();
            for (job, expected) in jobs.into_iter().zip(serial) {
                assert_eq!(job.join().unwrap(), expected);
            }
        });
        Ok(())
    }

    #[test]
    fn parasitic_well_models_lower_across_library_corners() -> Result<()> {
        let dir = crate::Scratch::new()?;
        let path = dir.0.join("well.sp");
        let mut lib = String::new();
        let corners = [("ss", 0.8), ("tt", 1.), ("ff", 1.2)];
        for (corner, factor) in corners {
            writeln!(
                lib,
                ".lib {corner}\n.param k={factor}
.model diode_ps2nw d
+ level=3.0 area=1e12 tlev=1 tlevc=1 tref=30
+ cj='1e-16*k' mj=.45 pb=.54 cjsw='5e-16*k' mjsw=.24 php=.53
+ cta=.00165 ctp=.0008 tpb=.002 tphp=.0016 tcv=.0002
+ js='4e-18*k' jsw=5e-18 jt=0 jtsw=0 n=1.08 rs=900 ik=2080 ikr=0
+ vb=16 ibv=.001 trs=0 eg=1.17 xti=5.2 gap1=.00047 gap2=1110
+ ttt1=0 ttt2=0 tm1=0 tm2=0 trise=0 shrink=1 lm=0 lp=0 wm=0 wp=0
+ xm=0 xoi=10000 xom=10000 xp=0 xw=0
.model diode_pw2nd D(level=3 js={{k*2e-17}} jsw=7e-18 tnom=27 cjo=2f
+ vj=.59 m=.34 fc=.5 tt=1n ikf=2m bv=12 ibv=1m)
.endl {corner}"
            )?;
        }
        std::fs::write(dir.0.join("process.lib"), lib)?;
        for (corner, factor) in corners {
            std::fs::write(
                &path,
                format!(
                    "parasitic diodes
.lib process.lib {corner}
V1 a 0 -.2
Dsub a 0 diode_ps2nw area=2 perim=6
Dwell a 0 diode_pw2nd area=3 pj=8 m=2
.end"
                ),
            )?;
            let cards = Cards::load(&path)?;
            let template = Template::new(&cards, 0)?;
            let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
            assert_eq!(deck.models.len(), 2);
            let sub = &deck.models["diode_ps2nw"];
            let well = &deck.models["diode_pw2nd"];
            assert_eq!(sub.model_type, "d");
            assert_eq!(well.model_type, "d");
            let get = |key: &str| sub.numeric.iter().find(|(k, _)| k == key).unwrap().1;
            close(get("is"), 4e-18 * factor);
            close(get("cjo"), 1e-16 * factor);
            close(get("cjp"), 5e-16 * factor);
            assert_eq!(get("tnom"), 30.);
            assert_eq!(get("bv"), 16.);
            assert_eq!(get("tcv"), 0.0002);
            close(
                well.numeric.iter().find(|(k, _)| k == "is").unwrap().1,
                2e-17 * factor,
            );
            let c = unsafe { deck.build_circuit()? };
            assert!(c.dc(0., &Backend::Auto)?.iter().all(|x| x.is_finite()));
        }
        Ok(())
    }
}
