use super::*;

fn cards(src: &str) -> Cards {
    Cards {
        lines: src
            .lines()
            .map(|s| SpiceLine {
                text: s.into(),
                source: None,
            })
            .collect(),
        ..Default::default()
    }
}

#[test]
fn ngspice_evaluates_x_arguments_even_in_private_definitions() -> Result<()> {
    let input = cards(
        ".param z=1
.subckt pair a b params: z=2 ref={z/2}
.param local={ref+1}
Va a 0 {z}
Vb b 0 {local}
.ends pair
X1 hi lo pair z=3 ref={z/2}
Ecopy copy 0 hi 0 1",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    assert!(lines
        .iter()
        .map(|l| &l.text)
        .eq(input.lines.iter().map(|l| &l.text)));
    let mut id = String::new();
    let reference =
        template.reference_at(0, &input, &mut BTreeSet::new(), Some(("x1", &mut id)))?;
    assert!(!id.is_empty());
    let call = format!("x1 hi lo {id} z=3 ref={{z/2}}");
    assert!(reference.iter().any(|l| l.text == call));
    assert!(reference.iter().any(|l| l.text == ".param local={ref+1}"));
    assert!(reference.iter().any(|l| l.text == "Vb b 0 {local}"));
    assert!(!reference.iter().any(|l| l.text.starts_with(".param ref=")));
    Ok(())
}

#[test]
fn ngspice_resistor_reference_preserves_symbolic_hierarchy() -> Result<()> {
    let input = cards(
        ".param scale=2
.subckt load p params: base=1k ratio=3
.param total={base*ratio}
R1 p 0 R={total}
.ends
X1 a load ratio={scale+2}
X2 b load base=2k",
    );
    let template = Template::new(&input, 0)?;
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let resistances = deck
        .elements()
        .iter()
        .map(|r| r.args[0].parse::<f64>())
        .collect::<std::result::Result<Vec<_>, _>>()?;
    assert_eq!(resistances, [4000., 6000.]);
    let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    assert!(reference
        .iter()
        .map(|l| &l.text)
        .eq(input.lines.iter().map(|l| &l.text)));
    // A targeted injection still requires one private definition per call.
    let mut id = String::new();
    template.reference_at(0, &input, &mut BTreeSet::new(), Some(("x1", &mut id)))?;
    assert!(!id.is_empty());
    Ok(())
}

#[test]
fn measurement_draw_sites_follow_clause_and_operand() -> Result<()> {
    let sites = |path: &str, header: &str, body: &str| -> Result<_> {
        let ledger = DrawLedger::default();
        let mut data = Expansion {
            seed: DrawKey::new(19, 7).frozen(&ledger),
            ..Default::default()
        };
        let scope = Scope {
            path: path.into(),
            ..Default::default()
        };
        let args = format!("{header} {body}").replace('@', "{agauss(1,1,3)}");
        data.measure(&args, &scope, crate::expr::measurement_scalar, None)?;
        Ok(ledger.sites().labels)
    };
    let draws = |body| sites("x1", "TrAn M_1", body);
    let at = draws("find v(a) at=@")?;
    assert_eq!(at.len(), 1);
    assert_eq!(at, sites("x1", "tran m_1", "DERIV V(b) AT = @")?);
    for (path, header) in [("x2", "tran m_1"), ("x1", "dc m_1"), ("x1", "tran m_2")] {
        assert_ne!(at, sites(path, header, "find v(a) at=@")?);
    }
    let window = draws("avg v(a) from=@ to=@")?;
    assert_eq!(window.len(), 2);
    assert_eq!(window, draws("avg v(a) to=@ from=@")?);
    let when = draws("when v(a)=@ td=@")?;
    assert_eq!(when.len(), 2);
    assert_eq!(when, draws("find v(b) when v(a)=@ rise=1 td=@")?);
    let delay = draws("trig v(a) val=@ td=@ targ v(a) val=@ td=@")?;
    assert_eq!(delay.len(), 4);
    assert_eq!(delay, draws("trig v(a) td=@ val=@ targ v(a) td=@ val=@")?);
    let timed = draws("trig at=@ targ at=@")?;
    let all: BTreeSet<_> = [at, window, when, delay, timed]
        .into_iter()
        .flat_map(|m| m.into_keys())
        .collect();
    assert_eq!(all.len(), 11);
    Ok(())
}

#[test]
fn extraction_keeps_dotted_and_percent_instance_components_distinct() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("pins.dspf");
    std::fs::write(
        &path,
        "*|DIVIDER |
*|NET in 0
*|I (t1 R.a p I 0 0 0)
*|I (t2 R%2ea p I 0 0 0)
*|I (t3 X.a%|R.load p I 0 0 0)
*|I (t4 E.a cp I 0 0 0)
*|I (t5 X.a% n I 0 0 0)
*|I (t6 Xlegacy.R1 p I 0 0 0)
R5 in t5 1k
R6 in t6 1k
R1 in t1 1k
R2 in t2 2k
R3 in t3 3k
R4 in t4 4k",
    )?;
    let network = Arc::new(crate::rc::Network::load(&path)?);
    let input = cards(
        "R.a in 0 1k
R%2ea in 0 2k
X.a% in cell
Xlegacy in cell
.subckt cell n
R.load n 0 3k
R1 n 0 4k
.ends
E.a out,0,TD=1p,in,0,{max(2, 3)}",
    );
    let plan = Template::with_pins(&input, 0, Some(network), DrawKey::default())?;
    let (deck, extra, ..) = plan.elaborate(0, &mut BTreeSet::new())?;
    for (name, tap) in [
        ("r%2ea", "t1"),
        ("r%252ea", "t2"),
        ("x%2ea%25.r%2eload", "t3"),
        ("x%2ea%25.r1", "t5"),
        ("xlegacy.r1", "t6"),
    ] {
        let element = deck.elements().iter().find(|e| e.name == name).unwrap();
        assert_eq!(element.nodes[0], tap);
    }
    let Extra::Linear {
        control: crate::devices::Control::Voltage { p, n, td },
        gain,
        ..
    } = &extra[0].0
    else {
        panic!("expected extracted E source")
    };
    assert_eq!(
        (p.as_str(), n.as_str(), *td, *gain),
        ("t4", "0", Some(1e-12), 3.)
    );
    Ok(())
}

#[test]
fn independent_source_prefix_keeps_the_law_and_both_pins() -> Result<()> {
    for pins in ["ac 0", "ac,0,", "ac , 0", "(ac, 0),"] {
        let rhs = "max(1,  2) + 3";
        let args = format!("{pins} {rhs}");
        assert_eq!(sources::prefix(&args)?, (["ac", "0"], rhs));
        let input = cards(&format!("V1 {args} AC {{max(3, 4)}} -45"));
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        assert_eq!(deck.elements()[0].nodes, ["ac", "0"]);
        assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, 5.);
        assert_eq!(deck.ac_polar(0), Some((4., -45.)));

        let source = format!("V1 {pins} DC -0 PWL(0 -0 1 2) AC 3");
        let steps = Sources::from_steps([".step V1 list 1 2"].into_iter());
        assert_eq!(steps.lower(&source, true)?.unwrap(), "V1 ac 0 {V1} AC 3");
        assert_eq!(steps.lower_sampled(&source)?.unwrap(), "V1 ac 0 0 AC 3");
        let input = cards(&source);
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        assert_eq!(deck.elements()[0].args[0], "pwl");
        assert_eq!(
            deck.elements()[0].args[2].parse::<f64>()?.to_bits(),
            (-0.0f64).to_bits()
        );
    }
    assert!(sources::prefix("(a,b,c) 1").is_err());
    Ok(())
}

#[test]
fn controlled_source_commas_match_space_delimited_laws_and_references() -> Result<()> {
    for (spaced, comma) in [
        (
            "E1 a 0 in ref {max(1, 2) + 3}",
            "E1 a,0,in,ref,{max(1, 2) + 3}",
        ),
        ("G1 a 0 in ref 2 M=3", "G1 a, 0, in ,ref,2,M=3"),
        ("F1 a 0 Vs -0", "F1 a,0,Vs,-0"),
        ("H1 a 0 Vs 2", "H1 a,0,Vs,2"),
        ("B1 a 0 V={v(in,ref) + k}", "B1 a,0,V={v(in,ref) + k}"),
        (
            "E1 a 0 VALUE={v(in,ref) + k}",
            "E1 a,0,VALUE={v(in,ref) + k}",
        ),
        (
            "G1 a 0 TABLE {v(in,ref)} = (0,0) (1,2)",
            "G1 a,0,TABLE {v(in,ref)} = (0,0) (1,2)",
        ),
        ("E1 a 0 in ref LAPLACE 1 / 2", "E1 a,0,in,ref,LAPLACE 1 / 2"),
    ] {
        let parse = |line: &str| -> Result<_> {
            let input = cards(&format!(".param k=3\nVs in ref 0\n{line}"));
            let plan = Template::new(&input, 0)?;
            let extra = plan.elaborate(0, &mut BTreeSet::new())?.1;
            let lines = plan
                .reference_lines(0, &input, &mut BTreeSet::new())?
                .into_owned();
            Ok((extra, lines))
        };
        let (expected, reference) = parse(spaced)?;
        let (actual, rendered) = parse(comma)?;
        assert!(actual == expected, "{comma}");
        assert!(
            rendered
                .iter()
                .map(|l| &l.text)
                .eq(reference.iter().map(|l| &l.text)),
            "{comma}: {rendered:?}"
        );
    }
    Ok(())
}

#[test]
fn deferred_parameter_settles_temperature_before_device_guards() -> Result<()> {
    for directive in [
        ".temp {corner}",
        ".options tnom=25 TEMP={corner}",
        ".option temp=corner",
    ] {
        let input = cards(&format!(
            ".param corner=20
{directive}
.if temper > 60
Vhot out 0 1
.else
Vcold out 0 0
.endif
.if mode
.param corner=85
.endif
.step param mode list 0 1"
        ));
        let plan = Template::new(&input, 0)?;
        for (point, name, temp) in [(0, "vcold", 20.), (1, "vhot", 85.)] {
            let deck = plan.elaborate(point, &mut BTreeSet::new())?.0;
            assert_eq!(deck.elements()[0].name, name, "{directive}");
            assert_eq!(deck.options["temp"].parse::<f64>()?, temp);
        }
    }
    Ok(())
}

#[test]
fn comma_separated_file_sources_bind_both_pins_and_render_reference() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("samples.sp");
    std::fs::write(dir.0.join("Wave, DATA.txt"), "0,-0\n1,2\n")?;
    for guard in ["", ".if 1\n"] {
        let end = if guard.is_empty() { "" } else { ".endif" };
        std::fs::write(
            &path,
            format!(
                r#"file sources
.subckt cell p n
{guard}Vw p,n,DC,{{max(1, 2)}},PWL(FILE="Wave, DATA.txt"),AC,3,45
Iw (n, p), PWL FILE='Wave, DATA.txt', AC, 2,m=3
{end}
.ends
X1 out ref cell
.end"#
            ),
        )?;
        let cards = Cards::load_for_analysis(&path, false, Some("dc"), false, None)?;
        let plan = Template::new(&cards, 0)?;
        let extra = plan.elaborate(0, &mut BTreeSet::new())?.1;
        let [(
            Extra::FileSource {
                pins,
                dc,
                polar,
                points,
                ..
            },
            _,
        ), (
            Extra::FileSource {
                pins: reversed,
                points: scaled,
                ..
            },
            _,
        )] = extra.as_slice()
        else {
            panic!("expected two file sources")
        };
        assert_eq!(pins, &["out", "ref"]);
        assert_eq!(reversed, &["ref", "out"]);
        assert_eq!((*dc, *polar), (Some(2.), Some((3., 45.))));
        assert_eq!(points[0].1.to_bits(), (-0.0f64).to_bits());
        assert_eq!(scaled[1], (1., 6.));
        let lines = plan.reference_lines(0, &cards, &mut BTreeSet::new())?;
        for prefix in ["vw p n ", "iw n p "] {
            assert!(
                lines
                    .iter()
                    .any(|l| l.text.to_lowercase().starts_with(prefix) && l.text.contains("PWL(")),
                "{lines:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn waveform_ac_fields_and_groups_keep_independent_draws() -> Result<()> {
    let draw = "{agauss(20,1,1)}";
    let ac = format!("AC {draw} {draw}");
    let key = DrawKey::new(19, 7).named("v1");
    let expected = |key| value(draw, &Env::new(), key);
    for wave in [
        format!("PWL(0 {draw} 1 {draw})"),
        format!("SIN({draw} {draw} 1k)"),
    ] {
        for rhs in [format!("{wave} {ac}"), format!("{ac} {wave}")] {
            let input = cards(&format!("V1 a 0 {rhs}"));
            let deck = Template::new(&input, 19)?
                .elaborate_run(0, 7, &mut BTreeSet::new())?
                .0;
            let args = &deck.elements()[0].args;
            let (mag, phase) = deck.ac_polar(0).unwrap();
            assert_eq!(mag.to_bits(), expected(key.named("ac_mag"))?.to_bits());
            assert_eq!(phase.to_bits(), expected(key.named("ac_phase"))?.to_bits());
            let stride = if args[0] == "pwl" { 2 } else { 1 };
            for i in 0..2 {
                assert_eq!(
                    args[(i + 1) * stride].parse::<f64>()?.to_bits(),
                    expected(key.indexed(i as u64))?.to_bits()
                );
            }
        }
    }
    Ok(())
}

#[test]
fn deferred_grid_function_can_first_draw_after_the_initial_prefix() -> Result<()> {
    let input = cards(
        ".step param mode list 0 1
.if mode
.func jitter(v) agauss(v,1,1)
.else
.func jitter(v) v
.endif
.step param x list {jitter(2)}",
    );
    let template = Template::new(&input, 19)?;
    for run in [0, 7] {
        let key = template.draw_key(run).named("").grid_operand("x", 0);
        let expected = value("agauss(2,1,1)", &Env::new(), key)?;
        assert_eq!(template.trial_coordinates(0, run, Variation::All)?["x"], 2.);
        assert_eq!(
            template.trial_coordinates(1, run, Variation::All)?["x"].to_bits(),
            expected.to_bits()
        );
    }
    Ok(())
}

#[test]
fn direct_grid_draws_belong_to_axis_and_slot_across_deferred_functions() -> Result<()> {
    let input = cards(
        ".param shared={agauss(2,1,1)}
.step param X list {agauss(2,1,1)} {agauss(2,1,1)}
.func jitter(v) agauss(v,1,1)
.step param Y list {jitter(2)} {jitter(2)} {shared} {shared}",
    );
    let template = Template::new(&input, 19)?;
    for run in [0, 7] {
        let root = template.draw_key(run).named("");
        let draw = |key| value("agauss(2,1,1)", &Env::new(), key);
        for i in 0..8 {
            let coordinates = template.trial_coordinates(i, run, Variation::All)?;
            let x = draw(root.grid_operand("x", i / 4))?;
            let y = draw(if i % 4 < 2 {
                root.grid_operand("y", i % 4)
            } else {
                root.named("shared")
            })?;
            assert_ne!(x.to_bits(), y.to_bits());
            assert_eq!(coordinates["x"].to_bits(), x.to_bits());
            assert_eq!(coordinates["y"].to_bits(), y.to_bits());
            if run == 0 {
                assert_eq!(template.point_parameters(i)?, coordinates);
            }
        }
    }
    Ok(())
}

fn elaborate(src: &str) -> Result<SpiceDeck> {
    Ok(Template::new(&cards(src), 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0)
}

#[test]
fn passive_dtemp_shifts_both_coefficients_and_behavioral_kelvin() -> Result<()> {
    let input = cards(
        ".temp 35
.options tnom=25
.param rise=7
R1 a 0 {temper} tc1=.003 dtemp={rise} tc2=.00004
C1 a 0 2p DTEMP=-7 tc1=.003 tc2=.00004
Rb a 0 R={100+v(a)} tc1=.003 tc2=.00004 dtemp={rise}
R2 a 0 35 tc1=.003 tc2=.00004",
    );
    let template = Template::new(&input, 0)?;
    let (deck, extra, ..) = template.elaborate(0, &mut BTreeSet::new())?;
    let factor = |dt: f64| 1. + dt * (0.003 + dt * 0.00004);
    let expected = [35. * factor(17.), 2e-12 * factor(3.), 35. * factor(10.)];
    assert_eq!(deck.elements().len(), expected.len());
    for (element, value) in deck.elements().iter().zip(expected) {
        assert_eq!(element.args[0].parse::<f64>()?.to_bits(), value.to_bits());
    }
    let [(
        Extra::Behavior {
            kind: crate::devices::BehaviorKind::Resistance { kelvin, .. },
            ..
        },
        _,
    )] = extra.as_slice()
    else {
        panic!("expected a behavioral resistor")
    };
    assert_eq!(kelvin.to_bits(), (42_f64 + 273.15).to_bits());
    let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    assert!(reference
        .iter()
        .any(|line| line.text.starts_with("r1 ") && line.text.contains("dtemp=7e0")));
    for bad in [
        "R1 a 0 1 dtemp=-301",
        "C1 a 0 1p dtemp=-301",
        "L1 a 0 1n dtemp=1",
    ] {
        assert!(elaborate(bad).is_err(), "{bad}");
    }
    Ok(())
}

#[test]
fn reference_resistors_keep_local_temperature_after_geometry_binding() -> Result<()> {
    let input = cards(
        ".temp 27
.model sheet r(rsh=1k)
R1 x 0 1k temp=107
R2 x 0 sheet l=1u w=1u dtemp=80
R3 x 0 1k",
    );
    let template = Template::new(&input, 0)?;
    let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    for name in ["r1", "r2", "r3"] {
        let line = &reference
            .iter()
            .find(|line| split(&line.text).0.eq_ignore_ascii_case(name))
            .unwrap()
            .text;
        assert_eq!(line.ends_with(" dtemp=8e1"), name != "r3", "{line}");
    }
    Ok(())
}

#[test]
fn capacitor_cap_precedence_and_instance_scope() -> Result<()> {
    let deck = elaborate(
        ".temp 30
.param base=2p
.model plate C (cap={base} cj=1 tc1=.01 tnom=20)
.subckt cell p base=3p
C1 p 0 plate l=2 w=4
C2 p 0 {base} plate
C3 p 0 plate 4p
C4 p 0 plate c={base} m=2 scale=3 dtemp=5
C5 p 0 plate cap=0
.ends
X1 a cell",
    )?;
    let expected = [
        2e-12_f64 * 1.1,
        3e-12 * 1.1,
        4e-12 * 1.1,
        3e-12 * (1.15 * 3. * 2.),
    ];
    assert_eq!(deck.elements().len(), 5);
    for (element, value) in deck.elements().iter().zip(expected) {
        assert_eq!(element.args[0].parse::<f64>()?.to_bits(), value.to_bits());
    }
    assert_eq!(&deck.elements()[4].args[1..], ["m", "0"]);
    Ok(())
}

#[test]
fn gf180_zero_voltage_coefficients_lower_to_linear_resistors() -> Result<()> {
    let input = cards(
        ".temp 35
.options tnom=25
.subckt ppolyf_u_1k 1 2 r_temp=1.25 r0=1200 r_vc1=0 r_vc2=0 tc=.01
R1 1 2 r='r_temp*(r0 + 0*abs(v(1,2)))' m=2 tc1=tc
R2 1 2 r='r_temp*(r0 + r_vc1*abs(v(1,2)) + v(1,2)^2*r_vc2)'
.ends
.subckt npolyf_u 1 2 r0=800 r_vc1=0 r_vc2=0
Rn 1 2 r='r0*(1 + abs(v(1,2))*r_vc1 + r_vc2*v(1,2)**2)'
.ends
Xzero a b ppolyf_u_1k m=3
Xlive c d ppolyf_u_1k r_vc1=.01
Xnzero e f npolyf_u m=2
Xnlive g h npolyf_u r_vc2=.01
Xexact p 0 ppolyf_u_1k r_temp=1 r0=1024 tc=0 m=2",
    );
    let (_, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
    let mut linear = BTreeMap::new();
    let mut laws = BTreeMap::new();
    for (device, _) in extra {
        match device {
            Extra::Resistor(name, pins, Resistance::Folded(r)) => {
                linear.insert(name, (pins, r));
            }
            Extra::Behavior {
                name,
                p,
                n,
                mut expr,
                kind: crate::devices::BehaviorKind::Resistance { .. },
                ..
            } => {
                assert!(!expr.independent(false));
                expr.bind(&mut |probe| {
                    assert_eq!(probe, &Expr::Voltage(p.clone(), n.clone()));
                    Ok(Expr::Input(0))
                })?;
                laws.insert(name, ([p, n], expr));
            }
            _ => panic!("unexpected device"),
        }
    }
    assert_eq!(linear.len(), 1);
    assert_eq!(linear["xexact.r1"], (["p".into(), "0".into()], 256.));
    assert_eq!(laws.len(), 7);
    assert_eq!(laws["xzero.r1"].0, ["a", "b"]);
    assert_eq!(laws["xnzero.rn"].0, ["e", "f"]);
    for v in [-9_f64, 0., 9.] {
        let r = |name: &str| laws[name].1.value(&[v], 0.);
        assert_eq!(r("xzero.r1"), 1500. * (1.1 / 2. / 3.));
        assert_eq!(r("xzero.r2"), 500.);
        assert_eq!(r("xlive.r1"), 1500. * (1.1 / 2.));
        assert_eq!(r("xnzero.rn"), 400.);
        assert_eq!(r("xlive.r2"), 1.25 * (1200. + 0.01 * v.abs()));
        assert_eq!(r("xnlive.rn"), 800. * (1. + 0.01 * v.powi(2)));
        assert_eq!(r("xexact.r2"), 512.);
    }
    Ok(())
}

#[test]
fn resistance_zero_folding_preserves_signed_products_and_sums() -> Result<()> {
    for (law, voltage, expected) in [
        ("0 * v(a)", -1., -0_f64),
        ("v(a) * 0", -0., -0.),
        ("-0.0 * abs(v(a))", 1., -0.),
        ("0 * -abs(v(a))", 1., -0.),
        ("0 + v(a)", -0., 0.),
        ("0 * abs(v(a))", -1., 0.),
    ] {
        let mut expr = Expr::parse(law)?;
        fold_resistance_zeros(&mut expr);
        expr.bind(&mut |_| Ok(Expr::Input(0)))?;
        assert_eq!(
            expr.value(&[voltage], 0.).to_bits(),
            expected.to_bits(),
            "{law}"
        );
    }
    Ok(())
}

#[test]
fn resistance_zero_folding_keeps_overflow_diagnostics() -> Result<()> {
    for (term, voltage) in [
        ("v(a)^1024", 2.),
        ("abs(v(a)**1024)", 2.),
        ("v(a)^2", 1e200),
        ("abs(v(a)*v(a))", 1e200),
    ] {
        let mut expr = Expr::parse(&format!("64 + 0*{term}"))?;
        fold_resistance_zeros(&mut expr);
        expr.bind(&mut |_| Ok(Expr::Input(0)))?;
        assert_eq!(expr.value(&[1.], 0.), 64.);
        assert!(!expr.value(&[voltage], 0.).is_finite(), "{term}");
    }
    Ok(())
}

#[test]
fn resistance_zero_folding_preserves_unknown_branch_errors() -> Result<()> {
    for term in ["i(Vmissing)", "abs(i(Vmissing))"] {
        let input = cards(&format!("R1 a 0 R={{64 + 0*{term}}}"));
        let (_, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
        let stamp = |builder: &mut zams_solve::CircuitBuilder| {
            crate::devices::stamp(
                &BTreeMap::new(),
                (&extra, &BTreeMap::new()),
                false,
                false,
                1e12,
                builder,
                (false, None),
            )
        };
        let err = stamp(&mut zams_solve::CircuitBuilder::new()).unwrap_err();
        assert!(
            err.to_string()
                .contains("unknown controlling branch vmissing"),
            "{err}"
        );
        let mut builder = zams_solve::CircuitBuilder::new();
        let node = builder.node("a");
        builder.dependent_voltage("vmissing", node, zams_solve::GROUND)?;
        stamp(&mut builder)?;
    }
    Ok(())
}

#[test]
fn resistance_zero_folding_keeps_dtemp_noise_temperature() -> Result<()> {
    let input = cards(".temp 35\nR1 a 0 R={64 + 0*abs(v(a))} dtemp=7");
    let (_, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
    let [(
        Extra::Behavior {
            kind: crate::devices::BehaviorKind::Resistance { kelvin, .. },
            expr,
            ..
        },
        _,
    )] = extra.as_slice()
    else {
        panic!("expected device-specific thermal noise")
    };
    assert_eq!(kelvin.to_bits(), (42_f64 + 273.15).to_bits());
    assert_eq!(expr.constant_value()?, 64.);
    Ok(())
}

#[test]
fn resistance_zero_folding_requires_exact_scaled_reciprocal() -> Result<()> {
    let input = cards("R1 a 0 R={20 + 0*abs(v(a))} m=2\nR2 b 0 R={20 + 0*abs(v(b))} m=5");
    let (_, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
    let [(Extra::Behavior { expr, .. }, _), (Extra::Resistor(_, _, Resistance::Folded(exact)), _)] =
        extra.as_slice()
    else {
        panic!("expected only the exact reciprocal to lower")
    };
    let r = expr.constant_value()?;
    assert_eq!(r, 10.);
    assert_ne!((3. / r).to_bits(), (3. * r.recip()).to_bits());
    assert_eq!(*exact, 4.);
    assert_eq!((3. / exact).to_bits(), (3. * exact.recip()).to_bits());
    Ok(())
}

#[test]
fn resistance_zero_folding_requires_structural_zeros_and_safe_operands() -> Result<()> {
    let fold = |s: &str| -> Result<Expr> {
        let mut expr = Expr::parse(s)?;
        fold_resistance_zeros(&mut expr);
        Ok(expr)
    };
    assert_eq!(fold("42 - (0 / 2)*abs(i(vs))")?.constant_value()?, 42.);
    assert_eq!(fold("-0 + 0")?.constant_value()?.to_bits(), 0);
    for s in ["0 * -1", "0 / -1", "-0.0 - 0"] {
        assert_eq!(
            fold(s)?.constant_value()?.to_bits(),
            (-0_f64).to_bits(),
            "{s}"
        );
    }
    for s in [
        "42 + (1-1)*v(a)",
        "42 + -0.0*v(a)",
        "42 + (0 * -1)*v(a)",
        "42 + 0/v(a)",
        "42 + 0*(1/v(a))",
        "42 + 0*sqrt(v(a))",
        "42 + 0*v(a) + time",
    ] {
        assert!(!fold(s)?.independent(false), "{s}");
    }
    for s in ["42 + 0/0", "42 + 0*exp(1000)", "42 + 0*(1/0)"] {
        assert!(fold(s)?.constant_value().is_err(), "{s}");
    }
    for v in [-0., f64::NAN, f64::INFINITY] {
        let mut expr = Expr::parse("vc*abs(v(a))")?;
        expr.bind(&mut |e| match e {
            Expr::Name(_) => Ok(Expr::Number(v)),
            _ => Ok(e.clone()),
        })?;
        fold_resistance_zeros(&mut expr);
        assert!(!expr.independent(false));
    }
    Ok(())
}

#[test]
fn gf180_ppolyf_u_1k_and_cap_mim_2f0_m4m5_noshield() -> Result<()> {
    // Reduced terminal sheet and substrate pair, plus the MIM model default.
    let deck = elaborate(
        ".temp 35
.subckt ppolyf_u_1k 1 2 3 r_length=4u r_width=2u dtemp=0
.model ppolyf_u_1k_t r rsh=85.45 tc1=-7.92e-3 tc2=4.25e-5 tnom=25
.model fox_sub c cox=8.85e-5 tc1=.002 tc2=.00003 tnom=25
rt1 1 2 ppolyf_u_1k_t l=1u w=r_width dtemp=dtemp
c1 1 3 fox_sub l='r_length/2' w=r_width dtemp=dtemp
.ends
.subckt cap_mim_2f0_m4m5_noshield p n w=4 l=5 dtemp=0
.model mim c cap='2f*w*l' tc1=1.46e-5 tc2=-5.55e-8 tnom=25
c_cap p n mim dtemp=dtemp
.ends
Xr a b 0 ppolyf_u_1k dtemp=7
Xc b 0 cap_mim_2f0_m4m5_noshield dtemp=-4",
    )?;
    let expected = [
        85.45_f64 * (1. + 17. * (-7.92e-3 + 17. * 4.25e-5)) * 0.5,
        8.85e-5 * 2e-6 * 2e-6 * (1. + 17. * (0.002 + 17. * 0.00003)),
        2e-15 * 4. * 5. * (1. + 6. * (1.46e-5 - 6. * 5.55e-8)),
    ];
    assert_eq!(deck.elements().len(), expected.len());
    for (element, value) in deck.elements().iter().zip(expected) {
        assert_eq!(element.args[0].parse::<f64>()?.to_bits(), value.to_bits());
    }
    Ok(())
}

fn op_bits(deck: &SpiceDeck) -> Result<Vec<u64>> {
    assert!(deck.libraries.is_empty());
    // These tests use only built-in devices.
    let mut circuit = unsafe { deck.build_circuit()? };
    let op = circuit.operating_point(None, None, &zams_solve::linear::Backend::Auto)?;
    Ok(op.iter().map(|x| x.to_bits()).collect())
}

// One master per call exercises the ordinary expansion path with the same
// model hoisting, generated definition IDs and native hierarchy reader.
fn mos_array(count: usize, shared: bool, model: &str) -> Cards {
    let mut src = String::from("Vdd vdd 0 1.8\nVg g 0 1.1\n.param unit=1u\n");
    for i in 0..count {
        let master = if shared { 0 } else { i };
        if master == i {
            writeln!(
                src,
                ".subckt Fet{i} d g w=0 l=0
.param vt={{.4+w/l*.01}}
{model}
M.A d g 0 0 nch w={{w}} l={{l}}
.ends"
            )
            .unwrap();
        }
        writeln!(src, "R{i} vdd d{i} 1k").unwrap();
        if i % 2 == 0 {
            writeln!(src, "X.{i} d{i} g FET{master} l=1u w=2u").unwrap();
        } else {
            writeln!(src, "X.{i} d{i} g fet{master} w={{unit*2}} l={{unit}}").unwrap();
        }
    }
    cards(&src)
}

#[test]
fn repeated_mos_wrappers_expand_and_bind_once() -> Result<()> {
    for (model, bins) in [
        (".model nch nmos level=54 version=4.5.0 vth0={vt}", 0),
        (
            ".model nch.1 nmos level=54 version=4.5.0 lmin=0 lmax=2u wmin=0 wmax=3u vth0={vt}
.model nch.2 nmos level=54 lmin=0 lmax=2u wmin=3u wmax=4u vth0={unused}",
            1,
        ),
    ] {
        for count in [1, 2, 8] {
            let run = |shared| -> Result<_> {
                let input = mos_array(count, shared, model);
                let (deck, _, _, _, _, router, ..) =
                    Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
                let expansions = if shared { 1 } else { count };
                assert_eq!(router.wrapper_hits, count - expansions);
                assert_eq!(router.bin_bindings, bins * expansions);
                assert_eq!(router.cards.len(), 1);
                assert_eq!(deck.models.len(), 1);
                let (name, card) = deck.models.first_key_value().unwrap();
                let route = &router.cards[name];
                assert!(route.requires_descriptor);
                let devices = deck.elements();
                assert_eq!(devices.len(), 2 + 2 * count);
                for i in 0..count {
                    let mos = &devices[3 + 2 * i];
                    assert_eq!(mos.name, format!("x%2e{i}.m%2ea"));
                    assert_eq!(mos.nodes[0], format!("d{i}"));
                    assert_eq!(&mos.args[0], name);
                }
                Ok((
                    format!("{deck:?}"),
                    card.numeric
                        .iter()
                        .map(|(_, v)| v.to_bits())
                        .collect::<Vec<_>>(),
                    route
                        .bounds
                        .values()
                        .map(|v| v.to_bits())
                        .collect::<Vec<_>>(),
                ))
            };
            assert_eq!(run(true)?, run(false)?);
        }
    }
    Ok(())
}

#[test]
fn mos_wrapper_operating_points_match_on_one_and_twenty_threads() -> Result<()> {
    for count in [1, 2, 8] {
        let model = ".model nch __cli_nmos1 vto={vt} kp=100u lambda=.02";
        let input = mos_array(count, true, model);
        let unique = mos_array(count, false, model);
        let template = Template::new(&input, 0)?;
        let run = |t: &Template| -> Result<_> {
            let (deck, _, _, _, _, router, ..) = t.elaborate(0, &mut BTreeSet::new())?;
            Ok((op_bits(&deck)?, router.wrapper_hits))
        };
        let (expected, hits) = run(&Template::new(&unique, 0)?)?;
        assert_eq!(hits, 0);
        assert_eq!(run(&template)?, (expected.clone(), count - 1));
        std::thread::scope(|s| {
            let workers: Vec<_> = (0..20)
                .map(|_| s.spawn(|| run(&template).unwrap()))
                .collect();
            for worker in workers {
                assert_eq!(worker.join().unwrap(), (expected.clone(), count - 1));
            }
        });
    }
    Ok(())
}

#[test]
fn mos_wrapper_replay_keeps_local_routes_and_include_diagnostics() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("devices.sp");
    let models = dir.0.join("models.inc");
    std::fs::write(
        &models,
        ".model nch.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=3u vth0={vt}
.model aux pmos level=77 vth0={-vt}",
    )?;
    std::fs::write(
        &path,
        "local routes
.subckt fet d vt=0
.include models.inc
M1 d g mid.% 0 nch l=1u w=2u
M2 mid.% g 0 0 aux l=1u w=2u
.ends
X.A a fet vt=.4
X%B b fet vt=.4000000000000001
X.C c FET vt={.2+.2}
.tran 1n 10n",
    )?;
    let input = Cards::load(&path)?;
    let mut inputs = BTreeSet::new();
    // Standalone transient witnesses retain every qualified model, even
    // when the expansion pass has already reused an earlier wrapper.
    let (mut deck, _, _, _, _, router, ..) =
        Template::with_pins(&input, 0, None, DrawKey::default())?.elaborate(0, &mut inputs)?;
    assert!(inputs.contains(&models.canonicalize()?));
    assert_eq!(router.wrapper_hits, 1);
    assert_eq!(router.bin_bindings, 2);
    assert_eq!(router.cards.len(), 6);
    for (i, path) in ["x%2ea", "x%25b", "x%2ec"].into_iter().enumerate() {
        let top = &deck.elements()[i * 2];
        let bottom = &deck.elements()[i * 2 + 1];
        assert_eq!(top.nodes[2], format!("{path}.mid%2e%25"));
        assert_eq!(top.nodes[2], bottom.nodes[0]);
        let vt = if i == 1 { 0.4000000000000001_f64 } else { 0.4 };
        for (e, name, threshold, line) in [(top, "nch%2e1", vt, 1), (bottom, "aux", -vt, 2)] {
            let key = format!("{path}.{name}");
            assert_eq!(e.args[0], key);
            assert_eq!(router.cards[&key].source.as_ref().unwrap().line, line);
            let value = deck.models[&key]
                .numeric
                .iter()
                .find(|(k, _)| k == "vth0")
                .unwrap()
                .1;
            assert_eq!(value.to_bits(), threshold.to_bits());
        }
    }
    assert_eq!(
        router.bind(&mut deck, &[]).unwrap_err().to_string(),
        format!(
            "{}:2: model x%2ea.aux requires loaded OSDI descriptor bsimbulk",
            models.display()
        )
    );
    Ok(())
}

#[test]
fn mos_wrapper_draws_are_never_replayed() -> Result<()> {
    let input = mos_array(8, true, ".model nch nmos level=54 vth0={agauss(vt,.01,1)}");
    let (deck, _, _, _, _, router, ..) =
        Template::new(&input, 93)?.elaborate(0, &mut BTreeSet::new())?;
    assert_eq!(router.wrapper_hits, 0);
    assert_eq!(router.cards.len(), 8);
    let values: BTreeSet<_> = deck
        .models
        .values()
        .map(|card| {
            card.numeric
                .iter()
                .find(|(k, _)| k == "vth0")
                .unwrap()
                .1
                .to_bits()
        })
        .collect();
    assert_eq!(values.len(), 8);
    Ok(())
}

#[test]
fn child_table_reuses_inherited_keys_and_restores_deferred_bindings() -> Result<()> {
    let input = cards(
        ".subckt cell p hidden=1 gain=2
.if gain
.param offset=3 local={offset+gain}
.endif
Xnested p sibling
.ends
.subckt sibling p
.temp {hidden}
.ends",
    );
    let root = Block::read(&mut input.lines.iter(), None)?;
    let parent = Scope {
        env: [
            ("untouched".into(), 1.),
            ("hidden".into(), 5.),
            ("gain".into(), -0.),
            ("offset".into(), 1.0000000000000002),
        ]
        .into_iter()
        .collect(),
        ..Scope::point(Env::new())
    };
    let frame = Frame {
        block: &root,
        scope: &parent,
        models: &ModelIndex::default(),
        bipolar: false,
        declarations: &BTreeMap::new(),
        definitions: &RefCell::default(),
    };
    let child = Scope {
        path: "x1".into(),
        env: parent.env.child(),
        deferred_args: BTreeSet::from(["hidden".into()]),
        ..Scope::point(Env::from([("gain".into(), 7.)]))
    };
    assert!(std::ptr::eq(
        child.env.get("untouched").unwrap(),
        parent.env.get("untouched").unwrap(),
    ));
    let mut expansion = Expansion {
        collecting_temperature: true,
        ..Default::default()
    };
    expansion.render(&root.children["cell"], &[frame], child, &mut Vec::new())?;
    // The unresolved argument also shadows the global in Xnested.
    assert_eq!(expansion.selected_temperature.operating, None);
    assert!(expansion
        .deferred_temperature_error
        .as_deref()
        .is_some_and(|e| e.contains("hidden")));
    let next = parent.env.child();
    for (name, value) in [
        ("hidden", 5_f64),
        ("gain", -0.),
        ("offset", 1.0000000000000002),
    ] {
        assert_eq!(next.get(name).unwrap().to_bits(), value.to_bits(), "{name}");
    }
    assert!(!next.contains_key("local"));
    Ok(())
}

#[test]
fn nested_siblings_preserve_lexical_values_and_named_draws_across_threads() -> Result<()> {
    let input = cards(
        ".param shared=agauss(1000,2,1)
V1 rail 0 1
R1 rail out 100
.subckt bank p base=2
.subckt leaf p delta=0
.if delta
.param base=30
.endif
.param jitter=agauss(0,1,1)
Rload p 0 {shared+base+delta+jitter}
.ends
.subckt caller p base=7
Xhot p leaf delta={base}
Xcold p leaf
.ends
Xwrap p caller
Xlast p leaf
.ends
Xa out bank base=11
Xb out bank",
    );
    let template = Template::new(&input, 19)?;
    let sample = |run| -> Result<Vec<u64>> {
        let deck = template.elaborate_run(0, run, &mut BTreeSet::new())?.0;
        let seed = DrawKey::new(19, run);
        let shared = value(
            "agauss(1000,2,1)",
            &Env::new(),
            seed.named("").named("shared"),
        )?;
        let mut loads = 0;
        for element in deck.elements() {
            let Some(path) = element.name.strip_suffix(".rload") else {
                continue;
            };
            // The caller supplies both the explicit argument and the
            // free parameter. A selected local declaration takes priority.
            let (base, delta) = if path.ends_with(".xhot") {
                (30., 7.)
            } else if path.ends_with(".xcold") {
                (7., 0.)
            } else if path.starts_with("xa.") {
                (11., 0.)
            } else {
                (2., 0.)
            };
            let jitter = value(
                "agauss(0,1,1)",
                &Env::new(),
                seed.named(path).named("jitter"),
            )?;
            let actual = element.args[0].parse::<f64>()?;
            assert_eq!(
                actual.to_bits(),
                (shared + base + delta + jitter).to_bits(),
                "{path}"
            );
            loads += 1;
        }
        assert_eq!(loads, 6);
        op_bits(&deck)
    };
    let serial = (0..20).map(sample).collect::<Result<Vec<_>>>()?;
    assert_ne!(serial[0], serial[1]);
    std::thread::scope(|scope| {
        let threads: Vec<_> = (0..20)
            .map(|run| scope.spawn(move || sample(run).unwrap()))
            .collect();
        for (thread, expected) in threads.into_iter().zip(serial) {
            assert_eq!(thread.join().unwrap(), expected);
        }
    });
    Ok(())
}

#[test]
fn forwarded_nodes_and_local_models_share_the_declaring_prefix() {
    let parent = Scope {
        path: "x1.x%2e2".into(),
        definition: "cell".into(),
        ..Default::default()
    };
    let globals = BTreeSet::from(["v.dd".into()]);
    let pin = parent.node_binding("a.%", &globals);
    let child = Scope {
        path: parent.name("X3"),
        ports: BTreeMap::from([("p".into(), pin.clone())]),
        ..Default::default()
    };
    let forwarded = child.node_binding("p", &globals);
    assert!(Rc::ptr_eq(&pin.local, &forwarded.local));
    assert_eq!(child.node("P", &globals), "x1.x%2e2.a%2e%25");
    assert_eq!(child.node("GND", &globals), "0");
    assert_eq!(child.node("V.DD", &globals), "v%2edd");
    assert!(child.prefix.get().is_none());

    let lines = cards(".model j.a d is=1e-14\n.model j%b d is=2e-14");
    let mut cache = ModelCache::default();
    for (name, line) in ["j.a", "j%b"].into_iter().zip(&lines.lines) {
        cache.record(&parent.definition, &parent, name, &line.text, false, None);
    }
    let prefix = forwarded.prefix.as_ref().unwrap();
    let models = &cache.definitions["cell"];
    assert_eq!(models.len(), 2);
    for (key, model) in models {
        assert!(Rc::ptr_eq(prefix, model.name.prefix.as_ref().unwrap()));
        assert_eq!(model.name.qualified(), parent.name(key));
    }
    let weak = Rc::downgrade(prefix);
    drop((parent, pin, child, forwarded));
    assert!(weak.upgrade().is_some());
    drop(cache);
    assert!(weak.upgrade().is_none());
}

#[test]
fn deferred_bins_release_forwarded_pins_before_selection() -> Result<()> {
    let input = cards(
        ".model m.1 nmos level=54 lmin=0 lmax=2u wmin=0 wmax=2u vth0={vt}
M1 p g 0 0 m l=1u w=1u",
    );
    let block = Block::read(&mut input.lines.iter(), None)?;
    let parent = Scope {
        path: "xparent".into(),
        ..Default::default()
    };
    let pin = parent.node_binding("net", &BTreeSet::new());
    let prefix = Rc::downgrade(pin.prefix.as_ref().unwrap());
    let scope = Scope {
        path: parent.name("Xchild"),
        ports: BTreeMap::from([("p".into(), pin)]),
        ..Scope::point(Env::from([("vt".into(), 0.45)]))
    };
    drop(parent);
    let mut expansion = Expansion::default();
    let mut out = Vec::new();
    expansion.render(&block, &[], scope, &mut out)?;
    assert!(prefix.upgrade().is_none());
    expansion.finish_bins(&mut out)?;
    assert!(expansion.router.cards.contains_key("xparent.xchild.m%2e1"));
    Ok(())
}

#[test]
fn deep_forwarding_matches_local_models_and_twenty_threads_bit_for_bit() -> Result<()> {
    let mut src = String::from(
        ".step param bias 0.01 0.20 0.01
V1 in 0 {bias}
.subckt cell0 p k=1
.nodeset v(p)={k}
.model j d is={k*1e-14}
D1 p 0 j
.ends\n",
    );
    for depth in 1..=12 {
        writeln!(src, ".subckt cell{depth} p k=1")?;
        writeln!(src, "Xnext p cell{} k={{k+1}}\n.ends", depth - 1)?;
    }
    src.push_str(
        ".subckt wrapper p
R1 p mid.% 1k
Xcall mid.% cell12 k=2
.ends
X.A in wrapper
X%B in wrapper",
    );
    let cached = cards(&src);
    let local = cards(&format!(".param bypass=agauss(0,0,1)\n{src}"));
    let cached = Template::new(&cached, 17)?;
    let local = Template::new(&local, 17)?;
    assert_eq!(cached.point_count(), 20);
    let run = |template: &Template, i, models| -> Result<Vec<u64>> {
        let (deck, extra, ..) = template.elaborate(i, &mut BTreeSet::new())?;
        assert_eq!(deck.models.len(), models);
        assert_eq!(extra.len(), 2);
        for ((device, _), path) in extra.iter().zip(["x%2ea", "x%25b"]) {
            let Extra::Nodeset(node, value) = device else {
                panic!("expected a nodeset");
            };
            assert_eq!(node, &format!("{path}.mid%2e%25"));
            assert_eq!(value.to_bits(), 14f64.to_bits());
        }
        op_bits(&deck)
    };
    let mut serial = Vec::new();
    for i in 0..20 {
        let bits = run(&cached, i, 1)?;
        assert_eq!(bits, run(&local, i, 2)?);
        serial.push(bits);
    }
    assert_ne!(serial[0], serial[19]);
    std::thread::scope(|scope| {
        let threads: Vec<_> = (0..20)
            .map(|i| {
                let cached = &cached;
                scope.spawn(move || run(cached, i, 1).unwrap())
            })
            .collect();
        for (thread, bits) in threads.into_iter().zip(serial) {
            assert_eq!(thread.join().unwrap(), bits);
        }
    });
    Ok(())
}

#[test]
fn shared_diodes_match_local_cards_across_alter_steps_and_temperature_overrides() -> Result<()> {
    let src = ".param factor=1
.step param bias list .1 .15 .2 .25 .3
.step temp list 10 60
.temp 77
.subckt cell p size=1 nominal=25
.option tnom={nominal}
D1 p 0 j area={size}
.model j D(is={factor*1e-14*(temper+273)/300})
.ends
V1 a 0 {bias}
X1 a cell size=1
X2 a cell size=2
X3 a cell size=3 nominal=45
X4 a cell size=4 nominal=45
.alter second
.param factor=2";
    let cached = cards(src);
    // A zero-spread draw deliberately exercises the unshared path.
    let local = cards(&format!(".param bypass=agauss(0,0,1)\n{src}"));
    let cached = Template::new(&cached, 17)?;
    let local = Template::new(&local, 17)?;
    assert_eq!(cached.point_count(), 20);
    let run = |template: &Template, i, count| -> Result<Vec<u64>> {
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(deck.models.len(), count);
        assert!(matches!(deck.options["temp"].parse::<f64>()?, 10. | 60.));
        op_bits(&deck)
    };
    let mut serial = Vec::new();
    for i in 0..20 {
        let bits = run(&cached, i, 2)?;
        assert_eq!(bits, run(&local, i, 4)?);
        serial.push(bits);
    }
    assert_ne!(serial[0], serial[10]);
    std::thread::scope(|scope| {
        let handles: Vec<_> = (0..20)
            .map(|i| {
                let cached = &cached;
                scope.spawn(move || run(cached, i, 2).unwrap())
            })
            .collect();
        for (thread, bits) in handles.into_iter().zip(serial) {
            assert_eq!(thread.join().unwrap(), bits);
        }
    });
    Ok(())
}

#[test]
fn mismatch_draws_stay_local_even_when_values_coincide() -> Result<()> {
    for rhs in [
        "{gauss(1e-14,.1,3)}",
        "{agauss(1e-14,1e-15,3)}",
        "{agauss(1e-14,0,3)}",
    ] {
        let input = cards(&format!(
            ".subckt cell a\n.model j d is={rhs}\nD1 a 0 j\n.ends\nX1 p cell\nX2 p cell\nV1 p 0 .3"
        ));
        let template = Template::new(&input, 93)?;
        for run in 0..4 {
            let deck = template.elaborate_run(0, run, &mut BTreeSet::new())?.0;
            let mut reference = String::from("V1 p 0 .3\n");
            for path in ["x1", "x2"] {
                let seed = template.draw_key(run).named(path).named("j").named("is");
                let expected = value(rhs, &Env::new(), seed)?;
                let model = &deck.models[&format!("{path}.j")];
                assert_eq!(model.numeric[0].1.to_bits(), expected.to_bits());
                writeln!(
                    reference,
                    ".model {path} d is={expected:e}\nD{path} p 0 {path}"
                )?;
            }
            let reference = parse_spice_lines(cards(&reference).lines)?;
            assert_eq!(op_bits(&deck)?, op_bits(&reference)?);
        }
    }
    Ok(())
}

#[test]
fn aliases_preserve_lexical_shadowing_bare_reads_and_user_names() -> Result<()> {
    let input = cards(
        r#".model __ZAMS_MCACHE_1 mos4 vth0=.7
.subckt cell p v=1
.subckt leaf a
N1 a 0 j
.ends
X1 p leaf
.model j mos4 vth0=v label="fast"
.subckt inner a
N2 a 0 j
.model j mos4 vth0={v-v} label="slow"
.ends
X2 p inner
.ends
X1 p cell v=1
X2 p cell v=1
X3 p cell v=1.0000000000000002
X4 p cell v=1.0000000000000002
N3 p 0 __zams_mcache_1"#,
    );
    let deck = Template::new(&input, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    // Both v-v results are +0, but the two dependencies differ by one ULP.
    assert_eq!(deck.models.len(), 5);
    let devices = deck.elements();
    assert_eq!(devices.len(), 9);
    assert_eq!(devices[8].args[0], "__zams_mcache_1");
    for (i, e) in devices[..8].iter().enumerate() {
        let model = &deck.models[&e.args[0]];
        let value: f64 = if i < 4 { 1. } else { 1.0000000000000002 };
        let (x, label) = if i % 2 == 0 {
            (value, "fast")
        } else {
            (0., "slow")
        };
        assert_eq!(model.numeric[0].1.to_bits(), x.to_bits());
        assert_eq!(model.strings[0].1, label);
    }
    Ok(())
}

#[test]
fn evaluated_cards_match_across_spellings_but_keep_signed_zero_and_strings() -> Result<()> {
    let input = cards(
        r#".subckt cell p
.model a mos4 vth0={0} label="fast"
.model b MOS4 (VTH0=0.00 label="fast")
.model c mos4 vth0=-0 label="fast"
.model d mos4 vth0=0 label="slow"
N1 p 0 a
N2 p 0 b
N3 p 0 c
N4 p 0 d
.ends
X1 a cell
X2 b cell"#,
    );
    let deck = Template::new(&input, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    assert_eq!(deck.models.len(), 3);
    let (groups, remainder) = deck.elements().as_chunks::<4>();
    assert_eq!(groups.len(), 2);
    assert!(remainder.is_empty());
    for devices in groups {
        assert_eq!(devices[0].args[0], devices[1].args[0]);
        for (i, e) in devices.iter().enumerate() {
            let card = &deck.models[&e.args[0]];
            let value: f64 = if i == 2 { -0. } else { 0. };
            assert_eq!(card.numeric[0].1.to_bits(), value.to_bits());
            assert_eq!(card.strings[0].1, if i == 3 { "slow" } else { "fast" });
        }
    }
    Ok(())
}

#[test]
fn bjt_substrate_and_area_are_not_model_references() -> Result<()> {
    let input = cards(
        ".model root npn
.subckt cell c b area=2
Q1 c b 0 sub root
Q2 c b 0 sub area
Q3 c b 0 sub area={area+1}
Q4 c b 0 sub area m=2
.model sub npn is={1e-16}
.ends
X1 a b cell
X2 a b cell",
    );
    let deck = Template::new(&input, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    let elements = deck.elements();
    assert_eq!(elements[0].nodes[3], "x1.sub");
    assert_eq!(elements[0].args[0], "root");
    // Native solvers may fold M into area or store it separately.
    let native = parse_spice_lines(input.lines.clone())?;
    let multiplied_area = native.elements()[3].args[1].parse::<f64>()?;
    for (element, area) in elements[1..4].iter().zip([2., 3., multiplied_area]) {
        assert_eq!(element.args[0], "__zams_mcache_1");
        assert_eq!(element.args[1].parse::<f64>()?, area);
    }
    Ok(())
}

#[test]
fn standalone_transient_witness_preserves_model_names_per_plan() -> Result<()> {
    let mut input = cards(
        ".subckt cell p
.model j d is={1e-14}
D1 p 0 j
.ends
X1 a cell
X2 b cell
.tran 1n 10n",
    );
    let point = |input: &Cards| {
        crate::deck::DeckPlan::new(input, &BTreeMap::new(), None)?.point(0, &Default::default())
    };
    for analysis in [Some("tran"), None, Some("tran")] {
        input.analysis = analysis.map(str::to_owned);
        let deck = point(&input)?;
        let [first, second] = deck.elements() else {
            panic!("expected two diodes");
        };
        if analysis.is_none() {
            assert_eq!(first.args[0], "x1.j");
            assert_eq!(second.args[0], "x2.j");
        } else {
            assert_eq!(first.args[0], second.args[0]);
        }
    }
    input.analysis = None;
    input.lines.pop();
    assert_eq!(point(&input)?.models.len(), 1);
    Ok(())
}

#[test]
fn local_tnom_keeps_mos1_osdi_and_foundry_cards_in_each_instance() -> Result<()> {
    let src = ".option tnom=27
.subckt cell p
.option tnom=65
.model mos __cli_nmos1 vto={0.4}
.model native mos4 vth0={0.5}
.model foundry nmos level=54 vth0=0.6
.model bipolar NPN level=9
.model j D is=1e-14
M1 p p 0 0 mos
N1 p p 0 0 native
M2 p p 0 0 foundry
Q1 p p 0 0 bipolar
D1 p 0 j
.ends
X1 a cell";
    let single = elaborate(src)?;
    let pair = elaborate(&format!("{src}\nX2 b cell"))?;
    // Only the diode can carry its local default to the root.
    assert_eq!(single.models.len(), 5);
    assert_eq!(pair.models.len(), 9);
    assert_eq!(pair.elements().len(), 10);
    for (i, devices) in pair.elements().as_chunks::<5>().0.iter().enumerate() {
        for (element, name) in devices.iter().zip(["mos", "native", "foundry", "bipolar"]) {
            assert_eq!(element.args[0], format!("x{}.{name}", i + 1));
            let original = &single.models[&format!("x1.{name}")];
            let repeated = &pair.models[&element.args[0]];
            assert_eq!(repeated.model_type, original.model_type);
            assert_eq!(repeated.numeric, original.numeric);
        }
        let diode = &pair.models[&devices[4].args[0]];
        assert_eq!(diode.numeric, single.models["x1.j"].numeric);
        assert!(diode.numeric.contains(&("tnom".into(), 65.)));
    }
    Ok(())
}

#[test]
fn sibling_calls_inherit_the_callers_nominal_temperature() -> Result<()> {
    let src = ".option tnom=35
.subckt leaf p
.model j d is={1e-14}
D1 p 0 j
.ends
.subckt wrapper p
.option tnom=60
X1 p leaf
X2 p leaf
.ends
X1 p wrapper
V1 p 0 .35";
    let shared = elaborate(src)?;
    let local = elaborate(&format!(".param bypass=gauss(0,0,1)\n{src}"))?;
    assert_eq!(shared.models.len(), 1);
    assert_eq!(local.models.len(), 2);
    // Older solvers inherit 60 from the caller. Lexical solvers leave
    // the card at the root default of 35. Follow native expansion exactly.
    let native = parse_spice_lines(cards(src).lines)?;
    assert_eq!(
        shared.models["__zams_mcache_1"].numeric,
        native.models["x1.x1.j"].numeric
    );
    assert_eq!(op_bits(&shared)?, op_bits(&local)?);
    Ok(())
}

#[test]
fn hoisted_junctions_match_native_tnom_across_sibling_scopes() -> Result<()> {
    let src = ".option tnom=35
.subckt library p
.option tnom=45
.model outer d is=3e-15
.subckt leaf p
.model j d is={1e-14}
.model n npn is=1e-15
.model b pnp is=2e-15
.model fixed d tnom=23
D1 p 0 j
Q1 p p 0 n
Q2 0 0 p b
D2 p 0 fixed
D3 p 0 outer
.ends
.subckt caller p nominal=60
.option tnom={nominal}
X1 p leaf
X2 p leaf
.ends
Xa p caller
Xb p caller nominal=75
.ends
Xlib1 p library
Xlib2 p library
V1 p 0 .35";
    let native = parse_spice_lines(cards(src).lines)?;
    let shared = elaborate(src)?;
    assert_eq!(native.models.len(), 34);
    assert_eq!(shared.elements().len(), 41);
    for (cached, original) in shared.elements()[..40].iter().zip(native.elements()) {
        assert!(cached.args[0].starts_with("__zams_mcache_"));
        let model = &shared.models[&cached.args[0]];
        let expected = &native.models[&original.args[0]];
        assert_eq!(model.model_type, expected.model_type);
        assert_eq!(model.numeric, expected.numeric, "{}", original.args[0]);
        if original.args[0].ends_with(".outer") {
            assert!(model.numeric.contains(&("tnom".into(), 45.)));
        }
    }
    assert_eq!(op_bits(&shared)?, op_bits(&native)?);
    Ok(())
}

#[test]
fn a_late_included_draw_keeps_the_whole_point_local() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("test.sp");
    std::fs::write(dir.0.join("draw.inc"), ".param mismatch=AGAUSS(0,0,1)")?;
    std::fs::write(
        &path,
        "included mismatch
.subckt cell p draw=0
.if draw
.include draw.inc
.endif
.model j d is={1e-14}
D1 p 0 j
.ends
X1 p cell
X2 p cell
X3 p cell draw=1
V1 p 0 .3",
    )?;
    let input = Cards::load(&path)?;
    let deck = Template::new(&input, 91)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    for i in 1..=3 {
        assert!(deck.models.contains_key(&format!("x{i}.j")));
    }
    Ok(())
}

#[test]
fn compiled_bin_keys_distinguish_bounds_and_strings() -> Result<()> {
    let input = cards(
        ".subckt cell d
.model a.1 nmos level=54 version=4.5.0 lmin=0 lmax=1 wmin=0 wmax=1
.model b.1 nmos level=54 version=4.6.0 lmin=0 lmax=1 wmin=0 wmax=1
.model c.1 nmos level=54 version=4.5.0 lmin=0 lmax=2 wmin=0 wmax=1
M1 d d 0 0 a w=.5 l=.5
M2 d d 0 0 b w=.5 l=.5
M3 d d 0 0 c w=.5 l=.5
.ends
X1 p cell
X2 p cell",
    );
    let (deck, _, _, _, _, router, ..) =
        Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
    assert_eq!(deck.models.len(), 3);
    for (i, e) in deck.elements().iter().enumerate() {
        let name = &e.args[0];
        assert_eq!(
            deck.models[name].strings[0].1,
            ["4.5.0", "4.6.0", "4.5.0"][i % 3]
        );
        assert_eq!(router.cards[name].bounds["lmax"], [1., 1., 2.][i % 3]);
    }
    Ok(())
}

#[test]
fn repeated_parameter_include_preserves_large_deck_operating_point() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("diodes.sp");
    std::fs::write(
        dir.0.join("params.inc"),
        ".param saturation={base*(1+corner)}\n.param base=1e-14",
    )?;
    let mut src = String::from(
        "parallel diodes
V1 rail 0 .6
R1 rail out 100
.subckt cell p corner=0 size=1
.include params.inc
.model j d is={saturation}
D1 p 0 j area={size}
.ends\n",
    );
    for i in 0..400 {
        writeln!(src, "X{i} out cell corner={} size={}", i % 2, i + 1)?;
    }
    let run = |src: &str, count| -> Result<Vec<u64>> {
        std::fs::write(&path, src)?;
        let input = Cards::load(&path)?;
        let deck = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())?
            .0;
        assert_eq!(deck.models.len(), count);
        assert_eq!(deck.elements().len(), 402);
        op_bits(&deck)
    };
    let shared = run(&src, 2)?;
    // An unused zero-spread draw keeps the same circuit on the local path.
    src.push_str(".param bypass=gauss(0,0,1)\n");
    assert_eq!(shared, run(&src, 400)?);
    Ok(())
}

#[test]
fn hundreds_of_wrappers_share_only_the_selected_cards() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("test.sp");
    let inc = dir.0.join("models.inc");
    std::fs::write(
        &inc,
        ".param threshold={.4+corner*.1}
.model family.1 nmos level=54 version=4.5.0 lmin=0 lmax=1e-5 wmin=0 wmax=1e-5 vth0={threshold}
.model family.2 nmos level=54 lmin=0 lmax=1e-5 wmin=1e-5 wmax=2e-5 vth0={undefined}",
    )?;
    let mut src = String::from(
        "wrappers
.option scale=1u
.subckt cell d g w=1 l=1 mult=1 corner=0
.include models.inc
M1 d g 0 0 family w={w} l={l} m={mult} nf={mult} as={w} ad={l} dtemp={mult}
.ends\n",
    );
    for i in 0..400 {
        writeln!(
            src,
            "X{i} d g cell w={} l={} mult={} corner={}",
            i % 9 + 1,
            i % 7 + 1,
            i + 1,
            i % 2
        )?;
    }
    std::fs::write(&path, src)?;
    let input = Cards::load(&path)?;
    let template = Template::new(&input, 0)?;
    let mut inputs = BTreeSet::new();
    let (deck, _, _, _, _, router, ..) = template.elaborate(0, &mut inputs)?;
    assert!(inputs.contains(&inc.canonicalize()?));
    assert_eq!(deck.models.len(), 2);
    assert_eq!(router.cards.len(), 2);
    assert_eq!(deck.elements().len(), 400);
    for (i, e) in deck.elements().iter().enumerate() {
        assert_eq!(e.name, format!("x{i}.m1"));
        assert_eq!(e.args[0], format!("__zams_mcache_{}", i % 2 + 1));
        let model = &deck.models[&e.args[0]];
        assert_eq!(model.strings, [("version".into(), "4.5.0".into())]);
        assert!(model.numeric.contains(&("vth0".into(), [0.4, 0.5][i % 2])));
        let params: Env = e.args[1..]
            .as_chunks::<2>()
            .0
            .iter()
            .map(|[k, v]| (k.clone(), v.parse().unwrap()))
            .collect();
        let (w, l, m) = ((i % 9 + 1) as f64, (i % 7 + 1) as f64, (i + 1) as f64);
        assert_eq!((params["w"], params["l"]), (w * 1e-6, l * 1e-6));
        assert_eq!((params["as"], params["ad"]), (w * 1e-12, l * 1e-12));
        assert_eq!((params["m"], params["nf"], params["dtemp"]), (m, m, m));
    }
    Ok(())
}
