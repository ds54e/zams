use super::*;

#[test]
fn nested_temperature_include_preserves_list_origin_and_signed_zero() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("nested.sp");
    std::fs::write(
        &path,
        "corners
.if 1
.include outer.inc
.else
.include absent.inc
.endif
.step param gain list 0 1
V1 out 0 {temper}
.alter replacement
.if gain
.include other.inc
.endif",
    )?;
    std::fs::write(dir.0.join("outer.inc"), ".if 1\n.include inner.inc\n.endif")?;
    for name in ["inner.inc", "other.inc"] {
        std::fs::write(dir.0.join(name), ".temp -0.0 25")?;
    }
    let cards = Cards::load(&path)?;
    let plan = Template::new(&cards, 0)?;
    assert_eq!(plan.axes(), ["alter", "temp", "gain"]);
    assert_eq!(plan.point_count(), 8);
    for (i, temp) in [-0.0_f64, -0., 25., 25., -0.].into_iter().enumerate() {
        let deck = plan.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(
            deck.options["temp"].parse::<f64>()?.to_bits(),
            temp.to_bits()
        );
    }
    // Matching text in another file may refer to different declarations.
    let error = plan.elaborate(5, &mut BTreeSet::new()).err().unwrap();
    assert!(error.to_string().contains("conditional .temp list changes"));
    Ok(())
}

#[test]
fn temperature_sync_emits_only_the_bound_temperature() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("temperature.sp");
    for (directives, expected) in [
        ("", None),
        (".if 1\n.param gain=2\n.endif", None),
        (".param temper=-0.0", Some(-0.0_f64)),
        (".step param temper list 85", Some(85.)),
        (".param temper=85\n.temp 20", Some(20.)),
        (".param temper=85\n.options tnom=35 TEMP = 45", Some(45.)),
    ] {
        std::fs::write(&path, format!("binding\n{directives}\nR1 a 0 1k tc1=.01"))?;
        let cards = Cards::load(&path)?;
        let template = Template::new(&cards, 0)?;
        for ngspice in [false, true] {
            let lines =
                template.render_reference(0, &cards, &mut BTreeSet::new(), None, ngspice)?;
            let mut temperatures = Vec::new();
            for line in lines.iter() {
                let (cmd, args) = split(&line.text);
                if let Some(temp) = temperature_options(cmd, args)?.get("temp") {
                    if directives == ".param temper=-0.0" {
                        assert_eq!(cmd, if ngspice { ".temp" } else { ".option" });
                    }
                    temperatures.push(temp.parse::<f64>()?.to_bits());
                }
            }
            assert_eq!(
                temperatures,
                expected.map(f64::to_bits).as_slice(),
                "{directives}"
            );
        }
    }
    Ok(())
}

#[test]
fn spectre_resistor_noise_uses_ambient_instead_of_declared_temper() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("temperature.scs");
    std::fs::write(
        &path,
        "simulator lang=spectre
parameters temper=50
setup options temp=42
simulator lang=spice
R1 a 0 R=1k
R2 a 0 R=1k dtemp=8
R3 a 0 R={64 + 0*abs(v(a))}
.op",
    )?;
    let cards = Cards::load(&path)?;
    let (deck, extra, _, _, _, _, rf, ..) =
        Template::new(&cards, 0)?.elaborate(0, &mut BTreeSet::new())?;
    assert_eq!(deck.parameters["temper"], 50.);
    assert!(extra.iter().any(|(device, _)| {
        matches!(device, Extra::Resistor(name, _, Resistance::Folded(64.)) if name == "r3")
    }));
    assert_eq!(
        rf.resistor_kelvin,
        BTreeMap::from([("r2".into(), 50. + 273.15)])
    );
    Ok(())
}

fn elaborate(path: &Path) -> Result<SpiceDeck> {
    let cards = Cards::load(path)?;
    Ok(Template::new(&cards, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0)
}

#[test]
fn spice_units_in_parameters_and_native_cards() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("units.sp");
    for expr in ["rail", "max(rail, 1V)"] {
        std::fs::write(
            &path,
            format!(
                "units
.param rail=3.3V r=10kOhm c=1.5uF t=20ns
.param x={{1E-3MeGohms+2M}} dist=3Mil
V1 3V 0 {{{expr}}}
R1 3V out 10kohm
C1 out 0 1.5uF
.tran 20ns 1e-3ms"
            ),
        )?;
        let deck = elaborate(&path)?;
        for (key, expected) in [
            ("rail", 3.3_f64),
            ("r", 1e4),
            ("c", 1.5e-6),
            ("t", 2e-8),
            ("x", 1000.002),
            ("dist", 76.2e-6),
        ] {
            assert_eq!(deck.parameters[key].to_bits(), expected.to_bits(), "{key}");
        }
        assert_eq!(deck.tran, Some((20e-9, 1e-6)));
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(3.3)
        );
        assert_eq!(deck.elements()[0].nodes[0], "3v");
        if expr == "rail" {
            let direct = parse_spice_file(&path)?;
            assert_eq!(direct.parameters, deck.parameters);
            assert_eq!(direct.tran, deck.tran);
        }
    }
    Ok(())
}

#[test]
fn standalone_a_diagnostics_name_the_spice_value_and_source() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("deck.sp");
    let include = dir.0.join("values.inc");
    std::fs::write(&path, "units\n.include values.inc\nV1 out 0 1")?;
    for (card, literal) in [
        ("C1 out 0 1000a", "1000a"),
        ("I1 out 0 DC 1A", "1A"),
        (".param x={2+1E-3A}", "1E-3A"),
        ("B1 n 0 V={max(1a,2)}", "1a"),
        (".tran 1a 1n", "1a"),
    ] {
        std::fs::write(&include, format!("* values\n{card}"))?;
        for result in [elaborate(&path), parse_spice_file(&path)] {
            let error = result.expect_err(card).to_string();
            assert!(
                error.contains(&format!("{}:2:", include.display())),
                "{error}"
            );
            for hint in [literal, "ambiguous", "1e-18 (atto)", "1amp (ampere)"] {
                assert!(error.contains(hint), "{error}");
            }
        }
    }
    Ok(())
}

#[test]
fn explicit_spice_currents_and_measurement_amperes() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("units.sp");
    let text = "units
.param bias=1amp step=1mA
I1 1A 0 1amp
I2 1A 0 1mA";
    std::fs::write(&path, text)?;
    let direct = parse_spice_file(&path)?;
    std::fs::write(
        &path,
        format!("{text}\n.meas dc sample FIND V(1A) AT=1E-3A"),
    )?;
    for deck in [direct, elaborate(&path)?] {
        assert_eq!(deck.parameters["bias"], 1.);
        assert_eq!(deck.parameters["step"], 0.001);
        assert_eq!(deck.elements().len(), 2);
        for (element, expected) in deck.elements().iter().zip([1., 0.001]) {
            assert_eq!(element.nodes[0], "1a");
            assert_eq!(crate::deck::dc_source_value(&element.args), Some(expected));
        }
    }
    Ok(())
}

#[test]
fn standalone_a_follows_the_selected_language() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("units.scs");
    let text = "simulator lang=spectre\nparameters tiny=1000a\nsimulator lang=spice";
    std::fs::write(&path, format!("{text}\nC1 out 0 1e-15"))?;
    assert_eq!(elaborate(&path)?.parameters["tiny"], 1e-15);
    std::fs::write(&path, format!("{text}\nC1 out 0 1000a"))?;
    let error = elaborate(&path).unwrap_err().to_string();
    for hint in ["units.scs:4:", "1000a", "ambiguous", "1e-18", "1amp"] {
        assert!(error.contains(hint), "{error}");
    }
    Ok(())
}

#[test]
fn bad_exponents_name_the_literal_and_its_source() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("deck.sp");
    let include = dir.0.join("values.inc");
    std::fs::write(&path, "bad numbers\n.include values.inc\nV1 out 0 1")?;
    for (card, literal) in [
        (".param bad=1e", "1e"),
        (".param bad={2+1e+}", "1e+"),
        (".param bad={max(1e-k,2)}", "1e-k"),
        ("R1 out 0 1e+", "1e+"),
        (".tran 1e- 1n", "1e-"),
        (".meas tran m find v(out) at=1e", "1e"),
    ] {
        std::fs::write(&include, format!("* values\n{card}"))?;
        let error = elaborate(&path).expect_err(card).to_string();
        assert!(
            error.contains(&format!("{}:2:", include.display())),
            "{error}"
        );
        assert!(
            error.contains(literal) && error.contains("exponent"),
            "{error}"
        );
    }
    Ok(())
}

fn check_func_error(body: &str, line: usize, message: &str) -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("functions.sp");
    std::fs::write(&path, format!("functions\n{body}\nV1 out 0 {{result}}"))?;
    let expected = format!("{}:{line}: {message}", path.display());
    for result in [elaborate(&path), parse_spice_file(&path)] {
        assert_eq!(result.expect_err("invalid .func").to_string(), expected);
    }
    Ok(())
}

fn check_func_points(src: &str, expected: &[&[f64]]) -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("functions.sp");
    std::fs::write(&path, src)?;
    let cards = Cards::load(&path)?;
    let template = Template::new(&cards, 0)?;
    assert_eq!(template.point_count(), expected.len());
    let check = |deck: SpiceDeck, values: &[f64]| {
        let actual: Vec<_> = deck
            .elements()
            .iter()
            .map(|e| crate::deck::dc_source_value(&e.args).unwrap())
            .collect();
        assert_eq!(actual, values);
    };
    for (i, values) in expected.iter().enumerate() {
        check(template.elaborate(i, &mut BTreeSet::new())?.0, values);
    }
    if let [values] = expected {
        check(parse_spice_file(&path)?, values);
    }
    Ok(())
}

#[test]
fn func_dead_branches_cannot_override_active_definitions() -> Result<()> {
    check_func_points(
        "branches
.func f(x) x+1
.if 0
.func f(x) x+10
.endif
.if 1
.func g(x) x+2
.else
.func g(x) x+20
.endif
.param result={f(3)+g(4)}
V1 out 0 {result}",
        &[&[10.]],
    )
}

#[test]
fn func_dead_cycle_is_not_validated() -> Result<()> {
    check_func_points(
        "dead cycle\n.if 0\n.func bad(x) bad(x)\n.endif\nV1 out 0 1",
        &[&[1.]],
    )
}

#[test]
fn func_selection_follows_each_step() -> Result<()> {
    check_func_points(
        "step
.step param mode list 0 1
.if mode
.func f(x) x+2
.else
.func f(x) x+1
.endif
V1 out 0 {f(3)}",
        &[&[4.], &[5.]],
    )
}

#[test]
fn func_nested_step_uses_outer_selection() -> Result<()> {
    let src = "nested steps
.step param mode list 0 1
.if mode
.func f(x) x+10
.else
.func f(x) x+1
.endif
.step param y list {f(1)}
V1 a 0 {y}
V2 b 0 {f(1)}";
    let expected: &[&[f64]] = &[&[2., 2.], &[11., 11.]];
    check_func_points(src, expected)?;
    check_func_points(&src.replace("list {f(1)}", "list f (1)"), expected)?;
    check_func_points(
        &src.replace("nested steps", "nested steps\n.param mode=1"),
        expected,
    )
}

#[test]
fn func_subcircuits_have_distinct_lexical_bindings() -> Result<()> {
    check_func_points(
        "cells
.func f(x) x+1
.func outer(x) f(x)
.subckt a p
.func f(x) x+2
V1 p 0 {f(1)+outer(1)}
.ends
.subckt b p
.func f(x) x+3
V1 p 0 {f(1)}
.ends
V1 out 0 {f(1)}
Xa p a
Xb q b",
        &[&[2., 5., 4.]],
    )
}

#[test]
fn func_cached_include_uses_each_cells_bindings() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("cells.sp");
    std::fs::write(
        dir.0.join("body.inc"),
        ".if enabled(1)\nV1 p 0 {f(2)}\n.endif\n.func enabled(x) x",
    )?;
    std::fs::write(
        &path,
        "cells
.subckt cell p mode=0
.if mode
.func f(x) x+3
.else
.func f(x) x+1
.endif
.include body.inc
.ends
Xa a cell
Xb b cell mode=1",
    )?;
    let deck = elaborate(&path)?;
    let values: Vec<_> = deck
        .elements()
        .iter()
        .map(|e| crate::deck::dc_source_value(&e.args))
        .collect();
    assert_eq!(values, [Some(3.), Some(5.)]);
    Ok(())
}

#[test]
fn guarded_alter_reselects_base_with_fresh_dependencies_per_point() -> Result<()> {
    check_func_points(
        "guarded changes
.step param pick list 0 1
.param mode=0 twice={2*mode} derived={twice+1}
.if derived==1
.param early=10
.else
.param early=20
.endif
.if pick
.param mode=1 enabled=1
.else
.param enabled=0
.endif
.if derived==7
.param late=30
.else
.param late=40
.endif
V1 out 0 {early+late+derived}
.alter selected
.if enabled
.param mode=3
.endif
.alter original
.end",
        &[&[51.], &[53.], &[51.], &[57.], &[51.], &[53.]],
    )
}

#[test]
fn selected_alter_include_protects_parameters_from_base_includes() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("cases.sp");
    std::fs::write(dir.0.join("base.inc"), ".param mode=1")?;
    std::fs::write(dir.0.join("edit.inc"), ".if pick\n.param mode=2\n.endif")?;
    std::fs::write(
        &path,
        "includes
.step param pick list 0 1
.param edit=0
.if 1
.include base.inc
.endif
.if mode==2
V1 out 0 2
.elseif edit && pick
.include missing.inc
.else
V1 out 0 1
.endif
.alter selected
.param edit=1
.if pick
.include edit.inc
.endif",
    )?;
    let cards = Cards::load(&path)?;
    let template = Template::new(&cards, 0)?;
    for (i, expected) in [1., 1., 1., 2.].into_iter().enumerate() {
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(expected)
        );
    }
    Ok(())
}

#[test]
fn func_alter_overrides_only_its_own_case() -> Result<()> {
    check_func_points(
        "cases
.func f(x) x+1
.param a={f(2)}
V1 out 0 {a}
.alter changed
.func f(x) x+2
.alter original
.end",
        &[&[3.], &[4.], &[3.]],
    )
}

#[test]
fn nested_parameter_shadowing_follows_the_declaring_cell_across_steps_and_alters() -> Result<()> {
    check_func_points(
        "nested parameters
.param gain=100 offset=1
.step param drive list 2 3
.subckt bank p gain=4
.subckt leaf p delta=0
.param result={bias+delta} bias={gain+offset}
.if delta
.param gain=10
.endif
Vleaf p 0 {result}
.ends
.subckt wrapper p gain=7
Xhot p leaf delta={gain}
Xcold p leaf
.ends
Xwrap p wrapper
Xlast p leaf
.ends
Xbank out bank gain={drive}
Vroot out 0 {gain}
.alter changed
.param offset=5
Xbank out bank gain={drive*2}",
        &[
            // Xcold sees the wrapper's gain, Xlast still sees bank's.
            &[18., 8., 3., 100.],
            &[18., 8., 4., 100.],
            &[22., 12., 9., 100.],
            &[22., 12., 11., 100.],
        ],
    )
}

#[test]
fn spectre_parameters_bind_in_their_own_instance_and_enclosing_scope() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("scopes.scs");
    std::fs::write(
        &path,
        "simulator lang=spectre
parameters gain=9 offset=0.25
subckt bank (p)
  parameters gain=2
  subckt leaf (n)
parameters shift=1
src (n 0) vsource dc=pow(gain+shift+offset,2)
  ends
  a (p) leaf shift=gain
  b (p) leaf
ends
first (out1) bank gain=3
second (out2) bank
top (out3 0) vsource dc=pow(gain+offset,2)
op1 dc",
    )?;
    let deck = elaborate(&path)?;
    let values: Vec<_> = deck
        .elements()
        .iter()
        .map(|e| crate::deck::dc_source_value(&e.args).unwrap().to_bits())
        .collect();
    assert_eq!(
        values,
        [6.25_f64, 4.25, 4.25, 3.25, 9.25].map(|x| (x * x).to_bits())
    );
    Ok(())
}

#[test]
fn chained_alters_rebuild_sweeps_and_instance_overrides_from_base() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("corners.sp");
    std::fs::write(
        &path,
        "corners
.param bias=2
.step param drive list {bias} 1
.subckt cell p gain=1
V1 p 0 {gain*drive}
.ends
X1 out cell gain={bias}
.alter first
.param BIAS=3
x1 out CELL params: Gain={bias+extra} extra=1
.ALTER second
.step param drive list 5
.param bias=7
.alter third
X1 out cell gain=9",
    )?;
    let cards = Cards::load(&path)?;
    let template = Template::new(&cards, 0)?;
    assert_eq!(template.axes(), ["alter", "drive"]);
    let expected = [
        (0., 2., 4.),
        (0., 1., 2.),
        (1., 3., 12.),
        (1., 1., 4.),
        (2., 5., 35.),
        (3., 2., 18.),
        (3., 1., 9.),
    ];
    assert_eq!(template.point_count(), expected.len());
    for (i, (alter, drive, volts)) in expected.into_iter().enumerate() {
        let (deck, point) =
            template.elaborate_sample(i, template.draw_key(0), &mut BTreeSet::new(), None, None)?;
        assert_eq!((point["alter"], point["drive"]), (alter, drive));
        assert_eq!(
            crate::deck::dc_source_value(&deck.0.elements()[0].args),
            Some(volts)
        );
    }
    Ok(())
}

#[test]
fn empty_alters_keep_their_ordinals_and_repeat_the_base() -> Result<()> {
    check_func_points(
        "empty cases
.param v=1
V1 out 0 {v}
.alter changed
.param v=2
.alter
.AlTeR comments only
* no edits
.alter changed again
.param v=3
.alter
.end",
        &[&[1.], &[2.], &[1.], &[1.], &[3.], &[1.]],
    )
}

#[test]
fn alter_keeps_existing_arguments_and_selected_local_parameters() -> Result<()> {
    check_func_points(
        "local bindings
.param enable=0
.subckt cell p
.if enable
.param offset=1
V1 p 0 {bias+offset}
.else
V1 p 0 {bias}
.endif
.ends
X1 out cell bias=2
.alter selected
.param enable=1
x1 out CELL BIAS=3 offset=5 m=1
.alter restored",
        &[&[2.], &[8.], &[2.]],
    )
}

#[test]
fn alter_rejects_invalid_instance_targets_at_the_selected_edit() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("invalid.sp");
    let edit = dir.0.join("corner.inc");
    std::fs::write(
        &path,
        "invalid targets
.param pick=0 gian=7
.subckt cell p gain=1
V1 p 0 {gain}
.ends
X1 out cell
.alter skipped
.if pick
.include corner.inc
.endif
.alter selected
.param pick=1
.if pick
.include corner.inc
.endif",
    )?;
    for (card, message) in [
        (
            "X1 out cell Gian=2",
            "unknown parameter gian on cell (instance x1)",
        ),
        ("X1 out cell gain=2 GAIN=3", "duplicate parameter gain"),
        (
            "X1 missing=2",
            "'X1 missing=2': expected a complete instance card",
        ),
        (
            "Rload missing = 2",
            "'Rload missing = 2': expected a complete instance card",
        ),
    ] {
        std::fs::write(&edit, format!("* alternate\n{card}"))?;
        let cards = Cards::load(&path)?;
        let template = Template::new(&cards, 0)?;
        for i in 0..2 {
            template.elaborate(i, &mut BTreeSet::new())?;
        }
        let error = template
            .elaborate(2, &mut BTreeSet::new())
            .map(|deck| deck.0)
            .expect_err("invalid .alter edit")
            .to_string();
        assert!(
            error.starts_with(&format!("{}:2: ", edit.display())),
            "{error}"
        );
        assert!(
            error.contains(message) && error.contains(".alter"),
            "{error}"
        );
    }
    Ok(())
}

#[test]
fn func_simulator_spice_header() -> Result<()> {
    check_func_points(
        "simulator lang=spice\n.func f(x) {x*2}\nV1 out 0 {f(3)}\n.end",
        &[&[6.]],
    )
}

#[test]
fn func_spice_header_preserves_spectre_include() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("root.sp");
    std::fs::write(
        dir.0.join("native.scs"),
        "simulator lang=spectre\nVnative (out 0) vsource dc=3",
    )?;
    for (root, expected) in [
        ("", vec![3.]),
        (".func f(x) x+1\nV1 a 0 {f(1)}\n", vec![2., 3.]),
    ] {
        std::fs::write(
            &path,
            format!("simulator lang=spice\n{root}.include \"native.scs\"\n.end"),
        )?;
        let deck = elaborate(&path)?;
        let values: Vec<_> = deck
            .elements()
            .iter()
            .map(|e| crate::deck::dc_source_value(&e.args).unwrap())
            .collect();
        assert_eq!(values, expected);
    }
    Ok(())
}

#[test]
fn func_spice_header_expands_included_definition() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("root.sp");
    std::fs::write(dir.0.join("defs.inc"), ".func f(x) x+1")?;
    std::fs::write(dir.0.join("defs.lib"), ".lib tt\n.inc defs.inc\n.endl tt")?;
    for include in [".inc defs.inc", ".lib defs.lib tt"] {
        std::fs::write(
            &path,
            format!("simulator lang=spice\n{include}\nV1 a 0 {{f(3)}}\n.end"),
        )?;
        let deck = elaborate(&path)?;
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(4.)
        );
    }
    Ok(())
}

#[test]
fn func_spice_section_in_mixed_deck() -> Result<()> {
    check_func_points(
        "simulator lang=spectre
parameters gain=2
simulator lang=spice
.func f(x) {x*gain}
.if 0
.func f(x) f(x)
.endif
V1 out 0 {f(3)}
.end",
        &[&[6.]],
    )
}

#[test]
fn func_grid_and_guard_use_forward_declarations() -> Result<()> {
    check_func_points(
        "grid
.step param mode list {f(1)} {f(2)}
.param threshold={f(1)}
.if mode>threshold
V1 out 0 10
.else
V1 out 0 20
.endif
.func f(x) x*2",
        &[&[20.], &[10.]],
    )
}

#[test]
fn func_direct_recursion() -> Result<()> {
    check_func_error(
        ".FUNC Loop(x) {1 + LOOP (x-1)}\n.param result=loop(3)",
        2,
        "recursive .func cycle: loop -> loop",
    )
}

#[test]
fn func_mutual_recursion_reports_only_the_cycle() -> Result<()> {
    check_func_error(
        ".func alias(x) a(x)\n.func a(x) {max(b(x), 0)}\n.func B(y) {A(y)}\n.param result=alias(1)",
        4,
        "recursive .func cycle: a -> b -> a",
    )
}

#[test]
fn func_long_chain_reaching_a_cycle_does_not_recurse() -> Result<()> {
    let mut body = String::new();
    for i in 0..4096 {
        writeln!(body, ".func f{i}(x) f{}(x)", i + 1)?;
    }
    body.push_str(".func f4096(x) f4095(x)\n.param result=f0(1)");
    check_func_error(
        &body,
        4098,
        "recursive .func cycle: f4095 -> f4096 -> f4095",
    )
}

#[test]
fn func_composition_bounds_the_expanded_expression() -> Result<()> {
    let mut body = String::from(".func f0(x) x\n");
    for i in 0..8 {
        writeln!(body, ".func f{}(x) f{i}(f{i}(x))", i + 1)?;
    }
    body.push_str(".param result=f8(1)");
    check_func_error(&body, 11, ".func expansion exceeds 256 nested groups")
}

#[test]
fn func_arity_mismatch() -> Result<()> {
    for (args, count) in [("", 0), ("max(1,2)", 1), ("1,2,3", 3)] {
        check_func_error(
            &format!(".func add(a,b) {{a+b}}\n.param result={{ADD({args})}}"),
            3,
            &format!(".func add expects 2 arguments, got {count}"),
        )?;
    }
    check_func_error(
        ".func outer(x) {add(x)}\n.func add(a,b) {a+b}\n.param result=outer(2)",
        2,
        ".func add expects 2 arguments, got 1",
    )
}

#[test]
fn func_duplicate_parameter() -> Result<()> {
    check_func_error(
        ".func add(x, X) {x+X}\n.param result=add(1,2)",
        2,
        "duplicate parameter x in .func add",
    )
}

#[test]
fn func_nested_calls_preserve_exact_values_and_bindings() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("nested.sp");
    std::fs::write(
        &path,
        "functions
.param x=10 result={twice(twice(1+2)) + offset(max(2,3))}
.func offset(x) {scale(x,2)}
.func scale(y,k) {y*k+x}
.func twice(t) {2*t}
.func tiny() {1.0000000000000002}
V1 out 0 {result}
V2 ref 0 {twice(tiny())}",
    )?;
    for deck in [elaborate(&path)?, parse_spice_file(&path)?] {
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[0].args),
            Some(28.)
        );
        assert_eq!(
            crate::deck::dc_source_value(&deck.elements()[1].args),
            Some(2.0000000000000004)
        );
    }
    Ok(())
}

#[test]
fn continued_param_preserves_function_commas_and_forward_references() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("continued.sp");
    std::fs::write(
        &path,
        "continued parameters
.param result={max(base + 2 * delta, min(20, limit))}
+ , DELTA='base / 2', limit=9
.param Base=4
V1 out 0 {result}
V2 ref 0 {(base + 2) * delta}",
    )?;
    let deck = elaborate(&path)?;
    assert_eq!(deck.parameters["delta"], 2.);
    assert_eq!(deck.parameters["result"], 9.);
    assert_eq!(
        crate::deck::dc_source_value(&deck.elements()[1].args),
        Some(12.)
    );
    Ok(())
}

#[test]
fn missing_param_value_does_not_consume_the_next_assignment() {
    for args in ["first= next=2", "next=2 first="] {
        let error = param_defs(args).unwrap_err().to_string();
        assert_eq!(error, "missing parameter value for first", "{args}");
    }
}

#[test]
fn parameter_errors_keep_utf8_include_locations_and_the_failing_definition() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("root.sp");
    let include = dir.0.join("偏置µ.inc");
    std::fs::write(
        &path,
        "parameters\n.include \"偏置µ.inc\"\nR1 out 0 1k\n.ic V(out)=0",
    )?;
    for (rhs, reason) in [
        ("3*λ", "expected expression near \"λ}\""),
        ("3*🛰", "expected expression near \"🛰}\""),
        ("absent+1", "undefined parameter absent"),
        ("Alias+1", ".param dependency cycle: alias -> gain -> alias"),
    ] {
        std::fs::write(
            &include,
            format!("* Ω\n.param alias=GAIN\n.param Gain={{{rhs}}}\n.param z=unknown"),
        )?;
        let expected = format!("{}:3: {reason} (in parameter gain)", include.display());
        for result in [elaborate(&path), parse_spice_file(&path)] {
            assert_eq!(result.expect_err(rhs).to_string(), expected);
        }
    }
    Ok(())
}

#[test]
fn parameter_cycles_report_only_the_loop_at_the_closing_expression() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("loop.sp");
    for (body, line, cycle, closing) in [
        (".param Gain={GAIN+1}", 2, "gain -> gain", "gain"),
        (
            ".param alias=width width={Height*2}\n.param height='Width+1'",
            3,
            "width -> height -> width",
            "height",
        ),
        (
            ".param alias=y z={x+1} x={max(y,1)}\n.param y={z*2}",
            2,
            "y -> z -> x -> y",
            "x",
        ),
    ] {
        std::fs::write(&path, format!("cycle\n{body}\nV1 out 0 1"))?;
        let expected = format!(
            "{}:{line}: .param dependency cycle: {cycle} (in parameter {closing})",
            path.display()
        );
        for result in [elaborate(&path), parse_spice_file(&path)] {
            assert_eq!(result.expect_err("parameter cycle").to_string(), expected);
        }
    }
    Ok(())
}

#[test]
fn unresolved_local_hides_parent_and_reports_the_call_and_declaration() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("shadow.sp");
    std::fs::write(
        &path,
        "shadow
.param gain=5
.subckt cell p
.param gain={gain+1}
.ends
Xok a cell gain=2
Xbad b cell",
    )?;
    let err = elaborate(&path).expect_err("recursive local parameter");
    assert_eq!(
        err.to_string(),
        format!(
            "{0}:7: {0}:4: .param dependency cycle: gain -> gain (in parameter gain)",
            path.display()
        )
    );
    Ok(())
}

#[test]
fn parameter_cycle_respects_instance_overrides_and_shared_dependencies() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("scope.sp");
    let cell = "scope\n.subckt cell p base=left\n.param left={base+1} right={base+2} sum={left+right}\nR1 p 0 {sum}\n.ends";
    std::fs::write(&path, format!("{cell}\nX1 out cell base=3"))?;
    assert_eq!(elaborate(&path)?.elements()[0].args, ["9"]);
    std::fs::write(&path, format!("{cell}\nX1 out cell"))?;
    let error = elaborate(&path).expect_err("cyclic default").to_string();
    assert!(
        error.contains(".param dependency cycle: base -> left -> base"),
        "{error}"
    );
    Ok(())
}

#[test]
fn sweep_and_statistical_bindings_can_break_parameter_cycles() -> Result<()> {
    let defs = param_defs("a={b+1} b={a+2}")?;
    let expected = ".param dependency cycle: a -> b -> a";
    assert_eq!(sweep_value("a", &defs).unwrap_err().to_string(), expected);

    let stats = crate::spectre::statistics::Statistics::default();
    let trial = Trial::new(&stats, Variation::All);
    let sample = |env| sampled_overrides(&defs, &env, DrawKey::default(), &trial);
    assert_eq!(sample(Env::new()).unwrap_err().to_string(), expected);
    sample(Env::from([("a".into(), 3.)]))?;

    let dir = crate::Scratch::new()?;
    let path = dir.0.join("step.sp");
    std::fs::write(
        &path,
        "step\n.param a={b+1} b={a+2}\n.step param a list 3\nV1 out 0 {b}",
    )?;
    assert_eq!(elaborate(&path)?.parameters["b"], 5.);
    Ok(())
}

#[test]
fn long_parameter_chain_reaching_a_cycle_does_not_recurse() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("chain.sp");
    let mut src = String::from("chain\n");
    for i in 0..4096 {
        writeln!(src, ".param p{i}=p{}", i + 1)?;
    }
    src.push_str(".param p4096={p4095+1}\nV1 out 0 {p0}");
    std::fs::write(&path, src)?;
    let error = elaborate(&path)
        .expect_err("cycle at end of chain")
        .to_string();
    assert_eq!(
        error,
        format!(
            "{}:4098: .param dependency cycle: p4095 -> p4096 -> p4095 (in parameter p4096)",
            path.display()
        )
    );
    Ok(())
}

#[test]
fn subcircuit_port_counts_exclude_the_master_and_overrides() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("calls.sp");
    for (nodes, actual) in [("()", 0), ("(out, 0, extra)", 3)] {
        std::fs::write(
            &path,
            format!(
                "calls\n.subckt cell(p,n) params: gain=1\n.ends\n.if 1\nXbad {nodes} Cell params: gain=2\n.endif"
            ),
        )?;
        let err = elaborate(&path).expect_err("wrong terminal count");
        assert_eq!(
            err.to_string(),
            format!(
                "{}:5: xbad: port count mismatch for cell: expected 2, got {actual}",
                path.display()
            )
        );
    }
    Ok(())
}

#[test]
fn extracted_subcircuit_port_counts_point_to_the_included_call() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("deck.sp");
    let calls = dir.0.join("calls.inc");
    let pins = dir.0.join("pins.dspf");
    std::fs::write(
        &path,
        "calls\n.subckt cell p n gain=1\n.ends\n.include calls.inc",
    )?;
    std::fs::write(
        &pins,
        "*|NET out 0\n*|I (tap Xbad p I 0 0 0)\nRw out tap 100\n",
    )?;
    let network = Arc::new(crate::rc::Network::load(&pins)?);
    for (nodes, reason) in [
        (
            "out",
            "xbad: port count mismatch for cell: expected 2, got 1",
        ),
        (
            "out 0 extra",
            "xbad: port count mismatch for cell: expected 2, got 3",
        ),
        (
            "other 0",
            "extraction pin xbad:p belongs to out, deck connects other",
        ),
    ] {
        std::fs::write(&calls, format!("* instance\nXbad {nodes} cell gain=2"))?;
        let cards = Cards::load(&path)?;
        let template = Template::with_pins(&cards, 0, Some(network.clone()), DrawKey::default())?;
        let err = template
            .elaborate(0, &mut BTreeSet::new())
            .map(|deck| deck.0)
            .expect_err("invalid extracted instance");
        assert_eq!(err.to_string(), format!("{}:2: {reason}", calls.display()));
    }
    Ok(())
}

#[test]
fn instance_errors_identify_the_call_and_parameter() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("calls.sp");
    for (call, reason) in [
        (
            "Xbad out cell",
            "xbad: port count mismatch for cell: expected 2, got 1",
        ),
        (
            "Xbad out 0 cell gain=",
            "xbad: missing parameter value for gain",
        ),
        (
            "Xbad out 0 cell 2",
            "xbad: extra positional argument after cell, expected name=value",
        ),
        ("Xbad out 0 missing", "xbad: unknown subcircuit missing"),
        (
            "Xbad out 0 cell gain={missing}",
            "undefined parameter missing (parameter gain on cell, instance xbad)",
        ),
    ] {
        std::fs::write(
            &path,
            format!("calls\n.subckt cell p n gain=1\n.ends\n.if 1\n{call}\n.endif"),
        )?;
        let err = elaborate(&path).expect_err("invalid instance");
        assert_eq!(err.to_string(), format!("{}:5: {reason}", path.display()));
    }
    Ok(())
}

#[test]
fn unknown_spectre_override_names_the_instance_at_the_call_site() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("call.scs");
    std::fs::write(
        &path,
        "simulator lang=spectre
subckt cell (p)
 parameters gain=1
 if (gain > 1) { src (p 0) vsource dc=2 }
ends
dut (out) cell gian=2
op1 dc",
    )?;
    let err = elaborate(&path).expect_err("unknown Spectre parameter");
    assert_eq!(
        err.to_string(),
        format!(
            "{}:6: unknown parameter gian on cell (instance dut)",
            path.display()
        )
    );
    Ok(())
}

#[test]
fn repeated_parameters_share_only_unbound_deterministic_syntax() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("cache.sp");
    let mut src = String::from(
        "cache
.param input=1
.subckt cell p gain=0
.param result={gain+1} jitter={aGaUsS (0,1,1)}
.ends
",
    );
    for i in 0..128 {
        writeln!(src, "X{i} p{i} cell gain={{input*2}}")?;
    }
    std::fs::write(&path, src)?;
    let cards = Cards::load(&path)?;
    let root = Block::read(&mut cards.lines.iter(), None)?;
    let scope = Scope::point(Env::new());
    let cache = scope.expressions.clone();
    Expansion::default().render(&root, &[], scope, &mut Vec::new())?;
    assert!(cache.hits.get() >= 2 * 127);
    let parsed = cache.parsed.borrow();
    assert!(parsed.contains_key("{input*2}"));
    assert!(parsed.contains_key("{gain+1}"));
    assert!(!parsed.keys().any(|raw| statistical_expression(raw)));
    assert!(Scope::default().expressions.parsed.borrow().is_empty());
    Ok(())
}

#[test]
fn repeated_parameter_formulas_match_fresh_evaluation_across_threads() -> Result<()> {
    const COUNT: usize = 256;
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("repeated.sp");
    let formula = format!(
        "{{base{}+if(k>1,sqrt(k-1),0)}}",
        "+max(gain*1m,2u)".repeat(24)
    );
    let mut src = format!(
        "repeated
.step param offset list 1 2
.subckt cell p k=0 gain=0
.param answer={formula} base={{gain**2/3}}
V1 p 0 {{answer}}
.ends
"
    );
    for i in 0..COUNT {
        writeln!(src, "X{i} p{i} cell gain={{k+offset}} k={i}")?;
    }
    std::fs::write(&path, src)?;
    let cards = Cards::load(&path)?;
    let template = Template::new(&cards, 17)?;
    let run = |point| -> Result<_> {
        let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
        assert_eq!(deck.elements().len(), COUNT);
        let mut output = Vec::new();
        for (i, element) in deck.elements().iter().enumerate() {
            let k = i as f64;
            let gain = k + point as f64 + 1.;
            let env = Env::from([
                ("k".into(), k),
                ("gain".into(), gain),
                ("base".into(), gain.powf(2.) / 3.),
            ]);
            let expected = value(&formula, &env, DrawKey::default())?;
            let actual = crate::deck::dc_source_value(&element.args).unwrap();
            assert_eq!(actual.to_bits(), expected.to_bits(), "point {point}, X{i}");
            output.push((
                element.name.clone(),
                element.nodes.clone(),
                element.args.clone(),
                element.location.clone(),
            ));
        }
        Ok(output)
    };
    let serial = [run(0)?, run(1)?];
    assert_ne!(serial[0], serial[1]);
    std::thread::scope(|scope| {
        let workers = [1, 0, 1, 0].map(|i| (i, scope.spawn(move || run(i).unwrap())));
        for (i, worker) in workers {
            assert_eq!(worker.join().unwrap(), serial[i]);
        }
    });
    Ok(())
}

#[test]
fn repeated_parameter_error_uses_current_call_and_declaration() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("calls.sp");
    let cells = dir.0.join("cells.inc");
    let formula = format!("{{(1{})/divisor}}", "+sqrt(2)".repeat(24));
    std::fs::write(
        &cells,
        format!(
            ".subckt good p divisor=1
.param result={formula}
.ends
.subckt bad p divisor=0
.param result={formula}
.ends"
        ),
    )?;
    let mut src = String::from("calls\n.include cells.inc\n");
    for i in 0..256 {
        writeln!(src, "X{i} p{i} good")?;
    }
    src.push_str("Xbad p bad");
    std::fs::write(&path, src)?;
    let error = elaborate(&path).expect_err("zero divisor in last instance");
    assert_eq!(
        error.to_string(),
        format!(
            "{}:259: {}:5: non-finite value of {formula} (in parameter result)",
            path.display(),
            cells.display()
        )
    );
    Ok(())
}

#[test]
fn undefined_defaults_point_to_the_expression_that_reads_the_name() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("defaults.sp");
    for (body, line) in [
        (
            ".subckt cell p gain={missing}\n.param alias=gain\n* comment",
            2,
        ),
        (
            ".subckt cell p gain=1\n.param alias=gain\n.param gain={missing}",
            4,
        ),
    ] {
        std::fs::write(
            &path,
            format!("defaults\n{body}\n.ends\n.if 1\nX1 out cell\n.endif"),
        )?;
        let err = elaborate(&path).expect_err("undefined default");
        assert_eq!(
            err.to_string(),
            format!(
                "{0}:7: {0}:{line}: undefined parameter missing (in parameter gain)",
                path.display()
            )
        );
    }
    Ok(())
}

#[test]
fn undefined_names_in_selected_cards_report_the_use_site() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("selected.sp");
    for card in [
        ".param gain={missing}",
        ".option tnom={missing}",
        "V1 p 0 {max(missing,1)}",
    ] {
        std::fs::write(
            &path,
            format!("selected\n.subckt cell p\n.if 1\n{card}\n.endif\n.ends\nX1 out cell"),
        )?;
        let err = elaborate(&path).expect_err("undefined in active arm");
        assert!(
            err.to_string().starts_with(&format!(
                "{0}:7: {0}:4: undefined parameter missing",
                path.display()
            )),
            "{card}: {err}"
        );
    }
    Ok(())
}

#[test]
fn selected_include_reports_its_own_parameter_line() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("caller.sp");
    let local = dir.0.join("local.inc");
    std::fs::write(&local, "* selected\n.param gain={missing}")?;
    std::fs::write(
        &path,
        "includes
.subckt cell p gain=1
.if 1
.include local.inc
.endif
.ends
X1 out cell",
    )?;
    let err = elaborate(&path).expect_err("undefined included parameter");
    assert_eq!(
        err.to_string(),
        format!(
            "{}:7: {}:2: undefined parameter missing (in parameter gain)",
            path.display(),
            local.display()
        )
    );
    Ok(())
}

#[test]
fn valid_overrides_still_shadow_defaults_and_forward_sibling_arguments() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("valid.sp");
    std::fs::write(
        &path,
        "valid
.subckt cell p gain={unused}
.if 0
.param gain={inactive}
.endif
R1 p 0 {gain}
.ends
X1 out cell params: gain={base*2} base=3",
    )?;
    let deck = elaborate(&path)?;
    assert_eq!(deck.elements()[0].args, ["6"]);
    Ok(())
}
