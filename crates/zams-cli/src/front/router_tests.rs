use super::*;
use zams_solve::detmath;

#[path = "pdk_mismatch_audit.rs"]
mod pdk_mismatch_audit;

fn cards(src: &str) -> Cards {
    Cards {
        lines: src
            .lines()
            .map(|text| SpiceLine {
                text: text.into(),
                source: None,
            })
            .collect(),
        ..Default::default()
    }
}

fn elaborate(src: &str) -> Result<SpiceDeck> {
    Ok(Template::new(&cards(src), 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0)
}

#[test]
fn step_ranges_reject_functions_selected_by_an_outer_step() {
    for range in [
        "lin param y {f(1)} 20 1",
        "dec param y 1 {f(10)} 1",
        "oct param y 1 8 {f(1)}",
    ] {
        let deck = cards(&format!(
            ".func f(x) x
.step param mode list 0 1
.if mode
.func f(x) x+10
.else
.func f(x) x+1
.endif
.step {range}
V1 out 0 {{y}}"
        ));
        let err = Template::new(&deck, 0).err().expect(range).to_string();
        assert!(
            err.contains(".step y") && err.contains(".func f") && err.contains(".if"),
            "{err}"
        );
    }
}

#[test]
fn unresolved_include_arms_cannot_supply_step_defaults() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("grid.sp");
    let overrides = ".func f(x) x+10\n.param bias=5";
    std::fs::write(dir.0.join("override.inc"), overrides)?;
    std::fs::write(
        dir.0.join("corner.lib"),
        format!(".lib tt\n{overrides}\n.endl tt"),
    )?;
    for guard in [
        ".if mode\n.include override.inc",
        ".if 0\n.elseif mode\n.inc override.inc",
        ".if mode\n.else\n.lib corner.lib tt",
    ] {
        for (before, axis, after, name) in [
            (
                ".step param mode list 0 1",
                "lin param y {f(1)} 20 1",
                "",
                ".func f",
            ),
            (
                "",
                "param y list {bias}",
                ".step param mode list 0 1",
                ".param bias",
            ),
        ] {
            std::fs::write(
                &path,
                format!(
                    "sweep
.param mode=0 bias=2
.func f(x) x
{before}
{guard}
.endif
.step {axis}
{after}
V1 out 0 {{y}}"
                ),
            )?;
            let deck = Cards::load(&path)?;
            let err = Template::new(&deck, 0).err().expect(guard).to_string();
            assert!(
                err.contains(".step y") && err.contains(name) && err.contains(".if"),
                "{err}"
            );
        }
    }
    Ok(())
}

#[test]
fn temperature_list_binds_guards_only_after_the_temperature_coordinate() -> Result<()> {
    let guarded = ".func f(x) x
.if temper > 50
.func f(x) x+10
.endif";
    for axes in [
        ".temp 0 100\n.step lin param y {f(1)} 20 1",
        ".step param y list {f(1)}\n.temp 0 100",
    ] {
        let deck = cards(&format!("{guarded}\n{axes}\nV1 out 0 {{y}}"));
        let err = Template::new(&deck, 0).err().expect(axes).to_string();
        assert!(
            err.contains(".step y") && err.contains(".func f") && err.contains(".if"),
            "{err}"
        );
    }
    let deck = cards(&format!(
        "{guarded}\n.temp 0 100\n.step param y list {{f(temper)}}\nV1 out 0 {{y}}"
    ));
    let template = Template::new(&deck, 0)?;
    assert_eq!(template.point_parameters(0)?["y"], 0.);
    assert_eq!(template.point_parameters(1)?["y"], 110.);
    Ok(())
}

#[test]
fn later_unconditional_declarations_resolve_a_guarded_range() -> Result<()> {
    let deck = cards(
        ".step param mode list 0 1
.if mode
.func f(x) x+10
.param bias=5
.endif
.func f(x) x+1
.param bias=2
.step lin param y {f(bias)} 4 1
V1 out 0 {y}",
    );
    let template = Template::new(&deck, 0)?;
    assert_eq!(template.point_count(), 4);
    for (i, y) in [3., 4., 3., 4.].into_iter().enumerate() {
        assert_eq!(template.point_parameters(i)?["y"], y);
    }
    Ok(())
}

#[test]
fn forward_step_guard_cannot_supply_list_or_temperature_operands() {
    for (axis, name) in [
        (".step param y list {f(1)}", ".func f"),
        (".step param y list {alias}", ".param bias"),
        (".step lin param y 1 {bias} 1", ".param bias"),
        (".temp {f(1)} 30", ".func f"),
        (".temp {bias} 30", "bias"),
    ] {
        let deck = cards(&format!(
            ".param mode=0 bias=2 alias={{bias+1}}
.func f(x) x
.if mode
.func f(x) x+10
.param bias=5
.endif
{axis}
.step param mode list 0 1
V1 out 0 1"
        ));
        let err = Template::new(&deck, 0).err().expect(axis).to_string();
        assert!(err.contains(name) && err.contains(".if"), "{axis}: {err}");
    }
}

#[test]
fn later_list_prefix_cannot_fall_back_to_a_forward_guard_default() -> Result<()> {
    for operand in ["helper(1)", "alias"] {
        let deck = cards(&format!(
            ".param mode=0 bias=2 alias={{bias+1}}
.func f(x) x+2
.func helper(x) f(x)
.step param outer list 0 1
.if outer
.if mode
.func f(x) x+10
.param bias=5
.endif
.endif
.step param y list {{{operand}}}
.step param mode list 0 1
V1 out 0 {{y}}"
        ));
        let template = Template::new(&deck, 0)?;
        assert_eq!(template.point_parameters(0)?["y"], 3.);
        let err = template.point_parameters(2).unwrap_err().to_string();
        assert!(err.contains(".step y") && err.contains(".if"), "{err}");
    }
    Ok(())
}

#[test]
fn nested_steps_keep_list_order_and_vary_the_last_range_fastest() -> Result<()> {
    let deck = cards(
        ".step param z list 3 1 3
.step LIN param a 2 1 -1
.step DEC param m 1 100 1
V1 out 0 {z+a+m}",
    );
    let template = Template::new(&deck, 0)?;
    assert_eq!(template.axes(), ["z", "a", "m"]);
    assert_eq!(template.point_count(), 18);
    let mut i = 0;
    for z in [3., 1., 3.] {
        for a in [2., 1.] {
            for m in [1., 10., 100.] {
                let point = template.elaborate(i, &mut BTreeSet::new())?.0;
                let p = &point.parameters;
                assert_eq!((p["z"], p["a"]), (z, a));
                assert!((p["m"] - m).abs() < 1e-12);
                i += 1;
            }
        }
    }
    Ok(())
}

#[test]
fn nested_steps_bind_lists_between_ranges_by_point_index() -> Result<()> {
    let deck = cards(
        ".step dec param rail 1 10 1
.step param bias list {rail+1} {rail}
.step lin param gain 1 2 1
V1 out 0 {bias*gain}",
    );
    let template = Template::new(&deck, 0)?;
    let expected = [2., 4., 1., 2., 11., 22., 10., 20.];
    assert_eq!(template.point_count(), expected.len());
    for i in (0..expected.len()).rev() {
        let point = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(
            crate::deck::dc_source_value(&point.elements()[0].args),
            Some(expected[i])
        );
    }
    Ok(())
}

#[test]
fn nested_steps_keep_equal_range_endpoints_as_single_points() -> Result<()> {
    let deck = cards(
        ".step lin param start 2 2 -1
.step param n list 4 1
.step dec param scale 10 10 3
V1 out 0 {start+n*scale}",
    );
    let template = Template::new(&deck, 0)?;
    assert_eq!(template.point_count(), 2);
    for (i, voltage) in [42., 12.].into_iter().enumerate() {
        let point = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(
            crate::deck::dc_source_value(&point.elements()[0].args),
            Some(voltage)
        );
    }
    Ok(())
}

#[test]
fn nested_sweep_accepts_descending_logarithmic_parameters() -> Result<()> {
    for (axis, values) in [
        ("dec param x 10 1 1", &[10., 1.][..]),
        ("oct param x 8 1 1", &[8., 4., 2., 1.]),
    ] {
        let deck = cards(&format!(".step param z list 2 1\n.step {axis}\nV1 out 0 1"));
        let template = Template::new(&deck, 0)?;
        assert_eq!(template.point_count(), 2 * values.len());
        for i in 0..template.point_count() {
            let point = template.elaborate(i, &mut BTreeSet::new())?.0;
            assert_eq!(point.parameters["x"], values[i % values.len()]);
        }
    }
    Ok(())
}

#[test]
fn nested_steps_report_empty_ranges_at_the_offending_axis() {
    for (args, reason) in [
        ("PARAM,x,LIST,", "empty LIST"),
        ("lin param x", "expected START STOP INCREMENT"),
        ("param x 1 3 -1", "increment"),
        ("lin param x 3 1 1", "increment"),
        ("lin param x 1 3 0", "increment"),
        ("dec param x 10 0 1", "stop"),
        ("oct param x 8 -1 1", "stop"),
        ("dec param x 0 10 1", "start"),
        ("dec param x", "positive integer count"),
        ("dec param x 1 10 0", "positive"),
    ] {
        let mut deck = cards(&format!(".step param z list 2 1\n.step {args}\nV1 out 0 1"));
        deck.lines[1].source = Some(SourceLine {
            file: Path::new("nested.sp").into(),
            line: 7,
        });
        let err = Template::new(&deck, 0).err().expect(args).to_string();
        assert!(err.starts_with("nested.sp:7: .step x"), "{err}");
        assert!(
            err.to_ascii_lowercase()
                .contains(&reason.to_ascii_lowercase()),
            "{err}"
        );
    }
}

fn assert_step_error(args: &str, reasons: &[&str]) {
    let mut deck = cards(&format!(".param zero=0\n.step {args}\nV1 out 0 1"));
    deck.lines[1].source = Some(SourceLine {
        file: Path::new("sweep.inc").into(),
        line: 12,
    });
    let err = Template::new(&deck, 0).err().expect(args).to_string();
    assert!(err.starts_with("sweep.inc:12: .step x: "), "{args}: {err}");
    let message = err.to_ascii_lowercase();
    for reason in reasons {
        assert!(message.contains(reason), "{args}: {err}");
    }
}

#[test]
fn step_dec_and_oct_require_positive_bounds_and_counts() {
    for (scale, unit) in [("dec", "decade"), ("OCT", "octave")] {
        for (range, reason) in [
            ("10 1 1000000", ["point limit", "1000000"]),
            ("0 10 1", ["start", "positive"]),
            ("-1 10 1", ["start", "positive"]),
            ("1 {zero} 1", ["stop", "positive"]),
            ("1 -10 1", ["stop", "positive"]),
        ] {
            assert_step_error(&format!("{scale} param x {range}"), &reason);
        }
        for count in ["0", "-1", "{zero}", "1.5"] {
            assert_step_error(
                &format!("{scale} param x 1 10 {count}"),
                &[&format!("points per {unit} must be a positive integer")],
            );
        }
    }
}

#[test]
fn step_lin_rejects_zero_increment_even_at_equal_bounds() {
    for args in ["lin param x 0 1 0", "lin x 2 2 -0", "param x 2 1 {zero}"] {
        assert_step_error(args, &["nonzero increment"]);
    }
}

#[test]
fn step_list_requires_a_value() {
    for args in ["param x list", "x LIST , ,", "PARAM,x,LIST,"] {
        assert_step_error(args, &["empty list"]);
    }
}

#[test]
fn step_ranges_and_lists_preserve_point_order() -> Result<()> {
    for (args, expected) in [
        ("dec param x 1 100 1", [1., 10., 100.]),
        ("dec param x 1e-3 9e-6 1", [1e-3, 1e-4, 1e-5]),
        ("oct param x 10 2 1", [10., 5., 2.5]),
        ("oct param x 1 4 1", [1., 2., 4.]),
        ("lin param x -1 1 1", [-1., 0., 1.]),
        ("lin param x 1 -1 -1", [1., 0., -1.]),
        ("param x list 2 0 2", [2., 0., 2.]),
    ] {
        let deck = cards(&format!(".step {args}\nV1 out 0 {{x}}"));
        let template = Template::new(&deck, 0)?;
        assert_eq!(template.point_count(), expected.len(), "{args}");
        for (i, value) in expected.into_iter().enumerate() {
            let x = template.point_parameters(i)?["x"];
            assert!((x - value).abs() < 1e-12, "{args}: point {i} was {x}");
        }
    }
    Ok(())
}

#[test]
fn nested_lists_distinguish_bare_parameters_from_source_steps() -> Result<()> {
    for (name, source, expected) in [
        ("vdd", "", [1., 2.]),
        ("ibias", "", [1., 2.]),
        ("vdd", "VDD rail 0 0", [4.5, 4.5]),
        ("ibias", "IBIAS rail 0 0", [4.5, 4.5]),
    ] {
        let deck = cards(&format!(
            ".param {name}=9
.step {name} list 2 4
.step param bias list {{{name}/2}}
V1 out 0 {{bias}}
{source}"
        ));
        let template = Template::new(&deck, 0)?;
        assert_eq!(template.point_count(), 2);
        for (i, bias) in expected.into_iter().enumerate() {
            let point = template.elaborate(i, &mut BTreeSet::new())?.0;
            assert_eq!(point.parameters["bias"], bias, "{name} {source}");
            assert_eq!(
                crate::deck::dc_source_value(&point.elements()[0].args),
                Some(bias)
            );
        }
    }
    Ok(())
}

#[test]
fn nested_lists_follow_deferred_bare_steps() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("nested.sp");
    std::fs::write(dir.0.join("model.inc"), ".model diode d")?;
    std::fs::write(
        dir.0.join("supply.lib"),
        ".lib tt
VDD rail 0 0
.endl tt",
    )?;
    for (outer, guard, expected) in [
        ("", ".if 0\nVDD rail 0 0\n.endif", vec![1., 2.]),
        ("", ".if 1\n.include model.inc\n.endif", vec![1., 2.]),
        (
            ".step param enable list 0 1",
            ".if enable\n.lib supply.lib tt\n.endif",
            vec![1., 2., 4.5, 4.5],
        ),
        (
            ".step temp list 25 85",
            ".if temper>50\nVDD rail 0 0\n.endif",
            vec![1., 2., 4.5, 4.5],
        ),
    ] {
        std::fs::write(
            &path,
            format!(
                "deferred step
.param vdd=9
{outer}
.step vdd list 2 4
.step param bias list {{vdd/2}}
V1 out 0 {{bias}}
{guard}
.end"
            ),
        )?;
        let deck = Cards::load(&path)?;
        let template = Template::new(&deck, 0)?;
        assert_eq!(template.point_count(), expected.len());
        for (i, bias) in expected.into_iter().enumerate() {
            let point = template.elaborate(i, &mut BTreeSet::new())?.0;
            assert_eq!(point.parameters["bias"], bias, "{guard} at {i}");
            assert_eq!(
                crate::deck::dc_source_value(&point.elements()[0].args),
                Some(bias)
            );
        }
    }
    Ok(())
}

#[test]
fn hb_fund_specializes_series_resistors_only_for_simulation() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("series.sp");
    std::fs::write(
        &path,
        "series loss
V1 in 0 pulse(0 1 0 1u 1u 498u 1m)
Rs in out 0.25
Rload out 0 1k
.end",
    )?;
    let flags = BTreeMap::from([("--fund".into(), "1k".into())]);
    let (cards, _) = crate::deck::load_inputs(&path, &flags, false, Some("hb"))?;
    let template = Template::new(&cards, 0)?;
    let mut inputs = BTreeSet::new();
    let (deck, extra, ..) = template.elaborate(0, &mut inputs)?;
    assert!(matches!(
        &extra[..],
        [(
            Extra::Linear {
                voltage: true,
                gain: 0.25,
                ..
            },
            _
        )]
    ));
    assert!(!deck.elements().iter().any(|e| e.name == "rs"));
    let reference = template.reference_at(0, &cards, &mut inputs, None)?;
    assert!(reference
        .iter()
        .any(|line| line.text.eq_ignore_ascii_case("Rs in out 0.25")));
    Ok(())
}

#[test]
fn large_corner_table_preserves_observers_and_lexical_references() -> Result<()> {
    let mut src = String::from(
        ".param gain=agauss(2,0.01,1) cap=1p\n\
         .subckt load p\nC1 p 0 {CAP*Gain}\n.ends\nX1 a load\nV1 a 0 1",
    );
    let small = cards(&src);
    for i in 0..128 {
        write!(src, "\n.param corner_{i}={{gain+{i}}}")?;
    }
    let large = cards(&src);
    let small = Template::new(&small, 8732)?;
    let large = Template::new(&large, 8732)?;
    for run in 0..4 {
        let expected = small.elaborate_run(0, run, &mut BTreeSet::new())?.0;
        let actual = large.elaborate_run(0, run, &mut BTreeSet::new())?.0;
        for (k, v) in &expected.parameters {
            assert_eq!(actual.parameters[k].to_bits(), v.to_bits());
        }
        for i in 0..128 {
            assert_eq!(
                actual.parameters[&format!("corner_{i}")].to_bits(),
                (expected.parameters["gain"] + f64::from(i)).to_bits()
            );
        }
        assert_eq!(actual.elements().len(), expected.elements().len());
        for (a, b) in actual.elements().iter().zip(expected.elements()) {
            assert_eq!(a.args, b.args);
        }
    }
    Ok(())
}

#[test]
fn mixed_noise_declarations_are_duplicates() {
    let dotted = ".noise V(a) V1 lin 1 1k 1k";
    let bare = "NoIsE V(b) V1 lin 1 1k 1k";
    for (first, second) in [(dotted, bare), (bare, dotted)] {
        for src in [
            format!("{first}\n{second}"),
            format!("{first}\n.if 1\n{second}\n.endif"),
        ] {
            let err = elaborate(&src).expect_err("accepted two noise sweeps");
            assert!(err.to_string().contains("multiple .noise"), "{err}");
        }
    }
}

#[test]
fn model_card_parentheses_preserve_expressions_and_continuations() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("models.sp");
    std::fs::write(
        &path,
        "models
.param base=50
.model junction D(IS=1p,
+ RS=(2 + 3))
.MODEL fet NMOS (
+ LEVEL = {base + (2 * 2)}
+ VTH0 = max(0.4, 0.5) )
.model native mos4 ( label=\"a,b)c\" )
.end",
    )?;
    let input = Cards::load(&path)?;
    let deck = Template::new(&input, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    assert_eq!(deck.models["fet"].model_type, "bsim4_ecl");
    assert!(deck.models["fet"].numeric.contains(&("vth0".into(), 0.5)));
    assert_eq!(
        deck.models["junction"].numeric,
        [("is".into(), 1e-12), ("rs".into(), 5.)]
    );
    assert_eq!(
        deck.models["native"].strings,
        [("label".into(), "a,b)c".into())]
    );
    Ok(())
}

#[test]
fn model_card_duplicate_parameters_are_case_insensitive_and_local() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("duplicate.sp");
    for (body, key) in [
        ("D(IS=1p\n+ is = 2p)", "is"),
        ("mos4 vth0 1 VTH0=2", "vth0"),
        ("NMOS(level=54 LEVEL=14)", "level"),
        ("NMOS level=54 vth0={missing} VTH0=2", "vth0"),
    ] {
        std::fs::write(&path, format!("models\n.model m {body}\n.end"))?;
        let input = Cards::load(&path)?;
        let routed = Template::new(&input, 0)
            .and_then(|t| t.elaborate(0, &mut BTreeSet::new()).map(|v| v.0));
        for result in [routed, parse_spice_cards(&input)] {
            let err = result.expect_err(body).to_string();
            assert!(
                err.contains("duplicate.sp:2")
                    && err.contains(&format!("duplicate model parameter {key}")),
                "{err}"
            );
        }
    }
    elaborate(".model a d(is=1p)\n.model b d(is=2p)\n.if 0\n.model c d(is=1p is=2p)\n.endif")?;
    Ok(())
}

fn reject_spectre_model(body: &str, diagnostic: &str) -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("models.scs");
    let text = format!("simulator lang=spectre\nV1 (in 0) vsource dc=1\n{body}\n");
    std::fs::write(&path, text)?;
    let err = crate::deck::load_deck(&path, &BTreeMap::new())
        .err()
        .expect(body)
        .to_string();
    assert!(err.contains(&format!("models.scs:{diagnostic}")), "{err}");
    Ok(())
}

#[test]
fn spectre_duplicate_sheet_resistance_precedes_unsupported_parameter() -> Result<()> {
    reject_spectre_model(
        "model rm resistor rsh=100 rsh=200",
        "3: model rm: duplicate parameter rsh",
    )
}

#[test]
fn spectre_grouped_model_continuation_keeps_the_opening_line() -> Result<()> {
    reject_spectre_model(
        "model dm diode (IS=1p \\\n is=2p)",
        "3: model dm: duplicate parameter is",
    )
}

#[test]
fn spectre_duplicate_level_precedes_mos_master_selection() -> Result<()> {
    reject_spectre_model(
        "model nch nmos LEVEL=1 level=54",
        "3: model nch: duplicate parameter level",
    )
}

#[test]
fn spectre_duplicate_bin_bound_identifies_the_numbered_member() -> Result<()> {
    reject_spectre_model(
        "model nch bsimcmg {\n 2: lmin=1n lmin=2n\n}",
        "4: model nch.2: duplicate parameter lmin",
    )
}

#[test]
fn spectre_duplicate_altergroup_key_points_to_the_overlay() -> Result<()> {
    reject_spectre_model(
        "model dm diode is=1p\nchange altergroup {\nmodel dm diode is=2p is=3p\n}",
        "5: model dm: duplicate parameter is",
    )
}

#[test]
fn spectre_duplicate_version_precedes_osdi_descriptor_lookup() -> Result<()> {
    reject_spectre_model(
        "model native osdi descriptor=foo version=\"4.8.2\" version=4",
        "3: model native: duplicate parameter version",
    )
}

#[test]
fn spectre_duplicate_length_precedes_mtline_operand_checks() -> Result<()> {
    reject_spectre_model(
        "model line mtline len=1 len=2",
        "3: model line: duplicate parameter len",
    )
}

#[test]
fn spectre_language_switch_keeps_spice_model_diagnostics() -> Result<()> {
    reject_spectre_model(
        "simulator lang=spice\n.model m nmos level=49 version=3.2.4 version=3.3",
        "4: .model m: duplicate model parameter version",
    )
}

#[test]
fn model_card_rejects_malformed_headers_and_parameter_lists() {
    for (card, reason) in [
        (".model", "missing model name"),
        (".model m", "missing model type"),
        (".model m (is=1p)", "missing model type"),
        (".model m level=54", "missing model type"),
        (".model m level = 54", "missing model type"),
        (".model m D(is=1p", "unclosed"),
        (".model m D is=1p)", "unmatched"),
        (".model m nmos(level=54 vth0=(1+2)", "unclosed"),
        (".model m nmos(level=54))", "unmatched"),
        (".model m D(is=)", "value"),
        (".model m D(is=,1p)", "value"),
        (".model m D(,is=1p)", "value"),
        (".model m nmos(level=54,,vth0=.4)", "value"),
        (".model m mos4(vth0=.4,)", "value"),
    ] {
        for result in [elaborate(card), parse_spice_cards(&cards(card))] {
            let err = result.expect_err(card).to_string();
            assert!(
                err.contains(".model") && err.contains(reason),
                "{card}: {err}"
            );
        }
    }
}

#[test]
fn model_card_level_requires_a_resolved_numeric_expression() -> Result<()> {
    for kind in ["nmos", "D", "mos4"] {
        for expr in ["unknown", "{unknown + 1}", "'unknown'"] {
            let card = format!(".model m {kind}(LeVeL={expr})");
            for result in [elaborate(&card), parse_spice_cards(&cards(&card))] {
                let err = result.expect_err(&card).to_string();
                assert!(
                    err.contains("level") && err.contains("unknown"),
                    "{card}: {err}"
                );
            }
        }
    }
    let deck = elaborate(".param lv=1\n.model m nmos(level=lv)")?;
    assert_eq!(deck.models["m"].model_type, "nmos");
    assert_eq!(deck.models["m"].numeric, [("level".into(), 1.)]);
    Ok(())
}

#[test]
fn foundry_levels_preserve_polarity_and_native_models() {
    for (level, target, kinds) in [
        ("14", "bsim4_ecl", ["NMOS", "PMOS"]),
        ("54.0", "bsim4_ecl", ["NMOS", "PMOS"]),
        ("103.60", "psp103va", ["NMOS", "PMOS"]),
        ("72", "bsimcmg_va", ["NMOS", "PMOS"]),
        ("73", "hisimhv_va", ["NMOS", "PMOS"]),
        ("77", "bsimbulk", ["NMOS", "PMOS"]),
        ("70", "bsimsoi_va", ["NMOS", "PMOS"]),
        ("8", "hicuml2va", ["NPN", "PNP"]),
        ("9", "vbic13_4t", ["NPN", "PNP"]),
    ] {
        for (kind, polarity) in kinds.into_iter().zip([1., -1.]) {
            let src = format!(".model bin {kind}(LEVEL={level})\n.model native psp103va type=-1");
            let deck = elaborate(&src).unwrap();
            let model = &deck.models["bin"];
            assert_eq!(model.model_type, target);
            assert!(model.numeric.contains(&("type".into(), polarity)));
            assert_eq!(deck.models["native"].numeric, [("type".into(), -1.)]);
        }
    }
}

#[test]
fn literal_versions_stay_numeric_outside_bsim3() -> Result<()> {
    for (level, version, descriptor) in [(54, "4.50", "bsim4_ecl"), (72, "107", "bsimcmg_va")] {
        for fields in [
            format!("level={level} version={version}"),
            format!("version={version} level={{{level}}}"),
        ] {
            let card = format!(".model n nmos {fields}");
            let deck = elaborate(&card)?;
            assert_eq!(deck.models["n"].model_type, descriptor);
            // Also exercise the native renderer used by unrouted cards.
            let rendered = native_model(
                &cards(&card).lines[0],
                &ScopedEnv::default(),
                DrawKey::default(),
                None,
            )?;
            let native = zams_solve::parse_spice_str(&format!("title\n{rendered}"), None)?;
            for model in [&deck.models["n"], &native.models["n"]] {
                assert!(model.numeric.iter().all(|(k, _)| k != "version"), "{card}");
                assert_eq!(
                    model.strings,
                    [("version".into(), version.into())],
                    "{card}"
                );
            }
        }
    }
    Ok(())
}

fn read_spice_decks(path: &Path, cards: &Cards) -> Result<[SpiceDeck; 2]> {
    let cli = Template::new(cards, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    Ok([cli, zams_solve::parse_spice_file(path)?])
}

#[test]
fn dollar_comments_preserve_continued_globals_and_include_paths() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("deck.sp");
    std::fs::create_dir(dir.0.join("dir"))?;
    std::fs::write(dir.0.join("dir/x.inc"), "Rload out 0 1k")?;
    for header in ["title", "simulator lang=spice"] {
        for globals in [
            ".global vdd\n$ analog supplies\n+ vss $was gnda",
            ".global vdd\n$\n+ vss $was gnda",
        ] {
            std::fs::write(
                &path,
                format!(
                    "{header}\n{globals}
.subckt cell p
R1 vdd gnda 1k
R2 gnda vss 1k
.ends
X1 out cell
.end"
                ),
            )?;
            let cards = Cards::load(&path)?;
            if header == "title" {
                assert_eq!(cards.lines[0].text, ".global vdd vss");
            }
            for deck in read_spice_decks(&path, &cards)? {
                assert_eq!(deck.elements()[0].nodes, ["vdd", "x1.gnda"]);
                assert_eq!(deck.elements()[1].nodes, ["x1.gnda", "vss"]);
            }
        }
        let include = ".include $ note\n+ dir//x.inc";
        std::fs::write(&path, format!("{header}\n{include}\n.end"))?;
        let cards = Cards::load(&path)?;
        for deck in read_spice_decks(&path, &cards)? {
            assert_eq!(deck.elements().len(), 1);
            assert_eq!(deck.elements()[0].nodes, ["out", "0"]);
        }
    }
    Ok(())
}

#[test]
fn continued_model_and_file_operands_survive_cli_and_library_readers() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("deck.sp");
    let models = dir.0.join("dir");
    std::fs::create_dir(&models)?;
    std::fs::write(
        models.join("models.lib"),
        ".lib ff\n.param dvth=1\n.endl\n.lib tt//typical\n.param dvth=0.125\n.endl",
    )?;
    let includes = ".include\n+ dir//x.inc\n.lib dir//models.lib\n+ tt // selector";
    std::fs::write(dir.0.join("nested.inc"), includes)?;
    for header in ["title", "simulator lang=spice"] {
        for comment in [";", "//", "$"] {
            let model = format!(".model n nmos level=1 vto='vth0 + {comment} don't fold\n+ dvth' {comment} corner shift\n+ kp=100u");
            std::fs::write(models.join("x.inc"), format!(".param vth0=0.5\n{model}"))?;
            for body in [includes, ".include nested.inc"] {
                std::fs::write(&path, format!("{header}\n{body}\n.end"))?;
                let cards = Cards::load(&path)?;
                for deck in read_spice_decks(&path, &cards)? {
                    let fields = &deck.models["n"].numeric;
                    assert!(fields.contains(&("vto".into(), 0.625)), "{fields:?}");
                    assert!(fields.contains(&("kp".into(), 1e-4)), "{fields:?}");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn mixed_spice_backslash_file_operands_reach_both_readers() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("deck.sp");
    std::fs::create_dir(dir.0.join("dir"))?;
    std::fs::write(dir.0.join("dir/x.inc"), "R1 out 0 1k")?;
    std::fs::write(
        dir.0.join("dir/models.lib"),
        ".lib TT\nV1 out 0 1\n.endl tt",
    )?;
    std::fs::write(
        &path,
        r"simulator lang=spice
.include \
dir//x.inc
.lib \
dir//models.lib tt
.end",
    )?;
    let cards = Cards::load(&path)?;
    for deck in read_spice_decks(&path, &cards)? {
        let names: Vec<_> = deck.elements().iter().map(|e| e.name.as_str()).collect();
        assert_eq!(names, ["r1", "v1"]);
    }
    Ok(())
}

#[test]
fn spice_backslash_closes_the_quote_before_plus_continuations() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("deck.sp");
    std::fs::write(
        &path,
        r"simulator lang=spice
.param vth0=0.5 dvth=0.125
.model n nmos level=1 vto='vth0 + \
  dvth' // shift
+ kp=100u $ don't drop
+ lambda=0.1
.end",
    )?;
    let cards = Cards::load(&path)?;
    for deck in read_spice_decks(&path, &cards)? {
        let fields = &deck.models["n"].numeric;
        assert!(fields.contains(&("vto".into(), 0.625)), "{fields:?}");
        assert!(fields.contains(&("kp".into(), 1e-4)), "{fields:?}");
        assert!(fields.contains(&("lambda".into(), 0.1)), "{fields:?}");
    }
    Ok(())
}

#[test]
fn level_54_preserves_ecl_binunit_and_descriptor() -> Result<()> {
    for units in [1, 2] {
        let deck = elaborate(&format!(
            ".param units={units}\n.model nch nmos LEVEL=54 BINUNIT={{units}}\nM1 d g 0 0 nch"
        ))?;
        let model = &deck.models["nch"];
        assert_eq!(model.model_type, "bsim4_ecl");
        assert!(model.numeric.contains(&("binunit".into(), units as f64)));
    }
    Ok(())
}

#[test]
fn port_fields_have_distinct_replayable_draws() -> Result<()> {
    let draw = "{agauss(50,1,1)}";
    for seed in 0..32 {
        let key = DrawKey::new(seed, 0).named("p1");
        let port = |args: &str| {
            crate::rf::spice_port("p1", args, |field, s| {
                value(s, &Env::new(), key.named(field))
            })
        };
        let p = port(&format!("a 0 num=1 z0={draw} dc={draw}"))?;
        assert_ne!(p.dc, p.z0);
        for args in [
            format!("a 0 1 {draw} {draw}"),
            format!("a 0 {draw} DC {draw}"),
            format!("a 0 {draw} R={draw} PORT=1"),
            format!("a 0 dc={draw} portnum=1 r={draw}"),
        ] {
            let q = port(&args)?;
            assert_eq!((q.number, q.z0, q.dc), (p.number, p.z0, p.dc));
        }
    }
    Ok(())
}

#[test]
fn parasitics_exclude_mos_model_and_space_separated_parameters() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("pins.dspf");
    let cards = cards("M1 d g 0 0 nf l 1u w 10u\n.model nf nmos level=54");
    let bind = |net: &str, pin: usize| -> Result<SpiceDeck> {
        std::fs::write(
            &path,
            format!("*|NET {net} 0\n*|I (tap M1 {pin} I 0 0 0)\nRw {net} tap 100\n"),
        )?;
        let network = Arc::new(crate::rc::Network::load(&path)?);
        let template = Template::with_pins(&cards, 0, Some(network), DrawKey::default())?;
        Ok(template.elaborate(0, &mut BTreeSet::new())?.0)
    };
    // Matching the net to the model name would let a bad pin rewrite it.
    let err = bind("nf", 5).expect_err("model accepted as a pin");
    assert!(
        err.to_string().contains("unknown extraction pin m1:5"),
        "{err}"
    );
    let deck = bind("d", 1)?;
    let mos = &deck.elements()[0];
    assert_eq!(mos.nodes, ["tap", "g", "0", "0"]);
    assert_eq!(mos.args[0], "nf");
    assert_eq!(mos.args[1], "l");
    assert_eq!(mos.args[2].parse::<f64>()?, 1e-6);
    assert_eq!(mos.args[3], "w");
    assert_eq!(mos.args[4].parse::<f64>()?, 1e-5);
    Ok(())
}

#[test]
fn scale_uses_drawn_parameters_and_scales_only_instance_geometry_before_binning() {
    let src = ".param l=2 w=3
.subckt cell a
M1 a a 0 0 family l=200 length={l} width={w} ad=6 as=7 pd=8 ps=9 nf=2 sa=5 sb=4 sd=3 sc=2
N2 a a 0 0 family length 2 width 3 sa 5
R1 a 0 {l*w}
.model family.0 nmos level=54 lmin=1 lmax=10 wmin=1 wmax=10
.model family.1 nmos level=54 lmin=1u lmax=10u wmin=0 wmax=10u vth0={l*w} binunit=1
.ends
X1 a cell
.options reltol=1e-4 scale=1u";
    let deck = elaborate(src).unwrap();
    assert_eq!((deck.parameters["l"], deck.parameters["w"]), (2., 3.));
    let [m, n, r] = deck.elements() else {
        panic!("expected two native devices and a resistor")
    };
    for e in [m, n] {
        let params: Env = e.args[1..]
            .as_chunks::<2>()
            .0
            .iter()
            .map(|[key, value]| (key.clone(), value.parse().unwrap()))
            .collect();
        if e.kind == 'm' {
            assert_eq!(e.args[0], "x1.family%2e1");
            assert_eq!((params["l"], params["w"]), (2e-6, 3e-6));
            for (k, x) in [
                ("ad", 6e-12),
                ("as", 7e-12),
                ("pd", 8e-6),
                ("ps", 9e-6),
                ("nf", 2.),
                ("sa", 5e-6),
                ("sb", 4e-6),
                ("sd", 3e-6),
                ("sc", 2e-6),
            ] {
                assert!((params[k] - x).abs() < x * 1e-14);
            }
        } else {
            assert_eq!(e.args[0], "x1.family%2e0");
            assert_eq!(
                (params["length"], params["width"], params["sa"]),
                (2., 3., 5.)
            );
        }
    }
    let card = &deck.models[&m.args[0]];
    assert!(card.numeric.contains(&("vth0".into(), 6.)));
    assert!(card.numeric.contains(&("binunit".into(), 1.)));
    assert_eq!(r.args[0].parse::<f64>().unwrap(), 6.);
    assert!(!deck.options.contains_key("scale"));
    let cards = cards(src);
    let reference = Template::new(&cards, 0)
        .unwrap()
        .reference_lines(0, &cards, &mut BTreeSet::new())
        .unwrap();
    assert!(reference.iter().any(|l| l.text.contains("scale=1u")));
    assert!(reference
        .iter()
        .any(|l| l.text.starts_with("m1 ") && l.text.contains(" l=2e0")));
}

#[test]
fn routed_bipolar_aliases_follow_each_call_and_exclude_literal_n_cards() -> Result<()> {
    let cards = cards(
        ".model vb npn level=9
.subckt cell c b
Q1 c b 0 0 vb
.ends
X1 c b cell
X2 c b cell
Q2 c b 0 0 vb
NQ3 c b 0 0 vb",
    );
    let router = Template::new(&cards, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .5;
    assert_eq!(
        router.bipolar_aliases,
        BTreeMap::from([
            ("q2".into(), "nq2".into()),
            ("x1.q1".into(), "x1.nq1".into()),
            ("x2.q1".into(), "x2.nq1".into()),
        ])
    );
    Ok(())
}

#[test]
fn vbic_descriptor_selection_respects_the_requested_revision() -> Result<()> {
    let select = |kind: &str, providers: &[&str]| -> Result<_> {
        let deck = elaborate(&format!(".model dut {kind}"))?;
        let card = &deck.models["dut"];
        Ok(zams_osdi::vbic_descriptor(
            &card.model_type,
            &card.numeric,
            |name| providers.contains(&name),
        ))
    };
    let four = "vbic13_4t";
    let five = "vbic13_5t";
    assert_eq!(select("vbic", &["vbic", four, five])?, Some("vbic"));
    for kind in ["vbic", "npn level=9", "pnp level=9"] {
        assert_eq!(select(kind, &[five, four])?, Some(four));
        assert_eq!(select(kind, &[five])?, Some(five));
        assert_eq!(select(kind, &["unrelated"])?, None);
    }
    assert_eq!(select(four, &[five])?, None);
    assert_eq!(select("vbic13_4t level=9", &[five])?, None);
    assert_eq!(select(five, &[four])?, None);
    assert_eq!(select("npn level=1", &[four])?, None);
    Ok(())
}

#[test]
fn vbic_routes_temperature_and_thermal_pins_without_a_library() -> Result<()> {
    for (card, descriptor) in [
        ("pnp level=9", "vbic13_4t"),
        ("VBiC type=-1", "vbic"),
        ("VBIC13_4T type=-1", "vbic13_4t"),
        ("VBIC13_5T type=-1", "vbic13_5t"),
    ] {
        let deck = elaborate(&format!(
            ".param local=37
Q1 (c b e s heat) dut TEMP={{local}} dtemp=15 selft=1
Q2 c b e s dut
N1 c b e s dut temp=310.15 dtemp=15
.model dut {card} rth=200 cth=3p"
        ))?;
        let model = &deck.models["dut"];
        assert_eq!(model.model_type, descriptor);
        if descriptor == "vbic" {
            use zams_cli::pdk_install::Engine;
            assert!(matches!(
                Engine::for_card_with_strings(descriptor, &model.numeric, &model.strings),
                Some(Engine::Vbic)
            ));
        }
        assert!(model.numeric.contains(&("type".into(), -1.)));
        assert!(model.numeric.contains(&("rth".into(), 200.)));
        assert!(model.numeric.contains(&("cth".into(), 3e-12)));
        let [wired, private, raw] = deck.elements() else {
            panic!("expected three devices")
        };
        assert_eq!(wired.name, "nq1");
        assert_eq!(wired.nodes, ["c", "b", "e", "s", "heat"]);
        assert_eq!(private.nodes, ["c", "b", "e", "s"]);
        let param = |device: &zams_solve::SpiceElement, key: &str| {
            device.args[1..]
                .as_chunks::<2>()
                .0
                .iter()
                .find(|p| p[0] == key)
                .map(|p| p[1].parse::<f64>().unwrap())
        };
        for device in [wired, raw] {
            assert_eq!(param(device, "temp"), Some(310.15));
            assert_eq!(param(device, "dtemp"), Some(15.));
        }
        assert_eq!(param(wired, "sw_et"), Some(1.));
        assert_eq!(param(private, "sw_et"), Some(0.));
        assert_eq!(param(raw, "sw_et"), None);
    }
    Ok(())
}

#[test]
fn sg13g2_native_pnp_preserves_local_temperature_in_a_vbic_deck() -> Result<()> {
    let deck = elaborate(
        ".model hbt npn level=9
.subckt cell c b e rise=5
.model local pnp level=1
Qp c b e local area=2 dtemp=rise
.ends
X1 c b 0 cell rise=12
Qn c b 0 hbt",
    )?;
    let [pnp, npn] = deck.elements() else {
        panic!("expected two devices")
    };
    assert_eq!(pnp.kind, 'q');
    assert_eq!(pnp.args[1..], ["2", "dtemp", "12"]);
    assert_eq!(npn.kind, 'n');
    assert_eq!(npn.nodes, ["c", "b", "0", "0"]);
    Ok(())
}

#[test]
fn vbic_uses_the_lexical_model_and_folds_only_the_private_ihp_dummy() {
    let src = ".model qmod pnp level=9
.subckt npn13G2 c b e bn
.param selft=0
Rt t 0 R = 1e9
Qh c b e s t qmod dtemp=2
Rsub s bn 100
.model qmod npn level=9
.ends
X1 c b 0 0 npn13G2
Qp (c b 0 0) qmod 2";
    let deck = elaborate(src).unwrap();
    let [h, r, p] = deck.elements() else {
        panic!("unexpected device count")
    };
    assert_eq!(h.name, "x1.nqh");
    assert_eq!(h.nodes, ["c", "b", "0", "x1.s"]);
    assert_eq!(h.args[0], "x1.qmod");
    assert!(h
        .args
        .windows(2)
        .any(|w| w[0] == "sw_et" && w[1].parse::<f64>() == Ok(0.)));
    assert_eq!(r.name, "x1.rsub");
    assert_eq!((p.kind, p.args[0].as_str()), ('n', "qmod"));
    assert_eq!(p.args[1], "$mfactor");
    assert_eq!(p.args[2].parse::<f64>().unwrap(), 2.);
    let renamed = src
        .replace("Rt t 0", "Rthermal 0 theta")
        .replace("s t qmod", "s theta qmod");
    assert_eq!(elaborate(&renamed).unwrap().elements()[0].name, "x1.nqh");
    assert!(elaborate(&format!("{renamed}\n.global theta")).is_err());
    for wired in [
        src.replace("1e9", "1e6"),
        src.replace("Rsub", "Cthermal t 0 1p\nRsub"),
        src.replace("Rsub", "Bmonitor watch 0 V=I(rt)\nRsub"),
        src.replace("s t qmod", "t t qmod"),
    ] {
        let deck = elaborate(&wired).unwrap();
        let q = deck.elements().iter().find(|e| e.name == "x1.nqh").unwrap();
        assert_eq!(q.nodes[4], "x1.t");
        assert!(deck.elements().iter().any(|e| e.name == "x1.rt"));
    }
    assert!(elaborate(&format!("{src}\n.global t"))
        .err()
        .unwrap()
        .to_string()
        .contains("thermal"));
    for name in ["npn13G2", "npn13G2l", "npn13G2v", "custom_hbt"] {
        let wrapper = src.replace("npn13G2", name);
        assert_eq!(elaborate(&wrapper).unwrap().elements()[0].name, "x1.nqh");
        let external = wrapper
            .replace(name, &format!("{name}_5t"))
            .replace("c b e bn\n", "c b e bn t\n")
            .replace("X1 c b 0 0 ", "X1 c b 0 0 heat ");
        let deck = elaborate(&external).unwrap();
        let q = deck.elements().iter().find(|e| e.name == "x1.nqh").unwrap();
        assert_eq!(q.nodes, ["c", "b", "0", "x1.s", "heat"]);
    }
    assert!(
        elaborate(".subckt npn13G2_5t a b c d t\nR1 a t 1k\n.ends\nX1 a b c d t npn13G2_5t")
            .is_ok()
    );
}

#[test]
fn process_and_mismatch_follow_named_draws_across_hierarchy() -> Result<()> {
    let src = ".param mc_pr_switch=1 mc_mm_switch=1
.param process={gauss (10,0.1,1)*mc_pr_switch}
.subckt cell a mm_ok=1
.param local='agauss(0,mc_mm_switch,mm_ok)'
N1 a a 0 0 mod process={process} mismatch={local} extra={agauss(0,1,1)}
.model mod mos4
.ends
.subckt pair a
X1 a cell
X2 a cell
.ends
XA a pair
XB a pair";
    let samples = |src: &str, seed, run| -> Result<BTreeMap<String, Env>> {
        let cards = cards(src);
        let deck = Template::new(&cards, seed)?
            .elaborate_run(0, run, &mut BTreeSet::new())?
            .0;
        Ok(deck
            .elements()
            .iter()
            .map(|e| {
                (
                    e.name.clone(),
                    e.args[1..]
                        .as_chunks::<2>()
                        .0
                        .iter()
                        .map(|[k, v]| (k.clone(), v.parse().unwrap()))
                        .collect(),
                )
            })
            .collect())
    };
    let first = samples(src, 19, 7)?;
    let reordered = src
        .replace("XA a pair\nXB a pair", "xb a pair\nxa a pair")
        .replace("X1 a cell\nX2 a cell", "X2 a cell\nX1 a cell")
        .replace(".param local", ".param aaa={gauss(100,1,1)}\n.param local")
        .replace("extra={", "earlier={agauss(0,1,1)} extra={");
    let other = samples(&reordered, 19, 7)?;
    let next = samples(src, 19, 8)?;
    let reseeded = samples(src, 20, 7)?;
    let mut distinct = BTreeSet::new();
    for (name, params) in &first {
        assert_eq!(params["process"], first["xa.x1.n1"]["process"]);
        for (key, val) in params {
            assert_eq!(other[name][key], *val);
            assert_ne!(next[name][key], *val);
            assert_ne!(reseeded[name][key], *val);
        }
        assert!(distinct.insert(params["mismatch"].to_bits()));
        assert_ne!(params["extra"], params["mismatch"]);
    }
    assert_eq!(distinct.len(), 4);
    let off = samples(&src.replace("mc_pr_switch=1", "mc_pr_switch=0"), 19, 7)?;
    for (name, v) in off {
        assert_eq!(v["process"], 0.);
        assert_eq!(v["mismatch"], first[&name]["mismatch"]);
    }
    for switch in ["mm_ok", "mc_mm_switch"] {
        let off = samples(
            &src.replace(&format!("{switch}=1"), &format!("{switch}=0")),
            19,
            7,
        )?;
        for (name, v) in off {
            assert_eq!(v["mismatch"], 0.);
            assert_eq!(v["process"], first[&name]["process"]);
        }
    }
    Ok(())
}

#[test]
fn swept_bin_edge_reselects_models_and_rebinds_their_parameters() -> Result<()> {
    let input = cards(
        ".param edge=1
.step param edge list 2 3 1 2
.model core.1 mos4 lmin=0 lmax=2 wmin=0 wmax={edge} vth0={10+edge} marker={unbound}
.model core.2 mos4 lmin=0 lmax=2 wmin={edge} wmax=4 vth0={20+edge} marker={unbound}
M1 d g 0 0 core l=1 w=2",
    );
    let template = Template::new(&input, 0)?;
    for (point, (bin, marker)) in [(2, 22.), (1, 13.), (2, 21.), (2, 22.)]
        .into_iter()
        .enumerate()
    {
        let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
        let name = &deck.elements()[0].args[0];
        assert_eq!(name, &format!("core%2e{bin}"));
        assert!(deck.models[name].numeric.contains(&("vth0".into(), marker)));
        assert!(deck.models[name]
            .strings
            .iter()
            .any(|(key, _)| key == "marker"));
    }
    Ok(())
}

#[test]
fn scaled_geometry_roundoff_respects_shared_length_and_width_edges() -> Result<()> {
    let deck = elaborate(
        ".option scale=1u
.model family.0 mos4 lmin=0 lmax=220n wmin=0 wmax=1u
.model family.1 mos4 lmin=220n lmax=1u wmin=0 wmax=220n
.model family.2 mos4 lmin=220n lmax=1u wmin=220n wmax=1u
M1 d g 0 0 family l=0.22 w=0.22
M2 d g 0 0 family l=0.22 w=0.219999999
M3 d g 0 0 family l=0.219999999 w=0.22",
    )?;
    let names: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
    assert_eq!(names, ["family%2e2", "family%2e1", "family%2e0"]);
    Ok(())
}

#[test]
fn bins_respect_boundaries_shadowing_forward_and_exact_references() -> Result<()> {
    let src = ".subckt cell a
.model family.2 mos4(lmin=1 lmax=2 wmin=0 wmax=1 marker=12)
Nlocal a 0 family l=1 w=1
Nparent a 0 family l=0 w=0
.ends
X1 a cell
Medge a a 0 0 family l=2 w=1
Mexact a a 0 0 family.0
.model family.0 mos4 lmin=0 lmax=1 wmin=0 wmax=1 marker=0
.model family.1 mos4 lmin=1 lmax=2 wmin=0 wmax=1 marker=1
.model family.3 mos4 lmin=0 lmax=2 wmin=-2 wmax=-1 marker={undefined}";
    let deck = elaborate(src)?;
    assert_eq!(deck.models.len(), 3);
    let names: Vec<_> = deck.elements().iter().map(|e| e.args[0].as_str()).collect();
    assert_eq!(
        names,
        ["x1.family%2e2", "family%2e0", "family%2e1", "family%2e0"]
    );
    for (bad, message) in [
        (src.replace("l=2 w=1", "l=2 w=1.2"), "bin gap"),
        (
            src.replace("family.1 mos4 lmin=1", "family.1 mos4 lmin=0"),
            "bin overlap",
        ),
        (
            src.replace("Medge a a 0 0 family l=2", "Medge a a 0 0 family"),
            "missing l",
        ),
        (
            src.replace("lmin=1 lmax=2 wmin=0", "lmin=3 lmax=2 wmin=0"),
            "invalid bin bounds",
        ),
    ] {
        assert!(elaborate(&bad).err().unwrap().to_string().contains(message));
    }
    Ok(())
}

#[test]
fn bsim3_bin_binds_oxide_and_sidewall_expressions_in_the_instance_scope() -> Result<()> {
    let deck = elaborate(
        ".subckt cell d factor=1
.model nf.0 nmos version=3.2 lmin=0 lmax=1 wmin=0 wmax=1 tox={factor*2e-9+0*agauss(0,1,1)} cjswg={factor*1e-10} level=49
M1 d d 0 0 nf l=1u w=1u
.ends
X1 a cell factor=2
X2 b cell factor=3",
    )?;
    for (name, factor) in [("x1.nf%2e0", 2.), ("x2.nf%2e0", 3.)] {
        let model = &deck.models[name];
        assert!(model.numeric.contains(&("tox".into(), factor * 2e-9)));
        assert!(model.numeric.contains(&("cjswg".into(), factor * 1e-10)));
        assert_eq!(model.strings, [("version".into(), "3.2".into())]);
    }
    Ok(())
}

#[test]
fn bitcell_switches_preserve_all_sixteen_draw_sites_and_seeded_samples() -> Result<()> {
    let array: String = (0..16).map(|i| format!("X{i} d{i} bit\n")).collect();
    let trial = |switch: u8, run: u64| -> Result<_> {
        let input = cards(&format!(
            ".param mc_mm_switch={switch} mc_pr_switch=0 sw_stat_mismatch=0
.subckt bit d
.model n.0 nmos level=49 version=3.2 lmin=0 lmax=1 wmin=0 wmax=1 vth0={{.45+mc_mm_switch*agauss(0,.01,1)}} voff={{gauss(.1,.01,1)}}
M1 d d 0 0 n l=1u w=1u
.ends
{array}"
        ));
        let template = Template::new(&input, 93)?;
        let ledger = DrawLedger::default();
        template.elaborate_sample(
            0,
            template.draw_key(run).frozen(&ledger),
            &mut BTreeSet::new(),
            None,
            None,
        )?;
        let sites = ledger.sites().labels;
        assert_eq!(sites.len(), 32);
        let (deck, _, _, _, _, router, ..) =
            template.elaborate_run(0, run, &mut BTreeSet::new())?;
        assert_eq!(router.wrapper_hits, 0);
        let mut values = Vec::new();
        for mos in deck.elements() {
            let card = &deck.models[&mos.args[0]];
            values.push(["vth0", "voff"].map(|name| {
                card.numeric
                    .iter()
                    .find(|(k, _)| k == name)
                    .unwrap()
                    .1
                    .to_bits()
            }));
        }
        assert_eq!(values.len(), 16);
        Ok((values, sites))
    };
    let (active, sites) = trial(1, 7)?;
    let (off, off_sites) = trial(0, 7)?;
    assert_eq!(sites, off_sites);
    assert_eq!(active, trial(1, 7)?.0);
    let next = trial(1, 8)?.0;
    for i in 0..16 {
        assert_eq!(off[i][0], 0.45f64.to_bits());
        assert_eq!(off[i][1], active[i][1]);
        assert_ne!(active[i][0], next[i][0]);
    }
    for field in [0, 1] {
        assert_eq!(
            active
                .iter()
                .map(|row| row[field])
                .collect::<BTreeSet<_>>()
                .len(),
            16
        );
    }
    Ok(())
}

#[test]
fn statistical_model_fields_replay_in_reference_and_use_distinct_counters() -> Result<()> {
    let src = ".model m.1 nmos level=54 lmin=0 lmax=1 wmin=0 wmax=1 vth0={agauss(0,1,1)-agauss(0,1,1)} k1={agauss(0,1,1)}
M1 d g s b m l=.5 w=.5";
    let input = cards(src);
    let template = Template::new(&input, 15)?;
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let numeric: Env = deck.models["m%2e1"].numeric.iter().cloned().collect();
    assert_ne!(numeric["vth0"], 0.);
    assert_ne!(numeric["vth0"], numeric["k1"]);
    let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let model = reference
        .iter()
        .find(|l| l.text.starts_with(".model"))
        .unwrap();
    let (_, params) = header(split(&model.text).1)?;
    for key in ["vth0", "k1"] {
        assert_eq!(params[key].parse::<f64>()?, numeric[key]);
    }
    // A duplicate is a declaration error even when the first bin's
    // unevaluated payload would otherwise be discarded.
    let duplicate = format!(".model m.1 nmos level=54 lmin=0 payload={{unavailable}}\n{src}");
    let err = elaborate(&duplicate).unwrap_err().to_string();
    assert!(err.contains("duplicate .model m.1"), "{err}");
    Ok(())
}

fn sky130_library_cards(root: &Path) -> Result<Cards> {
    let mut deck = cards(".options scale=1u\nXn d g 0 0 sky130_fd_pr__nfet_01v8 l=0.15 w=1\nXp d g v v sky130_fd_pr__pfet_01v8 l=0.15 w=1");
    let mut cache = IncludeCache::default();
    let mut include = |path: String| -> Result<()> {
        let card = SpiceLine {
            text: format!(".include {path}"),
            source: Some(zams_solve::SourceLine {
                file: root.join("test.sp").into(),
                line: 1,
            }),
        };
        deck.lines.extend_from_slice(&cache.load(&card)?.lines);
        Ok(())
    };
    include("models/parameters/lod.spice".into())?;
    for cell in ["nfet_01v8", "pfet_01v8"] {
        for section in ["mismatch.corner", "tt.pm3"] {
            include(format!(
                "cells/{cell}/sky130_fd_pr__{cell}__{section}.spice"
            ))?;
        }
    }
    Ok(deck)
}

fn check_elaborated_size(mut deck: Cards) -> Result<()> {
    let size = |deck: &Cards| -> Result<(usize, usize)> {
        let template = Template::new(deck, 0)?;
        let models = template.elaborate(0, &mut BTreeSet::new())?.0.models.len();
        let lines = template.reference_lines(0, deck, &mut BTreeSet::new())?;
        let bytes = lines
            .iter()
            .filter(|l| !l.text.starts_with("mforce"))
            .map(|l| l.text.len() + 1)
            .sum();
        Ok((models, bytes))
    };
    let (chosen, lazy) = size(&deck)?;
    // Force exactly the old eager set of bodies in the same two scopes. Drop
    // the artificial references from both byte counts.
    deck.lines = deck
        .lines
        .into_iter()
        .flat_map(|line| {
            let (cmd, args) = split(&line.text);
            let extra = cmd.eq_ignore_ascii_case(".model").then(|| {
                let name = split(args).0;
                SpiceLine {
                    text: format!("mforce{} d g s b {name}", name.rsplit('.').next().unwrap()),
                    source: None,
                }
            });
            std::iter::once(line).chain(extra)
        })
        .collect();
    let (all, eager) = size(&deck)?;
    assert_eq!((chosen, all), (2, 288));
    assert!(eager >= 50 * lazy, "{eager} vs {lazy} bytes");
    eprintln!("Sky130 TT elaboration: {all} bins / {eager} bytes to {chosen} bins / {lazy} bytes");
    Ok(())
}

#[test]
fn sky130_288_bin_elaborated_size() -> Result<()> {
    // Sky130 01v8 TT geometry grid in nm, with the widths and lengths
    // traversed largest first as in the foundry's numbered model cards.
    let lengths = [150, 180, 250, 500, 1000, 2000, 4000, 8000, 20000, 100000];
    let nfet = [
        360, 390, 420, 520, 540, 550, 580, 600, 610, 640, 650, 740, 840, 1000, 1260, 1680, 2000,
        3000, 5000, 7000, 100000,
    ];
    let pfet = [
        420, 550, 640, 840, 1000, 1260, 1650, 1680, 2000, 3000, 5000, 7000, 100000,
    ];
    let mut src = String::new();
    for (name, kind, widths) in [("nfet", "nmos", &nfet[..]), ("pfet", "pmos", &pfet[..])] {
        let model = format!("sky130_fd_pr__{name}_01v8__model");
        writeln!(
            src,
            ".subckt {name} d g s b\nM1 d g s b {model} l=150n w=1u"
        )?;
        for (row, w) in widths.windows(2).rev().enumerate() {
            for (col, l) in lengths.windows(2).rev().enumerate() {
                let bin = row * (lengths.len() - 1) + col;
                writeln!(
                    src,
                    ".model {model}.{bin} {kind} level=54 binunit=2 lmin={}n lmax={}n wmin={}n wmax={}n",
                    l[0], l[1], w[0], w[1]
                )?;
            }
        }
        writeln!(src, ".ends\nX{name} d g s b {name}")?;
    }
    check_elaborated_size(cards(&src))?;
    if let Some(root) = crate::env_compat::SKY130_MODELS.get() {
        check_elaborated_size(sky130_library_cards(Path::new(&root))?)?;
    }
    Ok(())
}

#[test]
fn option_flags_use_the_last_setting_across_mixed_case_cards() -> Result<()> {
    for (last, expected) in [
        ("TrAnNoIsE_FlIcKeR", true),
        ("TRAnnoise_Flicker=OfF", false),
        ("trannoise_flicker=TrUe", true),
        ("trannoise_flicker=FaLsE", false),
    ] {
        let input = cards(&format!(
            ".OpTiOn TrAnNoIsE_FmAx=1Meg trannoise_flicker=off
.oPtIoNs TRAnnoise_flicker, {last} MeThOd=GeAr
R1 out 0 1k"
        ));
        let flags = BTreeMap::new();
        let deck =
            crate::deck::DeckPlan::new(&input, &flags, None)?.point(0, &Default::default())?;
        assert_eq!(deck.flicker_enabled(&flags)?, expected);
        assert_eq!(deck.options["method"], "GeAr");
        assert_eq!(deck.options.len(), 3);
    }
    Ok(())
}

#[test]
fn savecurrents_uses_the_last_active_boolean_in_both_readers() -> Result<()> {
    for (setting, enabled) in [
        ("", true),
        ("=TrUe", true),
        ("=FaLsE", false),
        (" = On", true),
        ("=off", false),
        ("=YeS", true),
        ("=no", false),
        ("=1", true),
        ("=0", false),
    ] {
        let src = format!(
            ".option savecurrents={}\n.OpTiOnS MeThOd=GeAr, SaVeCuRrEnTs{setting}\nR1 a 0 1k",
            !enabled
        );
        for deck in [elaborate(&src)?, parse_spice_cards(&cards(&src))?] {
            assert_eq!(deck.options["savecurrents"], enabled.to_string());
            assert_eq!(deck.options["method"], "GeAr");
        }
    }
    let deck = elaborate(".option savecurrents\n.if 0\n.option savecurrents=bad\n.endif")?;
    assert_eq!(deck.options["savecurrents"], "true");
    Ok(())
}

#[test]
fn savecurrents_only_registers_named_branches_in_public_name_order() -> Result<()> {
    let input = cards(
        ".option savecurrents switch=branch
VZ in 0 1
R1 out 0 1k
I1 in 0 1m
Eamp drive 0 in 0 2
S1 drive out in 0 contact
.model contact sw(ron=1 roff=1meg vt=0.5)
.subckt stage p
Vsense p mid 0
Rload mid 0 1k
.ends
X1 out stage",
    );
    let flags = BTreeMap::new();
    let deck = crate::deck::DeckPlan::new(&input, &flags, None)?.point(0, &Default::default())?;
    let circuit = deck.circuit()?;
    let probes = deck.saved_currents(&circuit);
    assert_eq!(
        probes
            .iter()
            .map(|(p, _)| p.to_string())
            .collect::<Vec<_>>(),
        ["i(eamp)", "i(s1)", "i(vz)", "i(x1.vsense)"]
    );
    for (probe, node) in probes {
        assert_eq!(deck.resolve(&probe, &circuit)?, node);
    }
    Ok(())
}

#[test]
fn maxord_selects_the_transient_method_in_both_spice_readers() -> Result<()> {
    use zams_solve::Method::{BackwardEuler, Gear2, SpiceTrap, TrBdf2};

    for (options, expected) in [
        ("", SpiceTrap),
        (".options maxord=1", BackwardEuler),
        (".options maxord=2", SpiceTrap),
        (".OPTION MeThOd=TrAp, MaXoRd = 1", BackwardEuler),
        (".options method=gear maxord=1", BackwardEuler),
        (".options maxord=1 method=BDF", BackwardEuler),
        (".options method=trap maxord=2", SpiceTrap),
        (".OPTIONS MAXORD=2 METHOD=GEAR", Gear2),
        (".options method=BdF maxord=2", Gear2),
        (".options method=gear", Gear2),
        (".options method=trbdf2", TrBdf2),
        (".option maxord=3 method=bdf\n.options MAXORD=2", Gear2),
    ] {
        let src = format!("R1 n 0 1k\n{options}\n.tran 1u 5u");
        for deck in [elaborate(&src)?, parse_spice_cards(&cards(&src))?] {
            assert_eq!(deck.transient_config()?.method, expected, "{options}");
        }
    }
    Ok(())
}

#[test]
fn maxord_diagnostics_report_the_final_value_in_option_order() {
    let err = elaborate(".option klu maxord=1\n.options MaXoRd=1.5 warn")
        .unwrap_err()
        .to_string();
    assert_eq!(
        err,
        "invalid SPICE options\ninvalid .options maxord=1.5: expected an integer (1 or 2)"
    );
}

#[test]
fn measurement_micro_suffixes_keep_the_same_unit_checks_as_ascii() -> Result<()> {
    let value = |s: &str| measurement_value(s, &Env::new(), None, crate::expr::measurement_scalar);
    for scale in ["u", "µ", "μ"] {
        assert_eq!(value(&format!("1{scale}s"))?, 1e-6);
        assert_eq!(value(&format!("2*4.7{scale}F"))?, 2. * 4.7e-6);
        for unit in ["m", "junk"] {
            assert!(value(&format!("1{scale}{unit}")).is_err());
        }
    }
    Ok(())
}

#[test]
fn op_compatibility_and_elaboration_agree_on_advisory_options() -> Result<()> {
    let input = cards(".OPTIONS ITL2=50 itl3=4 itl5=5000 itl6=10 pivrel=1e-3 srcsteps=10 nomod noinit noopiter maxwarns=5 reltol=1m");
    let line = &input.lines[0];
    check_option_names(line)?;
    for prefix in ["", ".if 0\n.options rseries=10\n.endif\n"] {
        let deck = elaborate(&format!("{prefix}{}\nR1 a 0 1k", line.text))?;
        assert_eq!(deck.options.len(), 1);
        assert_eq!(crate::expr::scalar(&deck.options["reltol"])?, 0.001);
    }
    let bad = cards(".options ITL2=50 rseries=10");
    let error = check_option_names(&bad.lines[0]).unwrap_err().to_string();
    assert!(
        error.contains("rseries") && !error.contains("itl2"),
        "{error}"
    );
    Ok(())
}

#[test]
fn option_warnings_list_each_active_unknown_name_once_in_name_order() {
    let options = ".OpTiOn Klu wARn=1 reLToL=1m
.OPTIONS WARN, kLU=2, ReLtOl=2m";
    for src in [
        options.to_owned(),
        format!(".if 0\n.option Hidden\n.endif\n{options}"),
    ] {
        let deck = elaborate(&src).unwrap();
        assert_eq!(deck.options.len(), 1);
        assert_eq!(crate::expr::scalar(&deck.options["reltol"]).unwrap(), 0.002);
    }
}

#[test]
fn option_warnings_keep_specific_diagnostics_for_unsupported_settings() {
    let err = elaborate(".OPTION KLU RsErIeS=2 TrAnNoIsE_FmX=3\n.options RSERIES=1")
        .unwrap_err()
        .to_string();
    assert!(!err.contains("unknown .options name klu"));
    assert!(elaborate(".option Bogus")
        .unwrap_err()
        .to_string()
        .contains("unknown .options name bogus"));
    assert_eq!(err.matches("unknown .options name rseries").count(), 1);
    assert!(err.contains("resistor in series"));
    assert!(err.contains("unsupported transient noise option trannoise_fmx"));
}

#[test]
fn option_flags_survive_extraction_of_repeated_temperature_assignments() -> Result<()> {
    let deck = elaborate(
        ".OpTiOnS TeMp=10,TrAnNoIsE_FlIcKeR,TEMP = max (20, 30),tNoM=25
.OpTiOn TNom=35 TrAnNoIsE_FmAx=1Meg
R1 out 0 {temper}",
    )?;
    assert_eq!(deck.options["temp"].parse::<f64>()?, 30.);
    assert_eq!(deck.options["tnom"].parse::<f64>()?, 35.);
    assert_eq!(deck.options["trannoise_flicker"], "true");
    Ok(())
}

#[test]
fn temperature_directives_report_invalid_values_at_the_card() {
    for (directive, reason) in [
        (".temp -273.15", "-273.15"),
        (".temp -300", "absolute zero"),
        (".temp 25 -273.15 80", "absolute zero"),
        (".temp NaN", "finite"),
        (".temp 20 +inf", "finite"),
        (".temp {1/0}", "finite"),
        (".temp 25 {sqrt(-1)}", "finite"),
        (".temp", "at least one"),
        (".TEMP , ,", "at least one"),
        (".step temp list 25 -300", "absolute zero"),
        (".step param temp list -273.15", "absolute zero"),
        (".step lin temp 25 -273.15 -10", "absolute zero"),
        (".step temp list -Inf", "finite"),
        (".step temp list 0 1e999", "finite"),
        (".step temp list 0 {1/0}", "finite"),
        (".step temp list", "at least one"),
        (".STEP PARAM TEMP LIST ,", "at least one"),
    ] {
        let mut input = cards(&format!("R1 a 0 1k\n{directive}"));
        input.lines[1].source = Some(SourceLine {
            file: Path::new("corners.inc").into(),
            line: 7,
        });
        let err = Template::new(&input, 0)
            .and_then(|t| t.elaborate(0, &mut BTreeSet::new()))
            .err()
            .expect(directive)
            .to_string();
        let cmd = directive
            .split_whitespace()
            .next()
            .unwrap()
            .to_ascii_lowercase();
        assert!(
            err.starts_with(&format!("corners.inc:7: {cmd}")),
            "{directive}: {err}"
        );
        assert!(err.contains(reason), "{directive}: {err}");
    }
}

#[test]
fn only_selected_temperature_cards_are_validated() -> Result<()> {
    for active in [0, 1] {
        let mut input = cards(&format!(".if {active}\n.temp\n.else\n.temp 25\n.endif"));
        input.lines[1].source = Some(SourceLine {
            file: Path::new("guard.sp").into(),
            line: 2,
        });
        let template = Template::new(&input, 0)?;
        let point = template.elaborate(0, &mut BTreeSet::new());
        if active == 0 {
            assert_eq!(point?.0.options["temp"].parse::<f64>()?, 25.);
        } else {
            let err = point.err().expect("empty .temp").to_string();
            assert!(err.starts_with("guard.sp:2: .temp"), "{err}");
        }
    }
    Ok(())
}

#[test]
fn temperature_expressions_are_checked_at_each_point_before_devices() -> Result<()> {
    for directive in [".temp {cold}", ".step temp list {cold}"] {
        let mut input = cards(&format!(
            ".step param cold list 25 -273.15\nR1 a 0 1k tc1=.01\n{directive}"
        ));
        input.lines[2].source = Some(SourceLine {
            file: Path::new("corners.sp").into(),
            line: 9,
        });
        let template = Template::new(&input, 0)?;
        template.elaborate(0, &mut BTreeSet::new())?;
        let err = template
            .elaborate(1, &mut BTreeSet::new())
            .err()
            .expect(directive)
            .to_string();
        assert!(err.starts_with("corners.sp:9:"), "{directive}: {err}");
        assert!(err.contains("absolute zero"), "{directive}: {err}");
    }
    Ok(())
}

#[test]
fn issue_1409_explicit_temp_parameter_step_preserves_ambient() -> Result<()> {
    for (step, override_temp, parameter, ambient) in [
        ("param temp", None, [3., 4.], [27., 27.]),
        ("param TEMP", Some("55"), [3., 4.], [55., 55.]),
        ("temp", None, [3., 3.], [3., 4.]),
    ] {
        let mut input = cards(&format!(
            ".param temp=3\nV1 a 0 {{temp}}\nV2 b 0 {{temper}}\n.step {step} list 3 4\n.op"
        ));
        if let Some(value) = override_temp {
            crate::deck::apply_overrides(
                &mut input,
                &BTreeMap::from([("--temp".into(), value.into())]),
            )?;
        }
        let template = Template::new(&input, 0)?;
        assert_eq!(template.point_count(), 2);
        for i in 0..2 {
            let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
            assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, parameter[i]);
            assert_eq!(deck.elements()[1].args[0].parse::<f64>()?, ambient[i]);
        }
    }
    Ok(())
}

#[test]
fn temperature_sweeps_preserve_cold_corners_and_repeated_values() -> Result<()> {
    for directive in [".temp", ".step temp list"] {
        let input = cards(&format!("{directive} -273.149999 -40 0 85 -40\nR1 a 0 1k"));
        let template = Template::new(&input, 0)?;
        let expected = [-273.149999, -40., 0., 85., -40.];
        assert_eq!(template.point_count(), expected.len());
        for (i, temp) in expected.into_iter().enumerate() {
            let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
            assert_eq!(deck.options["temp"].parse::<f64>()?, temp);
        }
    }
    let input = cards(".step temp 100 -200 -300\nR1 a 0 1k");
    let template = Template::new(&input, 0)?;
    assert_eq!(template.point_count(), 2);
    assert_eq!(
        template.elaborate(1, &mut BTreeSet::new())?.0.options["temp"].parse::<f64>()?,
        -200.
    );
    Ok(())
}

#[test]
fn selected_temperature_drives_parameters_passives_and_solver_options() -> Result<()> {
    let input = cards(
        ".step param hot list 0 1
.param reading={temper+1}
R1 a 0 R=100 tc1=.01
C1 b 0 2 tc2=.01
.temp hot > 0 ? 30 : 25
.option tnom=20
.if hot
.options temp=hot ? max (35,40) : 25 tnom=30
.else
.temp 25
.endif
.if temper == 30
.param guard=1
.else
.param guard=0
.endif",
    );
    let template = Template::new(&input, 1)?;
    for (point, (temp, tnom, guard)) in [(25., 20., 0.), (30., 30., 1.)].into_iter().enumerate() {
        let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
        assert_eq!(deck.options["temp"].parse::<f64>()?, temp);
        assert_eq!(deck.options["tnom"].parse::<f64>()?, tnom);
        assert_eq!(deck.parameters["temper"], temp);
        assert_eq!(deck.parameters["reading"], temp + 1.);
        assert_eq!(deck.parameters["guard"], guard);
        let delta = temp - tnom;
        assert_eq!(
            deck.elements()[0].args[0].parse::<f64>()?,
            100. * (1. + delta * 0.01)
        );
        assert_eq!(
            deck.elements()[1].args[0].parse::<f64>()?,
            2. * (1. + delta * (delta * 0.01))
        );
    }
    Ok(())
}

#[test]
fn resistor_dtemp_selects_the_specialized_body() -> Result<()> {
    let input = cards("Rx z 0 1k dtemp=0");
    assert!(matches!(
        Template::new(&input, 0)?.body,
        Body::Specialized { .. }
    ));
    Ok(())
}

#[test]
fn ngspice_reference_rejects_subcircuit_temperature_directives() -> Result<()> {
    for card in [".temp 65", ".option temp=65"] {
        let input = cards(&format!(
            ".options temp=125\n.subckt cell b\n{card}\nR1 b 0 1k tc1=.01\n.ends\nX1 b cell"
        ));
        let template = Template::new(&input, 0)?;
        let error = template
            .reference_lines(0, &input, &mut BTreeSet::new())
            .unwrap_err();
        assert!(
            error
                .to_string()
                .contains("ngspice applies subcircuit temperature"),
            "{error}"
        );
    }
    Ok(())
}

#[test]
fn default_temperature_binding_reads_27_celsius() {
    let mut defs = Defs::new();
    assert!(SpiceTemperature::default().bind(&mut defs, ".temp", "{temper}".into(), true));
    assert_eq!(sweep_value("temper", &defs).unwrap(), 27.);
}

#[test]
fn direct_temper_reads_the_selected_declaration_before_another_guard() -> Result<()> {
    let deck = elaborate(
        ".param temper=42
.if 1
.param temper={base+2} base=75
.endif
.options temp=55
.if 1
.temp {temper}
.endif
.if temper == 77
.param reading={temper}
.endif
R1 a 0 {reading}",
    )?;
    assert_eq!(deck.options["temp"].parse::<f64>()?, 77.);
    assert_eq!(deck.parameters["reading"], 77.);
    Ok(())
}

#[test]
fn selected_temper_declaration_respects_the_active_temperature_card() -> Result<()> {
    for (card, later, expected) in [
        (".temp 125", "", 125.),
        (".options temp=55", "", 55.),
        (".options temp={temper}", "", 77.),
        (".options temp=55", "\n.options temp={temper}", 77.),
    ] {
        let deck = elaborate(&format!(
            "{card}
.if 1
.param temper=77
.endif{later}
.if temper == {expected}
.param reading={{temper}}
.endif
R1 a 0 {{reading}}"
        ))?;
        assert_eq!(deck.options["temp"].parse::<f64>()?, expected);
        assert_eq!(deck.parameters["reading"], expected);
    }
    Ok(())
}

#[test]
fn temperature_sweep_overrides_selected_temperature_directives() -> Result<()> {
    let input = cards(
        ".step temp list 20 50\n.if 1\n.option temp=90 tnom=20\n.endif\nR1 a 0 {temper} tc1=.1",
    );
    let template = Template::new(&input, 1)?;
    for (i, temp) in [20., 50.].into_iter().enumerate() {
        let deck = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!(deck.options["temp"].parse::<f64>()?, temp);
        assert_eq!(deck.parameters["temper"], temp);
        assert_eq!(
            deck.elements()[0].args[0].parse::<f64>()?,
            temp * (1. + (temp - 20.) * 0.1)
        );
    }
    Ok(())
}

#[test]
fn nominal_temperature_is_scoped_to_each_instance() -> Result<()> {
    let deck = elaborate(
        ".options temp=50 tnom=30
.subckt local a n=40
R1 a 0 10 tc1=.1
.if n
.option tnom={n}
.endif
.ends
X1 a local
X2 b local n=45
X3 c local n=0
C1 c 0 10 tc1=.1",
    )?;
    let values: Vec<_> = deck
        .elements()
        .iter()
        .map(|e| e.args[0].parse::<f64>().unwrap())
        .collect();
    assert_eq!(values, [20., 15., 30., 30.]);
    assert_eq!(deck.options["tnom"].parse::<f64>()?, 30.);
    Ok(())
}

#[test]
fn passives_reject_zero_and_negative_temperature_factors() {
    for (card, tc) in [("R1", "tc1=-.1"), ("C1", "tc2=-.02")] {
        let src = format!(".temp 37\n{card} a 0 1 {tc}");
        let err = elaborate(&src).err().unwrap().to_string();
        assert!(err.contains("TC1/TC2") && err.contains("positive"), "{err}");
    }
}

#[test]
fn direct_bin_selection_does_not_require_a_loaded_descriptor() -> Result<()> {
    let input = cards(
        ".model n.1 mos4 wmin=0 wmax=1 lmin=0 lmax=2
.model n.2 mos4 wmin=1 wmax=2 lmin=0 lmax=2
M1 d g 0 0 n w=1 l=1",
    );
    let (mut deck, _, _, _, _, router, ..) =
        Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
    router.bind(&mut deck, &[])?;
    assert_eq!(deck.elements()[0].args[0], "n%2e2");
    assert!(deck.models["n%2e2"].numeric.is_empty());
    Ok(())
}

#[test]
fn osdi_alias_overrides_keep_source_order_through_routing_scaling_and_binning() -> Result<()> {
    let src = ".option scale=1
.model family.1 nmos level=54 lmin=0 lmax=10 wmin=0 wmax=10 width=3 w=2
M1 a a 0 0 family width=3 w=2 l=1
N2 a a 0 0 family width 3 w 2 l 1";
    let deck = elaborate(src)?;
    for device in deck.elements() {
        assert_eq!(device.args[0], "family%2e1");
        let overrides: Vec<_> = device.args[1..]
            .as_chunks::<2>()
            .0
            .iter()
            .map(|[key, val]| (key.as_str(), val.parse::<f64>().unwrap()))
            .collect();
        let width = if device.kind == 'm' { "w" } else { "width" };
        assert_eq!(overrides, [(width, 3.), ("w", 2.), ("l", 1.)]);
    }
    let model: Vec<_> = deck.models["family%2e1"]
        .numeric
        .iter()
        .filter(|(k, _)| k == "w" || k == "width")
        .cloned()
        .collect();
    assert_eq!(model, [("width".into(), 3.), ("w".into(), 2.)]);
    Ok(())
}

#[test]
fn bare_dialect_expressions_route_to_the_constant_evaluator() -> Result<()> {
    for (rhs, expected) in [
        ("0?3:7", 7.),
        ("2==2", 1.),
        ("2!=1", 1.),
        ("1<=1", 1.),
        ("2>=2", 1.),
        ("1<2", 1.),
        ("2>1", 1.),
        ("MAX(1,5)", 5.),
        ("min(1,5)", 1.),
        ("floor(2.5)", 2.),
        ("sqrt(9)", 3.),
        ("if(0,3,4)", 4.),
        ("ceil(1.2)", 2.),
        ("abs(-1)", 1.),
        ("exp(0)", 1.),
        ("ln(1)", 0.),
        ("log(1)", 0.),
        ("cos(0)", 1.),
        ("tanh(0)", 0.),
    ] {
        assert!(dialect_expression(rhs), "{rhs}");
        let deck = elaborate(&format!("R1 a 0 {rhs}\nV1 b 0 {rhs}"))?;
        for device in deck.elements() {
            assert_eq!(device.args[0].parse::<f64>()?, expected, "{rhs}");
        }
    }
    Ok(())
}

#[test]
fn call_arguments_resolve_forward_references_after_caller_bindings() -> Result<()> {
    let src = ".param base=4
.subckt cell a
R1 a 0 {derived}
.ends
X1 a cell derived={gain*base} base=10 gain={later+1} later=2
E1 b 0 a 0 1";
    let deck = elaborate(src)?;
    assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, 12.);
    let cycle = src.replace("later=2", "later={gain}");
    let error = elaborate(&cycle).err().unwrap();
    assert!(error.to_string().contains("circular"), "{error}");
    Ok(())
}

#[test]
fn waveform_bias_is_validated_only_in_the_active_instance_scope() -> Result<()> {
    for wave in ["PULSE(0 1 0 .1 .1 .2 1)", "SIN(0 -1)", "PWL(0 0 1 1)"] {
        let src = format!(
            ".subckt child p divisor=0
Vbias p 0 DC {{1/divisor}} {wave}
.ends
.tran .01 1"
        );
        elaborate(&src)?;
        elaborate(&format!("{src}\nXgood a child divisor=2"))?;
        let error = elaborate(&format!("{src}\nXbad b child"))
            .unwrap_err()
            .to_string();
        assert!(
            error.contains("division by zero") || error.contains("non-finite"),
            "{wave}: {error}"
        );
    }
    Ok(())
}

#[test]
fn ac_before_signed_waveforms_keeps_the_default_phase() -> Result<()> {
    for wave in ["SIN(0 -1)", "EXP(0 -1m)", "sin (0 -1)"] {
        let expected = elaborate(&format!("V1 x 0 {wave} AC 2\n.tran .1 1"))?;
        for rhs in [
            format!("AC 2 {wave}"),
            format!("DC 3 AC 2 {wave}"),
            format!("AC 2 {wave} DC 3"),
            format!("AC {{1+1}} {wave}"),
        ] {
            let deck = elaborate(&format!("V1 x 0 {rhs}\n.tran .1 1"))?;
            assert_eq!(
                deck.elements()[0].args,
                expected.elements()[0].args,
                "{rhs}"
            );
            assert_eq!(deck.ac_polar(0), Some((2., 0.)), "{rhs}");
        }
    }
    let scalar = elaborate("V1 x 0 AC 2 sin(0 - 1)\nV2 y 0 2 + sin(0 -1)")?;
    assert_eq!(
        scalar.elements()[1].args[0].parse::<f64>()?,
        2. + detmath::sin(-1.)
    );
    assert_eq!(scalar.ac_polar(0), Some((2., detmath::sin(-1.))));
    Ok(())
}

#[test]
fn reference_preserves_signed_source_fields_and_evaluates_scalar_calls() -> Result<()> {
    let input = cards(
        "V1 a 0 SIN(0 -1)
I1 0 b EXP(0 -1m) AC 1
V2 c 0 sin(0 - 1)
I2 0 d {exp(0 -1m)}
V3 e 0 DC sin(0 -1) AC 1
.tran .125 1",
    );
    let template = Template::new(&input, 0)?;
    let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    for line in &input.lines[..2] {
        assert!(
            reference.iter().any(|l| l.text == line.text),
            "{}",
            line.text
        );
    }
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let elements = deck.elements();
    assert_eq!(elements[0].args[0], "sin");
    assert_eq!(elements[1].args[0], "exp");
    assert_eq!(elements[2].args[0].parse::<f64>()?, detmath::sin(-1.));
    assert_eq!(elements[3].args[0].parse::<f64>()?, detmath::exp(-0.001));
    assert_eq!(elements[4].args[0].parse::<f64>()?, detmath::sin(-1.));
    Ok(())
}

#[test]
fn invalid_waveform_timing_identifies_the_card_and_parameter() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("timing.sp");
    for (wave, reason) in [
        ("PULSE(0 1 0 {-dt} 1 2 4)", "rise time"),
        ("PULSE(0 1 0 1 -1 2 4)", "fall time"),
        ("PULSE(0 1 0 1 1 2 0)", "period (PER) must be positive"),
        ("PULSE(0 1 0 1 1 2 -4)", "period (PER) must be positive"),
        ("PULSE(0 1 0 1 1 -1 4)", "pulse width (PW)"),
        ("EXP(0 1 1 -1)", "rise time constant"),
        ("EXP(0 1 1 1 2 {-dt})", "fall time constant"),
        ("EXP(0 1 2 1 1)", "delay"),
        ("SIN(0 1 -1)", "frequency"),
        ("SIN(0 1 1 -1)", "delay"),
        ("SFFM(0 1 2 1 1 -1)", "delay"),
    ] {
        std::fs::write(
            &path,
            format!("timing\n.param dt=1\nIbad 0 x {wave} AC 1\n.tran 1 10\n.end"),
        )?;
        let cards = Cards::load(&path)?;
        let point = Template::new(&cards, 0)?
            .elaborate(0, &mut BTreeSet::new())
            .map(|p| p.0);
        for result in [point, parse_spice_file(&path)] {
            let error = result.unwrap_err().to_string();
            for part in [
                "timing.sp:3:",
                "ibad",
                wave.split_once('(').unwrap().0,
                reason,
            ] {
                assert!(error.contains(part), "{wave}: {error}");
            }
        }
    }
    Ok(())
}

#[test]
fn nonfinite_waveform_expressions_keep_their_source_location() -> Result<()> {
    for wave in [
        "PULSE(0 1 0 1 1 2 {1e308*10})",
        "PULSE(0 1 0 NaN 1 2 4)",
        "SIN(0 {1/0} 1)",
        "SIN(0 1 Inf)",
        "EXP(0 1 1 {sqrt(-1)})",
        "SFFM(0 1 1 1 1 0 0 {exp(1000)})",
        "SFFM(0 1 1 1 1 0 0 -Inf)",
    ] {
        let mut input = cards(&format!("Vbad x 0 {wave}\n.tran .1 10"));
        input.lines[0].source = Some(SourceLine {
            file: Path::new("drive.inc").into(),
            line: 7,
        });
        let error = Template::new(&input, 0)?
            .elaborate(0, &mut BTreeSet::new())
            .err()
            .unwrap()
            .to_string()
            .to_ascii_lowercase();
        for part in ["drive.inc:7:", "vbad", "non-finite"] {
            assert!(error.contains(part), "{wave}: {error}");
        }
    }
    // The expression itself is finite, but scaling the current overflows.
    let err = elaborate("Ibad 0 x SIN(0 1e308 1) m=2")
        .unwrap_err()
        .to_string();
    assert!(
        (err.contains("parameter 2") || err.contains("scaled source"))
            && err.contains("non-finite"),
        "{err}"
    );
    Ok(())
}

#[test]
fn waveform_defaults_match_explicit_fields_at_and_between_edges() -> Result<()> {
    let deck = elaborate(
        "Vp p 0 PULSE(-1V 3V .25 0 0 .25 .5) AC 2
Vpe pe 0 PULSE(-1 3 .25 .125 .125 .25 .5)
Vs s 0 SIN(1 -2)
Vse se 0 SIN(1 -2 .5 0 0 0)
Ve e 0 EXP(1 -2)
Vee ee 0 EXP(1 -2 .125 .125 .25 .125)
Vf f 0 SFFM(1 -2)
Vfe fe 0 SFFM(1 -2 2.5 90 250 0 0 0)
.tran .125 2",
    )?;
    assert_eq!(deck.ac_polar(0), Some((2., 0.)));
    let circuit = unsafe { deck.build_circuit()? };
    let node = |name| circuit.node(name).unwrap().0;
    for t in [
        0., 0.125, 0.1875, 0.25, 0.3125, 0.375, 0.5, 0.625, 0.6875, 0.75, 1.3125,
    ] {
        let x = circuit.dc(t, &Default::default())?;
        for (short, full) in [("p", "pe"), ("s", "se"), ("e", "ee"), ("f", "fe")] {
            assert_eq!(x[node(short)], x[node(full)], "{short} at {t}");
        }
    }
    Ok(())
}

#[test]
fn analytic_sources_keep_phases_delays_and_scaled_levels() -> Result<()> {
    let deck = elaborate(
        ".param delay=.125
Vs s 0 SIN(2 3 1 {delay} 2 45)
Ve e 0 EXP(1 3 .125 .125 .25 .5)
If 0 f SFFM(1 1.5 4 .5 1 {delay} 45 30) m=2
Rf f 0 1
.tran .01 1",
    )?;
    let circuit = unsafe { deck.build_circuit()? };
    let node = |name| circuit.node(name).unwrap().0;
    assert_eq!(circuit.dc(0., &Default::default())?[node("f")], 0.);
    let x = circuit.dc(0.25, &Default::default())?;
    assert_eq!(x[node("s")], 2. + 3. * detmath::exp(-0.25));
    assert_eq!(x[node("e")], 1. - 2. * detmath::expm1(-1.));
    let phase = std::f64::consts::PI + 30_f64.to_radians() + 0.5;
    assert_eq!(x[node("f")], 2. + 3. * detmath::sin(phase));
    Ok(())
}

#[test]
fn pulse_checks_use_each_selected_sweep_point_and_allow_roundoff() -> Result<()> {
    let input = cards(
        ".step param pw list .1 .4 -.1
.if 0
Vbad x 0 PULSE(0 1 0 -1 0 1 0)
.endif
V1 x 0 PULSE(0 1 0 .1 .1 {pw} .3)
.tran .01 1",
    );
    let template = Template::new(&input, 0)?;
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let circuit = unsafe { deck.build_circuit()? };
    let x = circuit.node("x").unwrap().0;
    for (t, expected) in [(0., 0.), (0.05, 0.5), (0.1, 1.), (0.2, 1.), (0.3, 0.)] {
        assert_eq!(circuit.dc(t, &Default::default())?[x], expected);
    }
    let clipped = template.elaborate(1, &mut BTreeSet::new())?.0;
    assert_eq!(clipped.elements()[0].args[6].parse::<f64>()?, 0.4);
    let err = template.elaborate(2, &mut BTreeSet::new()).err().unwrap();
    assert!(err.to_string().contains("pulse width"), "{err}");
    Ok(())
}

#[test]
fn failed_scalar_parse_preserves_group_and_subsequent_random_draws() -> Result<()> {
    // The waveform takes the grouped-expression fallback even though ordinary
    // scalar DC + AC cards now parse directly.
    let input = cards("V1 a 0 PWL(0 {agauss(2,1,1)} 1 {agauss(2,1,1)}) AC 1\nV2 b 0 agauss(2,1,1)");
    let deck = Template::new(&input, 19)?
        .elaborate_run(0, 7, &mut BTreeSet::new())?
        .0;
    let [wave, next] = deck.elements() else {
        panic!("expected a waveform and a scalar source")
    };
    let seed = DrawKey::new(19, 7);
    assert_eq!(wave.args[0], "pwl");
    for (arg, expected_key) in [
        (&wave.args[2], seed.named("v1").field(&0u64.to_le_bytes())),
        (&wave.args[4], seed.named("v1").field(&1u64.to_le_bytes())),
        (&next.args[0], seed.named("v2")),
    ] {
        assert_eq!(
            arg.parse::<f64>()?,
            value("agauss(2,1,1)", &Env::new(), expected_key)?
        );
    }
    Ok(())
}

#[test]
fn scalar_dc_draw_is_independent_of_the_ac_clause() -> Result<()> {
    let seed = DrawKey::new(19, 7);
    for ac in ["", " AC 0", " AC 1"] {
        let input = cards(&format!(
            "V1 a 0 {{agauss(2,1,1)}}{ac}\nV2 b 0 agauss(2,1,1)"
        ));
        let deck = Template::new(&input, 19)?
            .elaborate_run(0, 7, &mut BTreeSet::new())?
            .0;
        let [first, next] = deck.elements() else {
            panic!("expected two scalar sources")
        };
        for (device, key) in [(first, seed.named("v1")), (next, seed.named("v2"))] {
            assert_eq!(
                device.args[0].parse::<f64>()?,
                value("agauss(2,1,1)", &Env::new(), key)?
            );
        }
    }
    Ok(())
}

#[test]
fn instantiated_temperature_card_sets_one_solver_temperature() -> Result<()> {
    let deck = elaborate(
        "Rbefore a 0 {temper} tc1=.1
.param offset={sqrt(temper-50)}
X1 a local hot=60
.subckt local a hot=0
.if hot
.temp {hot}
.endif
C1 a 0 {temper}
.ends
.subckt unused a
.temp 90
.ends
Rafter a 0 {offset}
.option tnom=50",
    )?;
    assert_eq!(deck.options["temp"].parse::<f64>()?, 60.);
    assert_eq!(deck.parameters["temper"], 60.);
    let values: Vec<_> = deck
        .elements()
        .iter()
        .map(|e| e.args[0].parse::<f64>().unwrap())
        .collect();
    assert_eq!(values, [120., 60., 10_f64.sqrt()]);
    Ok(())
}

#[test]
fn native_pnp_area_keyword_binds_in_the_instance_scope() -> Result<()> {
    let deck = elaborate(
        ".subckt pnpMPA c b e a=2p
.param dev_a=a*1e12
Q1 c b e mpa area=dev_a
.model mpa pnp(is=1e-19)
.ends
X1 c b 0 pnpMPA a=3p",
    )?;
    assert_eq!(deck.elements()[0].nodes, ["c", "b", "0", "0"]);
    assert_eq!(deck.elements()[0].args[1].parse::<f64>()?, 3.);
    Ok(())
}

#[test]
fn bare_model_expressions_are_evaluated_for_native_routed_and_reference_cards() -> Result<()> {
    for kind in ["mos4", "nmos level=54"] {
        let input = cards(&format!(".model mod {kind} vth0=0?1:2 vfb=1<=2"));
        let template = Template::new(&input, 1)?;
        let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
        assert!(deck.models["mod"].numeric.contains(&("vth0".into(), 2.)));
        assert!(deck.models["mod"].numeric.contains(&("vfb".into(), 1.)));
        let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        assert!(reference.iter().any(|l| l.text.contains("vth0=2e0")));
    }
    Ok(())
}

#[test]
fn temperature_declarations_and_device_guards_agree_at_the_operating_temperature() -> Result<()> {
    let deck = elaborate(
        "X1 a local
.subckt local a
.if temper < 30
.temp 40
.else
.temp 50
.option tnom=45
.endif
R1 a 0 1 tc1=.1
.ends",
    )?;
    assert_eq!(deck.options["temp"].parse::<f64>()?, 50.);
    assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, 1.5);
    assert!(!deck.options.contains_key("tnom"));
    let err = elaborate(".if temper < 30\n.temp 40\n.else\n.temp 20\n.endif")
        .err()
        .unwrap();
    assert!(err
        .to_string()
        .contains("temperature declarations do not settle"));
    Ok(())
}

#[test]
fn plain_subcircuit_tnom_does_not_override_the_root_option() -> Result<()> {
    let deck =
        elaborate(".option tnom=28\n.subckt cell a\n.option tnom=50\nR1 a 0 1\n.ends\nX1 a cell")?;
    assert_eq!(deck.options["tnom"].parse::<f64>()?, 28.);
    Ok(())
}

#[test]
fn scale_must_be_positive_and_finite() {
    for scale in ["NaN", "Inf", "-Inf", "1e999", "{0/0}", "{1/0}", "0", "-1"] {
        let err = elaborate(&format!(".option scale={scale}\nR1 out 0 1")).unwrap_err();
        assert!(
            err.to_string()
                .contains("scale must be finite and positive"),
            "{scale}: {err}"
        );
    }
}

#[test]
fn subcircuit_keeps_unconditional_temperature_when_a_guard_is_unresolved() -> Result<()> {
    for guarded in [
        ".if reading > 0\nR1 a 0 {reading}\n.endif",
        ".if 0\n.temp 10\n.elseif reading > 0\nR1 a 0 {reading}\n.else\n.temp 40\n.endif",
    ] {
        for body in [
            format!(".temp 66\n{guarded}"),
            format!("{guarded}\n.temp 66"),
        ] {
            let src = format!(
                "X1 a cell reading={{sqrt(temper-50)}}\n.subckt cell a reading=99\n{body}\n.ends"
            );
            let deck = elaborate(&src)?;
            assert_eq!(deck.options["temp"].parse::<f64>()?, 66.);
            assert_eq!(deck.elements()[0].args[0].parse::<f64>()?, 4.);
            assert!(elaborate(&src.replace("sqrt(temper-50)", "undefined_arg")).is_err());
        }
    }
    Ok(())
}

#[test]
fn subcircuit_arguments_use_the_settled_temperature() -> Result<()> {
    let src = "X1 a outer reading={sqrt(temper-50)}
.subckt outer a reading=99
.if reading > 0
X2 a load resistance={reading}
.endif
.ends
.subckt load a resistance=1
R1 a 0 {resistance}
.ends
X3 b setter hot=66 reading={sqrt(temper-50)}
.subckt setter b hot=0 reading=99
.temp {hot}
R2 b 0 {reading}
.ends";
    let deck = elaborate(src)?;
    assert_eq!(deck.options["temp"].parse::<f64>()?, 66.);
    for e in deck.elements() {
        assert_eq!(e.args[0].parse::<f64>()?, 4.);
    }
    assert!(elaborate(&src.replace("hot=66", "hot=49")).is_err());
    Ok(())
}

#[test]
fn space_separated_model_values_accept_bare_functions() -> Result<()> {
    for kind in ["mos4", "nmos level 54", "nmos level=54"] {
        let input = cards(&format!(".model m {kind} vth0 max(1,2) vfb min (3, 4)"));
        let template = Template::new(&input, 0)?;
        let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
        assert!(deck.models["m"].numeric.contains(&("vth0".into(), 2.)));
        assert!(deck.models["m"].numeric.contains(&("vfb".into(), 3.)));
        let reference = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        assert!(reference
            .iter()
            .any(|l| l.text.contains("vth0=2e0 vfb=3e0")));
    }
    Ok(())
}

#[test]
fn ngspice_folds_signed_power_inside_a_live_behavioral_law() -> Result<()> {
    let input = cards(
        ".subckt amp p n av=2 stages=3
B1 p 0 I={av^stages*v(n)}
.ends
X1 out in amp av=-2",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let card = lines
        .iter()
        .find(|l| split(&l.text).0.eq_ignore_ascii_case("b1"))
        .unwrap();
    let (_, law) = card.text.split_once('=').unwrap();
    let mut expr = Expr::parse(law)?;
    expr.bind(&mut |e| match e {
        Expr::Voltage(p, n) if p == "n" && n == "0" => Ok(Expr::Input(0)),
        _ => Err(format!("unexpected unbound operand {e:?}").into()),
    })?;
    assert_eq!(expr.eval(&[0.5], 0., 0), (-4., -8.));
    Ok(())
}

#[test]
fn verify_ngspice_capacitor_binds_local_tnom_and_keeps_the_probe_live() -> Result<()> {
    for (options, scale) in [("m=1", 1.), ("m=2 tc1=5m tc2=1u dtemp=10", 2.505)] {
        let input = cards(&format!(
            ".temp 77
.subckt cell p base=1n
.option tnom=37
C1 p 0 C='base*(1+v(p))' {options}
.ends
X1 out cell base=2n"
        ));
        let template = Template::new(&input, 0)?;
        let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        let cap = lines.iter().find(|l| l.text.starts_with("c1 ")).unwrap();
        let mut law = Expr::parse(cap.text.strip_prefix("c1 p 0 C=").unwrap())?;
        law.bind(&mut |e| match e {
            Expr::Voltage(p, n) if p == "p" && n == "0" => Ok(Expr::Input(0)),
            _ => Err(format!("unexpected operand {e:?}").into()),
        })?;
        let (value, slope) = law.eval(&[0.5], 0., 0);
        assert!((value - 3e-9 * scale).abs() < 1e-22);
        assert!((slope - 2e-9 * scale).abs() < 1e-22);
    }
    Ok(())
}

#[test]
fn multiplied_subcircuit_halves_both_windings_and_preserves_coupling() -> Result<()> {
    let input = cards(
        ".subckt pair a b
K1 L1 L2 0.75
L1 a 0 2u
L2 b 0 8u
.ends
X1 in out pair m=2",
    );
    let (deck, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
    let windings = crate::devices::coupled_windings(&deck, &extra)?;
    assert_eq!(windings["x1.l1"], 1e-6);
    assert_eq!(windings["x1.l2"], 4e-6);
    assert!(matches!(&extra[..], [(Extra::Mutual(_, _, _, 0.75), _)]));
    Ok(())
}

#[test]
fn verify_ngspice_inductor_uses_per_winding_current_in_a_multiplied_cell() -> Result<()> {
    for (options, value, slope) in [("", 12e-6, 2e-6), ("m=2 tc1=5m", 5e-6, 0.625e-6)] {
        let input = cards(&format!(
            ".temp 77
.subckt cell p base=8u
.option tnom=27
L1 p 0 L='base*(1+i(L1))' {options}
.ends
X1 out cell m=2"
        ));
        let template = Template::new(&input, 0)?;
        let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        let winding = lines.iter().find(|l| l.text.starts_with("l1 ")).unwrap();
        let mut law = Expr::parse(winding.text.strip_prefix("l1 p 0 L=").unwrap())?;
        law.bind(&mut |e| match e {
            Expr::Current(id) if id == "l1" => Ok(Expr::Input(0)),
            _ => Err(format!("unexpected operand {e:?}").into()),
        })?;
        // At 4 A total, each winding carries 2 A or 1 A respectively.
        let (l, dl_di) = law.eval(&[4.], 0., 0);
        assert!((l - value).abs() < 1e-18, "{}", winding.text);
        assert!((dl_di - slope).abs() < 1e-18, "{}", winding.text);
    }
    Ok(())
}

#[test]
fn ngspice_nested_resistor_keeps_nominal_value_and_coefficients() -> Result<()> {
    let input = cards(
        ".options temp=127 tnom=27
.subckt divider p out
.options tnom=77
.subckt leaf p n base=1k alpha=0.04
Rtop p n {base} tc1={alpha}
.ends
Xtop p out leaf
Rbottom out 0 3k
.ends
X1 in out divider",
    );
    let template = Template::new(&input, 0)?;
    let local = template.elaborate(0, &mut BTreeSet::new())?.0;
    for r in local.elements() {
        assert_eq!(crate::expr::scalar(&r.args[0])?, 3000.);
    }
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let top = lines.iter().find(|l| l.text.starts_with("rtop ")).unwrap();
    let (args, params) = header(split(&top.text).1)?;
    assert_eq!(args[2].parse::<f64>()?, 1000.);
    assert_eq!(params["tc1"].parse::<f64>()?, 0.04);
    assert_eq!(params["dtemp"].parse::<f64>()?, -50.);
    Ok(())
}

#[test]
fn verify_ngspice_nested_copies_are_private_and_formal_m_stays_a_parameter() -> Result<()> {
    let input = cards(
        ".subckt leg p
Xinner p leaf m=2
.ends
.subckt leaf p
R1 p 0 1k
.ends
.subckt sized p m=1
R1 p 0 {m*1k}
.ends
X1 out leg m=1.5
X2 out leg
X3 out sized m=3",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    for l in &*lines {
        let (cmd, args) = split(&l.text);
        if cmd.starts_with(['x', 'X']) && !cmd.eq_ignore_ascii_case("x3") {
            assert!(
                crate::cards::scalar_option(args, "m")?.is_none(),
                "{}",
                l.text
            );
        }
    }
    let deck = parse_spice_lines(lines.into_owned())?;
    for (name, r) in [
        ("x1.xinner.r1", 1000. / 3.),
        ("x2.xinner.r1", 500.),
        ("x3.r1", 3000.),
    ] {
        let e = deck.elements().iter().find(|e| e.name == name).unwrap();
        assert_eq!(crate::expr::scalar(&e.args[0])?, r, "{name}");
    }
    Ok(())
}

#[test]
fn reference_cards_apply_local_and_inherited_copies_once() -> Result<()> {
    let input = cards(
        ".subckt cell a
D1 a 0 m={missing} is=1p vt=26m m=3
C1 a 0 1n m=4
L1 b 0 1u m=4
G1 0 a b 0 1m m=4
Vprobe ctrl 0 0
F1 0 a Vprobe 2 m=4
H1 h 0 Vprobe 200 m=4
.ends
X1 out cell m=4",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let deck = parse_spice_lines(lines.into_owned())?;
    let element = |key: &str| deck.elements().iter().find(|e| e.name == key).unwrap();
    let diode = element("x1.d1");
    assert_eq!(diode.multiplier, 12.);
    assert_eq!(crate::expr::scalar(&diode.args[0])?, 1e-12);
    for (name, value) in [
        ("x1.c1", 16e-9),
        ("x1.l1", 1e-6 / 16.),
        ("x1.g1", 0.016),
        ("x1.f1", 8.),
        ("x1.h1", 50.),
    ] {
        assert_eq!(
            crate::expr::scalar(element(name).args.last().unwrap())?,
            value,
            "{name}"
        );
    }
    Ok(())
}

#[test]
fn reference_preserves_local_tnom_and_inductor_current() -> Result<()> {
    let input = cards(
        ".options tnom=27
.subckt cell p seed=2m
.options tnom=57
.model local D(is=1p)
.model fixed D(TNOM=33)
L1 p 0 1u ic={-seed}
.ends
X1 a cell",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let lines: Vec<_> = lines.iter().map(|line| line.text.as_str()).collect();
    assert!(lines.contains(&".model local D is=1p tnom=5.7e1"));
    assert!(lines.contains(&".model fixed D TNOM=33"));
    assert!(!lines.contains(&".options tnom=5.7e1"));
    assert!(lines.contains(&"l1 p 0 1e-6 ic=-2e-3"));
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let c = unsafe { deck.build_circuit()? };
    assert_eq!(c.initial()[c.branch("x1.l1").unwrap().0], -0.002);
    Ok(())
}

#[test]
fn reference_capacitor_cards_preserve_modeled_and_scalar_initial_voltages() -> Result<()> {
    let input = cards(".model mim C(cj=1)\n.subckt cap_rfcmim p n bn params: ic=0\nCic1 p bn c=1p ic=ic\nCmim p n mim l=1 w=1 ic=ic\n.ends\n.subckt cparasitic p n params: c=1p ic=0\nC1 p n c=c*2 tc1=0 ic=ic\n.ends\nX1 a b 0 cap_rfcmim ic=0.2\nX2 b 0 cparasitic ic=-0.4");
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    let caps: Vec<_> = lines
        .iter()
        .map(|l| l.text.as_str())
        .filter(|s| s.starts_with('c'))
        .collect();
    assert_eq!(
        caps,
        [
            "cic1 p bn 1e-12 ic=2e-1",
            "cmim p n 1e0 ic=2e-1",
            "c1 p n 2e-12 ic=-4e-1"
        ]
    );
    template.elaborate(0, &mut BTreeSet::new())?;
    Ok(())
}

#[test]
fn global_cards_accumulate_case_insensitively_in_any_order() -> Result<()> {
    for (first, last) in [
        (".GLOBAL V.DD Bias", ".gLoBaL bIAS ReF"),
        (".global REF bias", ".GLOBAL BIAS v.dd"),
    ] {
        let deck = elaborate(&format!(
            "{first}
.subckt load p
R1 V.dd biAS 1k
R2 ref local 2k
R3 local p 3k
.ends
X.A a load
Xb b load
{last}"
        ))?;
        let [a, b, c, d, e, f] = deck.elements() else {
            panic!("expected two loads")
        };
        assert_eq!(a.nodes, ["v%2edd", "bias"]);
        assert_eq!(d.nodes, a.nodes);
        assert_eq!(b.nodes, ["ref", "x%2ea.local"]);
        assert_eq!(c.nodes, ["x%2ea.local", "a"]);
        assert_eq!(e.nodes, ["ref", "xb.local"]);
        assert_eq!(f.nodes, ["xb.local", "b"]);
    }
    Ok(())
}

#[test]
fn global_ground_aliases_always_bind_to_zero() -> Result<()> {
    for aliases in ["0", "GnD", "0 GND gnd"] {
        let deck = elaborate(&format!(
            ".global {aliases} VSS
.subckt load p
R1 vss Gnd 1k
R2 vss p 2k
R3 vss 0 3k
.ends
X1 GND load"
        ))?;
        assert_eq!(deck.elements().len(), 3);
        for resistor in deck.elements() {
            assert_eq!(resistor.nodes, ["vss", "0"]);
        }
    }
    Ok(())
}

#[test]
fn global_shadowing_is_local_to_the_explicit_port() -> Result<()> {
    let deck = elaborate(
        ".subckt leaf p
Rleaf p VDD 1k
.ends
.subckt cell Vdd
Rcell vDD GND 2k
Xinner VDD leaf
.ends
Xa a cell
Xb b cell
.GLOBAL vdd",
    )?;
    let [a, inner_a, b, inner_b] = deck.elements() else {
        panic!("expected two cells with nested loads")
    };
    assert_eq!(a.nodes, ["a", "0"]);
    assert_eq!(inner_a.nodes, ["a", "vdd"]);
    assert_eq!(b.nodes, ["b", "0"]);
    assert_eq!(inner_b.nodes, ["b", "vdd"]);
    Ok(())
}

#[test]
fn global_declaration_cannot_override_extracted_pin_ownership() -> Result<()> {
    let dir = crate::Scratch::new()?;
    let path = dir.0.join("pins.dspf");
    std::fs::write(
        &path,
        "*|NET rail 0\n*|I (tap X1.R1 p I 0 0 0)\nRw rail tap 100\n",
    )?;
    let network = Arc::new(crate::rc::Network::load(&path)?);
    let input = cards(".subckt load RAIL\nR1 rail 0 1k\n.ends\nX1 other load\n.global Rail");
    let template = Template::with_pins(&input, 0, Some(network), DrawKey::default())?;
    let err = template
        .elaborate(0, &mut BTreeSet::new())
        .map(|deck| deck.0)
        .expect_err("extraction bypassed the explicit port");
    assert!(
        err.to_string()
            .contains("belongs to rail, deck connects other"),
        "{err}"
    );
    Ok(())
}

#[test]
fn global_dotted_probes_fold_case_before_resolving_paths() {
    let globals = global_nodes(&cards(".GLOBAL V.DD Gnd\n.global 0 V.SS v.dd").lines);
    assert_eq!(globals, BTreeSet::from(["v.dd".into(), "v.ss".into()]));
    let scope = Scope {
        path: "x1".into(),
        ports: BTreeMap::from([("v.dd".into(), ScopedName::flat("in%2ea"))]),
        ..Default::default()
    };
    assert_eq!(scope.probe_node("V.Dd", &globals), "in%2ea");
    assert_eq!(scope.probe_node("V.SS", &globals), "v%2ess");
    assert_eq!(scope.probe_node("X2.Mid", &globals), "x1.x2.mid");
}

#[test]
fn global_shadowing_applies_to_scoped_startup_directives() -> Result<()> {
    let input = cards(
        ".global 0 GND V.DD
.subckt cell v.dd
.ic V(V.DD)=1
.nodeset V(v.dd)=1 V(bias)=2
.ends
X1 out.a cell
X2 out.b cell
.gLOBAL BIAS
.ic V(v.dd)=3",
    );
    let (deck, extra, ..) = Template::new(&input, 0)?.elaborate(0, &mut BTreeSet::new())?;
    assert_eq!(deck.ic["out%2ea"], 1.);
    assert_eq!(deck.ic["out%2eb"], 1.);
    assert_eq!(deck.ic["v%2edd"], 3.);
    let guesses: Vec<_> = extra
        .iter()
        .filter_map(|(device, _)| match device {
            Extra::Nodeset(name, _) => Some(name.as_str()),
            _ => None,
        })
        .collect();
    assert_eq!(guesses, ["out%2ea", "bias", "out%2eb"]);
    Ok(())
}

#[test]
fn supplied_global_cards_keep_dollar_identifiers_and_local_nodes() -> Result<()> {
    for prefix in ["", ".if (1)\n.endif\n"] {
        let deck = elaborate(&format!(
            "{prefix}.global VDD rail$1 $ bias
.subckt div out
R1 VDD bias 1k
R2 bias out 1k
R3 out rail$1 1k
.ends
X1 output div"
        ))?;
        let [a, b, c] = deck.elements() else {
            panic!("expected divider")
        };
        assert_eq!(a.nodes, ["vdd", "x1.bias"]);
        assert_eq!(b.nodes, ["x1.bias", "output"]);
        assert_eq!(c.nodes, ["output", "rail$1"]);
    }
    Ok(())
}

#[test]
fn passive_model_library_uses_scoped_sheet_parameters_and_final_scale() -> Result<()> {
    let temp = crate::Scratch::new()?;
    std::fs::write(
        temp.0.join("process.lib"),
        ".lib tt
.param sheet=100
.model unused R(rsh={undefined})
.model film R(RSH={sheet}
+ DW=0.5u DL=1u)
.subckt strip a sheet=4
R1 a 0 film L={sheet} W=2
.ends
.endl tt",
    )?;
    let path = temp.0.join("deck.sp");
    std::fs::write(
        &path,
        "* strips\n.lib process.lib TT\nX1 a strip\nX2 b strip sheet=7\n.options scale=1u",
    )?;
    let input = Cards::load(&path)?;
    let deck = Template::new(&input, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    assert_eq!(deck.elements().len(), 2);
    for (r, expected) in deck.elements().iter().zip([200., 500.]) {
        assert_eq!(r.args.len(), 1);
        assert!((crate::expr::scalar(&r.args[0])? - expected).abs() < 1e-9);
    }
    Ok(())
}

#[test]
fn sheet_resistor_per_side_offsets_follow_final_deck_options() -> Result<()> {
    for (option, expected) in [
        ("", 225.),
        (".option res2dw=0", 200.),
        (".options RES2DW=1", 225.),
        (".options res2dw=1\n.option res2dw=0", 200.),
    ] {
        let input = cards(&format!(
            ".model film R(rsh=100 dw=1 dlr=1 defw=6)
R1 a 0 film l=5.5 w=3
R2 b 0 film l=5.5
R3 c 0 film r=50
.options scale=2
{option}"
        ));
        let template = Template::new(&input, 0)?;
        let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
        let values: Vec<_> = deck
            .elements()
            .iter()
            .map(|r| crate::expr::scalar(&r.args[0]).unwrap())
            .collect();
        assert_eq!(values, [expected, expected, 50.]);
        let direct = parse_spice_cards(&input)?;
        assert_eq!(
            crate::expr::scalar(&direct.elements()[0].args[0])?,
            expected
        );
        let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
        assert!(lines
            .iter()
            .any(|l| l.text == format!("r1 a 0 {expected:e}")));
        assert!(!lines
            .iter()
            .any(|l| l.text.to_lowercase().contains("res2dw")));
    }
    Ok(())
}

#[test]
fn sky130_sheet_resistor_accepts_quoted_negative_width_offset() -> Result<()> {
    let deck = elaborate(
        r#".options res2dw=1
.param tol_m1=0.01u m1_dw=0.03u
.model metal R(rsh=100 dlr=0.01u dw={"-tol_m1/2-m1_dw/2"})
R1 a b metal l=3u w=1u"#,
    )?;
    let r = crate::expr::scalar(&deck.elements()[0].args[0])?;
    assert!((r - 100. * 2.98 / 1.04).abs() < 1e-9);
    Ok(())
}

#[test]
fn sheet_resistor_per_side_offsets_validate_mode_and_effective_dimensions() {
    for (field, diagnostic) in [("dl", "effective length"), ("dw", "effective width")] {
        let src = format!(".options res2dw=1\n.model film R(rsh=1 {field}=1)\nR1 a 0 film l=2 w=2");
        let err = elaborate(&src).err().unwrap().to_string();
        assert!(err.contains(diagnostic), "{err}");
    }
    let err = elaborate(".options res2dw=2\nR1 a 0 1")
        .err()
        .unwrap()
        .to_string();
    assert!(err.contains("res2dw") && err.contains("0 or 1"), "{err}");
}

#[test]
fn quoted_braced_expressions_reach_the_cli_parser_in_simple_decks() -> Result<()> {
    let input = cards(
        r#".param tol_m1=2 m1_dw=4 delta={"-tol_m1/2-m1_dw/2"}
R1 a 0 { "10 + delta" }"#,
    );
    let deck = Template::new(&input, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    for deck in [deck, parse_spice_cards(&input)?] {
        assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, 7.);
    }
    Ok(())
}

#[test]
fn passive_model_resistor_coefficients_follow_temperature_sweep() -> Result<()> {
    for nominal in ["tnom", "tref"] {
        let input = cards(&format!(
            ".step temp list 20 30
.model chip R(res=100 TC1R=.01 tc2r=.001 {nominal}=20)
R1 a 0 chip
R2 b 0 chip tc1=0 m=2 scale=3
R3 c 0 chip tc2r=0"
        ));
        let template = Template::new(&input, 0)?;
        for (point, expected) in [[100., 150., 100.], [120., 165., 110.]]
            .into_iter()
            .enumerate()
        {
            let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
            assert_eq!(deck.elements().len(), expected.len());
            for (r, value) in deck.elements().iter().zip(expected) {
                assert!((crate::expr::scalar(&r.args[0])? - value).abs() < 1e-9);
            }
        }
    }
    Ok(())
}

#[test]
fn passive_model_explicit_resistance_overrides_geometry_and_model_value() -> Result<()> {
    let input = cards(
        ".param base=25
.model film R(rsh=5 tc1r=.05 tref=20)
.model chip R(res=4)
.temp 30
R1 a 0 film r={base * 2}
R2 b 0 chip R='base + 5'
R3 c 0 45 chip
R4 d 0 r={base + 1}",
    );
    let template = Template::new(&input, 0)?;
    let deck = template.elaborate(0, &mut BTreeSet::new())?.0;
    let values: Vec<_> = deck
        .elements()
        .iter()
        .map(|r| crate::expr::scalar(&r.args[0]).unwrap())
        .collect();
    assert_eq!(values, [75., 30., 45., 26.]);
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    assert!(lines.iter().any(|l| l.text == "r1 a 0 7.5e1"));
    Ok(())
}

#[test]
fn passive_model_resistor_rejects_invalid_geometry_and_values() {
    let deck = elaborate(".model film R(res=1 invalid=1)\nR1 a 0 film").unwrap();
    assert_eq!(
        deck.models["film"].strings,
        [("invalid".into(), "1".into())]
    );
    for (model, args, diagnostic) in [
        ("rsh=1 dw=2", "l=3 w=2", "effective width"),
        ("rsh=1 dl=4", "l=3 w=2", "effective length"),
        ("rsh=5", "w=2", "requires l"),
        ("res=-1", "", "model resistance"),
        ("res=10", "m=0", "m must"),
        ("res=1 tc1r=-1 tref=26", "", "temperature factor"),
        ("res=1 invalid=1 INVALID=2", "", "duplicate model parameter"),
    ] {
        let src = format!(".model film R({model})\nR1 a 0 film {args}");
        let err = elaborate(&src).err().unwrap().to_string();
        assert!(err.contains(diagnostic), "{err}");
    }
}

#[test]
fn passive_model_capacitor_aliases_preserve_default_and_drawn_widths() -> Result<()> {
    let deck = elaborate(
        ".model plate C(COX=2 CAPSW=.5 W=3)
C1 a 0 plate l=2
C2 b 0 plate l=2 w=3
.options scale=2",
    )?;
    assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, 31.);
    assert_eq!(crate::expr::scalar(&deck.elements()[1].args[0])?, 58.);
    Ok(())
}

#[test]
fn passive_model_names_do_not_shadow_bare_parameter_values() -> Result<()> {
    let input = cards(
        ".param rm=2k
.model rm R(r=1k)
.model cl C(cap=5n)
.subckt load a b rm=2k cl=2n
R1 a b RM
C1 b 0 cl
C2 b 0 cl c=4n
R3 a b rm m=2
C3 b 0 CL m=2
R4 a b rm tc1=0.01
R5 a b rm r=4k m=2
.ends
X1 in out load rm=3k cl=1n
R2 in 0 rm
.step param rm list 1k 3k 9k",
    );
    let template = Template::new(&input, 0)?;
    for (point, stepped) in [1000., 3000., 9000.].into_iter().enumerate() {
        let deck = template.elaborate(point, &mut BTreeSet::new())?.0;
        let values: Vec<_> = deck
            .elements()
            .iter()
            .map(|e| crate::expr::scalar(&e.args[0]).unwrap())
            .collect();
        assert_eq!(
            values,
            [3000., 1e-9, 4e-9, 1500., 2e-9, 3000., 2000., stepped]
        );
    }
    Ok(())
}

#[test]
fn passive_model_fixed_resistor_needs_no_instance_parameters() -> Result<()> {
    let deck = elaborate("R1 a 0 film\n.model film R(res=2k)")?;
    assert_eq!(crate::expr::scalar(&deck.elements()[0].args[0])?, 2000.);
    Ok(())
}

#[test]
fn pwl_invalid_definitions_identify_source_and_field() {
    for (wave, reason) in [
        ("PWL()", "time/value pairs"),
        ("PWL(0)", "time/value pairs"),
        ("PWL(0 1 2) r=0", "3 coordinates"),
        ("PWL(-1n 1 2n 3)", "time at pair 1"),
        ("PWL(0 1 -2 3) td=5", "time at pair 2"),
        ("PWL(NaN 1 2 3)", "time at pair 1"),
        ("PWL(0 1 Inf 3)", "time at pair 2"),
        ("PWL(0 1 1e999 3)", "time at pair 2"),
        ("PWL(0 1 2 -Inf)", "value at pair 2"),
        ("PWL(0 1 1 2 1 3 0 4)", "nondecreasing at pair 4"),
        ("PWL(0 1 2 3 1 4)", "nondecreasing at pair 3"),
        ("PWL(0 1 2 3) td=-1", "td must be finite and nonnegative"),
        ("PWL(0 1 2 3 TD=NaN)", "td must be finite and nonnegative"),
        ("PWL(0 1 2 3) TD=inf", "td must be finite and nonnegative"),
        ("PWL(0 1 1e308 3) td=1e308", "time + td"),
        ("PWL(0 1 2 3) td=1e30", "strictly increasing"),
        ("PWL(0 1 2 3) r=-1", "r must be finite and nonnegative"),
        ("PWL(0 1 2 3) r=NaN", "r must be finite and nonnegative"),
        ("PWL(0 1 2 3) r=1e999", "r must be finite and nonnegative"),
        ("PWL(0 1) r=0", "before the last point"),
        ("PWL(0 0 2 3 R=2)", "before the last point"),
        ("PWL(0 0 2 3) r=3 td=5", "before the last point"),
        ("PWL(0 0 2 3) r=1", "must match a time point"),
        ("PWL(0 0 2 3) r=0 R=0", "duplicate PWL r"),
        ("PWL(0 0 2 3 td=0) TD=1", "duplicate PWL td"),
        ("PWL(0 0 2 3) r=", "missing PWL r"),
    ] {
        for name in ["vdrive", "idrive"] {
            let mut input = cards(&format!("{name} a 0 {wave}"));
            input.lines[0].source = Some(SourceLine {
                file: Path::new("drive.sp").into(),
                line: 7,
            });
            let result =
                Template::new(&input, 0).and_then(|t| t.elaborate(0, &mut BTreeSet::new()));
            let error = result.err().expect(wave).to_string();
            for field in ["drive.sp:7", "independent source", name, "PWL", reason] {
                assert!(error.contains(field), "{wave} missing {field}: {error}");
            }
        }
    }
}

#[test]
fn pwl_preserves_endpoints_interpolation_and_single_point() -> Result<()> {
    let deck = elaborate("V1 x 0 PWL (1,-2) (3,6) (4,-2)\nV2 y 0 PWL(1 7) td=2")?;
    // These decks contain only built-in primitives.
    let circuit = unsafe { deck.build_circuit()? };
    for (t, expected) in [
        (0., -2.),
        (1., -2.),
        (1.25, -1.),
        (3., 6.),
        (3.5, 2.),
        (4., -2.),
        (5., -2.),
    ] {
        let x = circuit.dc(t, &Default::default())?;
        assert_eq!(x[circuit.node("x").unwrap().0], expected, "t={t}");
        assert_eq!(x[circuit.node("y").unwrap().0], 7.);
    }
    Ok(())
}

#[test]
fn pwl_zero_repeat_resets_after_endpoint_and_keeps_delay_once() -> Result<()> {
    let deck = elaborate("V1 x 0 DC 10 PWL(0 -2V 1 2V 2 6V) R=0 AC 3 TD=1")?;
    assert_eq!(deck.ac_polar(0), Some((3., 0.)));
    let circuit = unsafe { deck.build_circuit()? };
    let node = circuit.node("x").unwrap().0;
    for (t, expected) in [
        (0., -2.),
        (1., -2.),
        (1.5, 0.),
        (2., 2.),
        (3., 6.),
        (3.25, -1.),
        (5., 6.),
        (200000001.25, -1.),
    ] {
        assert_eq!(circuit.dc(t, &Default::default())?[node], expected, "t={t}");
    }
    for edge in [1_f64, 2., 3., 4., 200000002.] {
        assert_eq!(circuit.next_break(edge.next_down()), Some(edge));
        assert_eq!(circuit.next_break(edge), Some(edge + 1.));
    }
    Ok(())
}

#[test]
fn pwl_interior_repeat_preserves_prefix_and_current_scaling() -> Result<()> {
    let deck = elaborate(
        ".param start=2\nI1 0 x PWL(0 10 {start} -1 3 1 5 -1 r={start} td=1) m=2\nR1 x 0 1",
    )?;
    let circuit = unsafe { deck.build_circuit()? };
    let node = circuit.node("x").unwrap().0;
    for (t, expected) in [
        (0., 20.),
        (2., 9.),
        (3., -2.),
        (4., 2.),
        (6., -2.),
        (6.5, 0.),
        (7., 2.),
        (8., 0.),
        (10., 2.),
    ] {
        assert_eq!(circuit.dc(t, &Default::default())?[node], expected, "t={t}");
    }
    assert_eq!(circuit.next_break(6.), Some(7.));
    assert_eq!(circuit.next_break(7.), Some(9.));
    Ok(())
}

#[test]
fn pwl_options_follow_waveform_selection_and_parameter_scope() -> Result<()> {
    let delayed = elaborate("V1 x 0 PWL 0 0 1 1 TD=1 + 2 AC 2")?;
    let circuit = unsafe { delayed.build_circuit()? };
    assert_eq!(circuit.next_break(0.), Some(3.));
    assert_eq!(
        circuit.dc(4., &Default::default())?[circuit.node("x").unwrap().0],
        1.
    );

    let mut input = cards("V1 x 0 PWL(0 1 1 2) td=3 r=0 DC 4 AC 5");
    input.analysis = Some("dc".into());
    let deck = Template::new(&input, 0)?
        .elaborate(0, &mut BTreeSet::new())?
        .0;
    assert_eq!(
        crate::deck::dc_source_value(&deck.elements()[0].args),
        Some(4.)
    );
    assert_eq!(deck.ac_polar(0), Some((5., 0.)));
    let input = cards(".step param rtime list 0 1\n.if 0\nVbad x 0 PWL(-1 1)\n.endif\nV1 x 0 PWL(0 1 1 2) r={rtime}");
    let template = Template::new(&input, 0)?;
    template.elaborate(0, &mut BTreeSet::new())?;
    let error = template.elaborate(1, &mut BTreeSet::new()).err().unwrap();
    assert!(
        error.to_string().contains("before the last point"),
        "{error}"
    );
    Ok(())
}

#[test]
fn nested_parameter_guards_select_only_the_active_domain() -> Result<()> {
    let input = cards(
        ".step param x list 0 -4 4
.param y=8 ratio={x==0 ? 0 : y/x}
.param z={x<0 ? sqrt(-x) : x==0 ? 5 : log(x/4)+pow(x,0.5)}
V1 out 0 {ratio+z}",
    );
    let template = Template::new(&input, 0)?;
    for (i, expected) in [(0., 5.), (-2., 2.), (2., 2.)].into_iter().enumerate() {
        let point = template.elaborate(i, &mut BTreeSet::new())?.0;
        assert_eq!((point.parameters["ratio"], point.parameters["z"]), expected);
    }
    for bad in ["1/x", "log(x)", "sqrt(x-1)", "pow(x,-1)"] {
        let src = format!(".param x=0 z={{x==0 ? ({bad}>0 ? 1 : 2) : 3}}\nV1 out 0 {{z}}");
        let err = elaborate(&src).unwrap_err().to_string();
        assert!(err.contains("non-finite value"), "{src}: {err}");
    }
    Ok(())
}

#[test]
fn ngspice_receives_original_power_chain() -> Result<()> {
    let source = "B1 x 0 V=2**3**v(in)";
    let input = cards(source);
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    assert!(lines.iter().any(|line| line.text == source), "{lines:?}");
    Ok(())
}

#[test]
fn expanded_ngspice_reference_preserves_mixed_comparison_chains() -> Result<()> {
    let input = cards(
        ".param t=0.5
.subckt stage a b x
B1 x 0 V={v(a)==v(b)>t}
.ends
X1 in ref out stage
B2 y 0 V={v(in)!=(v(ref)+1)<=t}
E1 z 0 value={v(in)==v(ref)>=t}",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    for source in input
        .lines
        .iter()
        .filter(|l| l.text.starts_with(['B', 'E']))
    {
        assert!(
            lines.iter().any(|line| line.text == source.text),
            "{lines:?}"
        );
    }
    for law in ["(a==b)>c", "a==(b>c)", "a==b && c>d", "if(a==b,c>d,0)"] {
        assert!(!mixed_comparison_chain(law), "{law}");
    }
    Ok(())
}

#[test]
fn reference_probe_copies_checks_the_trimmed_assignment_suffix() -> Result<()> {
    let card = "B1 x 0 V=i(V1)  ";
    assert_eq!(
        reference_probe_copies(card, "V=i(V1)", 2.)?,
        "B1 x 0 V=(i(V1)/2e0)"
    );
    assert!(reference_probe_copies(card, "V=i(V1)  ", 2.).is_err());
    Ok(())
}

#[test]
fn expanded_ngspice_reference_preserves_native_power_chains() -> Result<()> {
    let input = cards(
        ".param a=2
.subckt stage in out
B1 out 0 V=2**3**v(in)
.ends
X1 in x stage
B2 y 0 V={a}**3**v(in)
E1 z 0 value={2^3^v(in)}
B3 w 0 V=2**3**v(in)
C1 w 0 c=1p",
    );
    let template = Template::new(&input, 0)?;
    let lines = template.reference_lines(0, &input, &mut BTreeSet::new())?;
    for source in input
        .lines
        .iter()
        .filter(|l| l.text.starts_with(['B', 'E']))
    {
        assert!(
            lines.iter().any(|line| line.text == source.text),
            "{lines:?}"
        );
    }
    Ok(())
}

#[test]
fn model_unit_normalization_leaves_revision_and_opaque_values_intact() -> Result<()> {
    for version in ["3.3v", "'3.3v'", "\"3.3v\"", "{\"3.3v\"}"] {
        let input = format!(".model f nmos VERSION={version} vth0=2V label=7V LEVEL=54");
        let mut line = cards(&input).lines.remove(0);
        normalize_spice_units(&mut line)?;
        assert_eq!(line.text, input.replace("vth0=2V", "vth0=2"));
    }
    Ok(())
}
