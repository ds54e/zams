use crate::{
    incremental_cache::{PrefixCacheKey, PrefixInputs},
    linear::Backend,
    parse_netlist, Circuit, Config, Result, Simulator, GROUND,
};

const VT: f64 = 1.380649e-23 / 1.602176634e-19 * 300.15;

fn mock_mos_cache(fixtures: &[&str]) -> Result<crate::DeckModelCache> {
    let mut cache = crate::DeckModelCache::default();
    for &name in fixtures {
        let lib = crate::CircuitBuilder::mock_osdi_library(name)?;
        cache.register_library(std::path::Path::new(name), &lib);
    }
    Ok(cache)
}

#[test]
fn replay_width_follows_assembled_m10_with_identical_nominal_devices() -> Result<()> {
    let cache = mock_mos_cache(&["mos4"])?;
    let build = |deck: &crate::SpiceDeck| {
        deck.builder_with(|b, lib| cache.attach_registered(b, lib))?
            .build()
    };
    let deck = |width, legacy| -> Result<_> {
        let mut deck = crate::parse_spice_str(
            &format!(
                "shared sweep
.model dut mos4
M9 a g 0 0 dut w=1u
Vg g 0 1 AC 1 45
M10 b g 0 0 dut w={width}u
Va a 0 1
Vb b 0 1"
            ),
            None,
        )?;
        deck.libraries.push("mos4".into());
        Ok(if legacy {
            deck.for_legacy_checkpoint()
        } else {
            deck
        })
    };
    for legacy in [false, true] {
        let base = deck(1, legacy)?;
        let target = deck(2, legacy)?;
        let replay = base.replay_sweep_edits(&build(&base)?, &target).unwrap();
        let expected = build(&target)?.dc(0., &Backend::Auto)?;
        let actual = replay.dc(0., &Backend::Auto)?;
        let [a, b] = ["va", "vb"].map(|v| replay.branch(v).unwrap().0);
        assert_ne!(expected[a], expected[b]);
        assert_eq!([actual[a], actual[b]], [expected[a], expected[b]]);
    }
    Ok(())
}

#[test]
fn mx_bypass_uses_the_selector_on_the_assembled_berkeley_device() -> Result<()> {
    let cache = mock_mos_cache(&["mos4", "mx_bypass"])?;
    for igcmod in [0, 1] {
        let mut deck = crate::parse_spice_str(
            &format!(
                "mixed MX bank
.model other mos4
.model dut bsim4_ecl
M9 a g 0 0 other
Vg g 0 1
M10 b g 0 0 dut igcmod={igcmod}"
            ),
            None,
        )?;
        deck.libraries.extend(["mos4".into(), "mx_bypass".into()]);
        let circuit = deck
            .builder_with(|b, lib| cache.attach_registered(b, lib))?
            .build()?;
        assert_eq!(
            circuit.uses_mx_bypass(&deck, |e| e.kind == 'm').unwrap(),
            igcmod == 0
        );
    }
    Ok(())
}

#[test]
fn backslash_keeps_the_first_spice_file_operand_pending() {
    for (directive, operand) in [
        (".lib", "$PDK_ROOT/sky130.lib.spice tt"),
        (".include", "dir//x.inc"),
    ] {
        let mut comments = crate::SpiceComments::default();
        let head = format!("{directive} \\");
        assert_eq!(comments.card(&head, false), head);
        assert_eq!(comments.card("$ note", true), "");
        assert_eq!(comments.card(&format!("{operand} $ note"), true), operand);
        assert_eq!(comments.card("+ $PDK_ROOT/trailer", false), "+");
    }
}

#[test]
fn both_readers_stamp_named_inductance_and_initial_current() -> Result<()> {
    for (value, current) in [("1m", 0.), ("l=1m", 0.), ("L = {2*half} IC=2m", 2e-3)] {
        let text = format!("* coil\n.param half=500u\nR1 out 0 1k\nL1 out 0 {value}");
        let deck = crate::parse_spice_str(&text, None)?;
        for circuit in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
            let i = circuit.branch("l1").unwrap().0;
            let x = circuit.initial();
            let (_, charge) = circuit.transient_jacobians(0., &x)?;
            assert_eq!(charge.get(i, i), -1e-3, "{value}");
            assert_eq!(x[i], current, "{value}");
        }
    }
    Ok(())
}

#[test]
fn both_readers_bind_temper_before_parameters_and_device_stamps() -> Result<()> {
    for (cards, expected) in [
        ("", 27.),
        (".param a=25 TeMpEr={a+100}", 125.),
        (".options TEMP = 125", 125.),
        (".param temper=77\n.option temp=125", 125.),
        (".param temper=77\n.temp {temper}", 77.),
        (".param temper=77\n.temp { (TeMpEr) }", 77.),
        (".param temper=77\n.options temp={TeMpEr}", 77.),
        (".param temper=77\n.temp 'temper'", 77.),
        (".param temper=77\n.options temp=55\n.temp {temper}", 77.),
        (".param temper=77\n.temp 55\n.temp {temper}", 77.),
        (
            ".param temper=77\n.options temp=55\n.options temp={temper}",
            77.,
        ),
        (".options temp=55\n.temp {temper}", 27.),
        (".temp 55\n.temp {temper}", 27.),
        (".options temp=55\n.options temp={temper}", 27.),
        // The last scalar .temp takes priority over options in either order.
        (".param temper=77\n.temp 125\n.options temp=55", 125.),
        (".options temp=55\n.temp 35\n.temp 125", 125.),
        (".options temp=55\n.option temp=125", 125.),
        (".step param temper list 125\n.temp 55", 125.),
        (".param temper=77\n.step temp list 125", 125.),
    ] {
        let text = format!(
            "* binding\n.param temp=7 reading={{temper+temp}} temper_sense=1 attemper=2\n\
             I2 0 monitor 1\nR2 monitor 0 {{reading}}\n\
             I1 0 temper 1m\nR1 temper 0 1k tc1=.01\n{cards}"
        );
        let deck = crate::parse_spice_str(&text, None)?;
        assert_eq!(deck.options.contains_key("temp"), !cards.is_empty());
        for circuit in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
            let x = circuit.dc(0., &Backend::Auto)?;
            let reading = x[circuit.node("monitor").unwrap().0];
            assert!((reading - (expected + 7.)).abs() < 1e-12, "{cards}");
            let voltage = x[circuit.node("temper").unwrap().0];
            assert!(
                (voltage - (1. + 0.01 * (expected - 27.))).abs() < 1e-14,
                "{cards}"
            );
        }
    }
    Ok(())
}

#[test]
fn flat_mos_uses_declared_temper_for_expressions_and_model_scaling() -> Result<()> {
    let deck = "* flat MOS temperature
.param temper=77
Vdd supply 0 1.8
Vg g 0 1
Vt t 0 {temper}
.model nm nmos(level=1 vto=0.5 kp=200u)
Rd supply d 1k
M1 d g 0 0 nm w=10u l=1u";
    // Keep this fixture in the fast path even if its grammar changes.
    assert!(super::flat_mos(deck).is_some());
    let solve = |text: &str| -> Result<_> {
        let circuit = parse_netlist(text)?;
        let x = circuit.dc(0., &Backend::Auto)?;
        Ok((
            x[circuit.node("t").unwrap().0],
            x[circuit.node("d").unwrap().0],
        ))
    };
    let (reading, drain) = solve(deck)?;
    assert_eq!(reading, 77.);
    assert_eq!(
        drain,
        solve(&deck.replace(".param temper=77", ".temp 77"))?.1
    );
    assert_ne!(
        drain,
        solve(&deck.replace(".param temper=77", ".temp 27"))?.1
    );
    Ok(())
}

#[test]
fn explicit_temp_step_overrides_only_the_declared_parameter() -> Result<()> {
    let text = ".step lin param TEMP -300 0 300\n.param temp=3\n.temp 55\nV1 a 0 {temp+temper}";
    let template = crate::SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
    assert!(!template.grid().sweeps("temper"));
    for (index, value) in [-300., 0.].into_iter().enumerate() {
        let deck = template.point(index)?;
        assert_eq!(deck.parameters["temp"], value);
        assert_eq!(deck.parameters["temper"], 55.);
        assert_eq!(deck.elements()[0].args[0], (value + 55.).to_string());
    }
    Ok(())
}

#[test]
fn edited_sweep_keeps_parameter_temp_separate_from_ambient_temper() -> Result<()> {
    let text = ".param temp=3\n.step param temp list -300 0\n.step param temper list 27 77\nV1 a 0 {temp+temper}";
    let template = crate::SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
    for (edit, value, axis, expected) in [
        ("temper", 55., "temp", [-300., 0.]),
        ("temp", -500., "temper", [27., 77.]),
    ] {
        let params = [(edit.to_owned(), value)].into_iter().collect();
        let points = template.sweep_with_parameters(&params)?;
        assert_eq!(points.len(), expected.len());
        for (point, coordinate) in points.zip(expected) {
            let (axes, deck) = point?;
            assert_eq!(axes.len(), 1);
            assert_eq!(axes[axis], coordinate);
            assert_eq!(deck.parameters[axis], coordinate);
            assert_eq!(deck.parameters[edit], value);
            assert_eq!(deck.options["temp"], deck.parameters["temper"].to_string());
            assert_eq!(deck.elements()[0].args[0], (coordinate + value).to_string());
        }
    }
    // A parameter grid can use the edited, unswept ambient temperature.
    let text = ".param temp=3\n.temp 27\n.step param temp list {temper} 0\nV1 a 0 {temp+temper}";
    let template = crate::SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
    let params = [("temper".to_owned(), 55.)].into_iter().collect();
    let points = template.sweep_with_parameters(&params)?;
    assert_eq!(points.len(), 2);
    for (point, value) in points.zip([55., 0.]) {
        let (axes, deck) = point?;
        assert_eq!(axes["temp"], value);
        assert_eq!(deck.parameters["temper"], 55.);
        assert_eq!(deck.elements()[0].args[0], (value + 55.).to_string());
    }
    Ok(())
}

#[test]
fn parse_netlist_rejects_multiple_temperature_or_parameter_points() -> Result<()> {
    for axes in [
        ".temp 27 77",
        ".step param temper list 27 77",
        ".step param x list 1 2",
    ] {
        let text = format!("* multiple points\n{axes}\nV1 out 0 {{temper}}");
        for input in [
            text.clone(),
            format!("simulator lang=spectre\nsimulator lang=spice\n{text}"),
        ] {
            let err = parse_netlist(&input).err().unwrap();
            assert!(err.to_string().contains("multiple deck points"), "{err}");
            assert!(err.to_string().contains("SpiceTemplate"), "{err}");
        }
        let template = crate::SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
        assert_eq!(template.grid().point_count(), 2);
        for point in 0..2 {
            let deck = template.point(point)?;
            if template.grid().sweeps("x") {
                assert_eq!(deck.parameters["x"], (point + 1) as f64);
            }
            let expected = if point == 1 && template.grid().sweeps("temp") {
                77.
            } else {
                27.
            };
            assert_eq!(deck.elements()[0].args[0].parse::<f64>().unwrap(), expected);
        }
    }
    Ok(())
}

#[test]
fn subcircuit_temperature_follows_calls_and_keeps_root_and_siblings_separate() -> Result<()> {
    for card in [".options temp={tj}", ".temp {tj}"] {
        let text = format!(
            "* nested temperatures
.subckt load a b
I1 0 a 1m
R1 a 0 {{1k*(1+.01*(temper-27))}}
I2 0 b 1m
R2 b 0 1k tc1=.01
.ends
.subckt cell a b tj=27
Xload a b load
{card}
.ends
X1 a1 b1 cell tj=50
X2 a2 b2 cell tj=77
X3 a3 b3 load
.options temp=125"
        );
        let template = crate::SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
        for deck in [template.point(0)?, template.point_flat(0)?] {
            assert_eq!(deck.options["temp"], "125");
            let circuit = deck.builtin_builder()?.build()?;
            let x = circuit.dc(0., &Backend::Auto)?;
            let voltage = |name| x[circuit.node(name).unwrap().0];
            for (a, b, expected) in [("a1", "b1", 1.23), ("a2", "b2", 1.5), ("a3", "b3", 1.98)] {
                assert_eq!(voltage(a), voltage(b));
                assert!((voltage(a) - expected).abs() < 1e-14);
            }
        }
    }
    let deck = crate::parse_spice_str(
        "* default\nXset setter\n.subckt setter\n.temp 55\n.ends\n.param reading={temper}",
        None,
    )?;
    assert_eq!(deck.parameters["reading"], 55.);
    assert_eq!(deck.options["temp"], "55");
    Ok(())
}

#[test]
fn temperature_overrides_replace_either_sweep_spelling() -> Result<()> {
    for (axis, name) in [
        (".temp 27 77", "TeMpEr"),
        (".step temper list 27 77", "temp"),
    ] {
        let text = format!(".param temper=50 reading={{temper+1}}\n{axis}");
        let template = crate::SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
        for point in 0..2 {
            let deck = template.point_with_parameters(point, &[(name, 125.)])?;
            assert_eq!(deck.options["temp"], "125");
            assert_eq!(deck.parameters["reading"], 126.);
        }
        assert_eq!(template.point(1)?.parameters["reading"], 78.);
    }
    Ok(())
}

#[test]
fn temperature_errors_identify_the_card_and_dependency() {
    for (name, card) in [
        ("tj", ".temp {tj}"),
        ("tj", ".options temp={tj}"),
        ("atemp", ".temp {atemp}"),
    ] {
        let text = format!("* cycle\n.param temper=77 {name}={{temper}}\n{card}\nV1 out 0 1");
        for err in [
            crate::parse_spice_str(&text, None).unwrap_err(),
            parse_netlist(&text).err().unwrap(),
        ] {
            let message = err.to_string();
            assert!(
                message.contains("circular .param") && message.contains(":3:"),
                "{message}"
            );
        }
    }
    for card in [".options temp={77", ".options temp="] {
        let text = format!("* bad options\nV1 out 0 1\n{card}");
        let err = crate::parse_spice_str(&text, None).unwrap_err();
        assert!(err.to_string().contains(":3:"), "{err}");
    }
}

#[test]
fn spectre_temperature_cycle_identifies_the_options_card() -> Result<()> {
    let template = crate::SpiceTemplate::spectre(
        "simulator lang=spectre\nparameters atemp=temper\nsetup options temp=atemp",
        "cycle.scs".as_ref(),
        ".".as_ref(),
        &mut Default::default(),
    )?
    .unwrap();
    let message = template.point(0).unwrap_err().to_string();
    assert!(
        message.contains("circular .param") && message.contains("cycle.scs:3:"),
        "{message}"
    );
    Ok(())
}

#[test]
fn independent_spectre_temper_error_identifies_only_the_parameter() -> Result<()> {
    let template = crate::SpiceTemplate::spectre(
        "simulator lang=spectre\nparameters temper=missing\nsetup options temp=40",
        "independent.scs".as_ref(),
        ".".as_ref(),
        &mut Default::default(),
    )?
    .unwrap();
    let message = template.point(0).unwrap_err().to_string();
    assert!(
        message.contains("independent.scs:2:") && message.contains("missing"),
        "{message}"
    );
    assert!(!message.contains("operating temperature:"), "{message}");
    Ok(())
}

#[test]
fn spectre_step_operands_cannot_capture_swept_temperature() -> Result<()> {
    let template = |params: &str, axes: &str| {
        let text = format!("simulator lang=spectre\n{params}\nsimulator lang=spice\n{axes}");
        crate::SpiceTemplate::spectre(
            &text,
            "grid.scs".as_ref(),
            ".".as_ref(),
            &mut Default::default(),
        )
        .map(Option::unwrap)
    };
    for (params, axes) in [
        ("", ".temp 27 77\n.step param x list {temp}"),
        ("", ".step param x list {temper}\n.temp 27 77"),
        (
            "parameters temp=7 reading=temper+1\nsetup options temp=125",
            ".step param x list {reading}\n.step param temper list 27 125",
        ),
        (
            "parameters temp=7",
            ".temp 27 77\n.step param x list {temp}",
        ),
        (
            "parameters temper=50 reading=temp+1",
            ".temp 27 77\n.step param x list {reading}",
        ),
    ] {
        let err = template(params, axes).err().unwrap().to_string();
        assert!(
            err.contains(".step operands cannot depend on temp"),
            "{err}"
        );
    }
    let grid = template(
        "parameters temp=7\nsetup options temp=125",
        ".step param temper list 27 125\n.step param x list {temp}",
    )?;
    for (index, ambient) in [27., 125.].into_iter().enumerate() {
        let deck = grid.point(index)?;
        assert_eq!(deck.parameters["temp"], 7.);
        assert_eq!(deck.parameters["x"], 7.);
        assert_eq!(deck.parameters["temper"], ambient);
        assert_eq!(deck.options["temp"], ambient.to_string());
    }
    let grid = template(
        "parameters temper=50",
        ".temp 27 77\n.step param x list {temper}",
    )?;
    assert_eq!(grid.point(1)?.parameters["x"], 50.);
    Ok(())
}

#[test]
fn spectre_declared_temper_is_independent_of_temperature() -> Result<()> {
    let template = |cards: &str| {
        let text = format!(
            "simulator lang=spectre\nparameters temper=50 reading=temper+1\n\
             setup options temp=40\nsimulator lang=spice\n{cards}"
        );
        crate::SpiceTemplate::spectre(
            &text,
            "example.scs".as_ref(),
            ".".as_ref(),
            &mut Default::default(),
        )
        .map(Option::unwrap)
    };
    let grid = template(".temp 27 77")?;
    assert_eq!(grid.point(1)?.parameters["reading"], 51.);
    let mut defaults = std::collections::BTreeMap::from([("temper".into(), "50".into())]);
    template(".temp 65")?.grid().bind_temperature(&mut defaults);
    assert_eq!(defaults["temper"], "50");
    assert_eq!(defaults["temp"], "65");
    let point = grid.point_with_parameters(0, &[("temper", -500.)])?;
    assert_eq!(point.options["temp"], "27");
    assert_eq!(point.parameters["reading"], -499.);
    let step = ".step param temper list -500 10";
    assert_eq!(template(step)?.point(1)?.options["temp"], "40");
    // Mixed Spectre decks apply both forms in source order.
    for (cards, expected) in [
        (".temp 65\n.options temp=55", 55.),
        (".options temp=55\n.temp 65", 65.),
    ] {
        let deck = template(cards)?.point(0)?;
        assert_eq!(deck.parameters["temp"], expected);
        assert_eq!(deck.options["temp"], expected.to_string());
    }
    let both = template(&format!(".temp 27 77\n{step}"))?;
    assert_eq!(both.grid().point_count(), 4);
    for (index, (temp, value)) in [(27., -500.), (27., 10.), (77., -500.), (77., 10.)]
        .into_iter()
        .enumerate()
    {
        let deck = both.point(index)?;
        assert_eq!(deck.parameters["temp"], temp);
        assert_eq!(deck.options["temp"], temp.to_string());
        assert_eq!(deck.parameters["reading"], value + 1.);
    }
    Ok(())
}

#[test]
fn temperature_rebinds_per_point_without_promoting_local_temper() -> Result<()> {
    let text = ".param reading={temper+1}\n.step param offset list 0 50\n\
                .options temp={27+offset}\nX1 a cell\n.subckt cell a\n\
                .param temper=9\nV1 a 0 {temper}\n.ends";
    let template = crate::SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
    for (deck, temp) in [
        (template.point(0)?, 27.),
        (template.point(1)?, 77.),
        (template.point_with_parameters(1, &[("temp", 125.)])?, 125.),
    ] {
        assert_eq!(deck.parameters["reading"], temp + 1.);
        assert_eq!(deck.options["temp"], temp.to_string());
        assert_eq!(deck.elements()[0].args, ["9"]);
    }
    let grid =
        |cards: &str| crate::SpiceTemplate::from_stream(cards.lines().map(|line| (line, None)));
    let sweep = grid(".step param temper list 27 77")?;
    assert!(!sweep.point(0)?.parameters.contains_key("temp"));
    assert_eq!(sweep.point(1)?.options["temp"], "77");
    assert!(grid(".step param temper list 27 77\n.temp 25 85").is_err());
    assert!(grid(".step param temper list 27 -273.15").is_err());
    Ok(())
}

#[test]
fn both_readers_accept_front_end_and_compatibility_options() -> Result<()> {
    // Include the CLI's configured options, bare flag and advisory names,
    // then the solver's bypass setting and inert SPICE compatibility options.
    let options = "wnflag=1 res2dw=0 post=2 accurate probe ingold=1 plotwinsize=0 maxord=2 \
        savecurrents=on temp=27 tnom=25 scale=1 reltol=1e-4 epsmin=1e-28 inilim=0 \
        abstol=1p vntol=1u gmin=1p rshunt=1e12 cshunt=0 defw=1u itl1=100 method=trap \
        errpreset=moderate trtol=7 chgtol=1e-14 switch=branch trannoise_fmax=1meg \
        trannoise_seed=1 trannoise_scale=1 trannoise_flicker=0 trannoise_ticer=off \
        parhier=local savecurrent klu parser warn acct noacct list node opts nopage \
        sparse itl4=10 numdgt=6 pivtol=1e-13 gminsteps=10 interp v_bypass=1e-6 \
        itl2=50 itl3=4 itl5=5000 itl6=10 pivrel=1e-3 srcsteps=10 nomod noinit noopiter maxwarns=5";
    let text = format!("* options\n.options {options}\nV1 in 0 1\nR1 in 0 1k");
    parse_netlist(&text)?;
    let deck = crate::parse_spice_str(&format!("{text}\n.tran 1n 2n"), None)?;
    for field in options.split_whitespace() {
        let name = field.split('=').next().unwrap();
        assert!(deck.options.contains_key(name), "missing {name}");
    }
    deck.transient_config()?;
    deck.builtin_builder()?.build()?;
    Ok(())
}

#[test]
fn both_readers_locate_unknown_options_and_duplicate_declarations() {
    for (cards, message) in [
        (
            "V1 in 0 1\n.options post RSERIES=10",
            "unknown .options name rseries",
        ),
        (
            "V1 in 0 1\n.option RelTolX",
            "unknown .options name reltolx",
        ),
        ("R1 a 0 1k\nr1 b 0 2k", "duplicate element r1"),
        ("C.r1 a 0 1p\nc.R1 b 0 2p", "duplicate capacitor c%2er1"),
        (
            ".model D1 d is=1p\n.model d1 d is=2p",
            "duplicate .model d1",
        ),
    ] {
        let text = format!("* title\n{cards}");
        for err in [
            parse_netlist(&text).map(|_| ()).unwrap_err(),
            crate::parse_spice_str(&text, None).unwrap_err(),
        ] {
            let err = err.to_string();
            assert!(err.contains(&format!("<input>:3: {message}")), "{err}");
            if message.starts_with("duplicate") {
                assert!(err.contains("first defined at <input>:2"), "{err}");
            }
        }
    }
}

#[test]
fn both_readers_reject_duplicate_model_keys_before_binding_values() {
    for (model, key) in [
        ("d is=1e-14 is=1e-10", "is"),
        ("D(IS=1p, n=1 is = 2p)", "is"),
        ("d (is=1p\n+ IS=2p)", "is"),
        ("r rsh=1 RSH=2", "rsh"),
        ("c (cj=1 CJ=1)", "cj"),
        ("l l=1m L=2m", "l"),
        ("npn bf=100 BF=50", "bf"),
        ("njf beta=1 BETA=2", "beta"),
        ("nmos(level=1 LEVEL=54)", "level"),
        ("sw ron=10 RON=20", "ron"),
        ("ltra len=1 LEN=2", "len"),
        ("native version=\"4.8.2\" VERSION=4", "version"),
        ("native gain={missing} GAIN 2", "gain"),
    ] {
        let text = format!("* unused model\n.model dev {model}\n.end");
        for err in [
            parse_netlist(&text).unwrap_err(),
            crate::parse_spice_str(&text, None).unwrap_err(),
        ] {
            assert_eq!(
                err.to_string(),
                format!("<input>:2: .model dev: duplicate model parameter {key}"),
                "{model}"
            );
        }
    }
}

#[test]
fn spice_slash_comments_end_before_continuations_and_preserve_quoted_text() -> Result<()> {
    let text = "* title\n.model dm d (is=1p// diode\n// skip\n+ n=1) // tail\nR1 x 0 1k// load";
    parse_netlist(text)?;
    crate::parse_spice_str(text, None)?
        .builtin_builder()?
        .build()?;
    let card = r#".model m native label="a//b" url="https://host/path" // header
+ file='dir//cell.inc'// file"#;
    for header in ["title", "simulator lang=spice"] {
        let deck = crate::parse_spice_str(&format!("{header}\n{card}"), None)?;
        assert_eq!(
            deck.models["m"].strings,
            [
                ("label".into(), "a//b".into()),
                ("url".into(), "https://host/path".into()),
                ("file".into(), "dir//cell.inc".into()),
            ]
        );
    }
    Ok(())
}

#[test]
fn spice_quoted_model_continuations_keep_the_following_parameter() -> Result<()> {
    for header in ["title", "simulator lang=spice"] {
        for comment in [";", "//"] {
            for opening in [
                "",
                " ; nominal",
                " // nominal",
                " ; don't fold",
                " // don't fold",
            ] {
                let text = format!(
                    "{header}
.param vth0=0.5 dvth=0.125
.model n nmos level=1 vto='vth0 +{opening}
+ dvth' {comment} corner shift
+ kp=100u"
                );
                let deck = crate::parse_spice_str(&text, None)?;
                let fields = &deck.models["n"].numeric;
                assert!(
                    fields.contains(&("vto".into(), 0.625)),
                    "{text}: {fields:?}"
                );
                assert!(fields.contains(&("kp".into(), 1e-4)), "{text}: {fields:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn bsim3_invalid_version_reports_the_evaluation_error() {
    for version in ["vers", "'vers+0.1'"] {
        let text = format!("title\n.model n nmos version={version} level=49");
        let error = crate::parse_spice_str(&text, None).unwrap_err().to_string();
        assert!(
            error.contains("MODEL_UNAVAILABLE: invalid BSIM3 version")
                && error.contains("undefined parameter vers"),
            "{error}"
        );
    }
}

#[test]
fn instance_parameters_read_the_caller_but_definitions_still_shadow_it() -> Result<()> {
    let text = "geometry
.param w=6u l=2u
.model n nmos level=1
.subckt cell d w=1u l=1u
M1 d d 0 0 n w=w l=l
.ends cell
X1 a cell W=w L=l
X2 b cell w=3u l=l";
    let deck = crate::parse_spice_str(text, None)?;
    assert_eq!(deck.elements().len(), 2);
    for (device, width) in deck.elements().iter().zip([6e-6, 3e-6]) {
        assert_eq!(device.args[2].parse::<f64>().unwrap(), width);
        assert_eq!(device.args[4].parse::<f64>().unwrap(), 2e-6);
    }
    for (source, reason) in [
        (
            text.replace("w=6u", "w=w"),
            "circular .param dependency at w",
        ),
        (text.replace("w=6u ", ""), "undefined parameter w"),
    ] {
        let error = crate::parse_spice_str(&source, None).unwrap_err();
        assert!(error.to_string().contains(reason), "{error}");
    }
    Ok(())
}

#[test]
fn compact_model_continuations_keep_comment_and_line_boundaries() -> Result<()> {
    let text = ".model dm d (is=1p $ diode\n* comment\n+ n=1)\nR1 x 0 1k $ load";
    parse_netlist(text)?;
    let err = parse_netlist(&format!("{text}\n+ 2k"))
        .unwrap_err()
        .to_string();
    assert!(err.contains("line 5: unexpected continuation"), "{err}");
    Ok(())
}

#[test]
fn spectre_model_duplicate_names_include_the_declaration() {
    for model in ["diode is=1p IS=2p", "diode (IS=1p is=2p)"] {
        let text = format!("simulator lang=spectre\nmodel dev {model}");
        let err = parse_netlist(&text).unwrap_err().to_string();
        assert_eq!(err, "<input>:2: model dev: duplicate parameter is");
    }
}

fn divider_voltage(mut c: Circuit, workers: usize) -> Result<f64> {
    c.set_osdi_workers(workers);
    let bias = c.operating_point(None, None, &Backend::Auto)?;
    Ok(bias[c.node("out").unwrap().0])
}

#[test]
fn quoted_continuations_end_before_physical_comments() -> Result<()> {
    for parameter in [
        ".param r='500 +\n+ 500' ; total",
        ".param r='500 + ; first\n+ 500'",
        ".param r='250 + // first\n* gap\n+ 250 +\n+ 500' ; r=1",
    ] {
        for title in ["* divider", "simulator lang=spice"] {
            let text = format!("{title}\n{parameter}\nV1 in 0 2\nR1 in out {{r}}\nR2 out 0 1k");
            let deck = crate::parse_spice_str(&text, None)?;
            for circuit in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
                assert!((divider_voltage(circuit, 1)? - 1.).abs() < 1e-12, "{text}");
            }
        }
    }
    let text =
        "* model\n.model rm r r='500 +\n+ 500' ; was r=2\nV1 in 0 2\nR1 in out rm\nR2 out 0 1k";
    let deck = crate::parse_spice_str(text, None)?;
    for circuit in [parse_netlist(text)?, deck.builtin_builder()?.build()?] {
        assert!((divider_voltage(circuit, 1)? - 1.).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn grouped_source_and_attached_numeric_dollar_comment() -> Result<()> {
    let text = "* divider\nV1 (in 0) DC(5)\nR1 in out 1k$load\nR2 out 0 1k";
    let deck = crate::parse_spice_str(text, None)?;
    for circuit in [parse_netlist(text)?, deck.builtin_builder()?.build()?] {
        assert!((divider_voltage(circuit, 1)? - 2.5).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn pat_binds_current_levels_and_keeps_bit_timing() -> Result<()> {
    let text = "* current pattern\n.param hi=2\nI1 0 out PAT({hi} 0 1 1 2 4 b101) m=3\nR1 out 0 1";
    let deck = crate::parse_spice_str(text, None)?;
    let wave = deck.elements()[0].pwl()?.unwrap();
    assert_eq!(
        [0., 4., 5., 6., 8.5, 9., 9.5].map(|t| wave.value(t)),
        [6., 6., 3., 0., 0., 3., 6.]
    );
    for circuit in [parse_netlist(text)?, deck.builtin_builder()?.build()?] {
        let x = circuit.dc(0., &Backend::Auto)?;
        assert_eq!(x[circuit.node("out").unwrap().0], 6.);
    }
    for invalid in ["b102", "b", "b101 extra"] {
        assert!(crate::parse_spice_str(&text.replace("b101", invalid), None).is_err());
    }
    Ok(())
}

#[test]
fn poly_and_pwl_calls_are_not_indexed_pins() -> Result<()> {
    for keyword in ["POLY", "pwl", "PwL"] {
        for &kind in b"eg" {
            let count = super::hierarchy::pin_limit(kind);
            for (prefix, start) in [("", 0), ("E1 ", 1)] {
                let read = |s| super::hierarchy::fields_with_pins(s, start..start + count);
                let joined = format!("{prefix}out 0 {keyword}(2) a 0 b 0 0 1 1");
                let spaced = joined.replace("(2)", " (2)");
                assert_eq!(read(&joined)?, read(&spaced)?);
            }
        }
    }
    Ok(())
}

#[test]
fn poly_dimension_spacing_builds_identical_e_and_g_sources() -> Result<()> {
    for (device, expected) in [("E1", 3.), ("G1", -3.)] {
        let mut reference = None;
        for keyword in ["POLY(2)", "POLY (2)", "pOlY(2)"] {
            let text = format!("* two controls\nVa a 0 1\nVb b 0 2\n{device} out 0 {keyword} a 0 b 0 0 1 1\nRload out 0 1");
            let deck = crate::parse_spice_str(&text, None)?;
            let element = &deck.elements()[2];
            assert_eq!(element.nodes, ["out", "0", "a", "0", "b", "0"]);
            for circuit in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
                assert!(circuit.node("poly").is_none() && circuit.node("poly(2)").is_none());
                let v = divider_voltage(circuit, 1)?;
                assert!((v - expected).abs() < 1e-10, "{text}: {v}");
                assert_eq!(*reference.get_or_insert(v.to_bits()), v.to_bits());
            }
        }
    }
    Ok(())
}

#[test]
fn extracted_names_and_comments_survive_both_readers() -> Result<()> {
    for body in [
        "R$1 in mid$1 500 // segment
C$1 mid$1 0 0.3f
R$2 mid$1 out 500// tap",
        ".subckt tap p // pins
// continued below
+ q params: mult=1
R$1 p mid$1 {1k/mult}
R$2 mid$1 q 500
.ends
X$1 in out tap mult=2",
        "R$1 in bit(3):1 500
R$2 bit(3):1 out 500
C$1 bit(3):1 0 0.3f",
    ] {
        let text = format!("* extracted divider\nV1 in 0 2\n{body}\nRload out 0 1k");
        let deck = crate::parse_spice_str(&text, None)?;
        for circuit in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
            assert!((divider_voltage(circuit, 1)? - 1.).abs() < 1e-12, "{body}");
        }
    }
    Ok(())
}

#[test]
fn indexed_pins_bind_through_grouped_calls_and_probes() -> Result<()> {
    let text = "* bit routing
V1 bus(4) 0 2
X1 (bus(4), out) tap
.subckt tap (d(1), q(2))
R1 d(1) q(2) 1k
.ends
Rload out 0 1k
.noise V(bus(4)) V1 lin 1 1k 1k";
    let deck = crate::parse_spice_str(text, None)?;
    assert_eq!(deck.noise.as_ref().unwrap().output.0, "bus(4)");
    assert!((divider_voltage(deck.builtin_builder()?.build()?, 1)? - 1.).abs() < 1e-12);
    let flat = "V1 bus(4) 0 2\nR1 bus(4) out 1k\nRload out 0 1k";
    assert!((divider_voltage(parse_netlist(flat)?, 1)? - 1.).abs() < 1e-12);
    for source in ["V1\n+ bus(4) 0 2", "I1 0\n+ bus(4) 1m"] {
        let pins = format!("* continued pin\n{source}\nR1 bus(4) out 1k\nRload out 0 1k");
        assert!(parse_netlist(&pins)?.node("bus(4)").is_some());
        let text = format!("{pins}\n.ic V(bus(4))=2\n.nodeset V(bus(4))=1");
        let deck = crate::parse_spice_str(&text, None)?;
        assert_eq!(deck.ic["bus(4)"], 2.);
        assert_eq!(deck.nodeset["bus(4)"], 1.);
        for circuit in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
            assert!(circuit.node("bus(4)").is_some());
            assert!((divider_voltage(circuit, 1)? - 1.).abs() < 1e-10);
        }
    }
    Ok(())
}

#[test]
fn micro_suffixes_are_numeric_only_in_both_readers() -> Result<()> {
    for (literal, ascii) in [
        ("10µ", "10u"),
        ("2.5µm", "2.5u"),
        ("4.7μF", "4.7u"),
        ("1e2μ", "1e2u"),
    ] {
        let circuit = |value| format!("* micro\nI1 0 out {value}\nR1 out 0 1");
        let expected = divider_voltage(parse_netlist(&circuit(ascii))?, 1)?;
        let text = circuit(literal);
        let deck = crate::parse_spice_str(&text, None)?;
        for c in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
            assert_eq!(
                divider_voltage(c, 1)?.to_bits(),
                expected.to_bits(),
                "{literal}"
            );
        }
    }
    let deck = crate::parse_spice_str("* names\nR1µ net1μ 10µ 1k\nC1 10µ 0 4.7μF", None)?;
    assert_eq!(deck.elements()[0].name, "r1µ");
    assert_eq!(deck.elements()[0].nodes, ["net1μ", "10µ"]);
    assert_eq!(
        super::SpiceTemplate::normalize_micro_suffixes("α1µ + n.μ + v(10µ) + 4.7μF")?,
        "α1µ + n.μ + v(10µ) + 4.7uF"
    );
    for literal in ["1Ω", "1kΩ", "1µΩ", "1μµ", "1uμ", "1µk", "1μk"] {
        let text = format!("* bad suffix\nI1 0 out {literal}\nR1 out 0 1");
        for (error, line) in [
            (
                crate::parse_spice_str(&text, None).unwrap_err(),
                "<input>:2",
            ),
            (parse_netlist(&text).err().unwrap(), "line 2"),
        ] {
            let message = error.to_string();
            assert!(
                message.contains(line) && message.contains("numeric suffix"),
                "{message}"
            );
        }
    }
    Ok(())
}

#[test]
fn inline_diode_uses_only_the_last_local_multiplier() -> Result<()> {
    for (card, copies) in [
        ("D1 a 0 m=2 is=1p vt=26m m=3", 3.),
        ("D1 a 0 M={missing} is=1p m=3 vt=26m", 3.),
        (
            ".subckt cell a\nD1 a 0 m=2 is=1p vt=26m m=3\n.ends\nX1 a cell m=4",
            12.,
        ),
    ] {
        let deck = crate::parse_spice_str(&format!("* diode\n{card}"), None)?;
        let diode = &deck.elements()[0];
        assert_eq!(diode.args, ["1p", "26m"]);
        assert_eq!(diode.multiplier, copies);
        let current = |c: Circuit| -> Result<f64> {
            let a = c.node("a").unwrap().0;
            let mut x = c.initial();
            x[a] = 0.45;
            Ok(c.dc_residual(0., &x)?[a])
        };
        let expected = current(parse_netlist(&format!("D1 a 0 1p 26m m={copies}"))?)?;
        assert_eq!(current(deck.builtin_builder()?.build()?)?, expected);
        assert_eq!(current(parse_netlist(card)?)?, expected);
    }
    Ok(())
}

#[test]
fn positional_diode_requires_both_is_and_vt() {
    for card in ["D1 a 0 1p", "D1 a 0 1p m=4"] {
        let err = crate::parse_spice_str(&format!("* diode\n{card}"), None)
            .unwrap_err()
            .to_string();
        assert!(err.contains("unknown model 1p"), "{err}");
        let err = parse_netlist(card).err().unwrap().to_string();
        assert!(err.contains("expected diode model or IS VT"), "{err}");
    }
}

#[test]
fn last_instance_multiplier_precedes_inherited_copies() -> Result<()> {
    for (upper, copies) in [
        ("R1 in out 1k m=2 M=3", 3.),
        ("R1 in out 1k M={missing} tc1=0 m=2 m=3", 3.),
        (
            ".subckt cell a b\nR1 a b 1k M=2 m=3\n.ends\nX1 in out cell m=2",
            6.,
        ),
        (
            ".param copies=5\n.subckt cell a b copies=1\nR1 a b 1k m=2\n.ends\n\
             X1 in out cell m={missing} copies=3 M={copies}",
            6.,
        ),
        (
            ".subckt cell a b params: m=1\nR1 a b 1k m={m}\n.ends\n\
             X1 in out cell params: M={missing} m=2 M=3",
            3.,
        ),
    ] {
        let text = format!("* divider\nV1 in 0 1\n{upper}\nR2 out 0 3k");
        let deck = crate::parse_spice_str(&text, None)?;
        for c in [parse_netlist(&text)?, deck.builtin_builder()?.build()?] {
            let out = divider_voltage(c, 1)?;
            assert!(
                (out - 3000. / (3000. + 1000. / copies)).abs() < 1e-14,
                "{out}"
            );
        }
    }
    Ok(())
}

#[test]
fn scoped_nominal_temperature_respects_model_and_instance_precedence() -> Result<()> {
    for (upper, nominal) in [
        ("R1 a b 1k tc1=.005", 60.),
        ("R1 a b rm", 25.),
        ("R1 a b rm\n.model rm r res=1k tc1=.005", 60.),
        ("R1 a b 1k tc1=.005 tnom=40", 40.),
        ("R1 a b rm\n.model rm r res=1k tc1=.005 tnom=30", 30.),
        (
            "R1 a b rm tnom=40\n.model rm r res=1k tc1=.005 tnom=30",
            40.,
        ),
    ] {
        for body in [
            format!("{upper}\n.options tnom=60"),
            format!(".option tnom=60\n{upper}"),
        ] {
            let text = format!(
                "V1 in 0 1\n.model rm r res=1k tc1=.005\n.subckt high a b\n{body}\n.ends\n\
                .subckt low a b\n.model rm r res=3k\nR1 a b rm\n.ends\n\
                X1 in out high\nX2 out 0 low\n.options temp=27 tnom=25"
            );
            let t = crate::SpiceTemplate::from_stream(text.lines().map(|s| (s, None)))?;
            let expected = 3000. / (3000. + 1000. * (1. + 0.005 * (27. - nominal)));
            let mut reference = None;
            for deck in [t.point(0)?, t.point_flat(0)?] {
                for workers in [1, 4, 8] {
                    let out = divider_voltage(deck.builtin_builder()?.build()?, workers)?;
                    assert!((out - expected).abs() < 1e-14, "{text}: {out}");
                    assert_eq!(*reference.get_or_insert(out.to_bits()), out.to_bits());
                }
            }
        }
    }
    Ok(())
}

#[test]
fn scalar_capacitors_use_local_tnom_unless_overridden() -> Result<()> {
    let c = parse_netlist(
        ".subckt cell a\nC1 a 0 1p tc1=.005\nC2 a 0 c=1p tc1=.005 tnom=40\n\
         .options tnom=60\n.ends\nX1 p cell\n.temp 27",
    )?;
    let caps = c.history_capacitors();
    assert_eq!(caps.len(), 2);
    for (cap, tnom) in caps.iter().zip([60., 40.]) {
        assert_eq!(cap.2, 1e-12 * (1. + 0.005 * (27. - tnom)));
    }
    Ok(())
}

#[test]
fn semiconductor_capacitors_use_local_tnom_unless_overridden() -> Result<()> {
    let text = ".model cm c cap=1p tc1=.005\n.model fixed c cap=1p tc1=.005 tnom=30\n\
        .model plate c cj=1 tc1=.005\n\
        .subckt cell p\n.model local c cap=1p tc1=.005\n\
        C1 p 0 cm\nC2 p 0 fixed\nC3 p 0 fixed tnom=40\nC4 p 0 local\n\
        C5 p 0 plate l=1u w=1u\nC6 p 0 plate l=1u w=1u tnom=40\n\
        .options tnom=60\n.ends\nX1 out cell\nC7 out 0 cm\n.options temp=27 tnom=25";
    let template = crate::SpiceTemplate::from_stream(text.lines().map(|s| (s, None)))?;
    for deck in [template.point(0)?, template.point_flat(0)?] {
        let c = deck.builtin_builder()?.build()?;
        // C7 and X1.C1 now share one redundant history stencil. Check
        // all seven physical values, including both copies of that stamp.
        let caps = c.fixed_capacitors();
        assert_eq!(caps.len(), 7);
        assert_eq!(c.history_capacitors().len(), 6);
        for (cap, tnom) in caps.iter().zip([25., 25., 30., 40., 60., 25., 40.]) {
            assert_eq!(cap.2, 1e-12 * (1. + 0.005 * (27. - tnom)));
        }
    }
    Ok(())
}

#[test]
fn diode_temperature_aliases_match_forward_and_breakdown_bias() -> Result<()> {
    let bias = |drive: &str, model: &str, temp: i32| -> Result<_> {
        let text = format!("* diode\nI1 {drive}\nD1 out 0 dm\n.model dm D({model})\n.temp {temp}");
        let deck = crate::parse_spice_str(&text, None)?;
        Ok([
            divider_voltage(parse_netlist(&text)?, 1)?,
            divider_voltage(deck.builtin_builder()?.build()?, 1)?,
        ])
    };
    let forward = |model: &str| bias("0 out 10m", model, 125);
    let series = forward("rs=5 TRS1=2m")?;
    assert_eq!(series, forward("rs=5 trs=2m")?);
    // At 10 mA, 5 ohms * 0.002/K * (125 - 27) K adds 9.8 mV.
    for (hot, base) in series.into_iter().zip(forward("rs=5")?) {
        assert!((hot - base - 0.0098).abs() < 1e-9);
    }

    // At I = IBV, ngspice-47 gives the same BV = -V(out) for both names.
    // TLEV=0 subtracts 1 mV/K, TLEV=1 subtracts 0.001/K times nominal BV.
    for (tlev, shift) in [(0, -0.098), (1, -0.490)] {
        let breakdown = |name: &str, temp| -> Result<_> {
            let model = format!("is=1e-20 bv=5 ibv=1m tnom=27 tlev={tlev} {name}=1m");
            Ok(bias("out 0 1m", &model, temp)?.map(|v| -v))
        };
        let nominal = breakdown("TBV1", 27)?;
        let hot = breakdown("TBV1", 125)?;
        assert_eq!(nominal, breakdown("tcv", 27)?);
        assert_eq!(hot, breakdown("tcv", 125)?);
        for (nominal, hot) in nominal.into_iter().zip(hot) {
            assert!((nominal - 5.).abs() < 1e-8, "nominal BV={nominal}");
            assert!((hot - nominal - shift).abs() < 1e-8, "TLEV={tlev} BV={hot}");
        }
    }
    for model in ["trs=2m TRS1=1m", "TBV1=1m tcv=2m"] {
        let err = forward(model).unwrap_err();
        assert!(
            err.to_string().contains("duplicate diode model parameter"),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn diode_defaults_follow_the_instance_or_the_named_models_declaration() -> Result<()> {
    let bias = |body: &str| {
        let text = format!("* diode\nV1 in 0 1\nR1 in out 1k\n{body}");
        let deck = crate::parse_spice_str(&text, None)?;
        divider_voltage(deck.builtin_builder()?.build()?, 1)
    };
    let local = |model: &str| {
        bias(&format!(
            ".model dm d\n.subckt cell p\nD1 p 0 {model}\n.options tnom=60\n.ends\nX1 out cell"
        ))
    };
    let inline = bias("D1 out 0\n.options tnom=60")?;
    let global = bias(".model dm d\nD1 out 0 dm")?;
    assert!((inline - global).abs() > 0.01);
    assert_eq!(local("")?.to_bits(), inline.to_bits());
    assert_eq!(local("dm")?.to_bits(), global.to_bits());
    Ok(())
}

#[test]
fn trap_retries_failed_ringing_probe_on_monostable() -> Result<()> {
    let deck = crate::parse_spice_str(
        "two-transistor monostable
         .model qn NPN(is=1e-15 bf=150 cje=4p cjc=2p tf=0.3n tr=20n)
         .model dt D(is=1e-12 cjo=4p)
         VP vp 0 5
         R1 vp c1 2.2k
         R2 vp c2 1k
         RB vp b2 68k
         CT c1 b2 10n
         RF c2 b1 10k
         CF c2 b1 10p
         Q1 c1 b1 0 qn
         Q2 c2 b2 0 qn
         VT t 0 PULSE(0 5 1m 1u 1u 10u 5m)
         CTR t x 1n
         RX x 0 10k
         DT x b1 dt
         .tran 5u 5m",
        None,
    )?;
    let run = |osdi_workers| -> Result<_> {
        let c = deck.builtin_builder()?.build()?;
        let out = c.node("c2").unwrap();
        let mut cfg = deck.transient_config()?;
        cfg.osdi_workers = osdi_workers;
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        let mut edges = Vec::new();
        while sim.time < 5e-3 {
            let (step, _) = sim.step(5e-3)?;
            let mut p = step.polynomial(out);
            p.c -= 1.;
            edges.extend(p.roots().into_iter().map(|u| step.time_at(u)));
        }
        assert_eq!(edges.len(), 2);
        let width = edges[1] - edges[0];
        assert!((width - 519.8e-6).abs() < 0.1e-6, "{width:e}");
        assert!(sim.stats.rejection_reasons.newton > 0);
        Ok((width.to_bits(), sim.trajectory_digest()))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn shunts_alone_store_charge_on_a_sine_divider() -> Result<()> {
    for cards in [".options cshunt=1n", "", "C1 in 0 1n\nC2 out 0 1n"] {
        let deck = crate::parse_spice_str(
            &format!(
                "divider\n{cards}\nV1 in 0 SIN(0 1 1meg)\nR1 in out 1k\nR2 out 0 1k\n.tran 1n 1u"
            ),
            None,
        )?;
        let run = |osdi_workers| -> Result<_> {
            let mut b = deck.builtin_builder()?;
            if cards.is_empty() {
                assert_eq!(b.add_cmin(1e-9), 2);
            }
            let c = b.build()?;
            // Algebraic print-grid projection must be disabled even at zero bias.
            assert!(c.has_storage());
            let out = c.node("out").unwrap();
            let mut cfg = deck.transient_config()?;
            cfg.osdi_workers = osdi_workers;
            let mut sim = Simulator::new(c, cfg, vec![], true)?;
            sim.advance(1e-6)?;
            // In microseconds, v' + 2v = sin(2πt), v(0) = 0.
            let w = std::f64::consts::TAU;
            let expected = w * ((-2_f64).exp() - 1.) / (4. + w * w);
            let v = sim.voltage(out);
            assert!((v - expected).abs() < 1e-6, "{cards} {v:e}");
            Ok((v.to_bits(), sim.trajectory_digest()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn spectre_mos1_cutoff_source_kick_is_passive() -> Result<()> {
    use crate::Method;
    let c = parse_netlist(
        "simulator lang=spectre
         VG (in 0) vsource dc=0 type=dc
         VD (vd 0) vsource dc=2 type=dc
         R1 (vd b) resistor r=5k
         R2 (in g) resistor r=1k
         RS (s 0) resistor r=300
         IK (0 s) isource type=pulse val0=0 val1=1u delay=10p rise=10p fall=10p width=100p
         M1 (b g s 0) nm w=30u l=1u
         model nm mos1 type=n vto=0.5 kp=200u lambda=0.05 tox=10n cgso=0.3n cgdo=0.3n gamma=0.4 phi=0.7",
    )?;
    let [drain, gate, source] = ["b", "g", "s"].map(|name| c.node(name).unwrap());
    let mut x = c.initial();
    x[drain.0] = 2.;
    x[gate.0] = 0.162;
    for cap in [c.ac_jacobians(0., &x)?.1, c.transient_jacobians(0., &x)?.1] {
        // The two overlap capacitors cancel for a common shift of d, g, s.
        // The remaining gate-to-bulk capacitance sets the determinant's sign.
        let cgb = [drain, gate, source]
            .map(|pin| cap.get(gate.0, pin.0))
            .iter()
            .sum::<f64>();
        assert!(cgb > 0., "{cgb:e}");
    }
    for method in [
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
        Method::TrBdf2,
    ] {
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method,
                osdi_workers,
                max_step: 1e-12,
                initial_step: 1e-14,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
            let mut peak = 0_f64;
            while sim.time < 1e-9 {
                sim.step(1e-9)?;
                peak = peak.max(sim.voltage(source).abs());
            }
            // The 1 µA pulse into 300 Ω is long enough to approach 0.3 mV.
            assert!((0.29e-3..=0.3e-3).contains(&peak), "{method:?} {peak:e}");
            assert!(sim.voltage(source).abs() < 1e-9);
            Ok((peak.to_bits(), sim.trajectory_digest()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn tunneling_current_and_slope_share_the_reverse_knee() -> Result<()> {
    for (area, copies) in [(1., 1.), (2., 3.)] {
        let c = parse_netlist(&format!(
            ".options gmin=0
             .model j d(is=1e-15 jtun=1e-7 ntun=20 ikr=1e-5 tt=2n)
             V1 a 0 -4 AC 1
             D1 a 0 j area={area} m={copies}"
        ))?;
        let branch = c.branch("v1").unwrap();
        let bias = c.dc(0., &Backend::Auto)?;
        let vt = 20. * VT;
        let raw = 1e-7 * (4. / vt).exp_m1();
        let s = (raw / 1e-5).sqrt();
        let expected = area * copies * raw / (1. + s);
        // The ordinary reverse leakage is below 1 fA per unit area.
        assert!((bias[branch.0] / expected - 1.).abs() < 1e-10, "{bias:?}");
        let charge = c.charges(&bias)?[c.node("a").unwrap().0];
        assert!((charge / (-2e-9 * expected) - 1.).abs() < 1e-10);
        let slope = area * copies * (raw + 1e-7) / vt * (1. + 0.5 * s) / (1. + s).powi(2);
        let ac = c.map_ac_frequencies(&[1.], None, 1, &Backend::Auto, |p| p.x[branch.0])?;
        assert!((ac[0].re / slope + 1.).abs() < 1e-10, "{ac:?}");
    }
    Ok(())
}

#[test]
fn tunneling_flicker_uses_the_combined_per_copy_current() -> Result<()> {
    for (area, pj, ikr) in [(1., 0., 1e-5), (0., 2., 0.), (1., 2., 0.)] {
        let c = parse_netlist(&format!(
            ".options gmin=0
             .model j d(is=0 jtun=1e-7 jtunsw=2e-7 ntun=20 ikr={ikr} kf=1e-9 af=1.5)
             V1 a 0 -4 AC 1
             D1 a 0 j area={area} pj={pj} m=3"
        ))?;
        let branch = c.branch("v1").unwrap();
        let raw = (area * 1e-7 + pj * 2e-7) * (4. / (20. * VT)).exp_m1();
        let current = if ikr > 0. {
            raw / (1. + (raw / ikr).sqrt())
        } else {
            raw
        };
        let shot = 2. * 1.602176634e-19 * current;
        let flicker = 1e-9 * current.powf(1.5);
        for point in c.noise_sweep(&[1., 10.], (branch, GROUND), "v1", &Backend::Auto)? {
            let expected = 3. * (shot + flicker / point.frequency_hz);
            assert!(
                (point.output_psd / expected - 1.).abs() < 1e-10,
                "{point:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn tunneling_limits_reverse_dc_seeds_and_newton_steps() -> Result<()> {
    let expected = -VT * (1e-3_f64 / 1e-15).ln_1p();
    for (density, area) in [("jtun", 1), ("jtunsw", 0)] {
        let c = parse_netlist(&format!(
            ".options gmin=0
             .model j d(is=0 {density}=1e-15 ntun=1)
             D1 a 0 j area={area} pj=1
             I1 a 0 1m
             .nodeset v(a)=-1e6"
        ))?;
        let v = c.dc(0., &Backend::Auto)?[c.node("a").unwrap().0];
        assert!((v - expected).abs() < 1e-9, "{density}: {v}");
    }
    Ok(())
}

#[test]
fn tunneling_retains_parameter_and_series_path_errors() {
    for (params, reason) in [
        ("jtun=-1p", "nonnegative"),
        ("jtunsw=-1p", "nonnegative"),
        ("jtun=1p ntun=0", "ntun positive"),
        ("jtun=1p rs=10 rsw=0", "separate RSW"),
        ("jtunsw=1p rsw=5", "separate RSW"),
    ] {
        let err = parse_netlist(&format!(".model j d({params})\nD1 a 0 j pj=1"))
            .unwrap_err()
            .to_string();
        assert!(err.contains(reason), "{params}: {err}");
    }
}

fn start(circuit: Circuit, uic: bool) -> Result<Simulator> {
    let config = Config {
        uic,
        ..Default::default()
    };
    Simulator::new(circuit, config, vec![], true)
}

#[test]
fn tline_ic_supplies_the_remote_wave_for_one_delay_only() -> Result<()> {
    let text = "* matched ports
        .subckt cable p q params: bias=2
        T1 p 0 q 0 IC={bias + 1},-20m,1,-40m F=50meg Z0=50
        .ends
        X1 a b cable m=2
        Ra a 0 25
        Rb b 0 25
        .tran 100p 10n UIC";
    let deck = crate::parse_spice_str(text, None)?;
    let c = deck.builtin_builder()?.build()?;
    let [a, b] = ["a", "b"].map(|name| c.node(name).unwrap());
    let dc = c.dc(0., &Backend::Auto)?;
    assert_eq!((dc[a.0], dc[b.0]), (0., 0.));
    let mut sim = Simulator::new(c, deck.transient_config()?, vec![], true)?;
    // Each matched load halves the opposite port's V + Z0 I.
    for (time, near, far) in [(0., -0.5, 1.), (4.9e-9, -0.5, 1.), (5.1e-9, 0., 0.)] {
        while sim.time < time {
            sim.step(time)?;
        }
        assert!((sim.voltage(a) - near).abs() < 1e-9, "{time}: {:?}", sim.x);
        assert!((sim.voltage(b) - far).abs() < 1e-9, "{time}: {:?}", sim.x);
    }
    Ok(())
}

#[test]
fn tline_ic_checks_all_four_fields_in_both_readers() -> Result<()> {
    for ic in ["1,2,3", "1,2,3,4,5", "1,2,{1/0},4", "1,2,3,4 ic=0,0,0,0"] {
        let text = format!("* line\nT1 a 0 b 0 z0=50 td=1n ic={ic}\nRa a 0 50\nRb b 0 50");
        let full = crate::parse_spice_str(&text, None).and_then(|d| d.builtin_builder()?.build());
        for result in [parse_netlist(&text), full] {
            let err = result.unwrap_err().to_string();
            assert!(err.to_ascii_lowercase().contains("ic"), "{ic}: {err}");
        }
    }
    Ok(())
}

#[test]
fn jfet_ic_leaves_dc_bias_and_ideal_sources_alone() -> Result<()> {
    for (bias, uic_d, uic_g) in [
        ("Vdd rail 0 3\nRd rail d 1k\nRg g 0 1k", 1.5, -1.),
        ("Vd d 0 1\nVg g 0 -0.5", 1., -0.5),
    ] {
        let make = |ic: &str| {
            parse_netlist(&format!(
                ".model channel njf(beta=1m cgd=3p cgs=5p)
                 {bias}
                 J1 d g 0 channel {ic}"
            ))
        };
        let plain = start(make("")?, false)?;
        let c = make("ic=1.5,-1")?;
        let seeded = start(c.clone(), false)?;
        assert_eq!(seeded.x, plain.x);
        assert!(seeded.circuit.dc_clamps().is_empty());
        let uic = start(c, true)?;
        for (node, expected) in [("d", uic_d), ("g", uic_g)] {
            let v = uic.voltage(uic.circuit.node(node).unwrap());
            assert!((v - expected).abs() < 1e-7, "{node}: {v}");
        }
    }
    Ok(())
}

#[test]
fn jfet_uic_initializes_both_gate_junctions_relative_to_a_driven_source() -> Result<()> {
    let c = parse_netlist(
        ".model channel njf(cgd=3n cgs=5n)
         Vs s 0 0.4
         Rd d s 1k
         Rg g s 1meg
         J1 d g s channel ic=0.3,-0.25",
    )?;
    let [d, g, s] = ["d", "g", "s"].map(|name| c.node(name).unwrap());
    let sim = start(c, true)?;
    assert!((sim.voltage(s) - 0.4).abs() < 1e-12);
    assert!((sim.voltage(d) - 0.7).abs() < 1e-7, "{:?}", sim.x);
    assert!((sim.voltage(g) - 0.15).abs() < 1e-7, "{:?}", sim.x);
    Ok(())
}

#[test]
fn jfet_ic_binds_only_intrinsic_charge_and_changes_the_prefix_key() -> Result<()> {
    let make = |ic| {
        parse_netlist(&format!(
            ".model channel pjf(rd=10 rs=20 cgd=3n cgs=5n)
             Vd d 0 -1
             Vg g 0 0.5
             C1 g 0 2n
             J1 d g 0 channel m=2 {ic}
             .ic v(g)=0.5"
        ))
    };
    let c = make("ic=-0.3,0.25")?;
    let q = c.initial_charge(&c.initial())?;
    // PJF depletion at reverse bias, PB=1 and M=2. The external
    // drain and the unrelated capacitor retain their own initial state.
    let qgd = 4. * 3e-9 * (1.55_f64.sqrt() - 1.);
    let qgs = 4. * 5e-9 * (1.25_f64.sqrt() - 1.);
    assert_eq!(q[c.node("d").unwrap().0], 0.);
    assert!((q[c.node("g").unwrap().0] - (1e-9 + qgd + qgs)).abs() < 1e-22);
    let mut junctions = c.jfet_ics();
    for expected in [qgd, qgs] {
        let (_, [gate, terminal], _) = junctions.next().unwrap();
        assert_eq!(gate, c.node("g").unwrap());
        assert!((q[terminal.0] + expected).abs() < 1e-22);
    }
    assert!(junctions.next().is_none());
    let key = |ic| {
        let sim = start(make(ic)?, false)?;
        PrefixCacheKey::compute(&sim, 0., &PrefixInputs::default())
    };
    assert_ne!(key("ic=-0.3,0.25")?, key("ic=-0.4,0.25")?);
    Ok(())
}

#[test]
fn current_switch_inherits_parallel_contacts_and_sense_current() -> Result<()> {
    let mut c = parse_netlist(
        ".model contact csw(ron=8 roff=4k it=1m ih=0.25m)
         .subckt leaf a
         W1 a 0 Vsense contact
         Vsense sense 0 0
         I1 0 sense 0.8m
         .ends
         X1 out leaf m=2
         Iload 0 out 1m",
    )?;
    let switch = c.switch_mut(0);
    assert_eq!((switch.ron, switch.roff), (4., 2000.));
    assert_eq!((switch.threshold, switch.hysteresis), (2e-3, 0.5e-3));
    // 1.6 mA is below the doubled turn-on threshold. Both copies stay off.
    let out = c.node("out").unwrap();
    let sim = start(c, false)?;
    assert!((sim.voltage(out) - 2.).abs() < 1e-12);
    Ok(())
}

#[test]
fn scalar_capacitor_copies_share_the_initial_voltage() -> Result<()> {
    let spectre = "simulator lang=spectre\nC1 (a 0) capacitor c=1n ic=0.25 m=4";
    let deck = crate::parse_spice_str(spectre, None)?;
    assert_eq!(deck.elements()[0].multiplier, 4.);
    for c in [
        deck.builtin_builder()?.build()?,
        parse_netlist("C1 a 0 1n ic=.25 m=4")?,
    ] {
        let a = c.node("a").unwrap().0;
        assert_eq!(c.linear_capacitance(a), Some(4e-9));
        assert_eq!(c.initial_charge(&c.initial())?[a], 1e-9);
    }
    Ok(())
}

#[test]
fn model_capacitor_ic_sets_branch_charge_in_both_readers() -> Result<()> {
    for instance in [
        "C1 a 0 plate m=2 ic=1",
        ".subckt cell p\nC1 p 0 plate ic=1\n.ends\nX1 a cell m=2",
    ] {
        let c = parse_netlist(&format!(
            ".model plate c(cap=1n)
             R1 a 0 1k
             Cref a 0 1n
             {instance}
             .ic v(a)=0.25"
        ))?;
        let a = c.node("a").unwrap();
        let sim = start(c.clone(), true)?;
        assert!((sim.voltage(a) - 0.75).abs() < 1e-12, "{:?}", sim.x);
        assert_eq!(c.capacitor_ics().len(), 1);
        assert_eq!(c.capacitor_ics()[0].ordinal, 1);
        let dc = start(c, false)?;
        assert_eq!(dc.voltage(a), 0.25);
    }
    Ok(())
}

#[test]
fn res2dw_counts_only_dl_and_dw_per_side_and_rejects_invalid_flags() -> Result<()> {
    for instance in [
        "R1 a 0 film l=10 w=6",
        ".subckt cell p\nR1 p 0 film l=10 w=6\n.ends\nX1 a cell",
    ] {
        for (option, expected) in [
            ("", 400.),
            (".option res2dw=0", 225.),
            (".options res2dw=1", 400.),
        ] {
            for (fields, r) in [
                ("dl=1 dw=2", expected),
                ("dlr=1 dw=2", expected),
                ("short=1 narrow=2", 400.),
            ] {
                let c = parse_netlist(&format!(
                    ".model film r(rsh=100 {fields})\n{instance}\nI1 0 a 1\n{option}"
                ))?;
                let v = c.dc(0., &Backend::Auto)?[c.node("a").unwrap().0];
                assert!((v - r).abs() < 1e-10, "{fields} {option}: {v}");
            }
        }
        for value in ["-1", "0.5", "2"] {
            let err = parse_netlist(&format!(
                ".model film r(rsh=100)\n{instance}\n.options res2dw={value}"
            ))
            .unwrap_err()
            .to_string();
            assert!(err.contains("res2dw") && err.contains("0 or 1"), "{err}");
        }
    }
    Ok(())
}

#[test]
fn dollar_suffix_depends_on_pin_position_across_continuations() -> Result<()> {
    for name in ["1$b", "10n$b", "n1$b"] {
        let deck = format!("* divider\nV1 in 0 1\nR1 in\n+ {name} 1k$load\nR2 {name} 0 1k");
        // The compact reader accepts a single physical resistor line.
        // The full SPICE reader also folds the continued pin list.
        for c in [
            parse_netlist(&deck.replace("\n+ ", " "))?,
            crate::parse_spice_str(&deck, None)?
                .builtin_builder()?
                .build()?,
        ] {
            let x = c.dc(0., &Backend::Auto)?;
            assert_eq!(x[c.node(name).unwrap().0], 0.5);
        }
    }
    Ok(())
}

#[test]
fn comma_separated_pins_distinguish_dollar_names_from_comments() {
    let mut comments = crate::SpiceComments::default();
    for (card, expected) in [
        ("R1 a , 1$b 1k", "R1 a , 1$b 1k"),
        ("R1 a,0 1k$load", "R1 a,0 1k"),
        ("R1 a,0,1k$load", "R1 a,0,1k"),
        ("R1 a ,", "R1 a ,"),
        ("+ 1$b 1k$load", "+ 1$b 1k"),
        ("R1 a,0", "R1 a,0"),
        ("+ 1k$load", "+ 1k"),
    ] {
        assert_eq!(comments.card(card, false), expected);
    }
}

#[test]
fn comma_separated_dollar_divider_binds_in_both_readers() -> Result<()> {
    let text = "* divider\nV1 a 0 1\nR1 a , 1$b 1k\nR2 1$b,0 1k$load";
    let deck = crate::parse_spice_str(text, None)?;
    for circuit in [parse_netlist(text)?, deck.builtin_builder()?.build()?] {
        let x = circuit.dc(0., &Backend::Auto)?;
        assert_eq!(x[circuit.node("1$b").unwrap().0], 0.5);
    }
    Ok(())
}
