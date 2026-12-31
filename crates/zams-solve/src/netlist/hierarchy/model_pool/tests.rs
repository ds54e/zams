use super::*;
use crate::{linear::Backend, parse_spice_str, Config, Simulator, SpiceTemplate};
use std::{collections::BTreeSet, fmt::Write, ptr, time::Instant};

fn allocations(deck: &SpiceDeck) -> usize {
    deck.models
        .values()
        .map(ptr::from_ref)
        .collect::<BTreeSet<_>>()
        .len()
}

fn array() -> String {
    let mut text = String::from(
        ".subckt nfet_01v8 d g s b l=160n w=1.1u shift=0\n\
         .option tnom=27\n\
         M0 d g s b sky_n l={l} w={w}\n",
    );
    for i in 0..16 {
        let lmin = 140 + (i / 4) * 50;
        let wmin = 500 + (i % 4) * 500;
        writeln!(
            text,
            ".model sky_n.{i} nmos lmin={lmin}n lmax={}n wmin={wmin}n wmax={}n \
            vth0={{0.45+{i}*0.002+shift}} {PARAMS}",
            lmin + 50,
            wmin + 500
        )
        .unwrap();
    }
    text.push_str(
        ".ends\nVdd dd 0 1.8\nVg gate 0 pwl(0 0.1 1n 1.4)\nRpull dd out 10\nCload out 0 2p\n",
    );
    for i in 0..1024 {
        writeln!(
            text,
            "X{i} out gate 0 0 nfet_01v8 l={}n w={}n",
            160 + i / 4 % 4 * 50,
            600 + i % 4 * 500
        )
        .unwrap();
    }
    text
}

const PARAMS: &str = "level=54 version=4.5 binunit=2 mobmod=0 capmod=2 igcmod=0 igbmod=0 \
    geomod=0 diomod=1 rdsmod=0 rbodymod=0 rgatemod=0 permod=1 acnqsmod=0 trnqsmod=0 \
    fnoimod=1 tnoimod=0 tempmod=0 toxe=4.148n toxm=4.148n dtox=0 epsrox=3.9 xj=150n \
    ngate=1e23 ndep=1.7e17 nsd=1e20 k1=.53 k2=-.0186";

fn waveform(deck: &SpiceDeck) -> Result<Vec<u64>> {
    let circuit = deck.builtin_builder()?.build()?;
    let output = circuit.node("out").unwrap();
    let mut trace = Vec::new();
    let mut record = |x: &[f64]| trace.extend(x.iter().map(|v| v.to_bits()));
    let dc = circuit.dc_sweep_values("vg", &[0.1, 0.5, 0.9, 1.4], &Backend::Auto)?;
    assert!(dc[0].x[output.0] > 1.7 && dc[3].x[output.0] < 0.3);
    for point in dc {
        record(&[point.value]);
        record(&point.x);
    }
    let cfg = Config {
        initial_step: 1e-10,
        max_step: 1e-10,
        adaptive: false,
        ..Default::default()
    };
    let mut sim = Simulator::new(circuit, cfg, vec![], true)?;
    while sim.time < 1e-9 {
        let (step, _) = sim.step(1e-9)?;
        record(&[step.start, step.middle, step.end]);
        record(&step.first);
        record(&step.stage);
        record(&step.last);
    }
    assert!(sim.voltage(output) < 0.3);
    Ok(trace)
}

#[test]
fn multibin_bsim4_savings_and_bitwise_dc_transient() -> Result<()> {
    let text = array();
    let template = SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
    // Hold order, packing and solver settings fixed. Disable only the model pool.
    let start = Instant::now();
    let reference = template.elaborate(template.grid(), 0, true, &[], None)?;
    let before = start.elapsed();
    let start = Instant::now();
    let deck = template.point(0)?;
    let after = start.elapsed();
    let total = 1024 * 16;
    assert_eq!(allocations(&reference), total);
    assert_eq!(deck.models.len(), total);
    assert_eq!(allocations(&deck), 16);
    assert!(reference.same_non_element_state(&deck));
    assert_eq!(deck.elements().len(), 1028);
    for (i, element) in deck.elements()[4..].iter().enumerate() {
        let original = &reference.elements()[4 + i];
        assert_eq!(element.name, original.name);
        assert_eq!(element.nodes, original.nodes);
        assert_eq!(element.args, original.args);
        assert_eq!(element.args[0], format!("x{i}.sky_n%2e{}", i % 16));
    }
    let expected = waveform(&reference)?;
    let actual = waveform(&deck)?;
    assert_eq!(actual, expected);
    // Measured with the same array() and waveform() on 5b1ecf1dd, before
    // either elaboration path used the declaration parser or literal folding.
    let hash = actual.iter().fold(crate::FNV_OFFSET, |h, word| {
        crate::fnv1a(h, &word.to_le_bytes())
    });
    assert_eq!(actual.len(), 222);
    assert_eq!(hash, 0x7af3_22b4_64fa_a5e1);
    eprintln!(
        "BSIM4 1024 x 16: {total}/{total} -> 16/{total} cards, {before:?} -> {after:?} ({:.2}x), {} identical DC/TRAN words, FNV-1a {hash:#018x}",
        before.as_secs_f64() / after.as_secs_f64(), actual.len()
    );
    Ok(())
}

#[test]
fn folded_literals_and_model_expressions_match_scope_bits() -> Result<()> {
    let scope = Instance::default();
    for text in [
        "-0.0",
        "+0",
        "1.0000000000000002",
        "5e-324",
        "3.0mil",
        "-1.7u",
        "{.45+3*0.002}",
    ] {
        let expected = scope.num(text)?.to_bits();
        assert_eq!(
            super::super::value(text, &scope.values)?.to_bits(),
            expected
        );
        let mut tainted = false;
        let actual = match Input::parse("vth0", text.into()) {
            Input::Literal(bits) => f64::from_bits(bits),
            Input::Expression(expr) => model_value(&expr, &scope.values, &mut tainted)?,
        };
        assert_eq!(actual.to_bits(), expected, "{text}");
        assert!(!tainted);
    }
    Ok(())
}

#[test]
fn shared_model_syntax_retains_lexical_readers_bounds_and_origins() -> Result<()> {
    let text = ".subckt a d k=1
        .model n.0 nmos level=49 version=3.20 lmin=0 lmax=1 wmin=0 wmax=1 vth0={k} nch=0001.20
        .ends
        .subckt b d k=2
        .model n.0 nmos level=49 version=3.20 lmin=0 lmax=2 wmin=0 wmax=1 vth0={k} nch=0001.20
        .ends
        Xa d a
        Xb d b";
    let template = SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
    let params = |name: &str| &template.root.children[name].models[0].params;
    assert!(Arc::ptr_eq(params("a"), params("b")));
    let deck = template.point(0)?;
    for (name, value, line) in [("xa.n%2e0", 1., 3), ("xb.n%2e0", 2., 6)] {
        assert_eq!(deck.models[name].value("vth0"), Some(value));
        assert_eq!(deck.models[name].strings[1].1, "0001.20");
        assert_eq!(deck.model_origins[name].line, line);
        assert_eq!(deck.model_bin_bounds[name][1], value);
        assert_eq!(super::super::value("k", &deck.model_scopes[name])?, value);
    }
    Ok(())
}

#[test]
fn signed_zero_survives_post_eval_interning() -> Result<()> {
    let deck = parse_spice_str(
        "signed zeros
         .subckt cell d shift=0
         .model n nmos level=54 vth0={shift}
         .ends
         Xa d cell shift=-0.0
         Xb d cell shift=+0.0
         Xc d cell shift={-1*0}",
        None,
    )?;
    let a = &deck.models["xa.n"];
    let b = &deck.models["xb.n"];
    assert_eq!(a.value("vth0").unwrap().to_bits(), (-0.0f64).to_bits());
    assert_eq!(b.value("vth0").unwrap().to_bits(), 0.0f64.to_bits());
    assert!(!ptr::eq(a, b));
    assert!(ptr::eq(a, &deck.models["xc.n"]));
    Ok(())
}

#[test]
fn altermod_detaches_one_qualified_alias_and_restamps_only_its_load() -> Result<()> {
    let mut deck = parse_spice_str(
        "independent loads
         .subckt load p
         .model film r r=1k
         R1 p 0 film
         .ends
         Xa a load
         Xb b load
         Ia 0 a 1m
         Ib 0 b 1m",
        None,
    )?;
    let solve = |deck: &SpiceDeck| -> Result<_> {
        let c = deck.builtin_builder()?.build()?;
        let dc = c.dc(0., &Backend::Auto)?;
        Ok(["a", "b"].map(|name| dc[c.node(name).unwrap().0].to_bits()))
    };
    let before = solve(&deck)?;
    let original = deck.clone();
    assert!(ptr::eq(&deck.models["xa.film"], &deck.models["xb.film"]));
    assert!(deck.mutate_model("film", |_| unreachable!()).is_err());
    deck.mutate_model("xa.film", |target| {
        target
            .numeric
            .iter_mut()
            .find(|(k, _)| k == "res")
            .unwrap()
            .1 = 2000.;
    })?;
    let after = solve(&deck)?;
    assert_ne!(before[0], after[0]);
    assert_eq!(before[1], after[1]);
    assert_eq!(before, solve(&original)?);
    assert_eq!(
        deck.models["xb.film"].value("res").unwrap().to_bits(),
        1000f64.to_bits()
    );
    assert!(ptr::eq(
        &deck.models["xb.film"],
        &original.models["xa.film"]
    ));
    assert_eq!(allocations(&deck), 2);
    Ok(())
}

#[test]
fn nominal_draws_and_deferred_inputs_remain_private_even_at_equal_bits() -> Result<()> {
    let deck = parse_spice_str(
        "nominal mismatch
         .param sw_stat_mismatch=0 temper=27 hertz=1k mc_offset=.5
         .param gauss=.5 aunif=.5 unif=.5
         .subckt cell d arg=0
         .param via={arg+0} sampled={aGauss(.5,.1,3)} freq={hertz/2000}
         .model a nmos level=54 vth0={AGAUSS(.5,.1,3)}
         .model b nmos level=54 vth0={Unif}
         .model c nmos level=54 vth0={aunif}
         .model d nmos level=54 vth0={gauss}
         .model e nmos level=54 vth0={TemPer/54}
         .model f nmos level=54 vth0={freq}
         .model g nmos level=54 vth0={sampled}
         .model h nmos level=54 vth0={via}
         .model j nmos level=54 vth0={mc_offset}
         .model bin.1 nmos level=54 vth0=.5 lmin=0 lmax={temper} wmin=0 wmax=1
         .model fixed nmos level=54 vth0=.5
         .ends
         Xa d cell arg={agauss(.5,.1,3)}
         Xb d cell arg={MC_offset}",
        None,
    )?;
    assert_eq!(deck.models.len(), 22);
    assert!(ptr::eq(&deck.models["xa.fixed"], &deck.models["xb.fixed"]));
    assert_eq!(allocations(&deck), 21);
    for card in deck.models.values() {
        assert!(numeric(card).eq(numeric(&deck.models["xa.fixed"])));
    }
    Ok(())
}

#[test]
fn sweep_origins_follow_the_selected_model_and_tnom_inputs() -> Result<()> {
    let text = ".param sw_stat_mismatch=0 draw={agauss(.5,.1,3)} mc_deg=27
        .step param bias list .5 {draw} {agauss(.5,.1,3)}
        .temp 27 {mc_deg}
        .param shift={bias*1}
        .subckt cell p
        .option tnom={temp}
        .model n nmos level=54 vth0={shift}
        .ends
        Xa a cell
        Xb b cell";
    let template = SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
    // All six points have identical bits. Only the two literal coordinates
    // together allow interning, including when both are explicitly replaced.
    for i in 0..6 {
        let deck = template.point(i)?;
        assert_eq!(deck.models["xa.n"].value("vth0"), Some(0.5));
        assert_eq!(deck.osdi_tnom["xa.n"], 27.);
        assert_eq!(allocations(&deck), if i == 0 { 1 } else { 2 }, "point {i}");
    }
    let overridden = template.point_with_parameters(3, &[("bias", 0.5), ("temp", 27.)])?;
    assert_eq!(allocations(&overridden), 1);
    Ok(())
}

#[test]
fn lexical_tnom_bin_bounds_and_strings_participate_in_identity() -> Result<()> {
    let text = ".param temper=27
        .subckt cell d t=27 edge=1
        .option tnom={t}
        .model a.1 nmos level=54 version=4.8.2 lmin=0 lmax={edge} wmin=0 wmax=1
        .model b.1 nmos level=54 version=4.8.2 lmin=0 lmax=1 wmin=0 wmax=1
        .model c.1 nmos level=54 version=4.8.1 lmin=0 lmax=1 wmin=0 wmax=1
        .ends
        Xa d cell
        Xb d cell edge=2
        Xc d cell t=28
        Xd d cell t={temper}
        Xe d cell t={temper}";
    let template = SpiceTemplate::from_stream(text.lines().map(|line| (line, None)))?;
    for deck in [template.point(0)?, template.point_flat(0)?] {
        let same = |a: &str, b: &str| ptr::eq(&deck.models[a], &deck.models[b]);
        assert!(same("xa.a%2e1", "xa.b%2e1"));
        assert!(same("xa.a%2e1", "xb.b%2e1"));
        assert!(!same("xa.a%2e1", "xb.a%2e1"));
        assert!(!same("xa.a%2e1", "xa.c%2e1"));
        assert!(!same("xa.a%2e1", "xc.a%2e1"));
        assert!(!same("xd.a%2e1", "xe.a%2e1"));
        assert_eq!(deck.osdi_tnom["xc.a%2e1"], 28.);
    }
    Ok(())
}

#[test]
fn bucket_collision_requires_full_bitwise_equality() {
    let card = ModelCard {
        model_type: "nmos".into(),
        numeric: vec![("level".into(), 54.), ("vth0".into(), 0.)],
        strings: vec![("version".into(), "4.8.2".into())],
    };
    let context = Context {
        tnom: None,
        bounds: None,
    };
    let mut pool = ModelPool::default();
    let hash = ModelPool::fingerprint(&card, context);
    // Seed this bucket with a non-match that even ordinary f64 equality
    // would accept. The subsequent lookup must also find the second entry.
    let mut collision = card.clone();
    collision.numeric[1].1 = -0.;
    let collision = Arc::new(collision);
    pool.buckets.insert(
        hash,
        vec![Canonical {
            context,
            card: collision.clone(),
        }],
    );
    let first = pool.intern(card.clone(), context);
    assert!(!Arc::ptr_eq(&first, &collision));
    assert!(Arc::ptr_eq(&first, &pool.intern(card, context)));
}
