//! Transient initial DC clamps and charge-based UIC starts.
use super::*;
use crate::{parse_netlist, parse_spice_str, CircuitBuilder, Mos1, MosType, Source, GROUND};

fn startup_error(c: Circuit, dc: bool) -> String {
    Simulator::new(c, Config::default(), vec![], dc)
        .expect_err("invalid startup was accepted")
        .to_string()
}

#[test]
fn rc_uses_initial_voltage_and_releases_algebraic_nodes() -> Result<()> {
    for suffix in ["", " UIC"] {
        let deck = parse_spice_str(
            &format!(
                "RC startup
Vref 0 rail -1
R1 rail out 1k
C1 out 0 1p
R2 aux 0 1k
C2 aux 0 0
.ic V(rail)=1 V(out)=0.25 V(aux)=0.75
.tran 10p 1n{suffix}"
            ),
            None,
        )?;
        // Only built-in linear elements.
        let c = unsafe { deck.build_circuit()? };
        assert!(c
            .structural_singularity(crate::ConstraintAnalysis::InitialDc)
            .is_none());
        let [rail, out, aux] = ["rail", "out", "aux"].map(|name| c.node(name).unwrap());
        let source = c.branch("vref").unwrap();
        let mut sim = Simulator::new(c, deck.transient_config()?, vec![], true)?;
        assert_eq!(sim.at_initial_dc(), suffix.is_empty());
        assert_eq!(sim.voltage(rail), 1.);
        assert!((sim.voltage(source) - 0.75e-3).abs() < 1e-15);
        assert_eq!(sim.voltage(out), 0.25);
        assert_eq!(sim.voltage(aux), if suffix.is_empty() { 0.75 } else { 0. });
        assert_eq!(sim.accepted_charge()[aux.0], 0.);
        sim.advance(1e-9)?;
        assert_eq!(sim.voltage(aux), 0.);
        assert!((sim.voltage(out) - (1. - 0.75 * (-1_f64).exp())).abs() < 1e-4);
    }
    Ok(())
}

#[test]
fn source_conflict_names_both_laws_and_uic_uses_waveform_at_zero() -> Result<()> {
    let deck = parse_spice_str(
        "IC conflict
Vbias 0 rail DC -2 PWL(0 -1 1n -1)
C1 rail 0 2p
.ic v(rail)=0.5",
        None,
    )?;
    // Only built-in linear elements.
    let c = unsafe { deck.build_circuit()? };
    let rail = c.node("rail").unwrap();
    assert_eq!(c.dc(0., &Backend::Auto)?[rail.0], 2.);
    let msg = startup_error(c.clone(), true);
    assert_eq!(msg, startup_error(c.clone(), true));
    for label in [
        "ideal constraint conflict",
        "vbias",
        "initial condition rail",
        "<input>:2",
        "<input>:4",
    ] {
        assert!(msg.contains(label), "{msg}");
    }
    assert!(!msg.contains("singular"), "{msg}");
    for backend in [Backend::Auto, Backend::Sparse] {
        let sim = Simulator::new(
            c.clone(),
            Config {
                backend,
                ..Default::default()
            },
            vec![],
            false,
        )?;
        assert_eq!(sim.voltage(rail), 1.);
        assert_eq!(sim.accepted_charge()[rail.0], 2e-12);
    }
    Ok(())
}

#[test]
fn floating_source_keeps_one_independent_clamp() -> Result<()> {
    let make = |v| {
        parse_netlist(&format!(
            "Vdiff a b 1\nR1 a 0 1k\nR2 b 0 1k\n.ic v(a)=3 v(b)={v}"
        ))
    };
    let c = make(2)?;
    let [a, b] = ["a", "b"].map(|name| c.node(name).unwrap());
    let sim = Simulator::new(c, Config::default(), vec![], true)?;
    assert_eq!((sim.voltage(a), sim.voltage(b)), (3., 2.));
    assert_eq!(sim.circuit.dc_clamps(), &[a]);
    let msg = startup_error(make(1)?, true);
    assert!(
        msg.contains("vdiff") && msg.contains("initial condition b"),
        "{msg}"
    );
    Ok(())
}

#[test]
fn cmos_ring_starts_from_asymmetric_ic() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let dd = b.node("vdd");
    b.voltage(dd, GROUND, Source::Dc(1.2));
    // The asymmetric output ICs describe a ring with its supply already on.
    b.ic(dd, 1.2);
    let nodes = ["a", "b", "c"].map(|name| b.node(name));
    for (i, &output) in nodes.iter().enumerate() {
        let input = nodes[(i + 2) % 3];
        b.mos1(Mos1::new(MosType::Nmos, output, input, GROUND, GROUND));
        b.mos1(Mos1::new(MosType::Pmos, output, input, dd, dd));
        b.capacitor(output, GROUND, 10e-15);
        b.spice_ic(output, if i == 0 { 1.2 } else { 0. });
    }
    let c = b.build()?;
    for dc in [true, false] {
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                adaptive: false,
                initial_step: 1e-12,
                max_step: 1e-12,
                ..Default::default()
            },
            vec![],
            dc,
        )?;
        assert!((sim.voltage(dd) - 1.2).abs() < 1e-12);
        assert!((sim.voltage(nodes[0]) - 1.2).abs() < 1e-12);
        assert!(sim.voltage(nodes[2]).abs() < 1e-12);
        let mut low = false;
        let mut high_again = false;
        while sim.time < 2e-9 {
            sim.step(2e-9)?;
            assert!(sim
                .x
                .iter()
                .chain(sim.accepted_charge())
                .chain(sim.accepted_qdot())
                .all(|x| x.is_finite()));
            low |= sim.voltage(nodes[0]) < 0.3;
            high_again |= low && sim.voltage(nodes[0]) > 0.9;
            if high_again {
                break;
            }
        }
        assert!(high_again, "no full swing for dc={dc}");
    }
    Ok(())
}

#[test]
fn invalid_seeds_are_rejected_before_solving() {
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.ic(out, value);
        b.ic(out, 0.);
        let msg = b.build().unwrap_err().to_string();
        assert!(
            msg.contains("non-finite initial condition for out"),
            "{msg}"
        );
        let cards = format!("R1 out 0 1k\n.ic V(out)={value}");
        for msg in [
            parse_netlist(&cards).unwrap_err().to_string(),
            parse_spice_str(&format!("bad IC\n{cards}"), None)
                .unwrap_err()
                .to_string(),
        ] {
            assert!(msg.contains("non-finite") && msg.contains("out"), "{msg}");
        }
    }
    for bad in [GROUND, Node(99)] {
        let mut b = CircuitBuilder::new();
        b.ic(bad, 1.);
        assert!(b.build().is_err());
    }
    let cards = "R1 a 0 1k\n.ic v(a)=1 V(A)=2";
    assert!(parse_netlist(cards)
        .unwrap_err()
        .to_string()
        .contains("conflicting initial conditions"));
    assert!(parse_spice_str(&format!("duplicate\n{cards}"), None)
        .unwrap_err()
        .to_string()
        .contains("conflicting initial conditions"));
}

#[test]
fn empty_node_is_diagnosed_even_when_the_dc_clamp_would_hide_it() -> Result<()> {
    // An unrelated diode reserves temporary gmin diagonals for nonlinear DC.
    for extra in ["", "D1 a 0 1e-14 0.026"] {
        let c = parse_netlist(&format!("C1 orphan 0 0\n.ic v(orphan)=1\n{extra}"))?;
        for dc in [true, false] {
            let msg = startup_error(c.clone(), dc);
            assert!(
                msg.contains("orphan") && msg.contains("no capacitance or algebraic equation"),
                "{msg}"
            );
        }
    }
    Ok(())
}

#[test]
fn non_finite_jump_inputs_cannot_hide_on_an_algebraic_node() -> Result<()> {
    let c = parse_netlist("R1 a 0 1k")?;
    for v in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
        assert!(c
            .solve_consistent_ic_at_jump(0., &[v], &Backend::Auto)
            .is_err());
        assert!(c.jump_with_charge(0., &[0.], &[v], &Backend::Auto).is_err());
    }
    Ok(())
}

#[test]
fn overflowing_capacitor_seed_leaves_no_stamp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, n] = ["p", "n"].map(|name| b.node(name));
    b.ic(n, f64::MAX);
    assert!(b.capacitor_ic(p, n, 1., f64::MAX).is_err());
    let c = b.build()?;
    assert_eq!(c.initial(), [0., f64::MAX]);
    assert_eq!(c.charges(&c.initial())?, [0., 0.]);
    Ok(())
}

#[test]
fn uic_keeps_a_floating_capacitors_voltage_when_one_plate_is_driven() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [signal, reference] = ["signal", "ref"].map(|name| b.node(name));
    b.voltage(reference, GROUND, Source::Dc(1.));
    b.capacitor_ic(signal, reference, 1e-12, 0.25)?;
    b.resistor(signal, reference, 1e3);
    let sim = Simulator::new(b.build()?, Config::default(), vec![], false)?;
    assert_eq!(sim.voltage(reference), 1.);
    assert!((sim.voltage(signal) - 1.25).abs() < 1e-14);
    Ok(())
}

fn uic_start(c: Circuit) -> Result<Simulator> {
    let run = |osdi_workers| {
        let config = Config {
            uic: true,
            osdi_workers,
            ..Default::default()
        };
        Simulator::new(c.clone(), config, vec![], true)
    };
    let serial = run(1)?;
    let parallel = run(20)?;
    let bits = |sim: &Simulator| {
        sim.x
            .iter()
            .chain(sim.accepted_charge())
            .chain(sim.accepted_qdot())
            .map(|v| v.to_bits())
            .collect::<Vec<_>>()
    };
    assert_eq!(bits(&serial), bits(&parallel));
    Ok(serial)
}

#[test]
fn issue_1578_uic_preserves_zero_lead_current_with_series_resistance() -> Result<()> {
    for (stage, out, expected) in [
        (
            "Rd v d 1k\nM1 d v s s nm\n.model nm NMOS(VTO=1 KP=1m RS=0.1)",
            "d",
            1.127417,
        ),
        (
            "Rc v c 1k\nRb v b 10k\nQ1 c b s nm\n.model nm NPN(BF=100 RE=0.1)",
            "c",
            0.071646,
        ),
    ] {
        let c = parse_netlist(&format!("V1 v 0 5\n{stage}\nLs s 0 10n"))?;
        let node = c.node(out).unwrap();
        let lead = c.branch("ls").unwrap();
        let config = Config {
            uic: true,
            method: Method::SpiceTrap,
            max_step: 1e-6,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], false)?;
        assert!(sim.voltage(lead).abs() < 1e-12);
        sim.advance(90e-6)?;
        assert!((sim.voltage(node) - expected).abs() < 2e-6);
    }
    Ok(())
}

#[test]
fn uic_source_step_splits_across_uncharged_capacitive_divider() -> Result<()> {
    let c = parse_netlist("V1 a 0 1\nC1 a b 1p\nC2 b 0 1p")?;
    let [a, b] = ["a", "b"].map(|name| c.node(name).unwrap());
    let sim = uic_start(c)?;
    assert_eq!(sim.voltage(a), 1.);
    assert_eq!(sim.voltage(b), 0.5);
    assert_eq!(sim.accepted_charge()[b.0], 0.);
    Ok(())
}

#[test]
fn uic_samples_nonlinear_capacitor_before_the_source_step() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    let [a, b] = ["a", "b"].map(|name| builder.node(name));
    builder.voltage(a, GROUND, Source::Dc(1.));
    builder.nonlinear_capacitor(crate::NonlinearCapacitor::new(b, a, 1e-12, 1e-12));
    builder.capacitor(b, GROUND, 1e-12);
    let sim = uic_start(builder.build()?)?;
    // In pC, Q_b = v + (v - 1) + (v - 1)^3 has a unique zero.
    let v = sim.voltage(b);
    assert_eq!(sim.voltage(a), 1.);
    assert!((2. * v - 1. + (v - 1.).powi(3)).abs() < 1e-13, "{v}");
    assert!(sim.accepted_charge()[b.0].abs() < 1e-25);
    Ok(())
}

#[test]
fn uic_source_step_reaches_divider_through_ammeter() -> Result<()> {
    let c = parse_netlist("V1 raw 0 1\nVsense raw a 0\nC1 a b 1p\nC2 b 0 1p")?;
    let [raw, a, b] = ["raw", "a", "b"].map(|name| c.node(name).unwrap());
    let sim = uic_start(c)?;
    assert_eq!(sim.voltage(raw), 1.);
    assert_eq!(sim.voltage(a), 1.);
    assert_eq!(sim.voltage(b), 0.5);
    assert_eq!(sim.accepted_charge()[b.0], 0.);
    Ok(())
}

#[test]
fn uic_floating_voltage_source_conserves_total_charge() -> Result<()> {
    let c = parse_netlist("Vdiff a b 1\nC1 a 0 1p\nC2 b 0 1p")?;
    let [a, b] = ["a", "b"].map(|name| c.node(name).unwrap());
    let sim = uic_start(c)?;
    assert_eq!((sim.voltage(a), sim.voltage(b)), (0.5, -0.5));
    assert_eq!(sim.accepted_charge()[a.0] + sim.accepted_charge()[b.0], 0.);
    Ok(())
}

#[test]
fn uic_floating_source_chain_preserves_nonzero_nonlinear_charge() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    let [a, mid, b] = ["a", "mid", "b"].map(|name| builder.node(name));
    builder.voltage(a, mid, Source::Dc(1.));
    builder.voltage(mid, b, Source::Dc(0.));
    builder.nonlinear_capacitor(crate::NonlinearCapacitor::new(a, GROUND, 1e-12, 1e-12));
    builder.capacitor(b, GROUND, 1e-12);
    builder.ic(b, 0.25);
    let sim = uic_start(builder.build()?)?;
    let va = sim.voltage(a);
    let vb = sim.voltage(b);
    assert!((va - vb - 1.).abs() < 1e-13);
    assert!((va + va.powi(3) + vb - 0.25).abs() < 1e-13);
    Ok(())
}

#[test]
fn uic_preserves_capacitor_ic_with_grounded_cap_on_driven_reference() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [signal, reference] = ["signal", "ref"].map(|name| b.node(name));
    b.voltage(reference, GROUND, Source::Dc(1.));
    b.capacitor(reference, GROUND, 1e-12);
    b.capacitor_ic(signal, reference, 1e-12, 0.25)?;
    let sim = uic_start(b.build()?)?;
    assert_eq!(sim.voltage(reference), 1.);
    assert_eq!(sim.voltage(signal), 1.25);
    assert_eq!(sim.voltage(signal) - sim.voltage(reference), 0.25);
    Ok(())
}

#[test]
fn meyer_partition_and_history_use_the_same_device_seed() -> Result<()> {
    use crate::{DeviceEval, EvalFlags, EvalPoint, LocalStamp};

    struct GateSeed(Node);
    impl DeviceEval for GateSeed {
        fn nodes(&self) -> &[Node] {
            std::slice::from_ref(&self.0)
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn seed_uic(&self, state: &mut [f64]) {
            let Node(gate) = self.0;
            state[gate] = 1.;
        }
        fn evaluate(&self, _: &EvalPoint<'_>, _: &mut LocalStamp) -> EvalFlags {
            EvalFlags::default()
        }
    }

    let run = |device_seed| -> Result<f64> {
        let mut b = CircuitBuilder::new();
        let [d, g, s] = ["d", "g", "s"].map(|name| b.node(name));
        b.voltage(d, GROUND, Source::Dc(3.));
        b.voltage(g, GROUND, Source::Dc(2.));
        b.capacitor(s, GROUND, 50e-15);
        b.resistor(s, GROUND, 1e4);
        if device_seed {
            b.device(Box::new(GateSeed(g)));
        } else {
            b.ic(g, 1.);
        }
        let mut mos = Mos1::new(MosType::Nmos, d, g, s, GROUND);
        let gate = mos.stamp_meyer(&mut b, 27., Default::default())?;
        b.named_mos1_at("m1", mos, 27., Some(gate), 0, [0; 2]);
        let mut sim = uic_start(b.build()?)?;
        assert_eq!(sim.voltage(g), 2.);
        sim.step(50e-15)?;
        Ok(sim.voltage(s))
    };
    // The gate starts in inversion at 1 V, before its ideal source
    // projects it to 2 V. The two ways of declaring 1 V must agree.
    assert!((run(true)? - run(false)?).abs() < 1e-12);
    Ok(())
}

#[test]
fn uic_keeps_free_charge_with_node_ics_and_a_nonlinear_load() -> Result<()> {
    let c = parse_netlist(
        "V1 0 a -1\nC1 a b 1p\nC2 b 0 1p\nD1 0 b 1e-14 0.026\n.ic v(a)=0.5 v(b)=0.125",
    )?;
    let b = c.node("b").unwrap();
    let sim = uic_start(c)?;
    // The 0.5 V step from the declared rail IC adds 0.25 V to b.
    assert_eq!(sim.voltage(b), 0.375);
    Ok(())
}

#[test]
fn uic_does_not_relax_conflicting_sources_or_later_jump_charge() -> Result<()> {
    let conflict = parse_netlist("V1 a 0 1\nV2 a 0 2\nC1 a 0 1p")?;
    let message = startup_error(conflict, false);
    for label in ["ideal constraint conflict", "v1", "v2"] {
        assert!(message.contains(label), "{message}");
    }

    let c = parse_netlist("V1 a 0 1\nC1 a 0 1p")?;
    let q_minus = c.charges(&c.initial())?;
    let sim = uic_start(c)?;
    assert!(sim
        .circuit
        .jump_with_charge(0., &sim.x, &q_minus, &Backend::Auto)
        .is_err());
    Ok(())
}

#[test]
fn nodeset_is_neither_a_transient_clamp_nor_stored_charge() -> Result<()> {
    let cards = ".nodeset V(out)=0.9 V(held)=0.8
V1 dd 0 1
R1 dd out 1k
C1 out 0 1p
R2 dd held 1k
C2 held 0 1p
.ic V(held)=0";
    let deck = parse_spice_str(&format!("startup\n{cards}"), None)?;
    // Both readers use only built-in devices.
    for c in [parse_netlist(cards)?, unsafe { deck.build_circuit()? }] {
        let [out, held] = ["out", "held"].map(|name| c.node(name).unwrap());
        let dc = Simulator::new(c.clone(), Config::default(), vec![], true)?;
        assert_eq!(dc.circuit.dc_clamps(), &[held]);
        assert_eq!((dc.voltage(out), dc.voltage(held)), (1., 0.));
        let uic = Simulator::new(c, Config::default(), vec![], false)?;
        assert_eq!((uic.voltage(out), uic.voltage(held)), (0., 0.));
    }
    Ok(())
}

#[test]
fn nodeset_requires_a_known_non_ground_voltage_and_finite_value() {
    for hint in ["", "I(v1)=1", "V(0)=1", "V(absent)=1", "V(a)=1e999"] {
        let cards = format!("V1 a 0 1\n.nodeset {hint}");
        assert!(parse_netlist(&cards).is_err(), "{hint}");
        let parsed = parse_spice_str(&format!("invalid hint\n{cards}"), None);
        assert!(
            parsed
                .and_then(|deck| unsafe { deck.build_circuit() })
                .is_err(),
            "{hint}"
        );
    }
}
