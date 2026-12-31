use super::*;
use crate::{Config, Simulator};

fn build_deck(cards: &str) -> Result<Circuit> {
    let deck = parse_spice_str(&format!("parasitic capacitors\n{cards}"), None)?;
    // These test decks contain no native libraries.
    unsafe { deck.build_circuit() }
}

#[test]
fn model_cap_and_instance_override_use_local_temperature() -> Result<()> {
    let cards = ".temp 35
.model plate C(cap=2p cj=1 tc1=.003 tc2=.00004 tnom=25)
C1 a 0 plate l=2 w=4 dtemp=7
C2 a 0 plate c=3p dtemp=-7
C3 a 0 plate cap=-0.0
C4 a 0 plate dtemp=-0.0";
    let factor = |dt: f64| 1. + dt * (0.003 + dt * 0.00004);
    let expected = [
        2e-12 * factor(17.),
        3e-12 * factor(3.),
        -0.,
        2e-12 * factor(10.),
    ];
    for circuit in [parse_netlist(cards)?, build_deck(cards)?] {
        let caps = circuit.history_capacitors();
        assert_eq!(caps.len(), expected.len());
        for ((_, _, c), value) in caps.iter().zip(expected) {
            assert_eq!(c.to_bits(), value.to_bits());
        }
    }
    for bad in ["dtemp=-301", "c=-1p", "cap=1p c=2p", "dtemp=1 dtemp=2"] {
        let cards = format!(".model plate C(cap=1p)\nC1 a 0 plate {bad}");
        assert!(parse_netlist(&cards).is_err(), "{bad}");
        assert!(build_deck(&cards).is_err(), "{bad}");
    }
    Ok(())
}

#[test]
fn compact_passive_dtemp_and_positional_capacitance() -> Result<()> {
    let circuit = parse_netlist(
        ".temp 35
.options tnom=25
.model plate C(cap=2p)
R1 a 0 100 tc1=.003 tc2=.00004 dtemp=7
C1 a 0 1p tc1=.003 tc2=.00004 dtemp=-7
C2 a 0 3p plate
C3 a 0 plate 4p",
    )?;
    let factor = |dt: f64| 1. + dt * (0.003 + dt * 0.00004);
    let table = circuit.dc_sensitivity(
        (circuit.node("a").unwrap(), GROUND),
        &crate::linear::Backend::Auto,
    )?;
    assert_eq!(table.parameters.len(), 4);
    for ((_, value), expected) in
        table
            .parameters
            .iter()
            .zip([100., 1e-12 * factor(3.), 3e-12, 4e-12])
    {
        assert_eq!(value.to_bits(), expected.to_bits());
    }
    Ok(())
}

#[test]
fn zero_sheet_resistance_uses_model_resistance_with_dimensions() -> Result<()> {
    let cards = ".model rm R(rsh=0 r=5k)\nR1 a 0 rm w=2u l=20u";
    for circuit in [parse_netlist(cards)?, build_deck(cards)?] {
        let out = (circuit.node("a").unwrap(), GROUND);
        let table = circuit.dc_sensitivity(out, &crate::linear::Backend::Auto)?;
        assert_eq!(table.parameters, [("r1".into(), 5000.)]);
    }
    Ok(())
}

#[test]
fn open_capacitors_keep_their_nodes_without_storage() -> Result<()> {
    let cards = "C1 a b 0\nC2 vss vss 10f";
    for c in [parse_netlist(cards)?, build_deck(cards)?] {
        let nodes = ["a", "b", "vss"].map(|name| c.node(name).unwrap());
        assert_eq!(nodes, [crate::Node(0), crate::Node(1), crate::Node(2)]);
        assert!(nodes.iter().all(|node| !c.has_charge_storage(node.0)));
        assert!(c.history_capacitors().is_empty());
    }
    Ok(())
}

#[test]
fn skipped_capacitors_do_not_reuse_sensitivity_slots() -> Result<()> {
    let cards = "R1 a 0 1k\nCload a 0 1p\nC1 a 0 0\nC2 a a 10f";
    for c in [parse_netlist(cards)?, build_deck(cards)?] {
        let out = (c.node("a").unwrap(), GROUND);
        let table = c.dc_sensitivity(out, &crate::linear::Backend::Auto)?;
        assert_eq!(
            table.parameters,
            [("r1".into(), 1e3), ("cload".into(), 1e-12)]
        );
    }
    Ok(())
}

#[test]
fn netlist_shorted_negative_magic_caps_add_no_charge_or_sensitivity() -> Result<()> {
    let cards = "R1 out 0 1k\nC1 out 0 1p\nC2 gnd Gnd -0.12f\nC3 out OUT -1p";
    for c in [parse_netlist(cards)?, build_deck(cards)?] {
        let out = c.node("out").unwrap();
        assert_eq!(c.linear_capacitance(out.0), Some(1e-12));
        let table = c.dc_sensitivity((out, GROUND), &crate::linear::Backend::Auto)?;
        assert_eq!(table.parameters, [("r1".into(), 1e3), ("c1".into(), 1e-12)]);
    }
    Ok(())
}

#[test]
fn invalid_capacitance_is_rejected_even_on_a_short() {
    for card in ["C3 a b -1f", "C5 a a NaN", "C6 a a Inf"] {
        assert!(parse_netlist(card).is_err(), "{card}");
        assert!(build_deck(card).is_err(), "{card}");
    }
}

#[test]
fn negative_capacitor_rejects_bad_diagonal_and_common_mode() {
    for (cards, reason) in [
        ("C1 a 0 -1p", "net capacitance"),
        ("Cab a b 10f\nC1 a 0 -1f\nC2 b 0 -1f", "LDL"),
    ] {
        for result in [parse_netlist(cards), build_deck(cards)] {
            let msg = result.expect_err("indefinite capacitance").to_string();
            for detail in [
                "c1",
                "node ",
                "between a and 0",
                "positive semidefinite",
                reason,
            ] {
                assert!(msg.contains(detail), "{msg}");
            }
            assert!(!msg.contains("NaN"), "{msg}");
        }
    }
}

#[test]
fn magic_capacitors_match_analytic_rc_voltages_1t_through_8t() -> Result<()> {
    let cards = "Vin src 0 AC 1
                 Rp src par 1k
                 Cpos par 0 10f
                 Cneg par 0 -1f
                 Ra src a 1k
                 Rb b 0 1k
                 Ca a VSUBS -1f
                 Cab a b 10f
                 Cb b 0 5f
                 Vsub VSUBS 0 0";
    let frequencies: Vec<_> = (1..=64).map(|i| f64::from(i) * 1e9).collect();
    for circuit in [parse_netlist(cards)?, build_deck(cards)?] {
        let outputs = ["par", "a", "b"].map(|name| circuit.node(name).unwrap().0);
        let mut reference = None;
        for workers in 1..=8 {
            let trace = circuit.map_ac_frequencies(
                &frequencies,
                None,
                workers,
                &crate::linear::Backend::Auto,
                |point| {
                    // Divide KCL by 1 mS. The coupled block has diagonal
                    // 1+j9x, 1+j15x and off-diagonal -j10x, x = ω R·1 fF.
                    let x = std::f64::consts::TAU * point.frequency_hz * 1e-12;
                    let det = Complex64::new(1. - 35. * x * x, 24. * x);
                    let expected = [
                        Complex64::new(1., 0.) / Complex64::new(1., 9. * x),
                        Complex64::new(1., 15. * x) / det,
                        Complex64::new(0., 10. * x) / det,
                    ];
                    let actual = outputs.map(|i| point.x[i]);
                    for (v, target) in actual.into_iter().zip(expected) {
                        assert!((v - target).abs() <= 1e-12, "{v:?} vs {target:?}");
                    }
                    actual.map(|v| [v.re.to_bits(), v.im.to_bits()])
                },
            )?;
            assert_eq!(&trace, reference.get_or_insert_with(|| trace.clone()));
        }
    }
    Ok(())
}

#[test]
fn parasitic_capacitors_transient_1t_20t_zero_ulp() -> Result<()> {
    let rc = "V1 a 0 PULSE(0 1 1n 100p 100p 3n 8n)\nR1 a b 1k\nCload b 0 1p";
    let extra = "C1 a b 0\nC2 b b 10f\nC3 b 0 0";
    let mut reference = None;
    let modeled = "V1 a 0 PULSE(0 1 1n 100p 100p 3n 8n)\nR1 a b 1k\n.model plate C(cap=0.5p tc1=.05 tc2=.005)\nCload b 0 plate dtemp=10";
    for (rc, parasitics) in [(rc, ""), (rc, extra), (modeled, "")] {
        for osdi_workers in [1, 20] {
            let circuit = build_deck(&format!("{rc}\n{parasitics}"))?;
            let out = circuit.node("b").unwrap();
            let config = Config {
                osdi_workers,
                ..Config::default()
            };
            let mut sim = Simulator::new(circuit, config, vec![], true)?;
            let mut trace = Vec::new();
            let mut peak = 0_f64;
            while sim.time < 8e-9 {
                sim.step(8e-9)?;
                peak = peak.max(sim.voltage(out));
                trace.push(sim.time.to_bits());
                trace.extend(sim.x.iter().map(|v| v.to_bits()));
            }
            assert!(peak > 0.9 && sim.voltage(out) < 0.1);
            assert_eq!(&trace, reference.get_or_insert_with(|| trace.clone()));
        }
    }
    Ok(())
}
