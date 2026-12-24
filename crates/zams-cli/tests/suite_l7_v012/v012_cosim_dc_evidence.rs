//! Initial-DC diagnostics use original MNA indices and the installed boundary drives.
use zams_cli::{connect::LogicPin, cosim_config::Config};
use zams_solve::{
    api::Coupling, parse_netlist, AnalogSolverBridge, CircuitBuilder, ConstraintAnalysis, DcDrive,
    InitialDcEvidence, Simulator, Source, SsL2e, GROUND,
};
use zams_vams::connect::RailDrive;

type Result = std::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn capacitive_nodes_are_sorted_by_index_and_seeds_are_not_clamps() -> Result {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    b.voltage(rail, GROUND, Source::Dc(1.));
    let z = b.node("z");
    let private = b.private_node();
    let a = b.node("a");
    b.capacitor(z, rail, 1e-12);
    b.capacitor(private, z, 1e-12);
    b.capacitor(a, GROUND, 1e-12);
    b.ic(z, 0.25);
    b.nodeset("a", 0.5);
    let c = b.build()?;
    let evidence: InitialDcEvidence = c.initial_dc_evidence()?;
    assert_eq!(evidence, c.initial_dc_evidence()?);
    assert_eq!(evidence.floating_nodes, [z, private, a]);
    let witness = evidence.structural_singularity.unwrap();
    assert_eq!(witness.unmatched, z.0);
    assert_eq!(witness.columns, [z.0]);
    assert!(witness.rows.is_empty());
    Ok(())
}

#[test]
fn only_initial_norton_conductance_can_reference_the_pad() -> Result {
    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    b.capacitor(pad, GROUND, 1e-12);
    let port = b.norton_port(pad, Some(0.1), 1e-4, 0.)?;
    let mut c = b.build()?;
    let released = c.initial_dc_evidence()?;
    assert_eq!(released.floating_nodes, [pad]);
    assert_eq!(
        released.structural_singularity.as_ref().unwrap().columns,
        [pad.0]
    );
    assert_eq!(
        released.structural_singularity,
        c.structural_singularity(ConstraintAnalysis::InitialDc)
    );

    for dc_g in [0., 1e-30, 1e-3, 0.] {
        AnalogSolverBridge::register_dc_drive(&mut c, port, DcDrive::Norton { dc_g, dc_j: 1e-6 })?;
        let evidence = c.initial_dc_evidence()?;
        if dc_g == 0. {
            assert_eq!(evidence, released);
        } else {
            assert!(evidence.floating_nodes.is_empty());
            assert!(evidence.structural_singularity.is_none());
        }
    }
    Ok(())
}

#[test]
fn two_terminal_norton_needs_a_referenced_return() -> Result {
    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    let ret = b.node("return");
    let port = b.norton_port_between(pad, ret, None, 1e-4, 0.)?;
    let reference = b.norton_port(ret, None, 1e-4, 0.)?;
    let mut c = b.build()?;
    let drive = DcDrive::Norton {
        dc_g: 1e-3,
        dc_j: 0.,
    };
    AnalogSolverBridge::register_dc_drive(&mut c, port, drive)?;
    let island = c.initial_dc_evidence()?;
    assert_eq!(island.floating_nodes, [pad, ret]);
    assert!(island.structural_singularity.is_none());
    AnalogSolverBridge::register_dc_drive(&mut c, reference, drive)?;
    assert!(c.initial_dc_evidence()?.floating_nodes.is_empty());
    AnalogSolverBridge::register_dc_drive(&mut c, port, DcDrive::Norton { dc_g: 0., dc_j: 0. })?;
    assert_eq!(c.initial_dc_evidence()?.floating_nodes, [pad]);
    Ok(())
}

#[test]
fn initial_dc_uses_only_independent_ic_clamps() -> Result {
    let c = parse_netlist("C1 held 0 1p\nV1 rail 0 1\n.ic v(held)=0 v(rail)=1")?;
    let evidence = c.initial_dc_evidence()?;
    assert!(evidence.floating_nodes.is_empty());
    assert!(evidence.structural_singularity.is_none());
    assert!(c.structural_singularity(ConstraintAnalysis::Dc).is_some());

    let conflict = parse_netlist("V1 rail 0 1\n.ic v(rail)=2")?;
    assert!(conflict.initial_dc_evidence().is_err());
    Ok(())
}

#[test]
fn structural_rank_defect_is_not_a_floating_voltage() -> Result {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let first = b.voltage(rail, GROUND, Source::Dc(1.));
    let second = b.voltage(rail, GROUND, Source::Dc(1.));
    let evidence = b.build()?.initial_dc_evidence()?;
    assert!(evidence.floating_nodes.is_empty());
    let witness = evidence.structural_singularity.unwrap();
    assert_eq!(witness.columns, [first.0, second.0]);
    assert_eq!(witness.rows, [rail.0]);
    Ok(())
}

#[test]
fn inspection_preserves_dc_and_transient_bits() -> Result {
    let run = |inspect| -> zams_solve::Result<[u64; 2]> {
        let mut b = CircuitBuilder::new();
        let pad = b.node("pad");
        b.capacitor(pad, GROUND, 1e-12);
        b.resistor(pad, GROUND, 1e3);
        b.current(GROUND, pad, Source::Pwl(vec![(0., 1e-3), (1e-9, 0.)]));
        b.norton_port(pad, None, 1e-4, 0.)?;
        let c = b.build()?;
        if inspect {
            let evidence = c.initial_dc_evidence()?;
            assert!(evidence.floating_nodes.is_empty());
            assert!(evidence.structural_singularity.is_none());
        }
        let mut sim = Simulator::new(c, Default::default(), vec![], true)?;
        let initial = sim.voltage(pad);
        sim.advance(1e-9)?;
        let end = sim.voltage(pad);
        assert!(end > 0. && end < initial);
        Ok([initial.to_bits(), end.to_bits()])
    };
    assert_eq!(run(false)?, run(true)?);
    Ok(())
}

#[test]
fn cosim_config_released_logic_and_real_shunts_are_independent() -> Result {
    let config = Config::parse(
        r#"{"ie_cards":{
        "top":{"rz":"inf","r_off":2e8},
        "top.finite":{"rz":5000},
        "top.real":{"r_off":100}
    }}"#,
    )?;
    let default = config.default_ie.params;
    assert_eq!(default.model.rz, 1e9);
    assert_eq!(default.r_off, None);
    let open = config.ie_for("top.real").params;
    assert_eq!(open.model.rz, f64::INFINITY);
    assert_eq!(open.r_off, Some(100.));
    assert_eq!(
        RailDrive::Released.conductances(&open.model)[1].to_bits(),
        0
    );
    let finite = config.ie_for("top.finite").params;
    assert_eq!(finite.model.rz, 5000.);
    assert_eq!(finite.r_off, Some(2e8));

    for params in [default, finite, open] {
        let mut b = CircuitBuilder::new();
        let dd = b.node("dd");
        b.voltage(dd, GROUND, Source::Dc(1.));
        let pad = b.node("pad");
        b.capacitor(pad, GROUND, 1e-12);
        LogicPin::insert(
            &mut b,
            params.model,
            SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4),
            RailDrive::Released,
        );
        let evidence = b.build()?.initial_dc_evidence()?;
        assert_eq!(evidence.floating_nodes.contains(&pad), params == open);
        assert_eq!(evidence.structural_singularity.is_some(), params == open);
    }
    Ok(())
}

#[test]
fn cosim_config_rejects_invalid_resistances() {
    for key in ["rz", "r_off"] {
        for value in [
            "0",
            "-1",
            "1e-310",
            "1e999",
            "NaN",
            r#""NaN""#,
            r#""-inf""#,
            r#""1e9""#,
            "null",
        ] {
            let src = format!(r#"{{"ie_cards":{{"top":{{"{key}":{value}}}}}}}"#);
            assert!(Config::parse(&src).is_err(), "{src}");
        }
    }
    for key in ["r_off", "rhi", "rlo"] {
        let src = format!(r#"{{"ie_cards":{{"top":{{"{key}":"inf"}}}}}}"#);
        assert!(Config::parse(&src).is_err(), "{src}");
    }
}
