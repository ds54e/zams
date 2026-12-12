use zams_api::*;
use zams_cli::connect::{receiver, ConnectModuleBridge, LogicPin};
use zams_solve::*;
use zams_vams::{compile_vams, connect::RailDrive, ElaborateOptions};

#[test]
fn resolved_bus_drives_both_live_rails_and_releases_them() -> Result<()> {
    for coupling in [Coupling::Pin4, Coupling::Lumped] {
        check_bus(coupling)?;
    }
    Ok(())
}

fn check_bus(coupling: Coupling) -> Result<()> {
    let src = r#"
connectmodule io(inout logic d, inout electrical a);
    parameter real vdd=2.2;
    parameter real vss=0.2;
    parameter real vtlo=0.7;
    parameter real vthi=1.7;
    parameter real rout=50;
    parameter real rhi=rout;
    parameter real rlo=rout;
    parameter real rz=1G;
endconnectmodule
connectrules rules;
    connect io merged #(.rhi(40), .rlo(80)) (logic, electrical);
endconnectrules
module digital(inout logic [64:0] d); endmodule
module top();
    electrical [64:0] bus;
    digital u(.d(bus));
endmodule"#;
    let options = ElaborateOptions {
        default_coupling: coupling,
        ..Default::default()
    };
    let output = compile_vams(src, &options).unwrap();
    let boundary = &output.manifest.boundaries[0];
    assert_eq!(boundary.bit_range, Some((64, 0)));
    assert_eq!(boundary.direction, Direction::Bidir);
    let model = output.inserted_connectmodules[0].logic_model.unwrap();
    assert_eq!((model.rhi, model.rlo), (40., 80.));
    assert!((model.low_ratio - 0.25).abs() < 1e-14);
    assert!((model.high_ratio - 0.75).abs() < 1e-14);

    let mut b = CircuitBuilder::new();
    let (hi, lo, dd, ss, pad) = (
        b.node("hi"),
        b.node("lo"),
        b.node("dd"),
        b.node("ss"),
        b.node("pad"),
    );
    b.voltage(hi, GROUND, Source::Dc(2.2));
    b.voltage(lo, GROUND, Source::Dc(0.2));
    b.resistor(hi, dd, 10.);
    b.resistor(ss, lo, 20.);
    b.resistor(dd, pad, 1000.);
    let pin = LogicPin::insert(
        &mut b,
        model,
        SsL2e::new(dd, pad, ss, model.rhi, boundary.coupling),
        RailDrive::Released,
    );
    let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
    let mut bridge = ConnectModuleBridge::new(AnalogSolverBridge::new(sim, 1e-9, 8)?);
    bridge.bind_pin(0, 64, pin)?;
    bridge.open(SvTick(0))?;
    for (gen, (val, xz, strength, gp, gn)) in [
        (true, false, (6, 6), 1. / 40., 0.),
        (false, true, (-6, 3), 0.5 / 40., 1. / 80.),
        (false, true, (-3, 6), 1. / 40., 0.5 / 80.),
        (true, true, (7, 7), 0., 1e-9),
        (false, true, (0, 0), 0., 1e-9),
        (false, false, (-6, -6), 0., 1. / 80.),
    ]
    .into_iter()
    .enumerate()
    {
        let mut strengths = vec![(0, 0); 65];
        strengths[64] = strength;
        let change = BoundaryChange {
            slot: 0,
            value: AmsValue::Logic {
                width: 65,
                val: vec![0, u64::from(val)],
                xz: vec![0, u64::from(xz)],
            },
            strength: strengths,
            forced_bits: vec![],
        };
        bridge.settle(PhysTime(0), gen as u64 + 1, &[change])?;
        let sim = bridge.solver().simulator();
        let drive = RailDrive::from_bit(val, xz, strength);
        assert_eq!(drive.conductances(&model), [gp, gn]);
        let AmsValue::Norton { g, j } = drive.norton(&model, sim.voltage(dd), sim.voltage(ss))
        else {
            unreachable!()
        };
        // The pin and the external 1k pull-up must sum to zero pad current.
        let pad_voltage = sim.voltage(pad);
        assert!((g * pad_voltage - j + (pad_voltage - sim.voltage(dd)) / 1000.).abs() < 1e-10);
        // Independent DC solution of the complete series chain, with a 1k pull-up.
        let rp = 1. / (gp + 0.001);
        let i = gn / (1. + gn * (30. + rp)) * 2.;
        for (node, expected) in [
            (dd, 2.2 - 10. * i),
            (ss, 0.2 + 20. * i),
            (pad, 2.2 - (10. + rp) * i),
        ] {
            assert!(
                (sim.voltage(node) - expected).abs() < 1e-8,
                "state {val}/{xz} measured {} expected {expected}",
                sim.voltage(node)
            );
        }
    }
    Ok(())
}

#[test]
fn checkpoint_restores_the_driven_pad_and_keeps_the_pin_binding() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let pad = b.node("pad");
    b.voltage(dd, GROUND, Source::Dc(1.));
    b.resistor(pad, GROUND, 100.);
    let pin = LogicPin::insert(
        &mut b,
        Default::default(),
        SsL2e::new(dd, pad, GROUND, 50., Coupling::Pin4),
        RailDrive::Released,
    );
    let circuit = b.build()?;
    let configured = || -> Result<_> {
        let sim = Simulator::new(circuit.clone(), Config::default(), vec![], true)?;
        let mut bridge = ConnectModuleBridge::new(AnalogSolverBridge::new(sim, 1e-9, 8)?);
        bridge.bind_pin(3, 0, pin)?;
        bridge.solver_mut().add_producer(11);
        Ok(bridge)
    };
    let change = |value| BoundaryChange {
        slot: 3,
        value,
        strength: vec![],
        forced_bits: vec![],
    };
    let mut original = configured()?;
    original.open(SvTick(0))?;
    original.settle(PhysTime(0), 1, &[change(AmsValue::scalar_1())])?;
    original.seal(SvTick(0), PhysTime(0))?;
    let high = original.solver().simulator().voltage(pad);
    assert!((high - 2. / 3.).abs() < 1e-8);

    let mut restored = configured()?;
    restored.restore_checkpoint(&original.checkpoint()?)?;
    assert_eq!(
        restored.solver().simulator().voltage(pad).to_bits(),
        high.to_bits()
    );
    restored.settle(PhysTime(0), 2, &[change(AmsValue::scalar_0())])?;
    assert!(restored.solver().simulator().voltage(pad).abs() < 1e-8);
    Ok(())
}

#[test]
fn rail_motion_delivers_an_edge_with_a_constant_pad() -> Result<()> {
    // At 0.7 ns the falling VDD moves the high threshold across a fixed 0.85 V.
    let circuit = parse_netlist("Vdd dd 0 PWL(0 2.2 1n 1.2)\nVss ss 0 0.2\nVpad pad 0 0.85")?;
    let nodes = ["dd", "pad", "ss"].map(|name| circuit.node(name).unwrap());
    let model = zams_vams::connect::LogicConnectModule {
        low_ratio: 0.4,
        high_ratio: 0.5,
        ..Default::default()
    };
    let id = AmsDriverHandle {
        net: AmsSignalId(2),
        ordinal: 1,
    };
    let sim = Simulator::new(
        circuit,
        Config::default(),
        vec![receiver(model, nodes, 7, 2, id)],
        true,
    )?;
    let mut bridge = ConnectModuleBridge::new(AnalogSolverBridge::new(sim, 1e-9, 8)?);
    bridge.open(SvTick(0))?;
    let upper = PhysTime::at(SvTick(1));
    let Certification::Earliest(edges) = bridge.certify(PhysTime(0), upper, 0, &[7])? else {
        panic!("missing supply-only crossing");
    };
    assert_eq!(edges.len(), 1);
    let edge = &edges[0];
    assert_eq!((edge.part, edge.slot, edge.driver), (7, 2, id));
    assert_eq!(edge.drive.value, AmsValue::scalar_1());
    assert!((edge.at.diff_sec(PhysTime(0), 1e-9) - 0.7e-9).abs() < 1e-14);
    Ok(())
}
