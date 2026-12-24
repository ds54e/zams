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

const BRIDGES: &str = "
connectmodule drive(input logic d, output electrical a);
  parameter real vsup=2, vlo=vsup/4, vhi=vsup-vlo, tr=1n, tf=tr*2, r_on=40, r_off=1G;
  analog V(a) <+ transition(d ? vhi : vlo, 0, tr, tf);
endconnectmodule
connectmodule sense(input electrical a, output logic q);
  parameter real vsup=2, vlo=0.5, vhi=1.5;
  analog begin
    @(above(vlo-V(a))) q = 0;
    @(cross(V(a)-vhi,1)) q = 1;
  end
endconnectmodule
connectrules rules;
  connect drive #(.tr(2n), .r_on(20)) (wire,electrical);
  connect sense (electrical,logic);
endconnectrules
module controller(output logic d, input logic q); endmodule
module top; electrical a, b; controller u(a,b); endmodule";

#[test]
fn transition_round_trip_keeps_levels_slew_and_release() -> Result<()> {
    let out = compile_vams(BRIDGES, &Default::default()).unwrap();
    let model = out.inserted_connectmodules[0].logic_model.unwrap();
    let mut b = CircuitBuilder::new();
    let dd = b.node("dd");
    let pad = b.node("pad");
    // The template takes the two drive levels as its physical rail nodes.
    let ss = b.node("ss");
    let [lo, hi] = model
        .drive_ratios
        .map(|r| model.vss + r * (model.vsup - model.vss));
    b.voltage(dd, GROUND, Source::Dc(hi));
    b.voltage(ss, GROUND, Source::Dc(lo));
    let low = RailDrive::Driven { up: 0, down: 6 };
    let high = RailDrive::Driven { up: 6, down: 0 };
    for (bit, expected) in [(low, 0.5), (high, 1.5)] {
        let AmsValue::Norton { g, j } = bit.norton(&model, model.vsup, model.vss) else {
            unreachable!()
        };
        assert!((j / g - expected).abs() < 1e-12);
    }
    let mut driver = SsL2e::new(dd, pad, ss, model.rhi, Coupling::Pin4);
    driver.trise = model.tr;
    driver.tfall = model.tf;
    let pin = LogicPin::insert(&mut b, model, driver, low);
    let mut circuit = b.build()?;
    pin.drive(&mut circuit, 0., high);
    let measure = |c: &Circuit, time| {
        let a = c.driver(0).conductances(time);
        let b = c.driver(1).conductances(time);
        let (gp, gn) = (a[0] + b[0], a[1] + b[1]);
        ((hi * gp + lo * gn) / (gp + gn), gp + gn)
    };
    for (time, expected) in [(0., 0.5), (1e-9, 1.), (2e-9, 1.5)] {
        let (volts, g) = measure(&circuit, time);
        assert!((volts - expected).abs() < 1e-12 && (g - 0.05).abs() < 1e-12);
    }
    pin.drive(&mut circuit, 2e-9, low);
    assert!((measure(&circuit, 4e-9).0 - 1.).abs() < 1e-12);
    assert!((measure(&circuit, 6e-9).0 - 0.5).abs() < 1e-12);
    pin.drive(&mut circuit, 7e-9, RailDrive::Released);
    assert_eq!(measure(&circuit, 12e-9).1, 1e-9);
    assert_eq!(RailDrive::Released.conductances(&model), [0., 1e-9]);
    Ok(())
}

#[test]
fn above_publishes_initial_low_and_cross_certifies_the_high_edge() -> Result<()> {
    let out = compile_vams(BRIDGES, &Default::default()).unwrap();
    let model = out.inserted_connectmodules[1].logic_model.unwrap();
    let circuit = parse_netlist("Vdd dd 0 2\nVpad pad 0 PWL(0 0 1n 2)")?;
    let nodes = [
        circuit.node("dd").unwrap(),
        circuit.node("pad").unwrap(),
        GROUND,
    ];
    let id = AmsDriverHandle {
        net: AmsSignalId(4),
        ordinal: 1,
    };
    let sim = Simulator::new(
        circuit,
        Config::default(),
        vec![receiver(model, nodes, 7, 4, id)],
        true,
    )?;
    let mut bridge = ConnectModuleBridge::new(AnalogSolverBridge::new(sim, 1e-9, 8)?);
    assert_eq!(model.initial_event(0., 2., 0.), Some(false));
    assert_eq!(model.initial_event(0.5, 2., 0.), None);
    assert_eq!(model.initial_event(2., 2., 0.), None);
    bridge.open(SvTick(0))?;
    let Certification::Earliest(edges) =
        bridge.certify(PhysTime(0), PhysTime::at(SvTick(1)), 0, &[7])?
    else {
        panic!("missing high edge")
    };
    assert_eq!(edges.len(), 1);
    assert_eq!(edges[0].drive.value, AmsValue::scalar_1());
    assert!((edges[0].at.diff_sec(PhysTime(0), 1e-9) - 0.75e-9).abs() < 1e-14);
    Ok(())
}

#[test]
fn amsd_library_overrides_reach_mapped_pins() {
    use std::{fs, process::Command};
    let dir = crate::test_dir::create("amsd bridge");
    fs::create_dir(dir.join("cfg")).unwrap();
    // Keep the quarter-span thresholds but drive the full rails.
    fs::write(
        dir.join("cfg/io.vams"),
        BRIDGES.replace("d ? vhi : vlo", "d ? vsup : 0"),
    )
    .unwrap();
    fs::write(
        dir.join("dut.scs"),
        "simulator lang=spectre
        subckt load (p)
        Rload (p 0) resistor r=100
        ends load
        subckt unit (p)
        pad (p) load
        ends unit
        U (pad) unit
        run tran stop=30p",
    )
    .unwrap();
    fs::write(
        dir.join("map.json"),
        r#"{"schema_version":3,"structure":{"ports":{"d2a":[{"port":"out","node":"pad","instance":"top.U.pad"}]}}}"#,
    )
    .unwrap();
    let run = |module: &str| {
        fs::write(dir.join("cfg/io.amsd"),format!(r#"amsd {{
            ie scope=U source="io.vams" connectmodule={module} vsup=4V tr=20ps r_on=25Ohm r_off=2GOhm
            ie scope=top.U.pad rlo=80Ohm tf=0
        }}"#)).unwrap();
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args([
                "cosim",
                "--ie-report",
                "--netlist",
                "dut.scs",
                "--config",
                "cfg/io.amsd",
                "--connect",
                "map.json",
            ])
            .output()
            .unwrap()
    };
    let output = run("drive");
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let table = String::from_utf8(output.stdout).unwrap();
    for field in [
        "vsup=4",
        "rhi=25",
        "rlo=80",
        "rz=2000000000",
        "low_ratio=0.25",
        "high_ratio=0.75",
        "trise_s=2e-11",
        "tfall_s=0e0",
    ] {
        assert!(table.contains(field), "{field}: {table}");
    }
    let output = run("absent");
    let error = String::from_utf8_lossy(&output.stderr);
    assert!(
        !output.status.success()
            && error.contains("io.vams")
            && error.contains("missing connectmodule 'absent'"),
        "{error}"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn amsd_rejects_unrepresentable_connectmodule_behavior() {
    use std::{fs, process::Command};
    let dir = crate::test_dir::create("amsd behavior");
    fs::write(
        dir.join("io.vams"),
        format!(
            "{BRIDGES}
            connectmodule rising(input electrical a, output logic q);
                analog @(above(V(a)-1)) q = 1;
            endconnectmodule
            connectmodule offset(input logic d, output electrical a);
                parameter real vsup=2, vss=0.2;
                analog V(a) <+ transition(d ? vsup : vss, 0, 1p);
            endconnectmodule
            connectmodule floating(input electrical a, output logic q);
                parameter real vsup=3, vss=1;
                assign q = 2 < V(a);
            endconnectmodule"
        ),
    )
    .unwrap();
    let report = |binding: &str| {
        fs::write(
            dir.join("pins.cfg"),
            format!(r#"amsd {{ ie scope=U source="io.vams" connectmodule={binding} }}"#),
        )
        .unwrap();
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["cosim", "--ie-report", "pins.cfg"])
            .output()
            .unwrap()
    };
    for (name, reason) in [
        ("drive", "full-rail"),
        ("rising", "both falling and rising"),
        ("sense", "initial sample for cross"),
        ("offset", "vss=0"),
        (
            "floating",
            "strict comparator equality requires a grounded local return",
        ),
    ] {
        let out = report(name);
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(!out.status.success(), "accepted {name}");
        for expected in [
            "IE card U",
            "io.vams",
            &format!("connectmodule {name}"),
            reason,
        ] {
            assert!(error.contains(expected), "missing {expected} in {error}");
        }
    }
    let out = report("offset vsup=auto");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let out = report("offset vsup=auto; ie scope=U.pad vsup=2");
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(
        !out.status.success() && error.contains("IE card U.pad") && error.contains("vss=0"),
        "{error}"
    );
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn amsd_rejects_paired_above_guards_that_are_silent_at_equality() {
    use std::{fs, process::Command};
    let src = "connectmodule both(input electrical a, output logic q);
        parameter real vsup=2, vlo=0.5, vhi=1.5;
        analog begin
            @(above(vlo-V(a))) q = 0;
            @(above(V(a)-vhi)) q = 1;
        end
    endconnectmodule";
    let model = zams_vams::parse_vams(src)
        .unwrap()
        .logic_connectmodule("both", &Default::default())
        .unwrap();
    assert_eq!(model.initial_event(0.5, 2., 0.), None);
    assert_eq!(model.initial_event(1.5, 2., 0.), None);

    let dir = crate::test_dir::create("amsd above");
    fs::write(dir.join("io.vams"), src).unwrap();
    fs::write(
        dir.join("pins.cfg"),
        r#"amsd { ie scope=U source="io.vams" connectmodule=both }"#,
    )
    .unwrap();
    let out = Command::new(env!("CARGO_BIN_EXE_zams"))
        .current_dir(&dir)
        .args(["cosim", "--ie-report", "pins.cfg"])
        .output()
        .unwrap();
    let error = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "accepted paired above guards");
    for expected in [
        "IE card U",
        "io.vams",
        "connectmodule both",
        "strict above guards at equality",
    ] {
        assert!(error.contains(expected), "missing {expected} in {error}");
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn amsd_comparator_equality_reaches_the_receiver() {
    use std::{fs, process::Command};
    let dir = crate::test_dir::create("amsd comparator");
    fs::write(
        dir.join("pins.cfg"),
        r#"amsd {
            ie scope=X1 source="rx.vams" connectmodule=rx
            ie scope=X1.child vsup=0.91
        }"#,
    )
    .unwrap();
    let report = |expr: &str| {
        fs::write(
            dir.join("rx.vams"),
            format!(
                "connectmodule rx(input electrical a, output logic q);
                     assign q = {expr}; endconnectmodule"
            ),
        )
        .unwrap();
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["cosim", "--ie-report", "pins.cfg"])
            .output()
            .unwrap()
    };
    for (expr, expected) in [("V(a) > 1", Logic::Low), ("1 <= V(a)", Logic::High)] {
        let out = report(expr);
        assert!(out.status.success(), "{out:?}");
        let table = String::from_utf8(out.stdout).unwrap();
        // At 0.91 V the original adjacent ratios would round to the same voltage.
        for (scope, trip) in [
            ("instance=X1 ", 1.),
            ("instance=X1.child ", (1. / 1.8) * 0.91),
        ] {
            let row = table.lines().find(|s| s.contains(scope)).unwrap();
            let field = |key| {
                row.split_whitespace()
                    .find_map(|s| s.strip_prefix(key))
                    .unwrap()
                    .parse::<f64>()
                    .unwrap()
            };
            let model = zams_vams::connect::LogicConnectModule {
                low_ratio: field("low_ratio="),
                high_ratio: field("high_ratio="),
                ..Default::default()
            };
            let id = AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            };
            let mut guard = receiver(model, [Node(0), Node(1), GROUND], 0, 0, id);
            guard.initialize(&[field("vsup="), trip]);
            assert_eq!(guard.state(), expected, "{expr}: {row}");
        }
    }
    for expr in ["V(a) >= 0", "V(a) > 1.8", "V(a) > 0.9"] {
        let out = report(expr);
        assert!(!out.status.success(), "{expr}");
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            error.contains("cannot represent comparator equality"),
            "{error}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn amsd_voltage_overrides_use_the_inherited_supply() {
    use std::{fs, process::Command};
    let dir = crate::test_dir::create("amsd limits");
    let report = |fields: &str| {
        fs::write(
            dir.join("pins.cfg"),
            format!("amsd {{ ie vsup=2V; ie scope=X1 {fields} }}"),
        )
        .unwrap();
        Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&dir)
            .args(["cosim", "--ie-report", "pins.cfg"])
            .output()
            .unwrap()
    };
    let out = report("vlo=500mV vhi=1.5V tr=3ps tf=5ps r_on=80Ohm r_off=2GOhm");
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let table = String::from_utf8(out.stdout).unwrap();
    let row = table.lines().find(|s| s.contains("instance=X1")).unwrap();
    for expected in [
        "low_ratio=0.25",
        "high_ratio=0.75",
        "rhi=80",
        "rlo=80",
        "rz=2000000000",
        "trise_s=3e-12",
        "tfall_s=5e-12",
    ] {
        assert!(row.contains(expected), "{expected} in {row}");
    }
    for fields in [
        "vlo=1V vhi=1V",
        "vlo=.4V low_ratio=.5",
        "r_off=0",
        "tf=-2ps",
        "tr=2V",
        "connectmodule=missing",
    ] {
        let out = report(fields);
        let error = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success() && error.contains("IE card X1"),
            "{fields}: {error}"
        );
    }
    fs::remove_dir_all(dir).unwrap();
}
