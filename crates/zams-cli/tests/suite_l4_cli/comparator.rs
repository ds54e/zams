use std::process::Command;
use zams_cli::vams::bind_module;
use zams_solve::{CircuitBuilder, Config, Result, Simulator, Source, GROUND};

fn comparator() -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let vin = b.node("vin");
    let rc = b.node("rc");
    b.voltage(
        vin,
        GROUND,
        Source::Pwl(vec![(0., 0.), (100e-12, 1.), (160e-12, 1.), (260e-12, 0.)]),
    );
    b.resistor(vin, rc, 1e3);
    b.capacitor(rc, GROUND, 32e-15);
    let (b, g) = bind_module(b, include_str!("../comparator.vams"), "comparator", 1)?;
    Simulator::new(
        b.build()?,
        Config {
            initial_step: 7e-12,
            max_step: 7e-12,
            adaptive: false,
            ..Config::default()
        },
        g,
        true,
    )
}

#[test]
fn driver_crossings_accept_signed_offsets_ground_and_constant_sqrt() -> Result<()> {
    for (declaration, expr, fraction) in [
        ("parameter real neg_vth = -0.3;", "V(in) + neg_vth", 0.3),
        ("", "V(in, 0) - V(ref)", 0.6),
        ("", "V(in,GND) - V(ref)", 0.6),
        ("electrical vss; ground vss;", "V(in,vss) - V(ref)", 0.6),
        ("ground vss;", "V(in) - V(ref,vss)", 0.6),
        ("ground a,b;", "V(in,a) - V(ref,b)", 0.6),
        ("parameter real vth = sqrt(0.81);", "V(in) - vth", 0.9),
    ] {
        let mut builder = CircuitBuilder::new();
        let input = builder.node("in");
        let reference = builder.node("ref");
        builder.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
        builder.voltage(reference, GROUND, Source::Dc(0.6));
        let source = format!(
            "module drive(input electrical in, input electrical ref);
             {declaration}
             analog begin
               @(cross({expr}, +1)) ;
             end endmodule"
        );
        let (builder, guards) = bind_module(builder, &source, "drive", 1)?;
        let mut sim = Simulator::new(builder.build()?, Config::default(), guards, true)?;
        let events = sim.advance(1e-9)?;
        assert_eq!(events.len(), 1, "{expr}");
        assert!((events[0].time - fraction * 1e-9).abs() < 1e-15, "{expr}");
    }
    Ok(())
}

#[test]
fn driver_cannot_cancel_an_ungrounded_reference() {
    let source = "module drive(input electrical in, input electrical ref);
        electrical vss;
        analog @(cross(V(in,vss) - V(ref), 1)) ;
        endmodule";
    let err = bind_module(CircuitBuilder::new(), source, "drive", 1)
        .err()
        .expect("unequal references");
    assert!(err.to_string().contains("VAMS-ELAB007"), "{err}");
}

#[test]
fn flat_driver_ground_is_the_reference_for_events_and_contributions() -> Result<()> {
    let mut builder = CircuitBuilder::new();
    let flag = builder.node("flag");
    let trig = builder.node("trig");
    builder.resistor(flag, GROUND, 1e3);
    builder.voltage(trig, GROUND, Source::Pwl(vec![(0., 0.), (10e-12, 1.)]));
    let (builder, guards) = bind_module(
        builder,
        "module drive(input electrical trig, output electrical flag);
         ground vref;
         integer seen;
         analog begin
           @(cross(V(trig,vref) - 0.5, +1)) seen = 1;
           V(flag,vref) <+ transition(seen);
         end endmodule",
        "drive",
        1,
    )?;
    let mut sim = Simulator::new(builder.build()?, Config::default(), guards, true)?;
    assert_eq!(sim.voltage(flag), 0.);
    sim.advance(20e-12)?;
    assert!((sim.voltage(flag) - 1.).abs() < 1e-9);
    Ok(())
}

#[test]
fn interrupted_transition_ramps_restart_at_the_delayed_voltage_and_replay() -> Result<()> {
    for delay in [0, 15] {
        let mut builder = CircuitBuilder::new();
        let input = builder.node("in");
        let out = builder.node("out");
        builder.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (40e-12, 1.)]));
        builder.resistor(out, GROUND, 1e3);
        // Changes at 10, 20 and 25 ps reverse both slopes. Reasserting
        // the last target at 30 ps must leave its completion time alone.
        let driver = format!(
            "module drive(input electrical in, output electrical out);
             integer level;
             analog begin
               @(cross(V(in) - 0.25, +1)) level = 1;
               @(cross(V(in) - 0.50, +1)) level = 0;
               @(cross(V(in) - 0.625, +1)) level = 1;
               @(cross(V(in) - 0.75, +1)) level = 1;
               V(out) <+ transition(level, {delay}p, 20p, 10p);
             end endmodule"
        );
        let (builder, guards) = bind_module(builder, &driver, "drive", 1)?;
        let mut sim = Simulator::new(builder.build()?, Config::default(), guards, true)?;
        let sample = |sim: &mut Simulator, ps, expected: f64| -> Result<()> {
            sim.advance((ps + f64::from(delay)) * 1e-12)?;
            let v = sim.voltage(out);
            assert!(
                (v - expected).abs() < 1e-9,
                "delay={delay} ps, offset={ps} ps: {v}"
            );
            Ok(())
        };
        sample(&mut sim, 9., 0.)?;
        sample(&mut sim, 15., 0.25)?;
        // With transport delay both reversals are already queued here.
        let checkpoint = sim.snapshot()?;
        let finish = |sim: &mut Simulator| -> Result<_> {
            for (ps, expected) in [
                (20., 0.5),
                (22., 0.3),
                (25., 0.),
                (30., 0.25),
                (35., 0.5),
                (45., 1.),
                (55., 1.),
            ] {
                sample(sim, ps, expected)?;
            }
            Ok(sim.trajectory_hash)
        };
        let hash = finish(&mut sim)?;
        sim.restore(&checkpoint)?;
        assert_eq!(finish(&mut sim)?, hash);
    }
    Ok(())
}

#[test]
fn directional_events_and_delayed_asymmetric_ramps_replay() -> Result<()> {
    let mut sim = comparator()?;
    assert_eq!(
        sim.initial_events().map(|e| e.slot).collect::<Vec<_>>(),
        [4]
    );
    let prefix = sim.advance(58e-12)?;
    assert_eq!(prefix.len(), 1);
    assert_eq!(prefix[0].slot, 0);
    let snapshot = sim.snapshot()?;
    let run = |sim: &mut Simulator| -> Result<_> {
        let events = sim.advance(330e-12)?;
        Ok((
            events
                .into_iter()
                .map(|e| (e.slot, e.time.to_bits()))
                .collect::<Vec<_>>(),
            sim.trajectory_hash,
        ))
    };
    let (events, hash) = run(&mut sim)?;
    assert_eq!(
        events.iter().map(|e| e.0).collect::<Vec<_>>(),
        [3, 2, 1, 2, 4]
    );
    sim.restore(&snapshot)?;
    assert_eq!(run(&mut sim)?, (events, hash));
    Ok(())
}

#[test]
#[ignore = "requires ngspice-47"]
fn ngspice_b_source_timing() -> Result<()> {
    let version = Command::new("ngspice").arg("-v").output().unwrap();
    assert!(String::from_utf8_lossy(&version.stdout).contains("ngspice-47"));
    let deck = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/comparator.sp");
    let run = Command::new("ngspice")
        .arg("-b")
        .arg(deck)
        .output()
        .unwrap();
    let log = String::from_utf8(run.stdout).unwrap();
    assert!(
        run.status.success(),
        "{log}\n{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let mut sim = comparator()?;
    let events = sim.advance(330e-12)?;
    for (slot, names) in [
        (0, &["cmp_r"][..]),
        (1, &["cmp_f"]),
        (2, &["out_r", "out_f"]),
        (3, &["rc_r"]),
        (4, &["rc_f"]),
    ] {
        let actual: Vec<_> = events.iter().filter(|e| e.slot == slot).collect();
        assert_eq!(actual.len(), names.len());
        for (e, &name) in actual.into_iter().zip(names) {
            let expected = log
                .lines()
                .filter_map(|s| s.split_once('='))
                .find(|(k, _)| k.trim() == name)
                .unwrap_or_else(|| panic!("missing {name}: {log}"))
                .1
                .trim()
                .parse::<f64>()
                .unwrap();
            let error_ps = (e.time - expected).abs() * 1e12;
            println!(
                "{name} solver={:.9e} ngspice={expected:.9e} error={error_ps:.6} ps",
                e.time
            );
            assert!(error_ps <= 1.);
        }
    }
    Ok(())
}
