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
    let (b, g) = bind_module(b, include_str!("comparator.vams"), "comparator", 1)?;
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
