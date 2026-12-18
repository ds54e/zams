//! Portable S0 decision regression and the Tier-2 five-pin thermal reference.
#[allow(unused_imports)]
use crate::g1_decision as decision;
#[allow(unused_imports)]
use crate::osdi_dir;
#[allow(unused_imports)]
use crate::psp103t;

#[test]
fn an_approval_flag_alone_cannot_permit_g1() {
    for (contents, expected) in [
        (r#"{"gate":"G1-S0","passed":true}"#, false),
        (r#"{"gate":"other","passed":true}"#, false),
        (r#"{"gate":"G1-S0","passed":"true"}"#, false),
        (r#"{"gate":"G1-S0","decks":[{"passed":true}]}"#, false),
        (
            r#"{"gate":"G1-S0","passed":false,"decks":[{"passed":true}]}"#,
            false,
        ),
    ] {
        assert_eq!(decision::permits_g1(contents), expected);
    }
}

#[test]
fn preflight_recomputes_per_deck_metrics_and_requires_the_pll() {
    let passing = r#"{"gate":"G1-S0","passed":true,"passing_decks":2,"decks":[
        {"deck":"PLL","fast_row_ratio":0.2,"G_pred":5,"passed":true},
        {"deck":"DC-DC","fast_row_ratio":0.1,"G_pred":8,"passed":true},
        {"deck":"SC integrator","fast_row_ratio":0.7,"G_pred":6,"passed":false}]}"#;
    assert!(decision::permits_g1(passing));
    for (from, to) in [
        ("0.2,", "0.21,"),
        ("0.1,", "0.3,"),
        ("0.1,", "-0.1,"),
        ("5,", "4.9,"),
        ("8,", "1e999,"),
        ("DC-DC", "PLL"),
        ("passing_decks\":2", "passing_decks\":3"),
    ] {
        assert!(!decision::permits_g1(&passing.replace(from, to)), "{to}");
    }
    let failing_pll = passing
        .replace("PLL", "temp")
        .replace("SC integrator", "PLL")
        .replace("temp", "SC integrator");
    assert!(!decision::permits_g1(&failing_pll));
}

/// Single-rate reference for the fifth (temperature-rise) terminal. Compile the
/// PDK's psp103t.va with OpenVAF, or supply its DSO via G1_PSP103T_OSDI.
#[test]
#[ignore = "requires third_party/osdi PSP103T model and OpenVAF toolchain"]
fn psp103t_single_rate_thermal_reference() -> Result<(), Box<dyn std::error::Error>> {
    use std::fmt::Write;
    use zams_solve::{parse_spice_str, Simulator};

    // Each transistor owns its thermal RC and shares the pulsed gate and supply.
    let library = psp103t::library()?;
    let mut source = String::from(
        "* PSP103T heating and cooldown\n\
         .model mos PSP103TVA type=1 rtho=1e4 ctho=1e-13\n\
         Vdd d 0 1.2\n\
         Vgate g 0 PULSE(0 1.2 1n 10p 10p 4n 20n)\n",
    );
    // Twenty 64-device scatter batches exercise parallel native evaluation.
    for i in 0..1280 {
        writeln!(source, "N{i} d g 0 0 dt{i} mos w=1u l=130n")?;
    }
    write!(
        source,
        ".tran 20p 10n\n.control\npre_osdi {}\n.endc\n.end\n",
        library.display()
    )?;
    let deck = parse_spice_str(&source, None)?;
    let (_, stop) = deck.tran.unwrap();
    let run = |workers| -> Result<_, Box<dyn std::error::Error>> {
        let mut cfg = deck.transient_config()?;
        cfg.osdi_workers = workers;
        // Load the compiled PDK descriptor from the explicit pre_osdi path.
        let mut sim = Simulator::new(unsafe { deck.build_circuit() }?, cfg, vec![], true)?;
        let dt = sim.circuit.node("dt0").unwrap();
        let initial = sim.voltage(dt);
        let mut peak = initial;
        let mut history = Vec::new();
        while sim.time < stop {
            sim.step(stop)?;
            let temperature = sim.voltage(dt);
            peak = peak.max(temperature);
            let heat = sim.accepted_charge()[dt.0];
            let expected = 1e-13 * temperature;
            assert!((heat - expected).abs() <= 64. * f64::EPSILON * expected.abs());
            history.push((sim.time.to_bits(), heat.to_bits(), sim.trajectory_hash));
        }
        assert!(peak - initial > 0.01, "peak {peak} K, initial {initial} K");
        assert!(sim.voltage(dt) - initial < 0.1 * (peak - initial));
        Ok(history)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
