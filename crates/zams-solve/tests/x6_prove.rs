#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use zams_solve::{prove::*, sar_zoom::*, *};

#[test]
#[ignore = "requires archived PSP103 StrongARM sensitivity deck"]
fn psp103_closed_loop_sar() -> Result<()> {
    let dir = osdi_dir::osdi_dir().join("oracle/kt5");
    let text = std::fs::read_to_string(dir.join("kt5_comp_sensitivity.sp")).unwrap();
    // Replace the ideal input supplies with the SAR's matched, finite-slew
    // Thevenin equivalents, initially at the common-mode precharge voltage.
    let source = text
        .lines()
        .filter(|line| !line.starts_with("Vvip ") && !line.starts_with("Vvin "))
        .collect::<Vec<_>>()
        .join("\n")
        .replace("tran 10p 1.6n", "tran 10p 6n");
    let deck = parse_spice_str(&source, Some(&dir))?;
    assert_eq!(deck.elements().iter().filter(|e| e.kind == 'n').count(), 15);
    let mut circuit = unsafe { deck.circuit_builder()? };
    let mut input = |name| -> Result<_> {
        let n = circuit.node(name);
        let source = circuit.node(&format!("drive_{name}"));
        circuit.resistor(source, n, DEFAULT_NORTON_G_PUB.recip());
        circuit.transition_voltage(source, GROUND, 0.6, 0., 10e-12, 10e-12)
    };
    let comparator = StrongArmSar {
        inputs: [input("vip")?, input("vin")?],
        outputs: [circuit.node("outp"), circuit.node("outn")],
        period_s: 3e-9,
        split_s: 0.18e-9,
        strobe_s: 1.5e-9,
        resolution_v: 0.1,
        split_margin_v: 0.,
        input_sigma_v: [0.002, 0.002],
    };
    let cfg = Config {
        method: Method::BackwardEuler,
        adaptive: false,
        initial_step: 10e-12,
        max_step: 10e-12,
        ..deck.transient_config()?
    };
    let sim = Simulator::new(circuit.build()?, cfg, vec![], true)?;
    // The first bit is retained. The second bit is near the noisy 0.9 V
    // threshold, so both comparator outcomes should occur.
    let report = comparator.prove(
        &sim,
        SarZoomConfig {
            n_bits: 2,
            ..Default::default()
        },
        0.90005,
        3,
        &ProveConfig {
            population: 2,
            seed: 739,
            shifts: vec![vec![0., 0., 0., -0.5]],
        },
    )?;
    let Probability::Qualified { mixture, splitting } = report.probability() else {
        panic!("{report:?}");
    };
    assert_eq!(report.tier(), Tier::Verified);
    for x in [mixture, splitting] {
        assert!((0.2..0.8).contains(&x.probability()), "{report:?}");
    }
    Ok(())
}

#[test]
fn split_restores_prefix_and_preserves_stratum_mass() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("hold");
    b.resistor(n, GROUND, 1e3);
    let port = b.norton_port(n, None, 0.01, 0.)?;
    let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
    let sar = SarZoomController::new(
        SarZoomConfig {
            n_bits: 2,
            always_zoom_lsb_bits: 2,
            ..Default::default()
        },
        0.9,
    )?;
    let cfg = ProveConfig {
        population: 129,
        seed: 2026,
        shifts: vec![vec![1.5, 0.5], vec![1., -0.5]],
    };
    // P(Z0 > 1, Z1 > 0) = (1 - Phi(1))/2. Carry Z0 in the analog
    // state and its thresholded decision in the SAR state across the fork.
    let run = || {
        prove(&sim, &sar, &cfg, |sim, sar, stage, z| {
            if stage == 0 {
                sim.set_norton_drive(port, 1e-3, 2e-3 * z)?;
                sim.advance(1e-12)?;
                let d = sar.step(|_| Ok(z > 1.))?.unwrap();
                assert_eq!(d.bit_index, 1);
                return Ok(Outcome::Continue { promising: d.bit });
            }
            let high = sim.voltage(n) > 1.;
            let (code, stats, _) = sar.convert(|_| Ok(z > 0.))?;
            assert_eq!(high, code >= 2);
            assert_eq!(stats.total_decisions, 2);
            Ok(if code == 3 {
                Outcome::Failed
            } else {
                Outcome::Safe
            })
        })
    };
    let report = run()?;
    assert_eq!(run()?, report);
    assert_eq!(report.tier(), Tier::Verified, "{report:?}");
    let Probability::Qualified { mixture, splitting } = report.probability() else {
        panic!();
    };
    for x in [mixture, splitting] {
        assert!((x.probability() - 0.07932763).abs() < 0.014, "{report:?}");
    }
    assert_eq!(sim.time, 0.);
    assert_eq!(sim.voltage(n), 0.);
    Ok(())
}

#[test]
fn zero_hits_and_incomplete_paths_do_not_publish() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("v");
    b.resistor(n, GROUND, 1.);
    let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
    let sar = SarZoomController::new(SarZoomConfig::default(), 0.6)?;
    let cfg = ProveConfig {
        population: 3,
        seed: 11,
        shifts: vec![vec![0.]],
    };
    let report = prove(&sim, &sar, &cfg, |_, _, _, _| Ok(Outcome::Safe))?;
    assert_eq!(
        report.probability(),
        Probability::Withheld(WithholdReason::BelowFloor)
    );
    assert_eq!(report.ess_fraction(), 0.);
    assert!(prove(&sim, &sar, &cfg, |_, _, _, _| Ok(Outcome::Continue {
        promising: true
    }))
    .is_err());
    Ok(())
}

#[test]
fn cross_check_a_rare_gaussian_path_against_bridge_bounds() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("walk");
    b.resistor(n, GROUND, 1.);
    let port = b.norton_port(n, None, 0.01, 0.)?;
    let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
    let sar = SarZoomController::new(SarZoomConfig::default(), 0.6)?;
    let cfg = ProveConfig {
        population: 8192,
        seed: 273,
        shifts: vec![vec![2.7; 4]],
    };
    // Four independent quarter-time Gaussian increments. The rare event
    // requires passing all three barriers and ending above 5.4 sigma.
    let report = prove(&sim, &sar, &cfg, |sim, _, stage, z| {
        let x = sim.voltage(n) + z / 2.;
        if stage == 3 {
            return Ok(if x > 5.4 {
                Outcome::Failed
            } else {
                Outcome::Safe
            });
        }
        let t = (stage + 1) as f64 / 4.;
        let mean = 5.4 * t;
        if x < mean - 1.8 * (t * (1. - t)).sqrt() {
            return Ok(Outcome::Safe);
        }
        sim.set_norton_drive(port, 1., 2. * x)?;
        Ok(Outcome::Continue {
            promising: x >= mean,
        })
    })?;
    assert_eq!(report.tier(), Tier::CrossChecked, "{report:?}");
    let Probability::Qualified { mixture, splitting } = report.probability() else {
        panic!();
    };
    // Given the terminal value, X_t is a Brownian bridge with variance
    // t(1-t). A union bound gives Q(5.4)*(1-3*Q(1.8)) <= P <= Q(5.4).
    for estimate in [mixture, splitting] {
        let [lo, hi] = estimate.ci95().unwrap();
        assert!(lo <= 3.333e-8 && hi >= 2.971e-8, "{report:?}");
    }
    Ok(())
}

#[test]
fn white_noise_continuations_draw_fresh_replayable_seeds() -> Result<()> {
    use std::cell::RefCell;
    use std::collections::BTreeSet;
    let mut b = CircuitBuilder::new();
    let n = b.node("rc");
    b.resistor(n, GROUND, 1e3);
    b.capacitor(n, GROUND, 1e-12);
    let sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::SpiceTrap,
            white_noise_seed: Some(42),
            initial_step: 1e-10,
            max_step: 1e-10,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let sar = SarZoomController::new(SarZoomConfig::default(), 0.6)?;
    let cfg = ProveConfig {
        population: 4,
        seed: 117,
        shifts: vec![vec![0., 0.]],
    };
    let run = || -> Result<_> {
        let observed = RefCell::new(BTreeSet::new());
        let report = prove(&sim, &sar, &cfg, |sim, _, stage, _| {
            let key = sim.config.white_noise_seed.unwrap();
            assert!(
                observed.borrow_mut().insert(key),
                "shared future noise stream"
            );
            sim.advance((stage + 1) as f64 * 1e-10)?;
            let positive = sim.voltage(n) > 0.;
            Ok(if stage == 0 {
                Outcome::Continue {
                    promising: positive,
                }
            } else if positive {
                Outcome::Failed
            } else {
                Outcome::Safe
            })
        })?;
        Ok((report, observed.into_inner()))
    };
    let a = run()?;
    assert_eq!(a, run()?);
    assert_eq!(sim.config.white_noise_seed, Some(42));
    Ok(())
}
