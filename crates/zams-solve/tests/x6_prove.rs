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
fn nominal_failure_requires_matching_strobe_polarity() -> Result<()> {
    let sar = SarZoomConfig {
        n_bits: 3,
        ..Default::default()
    };
    let certify = |a, b| ProveConfig::for_nominal_failure(739, 16, sar, 0.06, a, b);
    for (a, b) in [(0.05, -0.04), (-1., 0.05), (0.05, 0.07), (0., f64::NAN)] {
        assert!(certify(a, b).is_err());
        assert!(certify(b, a).is_err());
    }
    for (a, b) in [(0., -0.), (-1., -0.9), (0.05, 0.06)] {
        assert_eq!(certify(a, b)?.shifts, vec![vec![0.; 6]; 3]);
    }
    Ok(())
}

#[test]
fn unshifted_all_failure_paths_publish_unit_probability() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    let comparator = StrongArmSar {
        inputs: [
            b.transition_voltage(p, GROUND, 0.6, 0., 1e-12, 1e-12)?,
            b.transition_voltage(n, GROUND, 0.6, 0., 1e-12, 1e-12)?,
        ],
        outputs: [p, n],
        period_s: 30e-12,
        split_s: 10e-12,
        strobe_s: 20e-12,
        input_sigma_v: [0., 0.],
        resolution_v: 0.06,
        split_margin_v: 0.,
    };
    let circuit = b.build()?;
    let sar = SarZoomConfig {
        n_bits: 3,
        ..Default::default()
    };
    // The first two bits resolve (+0.20, -0.10 V). Only the last strobe
    // fails (+0.05 V), so the experiment needs all six coordinates.
    let run = |population, osdi_workers| -> Result<_> {
        let sim = Simulator::new(
            circuit.clone(),
            Config {
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: 10e-12,
                max_step: 10e-12,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let cfg = ProveConfig::for_nominal_failure(739, population, sar, 0.06, 0.05, 0.05)?;
        let report = comparator.prove(&sim, sar, 0.8, 5, &cfg)?;
        let Probability::Qualified { mixture, splitting } = report.probability() else {
            panic!("{report:?}");
        };
        assert_eq!(report.tier(), Tier::Verified);
        assert_eq!(report.ess_fraction(), 1.);
        for e in [mixture, splitting] {
            assert_eq!(e.probability(), 1.);
            assert_eq!(e.ci95(), Some([1., 1.]));
        }
        Ok(report)
    };
    for population in [7, 16] {
        assert_eq!(run(population, 1)?, run(population, 20)?);
    }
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

#[test]
fn band_limited_noise_is_held_across_five_prove_stages() -> Result<()> {
    use std::cell::RefCell;
    let mut b = CircuitBuilder::new();
    let n = b.node("out");
    b.resistor(n, GROUND, 1000.);
    let c = b.build()?;
    let sar = SarZoomController::new(SarZoomConfig::default(), 0.6)?;
    let cfg = ProveConfig {
        population: 8,
        seed: 117,
        shifts: vec![vec![0.; 5]],
    };
    let run = |osdi_workers| -> Result<_> {
        let sim = Simulator::new(
            c.clone(),
            Config {
                method: Method::BackwardEuler,
                noise_fmax: Some(500e6),
                white_noise_seed: Some(42),
                adaptive: false,
                initial_step: 2e-10,
                max_step: 2e-10,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let samples = RefCell::new(Vec::new());
        let report = prove(&sim, &sar, &cfg, |s, _, stage, _| {
            let held = s.voltage(n).to_bits();
            if stage == 2 {
                // A bias refreeze must use the original draw, even after restart.
                let mut image = Vec::new();
                s.save_analog(&mut image)?;
                s.restart_analog(&image[..])?;
                s.jump()?;
            }
            s.advance((stage + 1) as f64 * 2e-10)?;
            let sample = s.voltage(n).to_bits();
            if stage > 0 {
                assert_eq!(sample, held, "redraw at stage {stage}");
            }
            samples.borrow_mut().push(sample);
            Ok(if stage < 4 {
                Outcome::Continue { promising: false }
            } else if s.voltage(n) > 0. {
                Outcome::Failed
            } else {
                Outcome::Safe
            })
        })?;
        assert!(samples.borrow().windows(2).any(|w| w[0] != w[1]));
        Ok((report, samples.into_inner()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn splitting_one_noise_cell_preserves_the_rc_tail_probability() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let n = b.node("rc");
    let (r, c, h) = (1000., 1e-12, 2e-10);
    b.resistor(n, GROUND, r);
    b.capacitor(n, GROUND, c);
    let fmax = 0.5 / (5. * h);
    let sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::BackwardEuler,
            noise_fmax: Some(fmax),
            white_noise_seed: Some(42),
            adaptive: false,
            initial_step: h,
            max_step: h,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    // Five BE steps integrate one Gaussian current over the entire cell.
    let decay = r * c / (r * c + h);
    let sigma = (4. * 1.380649e-23 * 300.15 * r * fmax).sqrt() * (1. - decay.powi(5));
    let sar = SarZoomController::new(SarZoomConfig::default(), 0.6)?;
    for stages in [1, 5] {
        let cfg = ProveConfig {
            population: 512,
            seed: 117,
            shifts: vec![vec![0.; stages]],
        };
        let report = prove(&sim, &sar, &cfg, |s, _, stage, _| {
            s.advance(((stage + 1) * (5 / stages)) as f64 * h)?;
            Ok(if stage + 1 < stages {
                Outcome::Continue { promising: false }
            } else if s.voltage(n) > 0.5 * sigma {
                Outcome::Failed
            } else {
                Outcome::Safe
            })
        })?;
        let Probability::Qualified { mixture, splitting } = report.probability() else {
            panic!("{report:?}");
        };
        eprintln!(
            "{stages} stage(s), mixture = {}, splitting = {}",
            mixture.probability(),
            splitting.probability()
        );
        for estimate in [mixture, splitting] {
            // P(Z > 0.5) = 0.30854. Five independent redraws give about 0.14.
            assert!(
                (estimate.probability() - 0.30854).abs() < 0.02,
                "{stages}: {report:?}"
            );
        }
    }
    Ok(())
}
