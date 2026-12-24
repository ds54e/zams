//! Exercise the actual Newton, integration and CoSim rollback paths.
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

use std::path::Path;
use zams_solve::{api::*, linear::Backend, *};

fn circuit(delay: bool, copies: usize, cap: f64, bridge: bool) -> Result<(Circuit, Node)> {
    let dir = native::build_dir();
    let path = dir.join("events.osdi");
    let mut flags = vec!["-DSTRIDE=400", "-DCONTRACT", "-DNO_NOISE"];
    if delay {
        flags.push("-DCONTRACT_DELAY");
    }
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_compat.c"),
        &path,
        &flags,
    );
    let mut b = CircuitBuilder::new();
    // SAFETY: this test builds the checked-in analytic C fixture.
    unsafe {
        b.load_osdi_library(&path)?;
    }
    let out = b.node("out");
    for _ in 0..copies {
        b.add_osdi_instance("resistor_2", &[], &[], &[], &[out, GROUND], 27.)?;
    }
    if cap > 0. {
        b.capacitor(out, GROUND, cap);
    }
    if bridge {
        b.l2e(SsL2e::new(out, out, GROUND, 1e3, Coupling::Pin4));
    }
    Ok((b.build()?, out))
}

fn config(workers: usize) -> Config {
    Config {
        initial_step: 0.5,
        max_step: 0.5,
        adaptive: false,
        method: Method::BackwardEuler,
        osdi_workers: workers,
        ..Default::default()
    }
}

fn bits(sim: &Simulator) -> Vec<u64> {
    std::iter::once(sim.time.to_bits())
        .chain(
            sim.x
                .iter()
                .chain(sim.accepted_osdi_states(0).unwrap_or_default())
                .map(|x| x.to_bits()),
        )
        .collect()
}

#[test]
fn transition_lands_on_native_knots_and_finishes_once_across_workers() -> Result<()> {
    let (c, out) = circuit(false, 512, 0., false)?;
    let run = |workers| -> Result<_> {
        let mut s = Simulator::new(c.worker_clone()?, config(workers), vec![], true)?;
        assert_eq!(&s.accepted_osdi_states(0).unwrap()[2..4], &[1., 0.]);
        let mut trace = vec![];
        while s.time < 0.5 {
            s.step(0.5)?;
            trace.push(bits(&s));
        }
        let times: Vec<_> = trace.iter().map(|b| f64::from_bits(b[0])).collect();
        assert_eq!(&times[..2], &[0.125, 0.1875]);
        assert!(times.contains(&0.4375), "{times:?}");
        assert!((s.voltage(out) - 1.).abs() < 1e-8);
        s.finish_transient()?;
        s.finish_transient()?;
        assert_eq!(&s.accepted_osdi_states(0).unwrap()[2..4], &[1., 1.]);
        trace.push(bits(&s));
        Ok(trace)
    };
    assert_eq!(run(1)?, run(8)?);
    Ok(())
}

#[test]
fn delay_lands_on_shifted_input_mesh_and_rewinds_zero_ulp() -> Result<()> {
    let (c, out) = circuit(true, 1, 0., false)?;
    let mut s = Simulator::new(c, config(1), vec![], true)?;
    s.step(0.125)?;
    let saved = s.snapshot()?;
    let run = |s: &mut Simulator| -> Result<_> {
        let mut trace = vec![];
        for end in [0.25, 0.375, 0.5] {
            s.step(0.5)?;
            assert_eq!(s.time, end);
            assert!((s.voltage(out) - (end - 0.25)).abs() < 1e-8);
            trace.push(bits(s));
        }
        Ok(trace)
    };
    let clean = run(&mut s)?;
    s.restore(&saved)?;
    assert_eq!(clean, run(&mut s)?);
    Ok(())
}

#[test]
fn cosim_invalidation_restores_hidden_state_and_replays_identical_step() -> Result<()> {
    let (c, _) = circuit(false, 1, 0., true)?;
    let sim = Simulator::new(c, config(1), vec![], true)?;
    let start = bits(&sim);
    let mut bridge = AnalogSolverBridge::new(sim, 1. / 128., 64)?;
    bridge.add_producer(1);
    bridge.bind_input(0, 0)?;
    let mut reference = None;
    for generation in 0..3 {
        bridge.certify(PhysTime(0), PhysTime::at(SvTick(64)), generation, &[1])?;
        let advanced = bits(bridge.simulator());
        assert_ne!(advanced, start);
        assert_eq!(*reference.get_or_insert(advanced.clone()), advanced);
        bridge.invalidate(generation + 1, &[0])?;
        assert_eq!(start, bits(bridge.simulator()));
    }
    Ok(())
}

#[test]
fn lte_retry_commits_exactly_one_hidden_update_per_accepted_step() -> Result<()> {
    let (c, _) = circuit(false, 1, 0.0001, false)?;
    let mut cfg = config(1);
    cfg.adaptive = true;
    cfg.method = Method::TrBdf2;
    cfg.rtol = 1e-4;
    let mut clean = Simulator::new(c.worker_clone()?, cfg.clone(), vec![], true)?;
    let mut s = Simulator::new(c, cfg, vec![], true)?;
    while s.time < 0.5 {
        s.step(0.5)?;
        clean.step(s.time)?;
        assert_eq!(bits(&s), bits(&clean));
    }
    assert!(s.stats.rejection_reasons.lte > 0);
    assert_eq!(clean.stats.rejected, 0);
    assert_eq!(
        s.accepted_osdi_states(0).unwrap()[0],
        7. + s.stats.accepted as f64
    );
    Ok(())
}

#[test]
fn failed_newton_step_retries_from_clean_accepted_history() -> Result<()> {
    let (c, _) = circuit(false, 1, 0., false)?;
    let run = |reject| -> Result<_> {
        let mut s = Simulator::new(c.worker_clone()?, config(1), vec![], true)?;
        s.advance(0.8125)?;
        if reject {
            let before = bits(&s);
            assert!(s.step(0.875).is_err());
            assert_eq!(bits(&s), before);
        }
        s.step(0.84375)?;
        Ok(bits(&s))
    };
    assert_eq!(run(true)?, run(false)?);
    Ok(())
}

#[test]
fn fresh_simulators_do_not_inherit_native_state_or_lifecycle_counts() -> Result<()> {
    let (c, _) = circuit(false, 1, 0., false)?;
    let run = || -> Result<_> {
        let mut sim = Simulator::new(c.clone(), config(1), vec![], true)?;
        let state = sim.accepted_osdi_states(0).unwrap();
        assert_eq!(state[0], 7.);
        assert_eq!(&state[2..4], &[1., 0.]);
        let mut trace = vec![bits(&sim)];
        while sim.time < 0.5 {
            sim.step(0.5)?;
            trace.push(bits(&sim));
        }
        sim.finish_transient()?;
        trace.push(bits(&sim));
        Ok(trace)
    };
    assert_eq!(run()?, run()?);
    Ok(())
}

#[test]
fn absdelay_rejects_frequency_domain_analyses() -> Result<()> {
    use zams_solve::floquet::{ForcedOrbit, Shooting};
    let (c, out) = circuit(true, 1, 0., false)?;
    let sim = Simulator::new(c.worker_clone()?, config(1), vec![], true)?;
    for err in [
        ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 1.,
                max_newton: 4,
                atol: 1e-9,
                rtol: 1e-8,
            },
        )
        .err(),
        c.ac_jacobians(0., &c.initial()).err(),
        c.xf_sweep(&[1e9], (out, GROUND), &Backend::Auto).err(),
        c.pole_zero(None, (out, GROUND)).err(),
        c.harmonic_balance(1., 1).err(),
        c.port_sweep(&[1e9], &Backend::Auto).err(),
        c.stb_sweep(&[1e9], "test", &Backend::Auto).err(),
        c.ac_sensitivity(&[1e9], (out, GROUND), &Backend::Auto)
            .err(),
        c.dc_sensitivity((out, GROUND), &Backend::Auto).err(),
        c.noise_sensitivity(&[1e9], (out, GROUND), None, &Backend::Auto)
            .err(),
        c.wire_sensitivity((out, GROUND), &[], &[(out, GROUND)], &[], 1)
            .err(),
        c.wire_sensitivity((out, GROUND), &[1e9], &[(out, GROUND)], &[], 1)
            .err(),
    ] {
        let message = err.expect("absdelay requires a phase stamp").to_string();
        assert!(message.contains("absdelay"), "{message}");
    }
    Ok(())
}

#[test]
fn cosim_finishes_each_island_once_at_the_declared_stop() -> Result<()> {
    let (c, _) = circuit(false, 1, 0., false)?;
    let sim = || Simulator::new(c.clone(), config(1), vec![], true);
    let mut bridge = AnalogSolverBridge::new(sim()?, 1. / 128., 64)?;
    bridge.add_group(sim()?)?;
    let stop = PhysTime::at(SvTick(37));
    bridge.stop_at(stop)?;
    bridge.seal(SvTick(16), PhysTime::at(SvTick(16)))?;
    bridge.seal(SvTick(37), stop)?;
    for i in 0..2 {
        let sim = bridge.group(i).unwrap();
        assert_eq!(sim.time, 37. / 128.);
        assert_eq!(&sim.accepted_osdi_states(0).unwrap()[2..4], &[1., 0.]);
    }
    bridge.finish_transient()?;
    bridge.finish_transient()?;
    for i in 0..2 {
        let sim = bridge.group(i).unwrap();
        assert_eq!(&sim.accepted_osdi_states(0).unwrap()[2..4], &[1., 1.]);
    }
    Ok(())
}

#[test]
fn absdelay_matches_tap_in_feedback() -> Result<()> {
    let path = native::build_dir().join("phase.osdi");
    native::compile(
        &Path::new(env!("CARGO_MANIFEST_DIR")).join("../zams-osdi/tests/osdi_mock/mock_compat.c"),
        &path,
        &[
            "-DSTRIDE=400",
            "-DCONTRACT",
            "-DCONTRACT_DELAY",
            "-DAC_DELAY",
            "-DNO_NOISE",
        ],
    );
    for resistances in [&[500.][..], &[1000.], &[1000., 1250.]] {
        let run = |native: bool| -> Result<_> {
            let mut b = CircuitBuilder::new();
            if native {
                // SAFETY: compiled above from the repository fixture.
                unsafe {
                    b.load_osdi_library(&path)?;
                }
            }
            let input = b.node("in");
            let out = b.node("out");
            b.named_voltage("vin", input, GROUND, Source::Dc(0.), Complex64::new(1., 0.))?;
            b.resistor(input, out, 100.);
            for &r in resistances {
                if native {
                    b.add_osdi_instance(
                        "resistor_2",
                        &[("R".into(), r)],
                        &[],
                        &[],
                        &[out, GROUND],
                        27.,
                    )?;
                } else {
                    let tap = b.delay_tap((r - 500.) * 0.5e-12)?;
                    b.vccs(tap.a, GROUND, out, GROUND, -1.);
                    b.vccs(out, GROUND, out, GROUND, 1. / r);
                    b.vccs(out, GROUND, tap.y, GROUND, -0.001);
                }
            }
            let c = b.build()?;
            let hz = [0., 1e9, 2e9, 40e9];
            let ac = c.map_ac_frequencies(&hz, Some("vin"), 1, &Backend::Sparse, |p| p.x[out.0])?;
            // Noise grids require positive Hz. Zero delay exercises phase zero.
            let noise = c.noise_sweep(&hz[1..], (out, GROUND), "vin", &Backend::Sparse)?;
            Ok((ac, noise))
        };
        let (a, n) = run(true)?;
        let (b, m) = run(false)?;
        for (x, y) in a.iter().zip(b) {
            assert!((*x - y).abs() <= 1e-12, "{x:?} vs {y:?}");
        }
        for (x, y) in n.iter().zip(m) {
            assert!((x.output_psd / y.output_psd - 1.).abs() <= 1e-12);
        }
    }
    Ok(())
}
