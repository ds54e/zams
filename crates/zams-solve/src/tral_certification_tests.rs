use super::*;
use crate::{Config, Method, Simulator};

// The quadratic fixture stamps g*v and H*v^2. At zero bias its charge tangent vanishes.
const H: f64 = 1. / 1048576.;
const G: f64 = 1. / 67108864.;

fn certified() -> TralConfig {
    TralConfig {
        certify: true,
        ..Default::default()
    }
}

fn quadratic(count: usize) -> Result<(CircuitBuilder, Vec<Node>)> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    let mut nodes = Vec::new();
    for i in 0..count {
        let p = b.node(&format!("p{i}"));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        nodes.push(p);
    }
    Ok((b, nodes))
}

#[test]
fn certified_charge_defect_accepts_equality_without_applying_the_correction() -> Result<()> {
    // At zero bias the mock contributes only leakage g to the tangent.
    // The built-in capacitor adds another g at k = 1/H. The missing k*Q
    // is v^2, below the KCL floor, but the voltage correction is v^2/(2g).
    let v = 2f64.powi(-22);
    let correction = v * v / (2. * G);
    let reltol = 2f64.powi(-10);
    let floor = correction - reltol * v;
    for (vntol, accepted) in [(floor, true), (floor.next_down(), false)] {
        let (mut b, nodes) = quadratic(1)?;
        b.capacitor(nodes[0], GROUND, H * G);
        b.set_newton_tolerances(reltol, 1e-12, vntol)?;
        let mut c = b.build()?;
        c.configure_tral(Some(certified()));
        c.begin_tral(None, 0., false);
        c.charges_at(0., &[0.])?;
        let anchor = c.finish_tral().unwrap();
        c.begin_tral(Some(&anchor), H, false);
        let (x, report) = c
            .factored_stage(H, &[0.], 1. / H, &[2. * G * v], &Backend::Sparse, &mut None)
            .map_err(|e| e.cause)?;
        let stats = c.tral_stats();
        assert_eq!(stats.certify_evals, 1);
        assert_eq!(stats.defect_wakes, u64::from(!accepted));
        assert_eq!(stats.wake_events, stats.defect_wakes);
        if accepted {
            assert_eq!(report.iterations, 1);
            assert_eq!(x[0].to_bits(), v.to_bits());
        } else {
            assert!(report.iterations > 1 && 0. < x[0] && x[0] < v);
        }
    }
    Ok(())
}

#[test]
fn certified_defect_wakes_only_the_remaining_latent_devices_once() -> Result<()> {
    let mut c = quadratic(3)?.0.build()?;
    let radius = 2f64.powi(-23);
    c.configure_tral(Some(TralConfig {
        rho_v: radius,
        ..certified()
    }));
    c.begin_tral(None, 0., false);
    c.charges_at(0., &[0.; 3])?;
    let anchor = c.finish_tral().unwrap();
    c.begin_tral(Some(&anchor), H, false);
    // All three use the affine tangent. The unlimited sample wakes the
    // first by radius, leaving one exactly on the boundary and one idle.
    let history = [4. * radius, radius, 0.].map(|v| v * G);
    let (_, report) = c
        .factored_stage(H, &[0.; 3], 1. / H, &history, &Backend::Sparse, &mut None)
        .map_err(|e| e.cause)?;
    assert!(report.iterations > 1);
    let stats = c.tral_stats();
    assert_eq!(stats.latent_hits, 3);
    assert_eq!(stats.certify_evals, 2);
    assert_eq!(stats.wake_events, 3);
    assert_eq!(stats.defect_wakes, 1);
    let refreshed = c.finish_tral().unwrap();
    for a in refreshed.anchors.iter() {
        assert_eq!(a.as_ref().unwrap().step, refreshed.step);
    }
    Ok(())
}

fn trace(sim: &mut Simulator, steps: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    for _ in 0..steps {
        sim.step(16. * H)?;
        bits.push(sim.trajectory_hash);
        bits.extend(
            sim.x
                .iter()
                .chain(sim.accepted_charge())
                .chain(sim.accepted_qdot())
                .map(|v| v.to_bits()),
        );
    }
    Ok(bits)
}

// Only the last device, in a partial scatter batch, sees the pulse. Both
// edges stay inside the radius. At k = 1/H the missed current is V^2.
const V: f64 = 1. / 16384.;

fn defect_pulse(osdi_workers: usize, certify: bool) -> Result<(Simulator, Vec<Node>, Node)> {
    let (mut b, nodes) = quadratic(20 * 64 + 1)?;
    let (&driven, idle) = nodes.split_last().unwrap();
    for &p in idle {
        b.resistor(p, GROUND, 1.);
    }
    let branch = b.voltage(
        driven,
        GROUND,
        Source::Pwl(vec![
            (0., 0.),
            (2. * H, 0.),
            (3. * H, V),
            (4. * H, V),
            (5. * H, 0.),
        ]),
    );
    let config = Config {
        osdi_workers,
        method: Method::BackwardEuler,
        backend: Backend::Sparse,
        adaptive: false,
        initial_step: H,
        max_step: H,
        tral: Some(TralConfig {
            certify,
            ..Default::default()
        }),
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    trace(&mut sim, 2)?;
    assert!(sim.active_tral_rows().is_empty());
    assert!(sim.tral_stats().latent_hits > 0);
    assert_eq!(sim.tral_stats().wake_events, 0);
    Ok((sim, nodes, branch))
}

#[test]
fn certified_tail_defect_wakes_the_whole_latent_set_once() -> Result<()> {
    for certify in [false, true] {
        let (mut sim, nodes, branch) = defect_pulse(1, certify)?;
        let p = nodes.last().unwrap().0;
        let before = sim.tral_stats();
        sim.step(16. * H)?;
        let after = sim.tral_stats();
        let count = if certify { nodes.len() as u64 } else { 0 };
        assert_eq!(after.certify_evals - before.certify_evals, count);
        assert_eq!(after.defect_wakes, u64::from(certify));
        assert_eq!(after.wake_events, count);
        assert_eq!(sim.active_tral_rows(), if certify { nodes } else { vec![] });
        let displacement = if certify { V * V } else { 0. };
        assert_eq!(sim.x[p].to_bits(), V.to_bits());
        assert_eq!(
            sim.accepted_charge()[p].to_bits(),
            (H * displacement).to_bits()
        );
        assert_eq!(sim.x[branch.0].to_bits(), (-G * V - displacement).to_bits());
    }
    Ok(())
}

#[test]
fn certified_snapshot_restores_latent_anchors_before_a_defect_wake() -> Result<()> {
    let run = |workers| -> Result<_> {
        let (mut sim, nodes, _) = defect_pulse(workers, true)?;
        let mark = sim.snapshot()?;
        let expected = trace(&mut sim, 3)?;
        let work = sim.tral_stats();
        assert_eq!(work.defect_wakes, 2);
        assert_eq!(work.wake_events, 2 * nodes.len() as u64);
        assert_eq!(sim.active_tral_rows(), nodes);

        // Snapshot rollback rewinds the trajectory. Native work includes
        // the discarded path, so each edge must be counted again on replay.
        sim.restore(&mark)?;
        assert_eq!(sim.tral_stats(), work);
        assert!(sim.active_tral_rows().is_empty());
        assert_eq!(
            sim.accepted_qdot()[nodes[0].0].to_bits(),
            (-0.0_f64).to_bits()
        );
        assert_eq!(trace(&mut sim, 3)?, expected);
        assert_eq!(sim.tral_stats().defect_wakes, 2 * work.defect_wakes);
        assert_eq!(sim.tral_stats().wake_events, 2 * work.wake_events);
        Ok((expected, work, sim.tral_stats()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn certified_disk_restart_reuses_the_defect_refreshed_anchor() -> Result<()> {
    let run = |workers| -> Result<_> {
        let (mut sim, nodes, branch) = defect_pulse(workers, true)?;
        let mut bits = trace(&mut sim, 1)?;
        let saved = sim.tral_stats();
        assert_eq!(saved.defect_wakes, 1);
        let mut disk = Vec::new();
        sim.save_analog(&mut disk)?;
        let (mut restart, _) = Simulator::from_analog_checkpoint(
            sim.circuit.worker_clone()?,
            sim.config.clone(),
            true,
            &disk[..],
        )?;
        assert_eq!(restart.tral_stats(), saved);
        assert_eq!(restart.active_tral_rows(), nodes);
        assert_eq!(
            restart.accepted_qdot()[nodes[0].0].to_bits(),
            (-0.0_f64).to_bits()
        );
        let mut round_trip = Vec::new();
        restart.save_analog(&mut round_trip)?;
        assert_eq!(round_trip, disk);

        // The plateau reuses the new tangent. The falling edge must wake
        // again and discharge the exact charge saved on the rising edge.
        for (wakes, current) in [(1, -G * V), (2, V * V)] {
            let expected = trace(&mut sim, 1)?;
            assert_eq!(trace(&mut restart, 1)?, expected);
            bits.extend(expected);
            assert_eq!(restart.x[branch.0].to_bits(), current.to_bits());
            let stats = restart.tral_stats();
            assert_eq!(stats, sim.tral_stats());
            assert_eq!(stats.defect_wakes, wakes);
            assert_eq!(stats.wake_events, wakes * nodes.len() as u64);
            assert_eq!(restart.active_tral_rows().is_empty(), wakes == 1);
        }
        Ok((bits, sim.tral_stats()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn certified_disk_restart_preserves_the_last_latent_step_across_workers() -> Result<()> {
    // Supply a full scatter grain per worker. The small ramp keeps every
    // device inside its radius with a nonzero quadratic charge defect.
    let count = 20 * 64 + 1; // Include a partial final scatter batch.
    let (mut b, nodes) = quadratic(count)?;
    for &p in &nodes {
        b.resistor(p, GROUND, 1.);
        b.current(GROUND, p, Source::Pwl(vec![(0., 0.), (16. * H, H)]));
    }
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            osdi_workers,
            method: Method::Gear2,
            backend: Backend::Sparse,
            adaptive: false,
            initial_step: H,
            max_step: H,
            tral: Some(TralConfig {
                max_latent_steps: 2,
                ..certified()
            }),
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
        let mut bits = trace(&mut sim, 2)?;
        let saved = sim.tral_stats();
        assert!(saved.certify_evals > 0 && saved.latent_hits > 0);
        let context = b"TRALCERT\0\xff";
        let mut disk = Vec::new();
        sim.save_analog_with_context(&mut disk, context)?;
        let (mut restart, restored) =
            Simulator::from_analog_checkpoint(c.worker_clone()?, config, true, &disk[..])?;
        assert_eq!(restored, context);
        assert_eq!(restart.tral_stats(), saved);

        // The anchor from step 1 may serve step 3, expires at step 4,
        // and must be available again for step 5.
        let mut work = vec![saved];
        for step in 3..=5 {
            let expected = trace(&mut sim, 1)?;
            assert_eq!(trace(&mut restart, 1)?, expected);
            bits.extend(expected);
            let stats = sim.tral_stats();
            assert_eq!(restart.tral_stats(), stats);
            assert_eq!(stats.defect_wakes, 0);
            assert_eq!(stats.wake_events, if step == 3 { 0 } else { count as u64 });
            assert_eq!(
                stats.certify_evals > work.last().unwrap().certify_evals,
                step != 4
            );
            work.push(stats);
            for &p in &nodes {
                let v = restart.voltage(p);
                assert_eq!(
                    restart.accepted_charge()[p.0].to_bits(),
                    (H * v * v).to_bits()
                );
            }
        }
        Ok((bits, work))
    };
    let serial = run(1)?;
    for workers in [2, 7, 20] {
        assert_eq!(run(workers)?, serial, "{workers} workers");
    }
    Ok(())
}

#[test]
fn certified_radius_neighbors_expire_on_different_steps_after_restart() -> Result<()> {
    // The voltage sources fix the candidate exactly. At k = 1/H the
    // current correction v^2 is small enough to pass certification.
    let radius = 2f64.powi(-23);
    let (mut b, nodes) = quadratic(129)?;
    let mut boundary = Vec::new();
    let mut outside = Vec::new();
    for (i, &p) in nodes.iter().enumerate() {
        let v = if i % 2 == 0 {
            boundary.push(p);
            radius
        } else {
            outside.push(p);
            radius.next_up()
        };
        let v = if i % 4 < 2 { v } else { -v };
        b.voltage(p, GROUND, Source::Pwl(vec![(0., 0.), (H, 0.), (2. * H, v)]));
    }
    let circuit = b.build()?;
    let run = |osdi_workers, reader_workers| -> Result<_> {
        let config = Config {
            osdi_workers,
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            adaptive: false,
            initial_step: H,
            max_step: H,
            tral: Some(TralConfig {
                rho_v: radius,
                max_latent_steps: 1,
                ..certified()
            }),
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config.clone(), vec![], true)?;
        let mut bits = trace(&mut sim, 2)?;
        assert_eq!(sim.active_tral_rows(), outside);
        for &p in &boundary {
            assert_eq!(sim.voltage(p).abs().to_bits(), radius.to_bits());
            assert_eq!(
                sim.accepted_charge()[p.0].to_bits(),
                (H * radius * radius).to_bits()
            );
        }
        for &p in &outside {
            assert_eq!(sim.voltage(p).abs().to_bits(), radius.next_up().to_bits());
        }
        let saved = sim.tral_stats();
        assert_eq!(saved.wake_events, outside.len() as u64);
        assert!(saved.certify_evals >= boundary.len() as u64);
        assert_eq!(saved.defect_wakes, 0);

        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        let (mut disk, _) =
            Simulator::from_analog_checkpoint(circuit.worker_clone()?, config, true, &bytes[..])?;
        assert_eq!(disk.tral_stats(), saved);
        // Validate the writer's budget first, then switch both the
        // integrator and native workspace as the analog CLI does.
        disk.config.osdi_workers = reader_workers;
        disk.circuit.set_osdi_workers(reader_workers);
        let mut packed = disk.worker_clone(&sim.checkpoint(&[])?)?;
        for restart in [&disk, &packed] {
            assert_eq!(restart.active_tral_rows(), outside);
        }
        // Only the step-1 anchors expire at step 3. The devices that
        // crossed the radius at step 2 expire one step later.
        for active in [&boundary, &outside] {
            let expected = trace(&mut sim, 1)?;
            assert_eq!(&sim.active_tral_rows(), active);
            for restart in [&mut disk, &mut packed] {
                assert_eq!(trace(restart, 1)?, expected);
                assert_eq!(&restart.active_tral_rows(), active);
            }
            assert_eq!(disk.tral_stats(), sim.tral_stats());
            bits.extend(expected);
        }
        Ok((bits, sim.tral_stats()))
    };
    assert_eq!(run(1, 20)?, run(20, 1)?);
    Ok(())
}

#[test]
fn certified_zero_radius_keeps_its_sign_in_both_checkpoint_keys() -> Result<()> {
    // Both signs admit a stationary device, but the configuration
    // fingerprint must still distinguish the two IEEE representations.
    let circuit = quadratic(1)?.0.build()?;
    let make = |rho_v| {
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: H,
            max_step: H,
            tral: Some(TralConfig {
                rho_v,
                ..certified()
            }),
            ..Default::default()
        };
        Simulator::new(circuit.worker_clone()?, config, vec![], true)
    };
    let mut negative = make(-0.)?;
    let mut positive = make(0.)?;
    assert_eq!(trace(&mut negative, 2)?, trace(&mut positive, 2)?);
    assert!(negative.tral_stats().certify_evals > 0);
    assert_eq!(negative.tral_stats(), positive.tral_stats());
    let cp = negative.checkpoint(&[])?;
    let mut bytes = Vec::new();
    negative.save_analog(&mut bytes)?;
    trace(&mut positive, 1)?;
    let mut before = Vec::new();
    positive.save_analog(&mut before)?;
    assert!(positive.resume(&cp).is_err());
    assert!(positive.restart_analog(&bytes[..]).is_err());
    let mut after = Vec::new();
    positive.save_analog(&mut after)?;
    assert_eq!(after, before);
    let mut restart = make(-0.)?;
    restart.restart_analog(&bytes[..])?;
    assert_eq!(trace(&mut restart, 2)?, trace(&mut negative, 2)?);
    Ok(())
}

#[test]
fn certified_tral_chord_wakes_on_charge_defect_and_rebuilds() -> Result<()> {
    let mut c = quadratic(1)?.0.build()?;
    c.chord_depth = 4;
    c.configure_tral(Some(certified()));
    c.begin_tral(None, 0., false);
    c.charges_at(0., &[0.])?;
    let anchor = c.finish_tral().unwrap();
    c.begin_tral(Some(&anchor), H, false);
    c.stage(H / 2., &[0.], 1. / H, &[0.], &Backend::Sparse)?;
    c.arm_stage_tangent();
    let before = c.tral_stats();
    // The affine correction is small and inside the radius, but its
    // omitted v^2 term implies a correction above the voltage floor.
    let v = 2f64.powi(-22);
    let (end, _) = c.stage(H, &[0.], 1. / H, &[G * v], &Backend::Sparse)?;
    assert!(0. < end[0] && end[0] < v);
    let stats = c.tral_stats();
    // Both the chord predictor and its unlimited candidate use the native law.
    assert_eq!(stats.certify_evals - before.certify_evals, 2);
    assert_eq!(stats.defect_wakes, 1);
    let w = c.workspace.lock().unwrap();
    assert_eq!(w.chords.entries, 1);
    assert_eq!(w.chords.accepted, 0);
    assert!(w.stage_tangent.is_none());
    Ok(())
}
