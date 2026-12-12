use super::{clock_noise_load, H};
use zams_solve::{api::*, *};

fn bridge(template: &Circuit, workers: usize) -> Result<AnalogSolverBridge> {
    let island = |step, seed, fmax| {
        Simulator::new(
            template.worker_clone()?,
            Config {
                method: Method::Gear2,
                initial_step: step,
                max_step: step,
                adaptive: false,
                osdi_workers: workers,
                white_noise_seed: Some(seed),
                noise_fmax: Some(fmax),
                ..Config::default()
            },
            vec![],
            true,
        )
    };
    let mut b = AnalogSolverBridge::new(island(H / 4., 37, 0.5 / H)?, H, 4)?;
    b.add_group(island(H / 2., 73, 0.25 / H)?)?;
    b.stop_at(PhysTime::at(SvTick(6)))?;
    Ok(b)
}

#[derive(Debug, Default, PartialEq, Eq)]
struct Trace {
    // Per-island dense endpoints include both accepted and clipped steps.
    mesh: [Vec<(PhysTime, u64)>; 2],
    seals: Vec<([u64; 2], u64)>,
}

fn noisy_run(template: &Circuit, node: Node, workers: usize, restart: bool) -> Result<Trace> {
    let mut b = bridge(template, workers)?;
    let mut trace = Trace::default();
    for ticks in [0.375, 0.875, 1., 1.625, 2.5, 4.125, 6.] {
        let cut = PhysTime::from_sec(ticks * H, H)?;
        b.seal_with_dense_groups(cut, |i, span| {
            let voltage = span.step.node_at(node, span.fraction(span.end));
            trace.mesh[i].push((span.end, voltage.to_bits()));
        })?;
        let observe = |b: &AnalogSolverBridge| -> Result<_> {
            Ok((
                [
                    b.group_voltage_at(0, cut, node)?.to_bits(),
                    b.group_voltage_at(1, cut, node)?.to_bits(),
                ],
                b.committed_trajectory_hash(),
            ))
        };
        let sealed = observe(&b)?;
        if restart && [0.875, 2.5].contains(&ticks) {
            // The first cut straddles both meshes mid-cell. The second is
            // an accepted endpoint on both meshes with held noise currents.
            let mut bytes = Vec::new();
            b.checkpoint()?.write_to(&mut bytes)?;
            assert!(bytes.starts_with(b"ZAMSBRCKP1"));
            let mut fresh = bridge(template, workers)?;
            fresh.restore_checkpoint(&BridgeCheckpoint::read_from(bytes.as_slice())?)?;
            assert_eq!(fresh.pinned_time(), cut);
            assert_eq!(observe(&fresh)?, sealed);
            b = fresh;
        }
        trace.seals.push(sealed);
    }
    Ok(trace)
}

#[test]
fn noisy_multi_group_bridge_checkpoint_replays_at_zero_ulp_with_1_and_20_workers() -> Result<()> {
    let (template, load) = clock_noise_load(0.)?;
    let reference = noisy_run(&template, load, 1, false)?;
    // With no deterministic drive, changing nonzero voltages witness active
    // noise in each island. Different seeds and grids distinguish the groups.
    for mesh in &reference.mesh {
        assert!(mesh.windows(2).any(|w| w[0].1 != w[1].1));
        assert!(mesh
            .iter()
            .all(|&(_, bits)| f64::from_bits(bits).is_finite()));
    }
    assert_ne!(
        reference.seals.last().unwrap().0[0],
        reference.seals.last().unwrap().0[1]
    );
    assert_eq!(noisy_run(&template, load, 1, true)?, reference);
    for restart in [false, true] {
        assert_eq!(noisy_run(&template, load, 20, restart)?, reference);
    }
    Ok(())
}

#[derive(Debug, Default, PartialEq, Eq)]
struct RampTrace {
    mesh: Vec<(usize, PhysTime, PhysTime, u64)>,
    events: Vec<AmsBoundaryEvent>,
    seals: Vec<([PortWords; 2], u64, u64)>,
    intervals: [u64; 2],
}

#[derive(Debug, PartialEq, Eq)]
struct PortWords {
    voltage: u64,
    charge: u64,
    readback: (u64, u64),
}

fn ramp_run(
    template: &Circuit,
    node: Node,
    port: NortonPortId,
    workers: usize,
    restart: bool,
) -> Result<RampTrace> {
    let build = || -> Result<_> {
        let mut b = bridge(template, workers)?;
        for part in 0..2 {
            b.bind_norton_port(
                part,
                part as u32,
                port,
                AmsDriverHandle {
                    net: AmsSignalId(part),
                    ordinal: 1,
                },
            )?;
            b.enable_dense_stream(part)?;
        }
        Ok(b)
    };
    let mut b = build()?;
    let mut trace = RampTrace {
        events: b.open(SvTick(0))?,
        ..Default::default()
    };
    let mut generation = 0;
    for ticks in [0.375, 0.5, 0.875, 1.625, 2.375, 3., 4.125, 6.] {
        let cut = PhysTime::from_sec(ticks * H, H)?;
        let mut lower = b.pinned_time();
        loop {
            match b.certify(lower, cut, generation, &[0, 1])? {
                Certification::Pending => continue,
                Certification::Clear(_) => break,
                Certification::Earliest(events) => {
                    lower = events[0].at;
                    trace.events.extend(events);
                }
            }
        }
        trace.events.extend(b.settle(cut, generation, &[])?);
        // Start, preempt, then release both stamps before they reach their targets.
        let targets = match ticks {
            0.5 => Some([(0.125, 0.125), (0.25, -0.125)]),
            1.625 => Some([(0.0625, -0.25), (0.375, 0.125)]),
            3. => Some([(0., 0.); 2]),
            _ => None,
        };
        if let Some(targets) = targets {
            let batch: Vec<_> = targets
                .into_iter()
                .enumerate()
                .map(|(part, (g, j))| BoundaryChange {
                    slot: part as u32,
                    value: AmsValue::norton(g, j),
                    strength: vec![],
                    forced_bits: vec![],
                })
                .collect();
            generation += 1;
            b.invalidate(generation, &[0, 1])?;
            trace.events.extend(b.settle(cut, generation, &batch)?);
        }
        b.seal_with_dense_groups(cut, |i, span| {
            let v = span.step.node_at(node, span.fraction(span.end));
            trace.mesh.push((i, span.start, span.end, v.to_bits()));
        })?;
        let observe = |b: &AnalogSolverBridge| -> Result<_> {
            let words = |part: usize| -> Result<_> {
                let (v, i) = b.norton_port_readback(part as u32, part as u32)?.unwrap();
                Ok(PortWords {
                    voltage: b.group_voltage_at(part, cut, node)?.to_bits(),
                    charge: b.norton_port_charge(part, port)?.to_bits(),
                    readback: (v.to_bits(), i.to_bits()),
                })
            };
            Ok((
                [words(0)?, words(1)?],
                b.committed_trajectory_hash(),
                b.event_hash(),
            ))
        };
        let sealed = observe(&b)?;
        if ticks == 0.375 {
            // Before either drive, only the independent held noise moves the pads.
            for port in &sealed.0 {
                let v = f64::from_bits(port.voltage);
                assert!(v.is_finite() && v != 0.);
            }
            assert_ne!(sealed.0[0].voltage, sealed.0[1].voltage);
        }
        if ticks == 0.5 {
            // Search for an unrelated producer so the queued Norton crossings
            // do not end lookahead before the small rollback rings overflow.
            let ahead = PhysTime::at(SvTick(6));
            assert_eq!(
                b.search_prefix_slice(ahead, &[99], 128)?,
                PrefixSearch::Clear
            );
            assert!(b.mesh_evictions() > 0);
        }
        if restart && [0.875, 2.375, 4.125].contains(&ticks) {
            let mut bytes = Vec::new();
            b.checkpoint()?.write_to(&mut bytes)?;
            assert!(bytes.starts_with(b"ZAMSBRCKP1"));
            b = build()?;
            b.restore_checkpoint(&BridgeCheckpoint::read_from(bytes.as_slice())?)?;
            assert_eq!(b.pinned_time(), cut);
            assert_eq!(observe(&b)?, sealed);
        }
        trace.seals.push(sealed);
    }
    for part in 0..2 {
        let stats = b.group(part).unwrap().conservation_stats;
        assert!(stats.intervals > 2);
        assert_eq!(
            [stats.r_v, stats.r_i, stats.r_q, stats.r_e].map(f64::to_bits),
            [0; 4]
        );
        trace.intervals[part] = stats.intervals;
        assert!(
            trace
                .events
                .iter()
                .filter(|e| e.part == part as u32)
                .count()
                > 4
        );
        assert_ne!(b.norton_port_charge(part, port)?, 0.);
    }
    assert_eq!(event_log_hash(&trace.events), b.event_hash());
    Ok(trace)
}

#[test]
fn noisy_multi_group_mid_ramp_checkpoints_replay_at_zero_ulp() -> Result<()> {
    let (mut builder, node) = super::clock_noise_builder(0.)?;
    let port = builder.norton_port_with_ramp(node, None, 0.05, 0., 2. * H)?;
    let circuit = builder.build()?;
    let reference = ramp_run(&circuit, node, port, 1, false)?;
    for (workers, restart) in [(1, true), (20, false), (20, true)] {
        let actual = ramp_run(&circuit, node, port, workers, restart)?;
        // AmsBoundaryEvent equality compares its ordering key. Check the
        // delivered words as well as the independently accumulated event hash.
        for (a, b) in actual.events.iter().zip(&reference.events) {
            assert_eq!(
                (&a.drive, a.driver, a.generation),
                (&b.drive, b.driver, b.generation)
            );
        }
        assert_eq!(actual, reference);
    }
    Ok(())
}

#[test]
fn flicker_bridge_rollback_and_restart_are_bit_exact() -> Result<()> {
    // Include 20 chunks of native white noise alongside a diode whose
    // flicker power stays nonzero even at the zero-volt operating point.
    let (mut b, v) = super::clock_noise_builder(0.)?;
    b.diode_model(
        v,
        GROUND,
        DiodeModel {
            kf: 1e-8,
            af: 0.,
            ..Default::default()
        },
    )?;
    let template = b.build()?;
    let expected = noisy_run(&template, v, 1, false)?;
    assert_ne!(expected, noisy_run(&clock_noise_load(0.)?.0, v, 1, false)?);
    for (workers, restart) in [(1, true), (20, false), (20, true)] {
        assert_eq!(noisy_run(&template, v, workers, restart)?, expected);
    }
    Ok(())
}
