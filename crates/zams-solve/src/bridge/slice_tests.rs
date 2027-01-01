use super::*;
use crate::{cross, CircuitBuilder, Config, Method, Node, Source, SsL2e, Threshold, GROUND};

fn at(t: f64) -> PhysTime {
    PhysTime::from_sec(t, 1.).unwrap()
}

fn config(seed: Option<u64>) -> Config {
    Config {
        method: Method::BackwardEuler,
        adaptive: false,
        initial_step: 0.25,
        max_step: 0.25,
        white_noise_seed: seed,
        noise_fmax: seed.map(|_| 0.5), // One-second cells.
        ..Config::default()
    }
}

// The guard crosses on the outgoing side of the PWL corner. The RC load
// carries resistor noise and provides a separate observable for replay.
pub(super) fn ramp(part: u32, seed: Option<u64>) -> Result<Simulator> {
    let mut c = CircuitBuilder::new();
    let p = c.node("ramp");
    let v = c.node("load");
    c.voltage(
        p,
        GROUND,
        Source::Pwl(vec![(0., 0.), (0.25, 0.25), (3., 3.)]),
    );
    c.resistor(v, GROUND, 50.);
    c.capacitor(v, GROUND, 0.01);
    c.l2e(SsL2e::new(p, v, GROUND, 50., Coupling::Pin4));
    let guard = cross(
        p,
        Threshold::Absolute {
            low: 0.25,
            high: 0.25,
        },
        part,
        part,
        AmsDriverHandle {
            net: AmsSignalId(part as usize),
            ordinal: 0,
        },
    );
    Simulator::new(c.build()?, config(seed), vec![guard], false)
}

#[test]
fn prefix_slice_budgets_all_groups_without_publishing() -> Result<()> {
    let mut b = AnalogSolverBridge::new(ramp(0, None)?, 1., 8)?;
    b.add_group(ramp(1, None)?)?;
    b.bind_input(9, 0)?;
    b.add_dependency(0, 1)?;
    b.set_post_crossing_prefetch(false);
    let edge = at(0.25);
    let end = at(2.);
    // Selecting group 1 also advances its upstream dependency. A step on
    // just one island cannot extend the prefix for both.
    for (budget, frontier, steps) in [(0, at(0.), [0, 0]), (1, at(0.), [1, 0]), (1, edge, [1, 1])] {
        assert_eq!(
            b.search_prefix_slice(end, &[1], budget)?,
            PrefixSearch::Pending(frontier)
        );
        assert_eq!(
            [0, 1].map(|i| b.group_metrics(i).unwrap().accepted_steps),
            steps
        );
    }
    assert_eq!(
        b.search_prefix_slice(edge, &[0, 1], 0)?,
        PrefixSearch::Clear
    );
    for budget in [64, 0, 64] {
        assert_eq!(
            b.search_prefix_slice(end, &[0, 1], budget)?,
            PrefixSearch::Earliest(edge)
        );
        assert_eq!(
            [0, 1].map(|i| b.group_metrics(i).unwrap().accepted_steps),
            [2, 2]
        );
        assert_eq!(b.event_hash(), FNV_OFFSET);
        assert_eq!(b.pinned_time(), at(0.));
        assert_eq!(b.phi, at(0.));
        assert!(b.seq.is_empty());
        assert_eq!(b.metrics(), BridgeMetrics::default());
    }
    let Certification::Earliest(batch) = b.certify(at(0.), end, 0, &[0, 1])? else {
        panic!("expected both crossings")
    };
    assert_eq!(
        batch
            .iter()
            .map(|e| (e.at, e.part, e.seq))
            .collect::<Vec<_>>(),
        [(edge, 0, 1), (edge, 1, 1)]
    );
    assert_eq!(b.event_hash(), event_log_hash(&batch));
    assert!(b.search_prefix_slice(at(0.), &[0], 1).is_err());
    // Settlement discards only the driven group's speculative successor.
    b.settle(edge, 1, &[drive_high()])?;
    assert_eq!(b.group_metrics(0).unwrap().rollback_count, 1);
    assert_eq!(b.group_metrics(0).unwrap().wasted_steps, 1);
    assert_eq!(b.group_metrics(1).unwrap().rollback_count, 0);
    assert_eq!(b.group_metrics(1).unwrap().wasted_steps, 0);
    assert_eq!(b.group_metrics(2), None);
    Ok(())
}

pub(super) fn drive_high() -> BoundaryChange {
    BoundaryChange {
        slot: 9,
        value: AmsValue::scalar_1(),
        strength: vec![(6, 6)],
        forced_bits: vec![],
    }
}

#[test]
fn noisy_corner_settle_is_depth_invariant() -> Result<()> {
    let run = |depth, prefetch: bool| -> Result<_> {
        let mut b = AnalogSolverBridge::new(ramp(0, Some(37))?, 1., 2)?;
        b.bind_input(9, 0)?;
        b.set_speculation_depth(depth);
        if !prefetch {
            b.set_post_crossing_prefetch(false);
        }
        let stop = at(2.125);
        b.stop_at(stop)?;
        let edge = loop {
            match b.search_prefix_slice(stop, &[0], depth)? {
                PrefixSearch::Earliest(t) => break t,
                PrefixSearch::Pending(_) => continue,
                PrefixSearch::Clear => panic!("expected a rising crossing"),
            }
        };
        assert_eq!(edge, at(0.25));
        let ahead = b.group_metrics(0).unwrap().accepted_steps;
        let events = b.settle(edge, 0, &[])?;
        assert_eq!(events.len(), 1);
        // Reobserve the outgoing interval at an already delivered corner.
        assert!(b.settle(edge, 1, &[drive_high()])?.is_empty());
        assert_eq!(b.simulator().guards[0].state(), Logic::High);
        b.seal(SvTick(0), edge)?;
        let mut mesh = Vec::new();
        b.seal_with_mesh(stop, 0, &[Node(1)], |t, row| {
            mesh.push((t, row[0].to_bits()))
        })?;
        Ok((
            (events, mesh, b.event_hash(), b.committed_trajectory_hash()),
            ahead,
        ))
    };
    let (reference, minimal) = run(1, false)?;
    for depth in [1, 8, 64] {
        let (result, steps) = run(depth, false)?;
        assert_eq!(result, reference);
        assert_eq!(steps, minimal);
        let (result, steps) = run(depth, true)?;
        assert_eq!(result, reference);
        assert_eq!(steps > minimal, depth > 1);
    }
    Ok(())
}

#[test]
fn mid_cell_noise_replays_evicted_mesh_and_restores_clipped_successor() -> Result<()> {
    // The exact stop is one fixed-point quantum beyond its f64 representation.
    let stop = PhysTime(at(2.125).0 + 1);
    let build = || -> Result<_> {
        let mut b = AnalogSolverBridge::new(ramp(0, Some(73))?, 1., 2)?;
        b.stop_at(stop)?;
        Ok(b)
    };
    let mut direct = ramp(0, Some(73))?;
    let mut expected = Vec::new();
    while direct.time < 2.125 {
        let dense = direct.step(2.125)?.0;
        expected.push(dense);
    }
    for cut in [0.375, 2.0625] {
        let mut b = build()?;
        // Look past a mid-cell seal and evict the steps bracketing it.
        assert_eq!(b.search_prefix_slice(stop, &[99], 32)?, PrefixSearch::Clear);
        assert!(b.mesh_evictions() > 0);
        assert_eq!(b.simulator().trajectory_hash, direct.trajectory_hash);
        let seal = at(cut);
        let dense = expected.iter().find(|d| d.end > cut).unwrap();
        let sample = dense.node_at(Node(1), (cut - dense.start) / (dense.end - dense.start));
        b.seal(SvTick(0), seal)?;
        assert!(b.group_metrics(0).unwrap().replayed_steps > 0);
        assert_eq!(b.voltage_at(seal, Node(1))?.to_bits(), sample.to_bits());
        let mut restored = build()?;
        restored.restore_checkpoint(&b.checkpoint()?)?;
        assert_eq!(
            restored.committed_trajectory_hash(),
            b.committed_trajectory_hash()
        );
        assert_eq!(
            restored.voltage_at(seal, Node(1))?.to_bits(),
            sample.to_bits()
        );
        restored.seal(SvTick(0), stop)?;
        assert_eq!(restored.groups[0].through, stop);
        assert_eq!(
            restored.voltage_at(stop, Node(1))?.to_bits(),
            direct.voltage(Node(1)).to_bits()
        );
    }
    Ok(())
}

#[test]
fn digital_edges_share_the_analog_triangle_corner() -> Result<()> {
    let c = crate::parse_netlist("Vt t 0 PULSE(0 1 0 7.5n 7.5n 0 15n)\nVm t u 0\nC2 u 0 7.5p")?;
    let meter = c.branch("vm").unwrap();
    let cfg = Config {
        method: Method::SpiceTrap,
        initial_step: 0.3e-9,
        max_step: 0.3e-9,
        ..Config::default()
    };
    let sim = Simulator::new(c, cfg, vec![], true)?;
    let mut b = AnalogSolverBridge::new(sim, 1e-12, 64)?;
    let group = &mut b.groups[0];
    for i in 1..20 {
        let tick = PhysTime::at(SvTick(i * 7500));
        group.advance(tick)?;
        let (mut replay, _, _) = group.input_checkpoint(tick, true, &mut None)?;
        assert!(replay.circuit.is_corner(replay.time), "{i} {}", replay.time);
        let step = replay.step(150e-9)?.0;
        assert!(step.end - step.start > 1e-16);
        assert!((step.last[meter.0].abs() - 1e-3).abs() < 1e-10);
    }
    Ok(())
}

#[test]
fn ideal_sine_jitter_floor_keeps_the_noise_cell_mesh() -> Result<()> {
    let c = crate::parse_netlist("* ideal clock\nVclk clk 0 SIN(0 1 100meg)")?;
    let clk = c.node("clk").unwrap();
    let run = |noise_scale, osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-12,
            max_step: 700e-12,
            white_noise_seed: Some(37),
            noise_fmax: Some(730e6),
            noise_scale,
            osdi_workers,
            ..Config::default()
        };
        let sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        let mut b = AnalogSolverBridge::new(sim, 1e-12, 8)?;
        let stop = PhysTime::at(SvTick(103_000));
        b.stop_at(stop)?;
        let mut edges = Vec::new();
        let mut mesh = Vec::new();
        b.seal_with_dense(stop, 0, |span| {
            let step = span.step;
            mesh.push(step.end.to_bits());
            let p = step.polynomial(clk);
            for u in p.roots() {
                if u > 0. && 2. * p.a * u + p.b > 0. {
                    edges.push(step.time_at(u));
                }
            }
        })?;
        assert_eq!(edges.len(), 10);
        let periods: Vec<_> = edges.windows(2).map(|e| (e[1] - e[0]).to_bits()).collect();
        Ok((periods, mesh))
    };
    let reference = run(1., 1)?;
    for workers in [1, 20] {
        let floor = run(0., workers)?;
        assert_eq!(floor.0, reference.0);
        assert_eq!(floor.1, reference.1);
    }
    assert_eq!(run(1., 20)?, reference);
    Ok(())
}

#[test]
fn noiseless_finite_stop_keeps_the_unbounded_natural_mesh() -> Result<()> {
    let stop = at(1.125);
    let mut bounded = AnalogSolverBridge::new(ramp(0, None)?, 1., 2)?;
    bounded.stop_at(stop)?;
    let mut unbounded = AnalogSolverBridge::new(ramp(0, None)?, 1., 2)?;
    for b in [&mut bounded, &mut unbounded] {
        b.seal(SvTick(1), stop)?;
        assert!(b.groups[0].through > stop);
    }
    assert_eq!(
        bounded.simulator().trajectory_hash,
        unbounded.simulator().trajectory_hash
    );
    assert_eq!(
        bounded.committed_trajectory_hash(),
        unbounded.committed_trajectory_hash()
    );
    Ok(())
}

pub(super) fn noise_island(part: u32, workers: usize) -> Result<Simulator> {
    let mut c = CircuitBuilder::new();
    let v = c.node("noise");
    c.resistor(v, GROUND, 1.);
    let pad = c.node("reaction");
    let rail = c.node("supply");
    c.voltage(rail, GROUND, Source::Dc(1.));
    c.resistor(pad, GROUND, 1.);
    c.l2e(SsL2e::new(pad, rail, GROUND, 1., Coupling::Pin4));
    let guard = cross(
        v,
        Threshold::Absolute {
            low: -0.01,
            high: -0.01,
        },
        part,
        part,
        AmsDriverHandle {
            net: AmsSignalId(part as usize),
            ordinal: 0,
        },
    );
    let mut cfg = config(Some(37));
    cfg.noise_scale = 1e10;
    cfg.osdi_workers = workers;
    Simulator::new(c.build()?, cfg, vec![guard], true)
}

#[test]
fn noise_cell_crossings_share_one_host_batch() -> Result<()> {
    let edge = at(1.);
    let end = at(1.75);
    let mut reference = None;
    for workers in [1, 20] {
        for first in [0, 1] {
            for prefetch in [false, true] {
                for route in ["search", "open", "drain"] {
                    let mut b = AnalogSolverBridge::new(noise_island(first, workers)?, 1., 3)?;
                    b.add_group(noise_island(1 - first, workers)?)?;
                    b.bind_group_input(first as usize, 9, 0)?;
                    b.stop_at(end)?;
                    b.set_speculation_depth(8);
                    b.set_post_crossing_prefetch(prefetch);
                    assert!(b.open(SvTick(0))?.is_empty());
                    let batch = match route {
                        "search" => {
                            loop {
                                match b.search_prefix_slice(end, &[0, 1], 8)? {
                                    PrefixSearch::Earliest(t) => {
                                        assert_eq!(t, edge);
                                        break;
                                    }
                                    PrefixSearch::Pending(_) => continue,
                                    PrefixSearch::Clear => panic!("missing noisy crossing"),
                                }
                            }
                            b.settle(edge, 0, &[])?
                        }
                        "open" => b.open(SvTick(1))?,
                        _ => b.drain_through(edge, &[0, 1])?,
                    };
                    assert_eq!(
                        batch
                            .iter()
                            .map(|e| (e.at, e.part, e.seq))
                            .collect::<Vec<_>>(),
                        [(edge, 0, 1), (edge, 1, 1)]
                    );
                    assert_eq!(b.event_hash(), event_log_hash(&batch));
                    assert!(b.settle(edge, 1, &[drive_high()])?.is_empty());
                    assert!(b.drain_through(end, &[0, 1])?.is_empty());
                    assert_eq!(reference.get_or_insert_with(|| batch.clone()), &batch);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn extended_stop_restores_original_noise_mesh_and_exact_endpoint() -> Result<()> {
    let clipped = PhysTime(at(2.125).0 + 1);
    let end = at(3.);
    for seal in [at(2.0625), at(1.875)] {
        let make = || AnalogSolverBridge::new(ramp(0, Some(73))?, 1., 2);
        let mut live = make()?;
        live.stop_at(clipped)?;
        live.set_speculation_depth(64);
        assert_eq!(
            live.search_prefix_slice(clipped, &[99], 64)?,
            PrefixSearch::Clear
        );
        live.seal(SvTick(2), seal)?;
        live.stop_at(end)?;
        let mut restored = make()?;
        restored.stop_at(end)?;
        restored
            .restore_checkpoint(&BridgeCheckpoint::read_from(live.checkpoint()?.as_bytes())?)?;
        assert_eq!(
            live.committed_trajectory_hash(),
            restored.committed_trajectory_hash()
        );
        let trace = |b: &mut AnalogSolverBridge| -> Result<_> {
            let mut mesh = Vec::new();
            b.seal_with_mesh(end, 0, &[Node(1)], |at, x| mesh.push((at, x[0].to_bits())))?;
            assert!(mesh.iter().any(|&(t, _)| t == clipped));
            Ok((mesh, b.committed_trajectory_hash()))
        };
        assert_eq!(trace(&mut restored)?, trace(&mut live)?);
    }
    Ok(())
}

#[test]
fn sealed_noise_voltage_matches_the_published_right_limit() -> Result<()> {
    let edge = at(1.);
    let stop = at(1.75);
    let make = || -> Result<_> {
        let mut b = AnalogSolverBridge::new(noise_island(0, 1)?, 1., 2)?;
        b.enable_dense_stream(0)?;
        b.stop_at(stop)?;
        Ok(b)
    };
    let mut b = make()?;
    let v = b.simulator().circuit.node("noise").unwrap();
    assert!(b.open(SvTick(0))?.is_empty());
    let batch = b.open(SvTick(1))?;
    assert_eq!(batch.len(), 1);
    assert_eq!(
        (batch[0].at, &batch[0].drive.value),
        (edge, &AmsValue::scalar_0())
    );
    assert!(b.settle(edge, 0, &[])?.is_empty());
    let expected = b.voltage_at(edge, v)?;
    assert!(expected < -0.01);
    let mut seen = false;
    b.seal_with_dense(edge, 0, |s| {
        if s.end == edge {
            assert!(s.step.last[v.0] > -0.01);
            assert_eq!(s.right_limit.unwrap()[v.0].to_bits(), expected.to_bits());
            seen = true;
        }
    })?;
    assert!(seen);
    let mut restored = make()?;
    restored.restore_checkpoint(&b.checkpoint()?)?;
    // Recreate the legacy group record, which omitted the observed voltage.
    let mut legacy = make()?;
    let mut legacy_image = b.checkpoint()?.as_bytes().to_vec();
    let mut encoded = crate::disk_io::Encoder(vec![3]);
    encoded.floats(b.groups[0].anchor.observed_x());
    let offset = legacy_image
        .windows(encoded.0.len())
        .position(|w| w == encoded.0)
        .unwrap();
    legacy_image.drain(offset..offset + encoded.0.len());
    legacy_image.truncate(legacy_image.len() - 8);
    legacy_image.extend(fnv1a(FNV_OFFSET, &legacy_image).to_le_bytes());
    legacy.restore_checkpoint(&BridgeCheckpoint::read_from(legacy_image.as_slice())?)?;
    for bridge in [&mut b, &mut restored, &mut legacy] {
        assert_eq!(bridge.voltage_at(edge, v)?.to_bits(), expected.to_bits());
        // Replay still starts from the incoming cell and delivers no duplicate.
        assert!(bridge.drain_through(stop, &[0])?.is_empty());
        bridge.seal_with_mesh(stop, 0, &[v], |_, x| {
            assert_eq!(x[0].to_bits(), expected.to_bits())
        })?;
    }
    assert_eq!(
        restored.committed_trajectory_hash(),
        b.committed_trajectory_hash()
    );
    Ok(())
}

#[test]
fn discarded_lookahead_stop_does_not_clip_restored_noise_steps() -> Result<()> {
    let old = PhysTime(at(2.125).0 + 1);
    let stop = at(3.);
    for cut in [at(1.75), at(1.875)] {
        let make = || AnalogSolverBridge::new(ramp(0, Some(37))?, 1., 2);
        let mut live = make()?;
        live.stop_at(old)?;
        live.groups[0].advance(old)?;
        live.seal(SvTick(1), cut)?;
        live.stop_at(stop)?;
        let mut restored = make()?;
        restored.stop_at(stop)?;
        let image = live.checkpoint()?;
        restored.restore_checkpoint(&image)?;
        if cut != live.groups[0].anchor.at {
            let successor = restored.groups[0].through;
            let mut record = crate::disk_io::Encoder(vec![2]);
            record.word(1);
            record.time(successor);
            record.time(old);
            let mut legacy = image.as_bytes().to_vec();
            let pos = legacy
                .windows(record.0.len())
                .position(|w| w == record.0)
                .unwrap();
            legacy[pos + 9..pos + 25].copy_from_slice(&old.0.to_le_bytes());
            legacy.truncate(legacy.len() - 8);
            legacy.extend(fnv1a(FNV_OFFSET, &legacy).to_le_bytes());
            restored.restore_checkpoint(&BridgeCheckpoint::read_from(legacy.as_slice())?)?;
        }
        let horizon = restored.groups[0].through;
        assert!(restored.groups[0]
            .replay_stops
            .iter()
            .all(|r| r.0 <= horizon));
        assert_eq!(restored.groups[0].natural_step_limit(horizon), 3.);
        let mut endpoints = Vec::new();
        restored.seal_with_mesh(stop, 0, &[], |t, _| endpoints.push(t))?;
        assert!(!endpoints.contains(&old));
        assert_eq!(endpoints.last(), Some(&stop));
    }
    Ok(())
}

#[test]
fn failed_optional_noise_step_does_not_block_drain_at_cell_edge() -> Result<()> {
    let mut b = AnalogSolverBridge::new(noise_island(0, 1)?, 1., 2)?;
    b.stop_at(at(2.))?;
    b.groups[0].advance(at(1.))?;
    // Extending beyond the noise-cell budget makes the outgoing preview fail.
    b.stop_at(at(20_000_000.))?;
    assert!(b.drain_through(at(1.), &[0])?.is_empty());
    assert_eq!(b.groups[0].through, at(1.));
    assert!(b.drain_through(at(1.25), &[0]).is_err());
    Ok(())
}

#[test]
fn ramp_history_excludes_driven_storage_and_switch_controls_require_replay() -> Result<()> {
    for (loaded, switched) in [(false, false), (true, false), (false, true)] {
        let mut b = CircuitBuilder::new();
        let [vdd, q, out] = ["vdd", "q", "out"].map(|name| b.node(name));
        b.voltage(vdd, GROUND, Source::Dc(1.));
        b.l2e(SsL2e::new(vdd, q, GROUND, 50., Coupling::Pin4));
        for n in [q, out] {
            b.resistor(n, GROUND, 1e6);
            b.current(GROUND, n, Source::Pwl(vec![(0., 0.), (1., 1.)]));
        }
        b.capacitor(out, GROUND, 1.);
        if loaded {
            b.capacitor(q, GROUND, 1.);
        }
        if switched {
            b.switch(crate::Switch {
                p: vdd,
                n: out,
                control: Some((q, GROUND)),
                ron: 10.,
                roff: 1e12,
                threshold: 0.5,
                hysteresis: 0.05,
                on: false,
            });
        }
        let c = b.build()?;
        assert_eq!(c.needs_bridge_replay(), loaded || switched);
        let mut history = vec![0.; c.initial().len()];
        assert_eq!(c.euler_ramp_history(0., 1., &mut history), !switched);
        assert_eq!(history[q.0], 0.);
        assert_eq!(history[out.0], if switched { 0. } else { -0.5 });
    }
    Ok(())
}

#[test]
fn whole_tick_input_reuses_a_rounded_drive_endpoint() -> Result<()> {
    let run = |osdi_workers, offset| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let vdd = b.node("vdd");
        let pad = b.node("pad");
        b.voltage(vdd, GROUND, Source::Dc(1.2));
        b.capacitor(pad, GROUND, 50e-15);
        b.resistor(pad, GROUND, 1e6);
        let mut driver = SsL2e::new(vdd, pad, GROUND, 200., Coupling::Pin4);
        driver.transition = 50e-12;
        driver.drive(
            f64::from_bits(1.65e-9_f64.to_bits() + offset),
            crate::Logic::High,
            6,
            6,
        );
        let edge = driver.breakpoints()[1];
        b.l2e(driver);
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 5e-12,
            max_step: 5e-12,
            osdi_workers,
            ..Default::default()
        };
        let sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let mut bridge = AnalogSolverBridge::new(sim, 1e-12, 64)?;
        let group = &mut bridge.groups[0];
        let tick = PhysTime::at(SvTick(1700));
        group.advance(tick)?;
        let (mut replay, _, _) = group.input_checkpoint(tick, true, &mut None)?;
        if offset != 0 {
            // Still inside the source snap window, but too far from the
            // host timestamp for a publication to survive restore.
            let host = group.seconds(tick);
            assert!(edge - host <= crate::circuit::SOURCE_SNAP_REL * host);
            assert!(edge - host > 4. * f64::EPSILON * host);
            assert!(group.within_clock_rounding(tick, replay.time));
            return Ok((
                replay.time.to_bits(),
                replay.x[pad.0].to_bits(),
                replay.trajectory_hash,
            ));
        }
        assert_eq!(replay.time, edge);
        let step = replay.step(2e-9)?.0;
        assert!(step.end - step.start > 1e-16);
        Ok((
            step.end.to_bits(),
            step.last[pad.0].to_bits(),
            replay.trajectory_hash,
        ))
    };
    for offset in [0_u64, 10] {
        let serial = run(1, offset)?;
        for workers in [4, 8] {
            assert_eq!(run(workers, offset)?, serial);
        }
    }
    Ok(())
}

#[test]
fn whole_tick_input_preserves_future_reflected_jump_across_restore() -> Result<()> {
    let tick = PhysTime::at(SvTick(1000));
    let run = |ulps, osdi_workers| -> Result<_> {
        let arrival = f64::from_bits(1e-9_f64.to_bits() + ulps);
        let build = || -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [rail, near, far, pad] = ["rail", "near", "far", "pad"].map(|s| b.node(s));
            b.voltage(rail, GROUND, Source::Dc(1.));
            // A matched source launches 0.5 V. The open far end reflects
            // the entire wave, raising the near end to 1 V after two flights.
            b.resistor(rail, near, 64.);
            b.tline(crate::Tline {
                p1: near,
                n1: GROUND,
                p2: far,
                n2: GROUND,
                z0: 64.,
                td: arrival / 2.,
            })?;
            b.resistor(pad, GROUND, 100.);
            b.l2e(SsL2e::new(rail, pad, GROUND, 100., Coupling::Pin4));
            let guard = cross(
                near,
                Threshold::Absolute {
                    low: 0.75,
                    high: 0.75,
                },
                0,
                0,
                AmsDriverHandle {
                    net: AmsSignalId(0),
                    ordinal: 0,
                },
            );
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 100e-12,
                max_step: 100e-12,
                osdi_workers,
                ..Default::default()
            };
            let sim = Simulator::new(b.build()?, cfg, vec![guard], false)?;
            let mut bridge = AnalogSolverBridge::new(sim, 1e-12, 64)?;
            bridge.bind_input(9, 0)?;
            Ok(bridge)
        };
        let mut live = build()?;
        let expected = live.groups[0].project_time(arrival, true)?;
        assert!(expected > tick);
        assert!(live.open(SvTick(1000))?.is_empty());
        assert!(live.settle(tick, 1, &[drive_high()])?.is_empty());
        assert!(live.simulator().time < arrival);
        live.seal(SvTick(1000), tick)?;
        let mut restored = build()?;
        restored.restore_checkpoint(&live.checkpoint()?)?;
        let deliver = |bridge: &mut AnalogSolverBridge| -> Result<_> {
            let batch = bridge.drain_through(expected, &[0])?;
            assert_eq!(batch.len(), 1);
            assert_eq!(batch[0].at, expected);
            bridge.seal(SvTick(1000), expected)?;
            let mut resumed = build()?;
            resumed.restore_checkpoint(&bridge.checkpoint()?)?;
            assert!(resumed.open(SvTick(1001))?.is_empty());
            Ok((
                batch,
                resumed.event_hash(),
                resumed.committed_trajectory_hash(),
            ))
        };
        let result = deliver(&mut live)?;
        assert_eq!(deliver(&mut restored)?, result);
        Ok(result)
    };
    for ulps in [3_u64, 6] {
        let serial = run(ulps, 1)?;
        for workers in [4, 8] {
            assert_eq!(run(ulps, workers)?, serial);
        }
    }
    Ok(())
}
