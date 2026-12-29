use super::*;
use crate::{parse_netlist, Config, Node};

fn ramp() -> Result<Simulator> {
    rc_ramp(1., 2.)
}

fn rc_ramp(step: f64, amplitude: f64) -> Result<Simulator> {
    Simulator::new(
        parse_netlist(&format!(
            "V1 in 0 PWL(0 0 500 {amplitude})\nR1 in out 2\nC1 out 0 1"
        ))?,
        Config {
            adaptive: false,
            initial_step: step,
            max_step: step,
            ..Config::default()
        },
        vec![],
        false,
    )
}

#[test]
fn long_quiet_preview_streams_only_committed_slices_without_eviction() -> Result<()> {
    quiet_preview(330)
}

#[test]
fn dense_stream_replays_evicted_steps_with_a_bounded_ring() -> Result<()> {
    quiet_preview(260)
}

fn quiet_preview(capacity: usize) -> Result<()> {
    let epoch = SvTick((1 << 53) + 7);
    let origin = PhysTime::at(epoch);
    let at = |seconds| PhysTime(origin.0 + PhysTime::from_sec(seconds, 1.).unwrap().0);
    let mut b = AnalogSolverBridge::new_at(ramp()?, 1., capacity, origin)?;
    b.enable_dense_stream(0)?;
    b.add_producer(0);
    assert!(matches!(
        b.negotiate(Some(SvTick(epoch.0 + 321)), 0)?,
        Certification::Clear(_)
    ));
    assert_eq!(b.pinned_time(), origin);
    assert!(b.history_len() <= capacity);
    let evicted = b
        .simulator()
        .stats
        .accepted
        .saturating_sub(capacity as u64 - 1);
    assert_eq!(evicted > 0, capacity == 260);
    let mut reference = ramp()?;
    let mut steps = Vec::new();
    while reference.time < 321. {
        steps.push(reference.step(f64::MAX)?.0);
    }
    assert!(steps.len() > 260);
    let mut cursor = origin;
    let mut i = 0;
    for seal in [at(30.25), at(30.25), at(30.75), at(321.)] {
        b.seal_with_dense(seal, 0, |s| {
            let step = &steps[i];
            assert_eq!(s.start, cursor);
            assert_eq!(s.end, at(step.end).min(seal));
            assert_eq!((s.step.start, s.step.end), (step.start, step.end));
            let mid = PhysTime(cursor.0 + (s.end.0 - cursor.0) / 2);
            for t in [s.start, mid, s.end] {
                let u = (t.diff_sec(origin, 1.) - step.start) / (step.end - step.start);
                assert_eq!(
                    s.step.node_at(Node(1), s.fraction(t)),
                    step.node_at(Node(1), u)
                );
            }
            if s.end == at(step.end) {
                assert_eq!(s.right_limit.unwrap()[1], step.last[1]);
                i += 1;
            } else {
                assert!(s.right_limit.is_none());
            }
            cursor = s.end;
        })?;
        assert_eq!(cursor, seal);
        assert_eq!(b.mesh_evictions(), evicted);
        assert!(b.history_len() <= capacity);
    }
    assert_eq!(b.metrics().replayed_steps > 0, evicted > 0);
    assert_eq!(i, steps.len());
    assert_eq!(b.history_len(), 1);
    Ok(())
}

#[test]
fn late_stream_request_reports_lost_mesh_without_replaying() -> Result<()> {
    let mut b = AnalogSolverBridge::new(ramp()?, 1., 3)?;
    let end = PhysTime::at(SvTick(10));
    b.certify(PhysTime(0), end, 0, &[0])?;
    assert_eq!(b.mesh_evictions(), b.simulator().stats.accepted - 2);
    assert!(b.seal_with_dense(end, 0, |_| unreachable!()).is_err());
    assert_eq!(b.pinned_time(), PhysTime(0));
    assert_eq!(b.metrics().replayed_steps, 0);
    Ok(())
}

#[test]
fn observed_group_bracket_failure_leaves_other_groups_unsealed() -> Result<()> {
    let mut b = AnalogSolverBridge::new(ramp()?, 1., 4)?;
    let observed = b.add_group(ramp()?)?;
    b.enable_dense_stream(observed)?;
    let later = PhysTime::at(SvTick(2));
    b.groups[observed].advance(later)?;
    b.groups[observed].commit(later)?;
    let result = b.seal_with_dense(PhysTime::at(SvTick(1)), observed, |_| unreachable!());
    assert!(result
        .unwrap_err()
        .to_string()
        .contains("checkpoint window"));
    assert_eq!(b.pinned_time(), PhysTime(0));
    Ok(())
}

#[test]
fn multirate_dense_seals_match_isolated_rc_meshes_bit_for_bit() -> Result<()> {
    let origin = PhysTime::from_tick_and_frac((1 << 53) + 3, 17);
    let at = |s| PhysTime(origin.0 + PhysTime::from_sec(s, 1.).unwrap().0);
    let make_bridge =
        |step, amplitude| AnalogSolverBridge::new_at(rc_ramp(step, amplitude)?, 1., 3, origin);
    let mut combined = make_bridge(1., 2.)?;
    combined.add_group(rc_ramp(0.25, -1.)?)?;
    let mut isolated = [make_bridge(1., 2.)?, make_bridge(0.25, -1.)?];
    // Start both streams via the public all-group seal, then force ring evictions.
    combined.seal_with_dense_groups(origin, |_, _| unreachable!())?;
    for b in &mut isolated {
        b.enable_dense_stream(0)?;
        b.search_prefix_slice(at(4.), &[99], 64)?;
    }
    combined.search_prefix_slice(at(4.), &[99], 64)?;
    assert!(combined.mesh_evictions() > 0);
    assert_eq!(
        combined.lookahead_frontier().collect::<Vec<_>>(),
        [(at(4.), 4), (at(4.), 16)]
    );

    let sample = |s: CommittedSegment<'_>| {
        let mid = PhysTime(s.start.0 + (s.end.0 - s.start.0) / 2);
        (
            s.start,
            s.end,
            s.step.node_at(Node(1), s.fraction(mid)).to_bits(),
            s.right_limit.map(|x| x[1].to_bits()),
        )
    };
    for seconds in [0.375, 0.375, 1., 1.25, 2.625, 4.] {
        let phi = at(seconds);
        let mut expected = Vec::new();
        for (i, b) in isolated.iter_mut().enumerate() {
            b.seal_with_dense(phi, 0, |s| expected.push((i, sample(s))))?;
        }
        expected.sort_by_key(|(i, (_, end, _, _))| (*end, *i));
        let mut merged = Vec::new();
        combined.seal_with_dense_groups(phi, |i, s| merged.push((i, sample(s))))?;
        assert_eq!(merged, expected);
        for (i, b) in isolated.iter().enumerate() {
            let metrics = b.group_metrics(0).unwrap();
            assert_eq!(combined.group_metrics(i), Some(metrics));
            assert_eq!(combined.group_history_len(i), Some(b.history_len()));
            assert_eq!(
                combined.groups[i].committed_hash(),
                b.committed_trajectory_hash()
            );
            assert_eq!(
                combined.lookahead_frontier().nth(i),
                Some((at(4.), metrics.accepted_steps - metrics.committed_steps))
            );
            for t in [phi, at((seconds + 4.) / 2.), at(4.)] {
                assert_eq!(
                    combined.group_voltage_at(i, t, Node(1))?.to_bits(),
                    b.voltage_at(t, Node(1))?.to_bits()
                );
            }
        }
        assert_eq!(combined.group_voltage_at(1, phi, crate::GROUND)?, 0.);
    }
    assert_eq!(combined.max_history_len(), 1);
    assert_eq!(combined.group_history_len(2), None);
    assert!(combined.group_voltage_at(2, at(4.), Node(1)).is_err());
    assert!(combined.group_voltage_at(1, at(4.), Node(1000)).is_err());
    for t in [at(3.5), at(4.25)] {
        assert!(combined.group_voltage_at(1, t, Node(1)).is_err());
    }
    Ok(())
}

#[test]
fn failed_all_group_dense_seal_leaves_streams_and_seals_untouched_on_late_enable() -> Result<()> {
    let mut b = AnalogSolverBridge::new(ramp()?, 1., 2)?;
    b.add_group(ramp()?)?;
    let end = PhysTime::at(SvTick(5));
    b.groups[1].advance(end)?;
    let before = b.committed_trajectory_hash();
    assert!(b
        .seal_with_dense_groups(end, |_, _| unreachable!())
        .is_err());
    assert!(b
        .groups
        .iter()
        .all(|g| !g.dense_stream && g.committed == PhysTime(0)));
    assert_eq!(b.phi, PhysTime(0));
    assert_eq!(b.committed_trajectory_hash(), before);
    Ok(())
}

#[test]
fn all_group_seal_checks_every_bracket_before_publication() -> Result<()> {
    let mut b = AnalogSolverBridge::new(ramp()?, 1., 3)?;
    b.add_group(ramp()?)?;
    let later = PhysTime::at(SvTick(4));
    b.enable_dense_stream(1)?;
    b.groups[1].advance(later)?;
    b.groups[1].commit(later)?;
    let before = b.committed_trajectory_hash();
    assert!(b
        .seal_with_dense_groups(PhysTime::at(SvTick(3)), |_, _| unreachable!())
        .is_err());
    assert_eq!(b.groups[0].committed, PhysTime(0));
    assert_eq!(b.groups[1].committed, later);
    assert_eq!(b.phi, PhysTime(0));
    assert_eq!(b.committed_trajectory_hash(), before);
    Ok(())
}

#[test]
fn late_group_replay_error_emits_nothing_and_can_retry_the_whole_interval() -> Result<()> {
    let mut b = AnalogSolverBridge::new(ramp()?, 1., 2)?;
    b.add_group(ramp()?)?;
    let end = PhysTime::at(SvTick(4));
    b.seal_with_dense_groups(PhysTime(0), |_, _| unreachable!())?;
    b.search_prefix_slice(end, &[99], 64)?;
    // The exact seal endpoint is cached on both islands. Recovering the
    // evicted interior requires a solve after every bracket has validated.
    b.groups[1].sim.config.noise_scale = -1.;
    let hash = b.committed_trajectory_hash();
    let err = b
        .seal_with_dense_groups(end, |_, _| unreachable!())
        .unwrap_err();
    assert!(err.to_string().contains("noise_scale"));
    assert!(b.group_metrics(0).unwrap().replayed_steps > 0);
    assert!(b.groups.iter().all(|g| g.committed == PhysTime(0)));
    assert_eq!(b.phi, PhysTime(0));
    assert_eq!(b.committed_trajectory_hash(), hash);

    b.groups[1].sim.config.noise_scale = 1.;
    let mut cursor = [PhysTime(0); 2];
    b.seal_with_dense_groups(end, |i, s| {
        assert_eq!(cursor[i], s.start);
        cursor[i] = s.end;
    })?;
    assert_eq!(cursor, [end; 2]);
    Ok(())
}

#[test]
fn dense_byte_budget_is_shared_and_a_shorter_interval_can_retry_after_eviction() -> Result<()> {
    let mut b = AnalogSolverBridge::new(ramp()?, 1., 2)?;
    b.add_group(ramp()?)?;
    b.enable_dense_stream(0)?;
    let one = PhysTime::at(SvTick(1));
    let end = PhysTime::at(SvTick(4));
    b.groups[0].advance(one)?;
    let bracket = b.groups[0].bracket(one)?;
    let mut bytes = 0;
    b.groups[0].visit_dense(PhysTime(0), one, &bracket, |span| {
        bytes = span.retained_bytes().unwrap();
        Ok(())
    })?;
    // Enough for the first group's four spans, one byte short for both groups.
    let hash = b.committed_trajectory_hash();
    let err = b
        .seal_dense_groups_budgeted(end, 8 * bytes - 1, |_, _| unreachable!())
        .unwrap_err();
    assert!(err.to_string().contains("staging byte budget"));
    assert!(b.mesh_evictions() > 0);
    assert_eq!(
        b.groups.iter().map(|g| g.dense_stream).collect::<Vec<_>>(),
        [true, false]
    );
    assert!(b.groups.iter().all(|g| g.committed == PhysTime(0)));
    assert_eq!(b.phi, PhysTime(0));
    assert_eq!(b.committed_trajectory_hash(), hash);
    for tick in 1..=4 {
        let mut ends = Vec::new();
        let at = PhysTime::at(SvTick(tick));
        b.seal_dense_groups_budgeted(at, 2 * bytes, |i, s| ends.push((i, s.end)))?;
        assert_eq!(ends, [(0, at), (1, at)]);
    }
    Ok(())
}
