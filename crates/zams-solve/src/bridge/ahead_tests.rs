use super::*;
use slice_tests::{drive_high, noise_island, ramp};

fn bridge(workers: usize) -> Result<AnalogSolverBridge> {
    let mut b = AnalogSolverBridge::new(ramp(0, None)?, 1., 12)?;
    b.add_group(ramp(1, None)?)?;
    b.add_group(ramp(2, None)?)?;
    for i in 0..3 {
        b.bind_group_input(i, 9 + i as u32, 0)?;
    }
    b.set_speculation_depth(7);
    b.set_island_workers(workers)?;
    b.stop_at(PhysTime::at(SvTick(10010)))?;
    Ok(b)
}

fn same(a: &AnalogSolverBridge, b: &AnalogSolverBridge) {
    assert_eq!(a.metrics(), b.metrics());
    assert_eq!(a.committed_trajectory_hash(), b.committed_trajectory_hash());
    assert_eq!(a.event_hash(), b.event_hash());
    assert!(a.lookahead_frontier().eq(b.lookahead_frontier()));
    for i in 0..3 {
        assert_eq!(a.group_metrics(i), b.group_metrics(i));
    }
}

#[test]
fn adversarial_retirement_order() -> Result<()> {
    let (mut a, mut b) = (bridge(1)?, bridge(2)?);
    let at = PhysTime::from_sec(0.25, 1.)?;
    let parts = [0, 1, 2];
    for host in [&mut a, &mut b] {
        host.open(SvTick(0))?;
        let Certification::Earliest(batch) =
            host.certify(PhysTime(0), PhysTime::at(SvTick(2)), 0, &parts)?
        else {
            panic!("missing crossings")
        };
        assert_eq!(
            batch
                .iter()
                .map(|e| (e.at, e.part, e.seq))
                .collect::<Vec<_>>(),
            [(at, 0, 1), (at, 1, 1), (at, 2, 1)]
        );
        // The first crossing drives the last island at the shared corner.
        let mut change = drive_high();
        change.slot = 11;
        host.settle(at, 1, &[change])?;
        host.seal(SvTick(0), at)?;
    }
    assert!(b.groups[2].ahead.is_empty());
    assert!(!b.groups[0].ahead.is_empty());
    same(&a, &b);
    let mut seed = 0x50c0_51a9_u64;
    for k in 1..=10_000 {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        let tick = SvTick(k);
        let end = PhysTime::at(SvTick(k + 4));
        let budget = (seed >> 32) as usize % 16;
        assert_eq!(
            a.search_prefix_slice(end, &parts, budget)?,
            b.search_prefix_slice(end, &parts, budget)?
        );
        let mut change = drive_high();
        change.slot += (seed % 3) as u32;
        if seed & 8 == 0 {
            change.value = Logic::Low.value();
        }
        let step = |host: &mut AnalogSolverBridge| -> Result<_> {
            let at = PhysTime::at(tick);
            let mut events = host.open(tick)?;
            if seed & 16 != 0 {
                host.invalidate(k + 1, &[change.slot])?;
            }
            if seed & 32 != 0 {
                events.extend(host.settle(at, k + 1, std::slice::from_ref(&change))?);
            }
            host.seal(tick, at)?;
            Ok(event_log_hash(&events))
        };
        assert_eq!(step(&mut a)?, step(&mut b)?);
        same(&a, &b);
        if k % 127 == 0 {
            assert_eq!(a.checkpoint()?.as_bytes(), b.checkpoint()?.as_bytes());
        }
    }
    Ok(())
}

#[test]
fn failed_prediction_retries_at_serial_tick() -> Result<()> {
    let fail = |workers| -> Result<_> {
        let mut b = AnalogSolverBridge::new(noise_island(0, 1)?, 1., 8)?;
        b.add_group(noise_island(1, 1)?)?;
        b.set_island_workers(workers)?;
        b.stop_at(PhysTime::at(SvTick(2)))?;
        b.drain_through(PhysTime::from_sec(0.75, 1.)?, &[0, 1])?;
        if workers > 1 {
            assert!(!b.groups[0].ahead.is_empty());
        }
        b.stop_at(PhysTime::at(SvTick(20_000_000)))?;
        assert!(b.groups.iter().all(|g| g.ahead.is_empty()));
        let err = b
            .drain_through(PhysTime::from_sec(1.25, 1.)?, &[0, 1])
            .unwrap_err();
        Ok((b.groups[0].through, err.to_string()))
    };
    let expected = fail(1)?;
    assert_eq!(expected.0, PhysTime::from_sec(0.75, 1.)?);
    assert_eq!(expected, fail(2)?);
    Ok(())
}

#[test]
fn private_steps_do_not_enter_images_or_unbounded_search() -> Result<()> {
    let mut serial = bridge(1)?;
    let mut parallel = bridge(3)?;
    for b in [&mut serial, &mut parallel] {
        b.drain_through(PhysTime::at(SvTick(1)), &[0, 1, 2])?;
        b.seal(SvTick(1), PhysTime::at(SvTick(1)))?;
    }
    assert!(parallel.groups.iter().all(|g| !g.ahead.is_empty()));
    let image = serial.checkpoint()?;
    assert_eq!(image.as_bytes(), parallel.checkpoint()?.as_bytes());
    parallel.restore_checkpoint(&image)?;
    parallel.prefetch(PhysTime::at(SvTick(3)))?;
    parallel.search_prefix_slice(PhysTime(u128::MAX), &[0, 1, 2], 0)?;
    assert!(parallel.groups.iter().all(|g| g.ahead.is_empty()));
    same(&serial, &parallel);
    Ok(())
}

#[test]
fn host_budget_skips_workers_only_for_small_linear_islands() -> Result<()> {
    use crate::{CircuitBuilder, Config, GROUND};

    for (size, parallel) in [(32, false), (33, true)] {
        let mut c = CircuitBuilder::new();
        for i in 0..size {
            let node = c.node(&format!("rc{i}"));
            c.resistor(node, GROUND, 50.);
            c.capacitor(node, GROUND, 0.01);
        }
        let sim = Simulator::new(c.build()?, Config::default(), vec![], false)?;
        let mut host = AnalogSolverBridge::new(ramp(0, None)?, 1., 8)?;
        host.add_group(sim)?;
        host.set_island_budget(4)?;
        assert_eq!(host.lanes.is_some(), parallel);
        assert!(host.groups.iter().all(|g| g.host_workers == Some(4)));
    }
    Ok(())
}
