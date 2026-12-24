use zams_solve::{api::*, *};

const H: f64 = 1. / (1_u64 << 30) as f64;

fn fixture(depth: usize) -> Result<(AnalogSolverBridge, Node)> {
    let mut c = CircuitBuilder::new();
    let node = c.node("pad");
    c.resistor(node, GROUND, 100.);
    c.capacitor(node, GROUND, H / 100.);
    let port = c.norton_port_with_ramp(node, None, 0.05, 0., 2. * H)?;
    let sim = Simulator::new(
        c.build()?,
        Config {
            initial_step: H / 4.,
            max_step: H / 4.,
            adaptive: false,
            white_noise_seed: Some(37),
            noise_fmax: Some(0.5 / H),
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let mut b = AnalogSolverBridge::new(sim, H, 4)?;
    b.bind_norton_port(
        0,
        0,
        port,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 1,
        },
    )?;
    b.set_speculation_depth(depth);
    b.enable_dense_stream(0)?;
    b.stop_at(PhysTime::at(SvTick(6)))?;
    Ok((b, node))
}

#[derive(Default, Debug, PartialEq)]
struct Trace {
    mesh: Vec<(PhysTime, u64)>,
    queue: Vec<AmsBoundaryEvent>,
    seals: Vec<(u64, u64, u64, BridgeMetrics)>,
}

fn run(depth: usize, restart: Option<f64>, stimulus: bool) -> Result<Trace> {
    let (mut b, node) = fixture(depth)?;
    let mut trace = Trace {
        queue: b.open(SvTick(0))?,
        ..Trace::default()
    };
    let mut generation = 0;
    for ticks in [0.375, 0.5, 0.875, 1., 1.5, 2.5, 3., 4.125, 6.] {
        let cut = PhysTime::from_sec(ticks * H, H)?;
        let mut lower = b.pinned_time();
        loop {
            match b.certify(lower, cut, generation, &[0])? {
                Certification::Pending => continue,
                Certification::Clear(_) => break,
                Certification::Earliest(events) => {
                    lower = events[0].at;
                    trace.queue.extend(events);
                }
            }
        }
        trace.queue.extend(b.settle(cut, generation, &[])?);
        if ticks == 0.5 || (ticks == 3. && stimulus) {
            generation += 1;
            b.invalidate(generation, &[0])?;
            trace.queue.extend(b.settle(
                cut,
                generation,
                &[BoundaryChange {
                    slot: 0,
                    value: AmsValue::norton(0.125, if ticks == 0.5 { 0.125 } else { -0.125 }),
                    strength: vec![],
                    forced_bits: vec![],
                }],
            )?);
        }
        b.seal_with_dense_groups(cut, |_, span| {
            trace.mesh.push((
                span.end,
                span.step.node_at(node, span.fraction(span.end)).to_bits(),
            ));
        })?;
        if ticks == 0.5 {
            b.search_prefix_slice(PhysTime::at(SvTick(6)), &[99], 128)?;
        }
        if Some(ticks) == restart {
            let port = b.branch_port()?;
            assert_eq!(port.at, cut);
            assert_eq!(port.rollbacks, b.metrics().rollback_count);
            assert!(port.image.as_bytes().starts_with(b"ZAMSBRCKP1"));
            b = fixture(depth)?.0;
            port.restore_into(&mut b)?;
        }
        let mut metrics = b.metrics();
        metrics.replayed_steps = 0; // Rebuilding the lookahead is extra work.
        trace.seals.push((
            b.group_voltage_at(0, cut, node)?.to_bits(),
            b.committed_trajectory_hash(),
            b.event_hash(),
            metrics,
        ));
    }
    Ok(trace)
}

#[test]
fn empty_and_stimulated_branches_are_bit_exact() -> Result<()> {
    for depth in [64, usize::MAX] {
        for stimulus in [false, true] {
            let cold = run(depth, None, stimulus)?;
            assert!(!cold.queue.is_empty());
            for cut in [0.5, 1.5, 0.875, 1.] {
                let branch = run(depth, Some(cut), stimulus)?;
                for (a, b) in branch.queue.iter().zip(&cold.queue) {
                    assert_eq!(
                        (&a.drive, a.driver, a.generation),
                        (&b.drive, b.driver, b.generation)
                    );
                }
                assert_eq!(branch, cold);
            }
        }
    }
    Ok(())
}
