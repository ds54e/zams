use zams_api::*;
use zams_cli::replay::{Endpoint, ReplayBridge};
use zams_solve::{
    above, CircuitBuilder, Config, Logic, PhysicalPublication, Result, Source, SsL2e, Threshold,
    GROUND,
};

fn fixture() -> Result<ReplayBridge> {
    fixture_with_thresholds(&[0.7, 0.7])
}

fn fixture_with_thresholds(thresholds: &[f64]) -> Result<ReplayBridge> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let pad = b.node("pad");
    b.voltage(rail, GROUND, Source::Dc(1.));
    b.capacitor(pad, GROUND, 0.02);
    let mut d = SsL2e::new(rail, pad, GROUND, 50., Coupling::Pin4);
    d.drive(-1., Logic::Low, 6, 6);
    let guards = (1..).zip(thresholds).map(|(slot, &high)| {
        above(
            pad,
            Threshold::Absolute { low: 0.3, high },
            slot,
            slot,
            AmsDriverHandle {
                net: AmsSignalId(slot as usize),
                ordinal: 0,
            },
        )
    });
    ReplayBridge::new(
        b,
        Config {
            initial_step: 0.01,
            max_step: 0.27,
            ..Config::default()
        },
        vec![d],
        guards.collect(),
        1.,
        SvTick(12),
    )
}

type Deliveries = Vec<(PhysicalPublication, u64, u64)>;

fn run(
    b: &mut ReplayBridge,
    inputs: &[(u64, bool)],
    stride: u64,
) -> Result<(Deliveries, Endpoint)> {
    let mut delivered = Vec::new();
    let mut accept = |events: Vec<AmsBoundaryEvent>| {
        delivered.extend(events.iter().map(|e| (e.into(), e.generation, e.seq)))
    };
    let mut g = 0;
    for k in 0..=12 {
        let tick = SvTick(k);
        let mut phi = PhysTime::at(tick);
        accept(b.open(tick)?);
        for (_, high) in inputs.iter().filter(|(at, _)| *at == k) {
            g += stride;
            b.invalidate(g, &[0])?;
            accept(b.settle(
                phi,
                g,
                &[BoundaryChange {
                    slot: 0,
                    value: if *high { Logic::High } else { Logic::Low }.value(),
                    forced_bits: vec![],
                    strength: vec![(-6, 6)],
                }],
            )?);
        }
        let end = PhysTime::slot_upper_bound(tick)?;
        for p in [1, 2] {
            // Query one producer at a time, with independent publication
            // sequences even when two guards cross on the same dense step.
            let mut lower = phi;
            loop {
                match b.certify(lower, end, g, &[p])? {
                    Certification::Earliest(events) => {
                        lower = events[0].at;
                        accept(events);
                    }
                    Certification::Clear(proofs) => {
                        assert_eq!(proofs.len(), 1);
                        assert_eq!((proofs[0].through, proofs[0].generation), (end, g));
                        break;
                    }
                    Certification::Pending => continue,
                }
            }
            phi = lower;
        }
        b.seal(tick, phi)?;
        if k < 12 {
            let next = Some(SvTick(k + 1));
            let a = b.negotiate(next, g)?;
            assert_eq!(a, b.negotiate(next, g)?);
        }
    }
    Ok((delivered, b.finish()?))
}

#[test]
fn edited_inputs_resume_at_the_last_matching_physical_batch() -> Result<()> {
    let base = [(0, true), (4, false), (9, true), (9, false)];
    let mut b = fixture()?;
    let (events, _) = run(&mut b, &base, 1)?;
    assert!(events.len() >= 4);
    for (changes, divergence) in [
        (base.to_vec(), None),
        (vec![(0, true), (4, false), (9, true)], Some(9)),
        (vec![(0, true), (4, false), (8, true)], Some(8)),
        (vec![(0, true), (4, false), (10, true)], Some(9)),
        (
            vec![(0, true), (4, false), (9, true), (9, false), (11, true)],
            Some(11),
        ),
        (vec![(0, false)], Some(0)),
        (vec![], Some(0)),
    ] {
        b.begin_rerun()?;
        let actual = run(&mut b, &changes, 3)?;
        assert_eq!(b.divergence(), divergence.map(|k| PhysTime::at(SvTick(k))));
        assert_eq!(b.analog_steps() == 0, divergence.is_none());
        let mut cold = fixture()?.cold();
        assert_eq!(actual, run(&mut cold, &changes, 3)?);
    }
    Ok(())
}

#[test]
fn sparse_tail_edit_restores_a_mesh_point_inside_the_quiet_interval() -> Result<()> {
    let mut b = fixture()?;
    run(&mut b, &[(0, true)], 1)?;
    b.begin_rerun()?;
    let edited = [(0, true), (12, false)];
    let result = run(&mut b, &edited, 1)?;
    let mut cold = fixture()?.cold();
    assert_eq!(result, run(&mut cold, &edited, 1)?);
    assert!(b.analog_steps() * 10 <= cold.analog_steps());
    Ok(())
}

#[test]
fn negotiation_acknowledges_quiet_producers_in_the_current_run() -> Result<()> {
    let mut bridge = fixture()?;
    for run in 0..2 {
        if run != 0 {
            bridge.begin_rerun()?;
        }
        let producers = if run == 0 { vec![1, 2, 3] } else { vec![1, 2] };
        bridge.open(SvTick(0))?;
        let end = PhysTime::slot_upper_bound(SvTick(0))?;
        assert!(matches!(
            bridge.certify(PhysTime(0), end, 0, &producers)?,
            Certification::Clear(_)
        ));
        bridge.seal(SvTick(0), PhysTime(0))?;
        let Certification::Clear(proofs) = bridge.negotiate(None, 0)? else {
            panic!("quiet circuit should certify to the stop time");
        };
        assert_eq!(
            proofs.iter().map(|p| p.producer).collect::<Vec<_>>(),
            producers
        );
        bridge.finish()?;
    }
    Ok(())
}

#[test]
fn settle_preserves_coincident_deliveries_across_feedback_and_splice() -> Result<()> {
    fn feedback(
        bridge: &mut ReplayBridge,
        poll: bool,
        strength: i8,
    ) -> Result<(Deliveries, Endpoint)> {
        let start = PhysTime(0);
        let end = PhysTime::at(SvTick(12));
        let drive = |logic: Logic, s: i8| BoundaryChange {
            slot: 0,
            value: logic.value(),
            forced_bits: vec![],
            strength: vec![(-s, s)],
        };
        bridge.open(SvTick(0))?;
        bridge.settle(start, 1, &[drive(Logic::High, 6)])?;
        let Certification::Earliest(first) = bridge.certify(start, end, 1, &[1])? else {
            panic!("expected the rising comparator edge");
        };
        let at = first[0].at;
        let mut events = first;
        if poll {
            events.extend(bridge.settle(at, 1, &[])?);
        }
        events.extend(bridge.settle(at, 2, &[drive(Logic::Low, strength)])?);
        let mut phi = at;
        while let Certification::Earliest(batch) = bridge.certify(phi, end, 2, &[1, 2])? {
            phi = batch[0].at;
            events.extend(batch);
        }
        for part in [1, 2] {
            let edges: Vec<_> = events.iter().filter(|e| e.part == part).collect();
            assert_eq!(edges.len(), 2, "producer {part}: {edges:?}");
            assert_eq!(edges[0].at, at);
            assert_eq!(edges[0].drive.value, Logic::High.value());
            assert_eq!(edges[1].drive.value, Logic::Low.value());
        }
        let deliveries = events
            .iter()
            .map(|e| (e.into(), e.generation, e.seq))
            .collect();
        Ok((deliveries, bridge.finish()?))
    }

    let mut b = fixture()?;
    feedback(&mut b, false, 6)?;
    for (poll, strength) in [(true, 6), (false, 5)] {
        b.begin_rerun()?;
        assert_eq!(
            feedback(&mut b, poll, strength)?,
            feedback(&mut fixture()?.cold(), poll, strength)?
        );
        assert_eq!(b.analog_steps() == 0, strength == 6);
    }
    Ok(())
}

#[test]
fn quotient_reuses_siblings_and_matches_cold_analog_endpoints() -> Result<()> {
    use zams_cli::replay::quotient::WorldTree;
    let mut tree = WorldTree::new(fixture()?)?;
    // Earlier and later insertions, two deltas at one tick, and an input
    // stream which ends at an internal trie node all need separate endpoints.
    let traces: &[&[(u64, bool)]] = &[
        &[(0, true), (6, false)],
        &[(0, true), (4, false), (4, true)],
        &[(0, true)],
        &[(0, true), (9, false)],
    ];
    let mut ids = Vec::new();
    for inputs in traces {
        let mut world = tree.begin(A2dTick::Nearest);
        for &(at, bit) in *inputs {
            world.exchange(SvTick(at), &[bit], 0)?;
        }
        let id = world.finish()?;
        assert_eq!(
            tree.endpoint(id).unwrap(),
            run(&mut fixture()?.cold(), inputs, 1)?.1
        );
        ids.push(id);
    }
    for policy in [A2dTick::Floor, A2dTick::Nearest, A2dTick::Floor] {
        let steps = tree.analog_steps();
        for (&inputs, &id) in traces.iter().zip(&ids).rev() {
            let mut world = tree.begin(policy);
            for &(at, bit) in inputs {
                world.exchange(SvTick(at), &[bit], 1)?;
            }
            assert_eq!(world.finish()?, id);
        }
        assert_eq!(tree.analog_steps(), steps);
    }
    assert_eq!(tree.analog_worlds(), traces.len());
    Ok(())
}

#[test]
fn rerun_rejects_a_fractional_picosecond_edit_before_replay() {
    let base = std::env::temp_dir().join(format!("rerun-grid-{}.sv", std::process::id()));
    std::fs::write(
        &base,
        include_str!("../rerun/sub_ps.sv").replace("#10.4", "#10"),
    )
    .unwrap();
    let out = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
        .env_remove("XEZIM_BIN")
        .current_dir(env!("CARGO_MANIFEST_DIR"))
        .args([
            "rerun",
            "--verify-cold",
            "--netlist",
            "tests/forall/rounding.sp",
            "--rail",
            "vdd",
            "--inputs",
            "pin",
            "--output",
            "cmp",
            "--threshold",
            "0.75",
        ])
        .arg(&base)
        .arg("tests/rerun/sub_ps.sv")
        .output()
        .unwrap();
    std::fs::remove_file(base).unwrap();
    let message = String::from_utf8(out.stderr).unwrap();
    assert!(
        !out.status.success() && message.contains("10400 fs is off the 1 ps grid"),
        "{message}"
    );
}

#[test]
fn settle_drains_earlier_uncertified_producer_once() -> Result<()> {
    let change = |logic: Logic| BoundaryChange {
        slot: 0,
        value: logic.value(),
        forced_bits: vec![],
        strength: vec![(-6, 6)],
    };
    for poll in [false, true] {
        // The two uncertified producers cross in reverse producer order.
        let mut b = fixture_with_thresholds(&[0.7, 0.65, 0.6])?;
        for replay in [false, true] {
            if replay {
                b.begin_rerun()?;
            }
            b.open(SvTick(0))?;
            b.settle(PhysTime(0), 1, &[change(Logic::High)])?;
            let end = PhysTime::slot_upper_bound(SvTick(1))?;
            let Certification::Earliest(first) = b.certify(PhysTime(0), end, 1, &[1])? else {
                panic!("missing later crossing");
            };
            let at = first[0].at;
            let changes = [change(Logic::Low)];
            let pending = b.settle(at, 1, if poll { &[] } else { &changes })?;
            assert_eq!(pending.len(), 2);
            assert_eq!((pending[0].part, pending[0].seq), (3, 1));
            assert_eq!((pending[1].part, pending[1].seq), (2, 1));
            assert!(pending[0].at < pending[1].at && pending[1].at < at);
            assert!(b.settle(at, 1, &[])?.is_empty());
            b.seal(SvTick(1), at)?;
            assert!(b.open(SvTick(2))?.is_empty());
            b.finish()?;
            assert_eq!(b.analog_steps() == 0, replay);
        }
    }
    Ok(())
}

#[test]
fn preview_past_recorded_drive_does_not_commit_a_speculative_crossing() -> Result<()> {
    let change = |value: Logic| BoundaryChange {
        slot: 0,
        value: value.value(),
        forced_bits: vec![],
        strength: vec![(-6, 6)],
    };
    let mut bridge = fixture()?;
    let at = PhysTime::at(SvTick(1));
    let mut baseline = None;
    for replay in [false, true] {
        if replay {
            bridge.begin_rerun()?;
        }
        assert!(bridge.open(SvTick(0))?.is_empty());
        assert!(bridge
            .settle(PhysTime(0), 1, &[change(Logic::High)])?
            .is_empty());
        let preview = bridge.negotiate(None, 1)?;
        assert_eq!(preview, bridge.negotiate(None, 1)?);
        let Certification::Earliest(edges) = preview else {
            panic!("expected held-input crossings")
        };
        assert_eq!(edges.len(), 2);
        assert!(edges.iter().all(|e| e.at > at && e.seq == 1));
        assert_eq!(bridge.divergence(), None);
        let steps = bridge.analog_steps();
        assert!(bridge.settle(at, 2, &[change(Logic::Low)])?.is_empty());
        assert!(bridge.settle(PhysTime::at(SvTick(12)), 2, &[])?.is_empty());
        let endpoint = bridge.finish()?;
        if let Some(expected) = &baseline {
            assert_eq!(&endpoint, expected);
            assert_eq!(bridge.analog_steps(), steps);
        }
        baseline = Some(endpoint);
        assert!(bridge.negotiate(None, 2).is_err());
    }
    Ok(())
}

#[test]
fn failed_open_and_invalid_input_preserve_pending_prefix_for_retry() -> Result<()> {
    let mut bridge = fixture_with_thresholds(&[0.7, 0.6, 0.7])?;
    for replay in [false, true] {
        if replay {
            bridge.begin_rerun()?;
        }
        let change = |slot| BoundaryChange {
            slot,
            value: Logic::High.value(),
            forced_bits: vec![],
            strength: vec![(-6, 6)],
        };
        bridge.settle(PhysTime(0), 1, &[change(0)])?;
        let end = PhysTime::at(SvTick(3));
        let Certification::Earliest(first) = bridge.certify(PhysTime(0), end, 1, &[1])? else {
            panic!("expected producer 1 to cross")
        };
        assert_eq!(first.len(), 1);
        assert!(bridge.open(SvTick(3)).is_err());
        assert!(bridge.settle(end, 2, &[change(99)]).is_err());
        let rest = bridge.settle(end, 1, &[])?;
        assert_eq!(
            rest.iter()
                .map(|e| (e.part, e.seq, e.generation))
                .collect::<Vec<_>>(),
            [(2, 1, 1), (3, 1, 1)]
        );
        assert!(rest[0].at < first[0].at);
        assert_eq!(rest[1].at, first[0].at);
        assert!(bridge.open(SvTick(3))?.is_empty());
        assert!(bridge.settle(end, 1, &[])?.is_empty());
        bridge.finish()?;
        assert_eq!(bridge.analog_steps() == 0, replay);
    }
    Ok(())
}
