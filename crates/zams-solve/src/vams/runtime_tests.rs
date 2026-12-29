use super::*;
use crate::{vams::Trigger, CircuitBuilder, Config, Simulator, GROUND};

const SEED: u64 = 0x5eed;

#[test]
fn signed_zero_strobes_share_the_epoch_and_sort_by_path() -> Result<()> {
    let mut runtime = VamsRuntime::default();
    for (path, time) in [("top.z", -0.), ("top.a", 0.)] {
        let id = runtime.register(path.into(), SEED)?;
        let mut event = runtime.begin(id, time)?;
        event.strobe(0, path);
        runtime.commit(event);
    }
    let entries: Vec<_> = runtime
        .strobes
        .iter()
        .map(|s| (s.time.to_bits(), s.message.as_ref()))
        .collect();
    assert_eq!(entries, [(0, "top.a"), (0, "top.z")]);
    Ok(())
}

#[test]
fn begin_rejects_nonfinite_and_negative_times() -> Result<()> {
    let mut runtime = VamsRuntime::default();
    let id = runtime.register("top.x".into(), SEED)?;
    for time in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1e-12] {
        assert!(runtime.begin(id, time).is_err(), "accepted {time}");
    }
    Ok(())
}

#[test]
fn rejected_trial_replays_both_halves_and_discards_strobes() -> Result<()> {
    let mut runtime = VamsRuntime::default();
    let id = runtime.register("top.x1".into(), SEED)?;
    let mut reference = VamsRng::new(SEED, fnv1a(FNV_OFFSET, b"top.x1"));
    for step in 1..=4 {
        let mut trial = runtime.begin(id, step as f64)?;
        let bits = trial.rng().gaussian().to_bits();
        trial.strobe(0, "discard");
        // Advance past the spare too, then reject the whole trial.
        trial.rng().gaussian();
        trial.rng().gaussian();
        drop(trial);
        assert_eq!(runtime.strobes.iter().count(), step - 1);
        let mut retry = runtime.begin(id, step as f64)?;
        assert_eq!(retry.rng().gaussian().to_bits(), bits);
        assert_eq!(reference.gaussian().to_bits(), bits);
        retry.strobe(0, "keep");
        assert!(runtime.commit(retry));
    }
    assert!(runtime.strobes.iter().all(|s| &*s.message == "keep"));
    // A silent draw is still a state change, even if it only consumes
    // the spare without advancing the four generator words.
    for step in 5..=6 {
        let mut trial = runtime.begin(id, step as f64)?;
        assert_eq!(
            trial.rng().gaussian().to_bits(),
            reference.gaussian().to_bits()
        );
        assert!(runtime.commit(trial));
    }
    assert_eq!(runtime.strobes.iter().count(), 4);
    Ok(())
}

#[test]
fn out_of_order_strobes_across_chunks_round_trip_in_key_order() -> Result<()> {
    let mut runtime = VamsRuntime::default();
    let id = runtime.register("top.x".into(), SEED)?;
    let mut restored = runtime.clone();
    let n = 3 * StrobeBuffer::CHUNK;
    for time in (1..=n).chain((1..=n).rev()) {
        let mut event = runtime.begin(id, time as f64)?;
        event.strobe(5, time.to_string());
        runtime.commit(event);
    }
    let mut w = Encoder(vec![]);
    runtime.encode(&mut w);
    let mut r = Decoder(&w.0);
    restored.decode(&mut r)?;
    assert!(r.0.is_empty());
    assert_eq!(restored, runtime);
    for (i, entry) in restored.strobes.iter().enumerate() {
        let time = i / 2 + 1;
        assert_eq!(entry.time, time as f64);
        assert_eq!(
            entry.sequence,
            if i % 2 == 0 { time - 1 } else { 2 * n - time }
        );
    }
    Ok(())
}

#[test]
fn rng_and_strobes_are_bit_identical_on_one_four_and_eight_threads() -> Result<()> {
    const INSTANCES: usize = 32;
    fn run(threads: usize) -> Result<(Vec<u64>, Vec<u8>, Vec<u8>)> {
        let mut runtime = VamsRuntime::default();
        for i in (0..INSTANCES).rev() {
            runtime.register(format!("top.x{i:02}").into(), SEED)?;
        }
        let mut bits = vec![];
        for tick in 1..=5 {
            // Different partitions and reverse joins deliberately change
            // arrival order. All samples of an instance stay in VM order.
            let shared = &runtime;
            let arrivals = std::thread::scope(|scope| {
                let jobs: Vec<_> = (0..threads)
                    .map(|part| {
                        scope.spawn(move || {
                            (part..INSTANCES)
                                .step_by(threads)
                                .map(|i| {
                                    let mut trial = shared.begin(i, tick as f64).unwrap();
                                    let draws: [u64; 65] =
                                        std::array::from_fn(|_| trial.rng().gaussian().to_bits());
                                    let path = &shared.instances[i].path;
                                    for (stmt, text) in [(7, "z"), (2, "b"), (7, "a")] {
                                        trial.strobe(stmt, format!("{tick}:{path}:{text}\n"));
                                    }
                                    (trial, draws)
                                })
                                .collect::<Vec<_>>()
                        })
                    })
                    .collect();
                jobs.into_iter()
                    .rev()
                    .flat_map(|job| job.join().unwrap())
                    .collect::<Vec<_>>()
            });
            let mut tick_bits = [[0; 65]; INSTANCES];
            for (trial, draws) in arrivals {
                tick_bits[trial.instance] = draws;
                runtime.commit(trial);
            }
            assert_ne!(tick_bits[0], tick_bits[1]);
            bits.extend(tick_bits.into_iter().flatten());
        }
        let output: String = runtime.strobes.iter().map(|s| &*s.message).collect();
        let mut checkpoint = Encoder(vec![]);
        runtime.encode(&mut checkpoint);
        Ok((bits, output.into_bytes(), checkpoint.0))
    }

    let serial = run(1)?;
    let mut expected = String::new();
    for tick in 1..=5 {
        for i in 0..INSTANCES {
            for text in ["b", "z", "a"] {
                expected.push_str(&format!("{tick}:top.x{i:02}:{text}\n"));
            }
        }
    }
    assert_eq!(serial.1, expected.as_bytes());
    assert_eq!(serial, run(4)?);
    assert_eq!(serial, run(8)?);
    Ok(())
}

#[derive(Debug)]
struct Sampler;

impl StatefulEventEvaluator for Sampler {
    fn fire(
        &self,
        _: usize,
        _: f64,
        _: &[f64],
        slots: &mut [f64],
        effects: &mut VamsEvent,
    ) -> Result<Vec<f64>> {
        let sample = effects.rng().gaussian();
        if let Some(slot) = slots.first_mut() {
            *slot = sample;
        }
        effects.strobe(2, format!("{:016x}\n", sample.to_bits()));
        Ok(vec![])
    }
}

fn timer() -> Vec<Trigger> {
    vec![Trigger::Timer {
        start: 1.,
        period: Some(1.),
    }]
}

fn simulator(builder: CircuitBuilder, adaptive: bool) -> Result<Simulator> {
    Simulator::new(
        builder.build()?,
        Config {
            adaptive,
            initial_step: 1.,
            max_step: 1.,
            ..Config::default()
        },
        vec![],
        true,
    )
}

fn rng_bytes(rng: VamsRng) -> Vec<u8> {
    let mut w = Encoder(vec![]);
    rng.encode(&mut w);
    w.0
}

fn runtime(sim: &Simulator) -> &VamsRuntime {
    sim.circuit.transitions[0].runtime.as_deref().unwrap()
}

fn monitor_rng(sim: &Simulator) -> Vec<u8> {
    rng_bytes(runtime(sim).instances[0].rng)
}

#[test]
fn coincident_timers_share_one_landing_across_replay() -> Result<()> {
    let first = 1_f64;
    let late = first.next_up().next_up();
    let separate = f64::from_bits(first.to_bits() + 16);
    let mut b = CircuitBuilder::new();
    let once = |start| Trigger::Timer {
        start,
        period: None,
    };
    let clock = Trigger::Timer {
        start: separate,
        period: Some(separate.next_up() - separate),
    };
    b.bind_stateful_events(
        "top.m",
        SEED,
        vec![once(late), once(first), clock],
        vec![],
        vec![],
        Arc::new(Sampler),
    )?;
    let mut sim = simulator(b, false)?;
    assert_eq!(sim.circuit.next_timer(first.next_down()), Some(first));
    sim.advance(first)?;
    let mark = sim.snapshot()?;
    for _ in 0..2 {
        for t in [first, first.next_up(), late] {
            assert_eq!(sim.circuit.next_timer(t), Some(separate));
        }
        sim.advance(separate)?;
        let times: Vec<_> = runtime(&sim).strobes.iter().map(|s| s.time).collect();
        assert_eq!(times, [first, first, separate]);
        // A second tick of the same clock must remain pending even one ULP away.
        assert_eq!(sim.circuit.next_timer(separate), Some(separate.next_up()));
        sim.restore(&mark)?;
    }
    Ok(())
}

#[test]
fn initial_step_monitor_settles_in_one_pass() -> Result<()> {
    use crate::api::{AmsDriverHandle, AmsSignalId};
    use std::sync::atomic::{AtomicUsize, Ordering};

    let mut b = CircuitBuilder::new();
    b.bind_stateful_events(
        "top.monitor",
        SEED,
        vec![Trigger::Initial],
        vec![],
        vec![],
        Arc::new(Sampler),
    )?;
    // INITIAL_STEP is scheduled only in round zero. Count guard
    // initializations to detect even a redundant second DC solve.
    static PASSES: AtomicUsize = AtomicUsize::new(0);
    let probe = crate::cross(
        GROUND,
        crate::Threshold::Nonlinear {
            measure: |_| {
                PASSES.fetch_add(1, Ordering::Relaxed);
                0.
            },
            low: 1.,
            high: 1.,
            brackets: 1,
        },
        0,
        0,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    );
    let sim = Simulator::new(b.build()?, Config::default(), vec![probe], true)?;
    assert_eq!(PASSES.load(Ordering::Relaxed), 1);
    let mut rng = VamsRng::new(SEED, fnv1a(FNV_OFFSET, b"top.monitor"));
    let message = format!("{:016x}\n", rng.gaussian().to_bits());
    assert_eq!(sim.vams_strobes().collect::<Vec<_>>(), [message]);
    assert_eq!(monitor_rng(&sim), rng_bytes(rng));
    Ok(())
}

#[test]
fn adaptive_rejection_after_timer_restores_spare_and_strobe_on_retry_and_restart() -> Result<()> {
    use crate::dwr_controller::{DwrControlVerdict, DwrIntervalWeight, DwrStepController};

    #[derive(Debug)]
    struct Monitor(crate::Node);
    impl StatefulEventEvaluator for Monitor {
        fn fire(
            &self,
            event: usize,
            _: f64,
            x: &[f64],
            _: &mut [f64],
            effects: &mut VamsEvent,
        ) -> Result<Vec<f64>> {
            // Prime the spare at initialization. Each timer consumes it
            // and generates another pair, leaving a different spare.
            let first = effects.rng().gaussian().to_bits();
            if event == 1 {
                let second = effects.rng().gaussian().to_bits();
                let voltage = crate::voltage(x, self.0).to_bits();
                effects.strobe(0, format!("{voltage:016x} {first:016x} {second:016x}"));
            }
            Ok(vec![])
        }
    }

    let build = |threads| {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.resistor(out, GROUND, 1.);
        b.capacitor(out, GROUND, 1.);
        b.current(
            GROUND,
            out,
            crate::Source::Pwl(vec![(0., 0.), (1., 1.), (2., 101.)]),
        );
        b.bind_stateful_events(
            "top.rc",
            SEED,
            vec![
                Trigger::Initial,
                Trigger::Timer {
                    start: 1.,
                    period: Some(1.),
                },
            ],
            vec![],
            vec![],
            Arc::new(Monitor(out)),
        )?;
        let config = Config {
            osdi_workers: threads,
            adaptive: true,
            initial_step: 1.,
            max_step: 1.,
            atol: 0.1,
            ..Config::default()
        };
        Ok((Simulator::new(b.build()?, config, vec![], true)?, out))
    };

    // A clean serial run starts on the refined mesh. Compare the entire
    // encoded bank, including spare bits, timestamps and sequence numbers.
    let image = |sim: &Simulator| {
        let mut w = Encoder(vec![]);
        runtime(sim).encode(&mut w);
        w.0
    };
    let (mut clean, out) = build(1)?;
    clean.advance(0.5)?;
    let initial = image(&clean);
    clean.advance(1.)?;
    let prefix = image(&clean);
    clean.advance(2.)?;
    let expected = image(&clean);

    let mut rng = VamsRng::new(SEED, fnv1a(FNV_OFFSET, b"top.rc"));
    rng.gaussian();
    let first = rng.gaussian().to_bits();
    let second = rng.gaussian().to_bits();
    let after_timer = rng_bytes(rng);
    let third = rng.gaussian().to_bits();
    let fourth = rng.gaussian().to_bits();
    let voltage = clean.voltage(out).to_bits();
    let next = format!("{voltage:016x} {third:016x} {fourth:016x}");
    assert_eq!(monitor_rng(&clean), rng_bytes(rng));

    // Inner LTE checks precede event dispatch. The outer adaptive
    // controller can reject a whole step after observing its endpoint.
    // For v' + v = t with v(0) = 0, the exact v(1) is 1/e. One TR-BDF2
    // step misses by 17 mV, two half steps by less than 5 mV.
    let budget = |eta| {
        vec![DwrIntervalWeight {
            start: 0.,
            end: 1.,
            eta,
        }]
    };
    let controller = DwrStepController::new(budget(0.), 0.01, 0.5, 1., 1.)?;
    for threads in [1, 4, 8] {
        let (mut sim, out) = build(threads)?;
        let mut messages = vec![];
        let report = controller.run(
            &mut sim,
            1.,
            |sim, step, _| {
                if step.end == 0.5 {
                    assert_eq!(image(sim), initial);
                    assert_eq!(sim.vams_strobes().count(), 0);
                } else {
                    let voltage = sim.voltage(out).to_bits();
                    let message = format!("{voltage:016x} {first:016x} {second:016x}");
                    assert_eq!(sim.vams_strobes().collect::<Vec<_>>(), [message.as_str()]);
                    assert_eq!(monitor_rng(sim), after_timer);
                    messages.push(message);
                }
                step.end
            },
            |sim, _| Ok(budget(sim.voltage(out) - std::f64::consts::E.recip()).into()),
        )?;
        assert_eq!(report.verdict, DwrControlVerdict::FallbackUniform);
        assert_eq!(report.discarded_steps, 1);
        assert_eq!(report.samples, [0.5, 1.]);
        assert_ne!(messages[0], messages[1]);

        let mut disk = vec![];
        sim.save_analog(&mut disk)?;
        let (mut restart, _) = build(threads)?;
        restart.restart_analog(&disk[..])?;
        for run in [&mut sim, &mut restart] {
            assert_eq!(image(run), prefix);
            // The steeper second ramp also forces an inner LTE cutback.
            let rejected = run.stats.lte_rejected;
            let (step, _) = run.step(2.)?;
            assert!(run.stats.lte_rejected > rejected && step.end < 2.);
            assert_eq!(image(run), prefix);
            run.advance(2.)?;
            assert_eq!(
                run.vams_strobes().collect::<Vec<_>>(),
                [&messages[1], &next]
            );
            assert_eq!(image(run), expected);
            assert_eq!(run.trajectory_digest(), clean.trajectory_digest());
        }
    }
    Ok(())
}

#[test]
fn simulator_snapshot_and_disk_restore_preserve_history_and_continuation() -> Result<()> {
    let build = |seed| {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let slot = b.transition_voltage(out, GROUND, 0., 0., 1., 1.)?;
        b.bind_stateful_events(
            "top.z",
            seed,
            timer(),
            vec![slot],
            vec![],
            Arc::new(Sampler),
        )?;
        b.bind_stateful_events("top.a", seed, timer(), vec![], vec![], Arc::new(Sampler))?;
        Ok((simulator(b, false)?, out))
    };
    let (mut live, out) = build(SEED)?;
    live.advance(1.)?;
    let mark = live.snapshot()?;
    let mut bytes = vec![];
    live.save_analog(&mut bytes)?;
    let prefix = live.vams_strobes().collect::<String>();
    assert_eq!(live.vams_strobes().count(), 2);

    let continuation = |sim: &mut Simulator| -> Result<_> {
        let mut bits = vec![];
        for step in 2..=8 {
            sim.advance(step as f64)?;
            bits.push(sim.voltage(out).to_bits());
        }
        Ok((bits, sim.vams_strobes().collect::<String>()))
    };
    let expected = continuation(&mut live)?;
    let mut streams =
        ["top.a", "top.z"].map(|p| VamsRng::new(SEED, fnv1a(FNV_OFFSET, p.as_bytes())));
    let mut ordered = String::new();
    for _ in 1..=8 {
        for rng in &mut streams {
            ordered.push_str(&format!("{:016x}\n", rng.gaussian().to_bits()));
        }
    }
    assert_eq!(expected.1, ordered);
    live.restore(&mark)?;
    assert_eq!(live.vams_strobes().collect::<String>(), prefix);
    assert_eq!(continuation(&mut live)?, expected);

    let (mut replay, _) = build(SEED)?;
    replay.restart_analog(&bytes[..])?;
    assert_eq!(replay.vams_strobes().collect::<String>(), prefix);
    assert_eq!(continuation(&mut replay)?, expected);
    assert!(build(SEED + 1)?.0.restart_analog(&bytes[..]).is_err());
    Ok(())
}

#[test]
fn failed_step_cannot_publish_earlier_monitor_effects() -> Result<()> {
    use std::sync::atomic::{AtomicBool, Ordering};
    #[derive(Debug)]
    struct RejectOnce(AtomicBool);
    impl StatefulEventEvaluator for RejectOnce {
        fn fire(
            &self,
            _: usize,
            _: f64,
            _: &[f64],
            _: &mut [f64],
            effects: &mut VamsEvent,
        ) -> Result<Vec<f64>> {
            effects.strobe(0, "done");
            if self.0.swap(false, Ordering::Relaxed) {
                return Err(error("reject trial"));
            }
            Ok(vec![])
        }
    }
    for adaptive in [false, true] {
        let mut b = CircuitBuilder::new();
        b.bind_stateful_events("a", SEED, timer(), vec![], vec![], Arc::new(Sampler))?;
        b.bind_stateful_events(
            "b",
            SEED,
            timer(),
            vec![],
            vec![],
            Arc::new(RejectOnce(AtomicBool::new(true))),
        )?;
        let mut sim = simulator(b, adaptive)?;
        let mut rng = VamsRng::new(SEED, fnv1a(FNV_OFFSET, b"a"));
        assert_eq!(sim.step(1.).unwrap_err(), error("reject trial"));
        assert_eq!(sim.time, 0.);
        assert_eq!(monitor_rng(&sim), rng_bytes(rng));
        assert_eq!(sim.vams_strobes().count(), 0);
        if adaptive {
            // Evaluator errors return to the caller. Retry with a shorter
            // horizon before landing on the same pair of timers again.
            assert_eq!(sim.step(0.5)?.0.end, 0.5);
            assert_eq!(monitor_rng(&sim), rng_bytes(rng));
            assert_eq!(sim.vams_strobes().count(), 0);
        }
        sim.step(1.)?;
        assert_eq!(
            sim.vams_strobes().collect::<String>(),
            format!("{:016x}\ndone", rng.gaussian().to_bits())
        );
        assert_eq!(monitor_rng(&sim), rng_bytes(rng));
    }
    Ok(())
}
