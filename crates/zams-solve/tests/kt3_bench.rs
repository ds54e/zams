use std::time::Instant;
use zams_solve::{api::*, benchmarks::*, *};

#[test]
fn kt3_cp_pll_lock_and_speculation_determinism() -> Result<()> {
    let mut baseline = None;
    let mut previous_waste = 0;
    for depth in [1, 8, 64] {
        let cfg = PllConfig {
            speculation_depth: depth,
            ..Default::default()
        };
        let report = run_cp_pll_standalone(&cfg)?;
        let hashes = (report.committed_trajectory_hash, report.event_hash);
        println!("PLL depth={depth} freq={:.9} Hz error={:.9} ppm ctrl={:.12} V rising={} {:?} time={:?} trajectory={:016x} events={:016x}",report.locked_freq_hz,report.freq_error_ppm,report.final_v_ctrl,report.vco_rising_edges,report.metrics,report.wall_time,hashes.0,hashes.1);
        assert!(report.freq_error_ppm < 100.);
        assert!((report.final_v_ctrl - cfg.v_nom).abs() < 0.005);
        assert!((23_500..=24_500).contains(&report.vco_rising_edges));
        assert!(report.metrics.wasted_steps > 0 && report.metrics.rollback_count > 0);
        assert_eq!(
            report.metrics.a2d_events + report.metrics.d2a_changes,
            report.metrics.boundary_events
        );
        assert!(report.metrics.wasted_steps > previous_waste);
        previous_waste = report.metrics.wasted_steps;
        assert_eq!(*baseline.get_or_insert(hashes), hashes);

        let (mut bridge, n) = build_cp_pll(&cfg)?;
        let replay = replay_recorded_da(
            &mut bridge,
            &report.trace,
            &[cfg.vco_part],
            &[n.v_ctrl, n.phase],
        )?;
        println!(
            "PLL replay depth={depth} {:?} time={:?} trajectory={:016x} events={:016x}",
            replay.metrics, replay.wall_time, replay.committed_trajectory_hash, replay.event_hash
        );
        assert_eq!(
            (replay.committed_trajectory_hash, replay.event_hash),
            hashes
        );
        assert_eq!(replay.final_voltages[0].1, report.final_v_ctrl);
        assert_eq!(event_log_hash(&replay.a2d_events), report.event_hash);
        assert!(bridge.history_len() <= 128);
    }
    Ok(())
}

#[test]
fn kt3_sar_1024_sweep_and_vpi_adapter() -> Result<()> {
    let cfg = SarBenchConfig::default();
    let inputs = sar_sine_inputs_lsb(cfg.num_samples);
    let r = run_sar_sweep_standalone(&cfg, &inputs)?;
    println!("SAR N={} code_diff={} DAC={:.9e} LSB ENOB={:.9} droop={:.9} mV residual={:.9e} C {:?} time={:?} trajectory={:016x} events={:016x}",r.num_samples,r.max_code_diff,r.max_dac_err_lsb,r.enob_bits,r.peak_droop_mv,r.max_charge_residual_c,r.metrics,r.wall_time,r.committed_trajectory_hash,r.event_hash);
    assert_eq!(r.codes.len(), 1024);
    for (&actual, &input) in r.codes.iter().zip(&inputs) {
        assert_eq!(actual, input.floor() as u16, "input={input}");
    }
    assert!(r.max_dac_err_lsb <= 0.25 && r.enob_bits > 9.8);
    assert!(r.peak_droop_mv > 4. && r.max_charge_residual_c <= 1e-20);
    let (mut bridge, n) = build_sar_sweep(&cfg, &inputs)?;
    let replay = replay_recorded_da(&mut bridge, &r.trace, &[cfg.cmp_part], &[n.top, n.rail])?;
    println!(
        "SAR replay {:?} time={:?} trajectory={:016x} events={:016x}",
        replay.metrics, replay.wall_time, replay.committed_trajectory_hash, replay.event_hash
    );
    assert_eq!(
        (replay.committed_trajectory_hash, replay.event_hash),
        (r.committed_trajectory_hash, r.event_hash)
    );
    assert_eq!(replay.a2d_events.len() as u64, r.metrics.a2d_events);

    verify_vpi(&cfg, &inputs, &r)?;
    let cfg = SarBenchConfig {
        num_samples: 16,
        ..cfg
    };
    let inputs = sar_sine_inputs_lsb(cfg.num_samples);
    let reference = run_sar_sweep_standalone(&cfg, &inputs)?;
    for depth in [1, 64] {
        let alternative = run_sar_sweep_standalone(
            &SarBenchConfig {
                speculation_depth: depth,
                ..cfg.clone()
            },
            &inputs,
        )?;
        assert_eq!(alternative.codes, reference.codes);
        assert_eq!(
            (
                alternative.committed_trajectory_hash,
                alternative.event_hash
            ),
            (reference.committed_trajectory_hash, reference.event_hash)
        );
    }
    verify_vpi(&cfg, &inputs, &reference)
}

fn verify_vpi(cfg: &SarBenchConfig, inputs: &[f64], reference: &SarSweepReport) -> Result<()> {
    let start = Instant::now();
    let (mut bridge, _) = build_sar_sweep(cfg, inputs)?;
    bridge.stop_at(reference.trace.end)?;
    let mut adapter = VpiSolverAdapter::new(bridge, [cfg.cmp_part]);
    let (mut high, mut driven, mut tick) = (false, 0u16, 0);
    let mut codes = vec![];
    let observe = |batch: Vec<AmsBoundaryEvent>, high: &mut bool| {
        for e in batch {
            *high = e.drive.value == AmsValue::scalar_1();
        }
    };
    for _ in inputs {
        let mut code = 0;
        for round in 0..11 {
            let trial = if round < 10 {
                code | (1 << (9 - round))
            } else {
                code
            };
            let changes: Vec<_> = (0..10)
                .filter(|j| (driven ^ trial) & (1 << j) != 0)
                .map(|j| BoundaryChange {
                    slot: j,
                    value: AmsValue::from_u64(1, u64::from((trial >> j) & 1)),
                    strength: vec![(6, 6)],
                    forced_bits: vec![],
                })
                .collect();
            let at = PhysTime::at(SvTick(tick));
            observe(adapter.put_digital(at, &changes)?, &mut high);
            driven = trial;
            adapter.seal_at(SvTick(tick), at)?;
            tick += cfg.bit_period_ticks;
            let next = PhysTime::at(SvTick(tick));
            while let Some(edge) = adapter.next_event_time(next)? {
                if tick == cfg.bit_period_ticks {
                    assert_eq!(adapter.next_event_time(next)?, Some(edge));
                }
                observe(adapter.step_to(edge)?, &mut high);
            }
            observe(adapter.step_to(next)?, &mut high);
            if !high && round < 10 {
                code = trial;
            }
        }
        codes.push(code);
    }
    adapter.seal_at(SvTick(tick), reference.trace.end)?;
    let b = adapter.bridge();
    println!(
        "SAR VPI N={} {:?} time={:?} standalone={:?} trajectory={:016x} events={:016x}",
        inputs.len(),
        b.metrics(),
        start.elapsed(),
        reference.wall_time,
        b.committed_trajectory_hash(),
        b.event_hash()
    );
    assert_eq!(codes, reference.codes);
    assert_eq!(
        (b.committed_trajectory_hash(), b.event_hash()),
        (reference.committed_trajectory_hash, reference.event_hash)
    );
    Ok(())
}

#[test]
fn analytic_guards_resolve_reversals_in_one_dense_step() -> Result<()> {
    let driver = PllConfig::default().vco_driver;
    // A parabolic phase increases from 1/4 to 2 1/4 cycles and returns.
    // Its pad, and a separate differential comparator, have equal endpoints.
    let step = DenseStep {
        start: 0.,
        end: 1.,
        middle: 0.5,
        method: Method::Trapezoidal,
        first: vec![0.25, 0.75].into(),
        stage: vec![2.25, 1.75],
        last: vec![0.25, 0.75].into(),
    };
    let mut clock = cross(
        Node(0),
        Threshold::Periodic {
            period: 1.,
            offset: 0.125,
        },
        0,
        0,
        driver,
    );
    clock.initialize(&step.first);
    let edges = clock.observe(&step)?;
    let levels = [0.625, 1.125, 1.625, 2.125, 2.125, 1.625, 1.125, 0.625];
    assert_eq!(edges.len(), levels.len());
    for (i, (e, level)) in edges.iter().zip(levels).enumerate() {
        assert!((0.25 + 8. * e.time * (1. - e.time) - level).abs() < 1e-14);
        assert_eq!(e.value, if i % 2 == 0 { Logic::Low } else { Logic::High });
    }
    let mut cmp = cross(
        Node(0),
        Threshold::Differential {
            reference: Node(1),
            low: 0.,
            high: 0.,
        },
        0,
        1,
        driver,
    );
    cmp.initialize(&step.first);
    let edges = cmp.observe(&step)?;
    assert_eq!(edges.len(), 2);
    for (i, e) in edges.iter().enumerate() {
        assert!((4. * e.time * (1. - e.time) - 0.5).abs() < 1e-14);
        assert_eq!(e.value, if i == 0 { Logic::High } else { Logic::Low });
    }
    Ok(())
}

#[test]
fn bounded_certification_counts_only_discarded_and_sealed_steps() -> Result<()> {
    let cfg = PllConfig::default();
    let (mut bridge, _) = build_cp_pll(&cfg)?;
    bridge.set_speculation_depth(1);
    let upper = PhysTime::from_sec(20e-9, cfg.tick_sec)?;
    // A quiet, indirect producer allows the electrical group to work ahead
    // while leaving its VCO publications queued.
    assert_eq!(
        bridge.certify(PhysTime(0), upper, 0, &[99])?,
        Certification::Pending
    );
    assert_eq!(bridge.simulator().stats.accepted, 1);
    assert_eq!(bridge.metrics(), BridgeMetrics::default());
    bridge.invalidate(1, &[cfg.up_slot])?;
    let m = bridge.metrics();
    assert_eq!((m.wasted_steps, m.rollback_count), (1, 1));
    bridge.invalidate(1, &[cfg.up_slot])?;
    assert_eq!(bridge.metrics(), m);
    while bridge.certify(PhysTime(0), upper, 1, &[99])? == Certification::Pending {}
    let event = bridge.negotiate(Some(upper.tick_rn()?), 1)?;
    assert!(matches!(event, Certification::Earliest(_)));
    assert_eq!(bridge.metrics(), m);
    bridge.seal(upper.tick_rn()?, upper)?;
    let committed = bridge.metrics().committed_steps;
    assert!(committed > 0);
    bridge.seal(upper.tick_rn()?, upper)?;
    assert_eq!(bridge.metrics().committed_steps, committed);
    Ok(())
}
