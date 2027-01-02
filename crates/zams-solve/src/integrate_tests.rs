use super::*;

#[test]
fn trapezoidal_defect_captures_rounded_endpoint() -> Result<()> {
    let path = crate::native::temp_dir().join(format!("trap-rounded-{}.zfr", std::process::id()));
    let config = Config {
        method: Method::Trapezoidal,
        adaptive: false,
        initial_step: 0.03,
        max_step: 1.,
        flight_record_path: Some(path.clone()),
        ..Default::default()
    };
    let circuit = crate::parse_netlist("I1 0 out PWL(0 0 1 1)\nR1 out 0 1\nC1 out 0 1")?;
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    sim.step(0.03)?;
    let end = 0.29;
    assert_ne!(sim.time + (end - sim.time), end);
    sim.scratch.defect_history.clear();
    sim.scratch.stage_defect = (usize::MAX, f64::NAN);
    sim.trial(end, Method::Trapezoidal, false, false, &[])
        .map_err(|e| e.diagnose(&sim.circuit))?;
    assert_eq!(sim.scratch.defect_history, sim.scratch.history);
    assert!(sim.scratch.stage_defect.1 < 1e-14);
    drop(sim);
    std::fs::remove_file(path).unwrap();
    Ok(())
}

#[test]
fn first_nan_dominates_stage_defects() {
    let (row, value) = [1., f64::NAN, f64::INFINITY, f64::NAN]
        .into_iter()
        .enumerate()
        .fold((0, 0.), worst_defect);
    assert_eq!(row, 1);
    assert!(value.is_nan());
}

#[test]
fn uic_escape_requires_convergence_and_a_strict_4096_fold_cut() {
    let mut start = UicStart {
        h_first: 4096.,
        largest: 0.,
        escaped: false,
    };
    assert_eq!(start.escape(0.5), None);
    start.largest = 2048.;
    assert_eq!(start.escape(1.), None);
    assert_eq!(start.escape(1_f64.next_down()), Some(2048.));
    assert_eq!(start.escape(0.5), None);
}

#[test]
fn noise_cell_limited_steps_count_only_accepted_boundaries() -> Result<()> {
    let width = 2_f64.powi(-32);
    let stop = 8.5 * width;
    let run = |noisy: bool, step| -> Result<_> {
        let config = Config {
            white_noise_seed: noisy.then_some(173),
            noise_fmax: noisy.then_some(0.5 / width),
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: step,
            max_step: step,
            ..Default::default()
        };
        let circuit = crate::parse_netlist("R1 out 0 1k\nC1 out 0 100p")?;
        let mut sim = Simulator::new(circuit, config, vec![], true)?;
        let mut trace = Vec::new();
        while sim.time < stop {
            sim.step(stop)?;
            trace.push((sim.time.to_bits(), sim.x[0].to_bits()));
        }
        Ok((trace, sim.stats.cell_limited_steps))
    };
    let (clamped, count) = run(true, 4. * width)?;
    assert_eq!(count, 8);
    assert_eq!(clamped.len(), 9); // The last half cell ends at tstop.
    assert_eq!(clamped, run(true, width)?.0);
    assert_eq!(run(false, 4. * width)?.1, 0);
    Ok(())
}

#[test]
fn gear_resumes_after_one_second_order_noise_restart_on_a_fixed_grid() -> Result<()> {
    let h = 2_f64.powi(-32);
    let config = Config {
        method: Method::Gear2,
        white_noise_seed: Some(1),
        noise_fmax: Some(0.25 / h),
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Default::default()
    };
    let circuit = crate::parse_netlist("R1 out 0 1k\nC1 out 0 100p")?;
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    let stop = 6. * h;
    assert_eq!(sim.step(stop)?.0.method, Method::BackwardEuler);
    assert_eq!(sim.step(stop)?.0.method, Method::Gear2);
    for _ in 0..2 {
        assert_eq!(sim.step(stop)?.0.method, Method::TrBdf2);
        assert_eq!(sim.step(stop)?.0.method, Method::Gear2);
    }
    assert_eq!(sim.stats.cell_limited_steps, 3);
    Ok(())
}

#[test]
fn gear_restarts_on_the_draw_frozen_by_a_coincident_source_jump() -> Result<()> {
    let h = 2_f64.powi(-32);
    let edge = 2. * h;
    let circuit = crate::parse_netlist(&format!(
        "V1 in 0 PWL(0 0 {edge} 0 {edge} 1)\nR1 in out 1k\nC1 out 0 100p"
    ))?;
    let config = Config {
        method: Method::Gear2,
        white_noise_seed: Some(1),
        noise_fmax: Some(0.5 / edge),
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Default::default()
    };
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    let stop = 4. * h;
    sim.step(stop)?;
    sim.step(stop)?;
    assert_eq!(sim.time, edge);
    assert!(!sim.will_freeze_noise());
    let cell = sim.controller.noise_cell.as_ref().unwrap();
    assert_eq!(cell.index, 1);
    let draw = cell.current.clone();
    assert_eq!(sim.step(stop)?.0.method, Method::TrBdf2);
    assert!(Arc::ptr_eq(
        &draw,
        &sim.controller.noise_cell.as_ref().unwrap().current
    ));
    assert_eq!(sim.step(stop)?.0.method, Method::Gear2);
    Ok(())
}

#[test]
fn gear_retries_a_failed_cell_start_with_the_same_draw_and_order() -> Result<()> {
    let h = 2_f64.powi(-32);
    let config = Config {
        method: Method::Gear2,
        white_noise_seed: Some(1),
        noise_fmax: Some(0.25 / h),
        adaptive: false,
        initial_step: h,
        max_step: h,
        ..Default::default()
    };
    let circuit = crate::parse_netlist("R1 out 0 1k\nC1 out 0 100p")?;
    let mut sim = Simulator::new(circuit, config, vec![], true)?;
    let stop = 4. * h;
    sim.step(stop)?;
    sim.step(stop)?;
    assert!(sim.will_freeze_noise());
    // Force a terminal failure after the freeze, before accepting any interval.
    sim.controller.next_h = h * f64::EPSILON / 2.;
    assert!(sim
        .step(stop)
        .unwrap_err()
        .to_string()
        .contains("below floating point resolution"));
    assert_eq!(sim.time, 2. * h);
    let draw = sim.controller.noise_cell.as_ref().unwrap().current.clone();
    sim.controller.next_h = h;
    assert_eq!(sim.step(stop)?.0.method, Method::TrBdf2);
    assert!(Arc::ptr_eq(
        &draw,
        &sim.controller.noise_cell.as_ref().unwrap().current
    ));
    assert_eq!(sim.step(stop)?.0.method, Method::Gear2);
    Ok(())
}

#[test]
fn uic_escape_preserves_held_noise_and_cell_boundary() -> Result<()> {
    let h = 2_f64.powi(-30);
    let config = Config {
        white_noise_seed: Some(173),
        noise_fmax: Some(0.25 / h),
        initial_step: h,
        max_step: h,
        adaptive: false,
        uic: true,
        ..Default::default()
    };
    let mut sim = Simulator::new(
        crate::parse_netlist("R1 a 0 1k\nC1 a 0 1p")?,
        config,
        vec![],
        false,
    )?;
    sim.step(h)?;
    let draw = sim.controller.noise_cell.as_ref().unwrap().current.clone();
    for boundary in [false, true] {
        if boundary {
            sim.step(2. * h)?;
        }
        sim.controller.finish_uic_escape(h);
        assert!(Arc::ptr_eq(
            &sim.controller.noise_cell.as_ref().unwrap().current,
            &draw
        ));
        assert_eq!(sim.controller.freeze_next_cell, boundary);
    }
    Ok(())
}

#[test]
fn mx_deadband_recovery_and_accelerating_storage() {
    let mut ladder = MxLadder::default();
    for err in [0.55, 0.75, 1.] {
        assert!(ladder.hold(err, false, None));
    }
    for err in [0.18, 0.35, 0.55_f64.next_down()] {
        assert!(!ladder.hold(err, false, None));
    }
    assert!(!ladder.hold(1_f64.next_up(), false, None));
    assert!(ladder.hold(0.01, true, None));
    assert!(!ladder.hold(0.01, false, None));
    assert!(!ladder.hold(0.01, false, Some((1, 0.01))));
    assert!(!ladder.hold(0.04, false, Some((2, 0.04))));
    assert!(ladder.hold(0.12, false, Some((2, 0.12))));
}

#[test]
fn mx_boundary_curvature_uses_nonuniform_accepted_samples() -> Result<()> {
    use crate::api::{AmsDriverHandle, AmsSignalId};
    let c = crate::parse_netlist("R1 a 0 1\nC1 a 0 1")?;
    let guard = SsE2l::new(
        c.node("a").unwrap(),
        crate::Threshold::Absolute { low: 1., high: 1. },
        0,
        0,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    );
    let mut sim = Simulator::new(c, Config::default(), vec![guard], true)?;
    for (time, v) in [(0., 0.), (1., 1.)] {
        sim.controller.charge_history.push(ChargeSample {
            time,
            x: Arc::from([v]),
            q: Arc::from([v]),
        });
    }
    // For t² the second divided difference is one on either grid.
    let mut s = DenseStep {
        start: 3.,
        end: 4.,
        middle: 0.5,
        first: Arc::from([9.]),
        last: Arc::from([16.]),
        stage: vec![12.25],
        method: Method::SpiceTrap,
    };
    assert!(!sim.boundary_curvature_spike(&s));
    s.last = Arc::from([25.]); // exactly four times
    assert!(!sim.boundary_curvature_spike(&s));
    s.last = Arc::from([26.]);
    assert!(sim.boundary_curvature_spike(&s));
    sim.controller.cut_history(false);
    assert!(!sim.boundary_curvature_spike(&s));
    Ok(())
}

#[test]
fn cached_dd3_preserves_first_peak_and_rejection_order_across_chunks() -> Result<()> {
    let n = 2 * CHUNK_ROWS + 7;
    for workers in [1, 6, 12, 20] {
        let mut scratch = LteScratch::default();
        for rejected in [true, false] {
            let scores = |range: Range<usize>| {
                range.map(move |i| {
                    let score = if i % CHUNK_ROWS == 3 {
                        if rejected {
                            5. + (i / CHUNK_ROWS) as f64
                        } else {
                            0.875
                        }
                    } else {
                        0.125
                    };
                    ((LteKind::Charge, n - i, score), [i as f64, -(i as f64)])
                })
            };
            let (peak, failure) = measure_stencil::<true, _>(
                &mut scratch,
                n,
                workers,
                scores,
                std::iter::empty(),
                1.,
                true,
            )?;
            assert_eq!(failure.is_some(), rejected);
            if rejected {
                assert_eq!(peak, 5.);
            } else {
                assert_eq!(scratch.history_peak, Some((n - 3, 0.875)));
                for (i, diff) in scratch.trial_dd3.iter().enumerate() {
                    assert_eq!(
                        diff.map(f64::to_bits),
                        [i as f64, -(i as f64)].map(f64::to_bits)
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn accepted_dd3_matches_cold_rows_caps_and_retries() -> Result<()> {
    let circuit = crate::parse_netlist(
        "V1 in 0 SIN(0 1 1meg)\nR1 in p 1k\nC1 p 0 10p\nC2 p q 1p\nR2 q 0 1k\nC3 q 0 10p\nR3 q r 1k\nC4 r 0 5p",
    )?;
    let plan = circuit.history_lte();
    assert!(!plan.rows.is_empty() && !plan.caps.is_empty());
    let count = plan.rows.len() + plan.caps.len();
    for method in [Method::SpiceTrap, Method::Gear2] {
        let config = Config {
            method,
            rtol: 1e-5,
            initial_step: 1e-9,
            max_step: 2.5e-7,
            ..Default::default()
        };
        let mut warm = Simulator::new(circuit.worker_clone()?, config.clone(), vec![], true)?;
        let mut cold = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let mut hits = 0;
        for _ in 0..80 {
            if warm.controller.charge_history.dd3_valid {
                assert_eq!(warm.scratch.accepted_dd3.len(), count);
                hits += 1;
            }
            cold.scratch.accepted_dd3.clear();
            for sim in [&mut warm, &mut cold] {
                sim.step(5e-6)?;
            }
            assert_eq!(warm.stats.last_lte.to_bits(), cold.stats.last_lte.to_bits());
            assert_eq!(warm.trajectory_hash, cold.trajectory_hash);
            assert_eq!(warm.stats.rejected, cold.stats.rejected);
            for (a, b) in warm
                .scratch
                .accepted_dd3
                .iter()
                .zip(&cold.scratch.accepted_dd3)
            {
                assert_eq!(a.map(f64::to_bits), b.map(f64::to_bits));
            }
        }
        assert!(hits > 60 && warm.stats.rejected > 0);
        let mark = warm.snapshot()?;
        warm.step(5e-6)?;
        warm.restore(&mark)?;
        assert!(warm.scratch.accepted_dd3.is_empty());
        warm.step(5e-6)?;
        assert!(warm.controller.charge_history.dd3_valid);
        warm.controller.charge_history[0].q = cold.controller.charge_history[0].q.clone();
        assert!(!warm.controller.charge_history.dd3_valid);
    }
    Ok(())
}

#[test]
fn mx_proactive_damping_is_opt_in() {
    for v in ["0", "1"] {
        assert!(zams_api::ZamsEnv::parse([("ZAMS_MX_PROACTIVE_DAMP", v)]).is_err());
    }
}

fn ladder_ramp(preset: Option<crate::ReducedPreset>, osdi_workers: usize) -> Result<Simulator> {
    let mut c = crate::parse_netlist(
        "I1 0 p PWL(0 0 1u 1m 2u -1m 3u 1m 4u -1m 5u 0)\nR1 p 0 1k\nC1 p 0 10p",
    )?;
    c.set_reduced_preset(preset);
    Simulator::new(
        c,
        Config {
            method: Method::SpiceTrap,
            reduced_newton: preset.is_some(),
            reduced_step_control: preset.is_some(),
            step_ladder: true,
            errpreset: ErrPreset::Liberal,
            rtol: 1e-5,
            initial_step: 1e-9,
            max_step: 2.5e-7,
            osdi_workers,
            ..Default::default()
        },
        vec![],
        true,
    )
}

#[test]
fn mx_ramp_rejects_less_and_preserves_legacy_trajectories() -> Result<()> {
    let mx = Some(crate::ReducedPreset::Mx {
        reference_max_step: 2.5e-7,
    });
    // Accepted time and state hashes before hysteresis.
    for (preset, baseline) in [
        (mx, 0xb37f4ee42e9e21fb),
        (Some(crate::ReducedPreset::Ax), 0xb37f4ee42e9e21fb),
        (None, 0xf5fdf3f7466e014c),
    ] {
        let mut sim = ladder_ramp(preset, 1)?;
        let mut repeats = 0;
        let mut prev_k = 0;
        let mut corners = 0;
        while sim.time < 5e-6 {
            let s = sim.step(5e-6)?.0;
            let h = s.end - s.start;
            let k = (2. / h).to_bits();
            repeats += u64::from(k == prev_k);
            prev_k = k;
            if sim.circuit.is_corner(s.end) {
                corners += 1;
            }
        }
        assert!(corners >= 4);
        assert_eq!(sim.trajectory_hash, baseline);
        if matches!(preset, Some(crate::ReducedPreset::Mx { .. })) {
            assert_eq!((sim.stats.rejected, repeats), (12, 24));
        }
    }
    Ok(())
}

#[test]
fn mx_ringing_retry_holds_the_gear_interval() -> Result<()> {
    let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
    c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
        reference_max_step: 3.,
    }));
    let config = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        step_ladder: true,
        errpreset: ErrPreset::Liberal,
        rtol: 2.5e-4,
        initial_step: 1.5,
        min_step: 1.5,
        max_step: 1.5,
        trtol: Some(1e6),
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], false)?;
    sim.advance(3.)?;
    // The Trap interval now crosses zero. Permit a longer next step
    // to distinguish the post-rejection hold from max_step clipping.
    sim.config.min_step = 1e-12;
    sim.config.max_step = 6.;
    sim.controller.next_h = 3.;
    let retry = sim.step(6.)?.0;
    assert_eq!(retry.method, Method::Gear2);
    assert_eq!(sim.stats.rejection_reasons.ringing, 1);
    assert_eq!(sim.controller.damping(), 1);
    Ok(())
}

#[test]
fn mx_retry_snapshot_and_workers_replay_each_accepted_bit() -> Result<()> {
    let trace = |sim: &mut Simulator| -> Result<_> {
        let mut bits = Vec::new();
        while sim.time < 5e-6 {
            let step = sim.step(5e-6)?.0;
            bits.extend([
                step.end.to_bits(),
                sim.stats.last_lte.to_bits(),
                sim.controller.next_h.to_bits(),
                sim.trajectory_hash,
                sim.stats.rejected,
            ]);
            bits.extend(
                step.stage
                    .iter()
                    .chain(step.last.iter())
                    .map(|v| v.to_bits()),
            );
        }
        Ok(bits)
    };
    let mut reference = None;
    for workers in [1, 6, 12, 20] {
        let mut sim = ladder_ramp(
            Some(crate::ReducedPreset::Mx {
                reference_max_step: 2.5e-7,
            }),
            workers,
        )?;
        while sim.stats.rejected == 0 || !sim.controller.charge_history.dd3_valid {
            sim.step(5e-6)?;
        }
        let mark = sim.snapshot()?;
        let mut bytes = Vec::new();
        sim.save_analog(&mut bytes)?;
        let expected = trace(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(trace(&mut sim)?, expected);
        sim.restore(&mark)?;
        sim.restart_analog(&bytes[..])?;
        assert!(sim.scratch.accepted_dd3.is_empty());
        assert_eq!(trace(&mut sim)?, expected);
        assert_eq!(reference.get_or_insert_with(|| expected.clone()), &expected);
    }
    Ok(())
}

#[test]
fn reduced_newton_preserves_full_newton_at_zero_ulp() -> Result<()> {
    assert!(!Config::default().reduced_newton);
    let circuit = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
    // Accepted (time, voltage) bits from full Newton before adding the switch.
    let expected = [
        (0x3d719799812dea11, 0x3ea0c5305e17afb0),
        (0x3d9279761efa803f, 0x3ee279360c67ecbb),
        (0x3d9fb4e0e937823e, 0x3efb2e51af5f1eed),
        (0x3da8acf8aad74dee, 0x3f1070eaea65bc00),
    ];
    for reduced_newton in [false, true] {
        let config = Config {
            reduced_newton,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        for sample in expected {
            sim.step(1e-9)?;
            assert_eq!((sim.time.to_bits(), sim.x[0].to_bits()), sample);
        }
    }
    Ok(())
}

#[test]
fn reduced_newton_quadratic_predictor_limits_rows_independently() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let moving = b.node("moving");
    b.resistor(rail, moving, 100.);
    let branch = b.voltage(rail, GROUND, Source::Dc(1.));
    let mut sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
    let mut pred = Vec::new();
    let mut base = vec![0.; sim.x.len()];
    base[rail.0] = 1.;
    base[branch.0] = -0.;
    let mut recent = base.clone();
    recent[moving.0] = -0.03125;
    recent[branch.0] = 0.001;
    let mut old = recent.clone();
    old[moving.0] = -0.046875;
    old[branch.0] = 0.002;

    // Each row can veto the entire seed in either Newton mode.
    for reduced_newton in [false, true] {
        sim.config.reduced_newton = reduced_newton;
        let mut predict = |recent: &[f64], old: &[f64]| {
            sim.quadratic_predictor([&base, recent, old], 1., 1., 1., &mut pred)
        };
        let mut stale = old.clone();
        stale[rail.0] = 0.96875;
        assert!(!predict(&recent, &stale));
        stale[rail.0] = old[rail.0];
        stale[branch.0] = 0.01;
        assert!(!predict(&recent, &stale));

        for sign in [-1., 1.] {
            let mut recent = recent.clone();
            let mut old = old.clone();
            recent[rail.0] = 1. - sign * 0.125;
            old[rail.0] = 1. - sign * 0.25;
            assert!(!predict(&recent, &old));
        }
        assert!(predict(&recent, &old));
        assert_eq!(pred[rail.0], 1.);
        assert_eq!(pred[moving.0], 0.046875);
        assert_eq!(pred[branch.0], -0.001);
    }
    Ok(())
}

fn reduced_chain(mos: bool) -> Result<Circuit> {
    use crate::{CircuitBuilder, DiodeCapacitance, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let input = b.node("input");
    b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
    let mut last = input;
    for i in 0..9 {
        let node = b.node(&format!("rc{i}"));
        b.resistor(last, node, 120.);
        b.capacitor(node, GROUND, 20e-15);
        last = node;
    }
    if mos {
        b.mos1(Mos1::new(MosType::Nmos, last, last, GROUND, GROUND));
    } else {
        b.diode_with_capacitance(
            last,
            GROUND,
            1e-14,
            0.026,
            DiodeCapacitance::new(1e-14, 1., 0.3, 0.5, 2e-12)?,
        );
    }
    b.build()
}

fn reduced_trace(
    c: &Circuit,
    enabled: bool,
    workers: usize,
) -> Result<(Vec<f64>, u64, crate::NewtonTiming)> {
    let mut sim = Simulator::new(
        c.worker_clone()?,
        Config {
            method: Method::TrBdf2,
            initial_step: 1e-12,
            max_step: 1e-11,
            // Keep adaptive LTE and retries enabled while comparing the
            // same mesh across the two different factorization orders.
            step_ladder: true,
            osdi_workers: workers,
            reduced_newton: enabled,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut samples = Vec::new();
    for i in 1..=12 {
        sim.advance(i as f64 * 1e-10)?;
        samples.extend_from_slice(&sim.x);
    }
    Ok((samples, sim.trajectory_hash, sim.circuit.newton_timing()))
}

#[test]
fn reduced_newton_nonlinear_rc_endpoints_and_worker_bits() -> Result<()> {
    for mos in [false, true] {
        let c = reduced_chain(mos)?;
        let (full, _, timing) =
            reduced_trace(&c, false, 1).unwrap_or_else(|e| panic!("full mos={mos}: {e}"));
        assert_eq!(timing.condensed_rows, 0);
        let (one, hash, timing) =
            reduced_trace(&c, true, 1).unwrap_or_else(|e| panic!("reduced mos={mos}: {e}"));
        assert_eq!(timing.condensed_rows, 8);
        assert_eq!(timing.condense_fallbacks, 0);
        assert!(*one.last().unwrap() > 0.3);
        for (i, (a, b)) in full.iter().zip(&one).enumerate() {
            assert!((a - b).abs() < 1e-9, "mos={mos} sample {i}: {a} vs {b}");
        }
        for workers in [4, 20] {
            let (other, digest, _) = reduced_trace(&c, true, workers)?;
            assert_eq!(hash, digest);
            assert!(one
                .iter()
                .zip(other)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
        }
    }
    Ok(())
}

#[test]
fn reduced_newton_parallel_rc_columns_and_mos_stamps() -> Result<()> {
    use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.), (1e-10, 1.)]));
    // Cross the parallel device and passive column dispatch thresholds.
    for i in 0..385 {
        let mid = b.node(&format!("mid{i}"));
        let drain = b.node(&format!("d{i}"));
        b.resistor(gate, mid, 100. + i as f64);
        b.resistor(mid, drain, 500.);
        b.capacitor(mid, GROUND, 1e-13);
        b.mos1(Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND));
    }
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.worker_clone()?,
            Config {
                reduced_newton: true,
                osdi_workers: workers,
                adaptive: false,
                initial_step: 5e-11,
                max_step: 5e-11,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(1e-10)?;
        let timing = sim.circuit.newton_timing();
        assert_eq!(timing.condensed_rows, 385);
        assert_eq!(timing.condense_fallbacks, 0);
        Ok((sim.trajectory_hash, sim.x))
    };
    let (hash, one) = run(1)?;
    let (other, four) = run(4)?;
    assert_eq!(hash, other);
    assert!(one
        .iter()
        .zip(four.iter())
        .all(|(a, b)| a.to_bits() == b.to_bits()));
    Ok(())
}

#[test]
fn reduced_newton_driven_mos_midpoints_and_endpoints() -> Result<()> {
    use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let [input, mid, out] = ["input", "mid", "out"].map(|name| b.node(name));
    b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
    b.resistor(input, mid, 500.);
    b.resistor(mid, out, 500.);
    b.capacitor(mid, GROUND, 1e-13);
    b.mos1(Mos1::new(MosType::Nmos, out, input, GROUND, GROUND));
    let c = b.build()?;
    let make = |reduced_newton| {
        Simulator::new(
            c.worker_clone()?,
            Config {
                reduced_newton,
                adaptive: false,
                method: Method::TrBdf2,
                initial_step: 1e-11,
                max_step: 1e-11,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let mut full = make(false)?;
    let mut reduced = make(true)?;
    while full.time < 1e-9 {
        let a = full.step(1e-9)?.0;
        let b = reduced.step(1e-9)?.0;
        assert_eq!(a.end, b.end);
        assert_eq!(a.middle, b.middle);
        for (u, v) in a
            .stage
            .iter()
            .chain(a.last.iter())
            .zip(b.stage.iter().chain(b.last.iter()))
        {
            assert!((u - v).abs() < 1e-9, "t={} {u} vs {v}", a.end);
        }
    }
    let timing = reduced.circuit.newton_timing();
    assert_eq!(timing.condensed_rows, 1);
    assert_eq!(timing.condense_fallbacks, 0);
    Ok(())
}

#[test]
fn reduced_newton_rejects_behavioral_resistor_and_nonlinear_storage() -> Result<()> {
    use crate::{
        CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, NonlinearCapacitor, Source,
        GROUND,
    };
    struct BehavioralR([Node; 2]);
    impl DeviceEval for BehavioralR {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let v = p.x[0] - p.x[1];
            let i = v * (1. + v * v) * 1e-3;
            let g = (1. + 3. * v * v) * 1e-3;
            s.f.copy_from_slice(&[i, -i]);
            s.jf.copy_from_slice(&[g, -g, -g, g]);
            EvalFlags::default()
        }
    }
    for storage in [false, true] {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        let mid = b.node("mid");
        let z = b.node("z");
        b.current(GROUND, a, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
        b.resistor(a, mid, 100.);
        b.resistor(mid, z, 100.);
        b.resistor(z, GROUND, 100.);
        b.capacitor(z, GROUND, 1e-12);
        if storage {
            b.nonlinear_capacitor(NonlinearCapacitor::new(mid, GROUND, 1e-13, 1e-13));
        } else {
            b.device(Box::new(BehavioralR([mid, GROUND])));
        }
        let c = b.build()?;
        let (full, hash, _) = reduced_trace(&c, false, 1)?;
        let (fallback, other, timing) = reduced_trace(&c, true, 1)?;
        assert_eq!(timing.condensed_rows, 0);
        assert_eq!(hash, other);
        assert!(full
            .iter()
            .zip(fallback)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
    Ok(())
}

#[test]
fn reduced_newton_mixed_osdi_mesh_transient_and_worker_bits() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    // The test fixture collapses the internal drain when rd is zero.
    unsafe { b.load_osdi_library(crate::mock_fixture::mock_mos())? };
    b.set_osdi_bypass(false);
    let [gate, supply, drain] = ["gate", "supply", "drain"].map(|name| b.node(name));
    b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.5), (1., 0.95)]));
    b.voltage(supply, GROUND, Source::Dc(1.));
    for i in 0..3 {
        let u = b.node(&format!("u{i}"));
        let v = b.node(&format!("v{i}"));
        b.resistor(supply, u, 15.);
        b.resistor(u, v, 25.);
        b.resistor(v, drain, 35.);
        b.capacitor(u, v, 0.001);
        b.capacitor(v, GROUND, 0.002);
    }
    for rd in [0., 12., 0., 20., 0., 8., 0., 24.] {
        b.add_osdi_instance(
            "mos4",
            &[],
            &[],
            &[("rd".into(), rd)],
            &[drain, gate, GROUND, GROUND],
            27.,
        )?;
    }
    check_private_mesh(&b.build()?, 10)
}

#[test]
fn reduced_newton_class_b_latent_iterations_zero_ulp_workers() -> Result<()> {
    use crate::{CircuitBuilder, Source, TralConfig, GROUND};
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    b.set_osdi_bypass(false);
    let [a, mid] = ["a", "mid"].map(|name| b.node(name));
    b.current(GROUND, a, Source::Dc(1e-7));
    b.resistor(a, mid, 1024.);
    b.capacitor(mid, GROUND, 1e-9);
    for _ in 0..4 {
        b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 25.)?;
    }
    let circuit = b.build()?;
    let run = |workers| -> Result<_> {
        let mut c = circuit.worker_clone()?;
        c.reduced_newton = true;
        c.set_osdi_workers(workers);
        c.configure_tral(Some(TralConfig {
            certify: true,
            ..Default::default()
        }));
        let zero = c.initial();
        c.begin_tral(None, 0., false);
        c.charges_at(0., &zero)?;
        let image = c.finish_tral().unwrap();
        c.begin_tral(Some(&image), 1., false);
        let mut trace = Vec::new();
        for _ in 0..2 {
            let before = c.tral_stats();
            let calls = c.newton_timing().osdi_newton_evals;
            let (x, _) = c.stage(1., &zero, 1e6, &zero, &Backend::Sparse)?;
            let iterations = c.newton_timing().osdi_newton_evals - calls;
            assert!(iterations > 1);
            let stats = c.tral_stats();
            // Only the unlimited endpoint is native. Each limited
            // iteration must account for four private affine stamps.
            assert_eq!(stats.latent_hits - before.latent_hits, 4 * iterations);
            assert_eq!(stats.certify_evals - before.certify_evals, 4);
            trace.extend(x.iter().map(|v| v.to_bits()));
        }
        let timing = c.newton_timing();
        assert_eq!(timing.condensed_rows, 9);
        assert_eq!(timing.condense_fallbacks, 0);
        let calls = c.tral_arena_stats();
        c.reset_replay_caches();
        assert_eq!(calls, c.tral_arena_stats());
        assert_eq!(
            timing.osdi_newton_evals,
            c.newton_timing().osdi_newton_evals
        );
        Ok((trace, calls))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn reduced_newton_class_b_private_pair_rc_mesh_transient() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    b.set_osdi_bypass(false);
    let [input, a, b_mid, out] = ["in", "a", "b", "out"].map(|name| b.node(name));
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![(0., 0.), (0.5, 1.), (1., 0.2)]),
    );
    for (p, q, r) in [
        (input, a, 20.),
        (input, b_mid, 30.),
        (a, b_mid, 50.),
        (a, out, 25.),
        (b_mid, out, 40.),
    ] {
        b.resistor(p, q, r);
    }
    b.capacitor(a, GROUND, 0.002);
    b.capacitor(b_mid, GROUND, 0.001);
    // Each contact pair adds two private voltages to every stage.
    for _ in 0..4 {
        b.add_osdi_instance("series", &[], &[], &[], &[out, GROUND], 25.)?;
    }
    check_private_mesh(&b.build()?, 2 + 4 * 2)
}

fn check_private_mesh(c: &Circuit, condensed: usize) -> Result<()> {
    let run =
        |enabled: Option<bool>, osdi_workers| -> Result<_> {
            let mut config = Config {
                initial_step: 1. / 64.,
                max_step: 1. / 64.,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            };
            if let Some(enabled) = enabled {
                config.reduced_newton = enabled;
                config.tral = None;
            }
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            while sim.time < 1. {
                let (step, _) = sim.step(1.)?;
                trace.extend_from_slice(&step.stage);
                trace.extend_from_slice(&step.last);
            }
            let timing = sim.circuit.newton_timing();
            assert_eq!(timing.condense_fallbacks, 0);
            assert_eq!(
                timing.condensed_rows,
                if enabled == Some(true) { condensed } else { 0 }
            );
            assert_eq!(timing.condense_reduce_time, std::time::Duration::ZERO);
            // With TRAL off, Class B must make just the same callbacks
            // as Class A. Private recovery must not replay a device.
            let work = sim.tral_arena_stats();
            assert!(work.iter().all(|arena| arena.latent_hits == 0));
            if enabled == Some(true) {
                assert!(work.iter().all(|arena| arena.active_evals
                    == timing.osdi_newton_evals + timing.osdi_residual_evals));
            }
            Ok((trace, sim.trajectory_hash))
        };
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    let (baseline, digest) = run(None, 1)?;
    let (full, full_digest) = run(Some(false), 1)?;
    assert_eq!(digest, full_digest);
    assert_eq!(bits(&baseline), bits(&full));
    let (full_four, full_four_digest) = run(Some(false), 4)?;
    assert_eq!(full_digest, full_four_digest);
    assert_eq!(bits(&full), bits(&full_four));
    let (one, one_digest) = run(Some(true), 1)?;
    let (four, four_digest) = run(Some(true), 4)?;
    assert_eq!(one_digest, four_digest);
    assert_eq!(bits(&one), bits(&four));
    assert_eq!(full.len(), one.len());
    for (i, (&a, &b)) in full.iter().zip(&one).enumerate() {
        assert!((a - b).abs() < 1e-9, "sample {i}: {a} vs {b}");
    }
    Ok(())
}

fn tral_clock_and_quiet_load(clock_drive: crate::Source, stop: f64) -> Result<Circuit> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(false);
    let clock = b.node("clock");
    let quiet = b.node("quiet");
    b.voltage(clock, GROUND, clock_drive);
    b.voltage(quiet, GROUND, Source::Pwl(vec![(0., 0.), (stop, 0.0001)]));
    b.add_osdi_instance("quadratic", &[], &[], &[], &[quiet, GROUND], 27.)?;
    b.build()
}

fn fixed_tral_config(h: f64) -> Config {
    Config {
        method: Method::Gear2,
        adaptive: false,
        initial_step: h,
        max_step: h,
        tral: Some(crate::TralConfig::default()),
        ..Default::default()
    }
}

#[test]
fn tral_default_global_motion_matches_exact_stamps_through_stop() -> Result<()> {
    let h = 2_f64.powi(-30);
    let stop = 4. * h;
    let clock = crate::Source::Pwl(vec![(0., 0.), (stop, 1.)]);
    let c = tral_clock_and_quiet_load(clock, stop)?;
    let mut config = fixed_tral_config(h);
    let mut sim = Simulator::new(c.worker_clone()?, config.clone(), vec![], true)?;
    config.tral = None;
    let mut exact = Simulator::new(c, config, vec![], true)?;
    for step in 1..=4 {
        exact.step(stop)?;
        sim.step(stop)?;
        assert_eq!(sim.trajectory_hash, exact.trajectory_hash);
        assert_eq!(sim.accepted.tral.is_some(), step == 1);
        assert!(sim.scratch.tral_components.is_none());
    }
    Ok(())
}

#[test]
fn tral_default_repairs_dormant_charge_once_before_exact_stamps() -> Result<()> {
    let h = 2_f64.powi(-30);
    let stop = 8. * h;
    let clock = crate::Source::Pwl(vec![(0., 0.), (h, 0.), (stop, 1.)]);
    let c = tral_clock_and_quiet_load(clock, stop)?;
    let quiet = c.node("quiet").unwrap();
    let mut sim = Simulator::new(c, fixed_tral_config(h), vec![], true)?;
    sim.step(stop)?;
    sim.step(stop)?;
    assert!(sim.accepted.tral.is_some() && sim.active_tral_rows().is_empty());
    sim.step(stop)?;
    assert_eq!(sim.active_tral_rows(), [quiet]);
    sim.step(stop)?;
    assert!(sim.accepted.tral.is_none());
    Ok(())
}

#[test]
fn reduced_newton_tral_ignores_passive_islands_during_fast_motion() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let h = 2_f64.powi(-30);
    let stop = 8. * h;
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(false);
    let clock = b.node("clock");
    b.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (stop, 1.)]));
    b.add_osdi_instance("quadratic", &[], &[], &[], &[clock, GROUND], 27.)?;
    let passive = b.node("passive");
    b.resistor(passive, GROUND, 1e3);
    b.capacitor(passive, GROUND, 1e-12);
    let config = Config {
        reduced_newton: true,
        ..fixed_tral_config(h)
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    sim.step(stop)?;
    assert!(sim.accepted.tral.is_some());
    let before = sim.tral_stats();
    for _ in 0..3 {
        sim.step(stop)?;
        assert!(sim.accepted.tral.is_none());
    }
    assert_eq!(sim.tral_stats().wake_events, before.wake_events);
    Ok(())
}

#[test]
fn tral_keeps_quiet_charge_latent_across_a_shared_dc_supply() -> Result<()> {
    use crate::{CircuitBuilder, Source, TralConfig, GROUND};
    let h = 2_f64.powi(-30);
    let stop = 8. * h;
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(false);
    let rail = b.node("rail");
    b.voltage(rail, GROUND, Source::Dc(0.25));
    let clock = b.node("clock");
    let quiet = b.node("quiet");
    for (pin, dv) in [(clock, 2_f64.powi(-9)), (quiet, 2_f64.powi(-15))] {
        b.voltage(pin, GROUND, Source::Pwl(vec![(0., 0.), (stop, 8. * dv)]));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, rail], 27.)?;
    }
    let config = Config {
        method: Method::Gear2,
        adaptive: false,
        initial_step: h,
        max_step: h,
        reduced_newton: true,
        tral: Some(TralConfig::default()),
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    assert!(sim.circuit.tral_motion_eligible());
    sim.step(stop)?;
    assert!(sim.voltage(clock) > 1e-3);
    let before = sim.tral_arena_stats();
    for _ in 0..2 {
        sim.step(stop)?;
        let active = sim.active_tral_rows();
        assert!(active.contains(&clock) && !active.contains(&quiet));
    }
    let after = sim.tral_arena_stats();
    assert!(after[0].active_evals > before[0].active_evals);
    assert_eq!(after[1].active_evals, before[1].active_evals);
    assert!(after[1].latent_hits > before[1].latent_hits);
    Ok(())
}

#[test]
fn tral_keeps_a_dc_clamped_load_latent_during_clock_edges() -> Result<()> {
    use crate::{CircuitBuilder, Source, TralConfig, GROUND};
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(false);
    let h = 2_f64.powi(-30);
    let clock = b.node("clock");
    let idle = b.node("idle");
    b.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (8. * h, 1.)]));
    b.voltage(idle, GROUND, Source::Dc(0.25));
    for pin in [clock, idle] {
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    }
    let config = Config {
        method: Method::Gear2,
        adaptive: false,
        initial_step: h,
        max_step: h,
        reduced_newton: true,
        tral: Some(TralConfig::default()),
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    for _ in 0..3 {
        sim.step(8. * h)?;
    }
    assert_eq!(sim.active_tral_rows(), [clock]);
    assert!(sim.tral_arena_stats()[1].latent_hits > 0);
    Ok(())
}

#[test]
fn tral_clock_preserves_limiter_wake_and_failed_step_replay() -> Result<()> {
    use crate::{CircuitBuilder, Source, TralConfig, GROUND};
    let h = 2_f64.powi(-30);
    let unit = 2_f64.powi(-18);
    let stop = 8. * h;
    let mut b = CircuitBuilder::with_mock_model("limiter")?;
    b.set_osdi_bypass(false);
    let clock = b.node("clock");
    let pin = b.node("pin");
    b.voltage(clock, GROUND, Source::Pwl(vec![(0., 0.), (stop, 1.)]));
    b.voltage(
        pin,
        GROUND,
        Source::Pwl(vec![(0., 1008. * unit), (stop, 1040. * unit)]),
    );
    b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
    let config = Config {
        method: Method::Gear2,
        adaptive: false,
        initial_step: h,
        max_step: h,
        reduced_newton: true,
        tral: Some(TralConfig {
            rho_v: 10. * unit,
            ..Default::default()
        }),
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    for _ in 0..3 {
        sim.step(stop)?;
    }
    let mark = sim.snapshot()?;
    let state = |s: &Simulator| s.accepted_osdi_states(0).unwrap()[0].to_bits();
    assert_eq!(state(&sim), (1012. * unit).to_bits());
    let wakes = sim.tral_stats().wake_events;
    // The limiter wakes outside the anchor radius and rejects 1024 units.
    let err = sim.step(stop).unwrap_err();
    assert!(err.to_string().contains("OSDI fatal"), "{err}");
    assert!(sim.tral_stats().wake_events > wakes);
    assert_eq!(sim.time, 3. * h);
    assert_eq!(state(&sim), (1012. * unit).to_bits());
    assert!(Arc::ptr_eq(
        &sim.accepted.tral.as_ref().unwrap().anchors,
        &mark.tral.as_ref().unwrap().anchors,
    ));
    sim.step(3.5 * h)?;
    let hash = sim.trajectory_hash;
    assert_eq!(state(&sim), (1022. * unit).to_bits());
    sim.restore(&mark)?;
    sim.step(3.5 * h)?;
    assert_eq!(sim.trajectory_hash, hash);
    assert_eq!(state(&sim), (1022. * unit).to_bits());
    Ok(())
}

#[test]
fn reduced_tral_off_preserves_native_endpoint_and_local_lte_charge() -> Result<()> {
    use crate::{CircuitBuilder, TralConfig, GROUND};
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(false);
    let [p, idle, mid] = ["p", "idle", "mid"].map(|name| b.node(name));
    for pin in [p, idle] {
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    }
    b.resistor(mid, GROUND, 1024.);
    let circuit = b.build()?;
    let run = |certify| -> Result<_> {
        let mut c = circuit.worker_clone()?;
        c.reduced_newton = true;
        c.configure_tral(Some(TralConfig {
            certify,
            ..Default::default()
        }));
        let zero = c.initial();
        c.begin_tral(None, 0., false);
        c.charges_at(0., &zero)?;
        let old = c.finish_tral().unwrap();
        c.begin_tral(Some(&old), 1., false);
        // Small enough to pass KCL, but the native Q at p is nonzero.
        let history = [2f64.powi(-56), 0., 0.];
        let before = c.tral_stats();
        let (x, report) = c
            .factored_stage(
                1.,
                &zero,
                2f64.powi(20),
                &history,
                &Backend::Sparse,
                &mut None,
            )
            .map_err(|e| e.cause)?;
        let endpoint = c.sample_endpoint(1., &x, report, true)?;
        let next = c.finish_tral().unwrap();
        let stats = c.tral_stats();
        assert_eq!(stats.certify_evals, if certify { 2 } else { 0 });
        assert_eq!(
            stats.active_evals,
            c.tral_arena_stats()
                .iter()
                .map(|a| a.active_evals)
                .sum::<u64>()
        );
        assert_eq!(
            stats.active_evals - before.active_evals,
            if certify { 2 } else { 1 }
        );
        assert_eq!(stats.wake_events, 0);
        assert!(Arc::ptr_eq(&old.anchors, &next.anchors));
        assert_eq!(c.newton_timing().condense_fallbacks, 0);
        let local = endpoint.native_truncation.unwrap();
        assert_ne!(local[x.len()], 0.);
        assert_eq!(endpoint.charge[p.0].to_bits(), local[x.len()].to_bits());
        Ok(x.iter()
            .chain(&endpoint.flow)
            .chain(&endpoint.charge)
            .chain(local.iter())
            .map(|v| v.to_bits())
            .collect::<Vec<_>>())
    };
    assert_eq!(run(false)?, run(true)?);
    Ok(())
}

#[test]
fn tral_wakes_only_rows_outside_stage_tolerances() -> Result<()> {
    use crate::{CircuitBuilder, TralConfig, GROUND};
    // The small drive fails only the voltage correction. The large
    // drive fails KCL, including on an affine reduced endpoint sample.
    for (reduced, drive, backend) in [
        (false, 5e-7, Backend::Sparse),
        (false, 5e-7, Backend::Auto),
        (false, 1e-3, Backend::Sparse),
        (true, 1e-3, Backend::Sparse),
    ] {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        for name in ["first", "quiet", "last"] {
            let p = b.node(name);
            b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        }
        // Without the passive row the partition is ineligible, so the
        // full Newton checks run under the same reduced-Newton policy.
        if reduced {
            let mid = b.node("mid");
            b.resistor(mid, GROUND, 1024.);
            b.capacitor(mid, GROUND, 1e-9);
        }
        let circuit = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = circuit.worker_clone()?;
            c.configure_tral(Some(TralConfig {
                certify: !reduced,
                rho_v: 0.1,
                ..Default::default()
            }));
            c.set_osdi_workers(workers);
            c.reduced_newton = true;
            let zero = c.initial();
            c.begin_tral(None, 0., false);
            c.charges_at(0., &zero)?;
            let old = c.finish_tral().unwrap();
            c.begin_tral(Some(&old), 1., false);
            // Even the quiet device has a nonzero affine error.
            let history = [drive, 1e-9, drive, 0.].map(|x| x * 2f64.powi(-26));
            let (x, _) = c.stage(1., &zero, 2f64.powi(20), &history[..zero.len()], &backend)?;
            let next = c.finish_tral().unwrap();
            let stats = c.tral_stats();
            assert_eq!((stats.defect_wakes, stats.wake_events), (1, 2));
            for i in 0..3 {
                assert_eq!(
                    Arc::ptr_eq(
                        old.anchors[i].as_ref().unwrap(),
                        next.anchors[i].as_ref().unwrap()
                    ),
                    i == 1
                );
            }
            assert_eq!(c.newton_timing().condense_fallbacks, 0);
            Ok((x.into_iter().map(f64::to_bits).collect::<Vec<_>>(), stats))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn reduced_newton_gear_retry_wakes_all_failed_local_slots_only() -> Result<()> {
    use crate::{CircuitBuilder, TralConfig, GROUND};
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(false);
    let mut nodes = Vec::new();
    for i in 0..7 {
        let p = b.node(&format!("p{i}"));
        nodes.push(p);
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
    }
    let mid = b.node("mid");
    b.resistor(mid, nodes[0], 1024.);
    b.capacitor(mid, GROUND, 1e-9);
    let c = b.build()?;
    let h = 2f64.powi(-20);
    let run = |osdi_workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.worker_clone()?,
            Config {
                method: Method::Gear2,
                reduced_newton: true,
                initial_step: h,
                max_step: h,
                osdi_workers,
                tral: Some(TralConfig {
                    certify: true,
                    ..Default::default()
                }),
                ..Default::default()
            },
            vec![],
            true,
        )?;
        for _ in 0..3 {
            sim.step(16. * h)?;
        }
        assert_eq!(sim.circuit.newton_timing().condensed_rows, 1);
        assert!(sim.active_tral_rows().is_empty());
        // Inject curvature in six local charge slots, beyond the five
        // reported in diagnostics. Leave the assembled charges untouched.
        let start = sim.x.len();
        Arc::make_mut(&mut sim.controller.charge_history[0].q)[start..start + 6].fill(1e-15);
        sim.step(16. * h)?;
        assert!(sim.stats.lte_rejected > 0);
        assert_eq!(sim.active_tral_rows(), nodes[..6]);
        Ok((sim.trajectory_hash, sim.tral_stats()))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn reduced_newton_class_a_osdi_and_profile() -> Result<()> {
    use crate::{CircuitBuilder, Source, TralConfig, GROUND};
    let mut b = CircuitBuilder::with_mock_resistor()?;
    b.set_osdi_bypass(false);
    let a = b.node("a");
    let mid = b.node("mid");
    let z = b.node("z");
    b.voltage(a, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
    b.resistor(a, mid, 100.);
    b.resistor(mid, z, 100.);
    b.capacitor(mid, GROUND, 1e-12);
    b.add_osdi_instance("resistor", &[], &[], &[], &[z, GROUND], 25.)?;
    let c = b.build()?;
    let (full, _, _) = reduced_trace(&c, false, 1)?;
    let (reduced, _, timing) = reduced_trace(&c, true, 4)?;
    assert_eq!(timing.condensed_rows, 1);
    assert_eq!(timing.condense_fallbacks, 0);
    assert!(full.iter().zip(reduced).all(|(a, b)| (a - b).abs() < 1e-9));
    let mut sim = Simulator::new(
        c,
        Config {
            reduced_newton: true,
            tral: Some(TralConfig::default()),
            initial_step: 1e-12,
            max_step: 1e-11,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.step(1e-9)?;
    assert_eq!(sim.take_reduced_timings().tral_active_blocks, 0);
    let mut timings = crate::profiling::StageTimings::default();
    timings.measure(|| sim.advance(3e-10))?;
    let profile = sim.take_reduced_timings();
    assert!(profile.tral_active_blocks > 0);
    assert!(profile.tral_latent_blocks > 0);
    assert!(profile.reduce_schur_s > 0. && profile.reduce_expand_s > 0.);
    assert_eq!(sim.take_reduced_timings().reduce_expand_s, 0.);
    Ok(())
}

#[test]
fn tr_bdf2_ladder_reuses_stage_one_entry_until_checkpoint() -> Result<()> {
    let c = crate::CircuitBuilder::mock_rc_ramp(129, false)?;
    let h = 2_f64.powi(-38);
    let make = |osdi_workers| {
        Simulator::new(
            c.worker_clone()?,
            Config {
                method: Method::TrBdf2,
                step_ladder: true,
                chord_depth: 3,
                osdi_workers,
                backend: Backend::Sparse,
                initial_step: h,
                max_step: h,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let step = |sim: &mut Simulator, entries| -> Result<_> {
        let before = sim.circuit.entry_chords();
        let s = sim.step(10. * h)?.0;
        assert_eq!(s.end - s.start, h);
        assert_eq!(sim.stats.rejected, 0);
        // At most one entry per stage. Two proves Stage 1 also used a chord.
        assert_eq!(
            sim.circuit.entry_chords() - before,
            entries,
            "step {}",
            sim.stats.accepted
        );
        Ok(s.stage
            .iter()
            .chain(s.last.iter())
            .map(|v| v.to_bits())
            .collect::<Vec<_>>())
    };
    let mut live = make(1)?;
    // Startup capacitance samples overwrite the saved CSC until the
    // charge history fills. Establish cross-step reuse before saving.
    for entries in [1, 1, 1, 2, 2] {
        step(&mut live, entries)?;
    }
    let checkpoint = live.checkpoint(&[])?;
    let mut cold = make(20)?;
    cold.resume(&checkpoint)?;
    // The restored tangent must serve the first stage even on a new worker.
    for _ in 0..3 {
        assert_eq!(step(&mut live, 2)?, step(&mut cold, 2)?);
    }
    let snapshot = live.snapshot()?;
    let expected = step(&mut live, 2)?;
    live.restore(&snapshot)?;
    assert_eq!(step(&mut live, 2)?, expected);
    Ok(())
}

#[test]
fn charge_samples_share_the_dense_step_bias_across_ring_wraps() -> Result<()> {
    let config = Config {
        method: Method::Gear2,
        ..Default::default()
    };
    let c = crate::parse_netlist("R1 a 0 1k\nC1 a 0 1p")?;
    let mut sim = Simulator::new(c, config, vec![], true)?;
    let mut pointers = Vec::new();
    for _ in 0..12 {
        let (step, _) = sim.step(1.)?;
        let previous = sim.controller.previous.as_ref().unwrap();
        let history = sim.controller.charge_history.last().unwrap();
        assert!(Arc::ptr_eq(&step.first, &previous.x));
        assert!(Arc::ptr_eq(&step.first, &history.x));
        assert!(Arc::ptr_eq(&previous.q, &history.q));
        assert!(Arc::ptr_eq(&step.last, &sim.x));
        pointers.push(step.last.as_ptr());
    }
    assert_eq!(pointers[..8], pointers[4..]);
    Ok(())
}

#[test]
fn advance_reuses_chords_without_detaching_empty_observations() -> Result<()> {
    let h = 2_f64.powi(-34);
    let c = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
    for method in [Method::Gear2, Method::SpiceTrap, Method::BackwardEuler] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                adaptive: false,
                initial_step: h,
                max_step: h,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mark = sim.snapshot()?;
            sim.scratch.chord = vec![f64::NAN; 37];
            let ptr = sim.scratch.chord.as_ptr();
            sim.advance(8. * h)?;
            assert_eq!(sim.scratch.chord.as_ptr(), ptr);
            assert!(sim.scratch.chord.capacity() >= 37);
            assert!(Arc::ptr_eq(&sim.reports.0, &mark.reports.0));
            assert!(Arc::ptr_eq(&sim.norton.0, &mark.norton.0));
            assert!(Arc::ptr_eq(&sim.current_probes.0, &mark.probes.0));
            let bits = |xs: &[f64]| xs.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
            let stage = bits(&sim.scratch.chord);
            let hash = sim.trajectory_hash;
            sim.restore(&mark)?;
            sim.scratch.chord.fill(f64::NAN);
            let mut replay = Vec::new();
            while sim.time < 8. * h {
                replay = sim.step(8. * h)?.0.stage;
            }
            assert_eq!(bits(&replay), stage);
            assert_eq!(sim.trajectory_hash, hash);
            Ok((stage, hash))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn controller_reset_keeps_signed_zero_in_saved_increments() -> Result<()> {
    let c = crate::parse_netlist("R1 a 0 1k")?;
    let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
    Arc::make_mut(&mut sim.controller.delta)[0] = -0.;
    Arc::make_mut(&mut sim.controller.alternating)[0] = 1;
    let mark = sim.snapshot()?;
    sim.controller.cut_history(true);
    assert_eq!(sim.controller.delta[0].to_bits(), 0.0f64.to_bits());
    assert_eq!(sim.controller.alternating[0], 0);
    sim.restore(&mark)?;
    assert_eq!(sim.controller.delta[0].to_bits(), (-0.0f64).to_bits());
    assert_eq!(sim.controller.alternating[0], 1);
    Ok(())
}

#[test]
fn pwl_voltage_step_preserves_nonzero_free_plate_charge() -> Result<()> {
    use crate::GROUND;

    let mut builder = crate::CircuitBuilder::new();
    let input = builder.node("in");
    let a = builder.node("a");
    let edge = 1e-9;
    let drive = crate::Source::Pwl(vec![(0., 0.25), (edge, 0.25), (edge, 1.25)]);
    builder.voltage(input, GROUND, drive);
    builder.capacitor(input, a, 1e-12);
    builder.capacitor(a, GROUND, 1e-12);
    builder.resistor(a, GROUND, 1e3);
    let mut sim = Simulator::new(builder.build()?, Config::default(), vec![], true)?;
    let initial = sim.accepted_charge()[a.0];
    assert!((initial + 0.25e-12).abs() < 1e-24);
    sim.advance(edge)?;
    assert_eq!(sim.voltage(input), 1.25);
    assert!((sim.voltage(a) - 0.5).abs() < 1e-12);
    assert!((sim.accepted_charge()[a.0] - initial).abs() < 1e-24);
    Ok(())
}

#[test]
fn trajectory_observer_preserves_jump_and_step_bits() -> Result<()> {
    use crate::profiling::StageTimings;

    let c = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
    let run = |observe_trajectory_hash, osdi_workers| -> Result<_> {
        let config = Config {
            observe_trajectory_hash,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        let mut timings = StageTimings::default();
        let mut trace = Vec::new();
        let mut expected = FNV_OFFSET;
        timings.measure(|| -> Result<()> {
            for i in 0..8 {
                if i == 0 {
                    sim.jump()?;
                } else {
                    sim.step(1e-9)?;
                }
                trace.push(sim.time.to_bits());
                trace.extend(sim.x.iter().map(|v| v.to_bits()));
                expected = hash_state(expected, sim.time, &sim.x);
                assert_eq!(
                    sim.trajectory_digest(),
                    observe_trajectory_hash.then_some(expected)
                );
            }
            Ok(())
        })?;
        assert!(!timings.other_elapsed(Other::EndpointSample).is_zero());
        assert_eq!(
            timings.other_elapsed(Other::TrajectoryHash).is_zero(),
            !observe_trajectory_hash
        );
        Ok(trace)
    };
    let reference = run(true, 1)?;
    assert_eq!(reference, run(true, 20)?);
    assert_eq!(reference, run(false, 1)?);
    assert_eq!(reference, run(false, 20)?);
    assert_ne!(
        hash_state(FNV_OFFSET, 0., &[-0.]),
        hash_state(FNV_OFFSET, 0., &[0.])
    );
    Ok(())
}

#[test]
fn trajectory_digest_validity_survives_checkpoint_restart() -> Result<()> {
    let circuit = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
    for osdi_workers in [1, 20] {
        let start = || {
            let config = Config {
                osdi_workers,
                ..Default::default()
            };
            Simulator::new(circuit.worker_clone()?, config, vec![], true)
        };
        let mut sim = start()?;
        assert_eq!(sim.trajectory_digest(), Some(FNV_OFFSET));
        sim.step(1e-9)?;
        let prefix = sim.snapshot()?;
        let first = hash_state(FNV_OFFSET, sim.time, &sim.x);
        for observe in [false, true] {
            sim.restore(&prefix)?;
            assert_eq!(sim.trajectory_digest(), Some(first));
            sim.config.observe_trajectory_hash = observe;
            sim.jump()?;
            let expected = observe.then(|| hash_state(first, sim.time, &sim.x));
            let checkpoint = sim.checkpoint(&[])?;
            let mut bytes = Vec::new();
            sim.save_analog(&mut bytes)?;
            assert_eq!(checkpoint.trajectory_digest(), expected);

            let mut portable = start()?;
            portable.resume(&checkpoint)?;
            let mut disk = start()?;
            disk.restart_analog(&bytes[..])?;
            sim.config.observe_trajectory_hash = true;
            for resumed in [&mut sim, &mut portable, &mut disk] {
                assert_eq!(resumed.trajectory_digest(), expected);
                resumed.step(1e-9)?;
                assert_eq!(
                    resumed.trajectory_digest(),
                    expected.map(|hash| hash_state(hash, resumed.time, &resumed.x))
                );
            }
            assert_eq!(disk.trajectory_hash, sim.trajectory_hash);
            assert_eq!(portable.trajectory_hash, sim.trajectory_hash);
        }
    }
    Ok(())
}

#[test]
fn voltage_history_only_skips_strictly_smaller_charge_scores() -> Result<()> {
    let c = crate::parse_netlist("R1 a 0 1k\nC1 a 0 1p\nC2 a 0 2p")?;
    let row = c.node("a").unwrap().0;
    let sim = Simulator::new(c, Config::default(), vec![], true)?;
    // Include a nearly common-mode pair and a linear ramp across chunks.
    let samples = [3., 2., 1., -0.].map(|v| {
        let mut x = vec![v; 2 * CHUNK_ROWS + 1];
        x[0] = 1e6 + v * 1e-7;
        x[1] = 1e6 + v * 1e-7 + v * v * 1e-10;
        x
    });
    let biases = samples.each_ref().map(Vec::as_slice);
    let mut scratch = LteScratch::default();
    for restart in [false, true] {
        for intervals in [[1.; 3], [1.1e-11, 3.7e-12, 2.2e-11]] {
            let score = sim.history_scorer(Method::Gear2, restart, intervals);
            let branches = [(0, 1), (1, 0), (0, 2), (2, 1)];
            let stencil = |range: Range<usize>| {
                range.map(|i| {
                    let (p, n) = branches[i % branches.len()];
                    let cap = [1e-12, 3.7e-15, 1e-100][i % 3];
                    let q = biases.map(|x| cap * (x[p] - x[n]));
                    score(
                        row,
                        q,
                        &HistoryTolerance::new(&sim.circuit, row, Some(cap), &sim.config),
                    )
                })
            };
            let len = biases[0].len();
            let expected = max_lte(stencil(0..len));
            for workers in [1, 20] {
                let (peak, failure) = measure_lte(
                    &mut scratch,
                    len,
                    workers,
                    stencil,
                    std::iter::empty(),
                    expected,
                    false,
                )?;
                assert_eq!(peak.to_bits(), expected.to_bits());
                assert!(failure.is_none());
            }
        }
    }
    Ok(())
}

#[test]
fn simultaneous_crossings_use_part_slot_then_registration_order() -> Result<()> {
    use crate::api::{AmsDriverHandle, AmsSignalId};
    use crate::{CircuitBuilder, Logic, Source, Threshold, GROUND};

    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    b.voltage(pad, GROUND, Source::Pwl(vec![(0., 0.), (2., 2.)]));
    let circuit = b.build()?;
    let guard = |high, part, slot, ordinal| {
        SsE2l::new(
            pad,
            Threshold::Absolute { low: high, high },
            part,
            slot,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal,
            },
        )
    };
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 1.,
            max_step: 1.,
            osdi_workers,
            ..Default::default()
        };
        let guards = vec![
            guard(0.5, 2, 0, 0),
            guard(0.5, 1, 3, 4),
            guard(0.25, 3, 0, 2),
            guard(0.5, 1, 3, 1),
            guard(0.5, 1, 2, 3),
        ];
        let mut sim = Simulator::new(circuit.clone(), config, guards, true)?;
        let (step, events) = sim.step(1.)?;
        assert_eq!(step.end.to_bits(), 1_f64.to_bits());
        let trace = events
            .iter()
            .map(|e| {
                assert_eq!(e.value, Logic::High);
                (e.time.to_bits(), e.part, e.slot, e.driver.ordinal)
            })
            .collect::<Vec<_>>();
        Ok((trace, sim.trajectory_hash))
    };
    let serial = run(1)?;
    let half = 0.5_f64.to_bits();
    assert_eq!(
        serial.0,
        [
            (0.25_f64.to_bits(), 3, 0, 2),
            (half, 1, 2, 3),
            (half, 1, 3, 4),
            (half, 1, 3, 1),
            (half, 2, 0, 0),
        ]
    );
    assert_eq!(serial, run(20)?);
    Ok(())
}

#[test]
fn step_lands_on_adjacent_binary64_stops_without_a_tail() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};

    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    b.voltage(pad, GROUND, Source::Dc(1.));
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 1.,
            max_step: 2.,
            osdi_workers,
            ..Default::default()
        };
        let mut trace = vec![];
        for stop in [1_f64.next_down(), 1., 1_f64.next_up()] {
            let mut sim = Simulator::new(circuit.clone(), config.clone(), vec![], true)?;
            for limit in [stop, stop.next_up()] {
                let start = sim.time;
                let (step, _) = sim.step(limit)?;
                assert_eq!(step.start.to_bits(), start.to_bits());
                assert_eq!(step.end.to_bits(), limit.to_bits());
                assert_eq!(sim.time.to_bits(), limit.to_bits());
                trace.push((
                    step.end.to_bits(),
                    sim.voltage(pad).to_bits(),
                    sim.trajectory_hash,
                ));
            }
        }
        Ok(trace)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn canonical_mos_stage_replays_after_the_linear_cache_is_cleared() -> Result<()> {
    // At 661 ns the drain offset and the linear residual differ by a
    // rounding bit if the small MOS stage scatters in device order.
    let deck = crate::parse_spice_str(
        "MOS1 ramp
V1 in 0 PWL(0 0 1u 1)
V2 vdd 0 1
R1 vdd out 1k
C1 out 0 100p
M1 out in 0 0 nf w=10u l=1u m=2
.model nf nmos(level=1 vto=0.4 kp=100u)
.tran 1u 1u 0 1n",
        None,
    )?;
    let circuit = deck.builtin_builder()?.build()?;
    let mut sim = Simulator::new(circuit, deck.transient_config()?, vec![], true)?;
    while sim.time < 659.5e-9 {
        sim.step(1e-6)?;
    }
    let mark = sim.snapshot()?;
    let (warm, _) = sim.step(1e-6)?;
    let digest = sim.trajectory_hash;
    sim.restore(&mark)?;
    let (cold, _) = sim.step(1e-6)?;
    assert_eq!(cold.end, warm.end);
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(&cold.stage), bits(&warm.stage));
    assert_eq!(bits(&cold.last), bits(&warm.last));
    assert_eq!(sim.trajectory_hash, digest);
    Ok(())
}

#[test]
fn small_pivot_recovery_replays_from_snapshot_and_checkpoint() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let nodes = [b.node("x"), b.node("y"), b.node("z")];
    // At h=1 the first two rows have the same leading entries,
    // so the second static pivot vanishes. At h=3/4 it recovers.
    let g = [[1., 1., 0.25], [1., 0., 0.75], [0.25, 0.75, 1.]];
    for (&p, row) in nodes.iter().zip(g) {
        for (&q, v) in nodes.iter().zip(row) {
            b.vccs(p, GROUND, q, GROUND, v);
        }
    }
    b.capacitor(nodes[1], GROUND, 1.);
    b.current(GROUND, nodes[0], Source::Pwl(vec![(0., 0.), (2., 0.7)]));
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 1.,
            max_step: 1.,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        sim.step(1.)?;
        assert_eq!(sim.time, 1.);
        let mark = sim.snapshot()?;
        let cp = sim.checkpoint(&[])?;
        let advance = |sim: &mut Simulator| -> Result<_> {
            sim.step(1.75)?;
            assert_eq!(sim.time, 1.75);
            Ok((
                sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
                sim.trajectory_hash,
            ))
        };
        let uninterrupted = advance(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(advance(&mut sim)?, uninterrupted);
        let mut worker = Simulator::new(circuit.worker_clone()?, sim.config.clone(), vec![], true)?;
        worker.resume(&cp)?;
        assert_eq!(advance(&mut worker)?, uninterrupted);
        Ok(uninterrupted)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn simultaneous_transition_retargets_keep_the_full_swing() -> Result<()> {
    use crate::{vams::Target, CircuitBuilder, GROUND};
    for delay in [0., 3.] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let id = b.transition_voltage(out, GROUND, -0., delay, 8., 4.)?;
        let action = |value| Assignment::Drive {
            id,
            target: Target::Constant(value),
            source: None,
        };
        let mut circuit = b.build()?;
        apply_assignments(&mut circuit, &[action(4.)], &[], 0., 0.01, false)?;
        apply_assignments(
            &mut circuit,
            &[action(8.), action(16.)],
            &[],
            2.,
            0.01,
            false,
        )?;
        let ramp = &circuit.transitions[id.0];
        let start = 2. + delay;
        assert_eq!(ramp.value(start), 1.);
        assert_eq!(ramp.slope(start).to_bits(), 2_f64.to_bits());
        assert_eq!(ramp.next_break(start), Some(start + 7.5));
        assert_eq!(ramp.value(start + 7.5), 16.);
    }
    Ok(())
}

#[test]
fn simultaneous_transition_reversal_uses_the_incoming_ramp() -> Result<()> {
    use crate::{vams::Target, CircuitBuilder, GROUND};
    for delay in [0., 3.] {
        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        let id = b.transition_voltage(out, GROUND, -0., delay, 8., 4.)?;
        let action = |value| Assignment::Drive {
            id,
            target: Target::Constant(value),
            source: None,
        };
        let mut circuit = b.build()?;
        apply_assignments(&mut circuit, &[action(4.)], &[], 0., 0.01, false)?;
        let mut direct = circuit.clone();
        apply_assignments(&mut direct, &[action(-0.)], &[], 2., 0.01, false)?;
        // Separate event rounds can also write the same contribution.
        apply_assignments(&mut circuit, &[action(8.)], &[], 2., 0.01, false)?;
        apply_assignments(&mut circuit, &[action(-0.)], &[], 2., 0.01, false)?;
        let ramp = &circuit.transitions[id.0];
        let start = 2. + delay;
        assert_eq!(ramp.value(start), 1.);
        assert_eq!(ramp.slope(start), -1.);
        assert_eq!(ramp.next_break(start), Some(start + 1.));
        assert_eq!(ramp.value(start + 1.).to_bits(), (-0.0_f64).to_bits());
        assert_eq!(ramp, &direct.transitions[id.0]);
    }
    Ok(())
}

#[test]
fn uic_bypasses_missing_dc_path_and_integrates_from_declared_charge() -> Result<()> {
    let c = crate::parse_netlist(
        ".nodeset V(free)=3 V(held)=4 V(zero)=5
I1 0 free 1m
C1 free 0 2p
I2 held 0 1m
C2 held 0 1p
R1 zero 0 1k
.ic V(held)=0.25 V(zero)=-0.0",
    )?;
    let [free, held, zero] = ["free", "held", "zero"].map(|name| c.node(name).unwrap());
    assert_eq!(c.initial()[zero.0].to_bits(), (-0.0_f64).to_bits());

    let start = |osdi_workers, uic, dc| {
        let config = Config {
            uic,
            osdi_workers,
            backend: Backend::Sparse,
            adaptive: false,
            initial_step: 1e-10,
            max_step: 1e-10,
            ..Default::default()
        };
        Simulator::new(c.clone(), config, vec![], dc)
    };
    let mut reference = None;
    for workers in [1, 20] {
        // Only .ic supplies a DC clamp. The hint on free cannot balance I1.
        let msg = start(workers, false, true).unwrap_err().to_string();
        assert!(msg.contains("no DC path to ground at free"), "{msg}");

        // UIC must override a requested DC solve just like skipping it explicitly.
        for (uic, dc) in [(true, true), (false, false)] {
            let mut sim = start(workers, uic, dc)?;
            assert!(!sim.at_initial_dc());
            let mut trace = Vec::new();
            loop {
                let t = sim.time;
                // Each capacitor follows V(t) = V(0) + I*t/C, even across zero.
                for (node, cap, initial, current) in
                    [(free, 2e-12, 0., 1e-3), (held, 1e-12, 0.25, -1e-3)]
                {
                    let expected = initial + current * t / cap;
                    assert!((sim.voltage(node) - expected).abs() < 1e-10);
                    assert!((sim.accepted_charge()[node.0] / cap - expected).abs() < 1e-10);
                    assert!((sim.accepted_qdot()[node.0] - current).abs() < 1e-14);
                }
                assert_eq!(sim.voltage(zero), 0.);
                trace.push(t.to_bits());
                trace.extend(
                    sim.x
                        .iter()
                        .chain(sim.accepted_charge())
                        .chain(sim.accepted_qdot())
                        .map(|v| v.to_bits()),
                );
                if t >= 5e-10 {
                    break;
                }
                sim.step(5e-10)?;
            }
            assert_eq!(reference.get_or_insert_with(|| trace.clone()), &trace);
        }
    }
    Ok(())
}

#[test]
fn initial_euler_step_resolves_the_fast_active_rc_without_retries() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};
    let mut b = CircuitBuilder::new();
    let [slow, fast, idle] = ["slow", "fast", "idle"].map(|name| b.node(name));
    for (node, r) in [(slow, 1e6), (fast, 1e3), (idle, 1.)] {
        b.resistor(node, GROUND, r);
        b.capacitor(node, GROUND, 1e-12);
    }
    b.ic(slow, 1.);
    b.ic(fast, 1.);
    let c = b.build()?;
    let tau = 1e-9;
    for method in [Method::Gear2, Method::SpiceTrap] {
        let run = |osdi_workers, trtol| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                trtol,
                initial_step: 1e-6,
                max_step: 1e-6,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
            let first = sim.step(tau)?.0;
            assert_eq!(first.method, Method::BackwardEuler);
            assert!((1e-5..0.02).contains(&(first.end / tau)));
            let second = sim.step(tau)?.0;
            assert_eq!(second.method, method);
            // The active pole uses much of the Euler error budget.
            // Avoid the full doubling used on a constant current.
            assert!((0.9..1.5).contains(&((second.end - second.start) / first.end)));
            assert_eq!(sim.stats.rejected, 0);
            let exact = detmath::exp(-second.end / tau);
            assert!((sim.voltage(fast) - exact).abs() < 1e-4);
            Ok((
                first.end.to_bits(),
                second.end.to_bits(),
                sim.trajectory_hash,
            ))
        };
        let default = run(1, None)?;
        let tight = run(1, Some(0.25))?;
        assert!(f64::from_bits(tight.0) < f64::from_bits(default.0));
        assert_eq!(default, run(20, None)?);
        assert_eq!(tight, run(20, Some(0.25))?);
    }
    Ok(())
}

#[test]
fn non_uic_first_step_keeps_the_fast_rc_estimate_with_a_coupled_capacitor() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    for method in [Method::Gear2, Method::SpiceTrap] {
        let start = |coupled| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let [fast, left, right] = ["fast", "left", "right"].map(|name| b.node(name));
            b.resistor(fast, GROUND, 1e3);
            b.capacitor(fast, GROUND, 1e-12);
            b.ic(fast, 1.);
            // Equal plate voltages give zero net charge but large cancelling terms.
            b.voltage(left, GROUND, Source::Dc(1.));
            b.voltage(right, GROUND, Source::Dc(1.));
            if coupled {
                b.capacitor(left, right, 1e-12);
            }
            let config = Config {
                method,
                uic: false,
                initial_step: 1e-9,
                ..Default::default()
            };
            Simulator::new(b.build()?, config, vec![], false)
        };
        let reference = start(false)?.initial_euler_step(1e-9);
        let coupled = start(true)?;
        assert!(reference > coupled.config.min_step && reference < coupled.charge_rounding_step());
        assert_eq!(coupled.initial_euler_step(1e-9), reference, "{method:?}");
    }
    Ok(())
}

// Two supplies hold large opposing charges on a quiet plate. An unrelated
// contact RC of 1e-18 s must not force steps where the roundoff of those
// charges, divided by h, exceeds ABSTOL.
#[test]
fn uic_first_step_stays_above_the_charge_rounding_floor() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let build = || -> Result<_> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let [high, mid, fast, plate, gate] =
            ["high", "mid", "fast", "plate", "gate"].map(|name| b.node(name));
        b.voltage(high, GROUND, Source::Dc(1.8));
        b.voltage(mid, GROUND, Source::Dc(1.1));
        b.resistor(high, fast, 1e-3);
        b.capacitor(fast, GROUND, 1e-15);
        b.capacitor(plate, high, 1e-12);
        b.capacitor(plate, mid, 1e-12);
        b.resistor(plate, gate, 1e3);
        let card = [("qcoef".into(), 1e-15)];
        b.add_osdi_instance("quadratic", &card, &[], &[], &[gate, GROUND], 27.)?;
        b.ic(plate, 0.73);
        b.ic(gate, 0.73);
        Ok((b.build()?, fast, plate, gate))
    };
    for method in [Method::Gear2, Method::SpiceTrap] {
        let mut reference = None;
        for osdi_workers in [1, 4, 8] {
            let (c, fast, plate, gate) = build()?;
            let config = Config {
                method,
                osdi_workers,
                uic: true,
                initial_step: 1e-9,
                max_step: 1e-9,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], false)?;
            // 1 pF (2.53 V + 1.83 V) cancels to 1.44 pC on the plate.
            let floor = 64. * f64::EPSILON * 2.92e-12 / 1e-12 / sim.config.rtol;
            let h = sim.initial_euler_step(1e-9);
            let bounded = [1e-12, 1e-18].map(|short| sim.initial_euler_step(short));
            let stop = 1e-8;
            while sim.time < stop {
                sim.step(stop)?;
            }
            assert!((h / floor - 1.).abs() < 1e-3, "{h:e} {floor:e}");
            // The floor never extends a shorter interval.
            assert_eq!(bounded, [1e-12, 1e-18]);
            assert!((sim.voltage(fast) - 1.8).abs() < 1e-6);
            // Only 2^-26 S loads the 2 pF plate for 10 ns.
            for node in [plate, gate] {
                assert!((sim.voltage(node) - 0.73).abs() < 1e-4);
            }
            let bits: Vec<_> = sim.x.iter().map(|v| v.to_bits()).collect();
            let result = (sim.trajectory_hash, sim.stats.accepted, bits);
            assert_eq!(*reference.get_or_insert_with(|| result.clone()), result);
        }
    }
    Ok(())
}

#[test]
fn spice_trap_restarts_on_stalled_algebraic_lte() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};
    let mut b = CircuitBuilder::new();
    let tap = b.delay_tap(10.)?;
    // The launch rises in 0.01 s. Both the original 1 s trial and
    // the 0.1 s retry see the same defect against the old slope.
    b.smooth_current(GROUND, tap.a, |t| {
        let u = (t - 1.).max(0.) * 100.;
        let decay = detmath::exp(-u * u);
        (1. - decay, 200. * u * decay)
    });
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::SpiceTrap,
            osdi_workers,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        assert_eq!(sim.step(4.)?.0.end, 1.);
        // Euler changes the integration stencil, but the accepted launch
        // segment still predicts zero at the endpoint of the failed retry.
        let euler = sim
            .trial(1.1, Method::SpiceTrap, true, true, &[])
            .map_err(|e| e.diagnose(&c))?;
        assert_eq!(euler.method, Method::BackwardEuler);
        assert!(euler.algebraic_only);
        let retry = sim.step(4.)?.0;
        assert!(sim.stats.lte_rejected > 2);
        assert_eq!(retry.method, Method::BackwardEuler);
        assert!(retry.end > 1. && retry.end < 1.1);
        let launch = retry.last[tap.a.0];
        let tol = sim.config.atol + sim.config.rtol * launch.abs();
        assert!(launch > 0. && launch <= tol / 0.9_f64.powi(2), "{launch}");
        Ok((retry.end.to_bits(), launch.to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn diode_roundoff_reaches_across_rs_but_not_ground_or_unrelated_loads() -> Result<()> {
    let c = crate::parse_netlist(
        "D1 a 0 dm
         D2 b 0 dm
         .model dm D(RS=0.1 TT=3u CJO=25p)
         C1 a 0 1e-4
         C2 b 0 1e-12
         C3 remote 0 1
         R1 a remote 10",
    )?;
    let x = vec![1.; c.initial().len()];
    let floor = |i| c.diode_charge_roundoff(c.diode_anode(i).0, &x);
    assert_eq!(floor(0), 64. * f64::EPSILON * 100e-6);
    assert_eq!(floor(1), 64. * f64::EPSILON * 1e-12);
    Ok(())
}

#[test]
fn issue_1590_forward_junction_starts_at_zero_charge() -> Result<()> {
    for uic in [true, false] {
        let c = crate::parse_netlist(&format!(
            "V1 i 0 2\nD1 i a dm\nC1 a 0 100p\n.model dm D\n.options temp=27\n{}",
            if uic { "" } else { ".ic v(a)=0" }
        ))?;
        let a = c.node("a").unwrap();
        let config = Config {
            method: Method::SpiceTrap,
            uic,
            max_step: 5e-10,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], !uic)?;
        assert_eq!(sim.voltage(a), 0.);
        let first = sim.step(390e-9)?.0;
        assert_eq!(first.method, Method::BackwardEuler);
        assert!(first.end <= 1e-17);
        sim.advance(390e-9)?;
        // V + Vt ln(Is t / (C Vt)) after the initial boundary layer.
        assert!((sim.voltage(a) - 1.4746).abs() < 2e-4);
    }
    Ok(())
}

#[test]
fn spice_trap_diode_startup_resolves_device_charge_with_tiny_shunts() -> Result<()> {
    for (tt, shunt) in [("1n", ""), ("0", "C1 a 0 1e-21")] {
        let c = crate::parse_netlist(&format!(
            "V1 a 0 PWL(0 0 1n 0.1)
             D1 a 0 dm
             .model dm D(RS=0 CJO=1p TT={tt})
             {shunt}
             .options gmin=1e-12"
        ))?;
        let a = c.node("a").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::SpiceTrap,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            let first = sim.step(1e-9)?.0;
            assert!(first.end > 1e-19 && first.end < 1e-12, "{}", first.end);
            sim.advance(1e-9)?;
            assert!((sim.voltage(a) - 0.1).abs() < 1e-12);
            Ok((first.end.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn spice_trap_settled_diode_diffusion_keeps_advancing() -> Result<()> {
    // Explicit TEMP gives the compact reader the SPICE deck's thermal voltage.
    let circuit = crate::parse_netlist(
        "V1 in 0 PULSE(0 5 100n 10n 10n 5u 10u)
         R1 in b 10
         C1 b 0 10n
         L1 b out 1u
         D1 out 0 dm
         .model dm D(IS=1e-12 CJO=100p TT=10n)
         .options reltol=1e-6 temp=27",
    )?;
    let out = circuit.node("out").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::SpiceTrap,
            osdi_workers,
            initial_step: 1e-10,
            max_step: 1e-8,
            rtol: 1e-6,
            atol: 1e-6,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
        // Check the leading edge against Gear at reltol=1e-9. Dropping
        // the bias limit entirely loses accuracy here, before settling.
        while sim.time < 4e-6 {
            assert!(sim.stats.accepted < 10_000, "stalled at {}", sim.time);
            let step = sim.step(4e-6)?.0;
            if step.start < 120e-9 && step.end >= 120e-9 {
                let v = step.node_at(out, (120e-9 - step.start) / (step.end - step.start));
                assert!((v - 0.24394422).abs() < 5e-5, "{v}");
            }
        }
        let v = sim.voltage(out);
        assert!((v - 0.692888).abs() < 1e-6, "{v}");
        Ok((sim.stats.accepted, sim.trajectory_hash, v.to_bits()))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn spice_trap_series_diode_turnoff_drops_algebraic_residual() -> Result<()> {
    let run = |osdi_workers, defect| -> Result<_> {
        let c = crate::parse_netlist(
            "V1 in 0 PWL(0 1 1u 1 2u -1 3u -1)
            D1 in 0 dm
            .model dm D(IS=1e-14 RS=1)
            C1 in 0 1n",
        )?;
        let source = c.branch("v1").unwrap().0;
        let config = Config {
            method: Method::SpiceTrap,
            initial_step: 3e-9,
            max_step: 3e-8,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        assert!(sim.x[source] < -0.1);
        sim.advance(2.5e-6)?;
        assert!(sim.x[source].abs() < 2e-12);
        // The intrinsic anode behind RS has no charge. A sub-pA KCL
        // defect there must have no effect on the next solution.
        let junction = sim.circuit.diode_anode(0).0;
        assert!(!sim.circuit.trap_storage(junction));
        Arc::make_mut(&mut sim.accepted.qdot)[junction] += defect;
        assert_eq!(sim.step(3e-6)?.0.method, Method::SpiceTrap);
        sim.advance(3e-6)?;
        Ok(sim.trajectory_hash)
    };
    let clean = run(1, 0.)?;
    for workers in [1, 20] {
        assert_eq!(clean, run(workers, 5e-13)?);
    }
    Ok(())
}

#[test]
fn spice_trap_floating_full_wave_diode_bridge() -> Result<()> {
    let run = |osdi_workers| -> Result<_> {
        let c = crate::parse_netlist(
            ".options gmin=0
            V1 a b SIN(0 10 1k)
            D1 a out dm
            D2 b out dm
            D3 0 a dm
            D4 0 b dm
            .model dm D(IS=1e-14)
            R1 out 0 1k
            C1 out 0 1u",
        )?;
        let out = c.node("out").unwrap();
        let config = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-6,
            max_step: 1e-5,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        for end in [0.5e-3, 1e-3] {
            let mut peak = 0_f64;
            while sim.time < end {
                sim.step(end)?;
                peak = peak.max(sim.voltage(out));
            }
            assert!((8. ..9.).contains(&peak), "{peak}");
            assert!((6. ..7.).contains(&sim.voltage(out)));
        }
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn algebraic_startup_keeps_two_equal_samples_before_growth() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.resistor(p, GROUND, 1.);
    b.smooth_current(GROUND, p, |t| (t, 1.));
    let c = b.build()?;
    for method in [Method::Gear2, Method::SpiceTrap] {
        let config = Config {
            method,
            initial_step: 1.,
            max_step: 4.,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        for (expected, end) in [(Method::BackwardEuler, 1.), (method, 2.), (method, 4.)] {
            let step = sim.step(20.)?.0;
            assert_eq!((step.method, step.end), (expected, end));
            assert_eq!(sim.voltage(p), end);
        }
    }
    Ok(())
}

#[test]
fn euler_handoff_grows_on_constant_current_and_replays_across_a_jump() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.capacitor(p, GROUND, 1.);
    b.current(GROUND, p, Source::Dc(1.));
    let c = b.build()?;
    for method in [Method::Gear2, Method::SpiceTrap] {
        let config = Config {
            method,
            initial_step: 1.,
            max_step: 3.,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
        let first = sim.step(20.)?.0;
        assert_eq!((first.method, first.end), (Method::BackwardEuler, 1.));
        let mark = sim.snapshot()?;
        let run = |sim: &mut Simulator| -> Result<_> {
            for (expected, h) in [
                (method, 2.),
                (method, 3.),
                (Method::BackwardEuler, 1.),
                (method, 2.),
            ] {
                if expected == Method::BackwardEuler {
                    sim.jump()?;
                }
                let step = sim.step(20.)?.0;
                assert_eq!((step.method, step.end - step.start), (expected, h));
                assert!((sim.voltage(p) - sim.time).abs() < 1e-13);
            }
            Ok(sim.trajectory_hash)
        };
        let hash = run(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(hash, run(&mut sim)?);
    }
    Ok(())
}

#[test]
fn lte_retry_caps_only_the_next_step_proposal() -> Result<()> {
    use crate::{api::Coupling, CircuitBuilder, SsL2e, GROUND};
    let lib = crate::mock_fixture::compile_mock("time_charge");
    for (method, bridge) in [
        (Method::Gear2, false),
        (Method::SpiceTrap, false),
        (Method::TrBdf2, false),
        (Method::Gear2, true),
    ] {
        let mut b = CircuitBuilder::new();
        unsafe { b.load_osdi_library(&lib)? };
        let pad = b.node("pad");
        b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 27.)?;
        if bridge {
            b.l2e(SsL2e::new(GROUND, pad, GROUND, 1e3, Coupling::Pin4));
        }
        let c = b.build()?;
        assert!(!c.pure_osdi_transient());
        let config = Config {
            method,
            initial_step: 1.5,
            max_step: 1.5,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        // The charge starts at t=2. A trial to t=3 fails LTE, then a
        // shorter retry lands on the plateau with zero error.
        sim.advance(1.5)?;
        assert_eq!(sim.stats.lte_rejected, 0);
        let (retry, _) = sim.step(3.)?;
        let rejected = sim.stats.lte_rejected;
        assert!(rejected > 0 && retry.end < 2., "{method:?}");
        let growth = if bridge { 2. } else { 1.25 };
        assert_eq!(sim.controller.next_h, growth * (retry.end - retry.start));
        let (clean, _) = sim.step(3.)?;
        assert_eq!(sim.stats.lte_rejected, rejected);
        assert!(sim.controller.next_h > 1.25 * (clean.end - clean.start));
    }
    Ok(())
}

impl crate::CircuitBuilder {
    pub(crate) fn with_mock_resistor() -> Result<Self> {
        Self::with_mock_resistor_model(false)
    }

    pub(crate) fn with_mock_resistor_model(limiter: bool) -> Result<Self> {
        Self::with_mock_model(if limiter { "limiter" } else { "tnom" })
    }

    pub(crate) fn with_mock_model(name: &str) -> Result<Self> {
        use std::{path::PathBuf, sync::OnceLock};
        static GATE_POLE: OnceLock<PathBuf> = OnceLock::new();
        static PUSHOUT: OnceLock<PathBuf> = OnceLock::new();
        static MOS4: OnceLock<PathBuf> = OnceLock::new();
        static RESISTOR: OnceLock<PathBuf> = OnceLock::new();
        static LIMITER: OnceLock<PathBuf> = OnceLock::new();
        static LIMIT_HISTORY: OnceLock<PathBuf> = OnceLock::new();
        static QUADRATIC: OnceLock<PathBuf> = OnceLock::new();
        static TIME_CHARGE: OnceLock<PathBuf> = OnceLock::new();
        static TIME_RESISTOR: OnceLock<PathBuf> = OnceLock::new();
        static SWITCH_PROBE: OnceLock<PathBuf> = OnceLock::new();
        static ET: OnceLock<PathBuf> = OnceLock::new();
        static DOMAINS: OnceLock<PathBuf> = OnceLock::new();
        static SIMPARAM: OnceLock<PathBuf> = OnceLock::new();
        static SERIES2: OnceLock<PathBuf> = OnceLock::new();
        let path = match name {
            "gate_pole" => &GATE_POLE,
            "pushout" => &PUSHOUT,
            "mos4" => &MOS4,
            "tnom" => &RESISTOR,
            "limiter" => &LIMITER,
            "limit_history" => &LIMIT_HISTORY,
            "quadratic" => &QUADRATIC,
            "time_charge" => &TIME_CHARGE,
            "time_resistor" => &TIME_RESISTOR,
            "switch_probe" => &SWITCH_PROBE,
            "series2" => &SERIES2,
            "simparam" => &SIMPARAM,
            "et" => &ET,
            "domains" => &DOMAINS,
            _ => panic!("unknown mock model {name}"),
        };
        let lib = path
            .get_or_init(|| {
                if name != "switch_probe" {
                    return crate::mock_fixture::compile_mock(name);
                }
                let source = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
                    .join("../zams-osdi/tests/osdi_mock/mock_time_resistor.c");
                let lib = crate::native::build_dir().join("switch_probe.osdi");
                crate::native::compile(&source, &lib, &["-DLIMVDS_PROBE", "-DDC_PREDICTION_PROBE"]);
                lib
            })
            .clone();
        let mut b = crate::CircuitBuilder::new();
        unsafe { b.load_osdi_library(&lib)? };
        Ok(b)
    }

    pub(crate) fn mock_rc_ramp(count: usize, esd: bool) -> Result<Circuit> {
        use crate::{DiodeCapacitance, Source, GROUND};
        let mut b = Self::with_mock_resistor()?;
        let input = b.node("in");
        b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 0.01)]));
        for i in 0..count {
            let pad = b.node(&format!("p{i}"));
            b.add_osdi_instance("resistor", &[], &[], &[], &[pad, GROUND], 25.)?;
            b.resistor(input, pad, 1e3);
            if esd {
                b.diode_with_capacitance(
                    GROUND,
                    pad,
                    1e-14,
                    0.026,
                    DiodeCapacitance::new(2e-12, 1., 0., 0.5, 0.)?,
                );
            } else {
                b.capacitor(pad, GROUND, 2e-12);
            }
        }
        b.build()
    }
}

fn native_switch_divider(
    drive: crate::Source,
    count: usize,
) -> Result<(crate::CircuitBuilder, Node, Node)> {
    let mut b = crate::CircuitBuilder::with_mock_model("time_resistor")?;
    b.set_osdi_bypass(false);
    let [input, out] = ["in", "out"].map(|s| b.node(s));
    b.voltage(input, crate::GROUND, drive);
    for _ in 0..count {
        b.add_osdi_instance("resistor", &[], &[], &[], &[input, out], 27.)?;
    }
    b.resistor(out, crate::GROUND, 1000. / count as f64);
    Ok((b, input, out))
}

fn switch_config(method: Method, step: f64, osdi_workers: usize) -> Config {
    Config {
        method,
        osdi_workers,
        initial_step: step,
        max_step: step,
        ..Default::default()
    }
}

fn mos_divider_with_osdi_load(count: usize) -> Result<(Circuit, Node)> {
    use crate::{CircuitBuilder, Mos1, MosType, PulseWaveform, Source, GROUND};
    // The mock has no reactive entries or residuals. Its conductance changes after 1 s.
    let mut b = CircuitBuilder::with_mock_model("time_resistor")?;
    let [vdd, gate, out] = ["vdd", "in", "out"].map(|name| b.node(name));
    b.voltage(vdd, GROUND, Source::Dc(1.8));
    let pulse =
        PulseWaveform::from_spice(&[0., 1.8, 10e-9, 1e-9, 1e-9, 40e-9, 100e-9], 1e-9, 100e-9)?;
    b.voltage(gate, GROUND, Source::Pulse(pulse));
    b.resistor(vdd, out, 1e4);
    let mut mos = Mos1::level1(MosType::Nmos, [out, gate, GROUND, GROUND]);
    mos.vth = 0.5;
    mos.kp = 200e-6;
    mos.w = 10e-6;
    mos.l = 1e-6;
    b.mos1(mos);
    let params = [("r".into(), 1e4 * count as f64)];
    for _ in 0..count {
        b.add_osdi_instance("resistor", &params, &[], &[], &[out, GROUND], 27.)?;
    }
    b.capacitor(out, GROUND, 1e-12);
    let c = b.build()?;
    assert!(c.traits().osdi && !c.traits().nl_charge);
    Ok((c, out))
}

#[test]
fn small_mos_stage_keeps_charge_free_osdi_load() -> Result<()> {
    let (c, out) = mos_divider_with_osdi_load(1)?;
    for method in [
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
        Method::TrBdf2,
    ] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                initial_step: 1e-11,
                atol: 1e-6,
                ..switch_config(method, 1e-9, osdi_workers)
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            while sim.time < 100e-9 {
                sim.step(100e-9)?;
                let v = sim.voltage(out);
                if sim.time <= 10e-9 {
                    // The off-state junction leakage shifts the divider by about 5 nV.
                    assert!((v - 0.9).abs() < 1e-8, "{method:?} at {}: {v}", sim.time);
                }
                trace.push(sim.time.to_bits());
                trace.extend(sim.x.iter().map(|v| v.to_bits()));
            }
            // The 10 kOhm divider has had 48 ns to recover with a 5 ns time constant.
            let v = sim.voltage(out);
            assert!((v - 0.9).abs() < 1e-4, "{method:?}: {v}");
            Ok(trace)
        };
        assert_eq!(run(1)?, run(4)?, "{method:?}");
    }
    Ok(())
}

#[test]
fn parallel_osdi_load_holds_the_off_state_mos_divider() -> Result<()> {
    // Split the same 10 kOhm load across eight batches without adding unknowns.
    let (c, out) = mos_divider_with_osdi_load(256)?;
    let run = |osdi_workers| -> Result<_> {
        let config = switch_config(Method::SpiceTrap, 1e-9, osdi_workers);
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        sim.advance(10e-9)?;
        let v = sim.voltage(out);
        assert!((v - 0.9).abs() < 1e-8, "{v}");
        Ok((v.to_bits(), sim.trajectory_digest().unwrap()))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn sine_driven_native_conductance_jump_is_localized() -> Result<()> {
    use crate::{AnalyticWaveform, Source};
    // The conductance doubles just after t=1. Start the sine at its peak
    // there so the edge also exercises embedded LTE after a source corner.
    let sine = AnalyticWaveform::parse("sin", &[0., 1., 0.25, 1., 0., 90.], 0.05, 1.25)?;
    let (b, input, out) = native_switch_divider(Source::Analytic(sine), 1)?;
    let c = b.build()?;
    for method in [Method::SpiceTrap, Method::BackwardEuler, Method::TrBdf2] {
        let run = |osdi_workers| -> Result<_> {
            let config = switch_config(method, 0.05, osdi_workers);
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            sim.advance(1.)?;
            assert!((sim.voltage(out) - 0.5).abs() < 1e-12);
            let rejected = sim.stats.lte_rejected;
            let edge = sim.step(1.25)?.0;
            assert!(sim.stats.lte_rejected > rejected, "{method:?}");
            assert!(edge.end - edge.start <= sim.behavioral_step_resolution());
            assert!((sim.voltage(out) - 2. / 3.).abs() < 1e-12);
            sim.advance(1.25)?;
            assert!((sim.voltage(out) - sim.voltage(input) * 2. / 3.).abs() < 1e-12);
            Ok((sim.trajectory_digest().unwrap(), edge.end.to_bits()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn mid_sine_native_switch_keeps_trap_history() -> Result<()> {
    use crate::{AnalyticWaveform, Source};
    let sine = AnalyticWaveform::parse("sin", &[0., 1., 0.125], 0.0625, 1.25)?;
    // Eight batches share the same pins, exercising parallel evaluation
    // and the ordered sum of their terminal currents.
    let (b, input, out) = native_switch_divider(Source::Analytic(sine), 256)?;
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = switch_config(Method::SpiceTrap, 0.0625, osdi_workers);
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        sim.advance(1.)?;
        assert!(!c.is_corner(sim.time));
        assert!(sim.scratch.current_probe.is_some());
        assert_eq!(sim.controller.charge_history.len(), 2);
        assert!((sim.voltage(out) - 0.5 * sim.voltage(input)).abs() < 1e-12);
        let rejected = sim.stats.lte_rejected;
        let mut trace = Vec::new();
        while sim.time < 1.25 {
            let step = sim.step(1.25)?.0;
            if step.start == 1. {
                assert!(sim.stats.lte_rejected > rejected);
                assert!(step.end - step.start <= sim.behavioral_step_resolution());
            }
            assert!((sim.voltage(out) - sim.voltage(input) * 2. / 3.).abs() < 1e-12);
            trace.push(step.end.to_bits());
            trace.extend(sim.x.iter().map(|v| v.to_bits()));
        }
        Ok((trace, sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn native_switch_probe_finishes_at_the_endpoint_even_if_midpoint_fails() -> Result<()> {
    let mut b = crate::CircuitBuilder::with_mock_model("switch_probe")?;
    let out = b.node("out");
    // Enough native callbacks to dispatch the probe across all four threads.
    const COUNT: usize = 128;
    for _ in 0..COUNT {
        b.add_osdi_instance("resistor", &[], &[], &[], &[out, crate::GROUND], 27.)?;
    }
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = switch_config(Method::SpiceTrap, 0.125, osdi_workers);
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        sim.advance(1.)?;
        let mut probe = NativeCurrentProbe {
            worker: sim.circuit.worker_clone()?,
            load: vec![],
            private_scale: vec![None],
        };
        let mut endpoint = crate::circuit::EndpointSample::default();
        let g = COUNT as f64 * 1e-3;
        endpoint.flow.push(6. * g);
        let end = 1. + 0.5 * sim.behavioral_step_resolution();
        let mut trace = Vec::new();
        // The fixture rejects 1.99 V and records every successful bias in
        // its limiter state. Only the valid chord may waive the current LTE.
        for (first, failed) in [(1., false), (0.98, true)] {
            let score = sim.native_current_error(
                &mut probe,
                end,
                [&[first], &[3.]],
                &[-first * g],
                &endpoint,
            )?;
            assert_eq!(score.is_some(), failed);
            if let Some((_, _, error)) = score {
                trace.push(error.to_bits());
            }
            let image = probe.worker.native_snapshot().unwrap();
            assert_eq!(image.len(), COUNT);
            for (_, state) in image.iter() {
                assert_eq!(state.state_values(), [3.]);
                trace.push(state.state_values()[0].to_bits());
            }
        }
        assert!(sim
            .native_current_error(&mut probe, end, [&[1.], &[1.99]], &[-g], &endpoint)
            .is_err());
        Ok((trace, sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn native_switch_output_capacitor_keeps_full_lte() -> Result<()> {
    let (mut b, _, out) = native_switch_divider(crate::Source::Dc(1.), 1)?;
    // After the switch, G = 3 mS and the entire first time constant
    // fits inside the interval eligible for algebraic jump handling.
    let tau = 2_f64.powi(-24);
    b.capacitor(out, crate::GROUND, 3e-3 * tau);
    let c = b.build()?;
    assert!(c.algebraic_osdi_pins()[out.0] && c.trap_storage(out.0));
    let run = |osdi_workers| -> Result<_> {
        let mut config = switch_config(Method::BackwardEuler, 0.125, osdi_workers);
        config.rtol = 1e-6;
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        sim.advance(1.)?;
        assert!(tau <= sim.behavioral_step_resolution());
        let trial = sim
            .trial(1. + tau, Method::BackwardEuler, false, false, &[])
            .map_err(|e| e.cause)?;
        // BE gives 5/9 V at half a time constant and 7/12 V at one.
        // The Simpson charge defect divided by C is exactly 1/216 V.
        let tol = sim.config.atol + sim.config.rtol * 7. / 12.;
        assert!((trial.error * tol - 1. / 216.).abs() < 1e-12);
        let mut trace = Vec::new();
        while sim.time < 1. + tau {
            sim.step(1. + tau)?;
            let exact = 2. / 3. - detmath::exp(-(sim.time - 1.) / tau) / 6.;
            let v = sim.voltage(out);
            assert!((v - exact).abs() < 1e-4, "{v} vs {exact}");
            trace.push([sim.time, v, sim.stats.last_lte].map(f64::to_bits));
        }
        assert!(sim.stats.lte_rejected > 0);
        Ok(trace)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn package_inductance_at_mos_gate_edge() -> Result<()> {
    for (supply, rg, model, reference) in [
        (5, 10, "", 14.9907),
        (5, 100, "cbd=1n rd=30m", 12.9486),
        (48, 10, "cbd=1n rd=30m", 14.8857),
    ] {
        let deck = crate::parse_spice_str(
            &format!(
                "Package leads
Vdc d 0 {supply}
Ld d d2 10n
Rl d2 d 1k
M1 d2 g s s mm w=1 l=1u
.model mm nmos level=1 vto=4 kp=20u cgso=2n cgdo=0.1n {model}
Ls s 0 5n
Rg dr g {rg}
Vd dr 0 PWL(0 -5 1u -5 1.02u 15)
.tran 10n 2u
.end"
            ),
            None,
        )?;
        let circuit = deck.builtin_builder()?.build()?;
        let gate = circuit.node("g").unwrap();
        for method in [
            Method::BackwardEuler,
            Method::Gear2,
            Method::TrBdf2,
            Method::SpiceTrap,
        ] {
            let config = Config {
                method,
                ..deck.transient_config()?
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            while sim.time < 2e-6 {
                let (step, _) = sim.step(2e-6)?;
                if step.start < 1.5e-6 && step.end >= 1.5e-6 {
                    let vg = step.node_at(gate, (1.5e-6 - step.start) / (step.end - step.start));
                    assert!(
                        (vg / reference - 1.).abs() < 0.01,
                        "{method:?} {supply} {rg}: {vg}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn off_mos_milliohm_drain_keeps_quiescent_steps() -> Result<()> {
    for overlap in ["", "cgdo=0.3n"] {
        for (bus, load, lead) in [(48., 1., "1m"), (48., 1., "0.5m"), (52., 0.5, "1m")] {
            let c = crate::parse_netlist(&format!(
                ".model pm nmos vto=3 kp=20 {overlap}
VG b 0 PULSE(0 10 1u 10n 10n 900n 2u)
RG b g 10
M1 d g 0 0 pm w=1 l=1
VBUS bus 0 {bus}
RL bus d1 {load}
RD d1 d {lead}"
            ))?;
            let d = c.node("d").unwrap();
            let run = |osdi_workers| -> Result<_> {
                let config = Config {
                    method: Method::SpiceTrap,
                    osdi_workers,
                    initial_step: 5e-11,
                    max_step: 5e-9,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
                let mut trace = Vec::new();
                while sim.time < 50e-9 {
                    sim.step(50e-9)?;
                    assert!(
                        sim.stats.accepted < 32,
                        "{bus} V, {load} ohm, {lead}, {overlap}"
                    );
                    assert!((sim.voltage(d) - bus).abs() < 1e-9);
                    trace.push((sim.time.to_bits(), sim.voltage(d).to_bits()));
                }
                assert_eq!(sim.stats.rejection_reasons.newton, 0);
                Ok((sim.trajectory_digest().unwrap(), trace))
            };
            assert_eq!(run(1)?, run(4)?);
        }
    }
    Ok(())
}

#[test]
fn grounded_mos_shunts_keep_nodal_stamps_in_both_orientations() -> Result<()> {
    for (p, n, bleeder) in [("0", "s", ""), ("s", "0", "RGS g s 10k")] {
        let c = crate::parse_netlist(&format!(
            ".model pm nmos vto=3 kp=20
VBUS bus 0 48
RL bus pad 1
RD pad d 1m
VG g 0 10
M1 d g s s pm w=1 l=1
{bleeder}
RS {p} {n} 1m"
        ))?;
        let [p, n, pad, d] = [p, n, "pad", "d"].map(|name| c.node(name).unwrap());
        assert_eq!(c.spice_resistor_probe(p, n, 1e-3).1, None);
        assert!(c.spice_resistor_probe(pad, d, 1e-3).1.is_some());
        let run = |threads| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(threads);
            Ok(c.dc(0., &Backend::Auto)?
                .into_iter()
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn half_bridge_low_side_milliohm_drain_keeps_quiescent_steps() -> Result<()> {
    // The floating gate drive leaves MH as the only feed. With both
    // channels off the identical junction leakages split the bus equally.
    for (gate, expected) in [(10., 48.), (0., 24.)] {
        let c = crate::parse_netlist(&format!(
            ".model pm nmos vto=3 kp=1
VBUS bus 0 48
VH hi sw {gate}
MH bus hi sw sw pm w=1 l=1
RD sw d 1m
ML d g 0 0 pm w=1 l=1
VG g 0 PULSE(0 10 1u 10n 10n 900n 2u)"
        ))?;
        let [sw, d] = ["sw", "d"].map(|name| c.node(name).unwrap());
        let lead = c.spice_resistor_probe(sw, d, 1e-3).1.unwrap();
        let run = |osdi_workers| -> Result<_> {
            let mut config = switch_config(Method::SpiceTrap, 5e-9, osdi_workers);
            config.initial_step = 5e-11;
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            while sim.time < 50e-9 {
                sim.step(50e-9)?;
                assert!(sim.stats.accepted < 32);
                assert!((sim.voltage(d) - expected).abs() < 1e-9);
                // Low-side reverse leakage is IS + GMIN * Vd. Recovering it
                // from the rounded milliohm drop loses picoamps at 48 V.
                let current = sim.x[lead.0];
                assert!((current - (1e-14 + 1e-12 * sim.voltage(d))).abs() < 1e-20);
                trace.push([sim.time, sim.voltage(d), current].map(f64::to_bits));
            }
            assert_eq!(sim.stats.rejection_reasons.newton, 0);
            Ok((trace, sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn parallel_power_mos_promotes_only_supply_fed_milliohm_leads() -> Result<()> {
    use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let [bus, feed, pad, d, g, s, ret, meter] =
        ["bus", "feed", "pad", "d", "g", "s", "ret", "meter"].map(|n| b.node(n));
    b.voltage(bus, GROUND, Source::Dc(400.));
    b.resistor(bus, feed, 0.5);
    b.resistor(feed, pad, 0.5);
    b.resistor(pad, d, 0.5e-3);
    b.resistor(s, GROUND, 1e-3);
    b.resistor(s, ret, 1e-3);
    b.resistor(ret, meter, 1e-3);
    b.voltage(meter, GROUND, Source::Dc(0.));
    b.voltage(g, GROUND, Source::Pwl(vec![(0., 0.), (4e-9, 3.01)]));
    // Enough parallel channels to exercise all four evaluation threads.
    for _ in 0..1024 {
        let mut mos = Mos1::level1(MosType::Nmos, [d, g, s, s]);
        mos.vth = 3.;
        mos.kp = 20.;
        b.mos1(mos);
    }
    let c = b.build()?;
    let lead = c.spice_resistor_probe(pad, d, 0.5e-3).1.unwrap();
    assert_eq!(c.spice_resistor_probe(s, GROUND, 1e-3).1, None);
    assert_eq!(c.spice_resistor_probe(s, ret, 1e-3).1, None);
    let run = |osdi_workers| -> Result<_> {
        let config = switch_config(Method::SpiceTrap, 1e-9, osdi_workers);
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        assert!((sim.voltage(d) - 400.).abs() < 1e-6);
        let mut trace = Vec::new();
        while sim.time < 4e-9 {
            sim.step(4e-9)?;
            let drop = sim.voltage(pad) - sim.voltage(d);
            assert!((drop - 0.5e-3 * sim.x[lead.0]).abs() < 400. * f64::EPSILON);
            trace.push(sim.time.to_bits());
            trace.extend(sim.x.iter().map(|v| v.to_bits()));
        }
        assert!(sim.x[lead.0] > 0.5);
        assert_eq!(sim.stats.rejection_reasons.newton, 0);
        Ok(trace)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn native_current_quadrature_ignores_open_current_probes() -> Result<()> {
    use crate::{AnalyticWaveform, CircuitBuilder, Source, GROUND};
    let run = |current| -> Result<_> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let pin = b.node("pin");
        let sine = AnalyticWaveform::parse("sin", &[0., 0.1, 1e6], 1e-9, 1e-6)?;
        b.voltage(pin, GROUND, Source::Analytic(sine));
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
        b.current(pin, GROUND, Source::Dc(current));
        let config = Config {
            method: Method::SpiceTrap,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.step(1e-6)?;
        Ok(sim.scratch.current_probe.is_some())
    };
    assert!(run(0.)?);
    assert!(!run(1e-6)?);
    Ok(())
}

#[test]
fn sine_current_probe_respects_entry_chords_and_reduced_presets() -> Result<()> {
    use crate::{AnalyticWaveform, CircuitBuilder, ReducedPreset, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(false);
    let pin = b.node("pin");
    let sine = AnalyticWaveform::parse("sin", &[0., 0.1, 1e6], 1e-9, 1e-6)?;
    b.voltage(pin, GROUND, Source::Analytic(sine));
    b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    let config = Config {
        method: Method::SpiceTrap,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    sim.step(1e-6)?;
    assert!(sim.scratch.current_probe.is_some());
    sim.config.chord_depth = 3;
    sim.step(1e-6)?;
    assert!(sim.scratch.current_probe.is_none());
    sim.config.chord_depth = 1;
    for preset in [
        ReducedPreset::Ax,
        ReducedPreset::Mx {
            reference_max_step: 1e-9,
        },
    ] {
        sim.circuit.set_reduced_preset(Some(preset));
        sim.step(1e-6)?;
        assert!(sim.scratch.current_probe.is_none());
    }
    Ok(())
}

#[test]
fn inline_bypass_checks_weak_nodes_between_tral_trials() -> Result<()> {
    use crate::{CircuitBuilder, TralConfig, GROUND};
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(true);
    b.set_newton_tolerances(1e-4, 1e-12, 1e-6)?;
    let weak = b.node("weak");
    let clock = b.node("clock");
    b.add_osdi_instance("quadratic", &[], &[], &[], &[weak, GROUND], 27.)?;
    b.resistor(clock, GROUND, 1.);
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let mut c = c.worker_clone()?;
        c.configure_tral(Some(TralConfig::default()));
        c.set_osdi_workers(workers);
        // Outside a TRAL trial the clock forces a second stamp at
        // the affine root, whose current error is below abstol.
        let bias = 2_f64.powi(-24);
        let g = 2_f64.powi(-26);
        let rhs = g * bias + bias * bias / 32. + (g + bias / 16.) * 2_f64.powi(-18);
        let (x, _) = c.stage(1., &[bias, 0.], 32768., &[rhs, 1.], &Backend::Sparse)?;
        let root = ((16. * g).powi(2) + 32. * rhs).sqrt() - 16. * g;
        assert!((x[weak.0] - root).abs() <= 1e-6);
        let stats = c.tral_stats();
        assert!(stats.latent_hits > 0 && stats.defect_wakes > 0);
        Ok((x[weak.0].to_bits(), stats))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn osdi_predictor_and_chord_follow_rc_ramp_with_diodes_and_large_batches() -> Result<()> {
    // Exercise each TRAL exclusion alone, then both with two full scatter
    // batches and a partial tail. Each pad has an independent 1 ns pole.
    for (count, esd) in [(8, true), (129, false), (129, true)] {
        let c = crate::CircuitBuilder::mock_rc_ramp(count, esd)?;
        assert!(c.pure_osdi_transient());
        assert!(!c.tral_motion_eligible());
        let pad = c.node("p0").unwrap();
        for method in [Method::Gear2, Method::TrBdf2, Method::SpiceTrap] {
            let run = |osdi_workers| -> Result<_> {
                let cfg = Config {
                    method,
                    osdi_workers,
                    backend: Backend::Sparse,
                    initial_step: 5e-12,
                    max_step: 10e-12,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
                assert_eq!(sim.bdf_predictor(), method != Method::SpiceTrap);
                let mut trace = Vec::new();
                let mut curved = false;
                while sim.time < 0.5e-9 {
                    let (s, _) = sim.step(0.5e-9)?;
                    let u = s.end / 1e-9;
                    // Two 1 kOhm arms halve the ramp. The reverse diode
                    // leakage shifts the answer by at most 500 Ohm * Is.
                    let exact = 0.005 * (u + detmath::expm1(-u));
                    let error = (sim.voltage(pad) - exact).abs();
                    assert!(error < 2e-7, "{method:?} t={} error={error:e}", s.end);
                    if let [old, recent] = &sim.controller.charge_history[..] {
                        let h = sim.time - recent.time;
                        let k = recent.time - old.time;
                        let mut pred = Vec::new();
                        if sim.quadratic_predictor([&sim.x, &recent.x, &old.x], h, h, k, &mut pred)
                        {
                            assert_eq!(sim.predict(recent, h, &mut Vec::new()), pred);
                            curved |= pred[pad.0] != 2. * sim.x[pad.0] - recent.x[pad.0];
                        }
                    }
                    trace.extend([s.end.to_bits(), sim.stats.rejected]);
                    for values in [
                        &s.stage[..],
                        &s.last,
                        sim.accepted_charge(),
                        sim.accepted_qdot(),
                    ] {
                        trace.extend(values.iter().map(|v| v.to_bits()));
                    }
                }
                assert!(curved);
                assert!(sim.circuit.newton_timing().chord_solves > 0, "{method:?}");
                Ok(trace)
            };
            assert!(run(1)? == run(20)?, "{method:?} count={count} esd={esd}");
        }
    }
    Ok(())
}

#[test]
fn reduced_parallel_endpoint_matches_serial_history_and_hash() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let drive = b.node("drive");
    b.voltage(drive, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 1.)]));
    for i in 0..8 * CHUNK_ROWS + 3 {
        let p = b.private_node();
        b.resistor(drive, p, 1000. + (i % 7) as f64);
        b.capacitor(p, GROUND, 1e-12);
    }
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            reduced_newton: true,
            method: Method::SpiceTrap,
            osdi_workers,
            initial_step: 1e-12,
            max_step: 1e-11,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let mut digest = FNV_OFFSET;
        let mut trace = Vec::new();
        for _ in 0..8 {
            let (step, _) = sim.step(1e-9)?;
            digest = hash_state(digest, sim.time, &sim.x);
            assert_eq!(sim.trajectory_digest(), Some(digest));
            trace.push(digest);
            for values in [
                &step.stage[..],
                &sim.x,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                trace.extend(values.iter().map(|x| x.to_bits()));
            }
            sim.recycle_step(step);
        }
        assert_eq!(sim.scratch.hash_worker.is_some(), osdi_workers > 1);
        Ok(trace)
    };
    assert!(run(1)? == run(6)?);
    Ok(())
}

#[test]
fn sparse_rc_history_reuses_storage_and_replays_bit_exactly() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    // Cross the parallel charge and flow chunk boundary with a partial row block.
    let nodes: Vec<_> = (0..4 * CHUNK_ROWS + 3).map(|_| b.private_node()).collect();
    for (i, &p) in nodes.iter().enumerate() {
        b.capacitor(p, GROUND, 1e-12);
        b.resistor(p, GROUND, 1000.);
        if i > 0 {
            b.resistor(p, nodes[i - 1], 10.);
            b.capacitor(p, nodes[i - 1], 0.25e-12);
        }
        if i % 64 == 0 {
            b.current(GROUND, p, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
        }
    }
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let h = 2_f64.powi(-34);
        let config = Config {
            method: Method::TrBdf2,
            backend: Backend::Sparse,
            osdi_workers,
            adaptive: false,
            initial_step: h,
            max_step: h,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        sim.advance(h)?;
        let mark = sim.snapshot()?;
        let buffer = sim.scratch.history.as_ptr();
        let advance = |sim: &mut Simulator| -> Result<_> {
            let mut trace = Vec::new();
            for end in [2. * h, 2.5 * h, 3. * h] {
                sim.scratch.history.fill(f64::NAN);
                let (step, _) = sim.step(end)?;
                assert_eq!(step.end, end);
                assert_eq!(sim.scratch.history.len(), nodes.len());
                assert_eq!(sim.scratch.history.as_ptr(), buffer);
                for field in [
                    &step.stage[..],
                    &sim.x,
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                ] {
                    assert!(field.iter().all(|v| v.is_finite()));
                    trace.extend(field.iter().map(|v| v.to_bits()));
                }
            }
            assert!(sim.voltage(nodes[0]) > 0.);
            trace.push(sim.trajectory_hash);
            Ok(trace)
        };
        let first = advance(&mut sim)?;
        sim.restore(&mark)?;
        assert!(first == advance(&mut sim)?);
        Ok(first)
    };
    assert!(run(1)? == run(20)?);
    Ok(())
}

#[test]
fn adaptive_euler_rejects_cancelling_ramp_defect() -> Result<()> {
    let c = crate::parse_netlist(
        "I1 0 out PWL(0 11 1 -3)
         R1 out 0 1
         C1 out 0 1
         .ic v(out)=0",
    )?;
    let out = c.node("out").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::BackwardEuler,
            initial_step: 1.,
            max_step: 1.,
            rtol: 1e-7,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        assert_eq!(sim.voltage(out), 0.);
        // The corrected midpoint and endpoint are 2.5 and 2 V. Simpson's
        // rule gives (11 + 4 * 1.5 - 5) / 6 = 2, hiding the entire error.
        let trial = sim
            .trial(1., Method::BackwardEuler, false, false, &[])
            .map_err(|e| e.diagnose(&sim.circuit))?;
        assert_eq!(trial.stage[out.0], 2.5);
        assert_eq!(trial.last[out.0], 2.);
        // The second half uses mean drive 0.5 A, reaching 11/6 V.
        let tol = sim.config.atol + 2. * sim.config.rtol;
        assert!((trial.error * tol - 2. * (2. - 11. / 6.)).abs() < 1e-14);
        let first = sim.step(1.)?.0;
        assert!(sim.stats.lte_rejected > 0 && first.end < 1., "{first:?}");
        sim.advance(1.)?;
        // V(t) = 25 (1 - exp(-t)) - 14 t, so V(1) = 1.803014 V.
        let exact = 11. - 25. * detmath::exp(-1.);
        let v = sim.voltage(out);
        assert!((v - exact).abs() < 1e-3, "{v}");
        Ok((first.end.to_bits(), v.to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn adaptive_euler_preserves_charge_on_asymmetric_current_ramps() -> Result<()> {
    let c = crate::parse_netlist(
        "I1 0 o PULSE(-999.7u 1000.3u 0 10n 890n 50n 1u)
         R1 o 0 1meg
         C1 o 0 5n
         .ic v(o)=0",
    )?;
    let p = c.node("o").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::BackwardEuler,
            osdi_workers,
            max_step: 500e-12,
            rtol: 1e-8,
            atol: 1e-7,
            trtol: Some(1.),
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        sim.advance(10e-6)?;
        let v = sim.x[p.0];
        // Exact piecewise RC response after ten cycles.
        assert!((v - 527.8719e-6).abs() < 0.1e-6, "{v:e}");
        Ok((v.to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn euler_ramp_preserves_fixed_steps_and_clamp_currents() -> Result<()> {
    let c = crate::parse_netlist(
        "I1 0 a PWL(0 0 1 1)
         C1 a 0 1
         I2 0 b PWL(0 0 1 1)
         C2 b 0 1
         V2 b 0 0",
    )?;
    let a = c.node("a").unwrap();
    let clamp = c.branch("v2").unwrap();
    for adaptive in [false, true] {
        let cfg = Config {
            method: Method::BackwardEuler,
            initial_step: 0.5,
            max_step: 0.5,
            adaptive,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], false)?;
        let step = sim.step(0.5)?.0;
        assert_eq!(step.end, 0.5);
        assert_eq!(step.last[a.0], if adaptive { 0.125 } else { 0.25 });
        assert_eq!(step.last[clamp.0], 0.5);
    }
    Ok(())
}

#[test]
fn resting_storage_checks_local_ramp_defect() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    for method in [Method::SpiceTrap, Method::Gear2] {
        // The voltage ramp has a small total area, but lasts 300 RC
        // time constants. Its BE current must include the load response.
        for (cap, duration, voltage_drive) in [(1e-12, 1e-9, false), (1e-17, 3e-12, true)] {
            let run = |osdi_workers| -> Result<_> {
                let mut b = CircuitBuilder::new();
                let p = b.node("p");
                b.capacitor(p, GROUND, cap);
                if voltage_drive {
                    let input = b.node("in");
                    b.voltage(input, GROUND, Source::Pwl(vec![(0., -0.), (duration, 1.)]));
                    b.resistor(input, p, 1000.);
                } else {
                    b.current(GROUND, p, Source::Pwl(vec![(0., -0.), (duration, 1e-3)]));
                }
                let cfg = Config {
                    method,
                    osdi_workers,
                    initial_step: duration,
                    max_step: duration,
                    ..Default::default()
                };
                let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
                let step = sim.step(duration)?.0;
                let h = step.end;
                let current = sim.accepted_qdot()[p.0];
                let q = sim.accepted_charge()[p.0];
                let error = (q - 0.5 * h * current).abs();
                let tol = (cap * sim.config.atol + sim.config.rtol * q.abs())
                    .max(h * (sim.circuit.flow_atol(p.0) + sim.config.rtol * current));
                assert!(
                    error <= tol / 0.9_f64.powi(2),
                    "{method:?} h={h:e} error={error:e} tol={tol:e}"
                );
                assert!(sim.stats.lte_rejected > 0);
                Ok((h.to_bits(), q.to_bits(), sim.trajectory_hash))
            };
            assert_eq!(run(1)?, run(20)?);
        }
    }
    Ok(())
}

#[test]
fn unrelated_ramp_preserves_grounded_and_mixed_startup_decay() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    for (mixed, device) in [(false, false), (true, false), (false, true)] {
        let run = |osdi_workers, ramp| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let spare = b.node("spare");
            b.voltage(spare, GROUND, Source::Pwl(vec![(0., 0.), (1., ramp)]));
            b.resistor(a, GROUND, 1e3);
            b.ic(a, 1.);
            let stop = if mixed {
                // In antisymmetric mode the bridge contributes twice its
                // capacitance to each terminal, giving the same 1 us RC.
                let n = b.node("n");
                b.ic(n, -1.);
                b.resistor(n, GROUND, 1e3);
                b.capacitor(a, GROUND, 0.5e-9);
                b.capacitor(n, GROUND, 0.5e-9);
                b.capacitor(a, n, 0.25e-9);
                5e-6
            } else if device {
                b.nonlinear_capacitor(crate::NonlinearCapacitor::new(a, GROUND, 1e-9, 1e-10));
                5e-6
            } else {
                b.capacitor(a, GROUND, 1e-9);
                20e-6
            };
            let config = Config {
                method: Method::SpiceTrap,
                initial_step: stop,
                max_step: stop,
                rtol: 1e-8,
                atol: 1e-12,
                adaptive: true,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
            // The initial RC estimate can now avoid a rejected step.
            // Probe the coarse proposal directly to exercise the LTE
            // check even when the controller never attempts it.
            let coarse = sim
                .trial(stop, Method::SpiceTrap, false, true, &[])
                .map_err(|e| e.diagnose(&sim.circuit))?;
            assert!(coarse.lte_failure.is_some());
            sim.advance(stop)?;
            if mixed || device {
                assert!(sim.stats.lte_rejected > 0);
            }
            let v = sim.voltage(a);
            // Integrating (1 + 0.3 V²) dV/V for the nonlinear device
            // adds 0.15 (V² - 1) to the linear log-voltage decay.
            let correction = if device { 0.15 * (v * v - 1.) } else { 0. };
            let expected = detmath::exp(-stop / 1e-6 - correction);
            assert!((v - expected).abs() < 1e-10 + expected * 2e-4, "{v:e}");
            Ok((sim.trajectory_hash, v.to_bits()))
        };
        let ramp = run(1, 1.)?;
        assert_eq!(ramp, run(20, 1.)?);
        assert_eq!(ramp.1, run(1, 0.)?.1);
    }
    Ok(())
}

#[test]
fn floating_capacitor_startup_resolves_decay_during_unrelated_ramp() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let [a, n, spare] = ["a", "b", "spare"].map(|name| b.node(name));
    b.voltage(spare, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
    b.capacitor(a, n, 1e-9);
    for (node, v) in [(a, 0.5), (n, -0.5)] {
        b.resistor(node, GROUND, 1e3);
        b.ic(node, v);
    }
    let c = b.build()?;
    let stop = 20e-6;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::SpiceTrap,
            initial_step: stop,
            max_step: stop,
            rtol: 1e-8,
            atol: 1e-12,
            adaptive: true,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
        sim.advance(stop)?;
        assert!(sim.stats.lte_rejected > 0);
        let v = sim.voltage(a) - sim.voltage(n);
        // The two 1 kOhm resistors discharge 1 nF in ten time constants.
        assert!((v - detmath::exp(-10.)).abs() < 2e-8, "{v:e}");
        Ok((sim.trajectory_hash, v.to_bits()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn floating_kcl_retains_small_external_injection() -> Result<()> {
    check_floating_injections([0, 1, 2], false)
}

#[test]
fn floating_kcl_retains_sub_ulp_injection_on_same_node() -> Result<()> {
    check_floating_injections([0, 0, 1], false)
}

#[test]
fn differentiated_jump_retains_sub_ulp_floating_injection() -> Result<()> {
    check_floating_injections([0, 0, 1], true)
}

fn check_floating_injections(destinations: [usize; 3], differentiated: bool) -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let nodes = ["a", "b", "c"].map(|name| b.node(name));
    let r = 2_f64.powi(55);
    let h = 2_f64.powi(-30);
    let injections = [1., 1. / r, -1.];
    for node in nodes {
        b.resistor(node, GROUND, r);
    }
    for (index, i) in destinations.into_iter().zip(injections) {
        b.current(GROUND, nodes[index], Source::Dc(i));
    }
    if differentiated {
        // The forced current leaves the feed voltage free until KCL
        // is differentiated. This must not affect the capacitor island.
        let feed = b.node("feed");
        b.current(feed, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
        b.inductor(feed, GROUND, 1.);
    }
    for pair in nodes.windows(2) {
        b.capacitor(pair[0], pair[1], h);
    }
    let c = b.build()?;
    let mut history = [0.; 3];
    c.project_floating_history(&mut history, &injections);
    assert_eq!(history[0], 1. / r);
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            osdi_workers,
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
        let mut bits = vec![];
        for t in [0., h] {
            sim.advance(t)?;
            let x = nodes.map(|n| sim.voltage(n));
            assert!((x.iter().sum::<f64>() - 1.).abs() < 1e-12, "{t} {x:?}");
            bits.extend(x.map(f64::to_bits));
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn charge_knee_avoids_sub_resolution_steps_from_a_pre_knot_bias() -> Result<()> {
    use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    b.current(GROUND, a, Source::Dc(1e-3));
    b.device(Box::new(TabulatedPassive::capacitor(
        [a, GROUND],
        300.,
        &[0., 0.5, 1.],
        &[300.],
        &[0., 0.5e-9, 1.5e-9],
    )?));
    // The exact crossing is only 1e-19 s away.
    b.ic(a, 0.5 - 1e-13);
    let c = b.build()?;
    for method in [Method::SpiceTrap, Method::Gear2] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                initial_step: 1e-8,
                max_step: 1e-8,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
            let q = sim.accepted.q[a.0];
            let minimum = 2048. * f64::EPSILON * q.abs() / c.flow_atol(a.0);
            let knee = sim.step(1e-8)?.0;
            assert!(knee.end >= minimum, "{}", knee.end);
            assert!(knee.last[a.0] > 0.5);
            assert_eq!(sim.step(1e-8)?.0.method, Method::BackwardEuler);
            sim.advance(1e-8)?;
            assert!((sim.voltage(a) - 0.505).abs() < 1e-12);
            Ok((knee.end.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn table_knee_projects_outgoing_current_in_both_directions() -> Result<()> {
    check_table_knee(vec![(0., 0.), (1e-6, 1.)], -1e-3, -3e-3)?;
    check_table_knee(vec![(0., 1.), (1e-6, 0.)], 3e-3, 1e-3)
}

#[test]
fn table_knee_projects_outgoing_current_at_a_reversal() -> Result<()> {
    // Both ramps stay on the same side of the knot.
    check_table_knee(vec![(0., 0.), (0.5e-6, 0.5), (1e-6, 0.)], -1e-3, 1e-3)?;
    check_table_knee(vec![(0., 1.), (0.5e-6, 0.5), (1e-6, 1.)], 3e-3, -3e-3)
}

fn check_table_knee(pwl: Vec<(f64, f64)>, incoming: f64, outgoing: f64) -> Result<()> {
    use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};
    for method in [Method::SpiceTrap, Method::Gear2] {
        let run = |osdi_workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let branch = b.voltage(a, GROUND, Source::Pwl(pwl.clone()));
            b.device(Box::new(TabulatedPassive::capacitor(
                [a, GROUND],
                300.,
                &[0., 0.5, 1.],
                &[300.],
                &[0., 0.5e-9, 2e-9],
            )?));
            let mut sim = Simulator::new(
                b.build()?,
                Config {
                    method,
                    osdi_workers,
                    initial_step: 1e-7,
                    max_step: 1e-7,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let mut step = sim.step(1e-6)?.0;
            while step.end < 0.5e-6 - 1e-19 {
                step = sim.step(1e-6)?.0;
            }
            assert!((step.end - 0.5e-6).abs() < 1e-19, "{method:?} {}", step.end);
            assert!((step.last[branch.0] - incoming).abs() < 1e-14);
            assert!((sim.accepted_charge()[a.0] - 0.5e-9).abs() < 1e-21);
            let current = sim.x[branch.0];
            assert!(
                (current - outgoing).abs() < 1e-14,
                "{method:?} {pwl:?} {current}"
            );
            assert!((sim.accepted_qdot()[a.0] + outgoing).abs() < 1e-14);
            let next = sim.step(1e-6)?.0;
            assert_eq!(next.method, Method::BackwardEuler);
            assert_eq!(next.first[branch.0].to_bits(), current.to_bits());
            Ok((current.to_bits(), step.end.to_bits(), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn spice_trap_lands_on_current_driven_charge_knee() -> Result<()> {
    check_charge_knee(Method::SpiceTrap, false)
}

#[test]
fn coupled_charge_skips_linear_plates_but_tracks_device_motion() -> Result<()> {
    use crate::{CircuitBuilder, NonlinearCapacitor};
    let mut b = CircuitBuilder::new();
    let [p, n, a, z] = ["p", "n", "a", "z"].map(|name| b.node(name));
    b.capacitor(p, n, 1e-9);
    b.nonlinear_capacitor(NonlinearCapacitor::new(a, z, 1e-9, 1e-10));
    let c = b.build()?;
    let first = c.initial();
    let mut last = first.clone();
    last[n.0] = 1.;
    last[z.0] = 1.;
    assert!(c.differential(p.0));
    // Both storage laws feed through only from the moving opposite plate.
    assert!(!c.device_storage(p.0));
    assert!(c.coupled_charge(p.0, &first, &last));
    assert!(!c.coupled_charge(n.0, &first, &last));
    assert!(c.coupled_charge(a.0, &first, &last));
    assert!(!c.coupled_charge(z.0, &first, &last));
    Ok(())
}

#[test]
fn flat_charge_knee_keeps_independent_storage_lte() -> Result<()> {
    check_flat_knee_lte(Method::BackwardEuler, ImpulseReference::None)
}

#[test]
fn trap_restart_at_flat_charge_knee_keeps_independent_storage_lte() -> Result<()> {
    check_flat_knee_lte(Method::SpiceTrap, ImpulseReference::None)
}

#[test]
fn coincident_voltage_impulse_keeps_independent_storage_lte() -> Result<()> {
    check_flat_knee_lte(Method::BackwardEuler, ImpulseReference::Ground)
}

#[test]
fn voltage_impulse_on_shared_ramp_keeps_independent_storage_lte() -> Result<()> {
    check_flat_knee_lte(Method::BackwardEuler, ImpulseReference::Ramp)?;
    check_flat_knee_lte(Method::BackwardEuler, ImpulseReference::RampJumper)
}

enum ImpulseReference {
    None,
    Ground,
    Ramp,
    RampJumper,
}

fn check_flat_knee_lte(method: Method, impulse: ImpulseReference) -> Result<()> {
    use crate::{CircuitBuilder, NonlinearCapacitor, Source, TabulatedPassive, GROUND};
    let run = |osdi_workers| -> Result<_> {
        // The entire trial fits inside the isolation window. Its tiny
        // driven plateau is already resolved, but the independent RC
        // discharge needs LTE cutbacks even on this first Euler step.
        let h = 1e-9;
        let mut b = CircuitBuilder::new();
        let a = b.node("plate");
        let corner = 1e-13;
        let drive = if method == Method::SpiceTrap {
            // Restart just below the knee. The outgoing ramp is long
            // enough that its duration does not cap the trial below h.
            vec![
                (0., 0.49975),
                (corner, 0.49975),
                (corner + 4000. * h, 1.49975),
            ]
        } else {
            vec![(0., 0.), (2. * h, 2.)]
        };
        b.voltage(a, GROUND, Source::Pwl(drive.clone()));
        b.device(Box::new(TabulatedPassive::capacitor(
            [a, GROUND],
            300.,
            &[0., 0.5, 1.],
            &[300.],
            &[0., 1e-24, 1e-24],
        )?));

        if method == Method::SpiceTrap {
            // Both ramps land at 0.5 V. The later table has two nonzero
            // slopes and must not cancel isolation of the first knee.
            let other = b.node("other");
            b.voltage(other, GROUND, Source::Pwl(drive));
            b.device(Box::new(TabulatedPassive::capacitor(
                [other, GROUND],
                300.,
                &[0., 0.5, 1.],
                &[300.],
                &[0., 1e-24, 3e-24],
            )?));
        }
        // A shared ideal ramp moves both circuits in common mode.
        let reference = match impulse {
            ImpulseReference::Ramp => a,
            ImpulseReference::RampJumper => {
                let rail = b.node("rail");
                b.spice_resistor(a, rail, 0.);
                rail
            }
            _ => GROUND,
        };
        let stepped = if !matches!(impulse, ImpulseReference::None) {
            // Step the behavioral KVL offset at the flat knee. Only this
            // branch supplies the impulse to its load.
            let out = b.node("out");
            let row = b.dependent_voltage("bstep", out, reference)?;
            b.stepped_voltage(row)?;
            b.smooth_current(GROUND, row, move |t| (f64::from(t >= 0.5 * h), 0.));
            b.capacitor(out, GROUND, 1e-12);
            Some(out)
        } else {
            None
        };

        let x = b.node("smooth");
        b.resistor(x, reference, 1e3);
        b.nonlinear_capacitor(NonlinearCapacitor::new(x, reference, 1e-12, 1e-12));
        b.ic(x, 1.);
        let config = Config {
            method,
            initial_step: h,
            min_step: 1e-18,
            max_step: 2e-3,
            rtol: 1e-6,
            osdi_workers,
            adaptive: true,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
        if method == Method::SpiceTrap {
            while sim.time < corner {
                sim.step(corner)?;
            }
            assert!(sim.circuit.is_corner(sim.time));
            sim.restart_step_proposal();
        }
        let start = sim.voltage(x) - sim.voltage(reference);
        let end = sim.time + h;
        let mut integrated = 0.;
        while sim.time < end {
            let step = sim.step(end)?.0;
            let i = |u| (step.node_at(x, u) - step.node_at(reference, u)) / 1e3;
            integrated += (step.end - step.start) * (i(0.) + 4. * i(0.5) + i(1.)) / 6.;
        }
        let v = sim.voltage(x) - sim.voltage(reference);
        let released = 1e-12 * (start + start.powi(3) - v - v.powi(3));
        // Integrate the resistor current independently of the endpoint
        // charge. First-order Euler at rtol=1e-6 should agree to 0.1%.
        assert!(
            (integrated - released).abs() < 1e-3 * released,
            "{integrated:e} vs {released:e}"
        );
        if let Some(out) = stepped {
            assert_eq!(sim.voltage(out) - sim.voltage(reference), 1.);
            assert!(sim.stats.lte_rejected > 0);
        }
        Ok((
            sim.trajectory_hash,
            integrated.to_bits(),
            released.to_bits(),
        ))
    };
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}

#[test]
fn unrelated_storage_does_not_mask_charge_knee() -> Result<()> {
    for method in [Method::SpiceTrap, Method::Gear2] {
        check_charge_knee(method, true)?;
    }
    Ok(())
}

fn check_charge_knee(method: Method, extra_cap: bool) -> Result<()> {
    use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    b.current(GROUND, a, Source::Dc(1e-3));
    b.device(Box::new(TabulatedPassive::capacitor(
        [a, GROUND],
        300.,
        &[0., 0.5, 1.],
        &[300.],
        &[0., 0.5e-9, 50.5e-9],
    )?));
    if extra_cap {
        let rail = b.node("rail");
        b.voltage(rail, GROUND, Source::Dc(1.));
        b.capacitor(rail, GROUND, 10e-6);
        b.ic(rail, 1.);
    }
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method,
            osdi_workers,
            initial_step: 1e-6,
            max_step: 1e-6,
            adaptive: true,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], false)?;
        let knee = sim.step(1e-6)?.0;
        assert!((knee.end - 0.5e-6).abs() < 1e-18, "{}", knee.end);
        assert!((knee.last[a.0] - 0.5).abs() < 1e-12);
        assert_eq!(sim.step(1e-6)?.0.method, Method::BackwardEuler);
        sim.advance(1e-6)?;
        assert!((sim.voltage(a) - 0.505).abs() < 1e-12);
        Ok((knee.end.to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn floating_capacitor_history_preserves_dc_common_mode() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let nodes = ["a", "b", "c"].map(|name| b.node(name));
    let dc = [1., 0., 0.1];
    let r = 2_f64.powi(30);
    for (node, v) in nodes.into_iter().zip(dc) {
        b.resistor(node, GROUND, r);
        b.current(GROUND, node, Source::Dc(v / r));
    }
    for pair in nodes.windows(2) {
        b.capacitor(pair[0], pair[1], 2_f64.powi(-20));
    }
    let c = b.build()?;
    let h = 2_f64.powi(-40);
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            osdi_workers,
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        assert_eq!(nodes.map(|n| sim.voltage(n)), dc);
        sim.advance(h)?;
        assert_eq!(sim.stats.accepted, 1);
        let x = nodes.map(|n| sim.voltage(n));
        for (v, expected) in x.into_iter().zip(dc) {
            assert!((v - expected).abs() < 1e-12, "{x:?}");
        }
        Ok(x.map(f64::to_bits))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn floating_kcl_keeps_external_noise_current_once() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};
    let h = 2_f64.powi(-30);
    // Both circuits draw the same noise samples. The capacitor can
    // change differential voltage but cannot change the sum.
    let run = |method, noise_fmax, cap, osdi_workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        let z = b.node("z");
        b.resistor(a, GROUND, 1024.);
        b.resistor(z, GROUND, 1024.);
        if cap {
            b.capacitor(a, z, 1e-9);
        }
        let config = Config {
            method,
            noise_fmax,
            white_noise_seed: Some(173),
            osdi_workers,
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        sim.advance(h)?;
        Ok(sim.voltage(a) + sim.voltage(z))
    };
    for (method, clock) in [
        (Method::SpiceTrap, None),
        (Method::Trapezoidal, Some(0.25 / h)),
    ] {
        let expected = run(method, clock, false, 1)?;
        assert_ne!(expected, 0.);
        let actual = run(method, clock, true, 1)?;
        assert!(
            (actual - expected).abs() < 1e-12 * expected.abs(),
            "{actual} vs {expected}"
        );
        assert_eq!(actual.to_bits(), run(method, clock, true, 20)?.to_bits());
    }
    Ok(())
}

fn switched_buffer(release: bool, osdi_workers: usize) -> Result<(Simulator, Node)> {
    use crate::{CircuitBuilder, Source, Switch, GROUND};
    let mut b = CircuitBuilder::new();
    let [rail, gate, input, out] = ["rail", "gate", "input", "out"].map(|s| b.node(s));
    b.voltage(rail, GROUND, Source::Dc(1.));
    if release {
        b.resistor(gate, GROUND, 1e3);
        b.spice_ic(gate, 1.);
    } else {
        b.voltage(gate, GROUND, Source::Dc(0.5));
    }
    b.switch(Switch {
        p: rail,
        n: input,
        control: Some((gate, GROUND)),
        ron: 1.,
        roff: 1e6,
        threshold: 0.5,
        hysteresis: 0.,
        on: false,
    });
    b.resistor(input, GROUND, 1e3);
    b.vcvs(out, GROUND, input, GROUND, 1.);
    b.capacitor(out, GROUND, 1e-10);
    let config = Config {
        osdi_workers,
        ..Default::default()
    };
    Ok((Simulator::new(b.build()?, config, vec![], true)?, out))
}

#[test]
fn issue_2378_jump_after_contact_edit_projects_only_owned_charge() -> Result<()> {
    let c = crate::parse_netlist(
        "Vrail rail 0 1\nVgate gate 0 0.5\nS1 rail input gate 0 1 1meg 0.5 0\n\
         R1 input 0 1k\nVbias bias 0 2\nE1 out bias input 0 1\nC1 out 0 1u",
    )?;
    let out = c.node("out").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        let mut external = sim.jump_seed()?;
        external.q_minus = external.q_minus.to_vec().into();
        sim.circuit.switch_mut(0).on = true;
        assert!(sim.jump_from(&external).is_err());
        assert!(!sim.accepted.circuit.switches[0].on);
        sim.jump()?;
        assert!(sim.accepted.circuit.switches[0].on);
        assert!((sim.voltage(out) - (2. + 1000. / 1001.)).abs() < 1e-12);
        let book = sim.source_charge_ledger();
        assert_eq!(book.steps, 0);
        let charge = book.get("Vbias").unwrap().charge;
        assert!((charge - 1e-6 * 999. / 1001.).abs() < 1e-18, "{charge}");
        assert!((charge - book.stored_change()).abs() < 1e-18);
        let state = sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        Ok((state, charge.to_bits()))
    };
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}

#[test]
fn issue_2378_left_endpoint_supplies_buffer_impulse_once() -> Result<()> {
    let c = crate::parse_netlist(
        "Vrail rail 0 1\nVgate gate 0 PWL(0 0.5 1 1)\nS1 rail input gate 0 1 1meg 0.5 0\n\
         R1 input 0 1k\nVbias bias 0 2\nE1 out bias input 0 1\nC1 out 0 1u",
    )?;
    let out = c.node("out").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 0.25,
            max_step: 0.25,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        assert!(!sim.circuit.switches[0].on);
        let mut prefix = sim.source_charge_ledger().clone();
        let (_, window) = sim.record_source_window(|sim| {
            // The ramp starts at threshold. Vbias alone supplies C * delta V.
            for step in 1..=2 {
                sim.step(0.5)?;
                assert!(sim.circuit.switches[0].on);
                assert!((sim.voltage(out) - (2. + 1000. / 1001.)).abs() < 1e-12);
                let book = sim.source_charge_ledger();
                assert_eq!(book.steps, step);
                assert!(!book.unresolved_impulse);
                let charge = book.get("Vbias").unwrap().charge;
                assert!((charge - 1e-6 * 999. / 1001.).abs() < 1e-18, "{charge}");
                assert!((charge - book.stored_change()).abs() < 1e-18);
            }
            Ok(())
        })?;
        window.append(&mut prefix);
        assert_eq!(prefix.sources, sim.source_charge_ledger().sources);
        assert_eq!(prefix.steps, 2);
        Ok(prefix.get("Vbias").unwrap().charge.to_bits())
    };
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}

#[test]
fn issue_2378_left_endpoint_switch_projects_buffer_charge() -> Result<()> {
    let run = |workers| -> Result<_> {
        let (mut sim, out) = switched_buffer(false, workers)?;
        assert!(!sim.circuit.switches[0].on);
        sim.commit_left(
            None,
            &[0],
            &mut CrossingReport::All.batch(),
            &mut Default::default(),
        )?;
        assert!(sim.circuit.switches[0].on);
        assert!((sim.voltage(out) - 1000. / 1001.).abs() < 1e-12);
        Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
    };
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}

#[test]
fn issue_2378_switch_during_ic_release_projects_only_owned_charge() -> Result<()> {
    let run = |workers| -> Result<_> {
        let (mut sim, out) = switched_buffer(true, workers)?;
        assert!(sim.circuit.switches[0].on);
        // An explicitly supplied target stays strict even if its values
        // match the accepted charge. The rejected jump must roll back.
        let mut seed = sim.jump_seed()?;
        seed.q_minus = seed.q_minus.to_vec().into();
        assert!(sim.jump_from(&seed).is_err());
        assert!(sim.circuit.switches[0].on);
        sim.commit_left(
            None,
            &[],
            &mut CrossingReport::All.batch(),
            &mut Default::default(),
        )?;
        assert!(!sim.circuit.switches[0].on);
        assert!((sim.voltage(out) - 1. / 1001.).abs() < 1e-12);
        Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
    };
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}

#[test]
fn ic_release_settles_controlled_switch_before_dense_step() -> Result<()> {
    let deck = crate::parse_spice_str(
        "clamp release
Vin in 0 1
Rg g 0 1k
S1 in out g 0 sw
.model sw SW(Ron=1 Roff=1meg Vt=0.5 Vh=0)
Rload out 0 1k
.ic v(g)=1
.tran 1n 1n",
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    let gate = c.node("g").unwrap();
    let out = c.node("out").unwrap();
    for adaptive in [false, true] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method: Method::SpiceTrap,
                adaptive,
                osdi_workers,
                initial_step: 1e-9,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            assert_eq!(sim.voltage(gate), 1.);
            assert!((sim.voltage(out) - 1000. / 1001.).abs() < 1e-12);
            let step = sim.step(1e-9)?.0;
            for x in [&step.first[..], &step.stage, &step.last] {
                assert!(x[gate.0].abs() < 1e-12);
                assert!((x[out.0] - 1. / 1001.).abs() < 1e-12, "{x:?}");
            }
            assert!(!sim.circuit.switches[0].on);
            Ok((sim.trajectory_hash, step.first[out.0].to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

fn switched_discharge(min_step: f64, osdi_workers: usize) -> Result<(Simulator, Node)> {
    use crate::{CircuitBuilder, Switch, GROUND};
    let mut b = CircuitBuilder::new();
    let node = b.node("cap");
    b.ic(node, 1.);
    b.capacitor(node, GROUND, 1e-12);
    let sw = b.switch(Switch {
        p: node,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 1e12,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let config = Config {
        method: Method::SpiceTrap,
        min_step,
        initial_step: 1e-9,
        max_step: 1e-9,
        osdi_workers,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
    sim.advance(1e-9)?;
    sim.circuit.switch_mut(sw).on = true;
    sim.jump()?;
    Ok((sim, node))
}

#[test]
fn ideal_branch_switch_transfers_only_the_released_charge_at_floor() -> Result<()> {
    let run = |osdi_workers| -> Result<_> {
        let c = crate::parse_netlist(
            "Vctl ctl 0 PWL(0 0 1n 1)
R1 ctl cap 1k
C1 cap 0 1p
S1 cap 0 ctl 0 0 1meg 0.5 0
.options switch=branch, klu",
        )?;
        let cap = c.node("cap").unwrap();
        let ctl = c.node("ctl").unwrap();
        let branch = c.branch("s1").unwrap();
        let config = Config {
            method: Method::SpiceTrap,
            max_step: 1e-11,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        while !sim.circuit.switches[0].on {
            sim.step(2e-9)?;
        }
        let jump = sim.voltage(branch);
        let step = sim.step(2e-9)?.0;
        assert!(jump > 1e10);
        assert_eq!(step.method, Method::BackwardEuler);
        let out = |u| step.node_at(branch, u) + (step.node_at(cap, u) - step.node_at(ctl, u)) / 1e3;
        let integrated = (step.end - step.start) * (out(0.) + 4. * out(0.5) + out(1.)) / 6.;
        let released = 1e-12 * (step.first[cap.0] - step.last[cap.0]);
        assert!(released > 1e-13);
        assert!((integrated - released).abs() < 1e-10 * released);
        sim.advance(2e-9)?;
        assert!((sim.voltage(branch) - 1e-3).abs() < 1e-8);
        Ok((sim.trajectory_hash, jump.to_bits(), integrated.to_bits()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn switched_discharge_rejects_unresolved_euler_chord_at_floor() -> Result<()> {
    let run = |workers| -> Result<_> {
        let (mut sim, node) = switched_discharge(4e-12, workers)?;
        let state = |s: &Simulator| {
            (
                s.time.to_bits(),
                s.voltage(node).to_bits(),
                s.stats.accepted,
                s.trajectory_hash,
            )
        };
        let before = state(&sim);
        // Trap would reverse the current. Euler ends at 0.2 V, but its
        // chord carries 2.4 pC while the capacitor releases only 0.8 pC.
        let err = sim.step(2e-9).unwrap_err().to_string();
        assert!(err.contains("LTE tolerance at minimum"), "{err}");
        assert_eq!(state(&sim), before);
        Ok((err, before))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn rejected_stages_reuse_solution_and_residual_buffers() -> Result<()> {
    for backend in [Backend::Auto, Backend::Sparse] {
        let (mut sim, _) = switched_discharge(1e-21, 1)?;
        sim.config.backend = backend;
        sim.config.method = Method::TrBdf2;
        // Oversized, poisoned buffers distinguish reuse from a fresh
        // allocation and catch reads of the previous attempt's values.
        let stage = vec![f64::NAN; 37];
        let last = vec![f64::NAN; 41];
        sim.scratch.residual.r = vec![f64::NAN; 43];
        let buffers = [
            stage.as_ptr(),
            last.as_ptr(),
            sim.scratch.residual.r.as_ptr(),
        ];
        sim.scratch
            .recycle_trial(&sim.circuit, &sim.config, stage, last);
        for h in [1e-9, 1e-10, 1e-11] {
            let trial = sim
                .trial(sim.time + h, Method::TrBdf2, false, true, &[])
                .map_err(|e| e.cause)?;
            assert!(trial.lte_failure.is_some());
            let residual = &sim.scratch.residual.r;
            assert_eq!(
                [trial.stage.as_ptr(), trial.last.as_ptr(), residual.as_ptr()],
                buffers
            );
            assert!(trial.stage.capacity() >= 37 && trial.last.capacity() >= 41);
            assert!(residual.capacity() >= 43);
            for values in [&trial.stage, &trial.last, residual] {
                assert_eq!(values.len(), sim.x.len());
                assert!(values.iter().all(|v| v.is_finite()));
            }
            sim.scratch
                .recycle_trial(&sim.circuit, &sim.config, trial.stage, trial.last);
        }
        let (accepted, _) = sim.step(2e-9)?;
        assert!(sim.stats.lte_rejected >= 2);
        assert_eq!(accepted.stage.as_ptr(), buffers[0]);
        assert!(accepted.stage.capacity() >= 37);
        assert_eq!(sim.scratch.residual.r.as_ptr(), buffers[2]);
    }
    Ok(())
}

#[test]
fn stiff_switch_parallel_retries_replay_bit_exactly() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};
    let mut b = CircuitBuilder::new();
    // Put the fast pole in the partial LTE chunk.
    let slow: Vec<_> = (0..CHUNK_ROWS).map(|_| b.private_node()).collect();
    let cap = b.node("cap");
    for p in slow {
        b.resistor(p, cap, 1e6);
        b.capacitor(p, GROUND, 1e-3);
        b.ic(p, 1.);
    }
    check_switch_retries(b, cap, Method::TrBdf2, 0xb77f_09a2_dcb2_acb6)
}

#[test]
fn osdi_limit_prev_state_after_breakpoint_rejection() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_model("limit_history")?;
    b.set_osdi_bypass(false);
    let pin = b.node("pin");
    b.voltage(
        pin,
        GROUND,
        Source::Pwl(vec![(0., 0.125), (2., 0.4), (4., 1.)]),
    );
    for _ in 0..128 {
        b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 27.)?;
    }
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            adaptive: false,
            ..switch_config(Method::SpiceTrap, 1., osdi_workers)
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        let mut trace = Vec::new();
        let mut step = |sim: &mut Simulator, end, voltage| -> Result<()> {
            let previous = sim.voltage(pin);
            assert_eq!(sim.accepted_osdi_states(0).unwrap()[0], previous);
            let (step, _) = sim.step(4.)?;
            assert_eq!(step.end, end);
            assert_eq!(sim.voltage(pin), voltage);
            // The last two slots are recorded by the device at its first
            // $limit call, before Newton can advance the limiter again.
            for (_, image) in sim.accepted.native.as_ref().unwrap().iter() {
                let state = image.state_values();
                assert_eq!(state, [voltage, end, previous]);
                trace.extend(state.iter().map(|v| v.to_bits()));
            }
            Ok(())
        };
        step(&mut sim, 1., 0.2625)?;
        step(&mut sim, 2., 0.4)?;
        assert!(sim.circuit.is_corner(sim.time));
        assert_eq!(sim.stats.rejected, 0);
        // The t=3 trial writes 0.7 V and reports its incoming 0.4 V as a
        // 0.4 s bound. Halving the proposed step would land at 2.5 s.
        step(&mut sim, 2.4, 0.52)?;
        assert_eq!(sim.stats.rejection_reasons.bound_step, 1);
        step(&mut sim, 3.4, 0.4 + 1.4 * 0.3)?;
        assert_eq!(sim.stats.rejected, 1);
        Ok((trace, sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn rejected_limiter_image_reuses_both_slots_and_preserves_pinned_state() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_model("limiter")?;
    let pin = b.node("pin");
    b.voltage(pin, GROUND, Source::Pwl(vec![(0., 0.), (8., 0.001)]));
    b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
    let config = Config {
        method: Method::SpiceTrap,
        adaptive: false,
        initial_step: 1.,
        max_step: 1.,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    assert!(sim.circuit.pure_osdi_transient());
    sim.step(8.)?;
    let mark = sim.snapshot()?;
    let state = |s: &Simulator| s.accepted_osdi_states(0).unwrap()[0].to_bits();
    let pinned = state(&sim);
    sim.step(8.)?;
    let accepted = state(&sim);
    assert_ne!(pinned, accepted);
    let slots = |image: &NativeImage| (image.as_ptr(), image[0].1.state_values().as_ptr());
    let original = slots(sim.accepted.native.as_ref().unwrap());
    {
        let transaction = sim.circuit.native_transaction().unwrap();
        let _guard = transaction.lock().unwrap();
        let mut rejected = None;
        for end in [3., 2.5, 2.25] {
            sim.trial(end, Method::SpiceTrap, false, false, &[])
                .map_err(|e| e.diagnose(&sim.circuit))?;
            let trial = slots(sim.scratch.endpoint.native.as_ref().unwrap());
            assert_eq!(*rejected.get_or_insert(trial), trial);
            let discarded = sim.scratch.endpoint.native.take().is_some();
            sim.restore_retry(discarded)?;
            assert_eq!(slots(sim.accepted.native.as_ref().unwrap()), original);
            assert_eq!(state(&sim), accepted);
        }
    }
    sim.restore(&mark)?;
    assert_eq!(state(&sim), pinned);
    sim.step(8.)?;
    assert_eq!(state(&sim), accepted);
    Ok(())
}

#[test]
fn stiff_switch_stateful_retries_replay_bit_exactly() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(crate::mock_fixture::mock_mos())? };
    let gate = b.node("gate");
    let drain = b.node("drain");
    b.ic(drain, 0.1);
    b.resistor(drain, GROUND, 10.);
    b.add_osdi_instance(
        "mos4",
        &[],
        &[],
        &[("rd".into(), 0.), ("stateful_mode".into(), 1.)],
        &[drain, gate, GROUND, GROUND],
        27.,
    )?;
    check_switch_retries(b, gate, Method::BackwardEuler, 0xa147_3cd8_8f2a_390f)
}

fn check_switch_retries(
    mut b: crate::CircuitBuilder,
    cap: Node,
    method: Method,
    expected_hash: u64,
) -> Result<()> {
    use crate::{Switch, GROUND};
    b.ic(cap, 1.);
    b.capacitor(cap, GROUND, 1e-3);
    let sw = b.switch(Switch {
        p: cap,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 1e12,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method,
            osdi_workers,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], false)?;
        sim.circuit.switch_mut(sw).on = true;
        sim.jump()?;
        let mark = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::new();
            for i in 0..6 {
                let (step, _) = sim.step(1.)?;
                if i == 0 {
                    assert!(sim.stats.lte_rejected >= 2);
                }
                bits.extend([
                    step.end.to_bits(),
                    sim.stats.rejected,
                    sim.scratch.accepted_lte.to_bits(),
                    sim.controller.next_h.to_bits(),
                ]);
                for field in [
                    &step.stage[..],
                    &step.last,
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                    sim.accepted_osdi_states(0).unwrap_or_default(),
                ] {
                    bits.extend(field.iter().map(|x| x.to_bits()));
                }
            }
            // Digest of accepted times and MNA states before buffer reuse.
            assert_eq!(sim.trajectory_hash, expected_hash);
            Ok(bits)
        };
        let original = trace(&mut sim)?;
        sim.restore(&mark)?;
        assert!(original == trace(&mut sim)?);
        Ok(original)
    };
    assert!(run(1)? == run(20)?);
    Ok(())
}

#[test]
fn rejected_chord_reuses_storage_and_replays_from_immutable_marks() -> Result<()> {
    let run = |workers| -> Result<_> {
        let (mut sim, _) = switched_discharge(2e-12, workers)?;
        let before = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            // Excess capacity distinguishes actual reuse from a fresh
            // vector that happened to receive the same allocator address.
            sim.scratch.chord = vec![f64::NAN; 37];
            let ptr = sim.scratch.chord.as_ptr();
            let (step, _) = sim.step(2e-9)?;
            assert!(sim.stats.lte_rejected > before.stats.lte_rejected);
            assert_eq!(step.stage.as_ptr(), ptr);
            assert!(step.stage.capacity() >= 37);
            assert_eq!(step.stage.len(), step.last.len());
            assert!(step.stage.iter().all(|x| x.is_finite()));
            assert_eq!(sim.scratch.chord.capacity(), 0);

            let mark = sim.snapshot()?;
            assert!(Arc::ptr_eq(&mark.q, mark.truncation.as_ref().unwrap()));
            let mut bits = vec![
                step.end.to_bits(),
                sim.controller.next_h.to_bits(),
                sim.stats.rejected,
                sim.trajectory_hash,
            ];
            for field in [&step.stage[..], &mark.x, &mark.q, &mark.qdot] {
                bits.extend(field.iter().map(|v| v.to_bits()));
            }
            let cp = sim.checkpoint(&[])?;
            sim.advance(2e-9)?;
            let hash = sim.trajectory_hash;
            sim.resume(&cp)?;
            assert!(Arc::ptr_eq(&sim.accepted.q, &mark.q));
            sim.advance(2e-9)?;
            assert_eq!(sim.trajectory_hash, hash);
            bits.push(hash);
            Ok(bits)
        };
        let original = trace(&mut sim)?;
        sim.restore(&before)?;
        assert_eq!(trace(&mut sim)?, original);
        Ok(original)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn switched_discharge_faster_than_min_step_rejects_coarse_chord() -> Result<()> {
    let run = |osdi_workers| -> Result<_> {
        let (mut sim, node) = switched_discharge(2e-12, osdi_workers)?;
        let step = sim.step(2e-9)?.0;
        let (left, right) = (step.first[node.0], step.last[node.0]);
        let stored = 1e-12 * (left - right);
        let integrated = 0.5 * (left + right) * (step.end - step.start);
        assert!(
            (integrated - stored).abs() < 1e-12 * stored,
            "{integrated:e} vs {stored:e}"
        );
        assert_eq!(step.end, step.start + 2e-12);
        assert!(sim.stats.lte_rejected > 0);
        sim.advance(2e-9)?;
        assert!(sim.voltage(node).abs() < 1e-8);
        Ok((sim.trajectory_hash, integrated.to_bits()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn initial_switch_uses_solved_control_current() -> Result<()> {
    use crate::{CircuitBuilder, Source, Switch, GROUND};
    for dc in [false, true] {
        for on in [false, true] {
            let mut b = CircuitBuilder::new();
            let sense = b.node("sense");
            let out = b.node("out");
            let control = b.voltage(sense, GROUND, Source::Dc(0.));
            // Zero lies beyond the opposite threshold in either case.
            let threshold = if on { 1e-3 } else { -1e-3 };
            b.current(GROUND, sense, Source::Dc(threshold));
            b.current(GROUND, out, Source::Dc(1e-6));
            b.switch(Switch {
                p: out,
                n: GROUND,
                control: Some((control, GROUND)),
                ron: 10.,
                roff: 1e6,
                threshold,
                hysteresis: 1e-4,
                on,
            });
            let sim = Simulator::new(b.build()?, Config::default(), vec![], dc)?;
            assert!((sim.voltage(control) - threshold).abs() < 1e-15);
            assert!((sim.voltage(out) - if on { 1e-5 } else { 1. }).abs() < 1e-12);
        }
    }
    Ok(())
}

#[test]
fn coarse_print_grid_samples_short_exp_pulse() -> Result<()> {
    let c = crate::parse_netlist("V1 a 0 EXP(0 1 980n 1n 1020n 1n)\nR1 a 0 1k")?;
    let a = c.node("a").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::SpiceTrap,
            initial_step: 2.5e-9,
            max_step: 250e-9,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        // Evaluate the dense output without forcing a step at the print time.
        loop {
            let step = sim.step(2e-6)?.0;
            if step.end >= 1e-6 {
                let u = (1e-6 - step.start) / (step.end - step.start);
                let sample = step.node_at(a, u);
                assert!(
                    (sample - (1. - detmath::exp(-20.))).abs() < 1e-6,
                    "{sample}"
                );
                return Ok((sample.to_bits(), sim.trajectory_hash));
            }
        }
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn exp_limits_follow_active_edges_across_quiet_intervals() -> Result<()> {
    let deck = crate::parse_spice_str(
        "edges\nV1 a 0 EXP(0 1 1 1m 5 10u)\nI2 0 b EXP(0 1 1 100u 9 1m)\nR2 b 0 1\nV3 c 0 EXP(0 1 1 1p 1 1p)\n.tran 1 10", None)?;
    let circuit = unsafe { deck.build_circuit()? };
    assert_eq!(circuit.max_source_frequency(), 0.);
    let mut sim = Simulator::new(
        circuit,
        Config {
            initial_step: 1.,
            max_step: 1.,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    for (delay, tau) in [(1., 100e-6), (5., 10e-6), (9., 1e-3)] {
        sim.advance(delay)?;
        assert_eq!(sim.time, delay);
        let step = sim.step(10.)?.0;
        assert_eq!(step.end, delay + tau / 20.);
    }
    sim.advance(10.)?;
    assert!(sim.stats.accepted < 600, "{}", sim.stats.accepted);
    Ok(())
}

#[test]
fn separate_sidewall_diffusion_marks_the_intrinsic_storage_row() -> Result<()> {
    let c = crate::parse_netlist(
        "V1 a 0 0.6\nD1 a 0 dm area=0 pj=1\n.model dm D(level=3 rs=1 rsw=4 is=0 jsw=1e-14 tt=10n)",
    )?;
    let a = c.node("a").unwrap();
    assert!(!c.diffusion_row(a.0));
    assert!(c.has_diode_junctions());
    // The open bottom junction still has a structural charge entry.
    // Only the conducting sidewall stores charge at this bias.
    let x = c.dc(0., &Backend::Sparse)?;
    let q = c.charges(&x)?;
    let storage: Vec<_> = (0..c.physical_unknowns()).filter(|&i| q[i] != 0.).collect();
    assert_eq!(storage.len(), 1);
    assert!(c.diffusion_row(storage[0]));
    Ok(())
}

#[test]
fn mx_trap_caps_growth_and_interpolates_only_the_retry_bias() -> Result<()> {
    let mut b = crate::CircuitBuilder::with_mock_model("time_charge")?;
    let p = b.node("p");
    b.add_osdi_instance("resistor", &[], &[], &[], &[p, crate::GROUND], 27.)?;
    let circuit = b.build()?;
    let run = |osdi_workers, target| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            step_ladder: true,
            osdi_workers,
            errpreset: ErrPreset::Liberal,
            rtol: 2.5e-4,
            trtol: Some(1.),
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
        sim.advance(2.)?;
        // Cubic charge starts at t=2. Tune the first nonzero DD3 score
        // to exercise either side of acceptance with the same history.
        let trial = sim
            .trial(3., Method::SpiceTrap, false, true, &[])
            .map_err(|e| e.cause)?;
        sim.config.trtol = Some(trial.error / target);
        let step = sim.step(3.)?.0;
        assert_eq!(sim.stats.rejection_reasons.newton, 0);
        if target > 1. / 0.9_f64.powi(2) {
            assert_eq!(sim.stats.lte_rejected, 1);
            let bias = (step.end - step.start) * trial.last[p.0];
            assert_ne!(bias, 0.);
            assert_eq!(sim.scratch.bias[p.0], bias);
            assert_ne!(sim.voltage(p), bias);
        } else {
            assert_eq!(sim.stats.rejected, 0);
            assert!(sim.controller.next_h < 1.);
            assert_eq!(
                sim.controller.next_h,
                detmath::cbrt(0.8 / sim.stats.last_lte)
            );
        }
        Ok(sim.trajectory_hash)
    };
    for target in [0.95, 1.3] {
        let reference = run(1, target)?;
        for workers in [12, 20] {
            assert_eq!(run(workers, target)?, reference);
        }
    }
    Ok(())
}

#[test]
fn mx_predictor_clips_switching_rows_and_limits_junctions() -> Result<()> {
    let mut b = crate::CircuitBuilder::with_mock_resistor()?;
    let [p, n] = ["p", "n"].map(|name| b.node(name));
    b.add_osdi_instance("resistor", &[], &[], &[], &[p, n], 27.)?;
    b.resistor(n, crate::GROUND, 1.);
    let cfg = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        errpreset: ErrPreset::Liberal,
        rtol: 2.5e-4,
        ..Default::default()
    };
    let sim = Simulator::new(b.build()?, cfg, vec![], true)?;
    let mut pred = Vec::new();
    for sign in [-1., 1.] {
        let recent = [-0.5, -sign * 0.03125];
        assert!(sim.quadratic_predictor([&[0.; 2], &recent, &recent], 1., 1., 1., &mut pred));
        assert!((pred[0] - pred[1]).abs() <= 0.2 + f64::EPSILON);
        if sign > 0. {
            assert_eq!(pred, [0.2, 0.046875]);
        }
    }
    Ok(())
}

#[test]
fn mx_fused_history_and_midpoint_match_scalar_bits() -> Result<()> {
    let mut b = crate::CircuitBuilder::with_mock_resistor()?;
    let pins = ["a", "b", "c", "d", "e"].map(|name| b.node(name));
    b.add_osdi_instance("resistor", &[], &[], &[], &pins[..2], 27.)?;
    for p in pins {
        b.resistor(p, crate::GROUND, 1.);
        b.capacitor(p, crate::GROUND, 1.);
        b.ic(p, 1.);
    }
    b.capacitor(pins[0], pins[1], 0.1);
    let mut c = b.build()?;
    c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
        reference_max_step: 1.,
    }));
    let cfg = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        errpreset: ErrPreset::Liberal,
        initial_step: 0.3,
        min_step: 0.3,
        max_step: 0.3,
        rtol: 2.5e-4,
        trtol: Some(1e6),
        ..Default::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![], false)?;
    sim.step(0.3)?;
    sim.step(0.6)?;
    sim.config.min_step = 1e-12;
    sim.config.max_step = 1.;
    let old = &sim.controller.previous.clone().unwrap();
    let last = [0.75, 0.15, 0.5, -0., 0.6];
    let q = [1., -0., 0., 0.2, -0.3];
    let rate = [-0.1, -0., 2., 0.9, -0.1];
    let algebraic = [false, true, true, false, false];
    let mut history = Vec::new();
    let mut guess = Vec::new();
    let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
    for dt in [0.37, 0.71] {
        let mut reference = Vec::new();
        sim.predict(old, dt, &mut reference);
        let k = sim.prepare_mx_trap(old, dt, &q, &rate, &algebraic, (&mut history, &mut guess));
        assert_eq!(bits(&guess), bits(&reference));
        for i in 0..q.len() {
            let expected = if i == 2 { 0. } else { k * q[i] + rate[i] };
            assert_eq!(history[i].to_bits(), expected.to_bits());
        }
        sim.prepare_mx_gear(old, dt, &q, (&mut history, &mut guess));
        assert_eq!(bits(&guess), bits(&reference));
        let (k, back) = gear_coefficients(dt, sim.time - old.time);
        for i in 0..q.len() {
            assert_eq!(
                history[i].to_bits(),
                (k * q[i] + back * (q[i] - old.q[i])).to_bits()
            );
        }
        for method in [Method::SpiceTrap, Method::Gear2] {
            let mx = sim.circuit.reduced_preset;
            let mut run = |preset| {
                sim.circuit.set_reduced_preset(preset);
                let other = &sim;
                let mut plan = RingingRows::new(&other.circuit, other.config.atol, 5);
                let mut mid = [0.; 5];
                other
                    .correct_midpoint(
                        method,
                        old,
                        dt,
                        [&sim.x, &last],
                        [&rate, &q],
                        (&mut mid, Some(&mut plan), 1),
                    )
                    .unwrap();
                (bits(&mid), plan.candidates)
            };
            assert_eq!(run(None), run(mx));
        }
    }
    Ok(())
}

#[test]
fn mx_predicted_gear_replays_checkpointed_decay() -> Result<()> {
    let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
    c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
        reference_max_step: 3.,
    }));
    let mut reference = None;
    for osdi_workers in [1, 12, 20] {
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 1.5,
            min_step: 1.5,
            max_step: 1.5,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], false)?;
        sim.step(1.5)?;
        assert_eq!(sim.step(3.)?.0.method, Method::SpiceTrap);
        sim.config.min_step = 1e-12;
        sim.config.max_step = 3.;
        sim.controller.next_h = 3.;
        // h_next / (2 tau) = 1.5, with fresh total charge and rate.
        assert!(sim.predict_gear(6., &mut None, 1.3));
        assert!(!sim.predict_gear(6., &mut None, 1.6));
        assert!(!sim.predict_gear(6., &mut None, 0.));
        let mark = sim.snapshot()?;
        let cp = sim.checkpoint(&[])?;
        let mut disk = Vec::new();
        sim.save_analog(&mut disk)?;
        for pass in 0..4 {
            match pass {
                1 => sim.restore(&mark)?,
                2 => sim.resume(&cp)?,
                3 => sim.restart_analog(&disk[..])?,
                _ => {}
            }
            let mut timings = crate::profiling::StageTimings::default();
            let predicted = sim.ringing_profile().predicted_gear;
            let step = timings.measure(|| sim.step(6.))?.0;
            assert_eq!(step.method, Method::Gear2);
            assert_eq!(sim.ringing_profile().predicted_gear - predicted, 0);
            let bits = (sim.time.to_bits(), sim.x[0].to_bits(), sim.trajectory_hash);
            assert_eq!(*reference.get_or_insert(bits), bits);
        }
    }
    Ok(())
}

#[test]
fn mx_smooth_charge_and_pi_replay_with_full_history() -> Result<()> {
    let c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
    let mut reference = None;
    for osdi_workers in [1, 12, 20] {
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 0.125,
            min_step: 0.125,
            max_step: 0.125,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], false)?;
        sim.advance(0.25)?;
        sim.config.min_step = 1e-12;
        sim.config.max_step = 0.5;
        sim.controller.previous_error = 0.1;
        sim.circuit
            .set_reduced_preset(Some(crate::ReducedPreset::Ax));
        let baseline = sim
            .trial(0.375, Method::SpiceTrap, false, true, &[])
            .map_err(|e| e.cause)?;
        assert!(!baseline.smooth_mx && baseline.error > 0.);
        sim.config.trtol = Some(1e6 * baseline.error / 0.25);
        sim.circuit
            .set_reduced_preset(Some(crate::ReducedPreset::Mx {
                reference_max_step: 0.5,
            }));
        let mut disk = Vec::new();
        sim.save_analog(&mut disk)?;
        for replay in [false, true] {
            if replay {
                sim.restart_analog(&disk[..])?;
            }
            let step = sim.step(0.375)?.0;
            assert_eq!(step.method, Method::SpiceTrap);
            let err = sim.stats.last_lte;
            assert!((err - 0.25).abs() < 1e-12);
            let growth = 0.9 / detmath::cbrt(err);
            assert_eq!(
                sim.controller.next_h,
                0.125 * growth.min(2.).min(detmath::cbrt(0.8 / err))
            );
            let bits = (
                sim.controller.next_h.to_bits(),
                sim.x[0].to_bits(),
                sim.trajectory_hash,
            );
            assert_eq!(*reference.get_or_insert(bits), bits);
        }
    }
    Ok(())
}

#[test]
fn mx_gear_matches_dd3_at_variable_spacing() {
    for (trtol, ratio) in [(None, 7.), (Some(2.), 1.)] {
        for r in [0.5, 1., 2.] {
            let strict_err = 0.85 / (12. * ratio * 0.6 * (0.6 + r));
            let spice_err = 0.85 * 3. / (4. * 0.6 * (0.6 + r));
            assert!((mx_gear_ratio(strict_err, r, trtol, false) - 0.6).abs() < 1e-15);
            assert!((mx_gear_ratio(spice_err, r, trtol, true) - 0.6).abs() < 1e-15);
        }
        for spice in [false, true] {
            assert_eq!(mx_gear_ratio(0., 1., trtol, spice), 1.);
            assert_eq!(mx_gear_ratio(3., 1., trtol, spice), 0.25);
        }
        assert_eq!(mx_gear_ratio(1., 1., trtol, false), 0.25);
    }
}

#[test]
fn mx_configured_gear_policy() -> Result<()> {
    for key in [
        "ZAMS_MX_CAL_GEAR",
        "ZAMS_MX_GEAR_FAST_PI",
        "ZAMS_MX_GEAR_FUSED",
    ] {
        assert!(zams_api::ZamsEnv::parse([(key, "1")]).is_err());
    }
    let mx = Some(crate::ReducedPreset::Mx {
        reference_max_step: 0.25,
    });
    let cfg = Config {
        method: Method::Gear2,
        reduced_newton: true,
        reduced_step_control: true,
        errpreset: ErrPreset::Liberal,
        rtol: 2.5e-4,
        initial_step: 0.001,
        max_step: 0.25,
        ..Default::default()
    };
    // Pre-experiment hashes cover every accepted time and state bit
    // through eight steps, including the first nonuniform DD3 stencils.
    // Reduced checkpoint parameters include PBORDER5 and the LDL fingerprint.
    use Method::{Gear2, SpiceTrap};
    let ax = Some(crate::ReducedPreset::Ax);
    for (method, preset, trajectory, params) in [
        (Gear2, None, 0x3a0ded0a093de90c, 0x4522044ee7ca06cd),
        (Gear2, ax, 0x4da6aa7f5eee3526, 0x9aaf9cbbe1339ca1),
        (Gear2, mx, 0x4da6aa7f5eee3526, 0x9aaf9cbbe1339ca1),
        (SpiceTrap, None, 0xd8c3f707a20183ff, 0xf3117930bfc6a97e),
        (SpiceTrap, ax, 0xd8c3f707a20183ff, 0x0d88afedf244293a),
        (SpiceTrap, mx, 0xd8c3f707a20183ff, 0x0d88afedf244293a),
    ] {
        let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
        c.set_reduced_preset(preset);
        let config = Config {
            method,
            reduced_newton: preset.is_some(),
            reduced_step_control: preset.is_some(),
            ..cfg.clone()
        };
        let mut sim = Simulator::new(c, config, vec![], false)?;
        for _ in 0..8 {
            sim.step(1.)?;
        }
        assert_eq!(sim.trajectory_hash, trajectory, "{method:?} {preset:?}");
        if sim.circuit.solver_policy()? == zams_api::SolverPolicy::default() {
            // Preserve the frozen pre-cutover hash and independently check
            // that the live key includes the complete policy record.
            assert_eq!(sim.test_params_with_policy(None)?, params);
            let current = sim.test_params_with_policy(Some(&sim))?;
            assert_ne!(current, params);
            assert_eq!(sim.checkpoint(&[])?.static_params_hash(), current);
        }
    }

    let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
    c.set_reduced_preset(mx);
    let mut sim = Simulator::new(c, cfg.clone(), vec![], false)?;
    sim.step(1.)?;
    sim.step(1.)?;
    let end = sim.time + sim.controller.next_h;
    let trial = sim
        .trial(end, Method::Gear2, false, true, &[])
        .map_err(|e| e.cause)?;
    let mark = sim.snapshot()?;
    for target in [0.25, 0.75] {
        sim.restore(&mark)?;
        sim.config.trtol = Some(trial.error / target);
        sim.controller.previous_error = 0.1;
        let step = sim.step(1.)?.0;
        let err = sim.stats.last_lte;
        assert!((err - target).abs() < 1e-12);
        let growth = 0.9 / detmath::cbrt(err);
        assert_eq!(sim.controller.next_h, (step.end - step.start) * growth);
    }
    check_gear_retry(cfg)
}

fn check_gear_retry(mut cfg: Config) -> Result<()> {
    // Cubic charge starts at t=2. Reject the first full DD3 step and
    // check the one-shot Newton seed against the rejected voltage.
    let mut b = crate::CircuitBuilder::with_mock_model("time_charge")?;
    let p = b.node("p");
    b.add_osdi_instance("resistor", &[], &[], &[], &[p, crate::GROUND], 27.)?;
    let mut c = b.build()?;
    c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
        reference_max_step: 1.,
    }));
    cfg.initial_step = 1.;
    cfg.max_step = 1.;
    cfg.trtol = Some(1.);
    cfg.step_ladder = true;
    let mut sim = Simulator::new(c, cfg, vec![], true)?;
    sim.advance(2.)?;
    let trial = sim
        .trial(3., Method::Gear2, false, true, &[])
        .map_err(|e| e.cause)?;
    sim.config.trtol = Some(trial.error / 1.3);
    let step = sim.step(3.)?.0;
    assert_eq!(sim.stats.lte_rejected, 1);
    let h = step.end - step.start;
    let seed = h * trial.last[p.0];
    assert_ne!(seed, 0.);
    assert_eq!(sim.scratch.bias[p.0], 0.);
    assert!(sim.controller.next_h <= 1.25 * h);
    Ok(())
}

#[test]
fn mx_spice_dd3_applies_only_to_temporary_gear() -> Result<()> {
    let c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1")?;
    let mut sim = Simulator::new(
        c,
        Config {
            reduced_newton: true,
            reduced_step_control: true,
            method: Method::SpiceTrap,
            errpreset: ErrPreset::Liberal,
            rtol: 2.5e-4,
            ..Default::default()
        },
        vec![],
        false,
    )?;
    let tol = HistoryTolerance::new(&sim.circuit, 0, Some(1.), &sim.config);
    let score = |sim: &Simulator| {
        sim.history_scorer(Method::Gear2, false, [1., 2., 1.])(0, [1., 0., 0., 0.], &tol).2
    };
    for trtol in [None, Some(2.)] {
        sim.config.trtol = trtol;
        sim.circuit
            .set_reduced_preset(Some(crate::ReducedPreset::Ax));
        let strict = score(&sim);
        assert!(strict > 0.);
        sim.circuit
            .set_reduced_preset(Some(crate::ReducedPreset::Mx {
                reference_max_step: 4.,
            }));
        let penalty = if zams_api::ZamsEnv::from_env().unwrap().gear_lte == zams_api::GearLte::Spice
        {
            9. * trtol.unwrap_or(7.) / trtol.unwrap_or(1.)
        } else {
            1.
        };
        let temporary = score(&sim);
        assert!((temporary * penalty / strict - 1.).abs() < 1e-15);
        sim.config.method = Method::Gear2;
        assert_eq!(score(&sim).to_bits(), strict.to_bits());
        sim.config.method = Method::SpiceTrap;
    }
    Ok(())
}

#[test]
fn mx_soft_arrival_requires_every_crossing_and_balanced_charge() -> Result<()> {
    // At h just above 2 RC, p crosses by less than a microvolt.
    // A faster second discharge must veto that exemption on either path.
    for overshoot in [false, true] {
        let r = if overshoot { 0.5 } else { 1. };
        let mut c = crate::parse_netlist(&format!(
            "R1 p 0 1\nC1 p 0 1\nR2 q 0 {r}\nC2 q 0 1\n.ic V(p)=300u V(q)=300u"
        ))?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 3.,
        }));
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 2.02,
            min_step: 2.02,
            max_step: 2.02,
            atol: 1e-6,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], false)?;
        sim.step(2.02)?;
        sim.config.min_step = 1e-12;
        let trial = sim
            .trial(4.04, Method::SpiceTrap, false, true, &[])
            .map_err(|e| e.cause)?;
        let mut scratch = std::mem::take(&mut sim.scratch);
        let verdict = |s: &Simulator, scratch: &mut TrialScratch, err| {
            s.ringing(4.04, trial.method, &trial.last, err, true, scratch)
                .map_err(|e| e.cause)
        };
        assert_eq!(verdict(&sim, &mut scratch, 0.75)?, Ringing::Retry);
        let mut timings = crate::profiling::StageTimings::default();
        let profiled = timings.measure(|| verdict(&sim, &mut scratch, 0.75))?;
        assert_eq!(profiled, Ringing::Retry);
        assert_eq!(
            scratch.ringing_profile.ring_arrivals,
            if overshoot {
                [1, 0, 0, 1, 0]
            } else {
                [2, 0, 0, 0, 0]
            }
        );
        assert_eq!(scratch.ringing_profile.ring_soft_damps, 0);
        assert!(verdict(&sim, &mut scratch, 0.75_f64.next_up())? == Ringing::Retry);
        sim.circuit.set_reduced_preset(None);
        assert!(verdict(&sim, &mut scratch, 0.)? == Ringing::Retry);
        sim.circuit
            .set_reduced_preset(Some(crate::ReducedPreset::Mx {
                reference_max_step: 3.,
            }));
        scratch.endpoint.charge[1] += 1.;
        assert!(verdict(&sim, &mut scratch, 0.)? == Ringing::Retry);
    }
    Ok(())
}

#[test]
fn mx_charge_multiplier_preserves_unscaled_ringing_and_extra_checks() -> Result<()> {
    let mut scratch = LteScratch::default();
    for (mult, extra, expected) in [(2., 0.25, 0.75), (2.5, 1.1, 1.1), (1., 0., 1.5)] {
        scratch.history_mult = Some(mult);
        let (peak, failure) = measure_lte(
            &mut scratch,
            1,
            1,
            |rows| rows.map(|i| (LteKind::Charge, i, 1.5)),
            std::iter::once((LteKind::Algebraic, 0, extra)),
            1.,
            true,
        )?;
        assert_eq!(peak, expected);
        assert_eq!(scratch.unscaled_peak, 1.5);
        assert_eq!(failure.is_some(), expected > 1.);
        assert!(scratch.history_mult.is_none());
    }
    Ok(())
}

#[test]
fn mx_adaptive_trap_distinguishes_microvolt_ripple_and_discharge() -> Result<()> {
    for (initial, overshoot) in [("36u", false), ("1", true)] {
        let c = crate::parse_netlist(&format!("R1 p 0 1\nC1 p 0 1\n.ic V(p)={initial}"))?;
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 3.,
            min_step: 3.,
            max_step: 3.,
            atol: 6e-7,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], false)?;
        sim.step(3.)?;
        // Release the startup step constraint. Trap now crosses zero,
        // from +9 to -1.8 uV on the small signal.
        sim.config.min_step = 1e-12;
        if !overshoot {
            let trial = sim
                .trial(6., Method::SpiceTrap, false, true, &[])
                .map_err(|e| e.cause)?;
            let mut scratch = std::mem::take(&mut sim.scratch);
            for err in [0.9, 0.9_f64.next_up()] {
                scratch.history.clear();
                let verdict = sim
                    .ringing(6., trial.method, &trial.last, err, false, &mut scratch)
                    .map_err(|e| e.cause)?;
                assert!(verdict == Ringing::Damp);
                assert_eq!(scratch.history.is_empty(), err <= 0.9);
                scratch.history.clear();
                let direct = sim
                    .ringing(6., trial.method, &trial.last, err, true, &mut scratch)
                    .map_err(|e| e.cause)?;
                assert!(
                    direct
                        == if err <= 0.9 {
                            Ringing::Damp
                        } else {
                            Ringing::Retry
                        }
                );
                assert!(scratch.history.is_empty());
            }
            sim.scratch = scratch;
        }
        let mut timings = crate::profiling::StageTimings::default();
        let step = timings.measure(|| sim.step(6.))?.0;
        let profile = sim.ringing_profile();
        assert_eq!(profile.suspects, 1);
        assert_eq!(profile.probe_pairs, 0);
        assert_eq!(profile.direct_retries, u64::from(overshoot));
        if overshoot {
            assert_eq!(profile.ring_significant_crossing, 1);
            assert!(profile.ring_retry_newton_iters > 0);
        }
        assert_eq!(profile.damps, u64::from(!overshoot));
        assert_eq!(step.method == Method::Gear2, overshoot);
        assert_eq!(sim.stats.rejection_reasons.ringing, u64::from(overshoot));
        assert_eq!(sim.controller.damping(), 1);
        assert_eq!(sim.step(9.)?.0.method, Method::Gear2);
        assert_eq!(sim.controller.damping(), 0);
        assert_eq!(sim.stats.damping_steps, 1 + u64::from(overshoot));
        assert_eq!(sim.stats.rejection_reasons.newton, 0);
    }
    Ok(())
}

#[test]
fn mx_direct_crossing_requires_opposing_rates_and_counts_the_retry() -> Result<()> {
    let mut c = crate::parse_netlist("R1 p 0 1\nC1 p 0 1\n.ic V(p)=1")?;
    c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
        reference_max_step: 3.,
    }));
    let cfg = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        errpreset: ErrPreset::Liberal,
        initial_step: 3.,
        min_step: 3.,
        max_step: 3.,
        rtol: 2.5e-4,
        trtol: Some(1e6),
        ..Default::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![], false)?;
    sim.step(3.)?;
    sim.config.min_step = 1e-12;
    let trial = sim
        .trial(6., Method::SpiceTrap, false, true, &[])
        .map_err(|e| e.cause)?;
    let mut scratch = std::mem::take(&mut sim.scratch);
    // Make the preceding voltage increment positive, then cross zero
    // with two negative rates. Only a rate reversal warrants retry.
    let previous = sim.controller.previous.clone();
    sim.controller.previous.as_mut().unwrap().x = Arc::from([0.]);
    for (flow, expected) in [(0.1, Ringing::Quiet), (-0.1, Ringing::Retry)] {
        scratch.endpoint.flow[0] = flow;
        let verdict = sim
            .ringing(6., trial.method, &trial.last, 0.95, true, &mut scratch)
            .map_err(|e| e.cause)?;
        assert!(verdict == expected);
    }
    sim.controller.previous = previous;
    sim.scratch = scratch;
    assert_eq!(sim.step(6.)?.0.method, Method::Gear2);
    assert_eq!(sim.controller.damping(), 1);
    assert_eq!(sim.stats.damping_steps, 1);
    Ok(())
}

#[test]
fn mx_trap_skips_refinement_only_with_lte_headroom_and_balanced_current() -> Result<()> {
    let c = crate::parse_netlist("I1 0 p 1\nR1 p 0 1\nC1 p 0 1\n.ic V(p)=1.1")?;
    let pin = c.node("p").unwrap();
    let cfg = Config {
        method: Method::SpiceTrap,
        reduced_newton: true,
        reduced_step_control: true,
        errpreset: ErrPreset::Liberal,
        initial_step: 3.,
        min_step: 3.,
        max_step: 3.,
        rtol: 2.5e-4,
        trtol: Some(1e6),
        ..Default::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![], false)?;
    sim.step(3.)?;
    let trial = sim
        .trial(6., Method::SpiceTrap, false, true, &[])
        .map_err(|e| e.cause)?;
    let mut scratch = std::mem::take(&mut sim.scratch);
    let charge = scratch.endpoint.charge[pin.0];
    for (err, defect, refine) in [
        (0.5_f64.next_down(), 0., false),
        (0.5, 0., true),
        (0.1, 1., true),
    ] {
        // Only the half-step solves refill the history buffer.
        scratch.history.clear();
        scratch.endpoint.charge[pin.0] = charge + defect;
        let verdict = sim
            .ringing(6., trial.method, &trial.last, err, false, &mut scratch)
            .map_err(|e| e.cause)?;
        assert!(verdict == Ringing::Damp);
        assert_eq!(!scratch.history.is_empty(), refine);
    }
    Ok(())
}

#[test]
fn mx_trap_damps_resolved_ripple_after_commit_and_retries_overshoot() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};

    let run = |osdi_workers, excursion: f64, overshoot| -> Result<_> {
        // A unit RC biased at 1 V. With h = 3, Euler leaves 1/4 of
        // the initial offset. Trap then multiplies it by -1/5 while
        // two half steps retain its sign. Isolate ringing from LTE.
        let mut b = CircuitBuilder::new();
        let pin = b.node("pin");
        b.current(GROUND, pin, Source::Dc(1.));
        b.resistor(pin, GROUND, 1.);
        b.capacitor(pin, GROUND, 1.);
        b.ic(pin, 1. + excursion);
        if overshoot {
            // A second row crosses zero and must override damping.
            let discharge = b.node("discharge");
            b.resistor(discharge, GROUND, 1.);
            b.capacitor(discharge, GROUND, 1.);
            b.ic(discharge, 1.);
        }
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 3.,
            min_step: 3.,
            max_step: 3.,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
        assert_eq!(sim.step(3.)?.0.method, Method::BackwardEuler);
        let step = sim.step(6.)?.0;
        if overshoot {
            assert_eq!(sim.stats.rejection_reasons.ringing, 1);
            assert_eq!(step.method, Method::Gear2);
            assert_eq!(sim.controller.damping(), 2);
            for remaining in (0..2).rev() {
                assert_eq!(sim.step(12.)?.0.method, Method::Gear2);
                assert_eq!(sim.controller.damping(), remaining);
            }
            assert_eq!(sim.stats.damping_steps, 3);
            assert_eq!(sim.stats.rejection_reasons.ringing, 1);
        } else {
            assert_eq!(sim.stats.rejected, 0);
            assert_eq!(step.method, Method::SpiceTrap);
            assert!((sim.voltage(pin) - (1. - excursion / 20.)).abs() < 1e-10);
            assert_eq!(sim.stats.damping_steps, 0);
            if excursion > 0.01 {
                for remaining in (0..3).rev() {
                    assert_eq!(sim.step(15.)?.0.method, Method::Gear2);
                    assert_eq!(sim.controller.damping(), remaining);
                }
                assert_eq!(sim.stats.damping_steps, 3);
            } else {
                assert_eq!(sim.controller.damping(), 0);
            }
        }
        Ok(sim.trajectory_hash)
    };
    for (excursion, overshoot) in [(0.001, false), (0.1, false), (0.1, true)] {
        let reference = run(1, excursion, overshoot)?;
        assert_eq!(run(12, excursion, overshoot)?, reference);
        assert_eq!(run(20, excursion, overshoot)?, reference);
    }
    Ok(())
}

#[test]
fn absent_foundry_diode_preserves_active_lc_diffusion_refinement() -> Result<()> {
    let run = |extra: &str| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "Vcc vcc 0 5
L1 vcc out 10u
C1 out 0 10n
Q1 out b 0 np
.model np npn(is=1e-14 bf=100 tf=2u)
V1 a 0 PWL(0 0.6 1u 0.6 2u 0.3)
R1 a b 10
{extra}"
        ))?;
        let base = c.node("b").unwrap();
        assert!(c.diffusion_row(base.0));
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 10e-9,
            max_step: 20e-9,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        sim.advance(2e-6)?;
        assert!(sim.stats.rejection_reasons.ringing > 0);
        assert_eq!(sim.stats.damping_steps, 0);
        Ok((sim.trajectory_hash, sim.stats.rejection_reasons.ringing))
    };
    let reference = run("")?;
    assert_eq!(
        reference,
        run("D1 vcc 0 dm area=0\n.model dm D(level=1 tt=1n)")?
    );
    assert_eq!(
        reference,
        run("D1 vcc 0 dm area=0\n.model dm D(level=3 tt=1n)")?
    );
    Ok(())
}

#[test]
fn trap_detects_diffusion_ripple_with_monotone_voltage() -> Result<()> {
    let c = crate::parse_netlist(
        "V1 a 0 PWL(0 0.6 1u 0.6 2u 0.3)\nD1 a 0 dm\n.model dm D(IS=1e-14 TT=2u)",
    )?;
    let a = c.node("a").unwrap();
    let branch = c.branch("v1").unwrap();
    assert!(c.diffusion_row(a.0) && c.diffusion_branch(branch.0));
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 10e-9,
            max_step: 20e-9,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        sim.advance(1e-6)?;
        while sim.time < 2e-6 {
            let s = sim.step(2e-6)?.0;
            assert!(sim.accepted.qdot[a.0] < 0.);
            if s.method == Method::SpiceTrap {
                let current = s.last[branch.0];
                let tol = sim.circuit.current_tolerance() + sim.config.rtol * current.abs();
                assert!(current <= s.first[branch.0] + tol, "{s:?}");
            }
            assert!(s.last[a.0] <= s.first[a.0]);
        }
        assert!(sim.stats.rejection_reasons.ringing > 0);
        let rows = &sim.scratch.ringing_rows.as_ref().unwrap().rows;
        assert!(rows.contains(&branch.0));
        Ok((sim.trajectory_hash, sim.stats.rejection_reasons.ringing))
    };
    let reference = run(1)?;
    assert_eq!(run(12)?, reference);
    assert_eq!(run(20)?, reference);
    Ok(())
}

#[test]
fn trap_resolves_decay_after_an_unrelated_history_cut() -> Result<()> {
    // A corner on a disconnected source cuts the stencil in mid-decay.
    let c =
        crate::parse_netlist("V1 spare 0 PWL(0 0 1u 0 2u 1)\nR1 p 0 1k\nC1 p 0 1n\n.ic V(p)=1")?;
    let p = c.node("p").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-6,
            max_step: 1e-6,
            osdi_workers,
            rtol: 1e-6,
            trtol: Some(1.),
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], false)?;
        sim.advance(1e-6)?;
        let coarse = sim
            .trial(1.5e-6, Method::SpiceTrap, false, true, &[])
            .map_err(|e| e.diagnose(&c))?;
        assert!(coarse.lte_failure.is_some());
        let step = sim.step(2e-6)?.0;
        assert_eq!(step.method, Method::BackwardEuler);
        assert!(step.end - step.start < 2e-9);
        sim.advance(2e-6)?;
        assert!(
            (sim.voltage(p) - detmath::exp(-2.)).abs() < 1e-4,
            "v={}",
            sim.voltage(p)
        );
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn trap_rc_restart_uses_same_charge_scale_for_device_resistors() -> Result<()> {
    use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};

    // A resistive device can implement the same linear law as a
    // built-in resistor. The capacitor sees a slowing positive rate
    // as the input begins to fall, before the rate reverses.
    let run = |device: bool| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let vin = b.node("vin");
        let out = b.node("out");
        b.voltage(
            vin,
            GROUND,
            Source::Pwl(vec![(0., 0.), (10e-9, 1.), (100e-9, 1.), (110e-9, 0.)]),
        );
        for (pins, r) in [([vin, out], 1e3), ([out, GROUND], 2e3)] {
            if device {
                b.device(Box::new(TabulatedPassive::resistor(
                    pins,
                    300.,
                    &[-1., 1.],
                    &[300.],
                    &[r, r],
                )?));
            } else {
                b.resistor(pins[0], pins[1], r);
            }
        }
        b.capacitor(out, GROUND, 50e-12);
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 2e-11,
            max_step: 1e-9,
            atol: 1e-6,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        sim.advance(100e-9)?;
        let step = sim.step(110e-9)?.0;
        assert_eq!(step.method, Method::BackwardEuler);
        Ok(sim.controller.next_h)
    };
    let h = run(false)?;
    assert!((run(true)? - h).abs() < 1e-10 * h);
    Ok(())
}

#[test]
fn zero_threshold_landing_holds_only_projection_roundoff() -> Result<()> {
    let mut c = crate::parse_netlist(
        "V1 in 0 1
Vg g 0 0
S1 in out g 0 sm
.model sm sw(ron=1 roff=1meg vt=0 vh=0)
Rl out 0 4",
    )?;
    let gate = c.node("g").unwrap();
    let mut x = c.initial();
    Simulator::land_switches(&mut c, &[0], &x, false);
    // A control formed by subtracting two biased rails can round below zero.
    x[gate.0] = 1.8_f64.next_down() - 1.8;
    assert!(!c.update_switches(&x));
    assert!(c.switches[0].on);
    x[gate.0] = -1e-12;
    assert!(c.update_switches(&x));
    assert!(!c.switches[0].on);
    Ok(())
}

#[test]
fn switch_crossings_on_the_transient_and_periodic_start_mesh() -> Result<()> {
    for method in [Method::BackwardEuler, Method::TrBdf2] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                initial_step: 1e-11,
                max_step: 1e-9,
                atol: 1e-6,
                ..Default::default()
            };
            let divider = crate::parse_netlist(
                "V1 in 0 1
Vg g 0 PULSE(0 5 10n 2n 2n 40n 100n)
S1 in out g 0 sm
.model sm sw(ron=1 roff=1meg vt=2.5 vh=0)
Rl out 0 4",
            )?;
            let out = divider.node("out").unwrap();
            let mut sim = Simulator::new(divider, config.clone(), vec![], true)?;
            sim.advance(240e-9)?;
            assert!((sim.voltage(out) - 0.8).abs() < 1e-14);
            sim.advance(300e-9)?;
            assert!((sim.voltage(out) - 4. / 1_000_004.).abs() < 1e-14);

            // Poincare advances on an ordinary fixed mesh before shooting.
            let rc = crate::parse_netlist(
                "V1 in 0 1
Vg g 0 PULSE(5 0 1n 2n 2n 425n 1u)
S1 in out g 0 sm
.model sm sw(ron=1 roff=1meg vt=2.5 vh=0)
C1 out 0 0.1u
Rl out 0 5",
            )?;
            let out = rc.node("out").unwrap();
            let fixed = Config {
                adaptive: false,
                initial_step: config.max_step,
                ..config
            };
            let mut prefix = Simulator::new(rc, fixed, vec![], true)?;
            prefix.advance(7e-6)?;
            // Each period has a 427 ns discharge and a 573 ns recharge.
            assert!((prefix.voltage(out) - 0.832827095).abs() < 5e-5);
            Ok((sim.trajectory_hash, prefix.trajectory_hash))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn switch_crossing_at_source_and_noise_boundaries() -> Result<()> {
    for method in [
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
        Method::TrBdf2,
    ] {
        let run = |osdi_workers| -> Result<_> {
            let c = crate::parse_netlist(
                "V1 in 0 1
Vg g 0 PULSE(0 1 10n 10n 10n 40n 100n)
S1 in out g 0 sm
.model sm sw(ron=1 roff=1meg vt=0.5 vh=0)
Rl out 0 4
C1 out 0 10p
V7 y 0 PULSE(0 1 15n 1n 1n 40n 100n)
R7 y 0 1k",
            )?;
            let out = c.node("out").unwrap();
            let config = Config {
                method,
                osdi_workers,
                initial_step: 1e-11,
                max_step: 1e-9,
                atol: 1e-6,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config.clone(), vec![], true)?;
            sim.advance(940e-9)?;
            assert!((sim.voltage(out) - 0.8).abs() < 1e-6);
            sim.advance(990e-9)?;
            assert!((sim.voltage(out) - 4e-6).abs() < 1e-8);

            let c = crate::parse_netlist(
                "V1 in 0 1
R1 in a 1k
Vg g 0 PULSE(0 1 1n 1n 1n 5n 10n)
S1 a c g 0 sm
C1 c 0 1p
.model sm sw ron=100 roff=1g vt=.5 vh=0",
            )?;
            let noise = Config {
                initial_step: 1e-12,
                max_step: 1e-10,
                noise_fmax: Some(1e9),
                white_noise_seed: Some(1),
                ..config
            };
            let mut noisy = Simulator::new(c, noise, vec![], true)?;
            let mut transitions = 0;
            while noisy.time < 100e-9 {
                let on = noisy.circuit.switches[0].on;
                noisy.step(100e-9)?;
                transitions += usize::from(on != noisy.circuit.switches[0].on);
            }
            assert_eq!(transitions, 20);
            Ok((sim.trajectory_hash, noisy.trajectory_hash))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn switch_landing_on_small_ripple_above_dc() -> Result<()> {
    for level in [1.7924, 1.8004] {
        let run = |osdi_workers| -> Result<_> {
            let c = crate::parse_netlist(&format!(
                "Vs s 0 SIN(1.8 10m 1meg)
Rs s p 1k
Cs p 0 10p
V1 a 0 1
S1 a o p 0 sm
.model sm sw vt={level} vh=0 ron=1 roff=1g
Ro o 0 1k"
            ))?;
            let config = Config {
                osdi_workers,
                method: Method::SpiceTrap,
                initial_step: 1e-10,
                max_step: 1e-8,
                atol: 1e-6,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            let mut edges = 0;
            // RC response including startup. At 1.7924 V the steady-state
            // edges are 647.755 and 872.219 ns into each period.
            let omega = std::f64::consts::TAU * 1e6;
            let wt = omega * 10e-9;
            while sim.time < 5e-6 {
                assert!(sim.stats.accepted < 5000);
                let on = sim.circuit.switches[0].on;
                sim.step(5e-6)?;
                if on != sim.circuit.switches[0].on {
                    let phase = omega * sim.time;
                    let (sin, cos) = detmath::sin_cos(phase);
                    let wave = sin + wt * (detmath::exp(-sim.time / 10e-9) - cos);
                    let v = 1.8 + 0.01 * wave / (1. + wt * wt);
                    assert!((v - level).abs() < 50e-6, "{} {v}", sim.time);
                    assert_eq!(sim.circuit.switches[0].hysteresis, 0.);
                    edges += 1;
                }
            }
            assert_eq!(edges, 10);
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn invasive_cross_lands_once_per_ripple_period() -> Result<()> {
    use crate::api::{AmsDriverHandle, AmsSignalId};
    let c = crate::parse_netlist("Vs s 0 SIN(1.8 10m 1meg)\nRs s p 1k\nCs p 0 10p")?;
    let mut guard = SsE2l::new(
        c.node("p").unwrap(),
        crate::Threshold::Absolute {
            low: 1.7948,
            high: 1.7948,
        },
        0,
        0,
        AmsDriverHandle {
            net: AmsSignalId(0),
            ordinal: 0,
        },
    )
    .vams_event(crate::vams::EventKind::Rising, 0.)?;
    guard.invasive = true;
    let cfg = Config {
        method: Method::SpiceTrap,
        initial_step: 1e-10,
        max_step: 1e-8,
        atol: 1e-6,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![guard], true)?;
    let events = sim.advance(5e-6)?;
    assert_eq!(events.len(), 5);
    for (period, event) in events.iter().enumerate() {
        assert!((event.time - (period as f64 + 0.923) * 1e-6).abs() < 1e-9);
    }
    Ok(())
}

#[test]
fn switch_jump_preserves_static_inverter_chain() -> Result<()> {
    // Include both pivot orders and a system with more than 64 states.
    for stages in [15, 16, 25, 26, 58, 100] {
        let mut deck = String::from(
            ".model nn nmos level=1 vto=0.4 kp=100u cgso=1e-10 cgdo=1e-10
             .model pp pmos level=1 vto=-0.4 kp=100u cgso=1e-10 cgdo=1e-10
             VDD vdd 0 1.2\nVI n0 0 0\n",
        );
        for i in 0..stages {
            let j = i + 1;
            deck.push_str(&format!(
                "MP{i} n{j} n{i} vdd vdd pp w=2u l=0.2u\nMN{i} n{j} n{i} 0 0 nn w=1u l=0.2u\n"
            ));
        }
        deck.push_str(
            ".model sw sw vt=0.5 vh=0 ron=100 roff=1e6
             VE e 0 pulse(1 0 2n 10p 10p 20n 50n)
             SF vdd f e 0 sw\nRF f 0 10k",
        );
        let c = crate::parse_netlist(&deck)?;
        let f = c.node("f").unwrap();
        let out = c.node(&format!("n{stages}")).unwrap();
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                initial_step: 5e-13,
                max_step: 50e-12,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            let initial = sim.voltage(out);
            assert!((sim.voltage(f) - 1.2 / 1.01).abs() < 1e-12);
            sim.advance(5e-9)?;
            assert!((sim.voltage(f) - 1.2 / 101.).abs() < 1e-12);
            assert!((sim.voltage(out) - initial).abs() < 1e-9);
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn floating_driver_jump_conserves_package_current() -> Result<()> {
    // RK4 reference for C v' = (vi - v)/50 - i - G v, 7 nH i' = v - (50 + R) i.
    let drive = "Vi in g PULSE(0 1 1.1n 0.2n 0.2n 6n 14n)";
    let package = format!("{drive}\nRs in p 50\nCx p g 1p\nLg g 0 3n\nLp p q 4n\nRl q 0 50");
    let shunt = format!("{package}\nRpar p g 10k");
    let series = format!(
        "Rs in p 50\nLg ret 0 3n\nCx p g 1p\nRl q 0 50\nRser g ret 0.1\n{drive}\nLp p q 4n"
    );
    for (deck, r, voltage, current) in [
        (package.as_str(), 0., 0.59180045, 0.00520056),
        (&shunt, 0., 0.59004187, 0.00518651),
        (&series, 0.1, 0.59188743, 0.00519743),
    ] {
        let c = crate::parse_netlist(deck)?;
        let [p, g] = ["p", "g"].map(|s| c.node(s).unwrap());
        let [lp, lg] = ["lp", "lg"].map(|s| c.branch(s).unwrap());
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                initial_step: 2e-13,
                max_step: 20e-12,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            sim.advance(1.3e-9)?;
            let v = sim.voltage(p) - sim.voltage(g);
            let i = sim.voltage(lp);
            assert!((v - voltage).abs() < 4e-4, "{v}");
            assert!((i - current).abs() < 1e-5, "{i}");
            let edge = sim.step(1.32e-9)?.0;
            assert!((edge.first[p.0] - edge.first[g.0] - v).abs() < 1e-12);
            assert!((edge.first[lp.0] - i).abs() < 1e-12);
            assert!((edge.first[lg.0] + i).abs() < 1e-12);
            let ground = -r * i - (v - (50. + r) * i) * 3. / 7.;
            assert!((edge.first[g.0] - ground).abs() < 1e-10);
            sim.advance(6e-9)?;
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn voltage_corner_projects_through_series_dc_constraints() -> Result<()> {
    let c = crate::parse_netlist(
        "V1 in 0 PWL(0 0 1u 1 2u 1)\nV2 mid in 0.25\nV3 mid plate 0\nC1 plate 0 1n",
    )?;
    let branch = c.branch("v1").unwrap();
    let plate = c.node("plate").unwrap();
    for method in [Method::TrBdf2, Method::SpiceTrap] {
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method,
                osdi_workers,
                initial_step: 1e-7,
                max_step: 1e-7,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            for (stop, current) in [(1e-6, -1e-3), (2e-6, 0.)] {
                let v = sim.voltage(plate);
                let step = sim.step(stop)?.0;
                assert!((step.first[plate.0] - v).abs() < 1e-14);
                assert!((step.first[branch.0] - current).abs() < 1e-14);
                sim.advance(stop)?;
            }
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    for link in ["V2 plate 0 0", "E2 plate in in 0 1", "L2 plate in 1m"] {
        let c = crate::parse_netlist(&format!("V1 in 0 PWL(0 0 1u 1)\n{link}\nC1 plate 0 1n"))?;
        assert!(!c.capacitive_source_corner(0.), "{link}");
    }
    Ok(())
}

#[test]
fn smooth_inductor_drive_does_not_jump_at_an_unrelated_corner() -> Result<()> {
    let c = crate::parse_netlist("I1 p 0 SIN(0 1m 1meg)\nL1 p 0 1m\nV1 spare 0 PWL(0 0 0.25u 1)")?;
    assert!(c.capacitive_source_corner(0.));
    assert!(c.is_corner(0.25e-6));
    assert!(!c.capacitive_source_corner(0.25e-6));
    Ok(())
}

#[test]
fn inductive_startup_keeps_exact_pre_jump_dc_bias() -> Result<()> {
    let c = crate::parse_netlist("I1 0 p PWL(0 1m 1u 2m)\nL1 p out 1m\nR1 out 0 1k")?;
    let p = c.node("p").unwrap();
    let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
    let dc = sim.x.clone();
    assert!((dc[p.0] - 1.).abs() < 1e-12);

    sim.jump()?;
    // L di/dt adds 1 V at 0+ without changing the DC solution at 0-.
    assert!((sim.voltage(p) - 2.).abs() < 1e-12);
    assert!(Arc::ptr_eq(sim.adjoint_dc_bias().unwrap(), &dc));

    let snapshot = sim.snapshot()?;
    sim.advance(1e-7)?;
    sim.restore(&snapshot)?;
    assert!(Arc::ptr_eq(sim.adjoint_dc_bias().unwrap(), &dc));
    Ok(())
}

#[test]
fn issue_2159_perfect_transformer_with_resistively_returned_capacitor_plates() -> Result<()> {
    use crate::{CircuitBuilder, DiodeModel, PulseWaveform, Source, GROUND};

    let deck = crate::parse_spice_str("transformer\n.tran 40n 8u", None)?;
    let pulse = PulseWaveform::from_spice(&[-3., 5., 0., 2e-9, 2e-9, 0.8e-6, 2e-6], 40e-9, 8e-6)?;
    for (divider, r, ls, turns, expected) in [
        (true, 0.2, 20e-3, 2., 15.9959),
        (false, 10., 500e-3, 10., 61.8206),
    ] {
        let mut b = CircuitBuilder::new();
        let [input, p, s, out] = ["in", "p", "s", "o"].map(|name| b.node(name));
        b.voltage(input, GROUND, Source::Pulse(pulse));
        b.resistor(input, p, r);
        let ret = if divider {
            let [a, c] = [b.node("a"), b.node("c")];
            b.resistor(input, a, 1e3);
            b.resistor(a, GROUND, 1e3);
            b.capacitor(a, c, 1e-12);
            b.resistor(c, GROUND, 1e3);
            GROUND
        } else {
            let x = b.node("x");
            b.resistor(x, GROUND, 100.);
            x
        };
        let ip = b.inductor(p, GROUND, 5e-3);
        let is = b.inductor(s, ret, ls);
        b.mutual_inductance("k1", (ip, is), (5e-3, ls), 1.);
        b.capacitor(s, ret, 4e-12);
        b.resistor(s, ret, 4e3);
        b.diode_model(
            s,
            out,
            DiodeModel {
                isat: 1e-12,
                rs: 1.,
                ..Default::default()
            },
        )?;
        b.resistor(out, ret, 23e3);
        let circuit = b.build()?;
        for method in [
            Method::SpiceTrap,
            Method::Gear2,
            Method::BackwardEuler,
            Method::TrBdf2,
        ] {
            let config = Config {
                method,
                ..deck.transient_config()?
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            // Bound the number of steps so a return to tiny steps fails promptly.
            for _ in 0..20_000 {
                let (step, _) = sim.step(8e-6)?;
                let vs = sim.voltage(s) - sim.voltage(ret);
                assert!(
                    (vs - turns * sim.voltage(p)).abs() < 1e-9,
                    "{method:?} {vs}"
                );
                if step.start < 0.5e-6 && step.end >= 0.5e-6 {
                    let u = (0.5e-6 - step.start) / (step.end - step.start);
                    let sample = step.node_at(s, u) - step.node_at(ret, u);
                    assert!((sample - expected).abs() < 1e-3, "{method:?} {sample}");
                }
                if sim.time == 8e-6 {
                    break;
                }
            }
            assert_eq!(sim.time, 8e-6, "{method:?} divider={divider}");
        }
    }
    Ok(())
}

#[test]
fn current_ramp_projects_outgoing_winding_voltage_at_constant_flux() -> Result<()> {
    let c = crate::parse_netlist("I1 0 p PWL(0 0 1u 1m 2u 1m 3u 0)\nL1 p 0 1m")?;
    let p = c.node("p").unwrap();
    let winding = c.branch("l1").unwrap();
    for method in [
        Method::BackwardEuler,
        Method::TrBdf2,
        Method::SpiceTrap,
        Method::Gear2,
    ] {
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method,
                initial_step: 0.25e-6,
                max_step: 0.25e-6,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            for (stop, outgoing) in [(1e-6, 1.), (2e-6, 0.), (3e-6, -1.)] {
                let flux = sim.accepted_charge()[winding.0];
                let step = sim.step(stop)?.0;
                assert!((-1e-3 * step.first[winding.0] - flux).abs() < 1e-18);
                for u in [0., 0.5, 1.] {
                    let v = step.node_at(p, u);
                    assert!((v - outgoing).abs() < 1e-10, "{method:?} {stop} {u} {v}");
                }
                sim.advance(stop)?;
                assert!((sim.voltage(p) - outgoing).abs() < 1e-10);
            }
            assert_eq!(sim.stats.lte_rejected, 0);
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn trap_capacitive_corner_preserves_charge_and_resolves_outgoing_decay() -> Result<()> {
    let c =
        crate::parse_netlist("V1 in 0 PWL(0 0 1u 1 2u 1)\nC1 in out 1n\nC2 out 0 1n\nR1 out 0 1k")?;
    let out = c.node("out").unwrap();
    let branch = c.branch("v1").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-6,
            max_step: 1e-6,
            osdi_workers,
            rtol: 1e-6,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        sim.advance(1e-6)?;
        let v = sim.voltage(out);
        let incoming = sim.x[branch.0];
        let step = sim.step(2e-6)?.0;
        // The two equal plates share the current from the 1 V/us
        // ramp. At the hold only the 2 us natural response remains.
        assert!((step.first[out.0] - v).abs() < 1e-14);
        assert!((step.first[branch.0] + v * 0.5e-3).abs() < 1e-14);
        assert!((step.first[branch.0] - incoming - 0.5e-3).abs() < 1e-13);
        let expected = v * detmath::exp(-(step.end - step.start) / 2e-6);
        assert!((step.last[out.0] - expected).abs() < 1e-6);
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn source_current_long_trap_sine() -> Result<()> {
    let mut c = crate::parse_netlist("V1 p 0 SIN(0 1 1meg)\nC1 p 0 10f\nR1 spare 0 1k")?;
    let branch = c.branch("v1").unwrap();
    let run = |c: &Circuit, osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-9,
            max_step: 48e-9,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        let omega = 1e6 * std::f64::consts::TAU;
        let mut peak = 0_f64;
        while sim.time < 200e-6 {
            let step = sim.step(200e-6)?.0;
            let current = step.last[branch.0];
            peak = peak.max(current.abs());
            assert!((current + 10e-15 * omega * detmath::cos(omega * step.end)).abs() < 1e-15);
        }
        assert!((peak - 10e-15 * omega).abs() < 1e-10);
        assert_eq!(sim.stats.rejection_reasons.ringing, 0);
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(&c, 1)?, run(&c, 20)?);
    // Closing an unrelated contact must not disable plate recovery.
    let x = c.dc(0., &Backend::Sparse)?;
    c.close_contact_at_jump(
        0.,
        c.node("spare").unwrap(),
        crate::GROUND,
        &x,
        &Backend::Sparse,
    )?;
    assert_eq!(run(&c, 1)?, run(&c, 20)?);
    Ok(())
}

#[test]
fn source_current_restart_requires_a_resistive_kcl_row() -> Result<()> {
    let c = crate::parse_netlist(
        "V1 p 0 1\nR1 p q 1k\nVsense 0 q 0\nV2 a 0 1\nC1 a 0 1p\nV3 b 0 0\nI1 b 0 PWL(0 0 1u 1)",
    )?;
    let mask = c.resistively_loaded_branches();
    for (name, expected) in [("v1", true), ("vsense", true), ("v2", false), ("v3", false)] {
        assert_eq!(mask[c.branch(name).unwrap().0], expected, "{name}");
    }
    Ok(())
}

#[test]
fn source_current_quadratic_after_corner() -> Result<()> {
    use crate::{CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Source, GROUND};
    struct Square([Node; 2]);
    impl DeviceEval for Square {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.f[0] = -p.x[1] * p.x[1];
            s.jf[1] = -2. * p.x[1];
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let out = b.node("out");
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![(0., -0.), (91e-9, 0.), (391e-9, 1.)]),
    );
    let branch = b.dependent_voltage("B1", out, GROUND)?;
    b.device(Box::new(Square([branch, input])));
    b.resistor(out, GROUND, 1e3);
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 5e-9,
            max_step: 50e-9,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        sim.advance(91e-9)?;
        sim.controller.next_h = 5e-9;
        sim.step(96e-9)?;
        assert_eq!(sim.controller.charge_history.len(), 1);
        let step = sim.step(106e-9)?.0;
        let u = (100e-9 - step.start) / (step.end - step.start);
        assert!(u > 0. && u < 1., "{step:?}");
        let v = step.node_at(out, u);
        let i = step.node_at(branch, u);
        assert!((v - 0.0009).abs() < 1e-14, "{step:?}");
        assert!((i + v / 1e3).abs() < 1e-16, "{step:?}");
        Ok((sim.trajectory_hash, i.to_bits()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn trap_prescribed_voltage_uses_endpoint_displacement_current() -> Result<()> {
    for (n, bias) in [("0", ""), ("n", "R2 n 0 2k")] {
        let c = crate::parse_netlist(&format!(
            "V1 p {n} SIN(0 1 1meg)\nC1 p {n} 1n\nR1 p {n} 1k\n{bias}"
        ))?;
        let branch = c.branch("v1").unwrap();
        let run = |osdi_workers| -> Result<_> {
            let cfg = Config {
                method: Method::SpiceTrap,
                initial_step: 10e-9,
                max_step: 10e-9,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
            let omega = 1e6 * std::f64::consts::TAU;
            while sim.time < 0.5e-6 {
                let s = sim.step(0.5e-6)?.0;
                for u in [0., 1.] {
                    let phase = omega * s.time_at(u);
                    let (sin, cos) = detmath::sin_cos(phase);
                    let current = -1e-3 * sin - 1e-9 * omega * cos;
                    assert!((s.node_at(branch, u) - current).abs() < 1e-14);
                }
            }
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn adaptive_capacitor_ramp_uses_the_outgoing_source_current() -> Result<()> {
    let c = crate::parse_netlist("V1 p 0 PWL(0 0 1u 1 2u 1 3u 0)\nC1 p 0 1n")?;
    let branch = c.branch("v1").unwrap();
    for method in [Method::BackwardEuler, Method::TrBdf2] {
        let run = |osdi_workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.clone(),
                Config {
                    method,
                    osdi_workers,
                    initial_step: 0.25e-6,
                    max_step: 0.25e-6,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            assert_eq!(sim.x[branch.0], 0.);
            for (time, current) in [(0.5e-6, -1e-3), (1.5e-6, 0.), (2.5e-6, 1e-3)] {
                sim.advance(time)?;
                assert!(
                    (sim.x[branch.0] - current).abs() < 1e-14,
                    "{method:?} at {time}"
                );
            }
            assert_eq!(sim.stats.lte_rejected, 0);
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn source_corner_next_to_stop_preserves_capacitor_current() -> Result<()> {
    let stop = 1e-5_f64;
    let edge = stop.next_down();
    let c = crate::parse_netlist(&format!("V1 p 0 PWL(0 0 {edge:e} 1)\nC1 p 0 1n"))?;
    let branch = c.branch("v1").unwrap();
    for method in [
        Method::BackwardEuler,
        Method::SpiceTrap,
        Method::Gear2,
        Method::TrBdf2,
    ] {
        let config = Config {
            method,
            initial_step: 1e-6,
            max_step: 1e-6,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        sim.advance(stop)?;
        assert_eq!(sim.time, stop);
        let current = sim.x[branch.0];
        assert!((current + 1e-4).abs() < 1e-15, "{method:?}: {current}");
        // Ten binary64 steps capped at 1e-6 fall short of this stop.
        // Split the last interval to avoid a cancellation-prone tail.
        assert_eq!(sim.stats.accepted, 11);
    }
    Ok(())
}

#[test]
fn adaptive_line_splits_snapped_stops_and_rounded_horizons() -> Result<()> {
    let run = |osdi_workers| -> Result<_> {
        let c = crate::parse_netlist(
            "V1 src 0 PULSE(0 1 1n 2n 2n 5n 20n)\nRs src a 50\nT1 a 0 b 0 Z0=50 TD=2n\nRl b 0 50",
        )?;
        let td = c.line_step_limit();
        let mut sim = Simulator::new(
            c,
            Config {
                initial_step: td,
                max_step: td,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let stop = td.next_up();
        assert_eq!(sim.trial_target(stop, None), 0.5 * td);
        assert_eq!(sim.trial_target(stop, Some(4e-9)), 0.5 * td);
        assert_eq!(sim.trial_target(4e-9, None), td);
        assert_eq!(sim.trial_target(td, Some(td)), td);
        let corner = 1e-9 + td;
        assert_eq!(sim.step(corner)?.0.end, 1e-9);
        assert_eq!(sim.circuit.next_break(sim.time), Some(corner));
        assert!(corner - sim.time > td);
        for _ in 0..2 {
            let (step, _) = sim.step(corner)?;
            assert!((sim.config.min_step..=td).contains(&(step.end - step.start)));
        }
        assert_eq!(sim.time, corner);
        assert_eq!(sim.stats.rejection_reasons.bound_step, 0);
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn realized_endpoint_respects_max_step_after_rounding_and_snapping() -> Result<()> {
    let start = (1_u64 << 38) as f64;
    let raw = 0.9998779296875;
    let max_step = 0.9999847412109375;
    let rounded = start + 1.;
    assert_eq!(start + max_step, rounded);
    for (step_ladder, adaptive, limit) in [
        (true, true, start + 4.),
        (false, true, rounded),
        (false, false, rounded),
    ] {
        let mut sim = Simulator::new(
            crate::parse_netlist("V1 in 0 1")?,
            Config {
                step_ladder,
                adaptive,
                initial_step: raw,
                max_step,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.time = start;
        sim.accepted.time = start;
        let step = sim.step(limit)?.0;
        assert!(step.end - step.start <= max_step);
        if step_ladder {
            assert_eq!(step.end, rounded.next_down());
        } else {
            assert_eq!(step.end, start + 0.5);
        }
    }
    Ok(())
}

#[test]
fn endpoint_snap_is_bounded_by_the_current_step() -> Result<()> {
    let c = crate::parse_netlist("V1 in 0 1")?;
    let mut sim = Simulator::new(
        c,
        Config {
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.time = 1.;
    let h = 32. * f64::EPSILON;
    sim.controller.next_h = h;
    sim.step(1. + 3. * h)?;
    assert_eq!(sim.time, 1. + h);
    let near = sim.time + 1.125 * h;
    sim.step(near)?;
    assert_eq!(sim.time, near);
    Ok(())
}

#[test]
fn fixed_mesh_crosses_redundant_post_startup_source_knots() -> Result<()> {
    let c = crate::parse_netlist(
        "V1 p 0 PWL(0 0 1 1 1.4 1 2.5 1)\nV2 q 0 PULSE(2 2 0.1 0.1 0.1 0.2 0.5)",
    )?;
    assert_eq!(c.next_break(0.), Some(0.1));
    let mut sim = Simulator::new(
        c,
        Config {
            initial_step: 0.1,
            max_step: 1.,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(1.)?;
    assert!(sim.circuit.autonomous_after(sim.time));
    assert!(sim.circuit.next_break(1.).is_some_and(|t| t < 2.));
    assert_eq!(sim.fixed_mesh_step(2.)?.end, 2.);
    Ok(())
}

#[test]
fn time_only_charge_controls_embedded_startup_and_history_lte() -> Result<()> {
    use crate::{CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};

    struct TimeCharge([Node; 1], f64);
    impl DeviceEval for TimeCharge {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn charge_conserving_terminals(&self) -> bool {
            false
        }
        fn charge_entry(&self, _: usize, _: usize) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
            let t = (p.time - self.1).max(0.);
            stamp.q[0] = 1e-6 * t.powi(3);
            stamp.dq_dt.push(3e-6 * t.powi(2));
            EvalFlags::default()
        }
    }

    for (method, history) in [
        (Method::TrBdf2, 0),
        (Method::Gear2, 0),
        (Method::Gear2, 2),
        (Method::SpiceTrap, 2),
        (Method::SpiceTrap, 1),
        (Method::SpiceTrap, 0),
    ] {
        let onset = f64::from(history.max(1));
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, crate::GROUND, 1.);
        b.device(Box::new(TimeCharge([p], onset)));
        let c = b.build()?;
        assert!(!c.differential(p.0));
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                method,
                initial_step: 1.,
                max_step: 1.,
                // Voltage interpolation alone easily passes on this 1-ohm load.
                atol: 1.,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(f64::from(history))?;
        assert_eq!(sim.controller.charge_history.len(), history as usize);
        let trial = sim
            .trial(onset + 1., method, false, true, &[])
            .map_err(|e| e.diagnose(&c))?;
        assert!(
            trial.error > 1.,
            "{method:?}, history={history}: {}",
            trial.error
        );
        if history == 1 {
            sim.step(onset + 1.)?;
            assert!(sim.stats.lte_rejected > 0 && sim.time < onset + 1.);
        }
    }

    struct CurrentStep([Node; 2]);
    impl DeviceEval for CurrentStep {
        fn behavioral_source(&self) -> Option<&str> {
            Some("Bstep")
        }
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
            let i = if p.time > 1. { 2. / 3. } else { 0.5 };
            stamp.f.copy_from_slice(&[i, -i]);
            EvalFlags::default()
        }
    }

    // Q(t) with no dQ/dV takes the voltage stencil on both a native
    // switch pin and a behavioral jump. At the edge the stage equals
    // the new endpoint, but the first trial must retain the full defect.
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, crate::GROUND, 1.);
    b.device(Box::new(CurrentStep([crate::GROUND, out])));
    let (native, _, pin) = native_switch_divider(crate::Source::Dc(1.), 1)?;
    for (mut b, out) in [(native, pin), (b, out)] {
        b.device(Box::new(TimeCharge([out], 2.)));
        let c = b.build()?;
        assert!(c.trap_storage(out.0) && !c.differential(out.0));
        let run = |osdi_workers| -> Result<_> {
            let config = switch_config(Method::BackwardEuler, 0.125, osdi_workers);
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            sim.advance(1.)?;
            assert!((sim.voltage(out) - 0.5).abs() < 1e-12);
            let resolution = sim.behavioral_step_resolution();
            let end = 1. + 0.5 * resolution;
            let trial = sim
                .trial(end, Method::BackwardEuler, false, false, &[])
                .map_err(|e| e.cause)?;
            let tol = sim.config.atol + sim.config.rtol * 2. / 3.;
            assert!(trial.algebraic_only);
            assert!((trial.error * tol - 1. / 12.).abs() < 1e-12);
            let rejected = sim.stats.lte_rejected;
            let edge = sim.step(1.25)?.0;
            assert!(sim.stats.lte_rejected > rejected);
            assert!((0.01 * resolution..=resolution).contains(&(edge.end - edge.start)));
            let right = sim.voltage(out);
            assert!((right - 2. / 3.).abs() < 1e-12);
            sim.advance(1.25)?;
            assert_eq!(sim.time, 1.25);
            assert!((sim.voltage(out) - 2. / 3.).abs() < 1e-12);
            let values = [trial.error, edge.end, right, sim.voltage(out)];
            Ok((values.map(f64::to_bits), sim.trajectory_hash))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn mixed_charge_trap_defect_matches_cubic_before_and_after_history_fills() -> Result<()> {
    use crate::{CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Source};

    // Along the imposed ramp V=t, Q=t*V² is cubic. At any fixed V
    // its third time derivative vanishes.
    struct MixedCharge([Node; 1]);
    impl DeviceEval for MixedCharge {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn charge_conserving_terminals(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
            let v = p.x[0];
            stamp.q[0] = 1e-6 * p.time * v * v;
            stamp.jq[0] = 2e-6 * p.time * v;
            stamp.dq_dt.push(1e-6 * v * v);
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let p = b.node("ramp");
    b.voltage(p, crate::GROUND, Source::Pwl(vec![(0., 0.), (5., 5.)]));
    b.device(Box::new(MixedCharge([p])));
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::SpiceTrap,
            // Seed exactly one history sample before probing the cubic.
            min_step: 1.,
            initial_step: 1.,
            max_step: 2.,
            trtol: Some(1e9),
            rtol: 1e-15,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(1.)?;
    for (history, end) in [(1, 1.75), (2, 3.)] {
        assert_eq!(sim.controller.charge_history.len(), history);
        sim.config.trtol = Some(1.);
        for (preset, factor) in [
            (ErrPreset::Liberal, 1. / 12.),
            (ErrPreset::Moderate, 1. / 12.),
            (ErrPreset::Conservative, 0.5),
        ] {
            sim.config.errpreset = preset;
            let trial = sim
                .trial(end, Method::SpiceTrap, false, true, &[])
                .map_err(|e| e.diagnose(&sim.circuit))?;
            let h = end - sim.time;
            let expected = factor * 1e-6 * h * h / (sim.circuit.flow_atol(p.0) * preset.budget());
            assert!(
                (trial.error / expected - 1.).abs() < 1e-6,
                "{preset:?} history={history}: {} vs {expected}",
                trial.error
            );
        }
        if history == 1 {
            sim.config.trtol = Some(1e9);
            sim.advance(end)?;
        }
    }
    Ok(())
}

#[test]
fn linear_trap_bounds_biased_startup_and_history_charge() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};

    let mut b = CircuitBuilder::new();
    let input = b.node("input");
    let out = b.node("out");
    b.voltage(input, GROUND, Source::Pwl(vec![(0., 10.), (1., 10.01)]));
    b.resistor(input, out, 1.);
    b.capacitor(out, GROUND, 1.);
    b.charge_atol(out, 2e-8);
    let c = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            osdi_workers,
            initial_step: 0.01,
            max_step: 0.1,
            errpreset: ErrPreset::Conservative,
            trtol: Some(1.),
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        let tol = sim.history_rate_tolerance(out.0, Some(1.), 0.01, 10., 0.01);
        assert!((tol - (4e-6 + c.flow_atol(out.0))).abs() < 1e-18);
        let step = sim.step(1.)?.0;
        assert!(step.end < 0.01);
        sim.advance(1.)?;
        let expected = 10. + 0.01 * detmath::exp(-1.);
        assert!(
            (sim.voltage(out) - expected).abs() < 2e-6,
            "{}",
            sim.voltage(out)
        );
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn bias_control_follows_a_tone_added_on_replay() -> Result<()> {
    let c = crate::parse_netlist(
        "R1 a 0 1k\nC1 a 0 1n\nS1 a 0 ctl 0 1 1meg 0.5 0\nV1 ctl 0 SIN(0 0.1 1meg)",
    )?;
    let a = c.node("a").unwrap();
    let config = Config {
        method: Method::SpiceTrap,
        ..Default::default()
    };
    let original = Simulator::new(c, config, vec![], true)?;
    assert!(!original.limit_dc_bias());
    let mark = original.snapshot()?;
    let mut replay = original.replay(&mark)?;
    let tone = crate::AnalyticWaveform::parse("sin", &[0., 1e-3, 1e6], 1e-8, 1e-5)?;
    replay
        .circuit
        .add_test_tone(a, crate::Source::Analytic(tone));
    assert!(replay.limit_dc_bias());
    assert!(!original.limit_dc_bias());
    Ok(())
}

#[test]
fn capacitor_history_uses_branch_voltage_resolution_near_zero() -> Result<()> {
    let build = |load: &str| {
        let c = crate::parse_netlist(&format!("C1 a 0 1f\nC2 a 0 1p\n{load}"))?;
        let config = Config {
            method: Method::SpiceTrap,
            atol: 1e-6,
            ..Default::default()
        };
        Simulator::new(c, config, vec![], true)
    };
    let sim = build("S1 a 0 ctl 0 1k 1meg 0.5 0\nV1 ctl 0 0")?;
    let row = sim.circuit.node("a").unwrap().0;
    for cap in [1e-15, 1e-12] {
        for h in [1e-13, 1e-8] {
            // At rest the allowed charge is C * VNTOL, even when
            // ABSTOL * h is much smaller or larger. At 1 V the
            // branch's own relative charge scale takes over.
            let tol = |q| sim.history_rate_tolerance(row, Some(cap), h, q, 0.);
            assert_eq!(tol(0.), cap * sim.config.atol / h);
            assert_eq!(tol(cap), sim.config.rtol * cap / h);
        }
    }

    // A linear RC retains its relative reference on the first
    // history stencil of a source ramp, even at very small charge.
    let linear = build("R1 in a 1k\nV1 in 0 0")?;
    let row = linear.circuit.node("a").unwrap().0;
    let (cap, h) = (1e-12, 1e-13);
    assert_eq!(
        linear.history_rate_tolerance(row, Some(cap), h, 0., 0.),
        linear.config.rtol * (cap * linear.config.atol) / h
    );
    Ok(())
}

#[test]
fn compact_history_matches_unfiltered_dd3_bits() -> Result<()> {
    let c = crate::parse_netlist(
        "V1 in 0 1
         R1 in a 1k
         R2 a b 2k
         R3 b c 500
         C1 a 0 1p
         C2 0 b 2p
         C3 b c 0.3p
         C4 c 0 0.5p",
    )?;
    let plan = c.history_lte();
    let rows: Vec<_> = (0..c.truncation_size())
        .filter(|&i| c.history_storage_row(i))
        .map(|i| (i, c.linear_capacitance(i)))
        .collect();
    assert!(!rows.is_empty() && rows.len() < c.truncation_size());
    assert_eq!(&*plan.rows, rows);
    let b = c.node("b").unwrap();
    let other = c.node("c").unwrap();
    assert_eq!(
        &*plan.caps,
        &[
            (crate::GROUND, b, 2e-12, b.0),
            (b, other, 0.3e-12, b.0),
            (other, crate::GROUND, 0.5e-12, other.0),
        ]
    );
    let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
    for method in [Method::SpiceTrap, Method::Gear2, Method::TrBdf2] {
        sim.config.method = method;
        for (restart, trtol) in [(false, None), (true, None), (false, Some(2.7))] {
            sim.config.trtol = trtol;
            for [h, h1, h2] in [[0.125, 0.125, 0.25], [1.1e-11, 3.7e-12, 2.2e-11]] {
                let score = sim.history_scorer(method, restart, [h, h1, h2]);
                for (i, cap) in rows
                    .iter()
                    .copied()
                    .chain([(b.0, Some(2e-12)), (other.0, None)])
                {
                    for q in [[-0., 0., -0., 0.], [2.3e-12, -1.7e-12, 5.6e-13, 0.]] {
                        let [last, start, prev, old]: [f64; 4] = q;
                        let d0 = (last - start) / h;
                        let d1 = (start - prev) / h1;
                        let d2 = (prev - old) / h2;
                        let dd0 = (d0 - d1) / (h + h1);
                        let dd1 = (d1 - d2) / (h1 + h2);
                        let dd3 = ((dd0 - dd1) / (h + h1 + h2)).abs();
                        let spice = method == Method::SpiceTrap;
                        let defect = if restart {
                            0.5 * h * dd0.abs()
                        } else if method == Method::Gear2 {
                            h * (h + h1) * dd3
                        } else {
                            (if spice { 1. / 12. } else { 0.5 }) * h * h * dd3
                        };
                        let tol = sim.history_rate_tolerance(
                            i,
                            cap,
                            h,
                            last.abs().max(start.abs()),
                            d0.abs().max(d1.abs()),
                        );
                        let expected =
                            defect / (trtol.unwrap_or(if spice { 7. } else { 1. }) * tol);
                        assert_eq!(
                            score(
                                i,
                                q,
                                &HistoryTolerance::new(&sim.circuit, i, cap, &sim.config)
                            )
                            .2
                            .to_bits(),
                            expected.to_bits()
                        );
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn compact_history_scores_cancelling_native_charge_slots_at_zero_ulp() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};

    let mut b = CircuitBuilder::with_mock_model("time_charge")?;
    let pad = b.node("pad");
    let idle = b.node("idle");
    b.resistor(idle, GROUND, 1.);
    // Opposite cubic charges cancel in KCL. Only the local slots can
    // detect their onset after the two flat history intervals.
    for pins in [[pad, GROUND], [GROUND, pad]] {
        b.add_osdi_instance("resistor", &[], &[], &[], &pins, 27.)?;
    }
    let c = b.build()?;
    let first = c.initial().len();
    let rows: Vec<_> = (0..c.truncation_size())
        .filter(|&i| c.history_storage_row(i))
        .map(|i| (i, c.linear_capacitance(i)))
        .collect();
    assert_eq!(&*c.history_lte().rows, rows);
    assert_eq!(
        &rows[..],
        &[(pad.0, None), (first, None), (first + 1, None)]
    );
    let run = |osdi_workers| -> Result<_> {
        let method = Method::SpiceTrap;
        let config = Config {
            method,
            osdi_workers,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        sim.advance(2.)?;
        assert_eq!(sim.controller.charge_history.len(), 2);
        let trial = sim
            .trial(3., method, false, true, &[])
            .map_err(|e| e.diagnose(&c))?;
        let q = sim.scratch.endpoint.native_truncation.as_deref().unwrap();
        assert_eq!(&q[first..], &[1e-6, -1e-6]);
        assert_eq!(sim.scratch.endpoint.charge[pad.0], 0.);
        let score = sim.history_scorer(method, false, [1.; 3]);
        let expected = max_lte(rows.iter().map(|&(i, cap)| {
            score(
                i,
                [q[i], 0., 0., 0.],
                &HistoryTolerance::new(&sim.circuit, i, cap, &sim.config),
            )
        }));
        assert!(expected > 1.);
        assert_eq!(trial.error.to_bits(), expected.to_bits());
        Ok(trial.error.to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn compact_history_adaptive_steps_match_at_zero_ulp() -> Result<()> {
    let c = crate::parse_netlist(
        "I1 0 a PWL(0 0 1n 1m)
         R1 a 0 1k
         R2 a b 2k
         R3 b c 500
         C1 a 0 1p
         C2 0 b 2p
         C3 b c 0.3p
         C4 c 0 0.5p",
    )?;
    for method in [Method::SpiceTrap, Method::Gear2] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                initial_step: 2e-12,
                max_step: 1e-10,
                ..Config::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut steps = Vec::new();
            while sim.time < 1e-9 {
                let (step, _) = sim.step(1e-9)?;
                steps.push((step.end.to_bits(), sim.stats.rejected, sim.trajectory_hash));
            }
            Ok(steps)
        };
        let reference = run(1)?;
        // Recorded with the original unfiltered DD3 loop. The digest
        // includes the time and all state bits at every accepted step.
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        {
            let expected = if method == Method::SpiceTrap {
                (39, 4, 0x98d6_1c2b_d531_30cc)
            } else {
                (211, 5, 0x0351_7f40_3fd6_18c3)
            };
            let &(_, rejected, hash) = reference.last().unwrap();
            assert_eq!((reference.len(), rejected, hash), expected);
        }
        assert_eq!(run(12)?, reference);
        assert_eq!(run(20)?, reference);
    }
    Ok(())
}

#[test]
fn ringing_screen_preserves_strict_signs_and_partial_blocks() {
    let tiny = f64::from_bits(1);
    let mut plan = RingingRows {
        topology: Arc::new(()),
        atol: 0.,
        rows: (0..19).collect(),
        floors: vec![0.; 19],
        plate: (0..19).collect(),
        candidates: vec![u8::MAX; 19],
        kinds: vec![MidpointRow::Differential; 19],
        decay: Vec::new(),
        prepared: true,
    };
    let start = [0.; 19];
    let mut old = [0.; 19];
    let end = [tiny; 19];
    let mut rate = [-0.; 19];
    let mut flow = [0.; 19];
    for i in [0, 7, 8, 15, 18] {
        old[i] = tiny;
    }
    plan.floors[7] = tiny;
    plan.floors[8] = f64::INFINITY;
    rate[2] = tiny;
    flow[2] = tiny;
    flow[4] = -tiny;
    rate[17] = -tiny;
    flow[17] = -tiny;
    let buffer = plan.candidates.as_ptr();
    let mut visited = Vec::new();
    let fill = |plan: &mut RingingRows, x: &[f64]| {
        for i in 0..19 {
            let delta = x[i] - start[i];
            plan.candidates[i] = turn_candidate(
                delta,
                plan.floors[i],
                opposite_signs(delta, start[i] - old[i]),
                rate[i],
                flow[i],
            );
        }
    };
    fill(&mut plan, &end);
    plan.candidates[15] = COUPLED_TURN;
    assert!(!plan.any_turn(|i| {
        visited.push(i);
        false
    }));
    assert_eq!(visited, [0, 2, 15, 17, 18]);
    fill(&mut plan, &start);
    assert!(!plan.any_turn(|_| panic!("stale turn")));
    assert_eq!(buffer, plan.candidates.as_ptr());
}

#[test]
fn charge_history_only_measures_storage_rows() -> Result<()> {
    let c = crate::parse_netlist("V1 in 0 0\nR1 in out 1\nC1 out 0 1")?;
    let algebraic = c.node("in").unwrap().0;
    let storage = c.node("out").unwrap().0;
    let mut sim = Simulator::new(
        c,
        Config {
            method: Method::SpiceTrap,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(2.)?;
    assert_eq!(sim.scratch.ringing_rows.as_ref().unwrap().rows, [storage]);
    // Give either row the same curvature in the oldest sample.
    let trial_error = |sim: &mut Simulator| {
        sim.trial(3., Method::SpiceTrap, false, true, &[])
            .map(|trial| trial.error)
            .map_err(|e| e.diagnose(&sim.circuit))
    };
    Arc::make_mut(&mut sim.controller.charge_history[0].q)[algebraic] = 1.;
    assert_eq!(trial_error(&mut sim)?, 0.);
    Arc::make_mut(&mut sim.controller.charge_history[0].q)[storage] = 1.;
    assert!(trial_error(&mut sim)? > 1.);
    Ok(())
}

#[test]
fn rejected_lte_rankings_reuse_buffers_without_stale_rows() -> Result<()> {
    let circuit = crate::parse_netlist("V1 in 0 1")?;
    let measure = |scratch: &mut LteScratch, rows, workers, peak| -> Result<_> {
        let (error, failure) = measure_lte(
            scratch,
            rows,
            workers,
            |range| range.map(|i| (LteKind::Charge, i, if i == peak { 9. } else { 2. })),
            std::iter::empty(),
            1.,
            false,
        )?;
        assert_eq!(error, 9.);
        let mut history = crate::FailureHistory::default();
        history.record(1., 1., Failure::Lte(failure.unwrap()));
        Ok(history.postmortem(&circuit).unwrap())
    };
    let mut scratch = LteScratch::default();
    let n = 20 * CHUNK_ROWS + 3;
    let first = measure(&mut scratch, n, 20, n - 1)?;
    let maxima = scratch.maxima.as_ptr();
    let rankings = scratch.rankings.as_ptr();
    for rows in [CHUNK_ROWS + 1, n] {
        scratch.maxima.fill(Continue(f64::INFINITY));
        let retry = measure(&mut scratch, rows, 20, 0)?;
        assert_ne!(first, retry);
        assert_eq!(retry, measure(&mut LteScratch::default(), rows, 1, 0)?);
        assert_eq!(scratch.maxima.as_ptr(), maxima);
        assert_eq!(scratch.rankings.as_ptr(), rankings);
    }
    Ok(())
}

#[test]
fn passing_lte_stencil_runs_once_even_at_the_boundary() {
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
    let visits = AtomicUsize::new(0);
    let n = 2 * CHUNK_ROWS + 3;
    let scores = |rows: Range<usize>| {
        rows.map(|i| {
            visits.fetch_add(1, Relaxed);
            (LteKind::Algebraic, i, [0.25, 1., 0.5][i % 3])
        })
    };
    let mut scratch = LteScratch::default();
    let (error, failure) =
        measure_lte(&mut scratch, n, 3, scores, std::iter::empty(), 1., false).unwrap();
    assert_eq!(error, 1.);
    assert!(failure.is_none());
    assert_eq!(visits.swap(0, Relaxed), n);
    assert!(
        measure_lte(&mut scratch, n, 3, scores, std::iter::empty(), 0.5, false)
            .unwrap()
            .1
            .is_some()
    );
    assert_eq!(visits.load(Relaxed), 2 * n);
    let (error, rejected) = measure_lte(
        &mut scratch,
        0,
        3,
        scores,
        std::iter::once((LteKind::Charge, 0, f64::NAN)),
        1.,
        false,
    )
    .unwrap();
    assert_eq!(error, f64::INFINITY);
    assert!(rejected.is_some());
}

#[test]
fn marks_share_observations_until_write_and_reject_foreign_restore() -> Result<()> {
    let c = crate::parse_netlist("V1 in 0 1")?;
    let mut sim = Simulator::new(c.clone(), Config::default(), vec![], true)?;
    sim.current_probes
        .push(CurrentProbe::new(Node(0), crate::GROUND, 1.));
    let mark = sim.snapshot()?;
    assert!(Arc::ptr_eq(&sim.guards.0, &mark.guards.0));
    assert!(Arc::ptr_eq(&sim.reports.0, &mark.reports.0));
    assert!(Arc::ptr_eq(&sim.current_probes.0, &mark.probes.0));
    assert!(Arc::ptr_eq(
        &sim.controller.charge_history.0,
        &mark.controller.charge_history.0
    ));
    assert!(Arc::ptr_eq(&sim.accepted.q, &mark.q));
    sim.advance(1e-12)?;
    assert_eq!(mark.probes[0].charge, 0.);
    sim.restore(&mark)?;
    assert!(Arc::ptr_eq(&sim.current_probes.0, &mark.probes.0));
    let mut other = Simulator::new(c, Config::default(), vec![], true)?;
    assert!(other.restore(&mark).is_err());
    Ok(())
}

#[test]
fn both_implicit_stages_have_the_same_charge_coefficient() {
    let h = 0.37;
    let tr = 2. / (GAMMA * h);
    let bdf = (2. - GAMMA) / ((1. - GAMMA) * h);
    assert!((tr - bdf).abs() < 4. * f64::EPSILON * tr);
    let c = crate::parse_netlist("C1 out 0 1\nI1 0 out PWL(0 0 1 1)").unwrap();
    let config = Config {
        initial_step: h,
        max_step: h,
        adaptive: true,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], false).unwrap();
    let (step, _) = sim.step(h).unwrap();
    for u in [0., 0.3, GAMMA, 0.8, 1.] {
        assert!((step.node_at(Node(0), u) - 0.5 * (u * h).powi(2)).abs() < 1e-15)
    }
    assert_eq!(sim.stats.rejected, 0);
}

#[test]
fn memoryless_chain_propagates_through_a_single_edge() -> Result<()> {
    let mut deck = String::from(
        ".model n nmos vto=0.5 kp=100u
         .model p pmos vto=-0.5 kp=50u
         Vdd d 0 1.8
         V1 n0 0 pulse(0 1.8 1u 1n 1n 1 2)\n",
    );
    for i in 0..100 {
        let j = i + 1;
        deck.push_str(&format!(
            "MN{j} n{j} n{i} 0 0 n w=1u l=1u\nMP{j} n{j} n{i} d d p w=2u l=1u\n"
        ));
    }
    let c = crate::parse_netlist(&deck)?;
    let out = c.node("n100").unwrap();
    let config = Config {
        method: Method::SpiceTrap,
        initial_step: 1e-9,
        max_step: 1e-8,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], true)?;
    assert!(sim.voltage(out).abs() < 1e-6);
    sim.advance(1.1e-6)?;
    assert!((sim.voltage(out) - 1.8).abs() < 1e-6);
    Ok(())
}

#[test]
fn battery_capacitor_roundoff_does_not_collapse_trap_steps() -> Result<()> {
    for (drive, expected) in [
        ("Va a 0 3.96\nVg g 0 9", 3.96),
        (
            "Va s 0 3.96\nR0 s a 90m\nVg g 0 5\nI1 b 0 pulse(0.1 2 1 1m 1m 0.5 2)",
            3.77594,
        ),
    ] {
        let deck = crate::parse_spice_str(
            &format!("battery\n{drive}\nR2 a b 40m\nC2 a b 30000\nCg g b 1n\n.tran 20m 4"),
            None,
        )?;
        let c = deck.builtin_builder()?.build()?;
        let b = c.node("b").unwrap();
        let mut sim = Simulator::new(c, deck.transient_config()?, vec![], true)?;
        let mut min = sim.voltage(b);
        for _ in 0..1000 {
            if sim.time == 4. {
                break;
            }
            sim.step(4.)?;
            min = min.min(sim.voltage(b));
        }
        assert_eq!(sim.time, 4.);
        assert!((min - expected).abs() < 1e-5, "{min}");
    }
    Ok(())
}

#[test]
fn switch_jump_keeps_a_separate_loaded_diode_in_balance() -> Result<()> {
    // References from the same diode circuit without the switch.
    for (model, load, reference) in [
        (
            "is=1e-8 cjo=100p rs=50m",
            "Cd d 0 100n\nCw w 0 1f",
            0.400804,
        ),
        ("is=1e-8 cjo=1n rs=50m", "Cd d 0 100n\nCw w 0 1f", 0.157570),
        ("is=1e-14 cjo=1n rs=5", ".options cshunt=1f", 0.155112),
    ] {
        let deck = crate::parse_spice_str(
            &format!(
                "independent switch and diode
             Vm ma 0 pulse(0 1 .3u 1n 1n .4u 1u)
             Vd d 0 1
             S1 d b ma 0 sw
             R1 b 0 1k
             .model sw sw(vt=.5 vh=0 ron=1k roff=1e9)
             V2 u 0 sin(0 1 1meg)
             D2 u w d
             R2 w 0 1k
             {load}
             .model d d({model})
             .tran 10n 5u"
            ),
            None,
        )?;
        let c = deck.builtin_builder()?.build()?;
        let w = c.node("w").unwrap();
        let mut sim = Simulator::new(c, deck.transient_config()?, vec![], true)?;
        sim.advance(5e-6)?;
        let v = sim.voltage(w);
        assert!((v - reference).abs() < 5e-5, "{model}: {v}");
    }
    Ok(())
}

#[test]
fn switch_settlement_reaches_the_end_of_a_deep_chain() -> Result<()> {
    let mut deck = String::from("V1 n0 0 1\nVd d 0 1\n.model sm sw vt=0.5 vh=0.1 ron=1 roff=1e9\n");
    for i in 0..100 {
        let j = i + 1;
        deck.push_str(&format!("S{j} d n{j} n{i} 0 sm\nR{j} n{j} 0 1k\n"));
    }
    let mut c = crate::parse_netlist(&deck)?;
    let out = c.node("n100").unwrap();
    let on = 1000. / 1001.;
    let sim = Simulator::new(c.clone(), Config::default(), vec![], true)?;
    assert!((sim.voltage(out) - on).abs() < 1e-12);
    let sweep = c.dc_sweep_values("v1", &[1., 0.], &Backend::Auto)?;
    assert!((sweep[0].x[out.0] - on).abs() < 1e-12);
    assert!((sweep[1].x[out.0] - 1000. / (1e9 + 1000.)).abs() < 1e-12);
    let bias = c.operating_point(None, None, &Backend::Auto)?;
    assert!((bias[out.0] - on).abs() < 1e-12);
    Ok(())
}

// Measured on base/v0.76.0 (c48c0d3), Linux x86_64. Eight independent
// diode clamp transients exercise the sine source, junction current and
// nonlinear charge. Each lane owns a corner even on the first batch.
#[test]
fn diode_clamp_rebaseline_and_worker_identity() -> Result<()> {
    fn sweep(workers: usize) -> Result<Vec<(Vec<f64>, u64)>> {
        crate::BranchPool::map_sweep(
            8,
            workers,
            || Ok(()),
            |_, corner| {
                let r = 600 + 100 * corner;
                let circuit = crate::parse_netlist(&format!(
                    "Vin in 0 SIN(0.35 0.45 1G)\n\
                     R1 in out {r}\nC1 out 0 30f\nD1 out 0 clamp\n\
                     .model clamp D(IS=2e-14 CJO=8f M=0.37 TT=2p)"
                ))?;
                let out = circuit.node("out").unwrap().0;
                let config = Config {
                    initial_step: 1e-12,
                    max_step: 5e-12,
                    osdi_workers: workers,
                    ..Config::default()
                };
                let mut sim = Simulator::new(circuit, config, vec![], true)?;
                let mut volts = vec![sim.x[out]];
                for i in 1..=64 {
                    sim.advance(i as f64 * 1.5625e-11)?;
                    volts.push(sim.x[out]);
                }
                Ok((volts, sim.trajectory_hash))
            },
        )
    }

    // One comparator bit every 15.625 ps. Interpolate both 0.45 V crossings
    // on that same grid so an adaptive mesh change cannot hide an edge.
    const BASE: [(u64, [f64; 2]); 8] = [
        (0x000000007ffffff8, [57.589638959001114, 485.0663023784617]),
        (0x000000007ffffff8, [60.61025765613075, 487.62867124819917]),
        (0x000000007ffffff0, [63.49318961039642, 490.0494559913508]),
        (0x000000007ffffff0, [66.17291949973443, 492.36063403122677]),
        (0x000000007ffffff0, [68.74077230474012, 494.58454105831004]),
        (0x000000007ffffff0, [71.2233052303987, 496.736912927889]),
        (0x000000007ffffff0, [73.63944722945676, 498.828899956838]),
        (0x00000000fffffff0, [76.00333120046187, 500.7659198320354]),
    ];
    let reference = sweep(1)?;
    for workers in [4, 8] {
        for ((samples, digest), (other, other_digest)) in reference.iter().zip(sweep(workers)?) {
            assert_eq!(
                *digest, other_digest,
                "{workers} workers: accepted trajectory"
            );
            assert!(samples
                .iter()
                .map(|x| x.to_bits())
                .eq(other.iter().map(|x| x.to_bits())));
        }
    }
    let mut code_diffs = 0;
    let mut max_shift_ps = 0.0_f64;
    for ((samples, _), (expected, base_edges)) in reference.iter().zip(BASE) {
        let high = |v: f64| v >= 0.45;
        let codes = samples[1..]
            .iter()
            .enumerate()
            .fold(0_u64, |word, (i, &v)| word | (u64::from(high(v)) << i));
        code_diffs += (codes ^ expected).count_ones();
        let mut edges = samples
            .windows(2)
            .enumerate()
            .filter(|(_, pair)| high(pair[0]) != high(pair[1]))
            .map(|(i, pair)| (i as f64 + (0.45 - pair[0]) / (pair[1] - pair[0])) * 15.625);
        for baseline in base_edges {
            let shift = (edges.next().expect("missing edge") - baseline).abs();
            assert!(shift.is_finite());
            max_shift_ps = max_shift_ps.max(shift);
        }
        assert!(edges.next().is_none(), "extra edge");
    }
    eprintln!(
        "1T/4T/8T 0 ULP, base/v0.76.0 code diffs {code_diffs}, max edge shift {max_shift_ps:e} ps"
    );
    assert_eq!(code_diffs, 0);
    assert!(max_shift_ps <= 0.05);
    Ok(())
}

fn convergence_run(deck: &str, method: Method, workers: usize) -> Result<(Simulator, f64)> {
    let deck = crate::parse_spice_str(deck, None)?;
    let c = deck.builtin_builder()?.build()?;
    let config = Config {
        method,
        osdi_workers: workers,
        ..deck.transient_config()?
    };
    Ok((
        Simulator::new(c, config, vec![], true)?,
        deck.tran.unwrap().1,
    ))
}

#[test]
fn issue_2242_stationary_series_diffusion_charge() -> Result<()> {
    for count in [10, 40] {
        let mut deck = format!("{count} diodes in series, constant 1 A\nI1 0 out 1\n");
        let mut prev = "0".to_string();
        for k in 1..=count {
            let pin = if k == count {
                "out".into()
            } else {
                format!("n{k}")
            };
            deck.push_str(&format!("D{k} {pin} {prev} dm\n"));
            prev = pin;
        }
        if count == 10 {
            deck.push_str("C1 out 0 1u\n");
        }
        deck.push_str(".model dm d(is=1e-14 cjo=1p tt=1n)\n.tran 1u 50u\n.end");
        for method in [Method::SpiceTrap, Method::Gear2, Method::TrBdf2] {
            let run = |workers| -> Result<_> {
                let (mut sim, stop) = convergence_run(&deck, method, workers)?;
                let out = sim.circuit.node("out").unwrap();
                let dc = sim.voltage(out);
                assert!((dc / count as f64 - 0.833787).abs() < 1e-6, "{dc}");
                while sim.time < stop {
                    sim.step(stop)?;
                    assert!((sim.voltage(out) - dc).abs() < 1e-9);
                    assert!(sim.stats.accepted <= 64, "{count} {method:?}");
                }
                Ok((
                    sim.trajectory_hash,
                    sim.stats.accepted,
                    sim.voltage(out).to_bits(),
                ))
            };
            let serial = run(1)?;
            assert_eq!(serial, run(4)?);
            assert_eq!(serial, run(8)?);
        }
    }
    Ok(())
}

#[test]
fn issue_2242_stationary_pv_bypass_junctions() -> Result<()> {
    let mut deck = String::from("60 photovoltaic cells with bypass diodes\n");
    let mut prev = "0".to_string();
    for i in 0..60 {
        let next = format!("n{}", i + 1);
        deck.push_str(&format!(
            "I{i} {prev} a{i} 8\nD{i} a{i} {prev} cell\nRsh{i} a{i} {prev} 500\nRs{i} a{i} {next} 5m\n"
        ));
        prev = next;
    }
    deck.push_str(
        "Db1 0 n20 bypass
Db2 n20 n40 bypass
Db3 n40 n60 bypass
Rload n60 0 0.05
C1 n60 0 100u
.model cell d(is=1e-10 n=1.1)
.model bypass d(is=1e-14 rs=10m cjo=1p tt=1n)
.tran 1u 50u
.end",
    );
    let run = |workers| -> Result<_> {
        let (mut sim, stop) = convergence_run(&deck, Method::SpiceTrap, workers)?;
        let out = sim.circuit.node("n60").unwrap();
        let dc = sim.voltage(out);
        assert!((dc - 0.39999533).abs() < 1e-8);
        while sim.time < stop {
            sim.step(stop)?;
            assert!((sim.voltage(out) - dc).abs() < 1e-9);
            assert!(sim.stats.accepted <= 64);
        }
        Ok((
            sim.trajectory_hash,
            sim.stats.accepted,
            sim.voltage(out).to_bits(),
        ))
    };
    let serial = run(1)?;
    assert_eq!(serial, run(4)?);
    assert_eq!(serial, run(8)?);
    Ok(())
}

#[test]
fn issue_2242_stationary_string_allows_independent_rc_discharge() -> Result<()> {
    let deck = "Istring 0 top 1
D1 top mid upper
Ctop top 0 1p
.model upper d(is=1e-14 cjo=1p tt=1n)
D2 mid 0 dm
.model dm d(is=1e-14 rs=1 cjo=1p tt=1n)
Vref ref 0 1048576
I1 ref out 8
I2 out ref 8
R1 out ref 1073741824
C1 out ref 9.094947017729282e-13";
    check_independent_rc_discharge(deck)?;
    // A shorted junction adds device storage to the row without changing Q.
    check_independent_rc_discharge(&format!("{deck}\nDaux out out aux\n.model aux d(cjo=1p)"))
}

fn check_independent_rc_discharge(deck: &str) -> Result<()> {
    let c = crate::parse_netlist(deck)?;
    let out = c.node("out").unwrap().0;
    let reference = c.node("ref").unwrap().0;
    let run = |workers| -> Result<_> {
        let sim = Simulator::new(
            c.worker_clone()?,
            Config {
                osdi_workers: workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let c = &sim.circuit;
        let mut x = sim.x.to_vec();
        let precharge = 2_f64.powi(-13);
        x[out] = x[reference] + precharge;
        // The two 8 A sources cancel exactly. With h = RC, backward Euler
        // must halve the differential voltage despite the large common mode.
        let h = 2_f64.powi(-10);
        let history: Vec<_> = c.charges(&x)?.into_iter().map(|q| q / h).collect();
        // A predictor can also land back at DC with the same charged history.
        let mut states = Vec::new();
        for guess in [&x[..], &sim.x[..]] {
            let (y, _) = c.stage(h, guess, h.recip(), &history, &Backend::Auto)?;
            assert_eq!(y[out] - y[reference], precharge / 2.);
            states.extend(y.into_iter().map(f64::to_bits));
        }
        Ok(states)
    };
    let serial = run(1)?;
    assert_eq!(serial, run(4)?);
    assert_eq!(serial, run(8)?);
    Ok(())
}

fn diode_samples(
    deck: &str,
    times: &[f64],
    max_step: f64,
    rtol: f64,
    workers: usize,
) -> Result<(Vec<f64>, u64)> {
    let c = crate::parse_netlist(deck)?;
    let out = c.node("out").unwrap();
    let mut sim = Simulator::new(
        c,
        Config {
            method: Method::SpiceTrap,
            max_step,
            initial_step: max_step.min(10e-12),
            rtol,
            trtol: Some(1.),
            osdi_workers: workers,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut samples = vec![];
    for &time in times {
        sim.advance(time)?;
        samples.push(sim.voltage(out));
    }
    Ok((samples, sim.trajectory_hash))
}

#[test]
fn issue_2242_forward_to_reverse_recovery() -> Result<()> {
    let deck = "V1 in 0 pwl(0 2 1n 2 1.1n -2 6n -2)
R1 in out 100
D1 out j dm
D2 j 0 dm
.model dm d(is=1e-14 cjo=1p tt=2n)";
    let times = [1e-9, 1.1e-9, 1.2e-9, 1.3e-9, 1.4e-9, 1.5e-9, 2e-9, 4e-9];
    let (reference, _) = diode_samples(deck, &times, 1e-12, 1e-6, 1)?;
    assert!(reference[0] > 1. && reference[1] > 1. && reference[7] < -1.9);
    let run = |workers| -> Result<_> {
        let (samples, hash) = diode_samples(deck, &times, 50e-12, 1e-4, workers)?;
        for (&v, &expected) in samples.iter().zip(&reference) {
            assert!((v - expected).abs() < 5e-3, "{samples:?} vs {reference:?}");
        }
        Ok((
            samples.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            hash,
        ))
    };
    let serial = run(1)?;
    assert_eq!(serial, run(4)?);
    assert_eq!(serial, run(8)?);
    Ok(())
}

#[test]
fn issue_2242_single_junction_small_signal() -> Result<()> {
    let deck = "V1 in 0 sin(0 2u 1g)
R1 in out 100k
D1 out 0 dm
.model dm d(is=1e-14 cjo=1f tt=1n)";
    // A 0.2 uV change in 10 ps is about 20 pA. TT * GMIN
    // contributes only 1e-18 A of absolute rate tolerance here.
    let c = crate::parse_netlist(deck)?;
    let i = c.node("out").unwrap().0;
    let sim = Simulator::new(
        c,
        Config {
            method: Method::SpiceTrap,
            rtol: 1e-5,
            trtol: Some(1.),
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let c = &sim.circuit;
    let h = 1e-11;
    let mut x = sim.x.to_vec();
    x[i] += 2e-7;
    let q = c.charges(&sim.x)?;
    let qe = c.charges(&x)?;
    let cap = c.linear_capacitance(i);
    let tol = HistoryTolerance::new(c, i, cap, &sim.config);
    let floor = c.diode_charge_floor(i, &sim.x, Some((h, &q, &qe)));
    let rate = (qe[i] - q[i]) / h;
    let reference = sim.history_rate_tolerance(i, cap, h, qe[i].abs(), rate);
    assert!((reference - 2.01e-16).abs() < 1e-18, "{reference}");
    let score = sim.dd3_scorer(Method::SpiceTrap, false, [h; 3]);
    let ((_, _, measured), _) = score(i, [qe[i], q[i]], &tol, [0.; 2], floor);
    assert!((measured / (rate / (72. * reference)) - 1.).abs() < 1e-12);
    assert!(measured > 1000.);

    let times = [0.25e-9, 0.5e-9, 0.75e-9, 1e-9, 1.25e-9, 1.5e-9];
    let (reference, _) = diode_samples(deck, &times, 0.5e-12, 1e-7, 1)?;
    assert!(reference[0] > 1e-6 && reference[2] < -1e-6);
    let run = |workers| -> Result<_> {
        let (samples, hash) = diode_samples(deck, &times, 50e-12, 1e-5, workers)?;
        for (&v, &expected) in samples.iter().zip(&reference) {
            assert!((v - expected).abs() < 2e-9, "{samples:?} vs {reference:?}");
        }
        Ok((
            samples.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            hash,
        ))
    };
    let serial = run(1)?;
    assert_eq!(serial, run(4)?);
    assert_eq!(serial, run(8)?);
    Ok(())
}

#[test]
fn issue_2242_parallel_diode_dd3() -> Result<()> {
    let mut deck = String::from(".model dm d(is=1e-14 cjo=1p tt=1n)\n");
    for i in 0..=CHUNK_ROWS {
        deck.push_str(&format!(
            "I{i} 0 n{i} pwl(0 0 1n 1u)\nR{i} n{i} 0 1k\nD{i} n{i} 0 dm\n"
        ));
    }
    let c = crate::parse_netlist(&deck)?;
    assert!(c.history_lte().rows.len() > CHUNK_ROWS);
    let run = |osdi_workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.worker_clone()?,
            Config {
                method: Method::SpiceTrap,
                max_step: 1e-12,
                initial_step: 1e-12,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        for _ in 0..6 {
            sim.step(1e-9)?;
        }
        assert!(sim.scratch.accepted_dd3.len() > CHUNK_ROWS);
        if osdi_workers > 1 {
            assert!(sim.scratch.lte.peak_rows.len() > 1);
        }
        assert!(sim.stats.last_lte > 0.);
        Ok((
            sim.trajectory_hash,
            sim.stats.last_lte.to_bits(),
            sim.scratch
                .accepted_dd3
                .iter()
                .map(|d| d.map(f64::to_bits))
                .collect::<Vec<_>>(),
        ))
    };
    let serial = run(1)?;
    assert_eq!(serial, run(4)?);
    assert_eq!(serial, run(8)?);
    Ok(())
}

#[test]
fn issue_2244_rectifier_requires_a_return() -> Result<()> {
    let deck = "V1 a b pulse(0 5 1u 10n 10n 5u 10u)
D1 a d dr
C2 d b 1u
R2 d b 1k
.model dr d is=1e-9";
    for workers in [1, 4, 8] {
        let c = crate::parse_netlist(deck)?;
        c.set_osdi_workers(workers);
        let err = c.dc(0., &Backend::Auto).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");
    }
    Ok(())
}

#[test]
fn issue_2244_tight_return_and_unrelated_plates() -> Result<()> {
    for (r, extra) in [
        ("1k", ""),
        ("1g", ""),
        ("1k", "C3 x y 1n\nRx x 0 1g\nRy y 0 1g\nIx 0 x 1n"),
    ] {
        let deck = format!(
            "rectifier
V1 a b pulse(0 5 1u 10n 10n 5u 10u)
D1 a d dr
C2 d b 1u
R2 d b 1k
Ri b 0 {r}
{extra}
.model dr d is=1e-9
.options abstol=1e-15
.tran 0.1u 30u
.end"
        );
        let run = |workers| -> Result<_> {
            let (mut sim, stop) = convergence_run(&deck, Method::SpiceTrap, workers)?;
            assert_eq!(sim.circuit.current_tolerance(), 1e-15);
            assert!(sim.circuit.projects_floating_kcl());
            let b = sim.circuit.node("b").unwrap();
            let d = sim.circuit.node("d").unwrap();
            let mut peak = 0_f64;
            while sim.time < stop {
                sim.step(stop)?;
                peak = peak.max(sim.voltage(d) - sim.voltage(b));
                assert!(sim.voltage(b).abs() < 1e-6, "{r} {}", sim.voltage(b));
                if let Some(x) = sim.circuit.node("x") {
                    assert!((sim.voltage(x) - 1.).abs() < 1e-6);
                }
            }
            assert!((peak - 4.59422).abs() < 1e-3, "{peak}");
            Ok((sim.trajectory_hash, peak.to_bits()))
        };
        let serial = run(1)?;
        assert_eq!(serial, run(4)?);
        assert_eq!(serial, run(8)?);
    }
    Ok(())
}

// The Schmitt input crosses the upper fold in the second half of a resolved interval.
const SCHMITT_FOLD: &str = "Schmitt trigger and independent ramp
.model nm nmos (vto=1 kp=50u lambda=0.02)
.model pm pmos (vto=-1 kp=20u lambda=0.02)
vdd vdd 0 5
vi a 0 pwl(0 0 1u 3.14031 1.000001u 3.140325)
m1 n1 a 0 0 nm w=10u l=1u
m2 o a n1 0 nm w=10u l=1u
m3 vdd o n1 0 nm w=10u l=1u
m4 p1 a vdd vdd pm w=25u l=1u
m5 o a p1 vdd pm w=25u l=1u
m6 0 o p1 vdd pm w=25u l=1u";

#[test]
fn issue_2255_fold_keeps_gate_supply_current_lte() -> Result<()> {
    // The insulated gates draw no current. The entire 1 mA ramp belongs
    // to the independent load, which starts moving after the midpoint.
    let deck = format!(
        "{SCHMITT_FOLD}
Iload a 0 pwl(0 0 1.0000006u 0 1.000001u 1m)
.tran 1u 2u
.end"
    );
    check_gate_supply_current_lte(&deck)
}

#[test]
fn issue_2255_fold_keeps_resistively_driven_gate_current_lte() -> Result<()> {
    let trigger = SCHMITT_FOLD.replace("vi a 0", "vi drive 0");
    // The switch senses a but draws current only between o and ground.
    for guard in ["", "Sguard o 0 a 0 sw\n.model sw sw(ron=1 roff=1e15 vt=10)"] {
        let deck = format!(
            "{trigger}
Rg drive a 1k
Iload drive 0 pwl(0 0 1.0000006u 0 1.000001u 1m)
{guard}
.tran 1u 2u
.end"
        );
        check_gate_supply_current_lte(&deck)?;
    }
    Ok(())
}

fn check_gate_supply_current_lte(deck: &str) -> Result<()> {
    let run = |workers| -> Result<_> {
        let (mut sim, _) = convergence_run(deck, Method::Trapezoidal, workers)?;
        sim.advance(1e-6)?;
        let out = sim.circuit.node("o").unwrap().0;
        let i = sim.circuit.branch("vi").unwrap().0;
        sim.config.max_step = 2e-6;
        let trial = sim
            .trial(1.000001e-6, Method::Trapezoidal, false, false, &[])
            .map_err(|e| e.diagnose(&sim.circuit))?;
        assert!(trial.first[out] > 2.5 && trial.last[out] < 2.5);
        assert_eq!(trial.stage[i], 0.);
        assert!((trial.last[i] + 1e-3).abs() < 1e-12);
        let score = 0.5e-3 / (sim.circuit.current_tolerance() + sim.config.rtol * 1e-3);
        let algebraic = trial.lte_failure.unwrap()[LteKind::Algebraic as usize];
        assert!(
            algebraic
                .entries
                .iter()
                .any(|&(row, value)| row == i && value >= 0.99 * score),
            "{algebraic:?} vs {score}"
        );
        Ok((trial.error.to_bits(), trial.last[i].to_bits()))
    };
    let serial = run(1)?;
    assert_eq!(serial, run(4)?);
    assert_eq!(serial, run(8)?);
    Ok(())
}

#[test]
fn issue_2255_fold_keeps_independent_algebraic_lte() -> Result<()> {
    // A separate divider starts moving after the midpoint.
    let deck = format!(
        "{SCHMITT_FOLD}
vx x 0 pwl(0 0 1.0000006u 0 1.000001u 1)
rx x y 1k
ry y 0 1k
.tran 1u 2u
.end"
    );
    let run = |workers| -> Result<_> {
        let (mut sim, _) = convergence_run(&deck, Method::Trapezoidal, workers)?;
        sim.advance(1e-6)?;
        let out = sim.circuit.node("o").unwrap().0;
        let y = sim.circuit.node("y").unwrap().0;
        let end = 1.000001e-6;
        sim.config.max_step = 2e-6;
        let trial = sim
            .trial(end, Method::Trapezoidal, false, false, &[])
            .map_err(|e| e.diagnose(&sim.circuit))?;
        assert!(trial.first[out] > 2.5 && trial.last[out] < 2.5);
        assert_eq!(trial.stage[y], 0.);
        assert!((trial.last[y] - 0.5).abs() < 1e-10);
        let score = 0.25 / (sim.config.atol + sim.config.rtol * 0.5);
        let algebraic = trial.lte_failure.unwrap()[LteKind::Algebraic as usize];
        assert!(
            algebraic
                .entries
                .iter()
                .any(|&(i, value)| i == y && value >= 0.99 * score),
            "{algebraic:?} vs {score}",
        );
        Ok((
            trial.error.to_bits(),
            trial.last.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        ))
    };
    let serial = run(1)?;
    assert_eq!(serial, run(4)?);
    assert_eq!(serial, run(8)?);
    Ok(())
}
#[test]
fn native_pushout_charge_preserves_bias_across_an_unrelated_step() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_model("pushout")?;
    let [lo, hi, step] = ["lo", "hi", "step"].map(|name| b.node(name));
    b.current(GROUND, hi, Source::Dc(0.9e-3));
    b.resistor(hi, GROUND, 1000.);
    b.resistor(lo, GROUND, 1000.);
    b.add_osdi_instance("resistor", &[], &[], &[], &[lo, hi], 27.)?;
    b.voltage(
        step,
        GROUND,
        Source::Pwl(vec![(0., 0.), (1e-9, 0.), (1e-9, 1.)]),
    );
    b.resistor(step, GROUND, 1000.);
    let circuit = b.build()?;
    for method in [
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
        Method::TrBdf2,
    ] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                osdi_workers,
                method,
                max_step: 20e-12,
                ..Config::default()
            };
            let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
            let before = sim.accepted_charge()[lo.0];
            assert_eq!(before, 1e-18);
            sim.advance(1.2e-9)?;
            assert_eq!(sim.voltage(step), 1.);
            assert!((sim.voltage(hi) - 0.6).abs() < 1e-10);
            assert!((sim.voltage(lo) - 0.3).abs() < 1e-10);
            assert_eq!(sim.accepted_charge()[lo.0], before);
            Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
        };
        let one = run(1)?;
        assert_eq!(one, run(4)?);
        assert_eq!(one, run(8)?);
    }
    Ok(())
}

impl crate::CircuitBuilder {
    pub(crate) fn with_gate_pole() -> Result<(Self, crate::Node)> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut builder = CircuitBuilder::with_mock_model("gate_pole")?;
        let out = builder.node("out");
        let gate = builder.node("gate");
        builder.voltage(gate, GROUND, Source::Dc(0.7));
        builder.resistor(out, GROUND, 1e4);
        builder.capacitor(out, GROUND, 1e-14);
        builder.add_osdi_instance(
            "PSP103_mock",
            &[("swign".into(), 0.)],
            &[],
            &[],
            &[out, gate],
            27.,
        )?;
        Ok((builder, out))
    }
}

#[test]
fn clocked_gate_pole_keeps_the_draw_and_bounds_the_private_voltage() -> Result<()> {
    let (builder, out) = crate::CircuitBuilder::with_gate_pole()?;
    let circuit = builder.build()?;
    let noi = circuit.osdi_node(0, "NOI").unwrap();
    let flow = circuit.osdi_node(0, "flow(NOII)").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            osdi_workers,
            white_noise_seed: Some(1),
            noise_fmax: Some(20e9),
            initial_step: 5e-15,
            max_step: 25e-12,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
        sim.advance(110e-12)?;
        let draw = sim.voltage(flow);
        assert!(draw != 0. && sim.voltage(out) != 0.);
        assert!((sim.voltage(noi) * 1e20 / draw + 1.).abs() < 1e-12);
        Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
    };
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}

#[test]
fn pushout_current_step_conserves_resolvable_native_charge() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_model("pushout")?;
    let [lo, hi] = ["lo", "hi"].map(|name| b.node(name));
    b.current(
        GROUND,
        hi,
        Source::Pwl(vec![(0., 0.9e-3), (1e-9, 0.9e-3), (1e-9, 0.18e-3)]),
    );
    b.resistor(hi, GROUND, 1000.);
    b.resistor(lo, GROUND, 1000.);
    b.add_osdi_instance("resistor", &[], &[], &[], &[lo, hi], 27.)?;
    // A free winding voltage forces the differentiated jump path.
    let feed = b.node("feed");
    b.inductor(feed, GROUND, 1.);
    let circuit = b.build()?;
    let run = |workers| -> Result<_> {
        circuit.set_osdi_workers(workers);
        let before = circuit.dc_op(0., &circuit.initial(), &Backend::Auto)?;
        let charge = circuit.charges_at(0., &before)?;
        let dc = circuit.dc_op(1e-9, &before, &Backend::Auto)?;
        let relaxed = circuit.charges_at(1e-9, &dc)?;
        assert_eq!(relaxed[lo.0].to_bits() - charge[lo.0].to_bits(), 6);
        let after = circuit.jump_with_charge(1e-9, &before, &charge, &Backend::Auto)?;
        let projected = circuit.charges_at(1e-9, &after)?;
        for pin in [lo, hi] {
            assert_eq!(projected[pin.0].to_bits(), charge[pin.0].to_bits());
        }
        assert!((after[lo.0] - after[hi.0] + 0.3).abs() < 1e-12);
        assert!((after[lo.0] + after[hi.0] - 0.18).abs() < 1e-12);
        Ok(after.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let one = run(1)?;
    assert_eq!(one, run(4)?);
    assert_eq!(one, run(8)?);
    Ok(())
}

#[test]
fn rejected_steps_and_snapshot_replay_retain_each_pwl_corner_once() -> Result<()> {
    for workers in [1, 4, 8] {
        let mut sim = ladder_ramp(
            Some(crate::ReducedPreset::Mx {
                reference_max_step: 2.5e-7,
            }),
            workers,
        )?;
        let mark = sim.snapshot()?;
        let run = |s: &mut Simulator| -> Result<_> {
            let mut corners = Vec::new();
            let mut retries = 0;
            let mut retried_from = Vec::new();
            while s.time < 5e-6 {
                let before = s.stats.rejected;
                let start = s.time;
                let end = s.step(5e-6)?.0.end;
                // Count retries of the very first step leaving a retained
                // breakpoint, excluding startup and interior rejections.
                if s.stats.rejected > before && corners.last() == Some(&start) {
                    retried_from.push(start);
                }
                retries += s.stats.rejected - before;
                if s.circuit.is_corner(end) || end == 5e-6 {
                    corners.push(end);
                }
            }
            assert_eq!(retried_from, [1e-6, 2e-6, 3e-6, 4e-6]);
            assert_eq!(corners, [1e-6, 2e-6, 3e-6, 4e-6, 5e-6]);
            Ok((corners, retries, s.trajectory_hash))
        };
        let expected = run(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(run(&mut sim)?, expected);
    }
    Ok(())
}
