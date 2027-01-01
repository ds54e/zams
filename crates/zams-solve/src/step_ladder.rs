use super::*;

#[test]
fn gear2_skips_trap_ringing_on_a_rate_and_voltage_reversal() -> Result<()> {
    let c = crate::parse_netlist("R1 a 0 1\nC1 a 0 1\n.ic V(a)=1")?;
    let a = c.node("a").unwrap();
    for reduced in [false, true] {
        // Isolate ringing from truncation control at four time constants
        // per step. Leave the reduced controller free to retry. BE gives
        // 1/5, then BDF2 gives -1/55.
        let mut sim = Simulator::new(
            c.worker_clone()?,
            Config {
                method: Method::Gear2,
                reduced_newton: reduced,
                reduced_step_control: reduced,
                initial_step: 4.,
                min_step: if reduced { 1e-12 } else { 4. },
                max_step: 4.,
                trtol: Some(1e6),
                ..Default::default()
            },
            vec![],
            false,
        )?;
        assert_eq!(sim.step(4.)?.0.method, Method::BackwardEuler);
        let rate = sim.accepted.qdot[a.0];
        let step = sim.step(8.)?.0;
        assert_eq!(step.method, Method::Gear2);
        assert!(opposed(step.first[a.0], step.last[a.0]));
        assert!(opposed(rate, sim.accepted.qdot[a.0]));
        assert!((step.last[a.0] + 1. / 55.).abs() < 1e-10);
        assert!(sim.scratch.ringing_rows.is_none());
        assert_eq!(sim.stats.rejection_reasons.ringing, 0);
        assert_eq!(sim.stats.rejected, 0);
    }
    Ok(())
}

#[test]
fn reduced_ladder_holds_in_budget_and_limits_growth_after_a_peak() -> Result<()> {
    let mut sim = simulator(Config {
        step_ladder: true,
        reduced_newton: true,
        reduced_step_control: true,
        ..Default::default()
    })?;
    sim.controller.previous_error = 0.01;
    assert_eq!(sim.charge_pi_growth(1.), 1.);
    assert!(sim.charge_pi_growth(1.2) < 1.);
    assert_eq!(sim.charge_pi_growth(0.01), 2.);
    sim.controller.previous_error = 1.;
    assert_eq!(sim.charge_pi_growth(0.01), STEP_RUNGS[3]);
    Ok(())
}

#[test]
fn reduced_tr_bdf2_reuses_stage_one_lu_on_a_slow_ramp() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_resistor()?;
    let input = b.node("in");
    let mid = b.node("mid");
    let out = b.node("out");
    b.voltage(input, GROUND, Source::Pwl(vec![(0., 1.), (1., 1.001)]));
    b.resistor(input, mid, 100.);
    b.resistor(mid, out, 100.);
    b.add_osdi_instance("resistor", &[], &[], &[], &[out, GROUND], 25.)?;
    let circuit = b.build()?;
    let run = |reduced_step_control, osdi_workers| -> Result<_> {
        let h = 1. / 16.;
        let mut sim = Simulator::new(
            circuit.worker_clone()?,
            Config {
                method: Method::TrBdf2,
                backend: Backend::Sparse,
                reduced_newton: true,
                reduced_step_control,
                chord_depth: 3,
                osdi_workers,
                initial_step: h,
                max_step: h,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        // With the ladder off every stage one starts cold. One iteration
        // per stage makes a reused endpoint LU an entry chord.
        sim.advance(2. * h)?;
        let before = sim.circuit.newton_timing().newton_iters_total();
        let s = sim.step(1.)?.0;
        let timing = sim.circuit.newton_timing();
        assert_eq!(timing.condensed_rows, 1);
        assert_eq!(timing.condense_fallbacks, 0);
        assert_eq!(timing.newton_iters_total() - before, 2);
        let movement = s.last[input.0] - s.stage[input.0];
        assert!(movement > 1e-5 && movement < 1e-3);
        assert_eq!(s.last[input.0], 1. + 0.001 * s.end);
        // Both predictors now fit the same-k entry window.
        assert!(sim.stats.last_linear.reused_factor);
        Ok(sim.trajectory_hash)
    };
    for control in [false, true] {
        let expected = run(control, 1)?;
        for workers in [12, 20] {
            assert_eq!(run(control, workers)?, expected);
        }
    }
    Ok(())
}

#[test]
fn tr_bdf2_reuses_a_valid_tangent_across_a_large_drive_change() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_resistor()?;
    let input = b.node("in");
    b.voltage(input, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
    b.add_osdi_instance("resistor", &[], &[], &[], &[input, GROUND], 25.)?;
    // Make the stamp change at each stage. A purely linear shunt would
    // hit the identical-matrix cache even with chords disabled.
    b.diode(GROUND, input, 1e-9, 1.);
    let circuit = b.build()?;
    let run = |chord_depth, osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::TrBdf2,
            backend: Backend::Sparse,
            chord_depth,
            osdi_workers,
            initial_step: 1. / 32.,
            max_step: 1. / 32.,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        // Compare steady-state work after startup and symbolic analysis.
        sim.advance(2. / 32.)?;
        let before = sim.circuit.sparse_calls().1;
        let iters = sim.circuit.newton_timing().newton_iters_total();
        while sim.time < 1. {
            let s = sim.step(1.)?.0;
            assert!(s.last[input.0] - s.stage[input.0] > 0.01);
            assert_eq!(s.last[input.0], s.end);
        }
        assert_eq!(sim.stats.rejected, 0);
        Ok((
            sim.circuit.sparse_calls().1 - before,
            sim.circuit.newton_timing().newton_iters_total() - iters,
            sim.circuit.entry_chords(),
            sim.trajectory_hash,
        ))
    };
    let fresh = run(1, 1)?;
    let reused = run(3, 1)?;
    eprintln!("ramp fresh {fresh:?}, entry chords {reused:?}");
    assert_eq!(reused.2, 32);
    assert!(fresh.0 > 0);
    assert!(2 * reused.0 <= fresh.0, "{fresh:?} vs {reused:?}");
    assert!(reused.1 <= fresh.1);
    assert_eq!(reused.3, fresh.3);
    for workers in [12, 20] {
        assert_eq!(run(3, workers)?, reused);
    }
    Ok(())
}

#[test]
fn reduced_gear_launch_and_pi_history_replay_across_pwl_edges() -> Result<()> {
    let circuit = crate::parse_netlist(
        "V1 in 0 PWL(0 0 1n 0 1.2n 1 3n 1 3.2n 0)\nR1 in out 1k\nC1 out 0 1p",
    )?;
    let make = |osdi_workers| {
        Simulator::new(
            circuit.worker_clone()?,
            Config {
                method: Method::Gear2,
                reduced_newton: true,
                reduced_step_control: true,
                step_ladder: true,
                chord_depth: 3,
                osdi_workers,
                max_step: 9e-11,
                initial_step: 2e-12,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let trace = |sim: &mut Simulator| -> Result<_> {
        let mut bits = Vec::new();
        let mut launches = 0;
        while sim.time < 5e-9 {
            let corner = sim.circuit.is_corner(sim.time);
            let step = sim.step(5e-9)?.0;
            assert!(step.end - step.start <= sim.config.max_step);
            if corner {
                assert_eq!(step.method, Method::TrBdf2);
                assert_eq!(sim.controller.charge_history.len(), 1);
                launches += 1;
            } else {
                assert_eq!(step.method, Method::Gear2);
            }
            bits.push((
                sim.trajectory_hash,
                sim.controller.next_h.to_bits(),
                sim.controller.previous_error.to_bits(),
                sim.stats.rejected,
            ));
            sim.recycle_step(step);
        }
        assert_eq!(launches, 4);
        assert_eq!(sim.stats.rejection_reasons.ringing, 0);
        Ok(bits)
    };
    let mut live = make(1)?;
    live.advance(1e-9)?;
    let mut disk = Vec::new();
    live.save_analog(&mut disk)?;
    let checkpoint = live.checkpoint(&[])?;
    let expected = trace(&mut live)?;
    live.restart_analog(&disk[..])?;
    assert_eq!(trace(&mut live)?, expected);
    for workers in [12, 20] {
        let mut cold = make(workers)?;
        cold.resume(&checkpoint)?;
        assert_eq!(trace(&mut cold)?, expected);
    }
    Ok(())
}

#[test]
fn reduced_pwl_lookahead_splits_the_last_two_steps_and_resolves_the_ramp() -> Result<()> {
    let circuit = crate::parse_netlist("V1 in 0 PWL(0 0 1.95 0 2 1)\nR1 in out 1k\nC1 out 0 1m")?;
    for reduced_step_control in [false, true] {
        let mut sim = Simulator::new(
            circuit.worker_clone()?,
            Config {
                method: Method::TrBdf2,
                reduced_newton: true,
                reduced_step_control,
                initial_step: 1.,
                max_step: 1.,
                step_ladder: true,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let first = sim.step(3.)?.0;
        assert_eq!(first.end, if reduced_step_control { 0.975 } else { 1. });
        assert_eq!(sim.step(3.)?.0.end, 1.95);
        if reduced_step_control {
            let edge = sim.step(3.)?.0;
            assert!(edge.end <= edge.start + (2. - edge.start) * 0.01);
            assert_eq!(sim.stats.rejected, 0);
        }
    }
    Ok(())
}

#[test]
fn nonlinear_pi_holds_the_retry_size_and_replays_from_disk() -> Result<()> {
    let mut b = crate::CircuitBuilder::with_mock_resistor()?;
    let out = b.node("out");
    b.add_osdi_instance("resistor", &[], &[], &[], &[out, crate::GROUND], 25.)?;
    b.capacitor(out, crate::GROUND, 1e-12);
    b.ic(out, 1.);
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::TrBdf2,
            reduced_newton: true,
            reduced_step_control: true,
            step_ladder: true,
            initial_step: 1e-9,
            max_step: 1e-9,
            rtol: 1e-6,
            atol: 1e-10,
            ..Default::default()
        },
        vec![],
        false,
    )?;
    let stop = 1e-9;
    // Start with a full time constant. The embedded estimate must reject
    // before accepting and saving the first point of the new stencil.
    let s = sim.step(stop)?.0;
    assert!(sim.stats.lte_rejected > 0);
    assert!(sim.controller.next_h <= s.end - s.start);
    assert_eq!(sim.controller.previous_error, sim.stats.last_lte.max(1e-12));
    let mut saved = Vec::new();
    sim.save_analog(&mut saved)?;
    sim.advance(stop)?;
    let expected = (sim.trajectory_hash, sim.stats.rejected);
    sim.restart_analog(&saved[..])?;
    sim.advance(stop)?;
    assert_eq!((sim.trajectory_hash, sim.stats.rejected), expected);
    Ok(())
}

#[test]
fn history_abort_uses_first_strict_crossing_in_stencil_order() -> Result<()> {
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};

    let n = 7743;
    let boundary = 0.25;
    let visits = AtomicUsize::new(0);
    let scores = |range: Range<usize>| {
        range.map(|i| {
            visits.fetch_add(1, Relaxed);
            let score = match i % CHUNK_ROWS {
                0 => 4. * boundary,
                1 => 2. + (i / CHUNK_ROWS) as f64,
                _ => 0.,
            };
            (LteKind::Charge, i, score)
        })
    };
    let mut scratch = LteScratch::default();
    for workers in [1, 12, 20] {
        let (peak, failure) = measure_lte(
            &mut scratch,
            n,
            workers,
            scores,
            std::iter::empty(),
            boundary,
            true,
        )?;
        assert_eq!(peak, 2.);
        assert_eq!(failure.unwrap()[LteKind::Charge as usize].peak(), peak);
        assert!(visits.swap(0, Relaxed) <= 2 * n.div_ceil(CHUNK_ROWS));
        assert!(scratch.rankings.is_empty());
    }
    for track_tral in [false, true] {
        scratch.track_tral = track_tral;
        let (peak, _) = measure_lte(
            &mut scratch,
            n,
            12,
            scores,
            std::iter::empty(),
            boundary,
            track_tral,
        )?;
        assert_eq!(peak, 5.);
        assert_eq!(visits.swap(0, Relaxed), 2 * n);
        if track_tral {
            assert_eq!(
                scratch
                    .rankings
                    .iter()
                    .flat_map(|r| &r.failed_charge)
                    .count(),
                2 * n.div_ceil(CHUNK_ROWS)
            );
        }
    }
    Ok(())
}

#[test]
fn nonfinite_lte_rejects_the_tail_and_empty_retry_has_no_stale_peak() -> Result<()> {
    let mut scratch = LteScratch::default();
    for workers in [1, 4, 8] {
        for abort in [false, true] {
            for value in [f64::NAN, f64::INFINITY] {
                let scores = |r: Range<usize>| {
                    r.map(|i| (LteKind::Charge, i, if i == CHUNK_ROWS { value } else { 0. }))
                };
                let run = |s: &mut LteScratch, n| {
                    measure_lte(s, n, workers, scores, std::iter::empty(), 1., abort)
                };
                let (peak, failed) = run(&mut scratch, CHUNK_ROWS + 1)?;
                assert_eq!(peak, f64::INFINITY);
                assert_eq!(
                    failed.unwrap()[LteKind::Charge as usize].entries[0],
                    (CHUNK_ROWS, peak)
                );
                let (peak, failed) = run(&mut scratch, 0)?;
                assert_eq!(peak.to_bits(), 0_f64.to_bits());
                assert!(failed.is_none());
            }
        }
    }
    Ok(())
}

#[test]
fn disk_replay_distinguishes_reduced_newton_from_reduced_step_control() -> Result<()> {
    let mut sim = simulator(Config {
        reduced_newton: true,
        ..Default::default()
    })?;
    let mut legacy = Vec::new();
    sim.save_analog(&mut legacy)?;
    sim.config.reduced_step_control = true;
    let mut reduced = Vec::new();
    sim.save_analog(&mut reduced)?;
    assert!(sim.restart_analog(&legacy[..]).is_err());
    sim.restart_analog(&reduced[..])?;
    sim.config.reduced_step_control = false;
    assert!(sim.restart_analog(&reduced[..]).is_err());
    sim.restart_analog(&legacy[..])?;
    Ok(())
}

#[test]
fn reduced_charge_growth_is_cubic_and_worker_exact() -> Result<()> {
    let circuit = crate::parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 1k\nC1 a 0 1p")?;
    for method in [Method::Gear2, Method::SpiceTrap] {
        let run = |osdi_workers, reduced_newton| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                reduced_newton,
                reduced_step_control: true,
                step_ladder: true,
                initial_step: 2e-12,
                max_step: 1e-10,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            let mut trace = Vec::new();
            let mut checked = false;
            while sim.time < 1e-9 {
                let rejected = sim.stats.rejected;
                let (step, _) = sim.step(1e-9)?;
                let err = sim.stats.last_lte;
                let next = sim.controller.next_h;
                if sim.stats.accepted >= 3
                    && step.method == method
                    && step.end < 1e-9
                    && sim.stats.rejected == rejected
                    && err > 0.25
                    && next < sim.config.max_step
                {
                    let growth = if reduced_newton {
                        0.9 / detmath::cbrt(err)
                    } else {
                        detmath::sqrt(err).recip()
                    };
                    assert_eq!(next.to_bits(), ((step.end - step.start) * growth).to_bits());
                    checked = true;
                }
                trace.push((
                    sim.trajectory_hash,
                    next.to_bits(),
                    err.to_bits(),
                    sim.stats.rejected,
                ));
                sim.recycle_step(step);
            }
            assert!(checked, "{method:?}, reduced={reduced_newton}");
            Ok(trace)
        };
        for reduced in [false, true] {
            let serial = run(1, reduced)?;
            for workers in [12, 20] {
                assert_eq!(run(workers, reduced)?, serial);
            }
        }
    }
    Ok(())
}

#[test]
fn rounded_eighth_roots_and_extremes() {
    // Independently rounded decimal expansions of the eighth roots of 2^i.
    let roots = [
        "1",
        "1.090507732665257659207010655761",
        "1.189207115002721066717499970560",
        "1.296839554651009665933754117792",
        "1.414213562373095048801688724210",
        "1.542210825407940823612291862091",
        "1.681792830507429086062250952466",
        "1.834008086409342463487083189588",
    ];
    for (r, root) in STEP_RUNGS.into_iter().zip(roots) {
        assert_eq!(r.to_bits(), root.parse::<f64>().unwrap().to_bits());
        let high = f64::from_bits(r.to_bits() + (1023 << 52));
        assert_eq!(ladder_floor(high, high), high);
        for n in 500..=9999 {
            assert!(ladder_floor(r * (f64::from(n) / 10000.), 0.) < r);
        }
    }
    assert_eq!(
        ladder_floor(f64::MAX, f64::MAX).to_bits(),
        0x7fed5818dcfba487
    );
    for raw in [
        0.,
        -0.,
        5e-324,
        f64::MIN_POSITIVE / 2.,
        -3.,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NAN,
        f64::from_bits(0xfff8000000000123),
    ] {
        assert_eq!(ladder_floor(raw, 1.).to_bits(), raw.to_bits());
        assert_eq!(ladder_floor_at(1., raw, 1.).to_bits(), raw.to_bits());
    }
}

#[test]
fn floor_bounds_and_idempotence() {
    for e in 1_u64..=2046 {
        for i in 0_u64..128 {
            let raw = f64::from_bits((e << 52) | (i << 45));
            for slack in [0., raw / 8192., raw] {
                let q = ladder_floor(raw, slack);
                assert!(q <= raw + slack.min(raw / 4096.));
                assert!(q > raw / 1.0906);
                assert_eq!(ladder_floor(q, slack), q);
                assert_eq!(ladder_floor(q, 0.), q);
            }
        }
    }
    for r in STEP_RUNGS {
        let raw = r.next_down();
        assert_eq!(ladder_floor(raw, r - raw), r);
        for slack in [0., -1., f64::NAN, f64::INFINITY, (r - raw).next_down()] {
            assert!(ladder_floor(raw, slack) <= raw);
        }
    }
}

fn simulator(config: Config) -> Result<Simulator> {
    Simulator::new(crate::parse_netlist("V1 in 0 1")?, config, vec![], true)
}

#[test]
fn quadratic_predictor_stops_at_first_veto_and_reuses_seed() -> Result<()> {
    let mut sim = simulator(Config::default())?;
    let base = vec![0.; 15_000];
    let mut old = base.clone();
    let mut pred = vec![f64::NAN; base.len()];
    let buffer = pred.as_ptr();
    for method in [Method::SpiceTrap, Method::Gear2] {
        sim.config.method = method;
        for veto in [0.05_f64.next_up(), f64::NAN, f64::INFINITY] {
            old[0] = veto;
            assert!(!sim.quadratic_predictor([&base, &base, &old], 1., 1., 1., &mut pred));
            assert!(pred.is_empty());
        }
        old[0] = 0.;
        assert!(sim.quadratic_predictor([&base, &base, &old], 1., 1., 1., &mut pred));
        assert_eq!(pred.as_ptr(), buffer);
        assert_eq!(pred, base);
    }
    Ok(())
}

#[test]
fn sparse_linear_charge_matches_full_stage_and_endpoint_bits() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..97).map(|_| b.private_node()).collect();
    for &p in &nodes {
        b.resistor(p, GROUND, 1024.);
    }
    b.current(GROUND, nodes[2], Source::Pwl(vec![(0., 0.), (1e-9, 1e-4)]));
    b.capacitor(nodes[2], nodes[96], 1e-12);
    b.capacitor(nodes[96], GROUND, 2e-12);
    let c = b.build()?;
    let run = |method, osdi_workers, sparse: bool| -> Result<_> {
        let config = Config {
            method,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        if !sparse {
            sim.scratch.linear_charge = Some((sim.circuit.topology.clone(), None));
        }
        let mut trace = Vec::with_capacity(6 * (3 + 4 * sim.x.len()));
        for _ in 0..6 {
            sim.scratch.endpoint.charge.fill(f64::NAN);
            let (step, _) = sim.step(1e-9)?;
            assert_eq!(sim.accepted_charge()[0].to_bits(), (-0_f64).to_bits());
            trace.extend([
                step.end.to_bits(),
                sim.stats.last_lte.to_bits(),
                sim.trajectory_hash,
            ]);
            for values in [
                &step.stage[..],
                &step.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                trace.extend(values.iter().map(|x| x.to_bits()));
            }
            sim.recycle_step(step);
        }
        if sparse {
            let plan = sim.scratch.linear_charge.unwrap().1.unwrap();
            assert_eq!(plan.rows, [2, 96]);
        }
        Ok(trace)
    };
    for method in [Method::TrBdf2, Method::SpiceTrap, Method::Gear2] {
        let dense = run(method, 1, false)?;
        for workers in [1, 12, 20] {
            assert_eq!(run(method, workers, true)?, dense);
        }
    }
    Ok(())
}

#[test]
fn private_native_charge_survives_empty_linear_rows() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    for _ in 0..64 {
        let idle = b.private_node();
        b.resistor(idle, GROUND, 1.);
    }
    let p = b.private_node();
    b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
    b.voltage(p, GROUND, Source::Pwl(vec![(0., 0.), (1e-6, 0.01)]));
    let c = b.build()?;
    assert!(c.differential(p.0));
    assert!(c.passive_linear_decomposition().c_lin.is_empty());
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::SpiceTrap,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        let mut trace = Vec::with_capacity(8 * 4);
        for _ in 0..8 {
            let (step, _) = sim.step(1e-6)?;
            let v = sim.x[p.0];
            let q = sim.accepted_charge()[p.0];
            assert_ne!(q, 0.);
            assert_eq!(q.to_bits(), (2f64.powi(-20) * v * v).to_bits());
            trace.extend([
                step.stage[p.0].to_bits(),
                sim.accepted_qdot()[p.0].to_bits(),
                sim.stats.last_lte.to_bits(),
                sim.trajectory_hash,
            ]);
            sim.recycle_step(step);
        }
        Ok(trace)
    };
    let serial = run(1)?;
    for workers in [12, 20] {
        assert_eq!(run(workers)?, serial);
    }
    Ok(())
}

#[test]
fn unit_growth_repeats_steps_and_coefficients() -> Result<()> {
    let h = STEP_RUNGS[3];
    for start in [0., h * f64::from(1 << 30)] {
        let mut sim = simulator(Config {
            step_ladder: true,
            initial_step: h,
            max_step: 2.,
            ..Default::default()
        })?;
        sim.time = start;
        sim.accepted.time = start;
        let mut previous = None;
        for _ in 0..4000 {
            let step = sim.step(start + 10000.)?.0;
            assert_eq!(step.end, step.start + h);
            let actual = step.end - step.start;
            let binade = step.start.to_bits() >> 52;
            if binade == step.end.to_bits() >> 52 {
                let bits = (actual.to_bits(), (2. / (GAMMA * actual)).to_bits());
                if let Some((last, old)) = previous {
                    if last == binade {
                        assert_eq!(bits, old);
                    }
                }
                previous = Some((binade, bits));
            }
            // Feed the realised step back at exactly unit growth.
            sim.controller.next_h = actual;
            sim.recycle_step(step);
        }
    }
    Ok(())
}

#[test]
fn unit_growth_keeps_a_rung_on_a_coarse_time_grid() -> Result<()> {
    // Here the realized step is 1.1875, more than 1/4096 below the rung.
    let start = (1_u64 << 44) as f64;
    let h = STEP_RUNGS[2];
    let mut sim = simulator(Config {
        step_ladder: true,
        initial_step: h,
        max_step: 2.,
        ..Default::default()
    })?;
    sim.time = start;
    sim.accepted.time = start;
    for _ in 0..8 {
        let s = sim.step(start + 32.)?.0;
        assert_eq!(s.end, s.start + h);
        sim.controller.next_h = s.end - s.start;
    }
    // A genuine one-tick cutback must still drop to the lower rung,
    // even though the gap to the upper rung is within two ticks.
    sim.controller.next_h -= sim.time.next_up() - sim.time;
    let s = sim.step(start + 32.)?.0;
    assert_eq!(s.end, s.start + STEP_RUNGS[1]);
    Ok(())
}

#[test]
fn proposal_respects_caps_and_fixed_steps() -> Result<()> {
    let max_step = 0.99993896484375;
    let raw = 0.9998779296875;
    let mut sim = simulator(Config {
        step_ladder: true,
        initial_step: raw,
        max_step,
        ..Default::default()
    })?;
    sim.time = (1_u64 << 38) as f64;
    sim.accepted.time = sim.time;
    let s = sim.step(sim.time + 4.)?.0;
    assert_eq!(s.end - s.start, max_step);

    assert!(!Config::default().step_ladder);
    for (step_ladder, adaptive, initial_step, expected) in [
        (true, true, max_step, max_step),
        (false, true, raw, raw),
        (true, false, raw, raw),
        (true, true, raw, STEP_RUNGS[7] / 2.),
    ] {
        let mut sim = simulator(Config {
            step_ladder,
            adaptive,
            initial_step,
            max_step,
            ..Default::default()
        })?;
        assert_eq!(sim.step(2.)?.0.end.to_bits(), expected.to_bits());
    }
    let mut sim = simulator(Config {
        step_ladder: true,
        initial_step: 1.3,
        max_step: 2.,
        ..Default::default()
    })?;
    sim.accepted.bound_step = 1.28;
    assert_eq!(sim.step(2.)?.0.end, 1.28);
    assert_eq!(sim.step(1.57)?.0.end, 1.57);
    Ok(())
}

#[test]
fn checkpoint_tags_are_distinct_and_ordered() -> Result<()> {
    let mut sim = simulator(Config::default())?;
    let default = sim.checkpoint(&[])?;
    sim.config.step_ladder = true;
    let grid = sim.checkpoint(&[])?;
    let base = simulator(Config::default())?.test_params_with_policy(Some(&sim))?;
    assert_ne!(base, default.static_params_hash());
    let tagged = |tag, value| {
        let mut hash = crate::fingerprint::Digest(base);
        hash.words(&[u64::from_le_bytes(tag), value]);
        hash.0
    };
    assert_eq!(grid.static_params_hash(), tagged(*b"STEPGRID", 8));
    assert_ne!(grid.static_params_hash(), default.static_params_hash());
    for (tag, value) in [(*b"CHORDDEP", 2), (*b"TRALCERT", 1), (*b"CONDENSE", 1)] {
        assert_ne!(grid.static_params_hash(), tagged(tag, value));
    }
    assert!(sim.resume(&default).is_err());
    sim.config.condense = true;
    let mut both = crate::fingerprint::Digest(grid.static_params_hash());
    both.words(&[u64::from_le_bytes(*b"CONDENSE"), 1]);
    assert_eq!(sim.checkpoint(&[])?.static_params_hash(), both.0);
    sim.config.step_ladder = false;
    assert!(sim.resume(&grid).is_err());
    let condensed = sim.checkpoint(&[])?;
    sim.config.condense = false;
    assert!(sim.resume(&grid).is_err());
    sim.config.step_ladder = true;
    assert!(sim.resume(&condensed).is_err());
    sim.resume(&grid)
}

#[test]
fn replay_restart_and_worker_counts_match_every_stage() -> Result<()> {
    let circuit = crate::parse_netlist("V1 in 0 SIN(0 1 1k)\nR1 in x 300\nC1 x 0 1u")?;
    let make = |osdi_workers| {
        Simulator::new(
            circuit.worker_clone()?,
            Config {
                step_ladder: true,
                initial_step: 1.3e-4,
                max_step: 2e-4,
                osdi_workers,
                backend: Backend::Sparse,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let trace = |sim: &mut Simulator| -> Result<_> {
        let mut bits = vec![];
        while sim.time < 0.002 {
            let s = sim.step(0.002)?.0;
            bits.extend([
                s.end.to_bits(),
                s.middle.to_bits(),
                sim.controller.next_h.to_bits(),
                sim.stats.rejected,
                sim.trajectory_hash,
            ]);
            for row in [
                &s.first[..],
                &s.stage,
                &s.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                bits.extend(row.iter().map(|v| v.to_bits()));
            }
            sim.recycle_step(s);
        }
        Ok(bits)
    };
    let mut sim = make(1)?;
    sim.advance(0.00031)?;
    assert!(sim.stats.lte_rejected > 0);
    let snapshot = sim.snapshot()?;
    let mut bytes = Vec::new();
    sim.save_analog(&mut bytes)?;
    let expected = trace(&mut sim)?;
    sim.restore(&snapshot)?;
    assert_eq!(trace(&mut sim)?, expected);
    let mut restarted = make(1)?;
    restarted.restart_analog(bytes.as_slice())?;
    assert_eq!(trace(&mut restarted)?, expected);
    for workers in [2, 7, 20] {
        let mut parallel = make(workers)?;
        parallel.advance(0.00031)?;
        assert_eq!(trace(&mut parallel)?, expected);
    }
    Ok(())
}

#[test]
fn octave_rollover_obeys_relative_slack_and_clock_rounding() {
    let lower = STEP_RUNGS[7] / 2.;
    // At the rollover to 1, the relative cap permits 1 - h <= h / 4096.
    let threshold: f64 = 4096. / 4097.;
    assert_eq!(ladder_floor(threshold.next_down(), 1.), lower);
    assert_eq!(ladder_floor(threshold.next_up(), 1.), 1.);

    let time = 2_f64.powi(44);
    let tick = time.next_up() - time;
    let raw = 1. - tick / 4.;
    assert_eq!(time + raw, time + 1.);
    assert_eq!(ladder_floor_at(time, raw, tick / 4.), raw);
    assert_eq!(ladder_floor_at(time, raw, (tick / 4.).next_down()), lower);
    assert_eq!(ladder_floor_at(time, 1. - tick, tick), lower);
    assert_eq!(
        ladder_floor_at(time, -0., tick).to_bits(),
        (-0_f64).to_bits()
    );
}

const EMBEDDED_METHODS: [Method; 3] = [Method::TrBdf2, Method::BackwardEuler, Method::Trapezoidal];

#[test]
fn adaptive_lte_retry_lands_on_a_rung_and_replays_across_workers() -> Result<()> {
    use crate::{CircuitBuilder, GROUND};

    // Put the only nonzero defect in the partial final LTE chunk.
    let mut b = CircuitBuilder::new();
    for _ in 0..CHUNK_ROWS {
        let idle = b.private_node();
        b.resistor(idle, GROUND, 1.);
    }
    let out = b.private_node();
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, 1.);
    b.ic(out, 1.);
    let circuit = b.build()?;
    for method in EMBEDDED_METHODS {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                backend: Backend::Sparse,
                step_ladder: true,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.clone(), config, vec![], false)?;
            let mut bits = Vec::with_capacity(3 * 9);
            for i in 0..3 {
                let s = sim.step(2.)?.0;
                assert_eq!(s.method, method);
                let err = sim.scratch.accepted_lte;
                assert!(err > 0. && err <= 1., "{method:?} LTE {err}");
                if i == 0 {
                    assert!(sim.stats.lte_rejected > 0, "{method:?}");
                    assert_eq!(sim.stats.rejected, sim.stats.lte_rejected);
                    assert_eq!(sim.stats.rejection_reasons.lte, sim.stats.lte_rejected);
                    assert_eq!(s.end, ladder_floor(s.end, 0.));
                    assert!(sim.controller.next_h <= 1.25 * s.end);
                }
                bits.extend([
                    s.end.to_bits(),
                    s.stage[out.0].to_bits(),
                    s.last[out.0].to_bits(),
                    sim.accepted_charge()[out.0].to_bits(),
                    sim.accepted_qdot()[out.0].to_bits(),
                    err.to_bits(),
                    sim.controller.next_h.to_bits(),
                    sim.stats.lte_rejected,
                    sim.trajectory_hash,
                ]);
                sim.recycle_step(s);
            }
            Ok(bits)
        };
        let serial = run(1)?;
        for workers in [2, 7, 20] {
            assert_eq!(run(workers)?, serial, "{method:?}, {workers} workers");
        }
    }
    Ok(())
}

#[test]
fn adaptive_lte_retry_stops_at_off_ladder_minimum_without_accepting() -> Result<()> {
    for method in EMBEDDED_METHODS {
        let config = Config {
            method,
            step_ladder: true,
            initial_step: 1.,
            max_step: 1.,
            min_step: 0.51,
            ..Default::default()
        };
        let c = crate::parse_netlist("R1 out 0 1\nC1 out 0 1\n.ic v(out)=1")?;
        let mut sim = Simulator::new(c, config, vec![], false)?;
        let hash = sim.trajectory_hash;
        let err = sim.step(2.).unwrap_err().to_string();
        assert!(
            err.contains("LTE tolerance at minimum step"),
            "{method:?} {err}"
        );
        assert_eq!(sim.stats.lte_rejected, 1);
        assert_eq!(sim.stats.accepted, 0);
        assert_eq!(sim.time.to_bits(), 0_f64.to_bits());
        assert_eq!(sim.trajectory_hash, hash);
    }
    Ok(())
}

#[test]
fn chord_and_step_ladder_are_bit_exact_across_scatter_batches() -> Result<()> {
    // Twenty full OSDI batches and a tail share the ramp's input node.
    let circuit = crate::CircuitBuilder::mock_rc_ramp(20 * 64 + 1, false)?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::TrBdf2,
            chord_depth: 4,
            step_ladder: true,
            osdi_workers,
            backend: Backend::Sparse,
            initial_step: 5e-12,
            max_step: 10e-12,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let mut trace = Vec::with_capacity(8 * (6 + 5 * sim.x.len()));
        for _ in 0..8 {
            let s = sim.step(0.5e-9)?.0;
            trace.extend([
                s.middle.to_bits(),
                s.end.to_bits(),
                sim.scratch.accepted_lte.to_bits(),
                sim.controller.next_h.to_bits(),
                sim.stats.rejected,
                sim.trajectory_hash,
            ]);
            for row in [
                &s.first[..],
                &s.stage,
                &s.last,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                trace.extend(row.iter().map(|v| v.to_bits()));
            }
            sim.recycle_step(s);
        }
        let solves = sim.circuit.newton_timing().chord_solves;
        assert!(solves > 0);
        Ok((trace, solves))
    };
    let serial = run(1)?;
    for workers in [2, 7, 20] {
        assert_eq!(run(workers)?, serial, "{workers} workers");
    }
    Ok(())
}

#[test]
fn empty_mesh_and_duplicate_knots_preserve_one_tick_replay() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    for step_ladder_policy in [StepLadder::EighthOctave, StepLadder::Sqrt2] {
        let cfg = Config {
            step_ladder: true,
            step_ladder_policy,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut empty = Simulator::new(CircuitBuilder::new().build()?, cfg.clone(), vec![], true)?;
        assert!(empty.step(1.)?.0.last.is_empty());
        assert_eq!(empty.time, 1.);
        let adjacent = 1_f64.next_up();
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.voltage(
            p,
            GROUND,
            Source::Pwl(vec![(0., 0.), (1., 0.), (1., 0.), (adjacent, 0.), (2., 0.)]),
        );
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        assert_eq!(sim.step(2.)?.0.end, 1.);
        let mark = sim.snapshot()?;
        let retry = |s: &mut Simulator| -> Result<_> {
            assert_eq!(s.step(adjacent)?.0.end, adjacent);
            Ok((
                s.trajectory_hash,
                s.controller.next_h.to_bits(),
                s.stats.rejected,
            ))
        };
        let expected = retry(&mut sim)?;
        sim.restore(&mark)?;
        assert!(sim.step(1.).is_err());
        assert_eq!(retry(&mut sim)?, expected);
    }
    Ok(())
}

#[test]
fn ladder_lands_directly_on_reachable_stops_and_source_breaks() -> Result<()> {
    let stop = STEP_RUNGS[3] + 1e-8;
    for source in [false, true] {
        let mut b = crate::CircuitBuilder::new();
        let input = b.node("in");
        b.voltage(
            input,
            crate::GROUND,
            crate::Source::Pwl(vec![(0., 0.), (stop, 0.), (2., 1.)]),
        );
        let mut sim = Simulator::new(
            b.build()?,
            Config {
                step_ladder: true,
                initial_step: 1.3,
                max_step: 2.,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let limit = if source { 2. } else { stop.next_down() };
        let expected = if source { stop } else { limit };
        assert_eq!(sim.step(limit)?.0.end.to_bits(), expected.to_bits());
        assert_eq!(sim.stats.rejected, 0);
    }
    Ok(())
}

#[test]
fn mx_defect_pause_and_probe_replay_at_one_and_twenty_workers() -> Result<()> {
    use crate::{CircuitBuilder, Source, TralConfig, GROUND};

    // At k = 1/h the missed quadratic charge contributes delta_v^2
    // to KCL. Keep each edge inside the trust radius, then go quiet.
    let h = 2f64.powi(-20);
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_osdi_bypass(false);
    let p = b.node("driven");
    let idle = b.node("idle");
    for row in [p, idle] {
        b.add_osdi_instance("quadratic", &[], &[], &[], &[row, GROUND], 27.)?;
        b.resistor(row, GROUND, 1024.);
    }
    let mid = b.node("passive");
    b.resistor(mid, GROUND, 1024.);
    b.capacitor(mid, GROUND, 1e-9);
    b.current(
        GROUND,
        p,
        Source::Pwl(
            (0..=12)
                .map(|i| (f64::from(i) * h, f64::from(i % 2) * 2f64.powi(-24)))
                .collect(),
        ),
    );
    let circuit = b.build()?;
    let make = |osdi_workers, mx: bool| {
        Simulator::new(
            circuit.worker_clone()?,
            Config {
                osdi_workers,
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: h,
                max_step: h,
                backend: Backend::Sparse,
                reduced_newton: true,
                step_ladder: true,
                chord_depth: 3,
                tral: mx.then_some(TralConfig {
                    rho_v: MX_RADIUS,
                    ..Default::default()
                }),
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let trace = |sim: &mut Simulator, n| -> Result<_> {
        let mut bits = Vec::with_capacity(n * (4 + 4 * sim.x.len()));
        for _ in 0..n {
            let before = sim.tral_stats();
            let s = sim.step(512. * h)?.0;
            let after = sim.tral_stats();
            bits.extend([
                sim.trajectory_hash,
                sim.controller.governor().0 as u64,
                after.defect_wakes - before.defect_wakes,
                after.latent_hits - before.latent_hits,
            ]);
            bits.extend(
                s.stage
                    .iter()
                    .chain(&*s.last)
                    .chain(sim.accepted_charge())
                    .chain(sim.accepted_qdot())
                    .map(|v| v.to_bits()),
            );
            sim.recycle_step(s);
        }
        Ok(bits)
    };
    let run = |workers, other_workers| -> Result<_> {
        let mut warm = make(workers, true)?;
        let mut bits = trace(&mut warm, 3)?;
        assert_eq!(warm.tral_stats().defect_wakes, 2);
        let snapshot = warm.snapshot()?;
        // Compare device work on switching edges after the one-time
        // history repair. Wall time varies with the worker scheduler.
        let edge_work = |mut sim: Simulator| -> Result<_> {
            sim.advance(8. * h)?;
            let before = sim.tral_stats();
            sim.advance(12. * h)?;
            let after = sim.tral_stats();
            assert_eq!(after.latent_hits, before.latent_hits);
            assert_eq!(after.defect_wakes, before.defect_wakes);
            Ok(after.active_evals - before.active_evals)
        };
        assert_eq!(
            edge_work(make(workers, true)?)?,
            edge_work(make(workers, false)?)?
        );
        for steps in [2, 128, 128] {
            let portable = warm.checkpoint(&[])?;
            let mut bytes = Vec::new();
            warm.save_analog(&mut bytes)?;
            let expected = trace(&mut warm, steps)?;
            let mut cold = make(other_workers, true)?;
            cold.resume(&portable)?;
            assert_eq!(trace(&mut cold, steps)?, expected);
            // Disk images bind the worker count. Portable images can cross it.
            let mut disk = make(workers, true)?;
            disk.restart_analog(&bytes[..])?;
            assert_eq!(trace(&mut disk, steps)?, expected);
            if steps == 2 {
                assert!(warm.controller.governor().paused());
                warm.restore(&snapshot)?;
                assert_eq!(trace(&mut warm, steps)?, expected);
            } else if warm.stats.accepted == 133 {
                assert!(warm.controller.governor().paused());
                assert!(warm.accepted.tral.is_none());
            }
            bits.extend(expected);
        }
        assert!(!warm.controller.governor().paused());
        assert!(warm.accepted.tral.is_some());
        assert!(warm.active_tral_rows().is_empty());
        let before = warm.tral_stats();
        bits.extend(trace(&mut warm, 8)?);
        assert!(warm.tral_stats().latent_hits > before.latent_hits);
        assert_eq!(warm.tral_stats().defect_wakes, before.defect_wakes);
        Ok(bits)
    };
    assert_eq!(run(1, 20)?, run(20, 1)?);
    Ok(())
}

#[test]
fn mx_growth_uses_even_rungs_and_rolls_over_at_the_octave() {
    for scale in [2_f64.powi(-50), 1., 2_f64.powi(50)] {
        for (i, &r) in STEP_RUNGS.iter().enumerate() {
            let raw = scale * r;
            let expected = scale * STEP_RUNGS[i & !1];
            assert_eq!(ladder_floor_stride(0., raw, 0., 2), expected);
            if i % 2 == 0 {
                let below = raw.next_down();
                assert_eq!(ladder_floor_stride(0., below, raw - below, 2), raw);
            }
        }
    }
}

#[test]
fn mx_crossing_prediction_requires_a_resolved_scalar_discharge() -> Result<()> {
    let c = crate::parse_netlist("R1 p 0 1\nR2 n 0 1\nC1 p n 1")?;
    let p = c.node("p").unwrap();
    let n = c.node("n").unwrap();
    let config = Config {
        atol: 1e-6,
        rtol: 2.5e-4,
        ..Default::default()
    };
    let sim = Simulator::new(c, config, vec![], true)?;
    let rows = RingingRows::new(&sim.circuit, sim.config.atol, sim.x.len());
    let crossing = |vp, vn| -> Result<_> {
        let mut x = sim.x.to_vec();
        x[p.0] = vp;
        x[n.0] = vn;
        let last = Accepted::sample(&sim.circuit, 1., x.into())?;
        Ok(sim.trap_crossing_h(&last, &rows))
    };
    // With one plate fixed, either polarity extrapolates to zero in RC.
    for sign in [1., -1.] {
        assert_eq!(crossing(sign, 0.)?, Some(1.));
        assert_eq!(crossing(sign, 0.25 * sign)?, None);
        assert_eq!(crossing(8e-6 * sign, 0.)?, None);
    }
    Ok(())
}

#[test]
fn mx_proactive_damping_skips_one_trap_retry_and_replays() -> Result<()> {
    for corner in [false, true] {
        // The drive samples are 0.1, 1.1, -0.9, 0.1. The third interval
        // moves only 67 uV while the endpoint current reverses to -1 A.
        let mut b = crate::CircuitBuilder::new();
        let p = b.node("p");
        b.resistor(p, crate::GROUND, 1.);
        b.capacitor(p, crate::GROUND, 1.);
        b.ic(p, -1.9006);
        b.smooth_current(crate::GROUND, p, |t| {
            let omega = std::f64::consts::TAU / 3.;
            let (sin, cos) = detmath::sin_cos(omega * (t - 1.));
            let amplitude = 2. / detmath::sqrt(3.);
            (0.1 + amplitude * sin, amplitude * omega * cos)
        });
        if corner {
            let drive = b.node("drive");
            b.voltage(
                drive,
                crate::GROUND,
                crate::Source::Pwl(vec![(0., 0.), (3.5, 0.), (5., 1.)]),
            );
        }
        let mut c = b.build()?;
        c.set_reduced_preset(Some(crate::ReducedPreset::Mx {
            reference_max_step: 1.,
        }));
        let cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            errpreset: ErrPreset::Liberal,
            initial_step: 1.,
            min_step: 1.,
            max_step: 1.,
            rtol: 2.5e-4,
            trtol: Some(1e6),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], false)?;
        sim.step(1.)?;
        sim.config.min_step = 1e-12;
        for t in [2., 3.] {
            let step = sim.step(t)?.0;
            assert_eq!(step.end, t);
            assert_eq!(step.method, Method::SpiceTrap);
        }
        if corner {
            let step = sim.step(4.)?.0;
            assert_eq!(step.end, 3.5);
            assert_eq!(step.method, Method::SpiceTrap);
            continue;
        }
        let mark = sim.snapshot()?;
        let mut reference = None;
        for _ in 0..2 {
            let mut timings = crate::profiling::StageTimings::default();
            let before = sim.ringing_profile();
            let step = timings.measure(|| sim.step(4.))?.0;
            let after = sim.ringing_profile();
            assert_eq!(step.method, Method::Gear2);
            assert_eq!(after.predicted_gear - before.predicted_gear, 0);
            assert!(after.ring_retry_newton_iters > before.ring_retry_newton_iters);
            assert_eq!(sim.stats.rejection_reasons.ringing, 1);
            assert_eq!(sim.stats.damping_steps, 1);
            assert_eq!(sim.controller.damping(), 1);
            let bits = (
                step.end.to_bits(),
                sim.x[p.0].to_bits(),
                sim.trajectory_hash,
            );
            assert_eq!(*reference.get_or_insert(bits), bits);
            sim.restore(&mark)?;
        }
        // A shorter caller stop lands before the predicted crossing.
        assert_eq!(sim.step(3.05)?.0.method, Method::SpiceTrap);
    }
    Ok(())
}

#[test]
fn sqrt2_ladder_hits_breaks_and_does_not_chatter() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let config = Config {
        step_ladder: true,
        step_ladder_policy: StepLadder::Sqrt2,
        backend: Backend::Sparse,
        initial_step: 1.,
        max_step: 4.,
        ..Default::default()
    };
    assert_eq!(config.retry_step(1.4), 1.);
    assert_eq!(config.retry_step(1.9), STEP_RUNGS[4]);
    for rung in [1., STEP_RUNGS[4], 2.] {
        for first in [rung.next_down(), rung.next_up()] {
            let knots = [first, 32_f64.next_down(), 64_f64.next_up()];
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.current(
                GROUND,
                a,
                Source::Pwl(vec![
                    (0., 0.),
                    (knots[0], 1e-6),
                    (knots[1], 0.),
                    (knots[2], 1e-6),
                ]),
            );
            b.resistor(a, GROUND, 1.);
            b.capacitor(a, GROUND, 1000.);
            let mut sim = Simulator::new(b.build()?, config.clone(), vec![], true)?;
            let mut keys = std::collections::BTreeSet::new();
            let mut landed = 0;
            while sim.time < 256. {
                let step = sim.step(256.)?.0;
                let h = step.end - step.start;
                assert!(h > 0.);
                keys.insert((2. / (GAMMA * h)).to_bits());
                if knots.get(landed) == Some(&step.end) {
                    landed += 1;
                }
                assert!(sim.stats.last_lte <= 1.);
                assert!(sim.stats.accepted < 200);
                sim.recycle_step(step);
            }
            assert_eq!(landed, knots.len());
            assert!(keys.len() <= 24, "{} distinct coefficients", keys.len());
        }
    }

    // Save with two accepts in hand. A cold restart must take one more
    // step at this size and promote at exactly the same endpoint.
    let mut sim = simulator(config.clone())?;
    for _ in 0..2 {
        sim.step(16.)?;
    }
    assert_eq!(sim.controller.ladder_dwell, 2);
    let mark = sim.snapshot()?;
    let mut bytes = vec![];
    sim.save_analog(&mut bytes)?;
    let mut grid = simulator(Config {
        step_ladder_policy: StepLadder::EighthOctave,
        ..config
    })?;
    assert!(grid.restart_analog(&bytes[..]).is_err());
    use crate::incremental_cache::{PrefixCacheKey, PrefixInputs};
    let inputs = PrefixInputs::default();
    assert_ne!(
        PrefixCacheKey::compute(&grid, 0., &inputs)?,
        PrefixCacheKey::compute(&sim, 0., &inputs)?
    );
    for replay in 0..3 {
        match replay {
            1 => sim.restore(&mark)?,
            2 => sim.restart_analog(&bytes[..])?,
            _ => {}
        }
        assert_eq!(sim.controller.ladder_dwell, 2);
        assert_eq!(sim.step(16.)?.0.end, 3.);
        assert_eq!(sim.step(16.)?.0.end, 3. + STEP_RUNGS[4]);
    }
    Ok(())
}

#[test]
fn sqrt2_linear_rc_transient_reduces_sparse_factors() -> Result<()> {
    use crate::{CircuitBuilder, Source, SparseLuMode, GROUND};
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let h = 2_f64.powi(-38);
    // A changing slope keeps the ordinary adaptive controller away
    // from a fixed maximum-step mesh.
    let stop = 320. * h;
    let wave = crate::AnalyticWaveform::parse("sin", &[0., 1., 1. / (60. * h)], h, stop)?;
    b.voltage(input, GROUND, Source::Analytic(wave));
    let mut prev = input;
    for _ in 0..320 {
        let node = b.private_node();
        b.resistor(prev, node, 500.);
        b.capacitor(node, GROUND, 1e-13);
        prev = node;
    }
    let circuit = b.build()?;
    let run = |sparse_lu_mode, step_ladder| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            step_ladder,
            step_ladder_policy: StepLadder::Sqrt2,
            sparse_lu_mode,
            initial_step: h / 8.,
            max_step: 4. * h,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
        let mut trace = Vec::new();
        while sim.time < stop {
            let step = sim.step(stop)?.0;
            // SpiceTrap uses the existing 0.9 safety factor in its
            // acceptance boundary. Compare every LTE estimate as well.
            assert!(sim.stats.last_lte <= 1. / 0.9_f64.powi(2));
            if step_ladder {
                trace.extend([step.end.to_bits(), sim.stats.last_lte.to_bits()]);
                trace.extend(step.last.iter().map(|x| x.to_bits()));
            }
            sim.recycle_step(step);
        }
        Ok((
            trace,
            sim.circuit.sparse_calls(),
            sim.circuit.linear_lu_hits(),
        ))
    };
    // Hold the entire adaptive mesh fixed to isolate the factor work.
    let (cold, (full, _), _) = run(SparseLuMode::FullFactorPerStage, true)?;
    let (warm, (factors, refactors), hits) = run(SparseLuMode::CrossStageRefactor, true)?;
    assert!(
        cold == warm,
        "cached stages must be bit-identical to full LU"
    );
    assert!(full >= 320 && hits > 0);
    assert!(3 * factors <= full);
    assert!(
        3 * (factors + refactors) <= full,
        "{full} vs {factors}+{refactors}"
    );
    // Also compare against normal cross-stage refactoring with the
    // ladder off. This baseline typically needs just one full factor.
    let (_, (base, updates), _) = run(SparseLuMode::CrossStageRefactor, false)?;
    assert!(3 * (factors + refactors) <= base + updates);
    eprintln!(
        "RC ladder off {base}+{updates}, sqrt2 cold {full}, cached {factors}+{refactors}, {hits} hits"
    );
    Ok(())
}
