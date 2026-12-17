use super::*;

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
    let tagged = |tag, value| {
        let mut hash = crate::fingerprint::Digest(default.static_params_hash());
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
    let make = |osdi_workers| {
        Simulator::new(
            crate::parse_netlist("V1 in 0 SIN(0 1 1k)\nR1 in x 300\nC1 x 0 1u")?,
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
            let mut bits = Vec::new();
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
        let mut trace = Vec::new();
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
