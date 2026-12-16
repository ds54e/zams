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
