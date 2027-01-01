#[path = "../support/small_decks.rs"]
mod decks;
use zams_solve::{parse_netlist, Config, Result, Simulator};

fn trace(sim: &mut Simulator, steps: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    for _ in 0..steps {
        let (s, _) = sim.step(1e-8)?;
        bits.extend([
            s.start.to_bits(),
            s.middle.to_bits(),
            s.end.to_bits(),
            sim.stats.rejected,
            sim.trajectory_digest().unwrap(),
        ]);
        for v in [
            &*s.first,
            &s.stage,
            &s.last,
            sim.accepted_charge(),
            sim.accepted_qdot(),
        ] {
            bits.extend(v.iter().map(|x| x.to_bits()));
        }
        sim.recycle_step(s);
    }
    Ok(bits)
}

#[test]
fn small_decks_are_bit_exact_1_to_20_threads() -> Result<()> {
    // Freeze the complete serial trace in canonical MNA order. The shared
    // power kernel changes adaptive step sizes on both RC chains.
    for (deck, frozen) in [
        (decks::chain(48, false), 0x7da01b1ca06438a3u64),
        (decks::chain(48, true), 0xb905d8a21cef6517),
        (decks::RING.into(), 0xf843f8e82ed428d2),
    ] {
        let c = parse_netlist(&deck)?;
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                osdi_workers,
                initial_step: 2e-12,
                max_step: 4e-12,
                ..Default::default()
            };
            trace(
                &mut Simulator::new(c.worker_clone()?, config, vec![], true)?,
                96,
            )
        };
        let expected = run(1)?;
        if cfg!(all(target_os = "linux", target_env = "gnu")) {
            assert_eq!(
                frozen,
                expected
                    .iter()
                    .fold(0u64, |h, x| h.wrapping_mul(31).wrapping_add(*x))
            );
        }
        for threads in 2..=20 {
            assert_eq!(run(threads)?, expected);
        }
    }
    Ok(())
}

#[test]
fn recycled_buffers_never_alias_snapshots() -> Result<()> {
    let c = parse_netlist(
        "Vctl ctl 0 PWL(0 0 2n 1 4n 0 6n 1 8n 0)
Vdd dd 0 1
R1 dd cap 1k
C1 cap 0 1p
S1 cap 0 ctl 0 500 1meg 0.5 0.05",
    )?;
    let mut sim = Simulator::new(
        c,
        Config {
            initial_step: 4e-10,
            max_step: 4e-10,
            rtol: 1e-5,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(0.9e-9)?;
    let mark = sim.snapshot()?;
    let expected = trace(&mut sim, 64)?;
    assert!(sim.stats.lte_rejected > 0);
    sim.restore(&mark)?;
    for _ in 0..64 {
        let (mut step, _) = sim.step(1e-8)?;
        step.stage.fill(f64::NAN);
        sim.recycle_step(step);
    }
    sim.restore(&mark)?;
    assert_eq!(trace(&mut sim, 64)?, expected);
    Ok(())
}

#[test]
fn pivot_ties_survive_refactor_and_reuse() -> Result<()> {
    use zams_solve::linear::{solve, Backend, Matrix, SparseFactor};
    for n in [32, 33] {
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, 1.);
        }
        a.add(1, 0, -1.);
        a.add(2, 0, 1.);
        a.add(0, 1, 1.);
        a.add(0, 2, -1.);
        let mut b = vec![-0.; n];
        b[0] = 1.;
        let bits = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        let fresh = bits(solve(&a, &b, &Backend::Auto)?.0);
        assert_eq!(fresh, bits(solve(&a, &b, &Backend::Auto)?.0));
        let mut lu = SparseFactor::analyze(&a)?;
        lu.factor(&a)?;
        let apply = |lu: &SparseFactor| {
            let mut x = b.clone();
            lu.solve(&mut x, &mut vec![0.; n]);
            bits(x)
        };
        let expected = apply(&lu);
        lu.refactor(&a)?;
        assert_eq!(expected, apply(&lu));
        assert_eq!(expected, apply(&lu));
    }
    Ok(())
}

#[test]
fn size_boundaries_do_not_change_policy() -> Result<()> {
    // n-2 sections plus source node and branch. The last two sizes
    // straddle the 16,384-entry linear worker threshold.
    let mut previous = None;
    for n in [31, 32, 33, 1023, 1024, 1025, 4999, 5000, 5001, 5461, 5463] {
        let c = parse_netlist(&decks::chain(n - 2, false))?;
        let run = |osdi_workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    osdi_workers,
                    initial_step: 1e-12,
                    max_step: 1e-12,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            assert_eq!(sim.x.len(), n);
            let result = trace(&mut sim, 5)?;
            sim.advance(1e-12)?;
            Ok((result, sim.stats.accepted))
        };
        let serial = run(1)?;
        assert_eq!(serial, run(20)?);
        if (4999..=5001).contains(&n) {
            assert_eq!(*previous.get_or_insert(serial.1), serial.1);
        }
    }
    Ok(())
}
