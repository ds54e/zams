// SPDX-License-Identifier: Apache-2.0
//! Exercise adaptive passive elimination and the block-local analysis cache.
#![forbid(unsafe_code)]

use zams_solve::{
    linear::{Matrix, PlanSlot, SparseFactor},
    CircuitBuilder, Config, Method, Mos1, MosType, PassiveSchur, ReducedPreset, Result, Simulator,
    Source, GROUND,
};

#[test]
fn many_k_cache_cap() -> Result<()> {
    // A unit resistor to an interior node with a unit capacitor to ground.
    let mut g = Matrix::new(2);
    g.add(0, 0, 1.);
    g.add(0, 1, -1.);
    g.add(1, 0, -1.);
    g.add(1, 1, 1.);
    let mut c = Matrix::new(2);
    c.add(1, 1, 1.);
    let mut schur = PassiveSchur::new(g, c, 1, 1)?;
    let check = |schur: &mut PassiveSchur, k: usize| -> Result<()> {
        let k = k as f64;
        let h = schur.prepare_for_k(k)?.get(0, 0);
        assert_eq!(h.to_bits(), (1. - 1. / (1. + k)).to_bits(), "k={k}");
        Ok(())
    };

    // Bound the linear scan on every miss, independent of machine speed.
    const N: usize = 4096;
    for k in 1..=N {
        check(&mut schur, k)?;
        assert_eq!(schur.cache_len(), k.min(512));
    }
    assert_eq!(schur.stats().cache_misses, N as u64);

    // Refresh the oldest entry, then force its neighbor out and rebuild it.
    let oldest = N - 511;
    check(&mut schur, oldest)?;
    check(&mut schur, N + 1)?;
    check(&mut schur, oldest)?;
    check(&mut schur, oldest + 1)?;
    assert_eq!(schur.stats().cache_hits, 2);
    assert_eq!(schur.stats().cache_misses, N as u64 + 2);
    assert_eq!(schur.cache_len(), 512);
    Ok(())
}

#[test]
fn old_factors_survive_rematching_and_canceled_edges() -> Result<()> {
    let mut slot = PlanSlot::default();
    let mut factors = Vec::new();
    for k in [0., 0.125, 1., 2., 4., 1., 0.] {
        let mut a = Matrix::new(4);
        for i in 0..4 {
            a.add(i, i, 2. + i as f64);
            a.add(i, (i + 1) % 4, -2. * k);
            a.add(i, (i + 3) % 4, (1. - k) * 0.3);
        }
        let mut cached = SparseFactor::analyze_with(&a, &mut slot)?;
        cached.factor(&a)?;
        factors.push((a, cached));
    }
    for (a, cached) in factors.into_iter().rev() {
        let mut fresh = SparseFactor::analyze(&a)?;
        fresh.factor(&a)?;
        for b in [[0., -0., -1., 1.], [0.1, 0.3, 0.7, -0.8]] {
            let solve = |lu: &SparseFactor| {
                let mut x = b;
                lu.solve(&mut x, &mut [0.; 4]);
                x.map(f64::to_bits)
            };
            assert_eq!(solve(&cached), solve(&fresh));
        }
    }
    Ok(())
}

#[test]
fn adaptive_rc_mesh_matches_every_endpoint_across_worker_counts() -> Result<()> {
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut builder = CircuitBuilder::new();
        let supply = builder.node("vdd");
        let input = builder.node("in");
        builder.voltage(supply, GROUND, Source::Dc(1.2));
        builder.voltage(
            input,
            GROUND,
            Source::Pwl(vec![(0., 0.), (40e-12, 1.2), (90e-12, 0.)]),
        );
        for net in 0..32 {
            let out = builder.private_node();
            builder.mos1(Mos1::new(MosType::Nmos, out, input, GROUND, GROUND));
            builder.mos1(Mos1::new(MosType::Pmos, out, input, supply, supply));
            let mut last = out;
            for j in 1..64 {
                let node = builder.private_node();
                builder.resistor(last, node, 75. + ((net + j) % 13) as f64);
                builder.capacitor(node, GROUND, 5e-15);
                if j == 10 + net {
                    builder.capacitor(out, node, 1e-15);
                }
                last = node;
            }
        }
        let mut circuit = builder.build()?;
        circuit.set_osdi_workers(workers);
        circuit.set_reduced_preset(Some(ReducedPreset::Ax));
        let config = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            step_ladder: true,
            max_step: 10e-12,
            initial_step: 1e-12,
            observe_trajectory_hash: true,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit, config, vec![], true)?;
        sim.advance(150e-12)?;
        assert!(sim.stats.accepted > 10);
        assert_ne!(sim.trajectory_hash, 0);
        let trace = (
            sim.trajectory_hash,
            sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
        );
        assert_eq!(&trace, reference.get_or_insert_with(|| trace.clone()));
    }
    Ok(())
}
