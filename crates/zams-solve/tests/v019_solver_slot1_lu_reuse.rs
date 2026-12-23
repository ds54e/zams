// SPDX-License-Identifier: Apache-2.0
#![forbid(unsafe_code)]

use zams_solve::{
    linear::Backend, parse_netlist, Circuit, CircuitBuilder, Config, Method, Result, Simulator,
    Source, SparseLuMode, StepLadder, GROUND,
};
use Method::{BackwardEuler, Gear2, SpiceTrap, TrBdf2, Trapezoidal};
use SparseLuMode::{CrossStageRefactor, FullFactorPerStage};

// Binary step so end - start stays bitwise constant through all 200 steps.
const H: f64 = 1. / (1_u64 << 42) as f64;

fn mesh(side: usize) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..side * side).map(|_| b.private_node()).collect();
    for (i, &node) in nodes.iter().enumerate() {
        b.resistor(node, GROUND, 1e5);
        b.capacitor(node, GROUND, 2e-12);
        for stride in [1, side] {
            if i >= stride && (stride != 1 || !i.is_multiple_of(side)) {
                b.resistor(node, nodes[i - stride], 100.);
                b.capacitor(node, nodes[i - stride], 2e-13);
            }
        }
    }
    b.current(
        GROUND,
        nodes[0],
        Source::Pwl(vec![(0., 0.), (1024. * H, 1e-4)]),
    );
    b.build()
}

fn config(method: Method, workers: usize, mode: SparseLuMode) -> Config {
    Config {
        backend: Backend::Sparse,
        method,
        osdi_workers: workers,
        sparse_lu_mode: mode,
        adaptive: false,
        initial_step: H,
        max_step: H,
        ..Config::default()
    }
}

fn trace(c: Circuit, cfg: Config, count: usize) -> Result<(Vec<u64>, u64, u64)> {
    let reduced = cfg.reduced_newton;
    let mut sim = Simulator::new(c, cfg, vec![], false)?;
    let mut bits = Vec::new();
    for i in 1..=count {
        let step = sim.step(count as f64 * H)?.0;
        assert_eq!(step.end, i as f64 * H);
        for values in [
            &[step.start, step.middle, step.end][..],
            &step.first,
            &step.stage,
            &step.last,
            sim.accepted_charge(),
            sim.accepted_qdot(),
        ] {
            bits.extend(values.iter().map(|x| x.to_bits()));
        }
    }
    assert_eq!(sim.stats.rejected, 0);
    // Reset III binds a private workspace to the simulator at startup.
    if reduced {
        assert!(sim.circuit.newton_timing().condensed_rows > 0);
    }
    let (f, r) = sim.circuit.sparse_calls();
    Ok((bits, f + r, sim.circuit.linear_lu_hits()))
}

fn coupled_windings() -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [a, mid, c] = ["a", "mid", "c"].map(|name| b.node(name));
    b.current(GROUND, a, Source::Pwl(vec![(0., 0.), (1e-9, 1e-3)]));
    b.resistor(a, GROUND, 50.);
    let l1 = b.inductor(a, mid, 2e-9);
    let l2 = b.inductor(c, GROUND, 3e-9);
    b.mutual_inductance("k1", (l1, l2), (2e-9, 3e-9), 0.3);
    b.resistor(c, GROUND, 100.);
    b.capacitor(mid, GROUND, 1e-12);
    b.build()
}

#[test]
fn every_linear_stage_matches_fresh_lu_across_workers() -> Result<()> {
    for (index, c) in [
        mesh(9)?,
        parse_netlist("V1 in 0 PWL(0 0 1n 1)\nR1 in a 30\nR2 a b 50\nC1 a 0 3p\nC2 b 0 1p")?,
        coupled_windings()?,
        parse_netlist("V1 in 0 PWL(0 0 1n 1)\nE1 a 0 in 0 2\nG1 b 0 a 0 1m\nR1 b 0 1k\nC1 b 0 1p")?,
        parse_netlist("I1 0 a PWL(0 0 1n 1m)\nR1 a 0 50\nR2 b 0 200\nC1 a b 2p")?,
    ]
    .into_iter()
    .enumerate()
    {
        assert!(c.is_purely_linear_for_lu_reuse());
        for method in [SpiceTrap, BackwardEuler, Gear2, TrBdf2, Trapezoidal] {
            let (reference, _, hits) =
                trace(c.worker_clone()?, config(method, 1, FullFactorPerStage), 16)?;
            assert_eq!(hits, 0);
            for workers in [1, 4, 8, 20] {
                let (bits, _, hits) = trace(
                    c.worker_clone()?,
                    config(method, workers, CrossStageRefactor),
                    16,
                )?;
                assert_eq!(bits, reference, "{method:?}, {workers}T");
                // The mutual-flux callback uses the single direct CSC bank.
                // Trapezoidal alternates its half and full stage coefficients.
                if method != Trapezoidal || !c.traits().nl_charge {
                    assert!(
                        hits >= 14,
                        "circuit {index}, {method:?}, {workers}T, {hits}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn fixed_step_rlc_vcvs_and_floating_voltage_reuse_exact_lu() -> Result<()> {
    for (name, deck) in [
        (
            "RLC",
            "I1 0 a PWL(0 0 1n 1m)\nR1 a 0 50\nR2 a x 10\nL1 x b 2n\nC1 b 0 1p",
        ),
        (
            "VCVS",
            "V1 in 0 PWL(0 0 1n 1)\nE1 a 0 in 0 2\nR1 a b 50\nC1 b 0 1p",
        ),
        (
            "floating V",
            "V1 a b PWL(0 0 1n 1)\nR1 a 0 50\nR2 b x 100\nR3 x 0 100\nC1 x 0 1p",
        ),
    ] {
        let c = parse_netlist(deck)?;
        for method in [TrBdf2, Gear2] {
            let (cold, _, _) = trace(c.worker_clone()?, config(method, 1, FullFactorPerStage), 64)?;
            for ladder in [false, true] {
                let mut cfg = config(method, 1, CrossStageRefactor);
                cfg.step_ladder = ladder;
                let (warm, calls, hits) = trace(c.worker_clone()?, cfg, 64)?;
                assert_eq!(warm, cold, "{name} {method:?}");
                // TR-BDF2 shares one k across both stages. Gear2 starts with Euler.
                let stages = if method == TrBdf2 { 128 } else { 64 };
                assert!(calls <= 2, "{name} {method:?} used {calls} factors");
                assert_eq!(hits + calls, stages, "{name} {method:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn sqrt2_rlc_reduces_sparse_factors_with_zero_ulp_error() -> Result<()> {
    let c = parse_netlist("I1 0 a SIN(0 1m 1G)\nR1 a 0 50\nR2 a x 10\nL1 x b 2n\nC1 b 0 1p")?;
    let run = |mode, step_ladder| -> Result<_> {
        let cfg = Config {
            adaptive: true,
            step_ladder,
            step_ladder_policy: StepLadder::Sqrt2,
            max_step: 50e-12,
            ..config(Gear2, 1, mode)
        };
        let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], false)?;
        let mut bits = Vec::new();
        while sim.time < 3e-9 {
            let step = sim.step(3e-9)?.0;
            bits.extend([step.end.to_bits(), sim.stats.last_lte.to_bits()]);
            bits.extend(step.last.iter().map(|x| x.to_bits()));
        }
        let (f, r) = sim.circuit.sparse_calls();
        Ok((bits, f + r, sim.circuit.linear_lu_hits()))
    };
    let (cold, full, _) = run(FullFactorPerStage, true)?;
    let (warm, calls, hits) = run(CrossStageRefactor, true)?;
    let (_, base, _) = run(CrossStageRefactor, false)?;
    assert!(cold == warm, "cached RLC trajectory differs from fresh LU");
    assert!(
        calls < full && calls < base,
        "sqrt2 {calls}, cold {full}, off {base}"
    );
    assert_eq!(calls + hits, full);
    Ok(())
}

#[test]
fn constant_mesh_retains_both_euler_coefficients() -> Result<()> {
    let c = mesh(12)?;
    for adaptive in [false, true] {
        let mut cfg = config(BackwardEuler, 1, FullFactorPerStage);
        cfg.adaptive = adaptive;
        let (reference, fresh, _) = trace(c.worker_clone()?, cfg.clone(), 200)?;
        cfg.sparse_lu_mode = CrossStageRefactor;
        cfg.osdi_workers = 8;
        let (bits, cached, hits) = trace(c.worker_clone()?, cfg, 200)?;
        assert_eq!(bits, reference);
        let stages = if adaptive { 400 } else { 200 };
        assert_eq!(fresh, stages);
        assert_eq!(cached, if adaptive { 2 } else { 1 });
        assert_eq!(hits, stages - cached);
    }
    Ok(())
}

#[test]
fn devices_with_variable_stamps_never_take_rhs_only_path() -> Result<()> {
    for card in [
        "D1 a 0 dm\n.model dm d(is=1e-14)",
        "M1 a a 0 0 nm w=1u l=1u\n.model nm nmos(level=1 vto=0.4)",
        "S1 a 0 a 0 sm\n.model sm sw(ron=10 roff=1meg vt=.5 vh=.1)",
    ] {
        let c = parse_netlist(&format!(
            "I1 0 a PWL(0 0 1n 1u)\nR1 a 0 1k\nC1 a 0 1p\n{card}"
        ))?;
        assert!(!c.is_purely_linear_for_lu_reuse(), "{card}");
        let (_, _, hits) = trace(c, config(BackwardEuler, 1, CrossStageRefactor), 8)?;
        assert_eq!(hits, 0, "{card}");
    }
    Ok(())
}

#[test]
fn time_dependent_behavioral_conductance_is_not_constant() -> Result<()> {
    use zams_solve::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
    struct Conductance([Node; 1]);
    impl DeviceEval for Conductance {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.jf[0] = 1e-3 * (1. + p.time / H);
            s.f[0] = s.jf[0] * p.x[0];
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let node = b.node("a");
    b.current(GROUND, node, Source::Dc(1e-5));
    b.capacitor(node, GROUND, 1e-12);
    b.device(Box::new(Conductance([node])));
    let c = b.build()?;
    assert!(!c.is_purely_linear_for_lu_reuse());
    let (fresh, _, _) = trace(
        c.worker_clone()?,
        config(BackwardEuler, 1, FullFactorPerStage),
        8,
    )?;
    let (bits, _, hits) = trace(c, config(BackwardEuler, 1, CrossStageRefactor), 8)?;
    assert_eq!(fresh, bits);
    assert_eq!(hits, 0);
    Ok(())
}

#[test]
fn reduced_passive_boundary_reuses_exact_factor() -> Result<()> {
    let c = mesh(5)?;
    let mut cfg = config(BackwardEuler, 1, FullFactorPerStage);
    cfg.reduced_newton = true;
    let (fresh, _, _) = trace(c.worker_clone()?, cfg.clone(), 12)?;
    cfg.sparse_lu_mode = CrossStageRefactor;
    let (bits, _, hits) = trace(c, cfg, 12)?;
    assert_eq!(bits, fresh);
    assert_eq!(hits, 11);
    Ok(())
}

#[test]
fn restore_discards_both_numeric_slots() -> Result<()> {
    let mut cfg = config(BackwardEuler, 1, CrossStageRefactor);
    cfg.adaptive = true;
    let mut sim = Simulator::new(mesh(8)?, cfg, vec![], false)?;
    sim.step(4. * H)?;
    let saved = sim.snapshot()?;
    let first = sim.step(4. * H)?.0;
    let hits = sim.circuit.linear_lu_hits();
    assert_eq!(hits, 2);
    sim.restore(&saved)?;
    let replay = sim.step(4. * H)?.0;
    assert_eq!(hits, sim.circuit.linear_lu_hits());
    for (x, y) in first.last.iter().zip(replay.last.iter()) {
        assert_eq!(x.to_bits(), y.to_bits());
    }
    Ok(())
}

#[test]
fn passive_edits_rebuild_the_bound_stamps() -> Result<()> {
    // Scalar R and C are immutable on a built Circuit. Re-elaborate each
    // edit as a deck sweep does, then compare to a fresh, uncached worker.
    let mut deck = "I1 0 a PWL(0 0 1n 1m)\nR1 a 0 100\nC1 a 0 1p".to_owned();
    let mut previous = Vec::new();
    for (from, to) in [("100", "100"), ("100", "200"), ("1p", "3p")] {
        deck = deck.replace(from, to);
        let c = parse_netlist(&deck)?;
        assert_eq!(c.linear_lu_hits(), 0);
        let (reference, _, _) = trace(
            c.worker_clone()?,
            config(BackwardEuler, 1, FullFactorPerStage),
            8,
        )?;
        let (bits, calls, hits) = trace(c, config(BackwardEuler, 1, CrossStageRefactor), 8)?;
        assert_eq!((calls, hits), (1, 7));
        assert_eq!(bits, reference);
        assert_ne!(bits, previous);
        previous = bits;
    }
    Ok(())
}

#[test]
fn dense_and_schur_match_fresh_dispatch() -> Result<()> {
    for backend in [
        Backend::Auto,
        Backend::Schur {
            border: vec![0],
            num_workers: 1,
        },
    ] {
        let c = mesh(3)?;
        let mut cfg = config(BackwardEuler, 1, FullFactorPerStage);
        cfg.backend = backend;
        let (reference, _, _) = trace(c.worker_clone()?, cfg.clone(), 10)?;
        cfg.sparse_lu_mode = CrossStageRefactor;
        let (bits, _, hits) = trace(c, cfg, 10)?;
        assert_eq!(hits, 9);
        assert_eq!(bits, reference);
    }
    Ok(())
}
