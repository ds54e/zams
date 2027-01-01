use super::*;

#[path = "../tests/support/control_probe.rs"]
mod control_probe;

struct Polynomial {
    node: [Node; 1],
    law: fn(f64) -> (f64, f64),
}
impl DeviceEval for Polynomial {
    fn nodes(&self) -> &[Node] {
        &self.node
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
        (s.f[0], s.jf[0]) = (self.law)(p.x[0]);
        Default::default()
    }
}

fn one_port(law: fn(f64) -> (f64, f64)) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.device(Box::new(Polynomial { node: [p], law }));
    b.build()
}

fn search<'a>(c: &'a Circuit, stop: &'a AtomicBool) -> DcSearch<'a> {
    DcSearch::new(c, 0., &Backend::Auto, DcTerms::CLEAN, stop)
}

fn dc_trajectory(workers: usize, load: fn(&mut CircuitBuilder, Node)) -> Result<Vec<Vec<u64>>> {
    let mut b = CircuitBuilder::new();
    // Independent pairs reach the parallel sparse LU threshold. Vary the
    // drive so the largest correction need not be on the first row.
    for i in 0..1024 {
        let input = b.private_node();
        let out = b.private_node();
        b.current(GROUND, input, Source::Dc(1.2e-3 + (i % 7) as f64 * 1e-4));
        b.resistor(input, GROUND, 1e3);
        b.resistor(input, out, 500.);
        load(&mut b, out);
    }
    let c = b.build()?;
    trace_dc(&c, workers, &Backend::Sparse)
}

fn trace_dc(c: &Circuit, workers: usize, backend: &Backend) -> Result<Vec<Vec<u64>>> {
    c.set_osdi_workers(workers);
    c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
    let root = c.dc_newton(
        0.,
        &c.initial(),
        backend,
        DcTerms::CLEAN,
        &AtomicBool::new(false),
    )?;
    let mut trace = c
        .workspace
        .lock()
        .unwrap()
        .newton_scratch
        .dc_trace
        .take()
        .unwrap();
    assert_eq!(trace.len(), c.dc_stats().iterations);
    assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
    trace.push(root.iter().map(|v| v.to_bits()).collect());
    Ok(trace)
}

#[test]
fn repeated_operating_points_reuse_scratch_at_zero_ulp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let out = b.node("out");
    b.named_current("bias", GROUND, input, Source::Dc(0.), Default::default())?;
    b.resistor(input, GROUND, 1e4);
    b.diode(input, GROUND, 1e-15, 0.025);
    b.vccs(out, GROUND, input, GROUND, 1e-4);
    b.resistor(out, GROUND, 1e4);
    let circuit = b.build()?;
    let run = |workers, reuse: bool| -> Result<_> {
        let mut c = circuit.worker_clone()?;
        c.set_osdi_workers(workers);
        c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
        let mut guess = None;
        let mut previous = None;
        let mut storage = None;
        let mut points = Vec::new();
        for v in [0., 1e-6, 1e-4, 1e-4, 2e-6, -0.] {
            if !reuse {
                c.workspace.lock().unwrap().dc_scratch = None;
            }
            let x = c.operating_point_at_with_prev_bias(
                0.,
                guess.as_deref(),
                Some(("bias", v)),
                previous,
                &Backend::Sparse,
            )?;
            let w = c.workspace.lock().unwrap();
            let scratch = w.dc_scratch.as_ref().unwrap();
            if reuse {
                assert!(!scratch.block.x.is_empty());
                let ptr = scratch.block.x.as_ptr();
                assert_eq!(*storage.get_or_insert(ptr), ptr);
            }
            points.push((
                w.dc_stats.iterations,
                x.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
            ));
            previous = Some(v);
            guess = Some(x);
        }
        let trace = c
            .workspace
            .lock()
            .unwrap()
            .newton_scratch
            .dc_trace
            .take()
            .unwrap();
        assert!(!trace.is_empty());
        Ok((points, trace))
    };
    let reference = run(1, false)?;
    for workers in [1, 20] {
        assert_eq!(run(workers, true)?, reference);
    }
    Ok(())
}

#[test]
fn profiling_dc_snapshots_are_per_solve_and_sessions_accumulate() -> Result<()> {
    use crate::profiling::{Counters, StageTimings};

    // Use enough independent rows to accumulate even the shortest phases
    // across multiple ticks of a 100 ns clock.
    const ROWS: u64 = 32;
    let mut b = CircuitBuilder::new();
    for _ in 0..ROWS {
        let p = b.private_node();
        b.device(Box::new(Polynomial {
            node: [p],
            law: |x| (x - 0.5, 1.),
        }));
    }
    let c = b.build()?;
    let mut timings = StageTimings::default();
    let mut expected = Counters::default();
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let reference = c
            .dc(0., &Backend::Sparse)?
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>();
        assert_eq!(c.dc_stats().counters, Counters::default());
        timings.measure(|| -> Result<()> {
            for _ in 0..2 {
                let x = c.dc(0., &Backend::Sparse)?;
                assert_eq!(
                    x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                    reference
                );
                let work = c.dc_stats().counters;
                // One initial SCC sample and a trial per row.
                assert_eq!(work.scc_evals, ROWS + 1);
                assert!(work.eval_ns > 0 && work.scatter_ns > 0);
                assert!(work.lu_factor_ns > 0 && work.lu_solve_ns > 0);
                assert!(work.residual_check_ns > 0);
                expected.scc_evals += work.scc_evals;
                expected.eval_ns += work.eval_ns;
                expected.scatter_ns += work.scatter_ns;
                expected.lu_factor_ns += work.lu_factor_ns;
                expected.lu_solve_ns += work.lu_solve_ns;
                expected.residual_check_ns += work.residual_check_ns;
            }
            Ok(())
        })?;
        assert_eq!(timings.counters, expected);
    }
    Ok(())
}

#[test]
fn profiling_preserves_every_parallel_newton_iterate() -> Result<()> {
    let load = |b: &mut CircuitBuilder, out| {
        b.mos1(Mos1::new(crate::MosType::Nmos, out, out, GROUND, GROUND));
    };
    let reference = dc_trajectory(1, load)?;
    for workers in [1, 20] {
        let mut timings = crate::profiling::StageTimings::default();
        let trace = timings.measure(|| dc_trajectory(workers, load))?;
        assert_eq!(trace, reference);
        assert!(timings.counters.eval_ns > 0);
        assert!(timings.counters.lu_solve_ns > 0);
    }
    Ok(())
}

#[test]
fn profiling_counts_chords_and_watchdog_rejections_without_changing_bits() -> Result<()> {
    let run = |workers| -> Result<_> {
        // The full Newton step overshoots, and the first half step is exact.
        let dc = one_port(|x| (x + 4. * x.powi(3) - 1., 1. + 12. * x * x))?;
        dc.set_osdi_workers(workers);
        let root = dc.dc(0., &Backend::Sparse)?;
        // The quadratic contracts fast enough to reuse both fresh tangents
        // (Newton iterations zero and two), once each.
        let tran = one_port(|x| (x + x * x, 1. + 2. * x))?;
        tran.set_osdi_workers(workers);
        let (x, _) = tran.stage(1., &[-0.], 1., &[0.001], &Backend::Sparse)?;
        Ok(([root[0].to_bits(), x[0].to_bits()], dc.dc_stats().counters))
    };
    let reference = run(1)?.0;
    let mut timings = crate::profiling::StageTimings::default();
    for (i, workers) in [1, 20].into_iter().enumerate() {
        assert_eq!(run(workers)?.0, reference);
        let (bits, dc) = timings.measure(|| run(workers))?;
        assert_eq!(bits, reference);
        assert_eq!(dc.watchdog_backtracks, 1);
        assert_eq!(dc.chord_hits, 0);
        assert_eq!(timings.counters.watchdog_backtracks, i as u64 + 1);
        assert_eq!(timings.counters.chord_hits, 2 * (i as u64 + 1));
    }
    Ok(())
}

fn check_dense_dc_pivots(load: fn(&mut CircuitBuilder, Node)) -> Result<()> {
    use crate::linear::DENSE_FACTORS;

    let run = |workers, force| -> Result<_> {
        let mut b = CircuitBuilder::new();
        // The voltage constraint swaps rows. The load changes the tangent
        // and its row scale while the source constraint remains fixed.
        let supply = b.private_node();
        let out = b.private_node();
        b.voltage(supply, GROUND, Source::Dc(1.2));
        b.resistor(supply, out, 1500.);
        load(&mut b, out);
        let c = b.build()?;
        c.workspace.lock().unwrap().newton_scratch.force_dc_pivoting = force;
        let before = DENSE_FACTORS.get();
        let trace = trace_dc(&c, workers, &Backend::Auto)?;
        assert_eq!(c.sparse_calls(), (0, 0));
        Ok((trace, DENSE_FACTORS.get() - before))
    };
    let (reference, full) = run(1, true)?;
    assert_eq!(full, reference.len() - 1);
    assert!(full > 2);
    for workers in [1, 20] {
        let (actual, searches) = run(workers, false)?;
        assert_eq!(actual, reference);
        assert_eq!(searches, 1);
    }
    Ok(())
}

#[test]
fn dense_diode_dc_reuses_pivots_with_bit_exact_trajectory() -> Result<()> {
    check_dense_dc_pivots(|b, out| {
        b.diode(out, GROUND, 1e-14, 0.026);
    })
}

#[test]
fn dense_mos_dc_reuses_pivots_with_bit_exact_trajectory() -> Result<()> {
    check_dense_dc_pivots(|b, out| {
        b.mos1(Mos1::new(crate::MosType::Nmos, out, out, GROUND, GROUND));
    })
}

// Pin one output at every iterate (including the seed and final root) to
// the pre-optimization solve, then compare every row across worker counts.
fn check_dc_trajectory(load: fn(&mut CircuitBuilder, Node), expected: &[f64]) -> Result<()> {
    let serial = dc_trajectory(1, load)?;
    let parallel = dc_trajectory(20, load)?;
    assert_eq!(serial.len(), expected.len());
    assert_eq!(parallel.len(), serial.len());
    for (i, ((a, b), v)) in serial.iter().zip(&parallel).zip(expected).enumerate() {
        assert_eq!(a[1], v.to_bits(), "output at iterate {i}");
        for (row, (x, y)) in a.iter().zip(b).enumerate() {
            assert_eq!(x, y, "iterate {i}, row {row}");
        }
    }
    Ok(())
}

#[test]
fn diode_dc_trajectory_matches_across_workers() -> Result<()> {
    check_dc_trajectory(
        |b, out| {
            b.diode(out, GROUND, 1e-14, 0.026);
        },
        &[
            0.,
            0.0734490536916214,
            0.14606798398987758,
            0.21755016711716973,
            0.28784386044377785,
            0.35735918788383986,
            0.4341009575937921, // REBASELINE-2, two ULPs below the glibc iterate.
            0.5195927010485331,
            0.5991193200335647,
            0.664377374724782,
            0.6460481220313565,
            0.6358576699825714,
            0.6333571242973761,
            0.6332344840083758,
            0.6332342065807867,
            0.6332342065793715,
        ],
    )
}

#[test]
fn mos_dc_trajectory_matches_across_workers() -> Result<()> {
    check_dc_trajectory(
        |b, out| {
            b.mos1(Mos1::new(crate::MosType::Nmos, out, out, GROUND, GROUND));
        },
        &[
            0.,
            0.6666666662044587,
            1.0408332253121384,
            0.9842364136207944,
            0.9828603004342911,
            0.9828594877229303,
            0.9828594877226468,
        ],
    )
}

// Resistive ladders with a changing diagonal. The bias is far enough from
// both anchors that the ten-iteration endpoint probes cannot skip the ramps.
fn nonlinear_ladders(n: usize, length: usize) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let mut previous = None;
    for i in 0..n {
        let node = b.private_node();
        b.device(Box::new(Polynomial {
            node: [node],
            law: |v| (1e-3 * v + 1e-7 * v.powi(3), 1e-3 + 3e-7 * v * v),
        }));
        b.current(GROUND, node, Source::Dc(0.025 + (i % 5) as f64 * 1e-4));
        if i % length != 0 {
            b.resistor(node, previous.unwrap(), 5e3);
        }
        previous = Some(node);
    }
    b.build()
}

#[test]
fn sparse_newton_and_continuation_share_one_analysis_across_workers() -> Result<()> {
    use crate::linear::SPARSE_ANALYSES;
    use crate::SparseLuMode::{CrossStageRefactor, FullFactorPerStage};

    let stop = AtomicBool::new(false);
    // Independent pairs give the parallel LU schedule wide levels.
    let seed = [0.; 2048];
    let run = |mut c: Circuit, workers, mode, lane| -> Result<_> {
        c.set_osdi_workers(workers);
        c.sparse_lu_mode = mode;
        let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        let root = match lane {
            0 => path.gmin(&seed, 1e-3)?,
            1 => path.sources(&seed, 0.125, 0.)?,
            _ => c.dc(0., &Backend::Sparse)?,
        };
        assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
        let (full, updates) = c.sparse_calls();
        assert!(updates > 1);
        if mode == CrossStageRefactor {
            assert_eq!(full, 1);
        } else if lane != 2 {
            assert!(full > 1);
        }
        Ok((
            root.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            path.steps,
            c.dc_stats().iterations,
        ))
    };
    let before = SPARSE_ANALYSES.get();
    let reference = (0..3)
        .map(|lane| {
            run(
                nonlinear_ladders(seed.len(), 2)?,
                1,
                FullFactorPerStage,
                lane,
            )
        })
        .collect::<Result<Vec<_>>>()?;
    assert!(reference[0].1.gmin > 1 && reference[1].1.sources > 1);
    assert_eq!(SPARSE_ANALYSES.get() - before, 3);

    let c = nonlinear_ladders(seed.len(), 2)?;
    let before = SPARSE_ANALYSES.get();
    for workers in [1, 20] {
        for (lane, expected) in reference.iter().enumerate() {
            let actual = run(c.worker_clone()?, workers, CrossStageRefactor, lane)?;
            assert_eq!(&actual, expected);
        }
    }
    assert_eq!(SPARSE_ANALYSES.get() - before, 1);
    Ok(())
}

#[test]
fn sparse_block_newton_analyzes_the_ladder_once() -> Result<()> {
    use crate::linear::SPARSE_ANALYSES;

    let stop = AtomicBool::new(false);
    let mut reference = None;
    for workers in [1, 20] {
        let c = nonlinear_ladders(48, 48)?;
        c.set_osdi_workers(workers);
        let before = SPARSE_ANALYSES.get();
        let x = search(&c, &stop).scc(&[0.; 48], false)?;
        assert!(c.dc_stats().iterations > 10);
        assert_eq!(SPARSE_ANALYSES.get() - before, 1);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        let bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
    }
    Ok(())
}

#[test]
fn warm_sparse_source_steps_recycle_newton_and_line_search_buffers() -> Result<()> {
    use crate::circuit::workspace_tests::ALLOCATIONS;

    let c = nonlinear_ladders(48, 48)?;
    let stop = AtomicBool::new(false);
    let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
    // A shunted ramp avoids the deliberately failing endpoint probe.
    let warm = path.sources(&[0.; 48], 0.125, 1e-3)?;
    c.workspace.lock().unwrap().newton_scratch.recycle(warm);
    ALLOCATIONS.set(Some(0));
    let result = path.sources(&[0.; 48], 0.125, 1e-3);
    let allocations = ALLOCATIONS.take();
    let x = result?;
    assert!(x[0] > 10.);
    assert_eq!(allocations, Some(0));
    Ok(())
}

#[test]
fn dense_dc_repivots_at_growth_limit_zero_and_changed_tie() -> Result<()> {
    use crate::linear::DENSE_FACTORS;

    let mut b = CircuitBuilder::new();
    let x = b.private_node();
    let y = b.private_node();
    b.device(Box::new(Polynomial {
        node: [x],
        law: |v| (0.5 * v * v, v),
    }));
    b.vccs(x, GROUND, y, GROUND, 1024.);
    b.vccs(y, GROUND, x, GROUND, 1.);
    let c = b.build()?;
    let eq = Equation::Dc(DcTerms::CLEAN);
    let mut w = c.workspace.lock().unwrap();
    let mut factors = None;
    // Row scaling divides the first pivot by 1024. The original units
    // still favor it on both sides of the scaled multiplier guard.
    let limit = 1024. * 1e-3_f64;
    for (iter, (diag, scale, full)) in [
        (2., 1024., 1),
        (limit.next_up(), 1024., 0),
        (limit, 1024., 1),
        (limit.next_down(), 1024., 1),
        (2., 1024., 1),
        (0., 1024., 1),
        (2., 1., 1),
        (1., 1., 1), // equal magnitudes select the last row
        (1., 1., 0),
        (1., 0., 1), // the second diagonal vanishes after elimination
        (1., 1., 1), // the failed update must leave no usable factors
    ]
    .into_iter()
    .enumerate()
    {
        w.stamp(&c, 0., &[diag, 0.], eq);
        *w.matrix.checked_entry_mut(0, 1).unwrap() = scale;
        w.rhs.copy_from_slice(&[diag + scale, 1.]);
        let before = DENSE_FACTORS.get();
        let result = w.solve_iteration(
            eq,
            &Backend::Auto,
            iter,
            true,
            Default::default(),
            &mut factors,
        );
        assert_eq!(DENSE_FACTORS.get() - before, full, "iteration {iter}");
        if scale == 0. {
            assert!(result.is_err());
            assert!(factors.is_none());
            continue;
        }
        let (actual, metrics) = result?;
        assert!(!metrics.sparse_fallback);
        let mut fresh = Factorization::with_pivoting(&w.matrix, &Backend::Auto, 1, false)?;
        let (expected, _) = fresh.solve(&w.matrix, &w.rhs)?;
        assert!(actual
            .iter()
            .zip(expected)
            .all(|(x, y)| x.to_bits() == y.to_bits()));
    }
    Ok(())
}

#[test]
fn dc_refactor_preserves_threshold_and_recovers_after_a_singular_stamp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let x = b.private_node();
    let y = b.private_node();
    b.device(Box::new(Polynomial {
        node: [x],
        law: |v| (0.5 * v * v, v),
    }));
    b.vccs(x, GROUND, y, GROUND, 1.);
    b.vccs(y, GROUND, x, GROUND, -43.);
    b.resistor(y, GROUND, 1.);
    let c = b.build()?;
    let eq = Equation::Dc(DcTerms::CLEAN);
    let mut w = c.workspace.lock().unwrap();
    let Workspace { matrix, sparse, .. } = &mut *w;
    CachedNewtonLu::prepare(
        &mut sparse[0],
        matrix,
        &Backend::Sparse,
        1,
        &c.core.plans.newton_plan,
    )?;
    let solve = |w: &mut Workspace, diag, iter| {
        w.stamp(&c, 0., &[diag, 0.], eq);
        w.rhs.copy_from_slice(&[1., 2.]);
        w.solve_iteration(
            eq,
            &Backend::Sparse,
            iter,
            true,
            Default::default(),
            &mut None,
        )
    };
    // Dividing before comparing would reject the exact boundary.
    let limit = 0.1_f64 * 43.;
    let first = solve(&mut w, limit, 0)?.0;
    solve(&mut w, limit.next_up(), 1)?;
    solve(&mut w, limit, 2)?;
    assert_eq!(w.lu_calls, (1, 2));
    solve(&mut w, limit.next_down(), 3)?;
    assert_eq!(w.lu_calls, (2, 2));
    assert!(solve(&mut w, -43., 4).is_err());
    let recovered = solve(&mut w, limit, 0)?.0;
    assert_eq!(w.lu_calls, (3, 2));
    assert!(first
        .iter()
        .zip(recovered)
        .all(|(a, b)| a.to_bits() == b.to_bits()));
    Ok(())
}

#[test]
fn dc_norms_respect_strict_update_and_inclusive_residual_limits() -> Result<()> {
    let c = one_port(|x| (x, 1.))?;
    let update = 1e-12_f64;
    assert!(c.small_update(&[update.next_down()], &[0.]));
    assert!(!c.small_update(&[update], &[0.]));

    let scale = [0.75];
    let limit = 1e-12_f64 + 1e-10 * scale[0];
    assert!(c.search_balanced(&[-limit], &scale));
    assert!(!c.search_balanced(&[-limit.next_up()], &scale));
    assert!(!c.search_balanced(&[f64::NAN], &scale));
    assert!(!c.search_balanced(&[0.], &[f64::INFINITY]));
    Ok(())
}

#[test]
fn issue_2157_osdi_dc_milliohm_feeds_preserve_total_leakage() -> Result<()> {
    // Each 1 kOhm native load draws about 2 pA. Only a few ulps of
    // voltage separate the supply and each tap, even at full bias.
    let bias = 1.8 - 2e-9;
    // At 3 mOhm even the assembled diagonal loses low bits.
    for (count, r) in [(50, 1e-3), (50, 3e-3), (120, 1e-2)] {
        let mut b = CircuitBuilder::with_mock_resistor()?;
        let [dd, low] = ["dd", "low"].map(|s| b.node(s));
        let supply = b.voltage(dd, GROUND, Source::Dc(1.8));
        b.voltage(low, GROUND, Source::Dc(bias));
        for _ in 0..count {
            let tap = b.private_node();
            b.resistor(dd, tap, r);
            b.add_osdi_instance("resistor", &[], &[], &[], &[tap, low], 25.)?;
        }
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            let worker = c.worker_clone()?;
            worker.set_osdi_workers(workers);
            let x = worker.dc(0., &Backend::Auto)?;
            let leakage = count as f64 * (1.8 - bias) / (1000. + r);
            assert!((x[supply.0] + leakage).abs() < 1e-14, "{count}: {x:?}");
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn dc_roundoff_rejects_net_current_on_stiff_interconnect() -> Result<()> {
    let run = |workers, across_wire| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let input = b.node("input");
        let load = b.node("load");
        b.resistor(input, load, 1e-6);
        b.resistor(load, GROUND, 500e6);
        let injection = if across_wire { input } else { load };
        b.current(GROUND, injection, Source::Dc(2e-9));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let mut x = c.initial();
        x[load.0] = 1.01058;
        x[input.0] = x[load.0] + if across_wire { 2e-15 } else { 0. };
        let mut w = c.workspace.lock().unwrap();
        w.mode = DC_MODE;
        w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
        let accepted = c.dc_converged(0., &x, DcTerms::CLEAN, &mut w, ResidualCheck::Standard);
        let net = w.newton_scratch.flow.r.iter().sum::<f64>();
        assert!((net - 21.16e-12).abs() < 1e-23);
        assert!(!accepted);
        drop(w);

        let x = c.dc(0., &Backend::Auto)?;
        for &v in &x {
            assert!((v - 1.).abs() < 1e-9, "{x:?}");
        }
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    for across_wire in [false, true] {
        assert_eq!(run(1, across_wire)?, run(20, across_wire)?);
    }
    Ok(())
}

#[test]
fn dc_roundoff_checks_each_stiff_island_separately() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, q, r, s] = ["p", "q", "r", "s"].map(|name| b.node(name));
    b.resistor(p, q, 0.01);
    b.resistor(q, r, 1.);
    b.resistor(r, s, 0.01);
    b.current(p, s, Source::Dc(3e-12));
    let circuit = b.build()?;
    // Each 100 S pair is out of balance by 3 pA. The 1 S link cannot
    // explain cancellation between the pairs, even at high common mode.
    assert!(!circuit.dc_balanced(0., &[10.; 4], DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn dc_roundoff_includes_a_native_contact_with_a_shared_gate() -> Result<()> {
    let mut b = probe_builder()?;
    b.set_newton_tolerances(1e-6, 1e-14, 1e-9)?;
    let out = b.node("out");
    let drain = b.node("drain");
    let other = b.node("other");
    // Two 1 mOhm contacts share out. A tied gate adds a 15 uS
    // derivative to just one side of the native contact.
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 1000.)],
        &[out, drain],
        27.,
    )?;
    b.resistor(out, other, 1e-3);
    b.vccs(drain, GROUND, out, other, 15e-6);
    b.current(out, drain, Source::Dc(90e-15));
    let supply = b.voltage(other, GROUND, Source::Dc(1.));
    let c = b.build()?;
    let mut x = c.initial();
    for node in [out, drain, other] {
        x[node.0] = 1.;
    }
    // The 90 fA cancels only if the whole island is visited.
    assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    x[supply.0] = 50e-15;
    assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn dc_roundoff_accepts_access_kcl_only_in_standard_mode() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let rail = b.node("rail");
        let load = b.node("load");
        let branch = b.voltage(rail, GROUND, Source::Dc(3.3));
        b.resistor(rail, load, 1e-5);
        // The required 2e-16 V drop is less than half an ulp at 3.3 V.
        b.current(load, GROUND, Source::Dc(2e-11));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        assert_eq!(c.current_tolerance(), 1e-12);
        // With zero branch current, only the load row has a residual.
        let mut x = c.initial();
        x[rail.0] = 3.3;
        x[load.0] = 3.3;
        let mut w = c.workspace.lock().unwrap();
        w.mode = DC_MODE;
        w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
        assert!(!c.dc_converged(0., &x, DcTerms::CLEAN, &mut w, ResidualCheck::Standard));
        // With the source supplying the load, the two residuals cancel.
        x[branch.0] = -2e-11;
        w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
        assert!(c.dc_converged(0., &x, DcTerms::CLEAN, &mut w, ResidualCheck::Standard));
        let flow = &w.newton_scratch.flow;
        let r = flow.r[load.0].abs();
        let s = flow.scale[load.0];
        let magnitude = (x[rail.0].abs() + x[load.0].abs()) / 1e-5;
        assert_eq!(r, 2e-11);
        assert!(r > 1e-12 + 1e-10 * s);
        assert!(r < 8. * f64::EPSILON * magnitude);
        assert!(r < 1e-9 + 1e-6 * s);
        assert!(!c.dc_converged(0., &x, DcTerms::CLEAN, &mut w, ResidualCheck::Strict));
        drop(w);

        let x = c.dc(0., &Backend::Auto)?;
        let r = c.dc_residual(0., &x)?[load.0].abs();
        assert!((1.9e-11..2.5e-11).contains(&r), "{r:e}");
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn dc_roundoff_restores_reduced_contact_for_sub_ulp_drop() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let input = b.node("input");
        let load = b.node("load");
        // 20 pA through 10 microohms drops less than half an ulp at 3.3 V.
        b.current(GROUND, input, Source::Dc(20e-12));
        b.resistor(input, load, 1e-5);
        b.device(Box::new(Polynomial {
            node: [load],
            law: |v| {
                let d = v - 3.3;
                (d + d * d * d, 1. + 3. * d * d)
            },
        }));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        assert_eq!(c.workspace.lock().unwrap().dc_contacts.len(), 1);
        let x = c.dc(0., &Backend::Auto)?;
        assert_eq!(c.dc_stats().stage, 0);
        assert_eq!(x[input.0], x[load.0]);
        assert!((x[load.0] - 3.3 - 20e-12).abs() < 1e-15);
        let r = c.dc_residual(0., &x)?;
        assert_eq!(r[input.0], -20e-12);
        assert!((r[input.0] + r[load.0]).abs() <= c.current_tolerance());
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn dc_roundoff_never_relaxes_voltage_source_kvl() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let out = b.node("out");
    b.voltage(rail, GROUND, Source::Dc(1e4));
    let branch = b.voltage(out, rail, Source::Dc(0.));
    let c = b.build()?;
    let mut x = c.initial();
    x[rail.0] = 1e4;
    x[out.0] = x[rail.0].next_up();
    // The common-mode voltage makes the magnitude bound exceed the KVL error.
    let r = c.dc_residual(0., &x)?[branch.0].abs();
    assert!(r > 1e-12 + 1e-10 * r);
    assert!(r < 8. * f64::EPSILON * (x[rail.0] + x[out.0]));
    assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn dc_roundoff_on_high_voltage_series_resistors_keeps_net_kcl() -> Result<()> {
    for (deck, rail, load, series) in [
        (
            "V1 a 0 400\nR1 a b 17u\nR2 b c 12u\nR3 c out 18.4u\nRL out 0 1.08meg",
            400.,
            1.08e6,
            47.4e-6,
        ),
        (
            "V1 a 0 3300\nR1 a out 100u\nRL out 0 1g",
            3300.,
            1e9,
            100e-6,
        ),
    ] {
        let c = crate::parse_netlist(deck)?;
        let mut x = c.dc(0., &Backend::Auto)?;
        let out = c.node("out").unwrap().0;
        let supply = c.branch("v1").unwrap().0;
        let current = rail / (load + series);
        assert!((x[supply] + current).abs() < 1e-12, "{x:?}");
        assert!((x[out] - (rail - current * series)).abs() <= 1e-12);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        // A real imbalance cannot be attributed to the internal series drops.
        x[supply] += 1e-10;
        assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    }
    Ok(())
}

#[test]
fn dc_roundoff_on_high_voltage_series_resistors_with_diode_keeps_local_kcl() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let mid = b.node("mid");
    let out = b.node("out");
    let bias = b.node("bias");
    let supply = b.voltage(rail, GROUND, Source::Dc(3300.));
    b.resistor(rail, mid, 1e-4);
    b.resistor(mid, out, 1e-4);
    b.current(out, GROUND, Source::Dc(1.1e-9));
    b.diode(bias, GROUND, 1e-15, 0.026);
    let c = b.build()?;
    assert!(!c.core.passive_rlc);

    // At 3300 V, one ulp across 100 microohms is about 4.55 nA.
    // The 1.1 nA residuals exceed the cap but fit the series bound.
    let mut x = c.initial();
    x[rail.0] = 3300.;
    x[mid.0] = 3300.;
    x[out.0] = 3300.;
    x[supply.0] = -1.1e-9;
    assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);

    // Raising the output by one ulp leaves net island KCL unchanged.
    // The output residual is now 5.65 nA, beyond its single resistor's bound.
    x[out.0] = x[out.0].next_up();
    let r = c.dc_residual(0., &x)?;
    assert!((5.6e-9..5.7e-9).contains(&r[out.0]));
    assert!((r[rail.0] + r[mid.0] + r[out.0]).abs() < 1e-12);
    assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn dc_roundoff_caps_large_jacobian_allowance() -> Result<()> {
    let c = one_port(|v| (1e15 * (v - 1.) + 1e-3, 1e15))?;
    let x = [1.];
    let r = c.dc_residual(0., &x)?[0].abs();
    assert!(r > 1e-9 + 1e-6 * r);
    assert!(r < 8. * f64::EPSILON * 1e15);
    assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn high_voltage_current_laws_grow_the_dc_trust_radius() -> Result<()> {
    // Like a typed law, this device supplies a tangent but no B-source label.
    let check = |law, expected: f64| -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("o");
        b.device(Box::new(Polynomial { node: [p], law }));
        b.resistor(p, GROUND, 10.);
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            assert!((x[p.0] - expected).abs() < 1e-12);
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            assert!(c.dc_stats().iterations < 20);
            Ok(x[p.0].to_bits())
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    };
    check(|v| ((v - 400.) / 0.1, 10.), 4000. / 10.1)?;
    check(|_| (-25.5, 0.), 255.)?;
    check(|_| (1000., 0.), -10000.)?;

    // Doubling the radius takes over 16 steps to move even 1% of the way.
    let c = one_port(|v| (v - 1e9, 1.))?;
    let terms = DcTerms {
        cold_init: true,
        watchdog: Watchdog::ColdDirect,
        ..DcTerms::CLEAN
    };
    let x = search(&c, &AtomicBool::new(false)).newton(&[0.], terms)?;
    assert_eq!(x, [1e9]);
    Ok(())
}

#[test]
fn issue_2380_limiter_plateau_preserves_ordinary_backtracking() -> Result<()> {
    // At gate = a the residual norm is hypot(2^-28 * (1-a), a^2).
    // The first live tangent rounds to the initial norm. The first
    // decreasing power-of-two step is 2^-19.
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    b.resistor(gate, GROUND, 2_f64.powi(28));
    b.current(GROUND, gate, Source::Dc(2_f64.powi(-28)));
    square_source(&mut b, gate)?;
    let c = b.build()?;
    let x = c.initial();
    let mut next = x.clone();
    next[gate.0] = 1.;
    assert_eq!(c.limiter_crossing(0., &x, &next, 1.), Some(2_f64.powi(-64)));
    let mut w = c.workspace.lock().unwrap();
    w.mode = DC_MODE;
    w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
    c.watchdog(
        0.,
        &x,
        &mut next,
        DcTerms::CLEAN,
        1.,
        Watchdog::Standard.radius().unwrap(),
        &mut w,
        None,
        &[],
        &AtomicBool::new(false),
    )?;
    assert_eq!(next[gate.0], 2_f64.powi(-19));
    Ok(())
}

#[test]
fn issue_2380_only_ordinary_storage_failures_block_comparator_retry() -> Result<()> {
    struct Comparator {
        pins: [Node; 2],
        invalid: f64,
    }
    impl DeviceEval for Comparator {
        fn nodes(&self) -> &[Node] {
            &self.pins
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_dc_discontinuity(&self) -> bool {
            true
        }
        fn storage_error(&self, _: &[f64]) -> Option<String> {
            Some("invalid comparator charge".into())
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            // Every positive step increases the residual, even after 31 halvings.
            s.f[0] = if p.x[0] > 0. { 2. } else { -1. };
            s.f[1] = -s.f[0];
            if p.x[0] == self.invalid {
                s.q[0] = f64::NAN;
            }
            Default::default()
        }
    }

    let probe = 2_f64.powi(-64);
    for invalid in [probe, 0.5] {
        let mut b = CircuitBuilder::new();
        let gate = b.node("gate");
        b.resistor(gate, GROUND, 1.);
        b.device(Box::new(Comparator { pins: [gate, GROUND], invalid }));
        square_source(&mut b, gate)?;
        let c = b.build()?;
        let x = c.initial();
        let mut next = x.clone();
        next[gate.0] = 1.;
        assert_eq!(c.limiter_crossing(0., &x, &next, 1.), Some(probe));
        let mut w = c.workspace.lock().unwrap();
        w.mode = DC_MODE;
        w.stamp(&c, 0., &x, Equation::Dc(DcTerms::CLEAN));
        let result = c.watchdog(
            0., &x, &mut next, DcTerms::CLEAN, 1., Watchdog::Standard.radius().unwrap(),
            &mut w, None, &[], &AtomicBool::new(false),
        );
        if invalid == probe {
            assert!(result?.crossed_jump);
            assert_eq!(next[gate.0], 1.);
        } else {
            assert!(is_storage_error(&result.unwrap_err()));
        }
    }
    Ok(())
}

#[test]
fn watchdog_backtracks_until_terminal_residual_decreases() -> Result<()> {
    use crate::circuit::workspace_tests::ALLOCATIONS;

    let c = one_port(|x| (x.powi(3) - 2. * x + 2., 3. * x * x - 2.))?;
    let mut w = c.workspace.lock().unwrap();
    w.mode = DC_MODE;
    w.stamp(&c, 0., &[1.], Equation::Dc(DcTerms::CLEAN));
    // Size only the terminal sample buffers. Even the first line search
    // should need no further storage for the step or merit calculation.
    assert!(!c.dc_converged(0., &[1.], DcTerms::CLEAN, &mut w, ResidualCheck::Standard));
    let mut next = [0.];
    ALLOCATIONS.set(Some(0));
    let result = c.watchdog(
        0.,
        &[1.],
        &mut next,
        DcTerms::CLEAN,
        1.,
        Watchdog::Standard.radius().unwrap(),
        &mut w,
        None,
        &[],
        &AtomicBool::new(false),
    );
    let allocations = ALLOCATIONS.take();
    result?;
    assert_eq!(allocations, Some(0));
    assert_eq!(next, [0.75]);
    Ok(())
}

#[test]
fn cancellation_during_a_device_sample_stops_recovery_loops() -> Result<()> {
    static STOP: AtomicBool = AtomicBool::new(false);
    let c = one_port(|x| {
        STOP.store(true, Ordering::Relaxed);
        (x * x - 1., 2. * x)
    })?;
    let cancelled = error("DC candidate superseded");
    let path = search(&c, &STOP);

    STOP.store(false, Ordering::Relaxed);
    let terms = DcTerms {
        watchdog: Watchdog::Disabled,
        ..DcTerms::CLEAN
    };
    assert_eq!(path.newton(&[2.], terms).unwrap_err(), cancelled);

    STOP.store(false, Ordering::Relaxed);
    assert_eq!(path.pta(&[1.], 1e-9).unwrap_err(), cancelled);
    STOP.store(false, Ordering::Relaxed);
    assert_eq!(path.scc(&[1.], false).unwrap_err(), cancelled);

    let mut w = c.workspace.lock().unwrap();
    w.stamp(&c, 0., &[2.], Equation::Dc(terms));
    STOP.store(false, Ordering::Relaxed);
    assert_eq!(
        c.watchdog(
            0.,
            &[2.],
            &mut [1.],
            terms,
            1.,
            Watchdog::Standard.radius().unwrap(),
            &mut w,
            None,
            &[],
            &STOP
        )
        .unwrap_err(),
        cancelled
    );
    Ok(())
}

#[test]
fn bordered_solve_at_singular_fold_and_continuation_through_two_turns() -> Result<()> {
    let c = one_port(|x| (x.powi(3) - 3. * x - 3., 3. * x * x - 3.))?;
    let stop = AtomicBool::new(false);
    let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
    let (dx, dl) = (0.2, -0.3);
    let v = path.bordered(&Matrix::new(1), &[2.], &[1., 0.], &[2. * dl], dx)?;
    assert_eq!(v, [dx, dl]);
    // The largest old tangent component can be a singular choice of border
    // at the new bias. The augmented system still has a unique solution.
    let mut j = Matrix::new(2);
    j.add(1, 1, 1.);
    path.backend = &Backend::Auto;
    let v = path.bordered(&j, &[1., 0.], &[0.5, 1., 0.], &[3., 2.], 2.5)?;
    assert_eq!(v, [1., 2., 3.]);
    assert_eq!(path.bordered_pivots, 3);
    // F has extrema at -1 and +1. Along the zero curve from -2.5 to the
    // only real root, the homotopy parameter must change direction twice.
    let x = path.arclength(&[-2.5], 0.1, |_| ())?;
    assert!(x[0] > 2. && (x[0].powi(3) - 3. * x[0] - 3.).abs() < 1e-12);
    Ok(())
}

#[test]
fn bordered_tries_every_column_until_superseded() -> Result<()> {
    let c = one_port(|x| (x, 1.))?;
    let stop = AtomicBool::new(false);
    let mut path = search(&c, &stop);
    // Only the last state column can repair this fold's singular tangent.
    let n = 64;
    let mut j = Matrix::new(n);
    for i in 0..n - 1 {
        j.add(i, i, 1.);
    }
    let mut b = vec![0.; n];
    b[n - 1] = 1.;
    let mut tangent = vec![1.; n + 1];
    tangent[n] = 0.;
    let rhs = vec![0.; n];
    let solution = path.bordered(&j, &b, &tangent, &rhs, 1.)?;
    assert_eq!(solution[n - 1], 1.);
    assert_eq!(path.bordered_pivots, n);

    stop.store(true, Ordering::Relaxed);
    assert!(path.bordered(&j, &b, &tangent, &rhs, 1.).is_err());
    assert_eq!(path.bordered_pivots, n);
    Ok(())
}

#[test]
fn superseded_border_skips_the_second_rhs() -> Result<()> {
    let c = one_port(|x| (x, 1.))?;
    let stop = AtomicBool::new(true);
    let mut j = Matrix::new(1);
    j.add(0, 0, 1.);
    // The pivot is already selected. The first RHS is valid, while trying
    // the second RHS would produce a numerical failure instead of cancellation.
    let err = search(&c, &stop)
        .bordered_at(&j, &[f64::NAN], &[0., 1.], &[1.], 0., 1)
        .unwrap_err();
    assert_eq!(err, error("DC candidate superseded"));
    Ok(())
}

#[test]
fn rosenbrock_step_uses_off_diagonal_osdi_charge() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.current(GROUND, p, Source::Dc(1e-3));
    b.resistor(p, GROUND, 1e3);
    b.resistor(n, GROUND, 2e3);
    // The test ABI model stamps 1 mS + model gmin and 2 fF between p and n.
    unsafe {
        b.load_osdi_library(control_probe::library(true))?;
    }
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 1.)],
        &[p, n],
        27.,
    )?;
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let path = search(&c, &stop);
    let (r, _) = path.sample(&[0., 0.])?;
    assert_eq!(c.excursion(&[0.8, -0.8]), 1.6);
    let h = 2e-12;
    // PTA loads a static tangent and then resamples the dynamic charge.
    // Start both runs with the same poisoned transient storage.
    let step = |always_clear| -> Result<_> {
        let x = [0., 0.];
        assert!(c.capacitance(0., &x)?.get(0, 0) > 0.);
        c.workspace
            .lock()
            .unwrap()
            .native
            .as_mut()
            .unwrap()
            .poison_jq();
        path.tangent(&x)?;
        c.workspace
            .lock()
            .unwrap()
            .native
            .as_mut()
            .unwrap()
            .check_static_jq(always_clear);
        let (_, d) = path.rosenbrock_step(&x, &[-r[0], -r[1]], h)?;
        Ok(d)
    };
    let d = step(true)?;
    assert!(step(false)?
        .iter()
        .zip(&d)
        .all(|(a, b)| a.to_bits() == b.to_bits()));
    let coupling = 1e-3 + 1e-12 + 2e-15 / h;
    let det = 1e-3 * 0.5e-3 + 1.5e-3 * coupling;
    let expected = [1e-3 * (0.5e-3 + coupling) / det, 1e-3 * coupling / det];
    assert!(d.iter().zip(expected).all(|(v, w)| (v - w).abs() < 1e-13));
    Ok(())
}

#[test]
fn gear_ignores_unresolved_native_charge_noise_but_rejects_resolved_reversal() -> Result<()> {
    use crate::{Config, Method, Simulator};
    let run = |osdi_workers, initial| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("gate");
        unsafe { b.load_osdi_library(control_probe::library(false))? };
        b.add_osdi_instance(
            "control_probe",
            &[],
            &[],
            &[("size".into(), 1.)],
            &[p, GROUND],
            27.,
        )?;
        // With 2 fF and 10 mS, h = 5 tau. After one Euler step
        // BDF2 overshoots zero while the two half Trap steps do not.
        b.resistor(p, GROUND, 1. / 0.009);
        b.ic(p, initial);
        let config = Config {
            method: Method::Gear2,
            max_step: 1e-12,
            initial_step: 1e-12,
            osdi_workers,
            ..Default::default()
        };
        let mut s = Simulator::new(b.build()?, config, vec![], false)?;
        s.advance(2e-12)?;
        assert_eq!(s.stats.accepted, 2);
        Ok((s.stats.rejection_reasons.ringing, s.trajectory_hash))
    };
    for (bias, expected) in [(1e-13, 0), (1e-8, 1)] {
        let result = run(1, bias)?;
        assert_eq!(result.0, expected, "initial voltage {bias:e}");
        assert_eq!(result, run(20, bias)?);
    }
    Ok(())
}

#[test]
fn native_dc_weak_node_requires_both_voltage_and_current_convergence() -> Result<()> {
    // The limiter saturates on either side of zero. Newton then alternates
    // between +/- 0.2 nV on this high-impedance input, even though the
    // physical current imbalance is only about 4 aA.
    let run = |workers, vntol, abstol, size| -> Result<_> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-6, abstol, vntol)?;
        let p = b.node("sense");
        unsafe { b.load_osdi_library(control_probe::library(false))? };
        b.add_osdi_instance(
            "control_probe",
            &[],
            &[],
            &[("size".into(), size)],
            &[p, GROUND],
            27.,
        )?;
        b.device(Box::new(Polynomial {
            node: [p],
            law: |v| {
                let t = (v / 5e-12).tanh();
                (2e-18 * t, 4e-7 * (1. - t * t))
            },
        }));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        // Isolate the undamped Newton path used during gmin stepping.
        let stop = AtomicBool::new(false);
        let terms = DcTerms {
            watchdog: Watchdog::Disabled,
            ..DcTerms::CLEAN
        };
        let result = search(&c, &stop).newton(&[2e-10], terms);
        match result {
            Ok(x) => {
                let r = c.dc_residual(0., &x)?[p.0];
                assert!(r.abs() <= abstol);
                assert!(x[p.0].abs() <= vntol);
                Ok(Some(x[p.0].to_bits()))
            }
            Err(e) => {
                assert_eq!(e, error("Newton iteration limit"));
                Ok(None)
            }
        }
    };
    let bias = run(1, 1e-9, 1e-14, 0.003)?;
    assert!(bias.is_some());
    assert_eq!(bias, run(20, 1e-9, 1e-14, 0.003)?);
    assert_eq!(run(1, 1e-10, 1e-14, 0.003)?, None);
    assert_eq!(run(1, 1e-9, 1e-19, 0.003)?, None);
    // Even with a loose VNTOL, a weaker shunt gives a multi-nV swing.
    assert_eq!(run(1, 1e-6, 1e-14, 0.001)?, None);
    Ok(())
}

#[test]
fn cold_native_sweep_recovers_in_place_and_removes_the_shunt() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let root = b.node("root");
    // The cold tangent is singular. The swept current gives a clean 1 V
    // root, distinct from both the nominal and the shunted solutions.
    b.device(Box::new(Polynomial {
        node: [root],
        law: |x| (1e-3 * x * x, 2e-3 * x),
    }));
    b.named_current("bias", GROUND, root, Source::Dc(0.), Default::default())?;
    let p = b.node("probe");
    unsafe { b.load_osdi_library(control_probe::library(false))? };
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 1.)],
        &[p, GROUND],
        27.,
    )?;
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let mut worker = c.worker_clone()?;
        worker.set_osdi_workers(workers);
        let x = worker.operating_point(None, Some(("bias", 1e-3)), &Backend::Auto)?;
        let stats = worker.dc_stats();
        assert_eq!(stats.stage, 1);
        assert!(stats.portfolio_index.is_none());
        assert!(stats.candidates.iter().all(|s| s.attempts == 0));
        assert!(
            stats.iterations < 18,
            "cold sweep used {} iterations",
            stats.iterations
        );
        assert!((x[root.0] - 1.).abs() < 1e-12);
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn cold_osdi_cutoff_hands_a_stalled_direct_solve_to_gmin() -> Result<()> {
    cold_osdi_cutoff(false)
}

#[test]
fn cold_osdi_fixed_leakage_hands_a_clamped_crawl_to_gmin() -> Result<()> {
    cold_osdi_cutoff(true)
}

fn offmos_builder() -> Result<CircuitBuilder> {
    let path = std::path::Path::new("offmos");
    let mut cache = DeckModelCache::default();
    cache.register_library(path, &CircuitBuilder::mock_osdi_library("offmos")?);
    let mut b = CircuitBuilder::new();
    cache.attach_registered(&mut b, path)?;
    Ok(b)
}

fn cold_osdi_cutoff_circuit(fixed_leakage: bool, rows: usize, devices: usize) -> Result<Circuit> {
    let mut b = offmos_builder()?;
    b.rshunt = Some(1e12);
    // At cutoff the drain sees only leakage. Its huge voltage correction
    // throttles the whole step, including the gate drive needed for turn-on.
    for i in 0..devices {
        let gate = b.private_node();
        // RSHUNT applies to named nodes only.
        let drain = if fixed_leakage {
            b.node(&format!("drain{i}"))
        } else {
            b.private_node()
        };
        b.current(GROUND, gate, Source::Dc(10e-6));
        b.resistor(gate, GROUND, 10e6);
        b.mos1(Mos1::level1(
            crate::MosType::Nmos,
            [gate, gate, GROUND, GROUND],
        ));
        b.current(GROUND, drain, Source::Dc(110e-6));
        if !fixed_leakage {
            b.vccs(drain, GROUND, gate, GROUND, 1e-6);
        }
        let mut tap = gate;
        let group = rows / devices + usize::from(i < rows % devices);
        for _ in 2..group {
            let next = b.private_node();
            b.resistor(tap, next, 10.);
            tap = next;
        }
        b.add_osdi_instance("offmos", &[], &[], &[], &[drain, tap, GROUND, GROUND], 27.)?;
    }
    b.build()
}

fn cold_osdi_cutoff(fixed_leakage: bool) -> Result<()> {
    let c = cold_osdi_cutoff_circuit(fixed_leakage, 4096, 256)?;
    let seed = c.initial();
    assert_eq!(seed.len(), 4096);
    let stop = AtomicBool::new(false);
    let cold = DcTerms {
        cold_init: true,
        ..DcTerms::CLEAN
    };
    c.set_osdi_workers(1);
    // Standalone Newton has no recovery path. It must keep its full budget.
    let direct = c.dc_newton(0., &seed, &Backend::Sparse, cold, &stop);
    assert_eq!(direct.unwrap_err(), error("Newton iteration limit"));
    assert_eq!(c.dc_stats().iterations, c.core.itl1);
    if fixed_leakage {
        // Off-state conductance plus RSHUNT gives a fixed drain target.
        // The last undamped correction is still S - (ITL1 - 1) volts.
        let target = 110e-6 / (1e-10 + 1e-12);
        let drain = c.node("drain0").unwrap();
        let last = c.workspace.lock().unwrap().rhs[drain.0];
        assert!(
            (last - (target - (c.core.itl1 - 1) as f64)).abs() < 1e-8,
            "{last}"
        );
    }

    let mut reference = c.worker_clone()?;
    reference.sparse_lu_mode = crate::SparseLuMode::FullFactorPerStage;
    reference.set_osdi_workers(1);
    let mut path = DcSearch::new(&reference, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
    let expected = path.gmin(&seed, 1e-3)?;
    assert_eq!(path.steps.gmin, 3);
    assert!(path.steps.cutbacks > 0);
    assert!(reference.sparse_calls().0 > path.steps.gmin as u64);
    assert!(reference.dc_balanced(0., &expected, DcTerms::CLEAN)?);
    let full_iterations = c.dc_stats().iterations + reference.dc_stats().iterations;
    for workers in [1, 4, 8] {
        let worker = c.worker_clone()?;
        worker.set_osdi_workers(workers);
        let x = worker.dc(0., &Backend::Sparse)?;
        let stats = worker.dc_stats();
        assert_eq!(stats.portfolio_index, Some(0));
        assert_eq!(stats.steps, path.steps);
        assert_eq!(stats.iterations, reference.dc_stats().iterations + 16);
        if fixed_leakage {
            assert_eq!((full_iterations, stats.iterations), (139, 55));
        }
        // The cold direct factor survives the handoff, failed probes and cutbacks.
        assert_eq!(worker.sparse_calls(), (1, stats.iterations as u64 - 1));
        assert!(worker.dc_balanced(0., &x, DcTerms::CLEAN)?);
        for (i, (&a, &b)) in x.iter().zip(&expected).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "{workers}T row {i}");
        }
    }
    Ok(())
}

#[test]
fn direct_lu_handoff_depends_on_rows_or_native_devices_at_zero_ulp() -> Result<()> {
    for (rows, devices, factors) in [(4095, 255, 2), (4096, 255, 1), (4095, 256, 1)] {
        let c = cold_osdi_cutoff_circuit(true, rows, devices)?;
        assert_eq!((c.core.init.len(), c.core.recipes.len()), (rows, devices));
        // Force a stall even below the automatic watchdog threshold. At 1T
        // both workspaces have equal budgets on either side of the boundary.
        let terms = DcTerms {
            cold_init: true,
            watchdog: Watchdog::ColdDirect,
            ..DcTerms::CLEAN
        };
        let run = |workers| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let x = c.dc_op_with_terms(0., &c.initial(), &Backend::Sparse, terms)?;
            let stats = c.dc_stats();
            assert_eq!(stats.portfolio_index, Some(0));
            assert_eq!(
                c.sparse_calls().0,
                factors,
                "{rows} rows, {devices} devices, {workers}T"
            );
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            let bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
            Ok((bits, stats.iterations, stats.steps, c.sparse_calls()))
        };
        let expected = run(1)?;
        assert_eq!(run(4)?, expected);
        assert_eq!(run(8)?, expected);
    }
    Ok(())
}

// Enough fill in the resistive grid to exercise parallel sparse LU panels.
fn dc_grid(b: &mut CircuitBuilder, supply: Node, rows: usize) -> Vec<Node> {
    let taps: Vec<_> = (0..rows).map(|_| b.private_node()).collect();
    for (i, &tap) in taps.iter().enumerate() {
        b.resistor(tap, GROUND, 1e6);
        if i < 128 {
            b.resistor(supply, tap, 1e3);
        } else {
            b.resistor(taps[i - 1], tap, 1e3);
            b.resistor(taps[i - 64], tap, 1e3);
        }
    }
    taps
}

#[test]
fn large_osdi_turn_on_gives_gmin_the_full_thread_budget() -> Result<()> {
    let mut b = offmos_builder()?;
    let drain = b.node("drain");
    let gate = b.node("gate");
    // The channel stays off through 28.8 V, beyond the cold stall window.
    // At 32 V the gate reaches 0.5 V and the channel conducts 50 uS.
    b.vcvs(gate, GROUND, drain, GROUND, 1. / 64.);
    b.current(GROUND, drain, Source::Dc(32. * (50e-6 + 1e-10)));
    b.add_osdi_instance("offmos", &[], &[], &[], &[drain, gate, GROUND, GROUND], 27.)?;
    dc_grid(&mut b, gate, 4096 - 3);
    let c = b.build()?;
    assert_eq!(c.core.init.len(), 4096);
    assert_eq!(c.core.recipes.len(), 1);
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        assert_eq!(
            search(&c, &AtomicBool::new(false)).recovery_workers(),
            (1, workers)
        );
        let x = c.dc(0., &Backend::Sparse)?;
        let stats = c.dc_stats();
        assert_eq!(stats.portfolio_index, Some(0));
        assert_eq!(stats.candidates[0].attempts, 1);
        assert!(stats.candidates[1..].iter().all(|s| s.attempts == 0));
        assert!((x[drain.0] - 32.).abs() < 1e-10);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        // Turn-on can change the pivots. The returned factor must still
        // account for every call across both direct Newton and Gmin.
        let mut w = c.workspace.lock().unwrap();
        let cached = w.sparse.sparse[0].as_mut().unwrap();
        let lu = cached.factorization.sparse_numeric().unwrap().stats();
        assert!(lu.nnz_l + lu.nnz_u - x.len() > 65_536);
        assert_eq!(w.lu_calls, (lu.factor_calls, lu.refactor_calls));
        let bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        Ok((bits, stats.iterations, w.lu_calls))
    };
    let expected = run(1)?;
    assert_eq!(run(4)?, expected);
    assert_eq!(run(8)?, expected);
    Ok(())
}

fn cross_coupled_pair(b: &mut CircuitBuilder, dd: Node, q: Node, qb: Node) {
    use crate::MosType::{Nmos, Pmos};
    for (d, g) in [(q, qb), (qb, q)] {
        b.mos1(Mos1::new(Pmos, d, g, dd, dd));
        b.mos1(Mos1::new(Nmos, d, g, GROUND, GROUND));
    }
}

#[test]
fn damped_gmin_splits_independent_unstable_pairs_and_releases_the_seed() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let dd = b.node("rail");
    b.voltage(dd, GROUND, Source::Dc(1.8));
    let mut pairs = Vec::new();
    for _ in 0..3 {
        let q = b.private_node();
        let qb = b.private_node();
        cross_coupled_pair(&mut b, dd, q, qb);
        pairs.push((q, qb));
    }
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
    let mut mid = c.initial();
    mid[dd.0] = 1.8;
    for &(q, qb) in &pairs {
        mid[q.0] = 0.9;
        mid[qb.0] = 0.9;
    }
    let j = path.tangent(&mid)?;
    assert_eq!(path.unstable_pairs(&j).count(), pairs.len());
    let (root, split_pairs) = path.gmin_with_damped_anchor(&c.initial())?;
    assert_eq!(split_pairs, pairs.len());
    for (q, qb) in pairs {
        assert!((root[q.0] - root[qb.0]).abs() > 1.7);
    }
    assert!(path.stable_feedback(&path.tangent(&root)?));
    assert!(c.accept_dc_root(0., &root, DcTerms::CLEAN).is_ok());
    Ok(())
}

#[test]
fn damped_gmin_splits_follow_latch_bias_in_both_row_orders() -> Result<()> {
    for delta in [1e-8_f64, -1e-8] {
        for reversed in [false, true] {
            let mut b = CircuitBuilder::new();
            let dd = b.node("rail");
            b.voltage(dd, GROUND, Source::Dc(1.8));
            let first = b.node(if reversed { "qb" } else { "q" });
            let second = b.node(if reversed { "q" } else { "qb" });
            cross_coupled_pair(&mut b, dd, first, second);
            let (q, qb) = if reversed {
                (second, first)
            } else {
                (first, second)
            };
            b.current(qb, q, Source::Dc(delta));
            let c = b.build()?;
            let stop = AtomicBool::new(false);
            let mut path = search(&c, &stop);
            let (root, split_pairs) = path.gmin_with_damped_anchor(&c.initial())?;
            let diff = root[q.0] - root[qb.0];
            assert_eq!(split_pairs, 1, "delta={delta} reversed={reversed}");
            assert!(
                diff * delta.signum() > 1.7,
                "delta={delta} reversed={reversed} diff={diff}"
            );
            assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
        }
    }
    Ok(())
}

#[test]
fn damped_gmin_split_fully_releases_a_high_impedance_node() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let dd = b.node("rail");
    b.voltage(dd, GROUND, Source::Dc(1.8));
    let q = b.node("q");
    let qb = b.node("qb");
    cross_coupled_pair(&mut b, dd, q, qb);
    let weak = b.node("weak");
    b.resistor(weak, GROUND, 1e12);
    b.current(GROUND, weak, Source::Dc(1e-13));
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let mut path = search(&c, &stop);
    let (root, split_pairs) = path.gmin_with_damped_anchor(&c.initial())?;
    assert_eq!(split_pairs, 1);
    assert!((root[q.0] - root[qb.0]).abs() > 1.7);
    // Even the last 1e-18 S continuation shunt would lose about 1e-7 V.
    assert!((root[weak.0] - 0.1).abs() < 1e-12);
    assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn damped_gmin_anchor_releases_weak_nodes_and_rejects_a_missing_path() -> Result<()> {
    for conductance in [1e-12, 1e-13, 0.] {
        let mut b = CircuitBuilder::new();
        let drain = b.node("drain");
        let mut mos = Mos1::new(crate::MosType::Nmos, drain, GROUND, GROUND, GROUND);
        mos.gmin = conductance;
        mos.isat = 0.;
        b.mos1(mos);
        b.current(GROUND, drain, Source::Dc(1e-13));
        let c = b.build()?;
        let stop = AtomicBool::new(false);
        let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        let trial = path.gmin_with_damped_anchor(&c.initial());
        if conductance == 0. {
            assert!(trial.is_err());
            continue;
        }
        // Leaving even a pS in the equation would change either voltage.
        let (x, split_pairs) = trial?;
        assert_eq!(split_pairs, 0);
        assert!((x[drain.0] - 1e-13 / conductance).abs() < 1e-12);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        assert_eq!(c.accept_dc_root(0., &x, DcTerms::CLEAN).unwrap().open, 0);
    }
    Ok(())
}

#[test]
fn cold_osdi_gmin_returns_the_factor_for_the_next_dc_solve() -> Result<()> {
    let c = cold_osdi_cutoff_circuit(false, 4096, 256)?;
    let fresh = c.worker_clone()?;
    fresh.set_osdi_workers(1);
    let expected = fresh.dc(0., &Backend::Sparse)?;
    for workers in [1, 4, 8] {
        let worker = c.worker_clone()?;
        worker.set_osdi_workers(workers);
        worker.dc(0., &Backend::Sparse)?;
        assert_eq!(worker.dc_stats().portfolio_index, Some(0));
        let (factors, refactors) = worker.sparse_calls();
        assert_eq!(factors, 1);

        // Even the first direct iteration must refactor the LU returned by Gmin.
        let x = worker.dc(0., &Backend::Sparse)?;
        let stats = worker.dc_stats();
        assert_eq!(stats.portfolio_index, Some(0));
        assert_eq!(
            worker.sparse_calls(),
            (factors, refactors + stats.iterations as u64)
        );
        assert_eq!(x.len(), expected.len());
        for (i, (&a, &b)) in x.iter().zip(&expected).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "{workers}T row {i}");
        }
    }
    Ok(())
}

#[test]
fn cold_direct_retries_the_full_budget_after_a_singular_gmin_anchor() -> Result<()> {
    for (rows, extra_load) in [(4095, false), (4096, true), (4096, false)] {
        let mut b = probe_builder()?;
        let p = b.node("p");
        // The current barely changes for twenty radius-limited steps.
        // Past the knee ordinary Newton converges without a shunt.
        b.device(Box::new(Polynomial {
            node: [p],
            law: |v| {
                let u = (v - 20.).max(0.);
                (
                    1e-9 * v - 1e-11 * v * v + 1e-3 * u * u - 1e-4,
                    1e-9 - 2e-11 * v + 2e-3 * u,
                )
            },
        }));
        if extra_load {
            // A steadily contracting correction still takes over 20 steps.
            b.resistor(p, GROUND, 1e7);
        }
        let anchor = b.node("anchor");
        b.vccs(anchor, GROUND, anchor, GROUND, -1e-3);
        let probe = b.private_node();
        b.add_osdi_instance(
            "control_probe",
            &[],
            &[],
            &[("size".into(), 1.)],
            &[probe, GROUND],
            27.,
        )?;
        for _ in 3..rows {
            let tap = b.private_node();
            b.resistor(tap, GROUND, 1e3);
        }
        let mut c = b.build()?;
        c.set_osdi_workers(1);
        let expected = c.dc_op(0., &c.initial(), &Backend::Sparse)?;
        let full = c.dc_stats();
        let factors = c.sparse_calls().0;
        assert!(full.iterations > 20 && full.candidates[0].attempts == 0);
        c.enable_convergence_trace();
        let x = c.dc(0., &Backend::Sparse)?;
        let stats = c.dc_stats();
        assert_eq!(stats.stage, 0);
        let handoff = usize::from(rows == 4096 && !extra_load);
        assert_eq!(stats.candidates[0].attempts, handoff);
        assert_eq!(stats.iterations, full.iterations + 16 * handoff);
        // A singular anchor invalidates the borrowed LU before direct retry.
        assert_eq!(c.sparse_calls().0 - factors, handoff as u64);
        assert!(x
            .iter()
            .zip(&expected)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
    Ok(())
}

#[test]
fn cold_direct_replay_restores_limiter_history_and_reports_the_full_failure() -> Result<()> {
    let path = std::path::Path::new("limiter");
    let mut cache = DeckModelCache::default();
    cache.register_library(path, &CircuitBuilder::mock_osdi_library("limiter")?);
    let mut b = CircuitBuilder::new();
    cache.attach_registered(&mut b, path)?;
    b.itl1 = Some(20);
    let p = b.node("p");
    b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
    let drain = b.node("drain");
    b.device(Box::new(Polynomial {
        node: [drain],
        law: |v| (1e-10 * v - 1e-4, 1e-10),
    }));
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let cold = DcTerms {
        cold_init: true,
        ..DcTerms::CLEAN
    };
    // At this kink the limiter rejects any incoming state except -0.
    // The first limited stamp and the clamped steps advance that state.
    let seed = [-1. / 256., 0.];
    for workers in [1, 4] {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        c.dc_residual(0., &[-0., 0.])?;
        let search = DcSearch::new(&c, 0., &Backend::Sparse, cold, &stop);
        let entry = &search.history.as_ref().unwrap()[0].1;
        assert_eq!(entry.state_values()[0].to_bits(), (-0.0_f64).to_bits());
        let direct = DcTerms {
            watchdog: Watchdog::ColdDirect,
            ..cold
        };
        let mut cause = search.newton(&seed, direct).unwrap_err();
        assert_eq!(cause, error(COLD_STALL));
        assert_ne!(c.native_snapshot().unwrap()[0].1.state_values()[0], 0.);
        assert!(search.replay_direct(&seed, &mut cause, None)?.is_none());
        assert_eq!(cause, error("Newton iteration limit"));
        assert_eq!(c.dc_stats().iterations, 16 + c.core.itl1);
        let after = c.native_snapshot().unwrap();
        assert_eq!(after[0].1.epoch(), entry.epoch());
        let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(after[0].1.state_values()), bits(entry.state_values()));
        assert_eq!(bits(after[0].1.prev_solve()), bits(entry.prev_solve()));
    }
    Ok(())
}

#[test]
fn cold_direct_replay_describes_a_newly_singular_tangent() -> Result<()> {
    // Only the full replay reaches the flat part of the law at 20 V.
    let mut c = one_port(|v| {
        let slope = if v < 19.5 { 1e-14 } else { 0. };
        (1e-14 * v.min(19.5) - 1e-8, slope)
    })?;
    c.enable_convergence_trace();
    let stop = AtomicBool::new(false);
    let path = search(&c, &stop);
    let terms = DcTerms {
        watchdog: Watchdog::ColdDirect,
        ..DcTerms::CLEAN
    };
    let mut failures = DirectFailures::default();
    let mut cause = path.direct_newton(&[0.], terms, &mut failures).unwrap_err();
    assert!(failures.stalled && !failures.fatal);
    assert_eq!(cause, error(COLD_STALL));
    assert!(path.replay_direct(&[0.], &mut cause, None)?.is_none());
    assert!(
        cause
            .to_string()
            .contains("possibly floating or weakly grounded at p"),
        "{cause}"
    );
    let trace = c.convergence_trace();
    assert_eq!(trace.attempts.len(), 2);
    assert!(trace.x[0] > 19.);
    Ok(())
}

#[test]
fn cold_direct_replays_the_first_seed_once_after_both_gmin_anchors() -> Result<()> {
    for dominant in [false, true] {
        let mut b = probe_builder()?;
        b.itl1 = Some(20);
        let p = b.node("p");
        // SCC accepts the sub-pA residual. Full Newton still sees a huge
        // voltage correction, both before and after the probe settles.
        b.device(Box::new(Polynomial {
            node: [p],
            law: |v| (1e-18 * v - 5e-13, 1e-18),
        }));
        let probe = b.node("probe");
        b.add_osdi_instance(
            "control_probe",
            &[],
            &[],
            &[("size".into(), 1.)],
            &[probe, GROUND],
            27.,
        )?;
        b.current(GROUND, probe, Source::Dc(0.25e-3));
        let anchor = b.node("anchor");
        b.vccs(anchor, GROUND, anchor, GROUND, -1e-3);
        // Long runs enable endpoint shunts. A dominant block puts the
        // original guess before the SCC seed in the direct attempt order.
        let mut tail = GROUND;
        for i in 3..4096 {
            if !dominant && i % 1500 == 0 {
                tail = GROUND;
            }
            let next = b.private_node();
            b.resistor(tail, next, 10.);
            tail = next;
        }
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            c.enable_convergence_trace();
            c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
            let x = c.dc(0., &Backend::Sparse)?;
            assert!(c.use_series_gmin());
            let attempts = c.convergence_trace().attempts;
            let stages: Vec<_> = attempts
                .iter()
                .filter(|a| a.stage == "newton" || a.lane == Some(0))
                .map(|a| (a.stage, a.iterations))
                .collect();
            let mut expected = vec![("newton", 16)];
            if dominant {
                expected.push(("newton", 20));
            }
            expected.extend([("gmin", 0), ("gmin", 0), ("newton", 20)]);
            assert_eq!(stages, expected);
            let mut w = c.workspace.lock().unwrap();
            let trace = w.newton_scratch.dc_trace.take().unwrap();
            drop(w);
            let replay = 16 + usize::from(dominant) * 20;
            assert!(trace[0] == trace[replay]);
            assert_eq!(f64::from_bits(trace[0][probe.0]) == 0., dominant);
            if dominant {
                assert_ne!(trace[16][probe.0], trace[0][probe.0]);
            }
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn cold_direct_regaining_a_builtin_radius_does_not_restart_the_window() -> Result<()> {
    let c = one_port(|v| (v - 1e9, 1.))?;
    let terms = DcTerms {
        watchdog: Watchdog::ColdDirect,
        ..DcTerms::CLEAN
    };
    let mut w = c.workspace.lock().unwrap();
    let mut region = terms.watchdog.radius().unwrap();
    let mut x = [0.];
    for i in 1..=COLD_WINDOW {
        // Simulate a shrink before each well-predicted, radius-limited step.
        region.radius = 0.5;
        let mut trial = [1e9];
        let step = c.watchdog(
            0.,
            &x,
            &mut trial,
            terms,
            1.,
            region,
            &mut w,
            None,
            &[],
            &AtomicBool::new(false),
        );
        if i == COLD_WINDOW {
            assert_eq!(step.unwrap_err(), error(COLD_STALL));
            break;
        }
        region = step?;
        assert_eq!(region.radius, 1.);
        x = trial;
    }
    Ok(())
}

#[test]
fn cold_direct_keeps_contracting_steps_and_cumulative_residual_progress() {
    let mut correction = Watchdog::ColdDirect.radius().unwrap();
    let mut residual = correction;
    let mut large = correction;
    let mut steady = correction;
    for i in 0..100 {
        let v = 1. - i as f64 * 1e-4;
        assert!(!correction.stalled(1., v));
        assert!(!residual.stalled(v, 1.));
        // Even while far outside the radius, either cumulative drop
        // suffices. Neither step alone reaches the window threshold.
        assert!(!large.stalled(1., 1e6 * 0.996_f64.powi(i)));
        assert!(!steady.stalled(0.999_f64.powi(i), 1e6 - i as f64));
    }
}

#[test]
fn fragmented_osdi_dc_bounds_global_evaluations_after_singular_newton() -> Result<()> {
    for blocks in [65, 258] {
        let passes = probe_bank_dc(2048, blocks)?;
        assert!(passes < 32, "{blocks} blocks took {passes} global passes");
    }
    Ok(())
}

#[test]
fn fragmented_osdi_deferred_scc_limits_cold_diode_trials() -> Result<()> {
    // The auxiliary equation out * state = 1 has a zero tangent at the
    // origin. Neither Gmin nor pseudo-time shunts this row, so only a
    // block solve can settle the diode before solving for state.
    struct Load([Node; 2]);
    impl DeviceEval for Load {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn resist_entry(&self, row: usize, _col: usize) -> bool {
            row == 1
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            let (out, state) = (p.x[0], p.x[1]);
            // Even a rejected 1 V trial would bypass the junction limiter.
            assert!(out < 0.8, "sampled {out} V across a 5 mA clamp");
            s.f[1] = out * state - 1.;
            s.jf[2] = state;
            s.jf[3] = out;
            Default::default()
        }
    }

    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let state = b.aux_unknown();
    b.device(Box::new(Load([out, state])));
    b.current(GROUND, out, Source::Dc(5e-3));
    b.diode(out, GROUND, 1e-14, 0.026);
    unsafe { b.load_osdi_library(control_probe::library(false))? };
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 1.)],
        &[out, GROUND],
        27.,
    )?;
    for _ in 2..2048 {
        let p = b.private_node();
        b.resistor(p, GROUND, 1e3);
    }
    let c = b.build()?;
    assert_eq!(c.initial().len(), 2048);
    assert!(c.dc_blocks()?.len() > 64);
    c.set_osdi_workers(1);
    let x = c.dc(0., &Backend::Sparse)?;
    assert_eq!(c.dc_stats().portfolio_index, Some(4));
    assert!((0.65..0.73).contains(&x[out.0]));
    assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn osdi_dc_keeps_block_retry_below_either_fragmentation_threshold() -> Result<()> {
    for (rows, blocks) in [(2047, 65), (2048, 64)] {
        // The dominant ladder triggers direct Newton first. The SCC retry
        // must still visit every probe before reaching the singular row.
        assert!(probe_bank_dc(rows, blocks)? >= (blocks - 2) as u64);
    }
    Ok(())
}

fn probe_builder() -> Result<CircuitBuilder> {
    let mut b = CircuitBuilder::new();
    unsafe { b.load_osdi_library(control_probe::library(false))? };
    Ok(b)
}

#[test]
fn simultaneous_osdi_failures_select_the_lowest_device_index() -> Result<()> {
    for fatal_first in [true, false] {
        let mut b = probe_builder()?;
        let first = b.private_node();
        let second = b.private_node();
        let other = b.private_node();
        // Devices 0 and 16 start separate evaluation jobs in the same scatter batch.
        for i in 0..320 {
            let (pin, size) = match i {
                0 => (first, if fatal_first { -2. } else { -4. }),
                16 => (second, if fatal_first { -4. } else { -2. }),
                _ => (other, 1.),
            };
            b.add_osdi_instance(
                "control_probe",
                &[],
                &[],
                &[("size".into(), size)],
                &[pin, GROUND],
                27.,
            )?;
        }
        let c = b.build()?;
        let mut x = c.initial();
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        let mut run = |workers, a, b| {
            n.set_workers(workers);
            x[first.0] = a;
            x[second.0] = b;
            n.eval(0., &x, DC_MODE, c.core.gmin, true)
        };
        let early = run(1, -1., 0.).unwrap_err();
        let late = run(1, 0., -1.).unwrap_err();
        assert_eq!(is_fatal_osdi_error(&early), fatal_first);
        assert_eq!(is_fatal_osdi_error(&late), !fatal_first);
        assert!(if fatal_first { &late } else { &early }
            .to_string()
            .contains("bound_step"));
        assert_eq!(run(1, -1., -1.).unwrap_err(), early);
        for _ in 0..32 {
            assert_eq!(run(20, -1., -1.).unwrap_err(), early);
        }
        run(20, 0., 0.)?;
    }
    Ok(())
}

fn probe_bank_dc(rows: usize, blocks: usize) -> Result<u64> {
    let mut b = probe_builder()?;
    // Place the singular cold tangent last in the block solve, so the SCC
    // retry must settle all the independent probes before it fails.
    let load = b.private_node();
    b.device(Box::new(Polynomial {
        node: [load],
        law: |v| (1e-3 * v * v, 2e-3 * v),
    }));
    b.current(GROUND, load, Source::Dc(1e-3));
    let probes = blocks - 2; // One block each for the load and the ladder.
    for _ in 0..probes {
        let p = b.private_node();
        b.add_osdi_instance(
            "control_probe",
            &[],
            &[],
            &[("size".into(), 1.)],
            &[p, GROUND],
            27.,
        )?;
        // The probe includes the model's default Gmin in its conductance.
        b.current(GROUND, p, Source::Dc(1e-3 + 1e-12));
    }
    // A single grounded ladder sets the dimension independently of the
    // number of driven blocks. Its clean solution is zero on every row.
    let mut tail = GROUND;
    for _ in probes + 1..rows {
        let p = b.private_node();
        b.resistor(tail, p, 1e3);
        tail = p;
    }
    let c = b.build()?;
    assert_eq!(c.initial().len(), rows);
    assert_eq!(c.dc_blocks()?.len(), blocks);
    assert_eq!(c.dc_blocks()?.last().unwrap(), &[(load.0, load.0)]);

    // The portfolio runs Gmin in a private workspace. Solve it separately
    // to check its work and compare both worker budgets to the same root.
    let stop = AtomicBool::new(false);
    let reference = search(&c, &stop).gmin(&c.initial(), 1e-3)?;
    let timing = c.newton_timing();
    assert!(timing.osdi_newton_evals + timing.osdi_residual_evals < 32);
    assert!(reference[..=probes].iter().all(|v| (v - 1.).abs() < 1e-10));
    assert!(reference[probes + 1..].iter().all(|&v| v == 0.));
    let run = |workers| -> Result<_> {
        let worker = c.worker_clone()?;
        worker.set_osdi_workers(workers);
        let x = worker.dc(0., &Backend::Sparse)?;
        assert_eq!(worker.dc_stats().portfolio_index, Some(0));
        let timing = worker.newton_timing();
        assert!(worker.dc_balanced(0., &x, DcTerms::CLEAN)?);
        for (i, (actual, expected)) in x.iter().zip(&reference).enumerate() {
            assert_eq!(actual.to_bits(), expected.to_bits(), "row {i}");
        }
        Ok(timing.osdi_newton_evals + timing.osdi_residual_evals)
    };
    let serial = run(1)?;
    assert_eq!(serial, run(20)?);
    Ok(serial)
}

#[test]
fn portfolio_commits_lowest_passing_lane_and_rejects_shunt_only_balance() -> Result<()> {
    let c = one_port(|x| (x * x - 1., 2. * x))?;
    for _ in 0..4 {
        assert_eq!(c.dc(0., &Backend::Auto)?, [1.]);
        assert_eq!(c.dc_stats().portfolio_index, Some(0));
    }
    let impossible = one_port(|_| (1e-6, 0.))?;
    assert!(impossible.dc(0., &Backend::Auto).is_err());
    assert!(impossible.dc_stats().portfolio_index.is_none());
    Ok(())
}

#[test]
fn scc_solves_in_dependency_order_despite_reverse_node_order() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let downstream = b.node("downstream");
    let upstream = b.node("upstream");
    b.device(Box::new(Polynomial {
        node: [downstream],
        law: |x| (x + x.powi(3), 1. + 3. * x * x),
    }));
    b.vccs(downstream, GROUND, upstream, GROUND, -1.);
    b.resistor(upstream, GROUND, 1.);
    b.current(GROUND, upstream, Source::Dc(2.));
    let c = b.build()?;
    assert_eq!(c.dc_blocks()?, &[vec![(1, 1)], vec![(0, 0)]]);
    let stop = AtomicBool::new(false);
    let x = search(&c, &stop).scc(&c.initial(), false)?;
    assert!((x[0] - 1.).abs() < 1e-10 && x[1] == 2.);
    Ok(())
}

#[test]
fn mixed_scc_refreshes_a_full_first_block_before_local_loads() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let drive = b.node("drive");
    let load = b.node("load");
    // The unrecognized terminal law requires a full stamp. Its output
    // controls the downstream KCL without reading the load voltage.
    b.device(Box::new(Polynomial {
        node: [drive],
        law: |v| (v - 0.5, 1.),
    }));
    b.vccs(load, GROUND, drive, GROUND, -2.);
    b.resistor(load, GROUND, 1.);
    let c = b.build()?;
    let blocks = c.dc_blocks()?;
    assert_eq!(blocks, &[vec![(drive.0, drive.0)], vec![(load.0, load.0)]]);
    let plan = dc_local::Plan::new(&c, DcTerms::CLEAN, blocks).unwrap();
    assert!(!plan.local(0) && plan.local(1));

    let run = |local, workers| -> Result<_> {
        let mut c = c.worker_clone()?;
        c.set_dc_block_local(local);
        c.set_osdi_workers(workers);
        let x = search(&c, &AtomicBool::new(false)).scc(&c.initial(), true)?;
        assert_eq!((x[drive.0], x[load.0]), (0.5, 1.));
        let stats = c.dc_stats();
        assert_eq!(stats.scc_local_blocks, usize::from(local));
        // The seed sample already has the right bits for this law. Count
        // the refresh too, so skipping it cannot pass on those bits alone.
        // Seed, first-block refresh, tangent, trial, final verification.
        if local {
            assert_eq!(stats.scc_device_evals, 5);
        }
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let full = run(false, 1)?;
    assert_eq!(full, run(false, 4)?);
    assert_eq!(full, run(true, 1)?);
    assert_eq!(full, run(true, 4)?);
    Ok(())
}

#[test]
fn mixed_scc_keeps_inverter_work_linear_across_a_full_stamp() -> Result<()> {
    let mut previous = None;
    for stages in [63, 127] {
        let mut b = CircuitBuilder::new();
        let vdd = b.node("vdd");
        b.voltage(vdd, GROUND, Source::Dc(1.2));
        let gate = inverter_chain(&mut b, vdd, stages);
        let (z, branch) = square_source(&mut b, gate)?;
        // A full block must see the newly accepted upstream voltage.
        let load = b.node("load");
        b.tline(Tline {
            p1: z,
            n1: GROUND,
            p2: load,
            n2: GROUND,
            z0: 50.,
            td: 1e-9,
        })?;
        b.branch_switch(Switch {
            p: load,
            n: GROUND,
            control: None,
            ron: 100.,
            roff: 1e9,
            threshold: 0.,
            hysteresis: 0.,
            on: true,
        });
        let c = b.build()?;
        let run = |local, workers| -> Result<_> {
            let mut c = c.worker_clone()?;
            c.set_dc_block_local(local);
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            assert!((x[load.0] - 1.44).abs() < 1e-7);
            assert!((x[branch.0] + x[gate.0].powi(2) / 100.).abs() < 1e-12);
            let stats = c.dc_stats();
            if local {
                assert!(stats.scc_local_blocks >= stages);
                assert!(stats.scc_local_blocks < c.dc_blocks()?.len());
            }
            Ok((
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
                stats.scc_device_evals,
            ))
        };
        let serial = run(true, 1)?;
        assert_eq!(serial, run(true, 4)?);
        let full = run(false, 1)?;
        assert_eq!(serial.0, full.0);
        assert!(serial.1 * 4 < full.1);
        if let Some(small) = previous {
            assert!(serial.1 <= 3 * small);
        }
        previous = Some(serial.1);
    }
    Ok(())
}

fn square_source(b: &mut CircuitBuilder, gate: Node) -> Result<(Node, Node)> {
    // The CLI's behavioral voltage source is a terminal law on the KVL row.
    struct Square([Node; 3]);
    impl DeviceEval for Square {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn behavioral_source(&self) -> Option<&str> {
            Some("Bz z 0 V=v(gate)^2")
        }
        fn checkpoint_fingerprint(&self) -> Option<u64> {
            Some(1)
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn resist_entry(&self, row: usize, col: usize) -> bool {
            row < 2 && col == 2
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            s.f[0] = p.x[2] * p.x[2];
            s.f[1] = -s.f[0];
            s.jf[2] = 2. * p.x[2];
            s.jf[5] = -s.jf[2];
            Default::default()
        }
    }

    let z = b.node("z");
    let branch = b.dependent_voltage("bz", z, GROUND)?;
    b.device(Box::new(Square([GROUND, branch, gate])));
    Ok((z, branch))
}

fn inverter_chain(b: &mut CircuitBuilder, vdd: Node, stages: usize) -> Node {
    let mut gate = GROUND;
    for _ in 0..stages {
        let out = b.private_node();
        b.mos1(Mos1::new(crate::MosType::Nmos, out, gate, GROUND, GROUND));
        b.mos1(Mos1::new(crate::MosType::Pmos, out, gate, vdd, vdd));
        gate = out;
    }
    gate
}

#[test]
fn local_scc_behavioral_source_with_resistor_matches_full_stamp_bits() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    b.voltage(gate, GROUND, Source::Dc(0.7));
    let (z, branch) = square_source(&mut b, gate)?;
    b.resistor(z, GROUND, 100.);
    for supply in [1.1, 1.2] {
        let vdd = b.private_node();
        b.voltage(vdd, GROUND, Source::Dc(supply));
        inverter_chain(&mut b, vdd, 31);
    }
    let c = b.build()?;
    let run = |local, workers| -> Result<_> {
        let mut c = c.worker_clone()?;
        c.set_dc_block_local(local);
        c.set_osdi_workers(workers);
        // Check the block solution before full Newton can polish or replace it.
        let x = search(&c, &AtomicBool::new(false)).scc(&c.initial(), true)?;
        assert!((x[z.0] - 0.49).abs() < 1e-12);
        assert!((x[branch.0] + 0.0049).abs() < 1e-12);
        let expected = if local { c.dc_blocks()?.len() } else { 0 };
        assert_eq!(c.dc_stats().scc_local_blocks, expected);
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let full = run(false, 1)?;
    assert_eq!(full, run(false, 4)?);
    assert_eq!(full, run(true, 1)?);
    assert_eq!(full, run(true, 4)?);
    Ok(())
}

fn matched_inverter_deck(count: usize, supply: f64, lambda: f64) -> String {
    let mut deck = format!(
        ".model n nmos(level=1 vto=0.5 kp=100u lambda={lambda})\n\
         .model p pmos(level=1 vto=-0.5 kp=40u lambda={lambda})\n\
         Vd d 0 {supply}\nVi n0 0 {}\n",
        supply / 2.
    );
    for i in 0..count {
        let j = i + 1;
        deck.push_str(&format!(
            "M{i}n n{j} n{i} 0 0 n w=2u l=1u\nM{i}p n{j} n{i} d d p w=5u l=1u\n"
        ));
    }
    deck
}

fn matched_inverters(count: usize, supply: f64, lambda: f64) -> Result<Circuit> {
    crate::parse_netlist(&matched_inverter_deck(count, supply, lambda))
}

#[test]
fn midrail_cascade_keeps_warm_negative_resistance_branch() -> Result<()> {
    let mut deck = matched_inverter_deck(6, 2., 0.02);
    deck.push_str(
        ".model qn nmos(level=1 vto=0.5 kp=800u lambda=0 is=0 gmin=0)
.model qp pmos(level=1 vto=-0.5 kp=800u lambda=0 is=0 gmin=0)
Mqn q q 0 0 qn w=1u l=1u
Mqp q q 0 0 qp w=1u l=1u
Rneg q 0 -5k
Rin q n0 10k
Ib q 0 100u
",
    );
    // At Vi = 1 V, Rin and Ib cancel the input offset and leave -100 uS
    // in parallel with the diode-connected pair. Its stable roots are
    // +/-1 V, while a cold seed at 0 V satisfies the unstable root.
    let run = |workers| -> Result<_> {
        let c = crate::parse_netlist(&deck)?;
        c.set_osdi_workers(workers);
        let q = c.node("q").unwrap().0;
        assert_eq!(c.dc_blocks()?.len(), c.initial().len());
        let values = [0., 0.95, 1., 2., 1.05, 1.];
        let points = c.dc_sweep_values("vi", &values, &Backend::Auto)?;
        assert_eq!(points.len(), values.len());
        let source = c.sweep_source("vi")?;
        let mut bits = Vec::new();
        for (point, bias) in points.iter().zip(values) {
            let terms = DcTerms {
                swept: Some(source.swept(bias)?),
                ..DcTerms::CLEAN
            };
            assert!(c.dc_balanced(0., &point.x, terms)?);
            bits.extend(point.x.iter().map(|v| v.to_bits()));
        }
        let (branches, _) = points.as_chunks::<3>();
        for ([rail, near, midrail], sign) in branches.iter().zip([-1., 1.]) {
            assert!(sign * rail.x[q] > 1.);
            assert!(sign * near.x[q] > 1.);
            assert!((midrail.x[q] - sign).abs() < 1e-9);
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn midrail_cascade_polishes_before_homotopy() -> Result<()> {
    // The original final SCC recovery rounds each stage before driving
    // the next. Freeze those voltages and supply currents at full precision.
    let nodes: [f64; 11] = [
        1.,
        1.0000000000000044,
        0.9999999999990961,
        1.0000000001844134,
        0.999999962379754,
        1.0000076745148472,
        0.9984344021027407,
        1.3193782009769817,
        0.020955196493883103,
        1.999999993205074,
        6.699999977049398e-9,
    ];
    for (count, current) in [
        (6, -0.00015300000604197677_f64),
        (8, -0.00018189081208809367),
        (10, -0.00018189081610809363),
    ] {
        let run = |workers| -> Result<_> {
            let c = matched_inverters(count, 2., 0.02)?;
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            let stats = c.dc_stats();
            // Failed speculative workers aren't included in iterations.
            assert_eq!(stats.stage, 5);
            assert!(stats.candidates.iter().all(|lane| lane.attempts == 0));
            assert!(stats.iterations <= 10 * count);
            assert_eq!(x[c.node("d").unwrap().0].to_bits(), 2_f64.to_bits());
            for (i, v) in nodes[..=count].iter().enumerate() {
                let row = c.node(&format!("n{i}")).unwrap().0;
                assert_eq!(x[row].to_bits(), v.to_bits(), "n{i}");
            }
            assert_eq!(x[c.branch("vd").unwrap().0].to_bits(), current.to_bits());
            assert_eq!(x[c.branch("vi").unwrap().0].to_bits(), 0_f64.to_bits());
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn matched_inverter_chain_at_midrail() -> Result<()> {
    for (count, supply, lambda) in [(6, 2., 0.02), (8, 1.5, 0.01), (10, 2., 0.02)] {
        let c = matched_inverters(count, supply, lambda)?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            // Each gain also amplifies the previous stage's rounding error.
            // Check the first stage against symmetry and every row against KCL.
            assert!((x[c.node("n1").unwrap().0] - supply / 2.).abs() < 1e-9);
            assert!(c.dc_residual(0., &x)?.iter().all(|r| r.abs() < 1e-12));
            let mut bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
            if count == 6 {
                let values = (0..=40).map(|i| i as f64 * 0.05).collect::<Vec<_>>();
                let points = c.dc_sweep_values("vi", &values, &Backend::Auto)?;
                assert_eq!(points.len(), values.len());
                let midrail: Vec<_> = points[20].x.iter().map(|v| v.to_bits()).collect();
                assert_eq!(midrail, bits);
                let source = c.sweep_source("vi")?;
                for (point, v) in points.iter().zip(values) {
                    let terms = DcTerms {
                        swept: Some(source.swept(v)?),
                        ..DcTerms::CLEAN
                    };
                    assert!(c.dc_balanced(0., &point.x, terms)?);
                    bits.extend(point.x.iter().map(|v| v.to_bits()));
                }
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn block_polish_checks_weak_and_singular_rows_even_below_abstol() -> Result<()> {
    for singular in [true, false] {
        let c = one_port(if singular {
            |_| (0., 0.)
        } else {
            |v| (1e-14 * (v - 1.), 1e-14)
        })?;
        let stop = AtomicBool::new(false);
        let path = search(&c, &stop);
        let mut block = BlockScratch::new();
        path.scc_into(BlockPass::Seed(&c.initial()), &mut block, true)?;
        assert_eq!(block.x, [0.]);
        assert!(path.scc_into(BlockPass::Verify, &mut block, false).is_err());
        assert_eq!(block.x, [0.]);
        let result = path.scc_into(BlockPass::Polish, &mut block, true);
        if singular {
            assert!(result.is_err());
        } else {
            result?;
            assert_eq!(block.x, [1.]);
        }
    }
    Ok(())
}

/// Track the orientation of accepted points, so a direct polish at a remote
/// root cannot masquerade as following the unstable branch between the folds.
fn through_folds(c: &Circuit, seed: &[f64]) -> Result<Vec<f64>> {
    let stop = AtomicBool::new(false);
    let mut previous = 0.;
    let mut increasing = true;
    let mut turns = 0;
    let x = search(c, &stop).arclength(seed, 0.025, |lambda| {
        let forward = lambda > previous;
        if forward != increasing {
            turns += 1;
        }
        previous = lambda;
        increasing = forward;
    })?;
    assert!(turns >= 2, "only observed {turns} folds");
    assert!(c.dc_residual(0., &x)?.iter().all(|v| v.abs() < 1e-10));
    Ok(x)
}

#[test]
fn arclength_follows_bandgap_startup_branch() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let unit = b.node("unit");
    let ptat = b.node("ptat");
    let area8 = b.node("area8");
    let out = b.node("ref");
    b.diode(unit, GROUND, 1e-15, 0.026);
    b.diode(area8, GROUND, 8e-15, 0.026);
    b.resistor(out, unit, 1e4);
    b.resistor(out, ptat, 1e4);
    b.resistor(ptat, area8, 1e3);
    b.vcvs(out, GROUND, unit, ptat, 1e4);
    b.current(GROUND, unit, Source::Dc(1e-6));
    let c = b.build()?;
    let x = through_folds(&c, &c.initial())?;
    assert!((1.1..1.3).contains(&x[out.0]));
    Ok(())
}

#[test]
fn arclength_follows_sram_write_branch() -> Result<()> {
    let cell = |write| -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let dd = b.node("dd");
        let q = b.node("q");
        let qb = b.node("qb");
        b.voltage(dd, GROUND, Source::Dc(1.2));
        for (out, input) in [(q, qb), (qb, q)] {
            b.mos1(Mos1::new(crate::MosType::Pmos, out, input, dd, dd));
            b.mos1(Mos1::new(crate::MosType::Nmos, out, input, GROUND, GROUND));
        }
        b.mos1(Mos1::new(crate::MosType::Nmos, q, GROUND, dd, GROUND));
        b.mos1(Mos1::new(crate::MosType::Nmos, qb, GROUND, GROUND, GROUND));
        b.current(GROUND, q, Source::Dc(write));
        b.build()
    };
    let before = cell(4e-4)?;
    let seed = before.dc(0., &Backend::Auto)?;
    let after = cell(-4e-4)?;
    let x = through_folds(&after, &seed)?;
    let q = after.node("q").unwrap().0;
    assert!(seed[q] > 1. && x[q] < 0.);
    Ok(())
}

#[test]
fn speculative_recovery_requires_memoryless_external_devices() -> Result<()> {
    let budget = |c: &Circuit| {
        c.set_osdi_workers(4);
        search(c, &AtomicBool::new(false)).recovery_workers()
    };
    let opaque = one_port(|x| (x * x - 1., 2. * x))?;
    assert_eq!(budget(&opaque), (1, 4));

    let mut b = CircuitBuilder::new();
    let gate = b.node("gate");
    b.voltage(gate, GROUND, Source::Dc(0.7));
    square_source(&mut b, gate)?;
    assert_eq!(budget(&b.build()?), (4, 1));
    Ok(())
}

#[test]
fn recovery_lanes_share_the_sweep_thread_budget() -> Result<()> {
    use std::{collections::HashSet, sync::Mutex, thread};

    struct TrackedRoot {
        node: [Node; 1],
        threads: Arc<Mutex<HashSet<thread::ThreadId>>>,
    }
    impl DeviceEval for TrackedRoot {
        fn nodes(&self) -> &[Node] {
            &self.node
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            self.threads.lock().unwrap().insert(thread::current().id());
            let x = p.x[0];
            // Singular initial tangent forces DC recovery on every cold start.
            (s.f[0], s.jf[0]) = (x * x - 1., 2. * x);
            Default::default()
        }
    }

    let mut b = CircuitBuilder::new();
    let root = b.node("root");
    let threads = Arc::new(Mutex::new(HashSet::new()));
    b.device(Box::new(TrackedRoot {
        node: [root],
        threads: threads.clone(),
    }));
    let p = b.node("p");
    unsafe {
        b.load_osdi_library(control_probe::library(false))?;
    }
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 1.)],
        &[p, GROUND],
        27.,
    )?;
    let c = b.build()?;
    let mut reference = None;
    for (workers, max_lanes) in [(1, 1), (20, 4), (3, 3)] {
        c.set_osdi_workers(workers);
        let worker = c.worker_clone()?;
        threads.lock().unwrap().clear();
        let x = worker.dc(0., &Backend::Sparse)?;
        assert_eq!(worker.dc_stats().portfolio_index, Some(0));
        assert_eq!(worker.workspace.lock().unwrap().workers, workers);
        assert!(threads.lock().unwrap().len() <= max_lanes);
        let bits: Vec<_> = x.into_iter().map(f64::to_bits).collect();
        assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
    }

    let plan = PelgromMismatch::new(&c, &[])?;
    for (trials, budget) in [(4, 1), (4, 2), (2, 4)] {
        threads.lock().unwrap().clear();
        let result = plan.run_dc(17, trials, budget, &Backend::Sparse)?;
        assert!(result.iter().all(|x| x[root.0] == 1.));
        assert!((trials.min(budget)..=budget).contains(&threads.lock().unwrap().len()));
    }
    Ok(())
}

#[test]
fn large_native_recovery_is_ordered_through_a_fallback() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let root = b.node("root");
    b.device(Box::new(Polynomial {
        node: [root],
        law: |x| (1e-3 * x.powi(3), 3e-3 * x * x),
    }));
    b.current(GROUND, root, Source::Dc(1e-3));
    // The cubic's zero initial derivative defeats direct and zero-source Newton.
    // Cancel the first Gmin shunt on another row so that PTA must win.
    let shunt = b.node("shunt");
    b.vccs(shunt, GROUND, shunt, GROUND, -1e-3);
    let probe = b.node("probe");
    b.current(GROUND, probe, Source::Pwl(vec![(0., 1e-3), (1e-12, 2e-3)]));
    unsafe {
        b.load_osdi_library(control_probe::library(false))?;
    }
    for _ in 0..256 {
        b.add_osdi_instance(
            "control_probe",
            &[],
            &[],
            &[("size".into(), 1.)],
            &[probe, GROUND],
            27.,
        )?;
    }
    let circuit = b.build()?;
    let mut reference = None;
    for workers in [1, 4, 20] {
        let mut sim = crate::Simulator::new(
            circuit.worker_clone()?,
            crate::Config {
                osdi_workers: workers,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let dc = sim.circuit.dc_stats();
        assert_eq!(dc.portfolio_index, Some(2));
        for (index, stats) in dc.candidates.iter().enumerate() {
            assert_eq!(stats.attempts, usize::from(index <= 2));
        }
        let (step, _) = sim.step(1e-12)?;
        assert!(step.last[probe.0] > step.first[probe.0]);
        let state: Vec<_> = [step.start, step.middle, step.end]
            .iter()
            .chain(step.first.iter())
            .chain(&step.stage)
            .chain(step.last.iter())
            .map(|v| v.to_bits())
            .collect();
        assert_eq!(reference.get_or_insert_with(|| state.clone()), &state);
    }
    Ok(())
}

#[test]
fn large_stateful_recovery_replays_the_callers_history() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let root = b.node("root");
    b.device(Box::new(Polynomial {
        node: [root],
        law: |x| (x * x - 1., 2. * x),
    }));
    let p = b.node("p");
    unsafe { b.load_osdi_library(control_probe::library(false))? };
    for i in 0..256 {
        b.add_osdi_instance(
            "control_probe",
            &[],
            &[],
            &[("size".into(), if i == 0 { -3. } else { 1. })],
            &[p, GROUND],
            27.,
        )?;
    }
    let c = b.build()?;
    assert!(c.stateful());
    let seed = c.initial();
    c.terminal_balance(1e-12, &seed, DcTerms::CLEAN, true)?;
    let cold = c.worker_clone()?.dc(0., &Backend::Sparse)?;
    assert!(c.dc_residual(0., &cold)?[p.0].abs() >= 1e-5);

    let x = c.dc(0., &Backend::Sparse)?;
    assert_eq!(c.dc_stats().portfolio_index, Some(0));
    assert_eq!(c.dc_stats().candidates[0].attempts, 2);
    assert!((x[root.0] - 1.).abs() < 1e-10);
    assert!(c.dc_residual(0., &x)?[p.0].abs() < 1e-12);
    Ok(())
}

#[test]
fn closed_loop_integrator_auxiliary_row_has_no_continuation_shunt() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("input");
    let u = b.node("error");
    let state = b.aux_unknown();
    b.named_voltage(
        "stim",
        input,
        GROUND,
        Source::Dc(0.5),
        crate::Complex64::new(1., 0.),
    )?;
    b.vcvs(u, GROUND, input, state, 1.);
    b.diode(u, GROUND, 1e-15, 0.026);
    // d(state)/dt = u = input - state.
    b.vccs(state, GROUND, u, GROUND, -1.);
    b.capacitor(state, GROUND, 1.);
    let c = b.build()?;
    let x = c.dc(0., &Backend::Auto)?;
    assert!((x[state.0] - 0.5).abs() < 1e-12);
    {
        let mut w = c.workspace.lock().unwrap();
        w.stamp(
            &c,
            0.,
            &x,
            Equation::Dc(DcTerms {
                g: 1.,
                ..DcTerms::CLEAN
            }),
        );
        assert_eq!(w.matrix.get(input.0, input.0), 1.);
        assert_eq!(w.matrix.get(state.0, state.0), 0.);
    }
    let response = c.map_ac_frequencies(
        &[std::f64::consts::TAU.recip()],
        None,
        1,
        &Backend::Auto,
        |pt| pt.x[state.0],
    )?;
    assert!((response[0] - crate::Complex64::new(0.5, -0.5)).abs() < 1e-14);
    Ok(())
}

#[test]
fn pta_crosses_a_regenerative_region_and_checks_the_clean_root() -> Result<()> {
    // No decreasing-residual step exists in the forward direction near zero.
    let c = one_port(|x| {
        (
            1e-3 * (x.powi(3) - 0.5 * x - 0.1),
            1e-3 * (3. * x * x - 0.5),
        )
    })?;
    let mut reference = None;
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let path = search(&c, &stop);
        let x = path.pta(&[0.], 1e-10)?;
        assert!(x[0] > 0.7 && c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        let state = (x[0].to_bits(), c.dc_stats().iterations);
        assert_eq!(*reference.get_or_insert(state), state);
        c.workspace.lock().unwrap().dc_stats = Default::default();
    }
    Ok(())
}

#[test]
fn continuation_skips_easy_steps_and_resumes_after_a_bounded_miss() -> Result<()> {
    let stop = AtomicBool::new(false);
    for target in [0.5, 24.] {
        let mut b = CircuitBuilder::new();
        let p = b.node("bias");
        b.device(Box::new(Polynomial {
            node: [p],
            law: |v| (1e-3 * v, 1e-3),
        }));
        b.current(GROUND, p, Source::Dc(target * 1e-3));
        let c = b.build()?;
        let mut path = search(&c, &stop);
        if target == 24. {
            // A one-volt trust radius makes the full step too long for
            // the probe, but leaves ample room for the ordinary ladder.
            assert!(path.try_endpoint(&[0.], DcTerms::CLEAN)?.is_none());
            assert_eq!(c.dc_stats().iterations, DcPass::ENDPOINT_BUDGET);
        }
        let start = c.dc_stats().iterations;
        let x = path.gmin(&[0.], 1e-3)?;
        let after_gmin = c.dc_stats().iterations;
        let y = path.sources(&[0.], 0.125, 0.)?;
        for root in [x, y] {
            assert!((root[0] - target).abs() < 1e-12);
            assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
        }
        if target == 0.5 {
            // Two Newton iterations per solve. Gmin needs one anchor,
            // while the source path also solves at zero bias.
            assert!(after_gmin - start <= 4);
            assert!(c.dc_stats().iterations - after_gmin <= 6);
        } else {
            // The initial probe misses. The first accepted point below
            // 1 uS allows a clean release well before the 1 pS floor.
            assert_eq!(path.steps.gmin, 3);
        }
    }
    Ok(())
}

#[test]
fn shunted_source_ladder_crosses_cutoff_and_removes_the_shunt() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("bias");
    b.device(Box::new(Polynomial {
        node: [p],
        law: |v| {
            let u = (v - 0.45).max(0.);
            (1e-3 * u * u, 2e-3 * u)
        },
    }));
    b.current(GROUND, p, Source::Dc(40e-6));
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let mut path = search(&c, &stop);
    assert!(path.sources(&[0.], 0.125, 0.).is_err());
    let x = path.lane(&[0.], 6, false)?;
    assert!((x[0] - 0.65).abs() < 1e-12);
    assert!(c.dc_residual(0., &x)?[0].abs() < 1e-15);
    Ok(())
}

#[test]
fn series_diode_dc_resolves_weak_junctions() -> Result<()> {
    for (count, rs, bias) in [
        (4, 1., 0.),
        (8, 10., 0.),
        (4, 0.001, 0.),
        // Both tangents can pass LU and stall in the line search.
        // The second case also restamps during small-step refinement.
        (3, 1., -1.),
        (4, 5., -1.),
        (4, 1., -1.),
        (4, 0.2, -3.),
        (4, 0.001, -2.),
    ] {
        let mut b = CircuitBuilder::new();
        b.set_netlist_gmin(1e-12)?;
        let mut prev = GROUND;
        if bias != 0. {
            prev = b.node("rail");
            b.voltage(prev, GROUND, Source::Dc(bias));
        }
        let diode = DiodeModel {
            rs,
            ..Default::default()
        };
        let mut nodes = Vec::new();
        for i in 0..count {
            let next = b.node(&format!("n{i}"));
            b.diode_model(prev, next, diode)?;
            nodes.push(next);
            prev = next;
        }
        b.resistor(prev, GROUND, 1e3);
        let c = b.build()?;
        for backend in [Backend::Auto, Backend::Sparse] {
            let run = |workers| -> Result<_> {
                let c = c.worker_clone()?;
                c.set_osdi_workers(workers);
                let x = c.dc(0., &backend)?;
                assert_eq!(c.dc_stats().stage, 0);
                assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
                if bias == 0. {
                    assert!(x.iter().all(|&v| v == 0.));
                } else {
                    // Identical junctions carry the same reverse current.
                    // A residual below ABSTOL alone cannot certify this division.
                    let drop = (x[prev.0] - bias) / count as f64;
                    for (i, node) in nodes.iter().enumerate() {
                        assert!(
                            (x[node.0] - bias - (i + 1) as f64 * drop).abs() < 1e-9,
                            "{x:?}"
                        );
                    }
                    let current = diode.isat * (-drop / diode.vt).exp_m1() - 1e-12 * drop;
                    assert!((x[prev.0] - 1e3 * current).abs() < 1e-14);
                }
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(4)?);
        }
    }
    Ok(())
}

#[test]
fn series_diode_unequal_saturation_currents_divide_reverse_bias() -> Result<()> {
    // Choose IS for a common reverse current at four distinct junction drops.
    // All four currents are below ABSTOL, even at an incorrect equal division.
    let drops = [0.25_f64, 0.2, 0.15, 0.05];
    let (current, gmin, rs, load, vt) = (3e-13, 1e-12, 0.001, 1e3, 0.026);
    let reverse = -drops.iter().sum::<f64>() - current * (load + drops.len() as f64 * rs);
    for bias in [0., reverse] {
        let mut b = CircuitBuilder::new();
        b.set_netlist_gmin(gmin)?;
        let mut prev = b.node("rail");
        b.voltage(prev, GROUND, Source::Dc(bias));
        let nodes = ["a", "b", "c", "out"].map(|name| b.node(name));
        for (next, drop) in nodes.into_iter().zip(drops) {
            let diode = DiodeModel {
                isat: (gmin * drop - current) / (-drop / vt).exp_m1(),
                vt,
                rs,
                ..Default::default()
            };
            b.diode_model(prev, next, diode)?;
            prev = next;
        }
        b.resistor(prev, GROUND, load);
        let c = b.build()?;
        for backend in [Backend::Auto, Backend::Sparse] {
            let run = |workers| -> Result<_> {
                let c = c.worker_clone()?;
                c.set_osdi_workers(workers);
                let x = c.dc(0., &backend)?;
                assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
                if bias == 0. {
                    assert!(x.iter().all(|&v| v == 0.));
                } else {
                    let mut expected = bias;
                    for (node, drop) in nodes.iter().zip(drops) {
                        expected += drop + current * rs;
                        assert!((x[node.0] - expected).abs() < 1e-9, "{x:?}");
                    }
                    assert!((x[prev.0] + current * load).abs() < 1e-14);
                }
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(4)?);
        }
    }
    Ok(())
}

#[test]
fn series_diode_zero_residual_still_requires_a_dc_path() -> Result<()> {
    let string = |rs, start| {
        format!(
            ".model d1 d(is=1e-14 rs={rs})
D1 {start} b d1
D2 b c d1
D3 c d d1
D4 d out d1"
        )
    };
    let c = crate::parse_netlist(&format!("{}\nRL out 0 1k", string(1., "0")))?;
    let x = c.dc(0., &Backend::Auto)?;
    // The capacitor-free transient sees this same tangent.
    let (step, _) = c.stage(1e-6, &x, 1e6, &x, &Backend::Auto)?;
    assert_eq!(step, x);

    for rs in [1., 0.001] {
        let floating = string(rs, "a");
        let c = crate::parse_netlist(&format!("{floating}\nC1 a 0 100n\nC2 out 0 100n"))?;
        assert!(c.dc_residual(0., &c.initial())?.iter().all(|&r| r == 0.));
        assert!(!c.jacobians(0., &c.initial())?.0.grounded_series());
        for backend in [Backend::Auto, Backend::Sparse] {
            for workers in [1, 4] {
                let c = c.worker_clone()?;
                c.set_osdi_workers(workers);
                let err = c.dc(0., &backend).unwrap_err();
                assert!(err.to_string().contains("no DC path to ground"), "{err}");
            }
        }
    }
    Ok(())
}

#[test]
fn series_diode_access_requires_peak_on_weak_contact() -> Result<()> {
    let c = crate::parse_netlist(
        ".model d1 d(rs=1)
D0 0 mid d1
D1 mid 0 d1
D2 mid 0 d1 2
RL other 0 1k",
    )?;
    let mid = c.node("mid").unwrap().0;
    let other = c.node("other").unwrap().0;
    let mut w = c.workspace.lock().unwrap();
    w.mode = EvalMode {
        limit: true,
        ..DC_MODE
    };
    w.stamp(&c, 0., &c.initial(), Equation::Dc(DcTerms::CLEAN));
    drop(w);

    // Hold the tangent fixed and move the watchdog's largest update.
    for (row, expected) in [(other, false), (mid, true), (c.core.diodes[2].p.0, true)] {
        let mut w = c.workspace.lock().unwrap();
        w.rhs.fill(0.);
        w.rhs[mid] = 0.5;
        w.rhs[row] = -1.;
        drop(w);
        for cause in ["DC line search exhausted", "Newton iteration limit"] {
            assert_eq!(
                c.needs_diode_access(&error(cause)),
                expected,
                "{cause}, row {row}"
            );
        }
    }
    Ok(())
}

fn series_diode_pair(
    b: &mut CircuitBuilder,
    bias: f64,
    limit: usize,
) -> Result<([Node; 3], DiodeModel)> {
    b.set_netlist_gmin(1e-12)?;
    b.itl1 = Some(limit);
    let rail = b.node("rail");
    b.current(GROUND, rail, Source::Dc(bias / 1e3));
    b.resistor(rail, GROUND, 1e3);
    let diode = DiodeModel {
        rs: 10.,
        ..Default::default()
    };
    let mid = b.node("mid");
    b.diode_model(rail, mid, diode)?;
    b.diode_model(rail, mid, diode)?;
    let out = b.node("out");
    b.diode_model(mid, out, diode)?;
    b.diode_model(mid, out, diode)?;
    b.resistor(out, GROUND, 1e3);
    Ok(([rail, mid, out], diode))
}

#[test]
fn parallel_series_diodes_recover_at_low_itl1() -> Result<()> {
    for (bias, limit) in [(0., 1), (-0.25, 3)] {
        let mut b = CircuitBuilder::new();
        let ([rail, mid, out], diode) = series_diode_pair(&mut b, bias, limit)?;
        let c = b.build()?;
        let stop = AtomicBool::new(false);
        for backend in [Backend::Auto, Backend::Sparse] {
            let err = c
                .dc_newton(0., &c.initial(), &backend, DcTerms::CLEAN, &stop)
                .unwrap_err();
            assert_eq!(err, error("Newton iteration limit"));
            assert!(c.needs_diode_access(&err));
            let path = DcSearch::new(&c, 0., &backend, DcTerms::CLEAN, &stop);
            let replay = path
                .replay_direct(&c.initial(), &mut error(COLD_STALL), None)?
                .unwrap();
            assert!(c.dc_balanced(0., &replay, DcTerms::CLEAN)?);
            let run = |workers| -> Result<_> {
                let c = c.worker_clone()?;
                c.set_osdi_workers(workers);
                let x = c.dc(0., &backend)?;
                assert_eq!(c.dc_stats().stage, 0);
                assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
                // Equal terminations and identical stages put the shared anode
                // at half the open-circuit bias. Both diodes feed the load.
                assert!((x[mid.0] - bias / 2.).abs() < 1e-9, "{x:?}");
                let drop = (x[out.0] - x[rail.0]) / 2.;
                let current = diode.isat * (-drop / diode.vt).exp_m1() - 1e-12 * drop;
                assert!((x[out.0] - 2e3 * current).abs() < 1e-14);
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            let expected = run(1)?;
            assert_eq!(run(4)?, expected);
            assert_eq!(run(8)?, expected);
        }
    }
    Ok(())
}

#[test]
fn diode_access_retry_passes_the_full_budget_to_sparse_lu() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let ([rail, mid, _], _) = series_diode_pair(&mut b, -0.25, 3)?;
    dc_grid(&mut b, rail, 4096);
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        let probe = Arc::default();
        path.linear_probe = Some(Arc::clone(&probe));
        let x = c.dc_attempt(&c.initial(), &path, None, &mut DcScratch::new(), true)?;
        assert_eq!(c.dc_stats().stage, 0);
        assert!(x[mid.0] < 0. && c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        if workers > 1 {
            // Only diode_access uses dc_linear_solve on this circuit.
            let &(budget, nnz) = probe.get().expect("missing diode access factor");
            assert_eq!(budget, workers);
            assert!(nnz > 65_536);
        }
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let expected = run(1)?;
    assert_eq!(run(4)?, expected);
    assert_eq!(run(8)?, expected);
    Ok(())
}

#[test]
fn direct_replay_skips_only_a_bit_identical_failed_diode_access() -> Result<()> {
    let c = crate::parse_netlist(".options itl1=1\n.model d1 d(rs=10)\nD1 p 0 d1\nI1 0 p 1e-13")?;
    let stop = AtomicBool::new(false);
    let path = search(&c, &stop);
    let seed = c.initial();
    assert!(path.diode_access(&seed)?.is_none());
    assert_eq!(c.dc_stats().iterations, 1);
    for (value, iterations) in [(0., 1), (-0., 2)] {
        let mut previous = seed.clone();
        previous[0] = value;
        let before = c.dc_stats().iterations;
        let mut cause = error(COLD_STALL);
        assert!(path
            .replay_direct(&seed, &mut cause, Some(&previous))?
            .is_none());
        assert_eq!(cause, error("Newton iteration limit"));
        assert_eq!(c.dc_stats().iterations - before, iterations);
    }
    Ok(())
}

#[test]
fn series_diode_access_remembers_rank_failure_before_block_retry() -> Result<()> {
    let mut b = CircuitBuilder::new();
    b.itl1 = Some(1);
    // The drain floats at cutoff until the block solve sets the gate.
    let gate = b.node("gate");
    let drain = b.node("drain");
    b.voltage(gate, GROUND, Source::Dc(1.));
    let mut mos = Mos1::new(crate::MosType::Nmos, drain, gate, GROUND, GROUND);
    mos.gmin = 0.;
    mos.isat = 0.;
    b.mos1(mos);
    // A dominant grounded ladder triggers direct Newton first. Its
    // well-referenced diode cannot qualify on the later iteration limit.
    let mut tail = GROUND;
    for _ in 0..60 {
        let next = b.private_node();
        b.resistor(tail, next, 1e3);
        tail = next;
    }
    b.diode_model(
        tail,
        GROUND,
        DiodeModel {
            rs: 1.,
            ..Default::default()
        },
    )?;
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let mut c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        c.enable_convergence_trace();
        let x = c.dc(0., &Backend::Auto)?;
        let attempts = c.convergence_trace().attempts;
        assert_eq!(attempts.len(), 2);
        assert!(attempts.iter().all(|a| a.stage == "newton" && !a.success));
        assert_eq!((attempts[0].iterations, attempts[1].iterations), (0, 1));
        assert_eq!(x[gate.0], 1.);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn series_diode_access_skips_well_conditioned_failures() -> Result<()> {
    // The first solve is well conditioned. Only the required second
    // Newton iteration is missing, so proceed straight to continuation.
    let c = crate::parse_netlist(".options itl1=1\n.model d1 d(rs=1)\nD1 out 0 d1\nRL out 0 1k")?;
    let err = c.dc(0., &Backend::Auto).unwrap_err();
    assert!(
        err.to_string()
            .contains("direct Newton: Newton iteration limit"),
        "{err}"
    );
    assert_eq!(c.dc_stats().candidates[0].attempts, 1);

    // The discontinuous load admits no descent from zero. The diode
    // carries the full update but its terminal has a strong reference.
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.device(Box::new(Polynomial {
        node: [out],
        law: |v| (v + v.signum(), 1.),
    }));
    let diode = DiodeModel {
        rs: 1.,
        ..Default::default()
    };
    b.diode_model(out, GROUND, diode)?;
    let c = b.build()?;
    let err = search(&c, &AtomicBool::new(false))
        .newton(&c.initial(), DcTerms::CLEAN)
        .unwrap_err();
    assert_eq!(err, error("DC line search exhausted"));
    assert!(!c.needs_diode_access(&err));
    Ok(())
}

#[test]
fn homogeneous_series_check_requires_positive_pivots_and_both_references() {
    let mut a = Matrix::new(3);
    a.replace_row(0, vec![(0, 2.), (1, -1.)]);
    a.replace_row(1, vec![(0, -1.), (1, 2.), (2, -1.)]);
    a.replace_row(2, vec![(1, -1.), (2, 2.)]);
    let zeros = [0.; 3];
    assert!(a.gmin_trial(&zeros, &zeros, false));
    assert!(!a.gmin_trial(&[0., 1e-30, 0.], &zeros, false));
    assert!(!a.gmin_trial(&zeros, &[0., 1e-30, 0.], false));
    a.add(2, 2, -1.);
    assert!(!a.gmin_trial(&zeros, &zeros, false));
    a.add(2, 2, 1.);
    // Both ends are grounded, but the center row is now dependent.
    a.add(1, 1, -1.);
    assert!(!a.gmin_trial(&zeros, &zeros, false));
}

#[test]
fn series_diode_multiplier_starts_at_zero_bias() -> Result<()> {
    let c = crate::parse_netlist(
        ".temp 27
.model d1 d(is=1e-14 rs=1)
V1 a 0 SIN(0 10 10k)
C1 a n1 100n
D1 0 n1 d1
D2 n1 n2 d1
C2 n2 0 100n
C3 n1 n3 100n
D3 n2 n3 d1
D4 n3 out d1
C4 n2 out 100n
RL out 0 1meg",
    )?;
    let out = c.node("out").unwrap();
    let settings = crate::parse_spice_str("Multiplier\n.tran 1u 3m", None)?.transient_config()?;
    let run = |osdi_workers| -> Result<_> {
        let config = crate::Config {
            osdi_workers,
            // Match the source sampling limit for .meas tran.
            max_step: (256. * c.max_source_frequency()).recip(),
            observe_trajectory_hash: true,
            ..settings.clone()
        };
        let mut sim = crate::Simulator::new(c.worker_clone()?, config, vec![], true)?;
        assert!(sim.x.iter().all(|&v| v == 0.));
        sim.advance(3e-3)?;
        // The ngspice-47 reference at 3 ms is 36.86 V.
        assert!((sim.x[out.0] - 36.86).abs() < 0.05, "{:?}", sim.x);
        Ok((sim.x[out.0].to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn source_ramp_crosses_a_flat_diode_string_at_swept_bias() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let mid = b.node("mid");
    let top = b.node("top");
    let (isat, vt, current) = (1e-32, 0.05, 1e-3);
    b.diode(mid, GROUND, isat, vt);
    b.diode(top, mid, isat, vt);
    b.named_current("drive", GROUND, top, Source::Dc(0.), Default::default())?;
    let c = b.build()?;
    let terms = DcTerms {
        swept: Some(c.sweep_source("drive")?.swept(current)?),
        ..DcTerms::CLEAN
    };
    let stop = AtomicBool::new(false);
    let mut path = DcSearch::new(&c, 0., &Backend::Auto, terms, &stop);
    let seed = c.initial();
    // At 0.5 V per junction even the smallest source step sees no
    // representable decrease in the current mismatch.
    for alpha in [0.125, 1. / 1_048_576.] {
        assert_eq!(
            path.newton(&seed, DcTerms { alpha, ..terms }).unwrap_err(),
            error("DC line search exhausted")
        );
    }
    let x = path.lane(&seed, 1, false)?;
    let drop = vt * (current / isat).ln_1p();
    assert!((x[mid.0] - drop).abs() < 1e-12);
    assert!((x[top.0] - 2. * drop).abs() < 1e-12);
    assert!(c.dc_balanced(0., &x, terms)?);
    Ok(())
}

#[test]
fn shunted_source_recovery_of_high_side_junction_stack_is_bit_exact() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    let a = b.node("anode");
    let q = b.node("base");
    let m = b.node("gate");
    let supply = 6000.;
    let branch = b.voltage(rail, GROUND, Source::Dc(supply));
    b.current(GROUND, a, Source::Dc(50e-6));
    b.diode(a, q, 1e-17, 0.021);
    b.bjt(Bjt::new(
        crate::BjtType::Npn,
        [q, q, m, GROUND],
        crate::BjtModel::default(),
        300.15,
    )?);
    // Exact cutoff makes the zero-source tangent singular. Releasing the
    // shunt moves the floating stack up to the rail at full source strength.
    let mut mos = Mos1::new(crate::MosType::Nmos, m, m, rail, rail);
    mos.gmin = 0.;
    mos.isat = 0.;
    b.mos1(mos);
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let worker = c.worker_clone()?;
        worker.set_osdi_workers(workers);
        let x = worker.dc(0., &Backend::Auto)?;
        let stats = worker.dc_stats();
        assert_eq!(stats.portfolio_index, Some(6));
        assert_eq!(stats.stage, 2);
        assert_eq!(x[rail.0], supply);
        assert!((x[branch.0] - 50e-6).abs() < 1e-14);
        assert!((0.61..0.62).contains(&(x[a.0] - x[q.0])));
        assert!((0.69..0.70).contains(&(x[q.0] - x[m.0])));
        assert!((0.76..0.77).contains(&(x[m.0] - supply)));
        let r = worker.dc_residual(0., &x)?;
        assert!(r.iter().all(|v| v.abs() < 1e-14), "{r:?}");
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn source_fallback_rejects_partial_bias_and_shunt_only_roots() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    // A bounded model has a root at half bias or with 1 mS to ground,
    // but the unshunted full-bias voltage lies outside its domain.
    b.device(Box::new(Polynomial {
        node: [p],
        law: |v| {
            if v > 0.75 {
                (f64::NAN, f64::NAN)
            } else {
                (1e-3 * v, 1e-3)
            }
        },
    }));
    b.current(GROUND, p, Source::Dc(1e-3));
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let mut path = search(&c, &stop);
    let shunted = path.sources(&[0.], 0.125, 1e-3)?;
    assert_eq!(shunted, [0.5]);
    assert!(!c.dc_balanced(0., &shunted, DcTerms::CLEAN)?);
    assert!(path.lane(&[0.], 1, false).is_err());
    assert!(path.lane(&[0.], 6, false).is_err());
    Ok(())
}

fn weak_osdi_bias(current: f64) -> Result<(CircuitBuilder, Node)> {
    let mut b = probe_builder()?;
    b.set_netlist_gmin(1e-12)?;
    let p = b.node("bias");
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 0.)],
        &[p, GROUND],
        27.,
    )?;
    b.current(GROUND, p, Source::Dc(current));
    Ok((b, p))
}

#[test]
fn gmin_release_preserves_limiter_only_newton_and_clean_kcl() -> Result<()> {
    let run = |workers, g| -> Result<_> {
        let (b, p) = weak_osdi_bias(240e-12)?;
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let mut path = search(&c, &stop);
        let terms = DcTerms {
            watchdog: Watchdog::Disabled,
            ..DcTerms::CLEAN
        };
        // The probe conducts 1 pS. Removing the shunt requires at least
        // 120 V of correction, beyond the watchdog's 100 one-volt steps.
        let shunted = path.newton(&[0.], DcTerms { g, ..terms })?;
        assert!(!c.dc_balanced(0., &shunted, DcTerms::CLEAN)?);
        assert!(path.newton(&shunted, DcTerms::CLEAN).is_err());
        let x = path.reduce_gmin(shunted, g, terms)?;
        assert_eq!(path.steps.gmin, 0);
        assert!((x[p.0] - 240.).abs() < 1e-12);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        Ok(x[p.0].to_bits())
    };
    // Exercise both the floor release and the initial endpoint probe.
    for g in [GMIN_RELEASE, 10. * GMIN_RELEASE] {
        assert_eq!(run(1, g)?, run(20, g)?);
    }
    Ok(())
}

#[test]
fn gmin_releases_a_weak_stack_node_beyond_the_endpoint_budget() -> Result<()> {
    // An off MOS leaves 100 pS to ground. Model the opposite device's
    // exponential leakage with a junction. Removing the temporary shunt
    // takes several thermal-voltage steps before Newton turns quadratic.
    let mut b = offmos_builder()?;
    let rail = b.node("rail");
    let mid = b.node("mid");
    b.voltage(rail, GROUND, Source::Dc(1.2));
    b.diode(rail, mid, 1e-15, 0.026);
    b.add_osdi_instance("offmos", &[], &[], &[], &[mid, GROUND, GROUND, GROUND], 27.)?;
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let mut path = search(&c, &stop);
        let terms = DcTerms {
            watchdog: Watchdog::Disabled,
            ..DcTerms::CLEAN
        };
        let anchor = path.newton(&c.initial(), DcTerms { g: 5e-6, ..terms })?;
        let weak = path.newton(&anchor, DcTerms { g: 5e-7, ..terms })?;
        assert!(path.try_endpoint(&weak, terms)?.is_none());
        let x = path.reduce_gmin(anchor, 5e-6, terms)?;
        assert_eq!(path.steps.gmin, 1);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        let current = 1e-15 * ((1.2 - x[mid.0]) / 0.026).exp_m1();
        assert!((current - 1e-10 * x[mid.0]).abs() < 1e-18);
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn large_osdi_gmin_avoids_repeating_the_release_probe() -> Result<()> {
    let run = |rows, workers, itl1, target: f64| -> Result<_> {
        let (mut b, p) = weak_osdi_bias(target * 1e-12)?;
        b.itl1 = Some(itl1);
        for _ in 1..rows {
            let tap = b.private_node();
            b.resistor(tap, GROUND, 1e3);
        }
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        // The probe conducts 1 pS. The 2 pS anchor holds a third of the
        // target voltage and the 1 pS floor holds half.
        let mut seed = c.initial();
        seed[p.0] = target / 3.;
        let x = path.reduce_gmin(seed, 2e-12, DcTerms::CLEAN)?;
        assert!((x[p.0] - target).abs() < 1e-12);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        Ok((
            x.into_iter().map(f64::to_bits).collect::<Vec<_>>(),
            c.dc_stats().iterations,
            path.steps,
            path.reached,
        ))
    };
    // At 1 V per step all initial probes miss. At the floor, 8 V fits
    // the probe, 12 V exhausts it and 9 V needs it when ITL1 is only 6.
    // With equal budgets the 12 V ordinary release also fails, so the
    // ramp must continue below the floor from the same accepted point.
    let budget = DcPass::ENDPOINT_BUDGET;
    for (itl1, target, saved) in [
        (100, 16., 0),
        (100, 24., budget),
        (6, 18., 0),
        (budget, 24., budget),
    ] {
        let (mut bits, iterations, steps, reached) = run(4095, 1, itl1, target)?;
        if itl1 == budget {
            assert!(steps.gmin > 1);
            assert!(steps.cutbacks > 0);
            assert!(reached.unwrap() < GMIN_RELEASE);
        } else {
            assert_eq!(steps.gmin, 1);
            assert_eq!(reached, Some(GMIN_RELEASE));
        }
        bits.push(0_f64.to_bits()); // One more grounded tap at the skip threshold.
        let expected = (bits, iterations - saved, steps, reached);
        for workers in [1, 4] {
            assert_eq!(run(4096, workers, itl1, target)?, expected);
        }
    }
    Ok(())
}

#[test]
fn gmin_release_retries_clean_newton_after_a_singular_step() -> Result<()> {
    // The 1.01 pS solution is 20 V. At 1 pS the tangent vanishes,
    // while reaching -0.2 V unshunted takes more than ten 1 V steps.
    let run = |workers| -> Result<_> {
        let c = one_port(|v| (-1e-12 * (v + 0.2), -1e-12))?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let mut path = search(&c, &stop);
        let x = path.reduce_gmin(vec![20.], 1.01e-12, DcTerms::CLEAN)?;
        assert!((x[0] + 0.2).abs() < 1e-12);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        Ok(x[0].to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn gmin_release_continues_below_a_picosiemens_when_needed() -> Result<()> {
    // The 1 pS shunt holds a 100 Tohm node near 1 V. The clean
    // correction exceeds the watchdog's 100 one-volt updates.
    let c = one_port(|x| (1e-14 * (x - 120.), 1e-14))?;
    let stop = AtomicBool::new(false);
    let mut path = search(&c, &stop);
    let shunted = path.newton(
        &[0.],
        DcTerms {
            g: 1e-12,
            ..DcTerms::CLEAN
        },
    )?;
    assert!(path.newton(&shunted, DcTerms::CLEAN).is_err());
    let x = path.gmin(&[0.], 1e-3)?;
    assert!((x[0] - 120.).abs() < 1e-10);
    Ok(())
}

#[test]
fn arclength_retries_an_out_of_domain_predictor() -> Result<()> {
    // With ds=0.5 the third predictor reaches 3/(2 sqrt(2)) > 1.05.
    let c = one_port(|x| {
        if x > 1.05 {
            (f64::NAN, f64::NAN)
        } else {
            (x - 1., 1.)
        }
    })?;
    let stop = AtomicBool::new(false);
    let mut accepted = Vec::new();
    let x = search(&c, &stop).arclength(&[0.], 0.5, |a| accepted.push(a))?;
    assert!(accepted.len() > 3 && accepted.iter().all(|&a| a <= 1.05));
    assert_eq!(x, [1.]);
    Ok(())
}

#[test]
fn current_into_capacitively_isolated_resistor_chain_is_singular() -> Result<()> {
    // The rounded diagonal at b exceeds the two branches by 2^-65 S.
    // Treating that error as a shunt yields a spurious -1.8446744 MV.
    let deck = "* floating DC island
V1 in 0 1
C1 in a 1n
R1 a b 3k
R2 b c 5k
C2 c 0 1n
I1 b 0 50f
";
    let mut reference = None;
    for workers in [1, 20] {
        let c = crate::parse_netlist(deck)?;
        c.set_osdi_workers(workers);
        for backend in [Backend::Auto, Backend::Sparse] {
            let err = c.dc(0., &backend).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
            if backend == Backend::Auto {
                assert!(err.to_string().contains("no DC path to ground"), "{err}");
            }
        }
        let grounded = crate::parse_netlist(&format!("{deck}R3 b 0 1e9"))?;
        grounded.set_osdi_workers(workers);
        let x = grounded.dc(0., &Backend::Auto)?;
        assert!((x[grounded.node("b").unwrap().0] + 5e-5).abs() < 1e-12);
        let bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
    }
    Ok(())
}

#[test]
fn pnjlim_balanced_seed_must_reach_the_unlimited_root() -> Result<()> {
    let path = std::path::Path::new("diode");
    let mut cache = DeckModelCache::default();
    cache.register_library(path, &CircuitBuilder::mock_osdi_library("diode")?);
    let mut b = CircuitBuilder::new();
    cache.attach_registered(&mut b, path)?;
    let out = b.node("out");
    b.add_osdi_instance("diode", &[], &[], &[], &[out, GROUND], 27.)?;
    b.resistor(out, GROUND, 1e12);
    b.current(out, GROUND, Source::Dc(2.5e-12));
    let c = b.build()?;
    // The reverse current rounds to -1 pA. With a 1 pS load a 0.5 pA
    // mismatch puts this balanced seed half a volt from the root.
    let seed = [-2.];
    let residual = c.dc_residual(0., &seed)?[out.0].abs();
    assert!(0. < residual && residual < c.current_tolerance());
    let terms = DcTerms {
        cold_init: true,
        ..DcTerms::CLEAN
    };
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
        let x = c.dc_newton(0., &seed, &Backend::Auto, terms, &AtomicBool::new(false))?;
        let mut w = c.workspace.lock().unwrap();
        assert!(!w.limited && !w.native.as_ref().unwrap().limited);
        let trace = w.newton_scratch.dc_trace.take().unwrap();
        drop(w);
        // Cold pnjlim starts at +0.6 V and then clamps at -1.6 V.
        // The watchdog must hold the seed through both limited stamps.
        assert!(trace.len() > 2);
        assert!(trace[..3].iter().all(|v| v[out.0] == seed[0].to_bits()));
        assert!((x[out.0] + 1.5).abs() < 1e-12, "{x:?}");
        assert!(c.dc_residual(0., &x)?[out.0].abs() < 1e-24);
        Ok((trace, x[out.0].to_bits()))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn pnjlim_diode_dc_matches_unlimited_load_line() -> Result<()> {
    let path = std::path::Path::new("diode");
    let mut cache = DeckModelCache::default();
    cache.register_library(path, &CircuitBuilder::mock_osdi_library("diode")?);
    for (bias, rs) in [(0.9, 1.), (5., 10.), (48., 0.1)] {
        let mut b = CircuitBuilder::new();
        cache.attach_registered(&mut b, path)?;
        let rail = b.node("rail");
        let out = b.node("out");
        b.add_osdi_instance("diode", &[], &[], &[], &[out, GROUND], 27.)?;
        b.voltage(rail, GROUND, Source::Dc(bias));
        b.resistor(rail, out, rs);
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let x = c.dc(0., &Backend::Auto)?;
            // The unlimited block seed already balances. Cold limiter
            // initialization must not send it through the recovery portfolio.
            assert_eq!(c.dc_stats().stage, 0);
            let v = x[out.0];
            let current = (bias - v) / rs;
            assert!(0. < v && v < bias);
            assert!((1e-12 * (v / 0.026).exp_m1() - current).abs() < 1e-10 * current);
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

fn domains_builder() -> Result<CircuitBuilder> {
    let mut b = CircuitBuilder::new();
    b.set_newton_tolerances(1e-6, 1e-14, 2e-10)?;
    unsafe { b.load_osdi_library(crate::mock_fixture::compile_mock("domains"))? };
    Ok(b)
}

#[test]
fn osdi_dc_voltage_jitter_is_limited_to_clean_electrical_updates() -> Result<()> {
    let mut b = domains_builder()?;
    let p = b.node("p");
    let theta = b.node("theta");
    let branch = b.voltage(p, GROUND, Source::Dc(1.));
    b.add_osdi_instance("domains", &[], &[], &[], &[p, GROUND, theta], 27.)?;
    let flow = b.arenas[0].scatter().external_node(4).unwrap() as usize;
    let c = b.build()?;
    let dc = Equation::Dc(DcTerms::CLEAN);
    assert!(c.dc_voltage_jitter(dc, 3, p.0, -2e-10));
    assert!(!c.dc_voltage_jitter(dc, 2, p.0, 2e-10));
    assert!(!c.dc_voltage_jitter(dc, 3, p.0, 3e-10));
    for row in [branch.0, theta.0, flow] {
        assert!(!c.dc_voltage_jitter(dc, 3, row, 2e-10));
    }
    for eq in [
        Equation::Dc(DcTerms {
            g: 1e-6,
            ..DcTerms::CLEAN
        }),
        Equation::Dc(DcTerms {
            alpha: 0.5,
            ..DcTerms::CLEAN
        }),
        Equation::Dc(DcTerms {
            clamp_ic: true,
            ..DcTerms::CLEAN
        }),
        Equation::Transient(1., &[]),
        Equation::Jump(JumpCharge::fixed(&[]), &[]),
    ] {
        assert!(!c.dc_voltage_jitter(eq, 3, p.0, 2e-10));
    }
    Ok(())
}

#[test]
fn continuation_gmin_stamps_each_osdi_electrical_potential_once() -> Result<()> {
    let mut b = domains_builder()?;
    let p = b.node("p");
    let theta = b.node("theta");
    let q = b.node("q");
    let expected = [p, q];
    let mut internal = Vec::new();
    for (i, terminal) in [p, p, q].into_iter().enumerate() {
        b.add_osdi_instance("domains", &[], &[], &[], &[terminal, GROUND, theta], 27.)?;
        // Descriptor nodes 3 and 5 are internal potentials, 4 is a flow.
        let map = b.arenas[i].scatter();
        for slot in [3, 5] {
            internal.push(map.external_node(slot).unwrap() as usize);
        }
    }
    let c = b.build()?;
    assert_eq!(c.core.gmin_nodes, expected);
    // Internal potentials still participate in voltage convergence.
    for row in internal {
        assert!(c.core.dc_voltage_rows.contains(&row));
        assert!(!c.core.gmin_nodes.contains(&Node(row)));
    }
    let x = c.initial();
    let mut w = c.workspace.lock().unwrap();
    w.mode = DC_MODE;
    let mut diagonals = |g| {
        w.stamp(
            &c,
            0.,
            &x,
            Equation::Dc(DcTerms {
                g,
                ..DcTerms::CLEAN
            }),
        );
        (0..x.len()).map(|i| w.matrix.get(i, i)).collect::<Vec<_>>()
    };
    let base = diagonals(0.);
    let g = 2_f64.powi(-20);
    for (i, value) in diagonals(g).into_iter().enumerate() {
        assert_eq!(
            value - base[i],
            if expected.contains(&Node(i)) { g } else { 0. }
        );
    }
    assert_eq!(diagonals(0.), base);
    Ok(())
}

#[test]
fn osdi_dc_voltage_jitter_requires_strict_kcl_on_every_row() -> Result<()> {
    let lib = crate::mock_fixture::compile_mock("resistor");
    let run = |current, abstol, law| -> Result<_> {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(1e-6, abstol, 1e-6)?;
        unsafe { b.load_osdi_library(&lib)? };
        // Both quadratic laws halve p on every Newton step.
        let p = b.node("p");
        b.ic(p, 24e-9);
        b.device(Box::new(Polynomial { node: [p], law }));
        // A 1e-20 A load on the mock 1 kOhm resistor needs a drop below
        // one ulp at 1 V. Only the standard roundoff check can accept it.
        let rail = b.node("rail");
        let load = b.node("load");
        b.voltage(rail, GROUND, Source::Dc(1.));
        b.add_osdi_instance("resistor", &[], &[], &[], &[rail, load], 27.)?;
        b.current(load, GROUND, Source::Dc(current));
        let c = b.build()?;
        let x = c.dc_newton(
            0.,
            &c.initial(),
            &Backend::Auto,
            DcTerms::CLEAN,
            &AtomicBool::new(false),
        )?;
        assert_eq!(c.dc_residual(0., &x)?[load.0], current);
        Ok(x[p.0])
    };
    let weak = |v: f64| (1e-6 * v * v, 2e-6 * v);
    // The first correction below 1 nV qualifies only with the load balanced.
    assert!((run(0., 1e-21, weak)? - 0.75e-9).abs() < 1e-22);
    assert!(run(1e-20, 1e-21, weak)?.abs() <= 1e-12);
    // Even a loose deck ABSTOL must not admit a residual above 1 pA here.
    let p = run(0., 1e-6, |v| (1e7 * v * v, 2e7 * v))?;
    assert!((p - 0.1875e-9).abs() < 1e-22);
    Ok(())
}

#[test]
fn picoamp_limiter_obeys_deck_abstol() -> Result<()> {
    let compact = crate::parse_netlist(".options abstol=1e-18\nR1 p 0 1")?;
    assert_eq!(compact.current_tolerance(), 1e-18);
    let deck = crate::parse_spice_str("limiter\n.options abstol=1e-18\nI1 0 p 12p", None)?;
    let run = |workers| -> Result<_> {
        let mut b = unsafe { deck.circuit_builder()? };
        let p = b.node("p");
        // A steep limiter makes the voltage update small before KCL balances.
        b.device(Box::new(Polynomial {
            node: [p],
            law: |v| {
                let t = (v / 1e-12).tanh();
                (13e-12 * t, 13. * (1. - t * t))
            },
        }));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let x = c.dc(0., &Backend::Auto)?;
        let residual = c.dc_residual(0., &x)?[p.0];
        assert!(residual.abs() <= 1.01e-18, "{residual:e}");
        Ok(x[p.0].to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn tight_abstol_allows_roundoff_across_base_resistance() -> Result<()> {
    // The base current is computed from the difference of two nearly
    // equal voltages. A single ulp at 0.55 V across RB exceeds ABSTOL.
    let deck = crate::parse_spice_str(
        "Hot base sweep
.options gmin=1e-30 reltol=1e-10 abstol=1e-20
.temp 125
Vb b 0 .55
Vc c 0 1
Q1 c b 0 qm
.model qm npn(is=1e-16 rb=100 trb1=-.002 trb2=5e-6 bf=100)
.dc Vb .55 .60 .002",
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    let branch = c.branch("vb").unwrap();
    let sweep = deck.dc.unwrap();
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let points = c.dc_sweep(&sweep, &Backend::Auto)?;
        assert_eq!(points.len(), 26);
        let current = -points[0].x[branch.0];
        // ngspice-47 reference at the first bias point.
        assert!((current / 8.253171197170756e-7 - 1.).abs() < 1e-5);
        Ok(points
            .into_iter()
            .flat_map(|p| p.x)
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn osdi_dc_peels_two_hop_stubs_without_changing_transient_rc() -> Result<()> {
    let mut b = probe_builder()?;
    b.set_netlist_gmin(0.5e-12)?;
    b.set_newton_tolerances(1e-6, 1e-18, 1e-10)?;
    let root = b.node("root");
    // The zero-size model and the explicit resistor each supply 0.5 pS.
    // Both contributions disappear if added to the full stub diagonal.
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 0.)],
        &[root, GROUND],
        27.,
    )?;
    b.resistor(root, GROUND, 2e12);
    b.set_next_source_bias(1e-12)?;
    b.current(GROUND, root, Source::Pwl(vec![(0., 0.), (1e-12, 0.512)]));
    let mut stubs = Vec::new();
    for _ in 0..512 {
        let mid = b.private_node();
        let tip = b.private_node();
        b.resistor(root, mid, 1e-3);
        b.resistor(tip, mid, 1e-3);
        b.capacitor(tip, GROUND, 1e-9);
        stubs.push((mid, tip));
    }
    let c = b.build()?;
    {
        let mut w = c.workspace.lock().unwrap();
        assert_eq!(w.dc_leaves.len(), 1024);
        for (pair, &(mid, tip)) in w.dc_leaves.as_chunks::<2>().0.iter().zip(&stubs) {
            assert_eq!((pair[0].row, pair[0].parent), (tip.0, mid.0));
            assert_eq!((pair[1].row, pair[1].parent), (mid.0, root.0));
            assert_eq!(pair[0].reduced_diagonal, 1000.);
            assert_eq!(pair[1].reduced_diagonal, 0.5e-12);
        }
        w.mode = DC_MODE;
        let (mid, _) = stubs[0];
        let x = c.initial();
        let stepped = DcTerms {
            alpha: 0.5,
            ..DcTerms::CLEAN
        };
        for delta in [false, true] {
            w.stamp_newton(&c, 0., &x, Equation::Dc(stepped), None, delta);
            assert_eq!(w.matrix.get(root.0, root.0), 1e-12);
            assert_eq!(w.rhs[root.0], 0.5e-12);
        }
        for terms in [
            DcTerms {
                g: 1e-6,
                ..DcTerms::CLEAN
            },
            DcTerms {
                clamp_ic: true,
                ..DcTerms::CLEAN
            },
        ] {
            w.stamp_newton(&c, 0., &x, Equation::Dc(terms), None, true);
            assert_eq!(w.matrix.get(root.0, mid.0), -1000.);
        }
    }
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let dc = c.dc(0., &Backend::Sparse)?;
        assert_eq!(c.dc_stats().stage, 0);
        assert!(dc.iter().all(|v| (v - 1.).abs() < 1e-13));
        assert!(c.dc_balanced(0., &dc, DcTerms::CLEAN)?);
        let (raw, _) = c.jacobians(0., &dc)?;
        let (mid, tip) = stubs[0];
        assert_eq!(raw.get(root.0, mid.0), -1000.);
        assert_eq!(raw.get(mid.0, tip.0), -1000.);
        // One backward Euler step from zero. C/h = 1000 S, so each
        // 1 mA branch drops 1 uV across each resistor and the capacitor.
        let zero = c.initial();
        let (x, _) = c.stage(1e-12, &zero, 1e12, &zero, &Backend::Sparse)?;
        assert!((x[root.0] - 3e-6).abs() < 1e-17);
        for &(mid, tip) in &stubs {
            assert!((x[mid.0] - 2e-6).abs() < 1e-17);
            assert!((x[tip.0] - 1e-6).abs() < 1e-17);
        }
        Ok(dc
            .into_iter()
            .chain(x)
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn retry_access_kcl_joins_degree_two_resistor_ring() -> Result<()> {
    let mut b = probe_builder()?;
    let nodes = [b.node("a"), b.node("b"), b.node("c"), b.node("d")];
    for i in 0..4 {
        b.resistor(nodes[i], nodes[(i + 1) % 4], 1e-3);
    }
    b.add_osdi_instance("control_probe", &[], &[], &[], &[nodes[0], GROUND], 27.)?;
    let c = b.build()?;
    let mut a = Matrix::clone(&c.core.g);
    let g = 2_f64.powi(-30);
    let rhs = [1. + g, -1. + g, g, g];
    // No end row meets the one-hop criterion. The floating ring is
    // singular until the temporary continuation conductance is stamped.
    assert!(retry_access_kcl(&a, &rhs, &c.core, &Backend::Sparse).is_none());
    for i in 0..4 {
        a.add(i, i, g);
    }
    for backend in [Backend::Auto, Backend::Sparse] {
        let (x, _) = retry_access_kcl(&a, &rhs, &c.core, &backend).unwrap();
        assert!(a.backward_error(&x, &rhs) <= crate::linear::BACKWARD_LIMIT);
        assert!((x.iter().sum::<f64>() - 4.).abs() < 1e-13);
        assert!((x[0] - x[1] - 0.00075).abs() < 1e-15);
    }
    Ok(())
}

#[test]
fn summed_access_kcl_resolves_leakage_but_does_not_ground_a_floating_stack() {
    // Two intrinsic contacts reach the same external terminal through
    // 1 mOhm each. The branch equations must survive the KCL sum.
    let mut a = Matrix::new(3);
    for i in [1, 2] {
        a.add(i, i, 1000.);
        a.add(i, 0, -1000.);
        a.add(0, i, -1000.);
        a.add(0, 0, 1000.);
    }
    let pairs = [(1, 0), (2, 0)];
    let b = [0., 1e-9, -0.95e-9];
    assert!(solve_access_kcl(&a, &b, pairs, &Backend::Sparse).is_none());
    a.add(1, 1, 2e-10);
    let expected = (b[1] + b[2]) / (a.get(1, 1) - 1000.);
    for backend in [Backend::Auto, Backend::Sparse] {
        let (x, _) = solve_access_kcl(&a, &b, pairs, &backend).unwrap();
        assert!((x[1] - expected).abs() < 1e-13);
        assert!((x[2] - x[0] - b[2] / 1000.).abs() < 1e-16);
    }
}

#[test]
fn linear_dc_reuses_only_identical_stamps_and_backend() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.named_current("bias", GROUND, out, Source::Dc(1.), Default::default())?;
    let switch = b.switch(Switch {
        p: out,
        n: GROUND,
        control: None,
        ron: 0.3,
        roff: 7.,
        threshold: 1.,
        hysteresis: 0.,
        on: false,
    });
    let off = b.build()?;
    let mut on = off.clone();
    on.switch_mut(switch).on = true;
    let stop = AtomicBool::new(false);
    for (c, backend, bias, hit) in [
        (&off, Backend::Auto, 1., false),
        (&off, Backend::Auto, -1.3, true),
        (&off, Backend::Sparse, -1.3, false),
        (&off, Backend::Sparse, 2., true),
        (&on, Backend::Sparse, 2., false),
        (&on, Backend::Sparse, 0., true),
        (&off, Backend::Sparse, 2., false),
        (&off, Backend::Auto, 2., false),
    ] {
        let terms = DcTerms {
            swept: Some(c.sweep_source("bias")?.swept(bias)?),
            ..DcTerms::CLEAN
        };
        let (x, report) = c
            .newton(
                0.,
                &c.initial(),
                Equation::Dc(terms),
                &backend,
                &mut None,
                &stop,
            )
            .map_err(|e| e.cause)?;
        assert_eq!(report.metrics.reused_factor, hit);
        let fresh = c
            .worker_clone()?
            .operating_point(None, Some(("bias", bias)), &backend)?;
        assert_eq!(x[out.0].to_bits(), fresh[out.0].to_bits());
    }
    // A subsequent standalone analysis releases the sweep's storage.
    off.dc(0., &Backend::Auto)?;
    assert!(off.workspace.lock().unwrap().linear_lu.is_none());
    Ok(())
}

#[test]
fn sparse_dc_sweep_matches_fresh_waveform_solves_bit_for_bit() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let mut prev = b.node("in");
    let ramp = Source::Pwl(vec![(0., 0.), (1., 1.)]);
    b.named_voltage("v", prev, GROUND, ramp, Default::default())?;
    for i in 0..128 {
        let next = b.node(&format!("n{i}"));
        b.resistor(prev, next, 10.);
        b.resistor(next, GROUND, 1e6);
        prev = next;
    }
    let mut c = b.build()?;
    // Evaluating the ramp at time t and overriding its bias with t produce
    // the same RHS. Only the explicit sweep retains factors between calls.
    let values: Vec<_> = (0..128).map(|i| ((i * 37) % 128) as f64 / 128.).collect();
    let start = Instant::now();
    let fresh = values
        .iter()
        .map(|&t| c.operating_point_at(t, None, None, &Backend::Auto))
        .collect::<Result<Vec<_>>>()?;
    eprintln!("fresh DC {:?}", start.elapsed());
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let start = Instant::now();
        let sweep = c.dc_sweep_values("v", &values, &Backend::Auto)?;
        eprintln!("{workers}T swept DC {:?}", start.elapsed());
        assert_eq!(sweep.len(), fresh.len());
        for (point, expected) in sweep.iter().zip(&fresh) {
            assert!(point
                .x
                .iter()
                .map(|v| v.to_bits())
                .eq(expected.iter().map(|v| v.to_bits())));
        }
    }
    Ok(())
}

#[test]
fn linear_dc_does_not_carry_an_rhs_dependent_sparse_retry() -> Result<()> {
    // Dense elimination solves the zero RHS exactly. Driving y leaves a
    // roundoff error on the homogeneous x row, requiring the sparse retry.
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let y = b.node("y");
    b.resistor(x, GROUND, 1.);
    b.vccs(y, GROUND, x, GROUND, 1.7);
    b.vccs(y, GROUND, y, GROUND, 0.3);
    b.named_current("bias", GROUND, y, Source::Dc(0.), Default::default())?;
    let c = b.build()?;
    let source = c.sweep_source("bias")?;
    let mut w = c.workspace.lock().unwrap();
    for (rhs, hit) in [(0., false), (0., true), (1., false), (0., false)] {
        let eq = Equation::Dc(DcTerms {
            swept: Some(source.swept(rhs)?),
            ..DcTerms::CLEAN
        });
        w.stamp(&c, 0., &[0., 0.], eq);
        let (v, metrics) =
            w.solve_iteration(eq, &Backend::Auto, 0, false, Default::default(), &mut None)?;
        assert_eq!(metrics.reused_factor, hit);
        assert_eq!(metrics.sparse_fallback, rhs != 0.);
        assert_eq!(v[x.0], 0.);
    }
    Ok(())
}

// A resistive write line joins the Q outputs of cross-coupled inverter
// pairs. An optional current mirror biases the complementary outputs.
// Exact cutoff at its input forces a singular cold tangent.
fn latch_chain(n: usize, supply: f64, mirror: bool, tight: bool) -> Result<(Circuit, Vec<f64>)> {
    use crate::MosType::{Nmos, Pmos};
    let mut b = CircuitBuilder::new();
    if tight {
        b.set_newton_tolerances(1e-12, 1e-16, 1e-13)?;
    }
    let dd = b.node("dd");
    b.voltage(dd, GROUND, Source::Dc(supply));
    let bias = mirror.then(|| {
        let bias = b.node("bias");
        let mut load = Mos1::new(Nmos, bias, bias, GROUND, GROUND);
        load.gmin = 0.;
        load.isat = 0.;
        b.mos1(load);
        b.current(GROUND, bias, Source::Dc(50e-6));
        bias
    });
    let mut high = vec![dd];
    let mut previous = dd;
    for i in 0..n {
        let q = b.node(&format!("q{i}"));
        let qb = b.node(&format!("qb{i}"));
        for (d, g) in [(q, qb), (qb, q)] {
            b.mos1(Mos1::new(Pmos, d, g, dd, dd));
            b.mos1(Mos1::new(Nmos, d, g, GROUND, GROUND));
        }
        if let Some(bias) = bias {
            b.mos1(Mos1::new(Nmos, qb, bias, GROUND, GROUND));
        }
        b.resistor(previous, q, 3e3);
        b.resistor(qb, GROUND, 6e3);
        b.capacitor(q, GROUND, 1e-14);
        high.push(q);
        previous = q;
    }
    let c = b.build()?;
    let mut seed = c.initial();
    for node in high {
        seed[node.0] = supply;
    }
    if let Some(bias) = bias {
        seed[bias.0] = 0.75;
    }
    Ok((c, seed))
}

#[test]
fn latch_chains_match_tight_direct_newton_and_repeat_step_counts() -> Result<()> {
    let stop = AtomicBool::new(false);
    // (stages, supply, current mirror, accepted Gmin intervals, cutbacks)
    for (n, supply, mirror, gmin, cutbacks) in [
        (32, 1.2, false, 0, 0),
        (32, 1.2, true, 7, 3),
        (96, 1.8, true, 6, 3),
    ] {
        let (reference, seed) = latch_chain(n, supply, mirror, true)?;
        let expected = reference.dc_newton(0., &seed, &Backend::Auto, DcTerms::CLEAN, &stop)?;
        assert!(reference
            .dc_residual(0., &expected)?
            .iter()
            .all(|v| v.abs() < 1e-15));
        let run = |workers| -> Result<_> {
            let (c, _) = latch_chain(n, supply, mirror, false)?;
            c.set_osdi_workers(workers);
            let check = |x: &[f64]| -> Result<Vec<u64>> {
                assert_eq!(x.len(), expected.len());
                for (i, (a, b)) in x.iter().zip(&expected).enumerate() {
                    assert!((a - b).abs() < 1e-11, "row {i}: {a} vs {b}");
                }
                assert!(c.dc_residual(0., x)?.iter().all(|r| r.abs() < 1e-13));
                Ok(x.iter().map(|v| v.to_bits()).collect())
            };
            let mut bits = check(&c.dc(0., &Backend::Auto)?)?;
            let stats = c.dc_stats();
            assert_eq!(stats.portfolio_index, mirror.then_some(0));
            assert_eq!(
                stats.steps,
                DcSteps {
                    gmin,
                    sources: 0,
                    cutbacks
                }
            );
            if mirror {
                assert!(stats.iterations < 160, "{}", stats.iterations);
                // Also exercise the shunted source path independently of
                // portfolio priority. Release the shunt before comparison.
                let mut path = search(&c, &stop);
                let x = path.sources(&c.initial(), 0.125, 1e-3)?;
                bits.extend(check(&path.reduce_gmin(x, 1e-3, DcTerms::CLEAN)?)?);
                assert_eq!(
                    path.steps,
                    DcSteps {
                        sources: 4,
                        ..stats.steps
                    }
                );
            } else {
                // A block prepass used to stall for 99 tangents here.
                assert_eq!(stats.iterations, 4);
            }
            Ok((bits, stats.iterations, c.dc_stats().iterations))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn source_cutback_escapes_a_newton_cycle_from_the_last_accepted_bias() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.device(Box::new(Polynomial {
        node: [p],
        // Continuous monotone law. At half bias an undamped solve
        // oscillates between 0 and 1. A quarter step reaches the steep
        // middle segment and gives the next solve a convergent seed.
        law: |x| {
            if x < 0.25 {
                (x, 1.)
            } else if x <= 0.75 {
                (3. * x - 0.5, 3.)
            } else {
                (x + 1., 1.)
            }
        },
    }));
    b.current(GROUND, p, Source::Dc(2.));
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let terms = DcTerms {
        watchdog: Watchdog::Disabled,
        ..DcTerms::CLEAN
    };
    let mut path = DcSearch::new(&c, 0., &Backend::Auto, terms, &stop);
    let x = path.sources(&[0.], 0.5, 0.)?;
    assert_eq!(x, [1.]);
    assert_eq!(
        path.steps,
        DcSteps {
            gmin: 0,
            sources: 3,
            cutbacks: 1
        }
    );
    // Anchor, rejected cycle, then 1/4, 1/2 and full bias.
    assert_eq!(c.dc_stats().iterations, 2 + 6 + 3 + 2 + 3);
    Ok(())
}

#[test]
fn fast_gmin_extends_only_clean_steps_and_certifies_release() -> Result<()> {
    let mut ramp = Ramp::new(1., 1. / 128., 2.);
    ramp.accepted(4);
    assert_eq!(ramp.step, 2.);
    ramp.accepted(5);
    assert_eq!(ramp.step, 2.);
    ramp.cutback(0.5);
    ramp.accepted(2);
    assert_eq!(ramp.step, 0.25);

    let stop = AtomicBool::new(false);
    let mut c = one_port(|x| (x - 1., 1.))?;
    let mx = ReducedPreset::Mx {
        reference_max_step: 4.,
    };
    for preset in [None, Some(ReducedPreset::Ax), Some(mx)] {
        c.set_reduced_preset(preset);
        let worker = c.worker_clone()?;
        let mut path = DcSearch::new(&worker, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        let root = path.gmin(&[0.], 1e-3)?;
        assert_eq!(root, [1.]);
        assert!(worker.dc_balanced(0., &root, DcTerms::CLEAN)?);
        assert!(matches!(
            Equation::Dc(DcTerms::CLEAN).rank_policy(true, true, Some(0)),
            RankPolicy::NonlinearNewton
        ));
    }
    // A shunt can make a singular tangent invertible. It must never
    // authorize accepting the same zero-residual state at release.
    let mut singular = one_port(|_| (0., 0.))?;
    singular.set_reduced_preset(Some(mx));
    let mut path = DcSearch::new(&singular, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
    assert!(path.gmin(&[0.], 1e-3).is_err());
    Ok(())
}

#[test]
fn mx_shunted_correction_keeps_refined_voltage() -> Result<()> {
    // Raw sparse substitution loses the first voltage at the anchor.
    let mut b = CircuitBuilder::new();
    let [a, d] = ["a", "d"].map(|name| b.node(name));
    b.resistor(a, GROUND, 1.);
    b.vccs(a, GROUND, d, GROUND, 1.);
    b.vccs(d, GROUND, a, GROUND, 1.);
    b.current(GROUND, a, Source::Dc(1.));
    b.nonlinear_capacitor(NonlinearCapacitor::new(a, GROUND, 0.2, 0.05));
    let mut c = b.build()?;
    c.set_reduced_preset(Some(ReducedPreset::Mx {
        reference_max_step: 4.,
    }));
    let stop = AtomicBool::new(false);
    let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
    c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
    let g = 2_f64.powi(-58);
    let root = path.gmin(&[0.; 2], g)?;
    assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
    let trace = c
        .workspace
        .lock()
        .unwrap()
        .newton_scratch
        .dc_trace
        .take()
        .unwrap();
    assert_eq!(trace[1], [(-g).to_bits(), 1_f64.to_bits()]);
    Ok(())
}

#[test]
fn mx_gmin_releases_weak_asymmetric_access_block() -> Result<()> {
    // The 4 pS tie on a milliohm access pair is below the strict rank
    // threshold. Nonlinear Newton can certify the accurate correction.
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let d = b.node("d");
    b.resistor(a, d, 1e-3);
    b.resistor(a, GROUND, 0.25e12);
    b.vccs(d, GROUND, d, a, 1.);
    b.nonlinear_capacitor(NonlinearCapacitor::new(a, d, 0.2, 0.05));
    let mut c = b.build()?;
    c.set_reduced_preset(Some(ReducedPreset::Mx {
        reference_max_step: 4.,
    }));
    let stop = AtomicBool::new(false);
    let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
    let root = path.gmin(&[0.; 2], GMIN_RELEASE)?;
    assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
    let w = c.workspace.lock().unwrap();
    assert_eq!(w.matrix.get(a.0, a.0), 1000. + 4e-12);
    let mut strict = Factorization::new(&w.matrix, &Backend::Sparse)?;
    let rhs = [1., -1.001];
    assert!(strict.solve(&w.matrix, &rhs).is_err());
    strict.solve_with_policy(
        &w.matrix,
        &rhs,
        Equation::Dc(DcTerms::CLEAN).rank_policy(true, true, Some(0)),
    )?;
    Ok(())
}

#[test]
fn continuation_bounds_growth_and_detects_runaway_residuals() {
    let mut ramp = Ramp::new(1., 1. / 128., 2.);
    for (iterations, expected) in [
        (6, 2.),
        (2, 2.),
        (26, 1.),
        (13, 1.),
        (14, 1.),
        (25, 1.),
        (7, 1.5),
        (12, 2.),
    ] {
        ramp.accepted(iterations);
        assert_eq!(ramp.step, expected);
    }
    // A trial clipped by a nearby floor must subdivide that interval.
    ramp.cutback(0.125);
    ramp.accepted(2);
    assert_eq!(ramp.step, 0.0625);
    ramp.cutback(1.5 * ramp.min);
    ramp.accepted(20);
    assert_eq!(ramp.step, ramp.min);

    let mut progress = Progress::default();
    for residual in [1., 10., 0.5, 1., 2.] {
        assert!(!progress.stalled(&[0., -residual]));
    }
    assert!(progress.stalled(&[5., 0.]));
}

fn cold_seed(c: &Circuit) -> Vec<f64> {
    c.cold_dc_seed(
        0.,
        &c.initial(),
        DcTerms {
            cold_init: true,
            ..DcTerms::CLEAN
        },
    )
    .unwrap()
    .unwrap()
}

#[test]
fn singular_behavioral_load_uses_the_unloaded_bias() -> Result<()> {
    type Law = fn(f64) -> (f64, f64);
    struct Load([Node; 2], Law);
    impl DeviceEval for Load {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn behavioral_source(&self) -> Option<&str> {
            Some("b1")
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            let (i, g) = (self.1)(p.x[0] - p.x[1]);
            s.f.copy_from_slice(&[i, -i]);
            s.jf.copy_from_slice(&[g, -g, -g, g]);
            Default::default()
        }
    }
    let build = |supply, law, hint| {
        let mut b = CircuitBuilder::new();
        let rail = b.node("s");
        let p = b.node("p");
        b.voltage(rail, GROUND, Source::Dc(supply));
        b.resistor(rail, p, 0.1);
        b.device(Box::new(Load([p, GROUND], law)));
        if let Some(v) = hint {
            b.nodeset("p", v);
        }
        b.build()
    };
    let power: Law = |v| (10. / v, -10. / (v * v));
    let sqrt: Law = |v| (1e-3 * v.sqrt(), 5e-4 / v.sqrt());
    let ln: Law = |v| (1e-3 * v.ln(), 1e-3 / v);
    for law in [power, sqrt, ln] {
        let c = build(12., law, None)?;
        let p = c.node("p").unwrap().0;
        let run = |workers| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            assert_eq!(cold_seed(&c)[p], 12.);
            let x = c.dc(0., &Backend::Auto)?;
            assert!(x[p] > 11.9 && x[p] < 12.);
            assert!((12. - x[p] - 0.1 * law(x[p]).0).abs() < 1e-12);
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        let expected = run(1)?;
        assert_eq!(run(4)?, expected);
        assert_eq!(run(8)?, expected);
    }
    // Sample the unloaded controls before Newton can hide seed rounding.
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    b.voltage(rail, GROUND, Source::Dc(1.));
    let taps = dc_grid(&mut b, rail, 4096);
    for &p in taps.iter().step_by(64) {
        b.device(Box::new(Load([p, GROUND], sqrt)));
    }
    let grid = b.build()?;
    let run = |workers| -> Result<_> {
        let c = grid.worker_clone()?;
        c.set_osdi_workers(workers);
        let seed = cold_seed(&c);
        for &p in taps.iter().step_by(64) {
            assert!(seed[p.0] > 0. && seed[p.0] < 1.);
        }
        Ok(seed.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    let expected = run(1)?;
    assert_eq!(run(4)?, expected);
    assert_eq!(run(8)?, expected);

    let c = build(12., power, Some(0.08))?;
    let x = c.dc(0., &Backend::Auto)?;
    assert!((x[c.node("p").unwrap().0] - (6. - 35_f64.sqrt())).abs() < 1e-12);
    for (supply, law) in [(0., power), (-12., sqrt), (-12., ln)] {
        assert_eq!(
            build(supply, law, None).unwrap_err(),
            error("b1: invalid initial device stamp")
        );
    }
    Ok(())
}

#[test]
fn dc_initial_guess_rejects_nonfinite_nodesets_and_device_ics() {
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let cards = format!("R1 out 0 1k\n.nodeset V(out)={value}");
        for err in [
            crate::parse_netlist(&cards).unwrap_err(),
            crate::parse_spice_str(&format!("bad hint\n{cards}"), None).unwrap_err(),
        ] {
            let AmsError::ProtocolViolation(msg) = err else {
                panic!("{err}");
            };
            assert!(msg.contains(".nodeset") && msg.contains("out"), "{msg}");
            assert!(
                msg.contains("non-finite") && msg.contains("value="),
                "{msg}"
            );
        }

        let mut b = CircuitBuilder::new();
        let out = b.node("out");
        b.nodeset("out", value);
        // A bad seed must be diagnosed before assembling even a bad stamp.
        b.capacitor(out, GROUND, f64::NAN);
        assert_eq!(
            b.build().unwrap_err(),
            error(format!(
                "non-finite .nodeset voltage for out: row=0 value={value}"
            ))
        );

        let mut b = CircuitBuilder::new();
        let private = b.private_node();
        b.ic(private, value);
        assert_eq!(
            b.build().unwrap_err(),
            error(format!(
                "non-finite initial condition for row=0 value={value}"
            ))
        );
    }
}

#[test]
fn dc_initial_guess_checks_warmstarts_before_assembly() -> Result<()> {
    use crate::linear::SPARSE_ANALYSES;

    let mut c = crate::parse_netlist("V1 in 0 1\nR1 in out 2\nR2 out 0 2")?;
    let branch = c.branch("v1").unwrap().0;
    let out = c.node("out").unwrap().0;
    let stop = AtomicBool::new(false);
    let before = SPARSE_ANALYSES.get();
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut seed = c.initial();
            seed[branch] = value;
            seed[out] = f64::NAN;
            // Voltage rows now precede branch rows. Check both the
            // first failing row and the isolated branch diagnostic.
            assert_eq!(
                c.dc_op(0., &seed, &Backend::Sparse),
                Err(error(format!(
                    "non-finite DC initial guess: origin=warmstart row={out} name=out value=NaN dim=3"
                )))
            );
            seed[out] = 0.;
            let expected = |origin: &str| {
                error(format!(
                    "non-finite DC initial guess: origin={origin} row={branch} \
                     name=i(v1) value={value} dim=3"
                ))
            };
            assert_eq!(
                c.dc_op(0., &seed, &Backend::Sparse),
                Err(expected("warmstart"))
            );
            assert_eq!(
                c.operating_point(Some(&seed), None, &Backend::Sparse),
                Err(expected("warmstart"))
            );
            assert_eq!(
                c.try_dc_prediction(&seed, ("v1", 2.), &Backend::Sparse),
                Err(expected("prediction"))
            );
            let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
            assert_eq!(
                path.warm_start(&seed, DcTerms::CLEAN),
                Err(expected("Newton"))
            );
            let mut ramp = Ramp::new(0.5, 1e-6, 1.);
            assert_eq!(
                path.continuation_step(&seed, DcTerms::CLEAN, &mut ramp, 0.5),
                Err(expected("continuation"))
            );
            assert_eq!(path.steps.cutbacks, 0);
        }
    }
    assert_eq!(SPARSE_ANALYSES.get(), before);
    assert_eq!(c.sparse_calls(), (0, 0));
    assert_eq!(c.dc_stats().iterations, 0);
    Ok(())
}

#[test]
fn dc_initial_guess_checks_continuation_before_device_sampling() -> Result<()> {
    let c = one_port(|v| {
        assert!(v.is_finite(), "device received {v}");
        (v, 1.)
    })?;
    let stop = AtomicBool::new(false);
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(
            search(&c, &stop).pta(&[value], 1e-9),
            Err(error(format!(
                "non-finite DC initial guess: origin=continuation row=0 name=p value={value} dim=1"
            )))
        );
    }
    Ok(())
}

#[test]
fn dc_initial_guess_rejects_overflow_before_junction_limiting() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let rail = b.node("rail");
    b.nodeset("rail", 0.5);
    b.voltage(
        rail,
        GROUND,
        Source::Pwl(vec![(0., -f64::MAX), (1., f64::MAX)]),
    );
    b.diode(rail, GROUND, 1e-14, 0.026);
    let c = b.build()?;
    assert_eq!(
        c.dc(0.5, &Backend::Sparse),
        Err(error(
            "non-finite DC initial guess: origin=cold row=0 name=rail value=inf dim=2"
        ))
    );
    assert_eq!(c.sparse_calls(), (0, 0));
    Ok(())
}

#[test]
fn dc_initial_guess_finite_operating_points_preserve_bits() -> Result<()> {
    let mut reference = None;
    for workers in [1, 20] {
        let mut c =
            crate::parse_netlist("V1 in 0 1\nR1 in out 2\nR2 out 0 2\n.nodeset V(out)=0.25")?;
        c.set_osdi_workers(workers);
        let cold = c.operating_point(None, None, &Backend::Sparse)?;
        let warm = c.operating_point(Some(&cold), Some(("v1", 2.)), &Backend::Sparse)?;
        let out = c.node("out").unwrap().0;
        assert_eq!((cold[out], warm[out]), (0.5, 1.));
        // Independent nonlinear pairs also exercise wide sparse LU levels.
        let mut ladder = nonlinear_ladders(2048, 2)?;
        ladder.set_osdi_workers(workers);
        let mut seed = vec![20.; 2048];
        seed[0] = -0.;
        seed[1] = f64::from_bits(1);
        let root = ladder.operating_point(Some(&seed), None, &Backend::Sparse)?;
        assert!(ladder.dc_balanced(0., &root, DcTerms::CLEAN)?);
        let bits = cold
            .iter()
            .chain(&warm)
            .chain(&root)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>();
        assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
    }
    Ok(())
}

#[test]
fn nodeset_survives_a_modified_voltage_branch() -> Result<()> {
    for hint in [-0.8, 0.8] {
        let mut b = CircuitBuilder::new();
        b.nodeset("Q", hint);
        let q = b.node("q");
        // The nominal zero-volt source is only part of the law. Together
        // these stamps enforce V(q) = -I(branch) = tanh(2 V(q)).
        let branch = b.dependent_voltage("feedback", q, GROUND)?;
        b.vccs(branch, GROUND, branch, GROUND, 1.);
        b.device(Box::new(Polynomial {
            node: [q],
            law: |v| {
                let y = (2. * v).tanh();
                (y, 2. * (1. - y * y))
            },
        }));
        let c = b.build()?;
        assert_eq!(c.initial()[q.0], 0.);
        assert_eq!(cold_seed(&c)[q.0], hint);
        let x = c.dc(0., &Backend::Auto)?;
        assert!((x[q.0] - hint.signum() * 0.957504024).abs() < 1e-8);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    }
    Ok(())
}

#[test]
fn cold_block_newton_limits_diode_trials_before_sampling() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let other = b.node("other");
    b.resistor(other, GROUND, 1e3);
    b.resistor(out, GROUND, 1e3);
    b.current(GROUND, out, Source::Dc(5e-3));
    b.diode(out, GROUND, 1e-14, 0.026);
    // Observe even the rejected line-search samples. The raw tangent
    // predicts 5 V and the block's 1 V trust radius still permits 500 A.
    b.device(Box::new(Polynomial {
        node: [out],
        law: |v| {
            assert!(v < 0.8, "sampled {v} V across a 5 mA clamp");
            (0., 0.)
        },
    }));
    let c = b.build()?;
    assert_eq!(c.dc_blocks()?.len(), 2);
    let x = c.dc(0., &Backend::Auto)?;
    assert!((0.65..0.73).contains(&x[out.0]));
    assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn nodeset_diode_clamps_limit_first_bias_and_release_to_clean_kcl() -> Result<()> {
    // The second diode pulls the common node down, exposing the first.
    let network = "Vdd dd 0 5
R1 dd a 2k
D1 a b 1e-14 0.026
D2 b 0 1e-14 0.026
R2 b 0 20k
Rweak dd weak 1e12
D3 0 dd 1e-14 0.026";
    let reference = crate::parse_netlist(network)?.dc(0., &Backend::Auto)?;
    let mut bits = None;
    for workers in [1, 20] {
        let c = crate::parse_netlist(&format!(".nodeset V(a)=80 v(b)=80 V(weak)=1\n{network}"))?;
        c.set_osdi_workers(workers);
        let seed = cold_seed(&c);
        let [a, b, dd, weak] = ["a", "b", "dd", "weak"].map(|s| c.node(s).unwrap().0);
        assert_eq!(seed[dd], 5.);
        assert_eq!(seed[weak], 1.);
        for drop in [seed[a] - seed[b], seed[b]] {
            assert!(drop > 0. && drop < 0.8, "{drop}");
        }
        let x = c.dc(0., &Backend::Auto)?;
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        // Even 1 pS of leftover continuation conductance would halve this.
        assert!((x[weak] - 5.).abs() < 1e-10);
        for (actual, expected) in x.iter().zip(&reference) {
            assert!((actual - expected).abs() < 1e-9);
        }
        let actual = x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits.get_or_insert_with(|| actual.clone()), &actual);
    }
    Ok(())
}

#[test]
fn nodeset_selects_both_builtin_bsim4_sram_states() -> Result<()> {
    for (low, high) in [("q", "qb"), ("qb", "q")] {
        let cards = format!(
            "* 6T SRAM cell in hold
VDD vdd 0 1.8
VWL wl 0 0
VBL bl 0 1.8
VBLB blb 0 1.8
MPL q qb vdd vdd pm w=0.4u l=0.15u
MNL q qb 0 0 nm w=0.8u l=0.15u
MPR qb q vdd vdd pm w=0.4u l=0.15u
MNR qb q 0 0 nm w=0.8u l=0.15u
MAL bl wl q 0 nm w=0.5u l=0.15u
MAR blb wl qb 0 nm w=0.5u l=0.15u
.model nm nmos level=54 vth0=.5  k1=.53 k2=-.0186
.model pm pmos level=54 vth0=-.5 k1=.53 k2=-.0186
.nodeset v({low})=0 v({high})=1.8
.op
.end"
        );
        let solve = |workers| -> Result<_> {
            let mut c = crate::parse_netlist(&cards)?;
            c.set_osdi_workers(workers);
            let x = c.operating_point(None, None, &Backend::Auto)?;
            assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
            let lo = x[c.node(low).unwrap().0];
            let hi = x[c.node(high).unwrap().0];
            let idd = x[c.branch("vdd").unwrap().0];
            // ngspice-47 reference for #1440. Both nodes move off the hinted rails.
            assert!((lo - 1.101_840_78e-9).abs() < 1e-15, "{low} = {lo:e}");
            assert!(
                (hi - 1.799_999_989_694_085).abs() < 1e-14,
                "{high} = {hi:e}"
            );
            assert!((idd + 5.400_059_63e-12).abs() < 1e-18, "i(vdd) = {idd:e}");
            Ok(x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
        };
        assert_eq!(solve(1)?, solve(4)?);
    }
    Ok(())
}

#[test]
fn off_bsim4_stack_with_noise_access_nodes_reaches_the_clean_bias() -> Result<()> {
    for mode in [0, 1, 2] {
        let c = crate::parse_netlist(&format!(
            "Vdd y 0 1.8
             M1 y 0 m 0 nch w=1u l=0.15u
             M2 m 0 0 0 nch w=1u l=0.15u
             .model nch nmos(level=54 vth0=0.45 tnoimod={mode})"
        ))?;
        let x = c.dc(0., &Backend::Auto)?;
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        // ngspice-47 reference. Changing the thermal noise model must
        // preserve the off-state divider bias with the default GMIN.
        let mid = x[c.node("m").unwrap().0];
        assert!((mid - 1.884383e-3).abs() < 1e-9, "mode={mode} m={mid}");
    }
    Ok(())
}

#[test]
fn nodeset_survives_an_unrelated_builtin_bsim4_device() -> Result<()> {
    let c = crate::parse_netlist(
        "VDD vdd 0 1.8
MP1 q b vdd vdd p1 w=2u l=0.5u
MN1 q b 0 0 n1 w=1u l=0.5u
MP2 b q vdd vdd p1 w=2u l=0.5u
MN2 b q 0 0 n1 w=1u l=0.5u
.model n1 nmos level=1 vto=0.45 kp=200u lambda=0.05
.model p1 pmos level=1 vto=-0.45 kp=100u lambda=0.05
.nodeset v(q)=1.8 v(b)=0
M9 vdd vdd z 0 nm w=1u l=1u
R9 z 0 10k
.model nm nmos level=54",
    )?;
    let x = c.dc(0., &Backend::Auto)?;
    assert!((x[c.node("q").unwrap().0] - 1.799_999_996_648_148).abs() < 1e-14);
    assert!((x[c.node("b").unwrap().0] - 3.351_851_84e-9).abs() < 1e-15);
    Ok(())
}

#[test]
fn nodeset_selects_alternating_cmos_latches_without_reseeding_warm_solves() -> Result<()> {
    use crate::MosType::{Nmos, Pmos};
    use std::fmt::Write;

    let mut cards = String::from("CMOS latch bank\n.param hi=1.1\nVdd 0 dd -1.2\n");
    for i in 0..64 {
        let (high, low) = if i == 0 {
            ("50", "-50")
        } else {
            ("{hi}", "0.1")
        };
        let (q, qb) = if i % 2 == 0 { (high, low) } else { (low, high) };
        writeln!(cards, ".nodeset V(q{i})={q} V(qb{i})={qb}").unwrap();
    }
    let deck = crate::parse_spice_str(&cards, None)?;
    let mut bits = None;
    for workers in [1, 20] {
        // Only the independent supply is in the deck. Bind the hints after
        // the front end adds the MOS devices and their terminals.
        let mut b = unsafe { deck.circuit_builder()? };
        let dd = b.node("dd");
        let mut cells = Vec::new();
        for i in 0..64 {
            let q = b.node(&format!("q{i}"));
            let qb = b.node(&format!("qb{i}"));
            cells.push(if i % 2 == 0 { (q, qb) } else { (qb, q) });
            for (d, g) in [(q, qb), (qb, q)] {
                b.mos1(Mos1::new(Nmos, d, g, GROUND, GROUND));
                b.mos1(Mos1::new(Pmos, d, g, dd, dd));
            }
        }
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        let seed = cold_seed(&c);
        assert_eq!(seed[dd.0], 1.2);
        for &(hi, lo) in &cells {
            assert!(seed[hi.0] - seed[dd.0] < 0.8 && -seed[lo.0] < 0.8);
        }
        let (hi, lo) = cells[1];
        assert_eq!((seed[hi.0], seed[lo.0]), (1.1, 0.1));
        let x = c.operating_point(None, None, &Backend::Sparse)?;
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        let mut opposite = x.clone();
        for &(hi, lo) in &cells {
            assert!((x[hi.0] - 1.2).abs() < 1e-6 && x[lo.0].abs() < 1e-6);
            opposite.swap(hi.0, lo.0);
        }
        let warm = c.operating_point(Some(&opposite), None, &Backend::Sparse)?;
        assert!(warm
            .iter()
            .zip(&opposite)
            .all(|(a, b)| (a - b).abs() < 1e-10));
        let actual = x
            .iter()
            .chain(&warm)
            .map(|v| v.to_bits())
            .collect::<Vec<_>>();
        assert_eq!(bits.get_or_insert_with(|| actual.clone()), &actual);
    }
    Ok(())
}

#[test]
fn smooth_warm_sweep_uses_one_unlimited_native_check() -> Result<()> {
    let mut b = probe_builder()?;
    let p = b.node("out");
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), 1.)],
        &[p, GROUND],
        27.,
    )?;
    b.diode(p, GROUND, 1e-15, 0.025);
    b.named_current("bias", GROUND, p, Source::Dc(0.), Default::default())?;
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let mut c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let start = c.operating_point(None, Some(("bias", 0.6e-3)), &Backend::Sparse)?;
        let before = c.newton_timing();
        let target = 0.601e-3;
        let x = c.operating_point_at_with_prev_bias(
            0.,
            Some(&start),
            Some(("bias", target)),
            Some(0.6e-3),
            &Backend::Sparse,
        )?;
        let after = c.newton_timing();
        let stats = c.dc_stats();
        assert_eq!(stats.stage, 0);
        assert!((1..=20).contains(&stats.iterations));
        assert_eq!(after.osdi_residual_evals - before.osdi_residual_evals, 1);
        let terms = DcTerms {
            swept: Some(c.sweep_source("bias")?.swept(target)?),
            ..DcTerms::CLEAN
        };
        assert!(c.dc_balanced(0., &x, terms)?);
        let cold = c.operating_point(None, Some(("bias", target)), &Backend::Sparse)?;
        assert!((x[p.0] - cold[p.0]).abs() <= 1e-9);
        Ok(x[p.0].to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn warm_sweep_uses_only_distinct_representable_interior_biases() {
    let tiny = f64::from_bits(1);
    for sign in [1., -1.] {
        let start = sign * tiny;
        assert_eq!(interior_biases(start, -0.).count(), 0);
        assert_eq!(interior_biases(-0., start).count(), 0);
        assert_eq!(
            interior_biases(2. * start, -0.).collect::<Vec<_>>(),
            [start]
        );
        let high = sign * f64::MAX;
        assert_eq!(
            interior_biases(high, -high).collect::<Vec<_>>(),
            [high / 2., 0., -high / 2.]
        );
    }
}

#[test]
fn warm_sweep_bisects_a_step_across_a_resistance_knee_before_cold_init() -> Result<()> {
    // The full step cycles between 1 and 0.25 V. The table's slope
    // changes abruptly at 0.5 V, which the subdivided path reaches exactly.
    let mut b = CircuitBuilder::new();
    let p = b.node("out");
    b.device(Box::new(crate::TabulatedPassive::resistor(
        [p, GROUND],
        300.,
        &[0.5, 0.75],
        &[300.],
        &[1., 0.25],
    )?));
    b.named_current_scaled("bias", GROUND, p, Source::Dc(0.), Default::default(), 2.)?;
    let mut c = b.build()?;
    assert!(c.can_predict_dc());
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let points = c.dc_sweep_values("bias", &[-0.5, 0.5], &Backend::Auto)?;
        let stats = c.dc_stats();
        assert_eq!(stats.steps.sources, 4);
        assert_eq!(stats.stage, 2);
        assert!(stats.portfolio_index.is_none());
        assert_eq!(points[1].x[p.0].to_bits(), 0.625_f64.to_bits());

        // A larger jump cycles even on the fourth substep. The standard
        // watchdog must resume from -7 V, not the last trial or cold zero.
        let start = c.operating_point(None, Some(("bias", -3.5)), &Backend::Auto)?;
        c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
        let x = c.operating_point_at_with_prev_bias(
            0.,
            Some(&start),
            Some(("bias", 0.5)),
            Some(-3.5),
            &Backend::Auto,
        )?;
        let trace = c
            .workspace
            .lock()
            .unwrap()
            .newton_scratch
            .dc_trace
            .take()
            .unwrap();
        // Two 20-iteration cycles separated by three two-iteration solves.
        for step in [0, 20, 20 + 6 + 20] {
            assert_eq!(trace[step][p.0], (-7_f64).to_bits());
        }
        assert_eq!(c.dc_stats().stage, 0);
        assert_eq!(x[p.0].to_bits(), points[1].x[p.0].to_bits());
    }
    Ok(())
}

#[test]
fn warm_sweep_bounds_later_tangents_before_a_turning_point() -> Result<()> {
    // This continuous PWL one-port has stable zero-current roots at 2 and
    // 3.5 V. From 0 V the first bounded step reaches 1 V, where the tangent
    // still points to 3.5 V, past the current maximum at 2.25 V.
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.device(Box::new(Polynomial {
        node: [p],
        law: |v| {
            if v < 1.5 {
                (v - 3.5, 1.)
            } else if v < 2.25 {
                (4. * (v - 2.), 4.)
            } else if v < 3. {
                (1. - 2. * (v - 2.25), -2.)
            } else {
                (v - 3.5, 1.)
            }
        },
    }));
    b.named_current("drive", GROUND, p, Source::Dc(0.), Default::default())?;
    let c = b.build()?;
    assert!(!c.can_predict_dc());
    // Drive past the maximum and return to zero on the upper branch.
    let values = [-3.5, -0., 4., 0.];
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let points = c.dc_sweep_values("drive", &values, &Backend::Sparse)?;
        for ((point, bias), voltage) in points.iter().zip(values).zip([0., 2., 7.5, 3.5]) {
            assert_eq!(point.value.to_bits(), bias.to_bits());
            assert_eq!(point.x[p.0].to_bits(), f64::to_bits(voltage));
        }

        // From -18.5 V the direct pass runs out of its 20 iterations.
        // The last quarter-step again needs the bound after iteration zero.
        let points = c.dc_sweep_values("drive", &[-22., -0.], &Backend::Sparse)?;
        assert_eq!(c.dc_stats().steps.sources, 4);
        assert_eq!(points[1].value.to_bits(), (-0_f64).to_bits());
        assert_eq!(points[1].x[p.0].to_bits(), 2_f64.to_bits());
    }
    Ok(())
}

#[test]
fn hysteretic_latch_sweep_tracks_both_branches_bit_exactly() -> Result<()> {
    // Regenerative feedback between the two knees gives two stable
    // equilibria at zero input. The nodeset favors only the low one.
    let mut b = CircuitBuilder::new();
    let q = b.node("q");
    b.nodeset("q", -1.);
    b.device(Box::new(Polynomial {
        node: [q],
        law: |v| {
            if v < -0.5 {
                (v + 1., 1.)
            } else if v > 0.5 {
                (v - 1., 1.)
            } else {
                (-v, -1.)
            }
        },
    }));
    b.named_current("drive", GROUND, q, Source::Dc(0.), Default::default())?;
    let c = b.build()?;
    assert!(!c.can_predict_dc());
    let values = [-2., -0., 0.25, 2., 0., -0., -0.25, -2., 0.];
    let expected = [-3., -1., -0.75, 3., 1., 1., 0.75, -3., -1.];
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let points = c.dc_sweep_values("drive", &values, &Backend::Sparse)?;
        for ((point, bias), voltage) in points.iter().zip(values).zip(expected) {
            assert_eq!(point.value.to_bits(), bias.to_bits());
            assert_eq!(point.x[q.0].to_bits(), f64::to_bits(voltage));
        }
    }
    Ok(())
}

#[test]
fn failed_warm_sweep_restores_the_native_entry_image() -> Result<()> {
    let mut b = probe_builder()?;
    let p = b.node("p");
    // Beyond 1 V this probe adds 10 mA. No root exists in the gap,
    // even though the first three subdivision points are reachable.
    b.add_osdi_instance(
        "control_probe",
        &[],
        &[],
        &[("size".into(), -1.)],
        &[p, GROUND],
        27.,
    )?;
    b.named_current("bias", GROUND, p, Source::Dc(0.), Default::default())?;
    let mut c = b.build()?;
    let guess = c.operating_point(None, Some(("bias", -0.)), &Backend::Auto)?;
    let terms = DcTerms {
        swept: Some(c.sweep_source("bias")?.swept(1.2e-3)?),
        ..DcTerms::CLEAN
    };
    let stop = AtomicBool::new(false);
    let entry = c.sweep_snapshot().unwrap();
    let path = DcSearch::with_history(&c, 0., &Backend::Auto, terms, &stop, Some(entry.clone()));
    assert!(path.sweep_newton(&guess, Some(-0.))?.is_none());
    let after = c.sweep_snapshot().unwrap();
    assert_eq!(after[0].1.epoch(), entry[0].1.epoch());
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    assert_eq!(bits(after[0].1.prev_solve()), bits(entry[0].1.prev_solve()));
    assert_eq!(
        bits(after[0].1.state_values()),
        bits(entry[0].1.state_values())
    );
    Ok(())
}

#[test]
fn dc_source_scaling_precedes_float_range_checks() -> Result<()> {
    for (literal, expected) in [("1e-324T", 1e-312_f64), ("1e310m", 1e307), ("-0.0T", -0.0)] {
        let c = crate::parse_netlist(&format!("V1 out 0 {literal}"))?;
        assert_eq!(c.core.sources[0].2.value(0.).to_bits(), expected.to_bits());
    }
    Ok(())
}

#[test]
fn bjt_multiplier_with_extracted_base_resistance() -> Result<()> {
    // Use the circuit after the base pin has been split from its driver.
    let solve = |param: &str, num_workers| -> Result<f64> {
        let mut c = crate::parse_netlist(&format!(
            "Vcc col 0 2\nVb base 0 0.7\nRwire base pin 10\nQ1 col pin 0 qmod {param}\n.model qmod npn (is=1e-16 bf=100)"
        ))?;
        let branch = c.branch("vcc").unwrap();
        let backend = Backend::Schur {
            border: vec![c.node("pin").unwrap().0],
            num_workers,
        };
        Ok(c.operating_point(None, None, &backend)?[branch.0])
    };
    let reference = solve("area=2", 1)?;
    assert!(
        (reference + 0.00011335620303984007).abs() < 1e-10,
        "{reference}"
    );
    let current = solve("m=2", 1)?;
    // In ngspice-47, m=2 doubles junction GMIN and draws 3.326 pA more than area=2.
    assert!((current - reference + 3.326e-12).abs() < 1e-14);
    assert_eq!(current.to_bits(), solve("m=2", 20)?.to_bits());
    Ok(())
}

#[test]
fn gmin_homotopy_cuts_back_at_a_singular_decade_and_releases_cleanly() -> Result<()> {
    let run = |workers| -> Result<_> {
        // The 1 S anchor is +2 V. The clean root at -18 V is outside the
        // endpoint probe's reach, and the first decade cancels the tangent.
        let c = one_port(|v| (-0.1 * (v + 18.), -0.1))?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let mut path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
        let root = path.gmin(&[-0.], 1.)?;
        assert!(path.steps.cutbacks > 0 && path.steps.gmin > 0);
        assert_eq!(root[0].to_bits(), (-18.0_f64).to_bits());
        assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
        let trace = c
            .workspace
            .lock()
            .unwrap()
            .newton_scratch
            .dc_trace
            .take()
            .unwrap();
        assert_eq!(trace[0][0], (-0.0_f64).to_bits());
        Ok((path.steps, trace))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn gmin_restarts_after_a_singular_anchor() -> Result<()> {
    let run = |workers| -> Result<_> {
        let c = one_port(|v| (0.25 - v, -1.))?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let mut path = search(&c, &stop);
        // At 1 S the shunt cancels the entire tangent, leaving a constant
        // residual. A second anchor must solve from the original seed.
        assert!(path.gmin(&[-0.], 1.).is_err());
        let root = path.gmin(&[-0.], 2.)?;
        assert_eq!(root, [0.25]);
        assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
        Ok(root[0].to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn shunted_source_ramp_clips_the_last_negative_bias_step() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.device(Box::new(Polynomial {
            node: [p],
            law: |v| (0.5 * v, 0.5),
        }));
        b.current(p, GROUND, Source::Dc(0.25));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let mut path = search(&c, &stop);
        // The ramp visits 3/8 and 7/8 before clipping the last step to 1/8.
        let shunted = path.sources(&[-0.], 0.375, 0.5)?;
        assert_eq!(path.steps.sources, 3);
        assert_eq!(shunted, [-0.25]);
        let root = path.reduce_gmin(shunted, 0.5, DcTerms::CLEAN)?;
        assert_eq!(root, [-0.5]);
        assert!(c.dc_balanced(0., &root, DcTerms::CLEAN)?);
        Ok(root[0].to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn pta_retries_a_singular_first_step_with_physical_storage() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.capacitor(p, GROUND, 0.5);
        b.device(Box::new(Polynomial {
            node: [p],
            law: |v| (v.powi(3) - 0.5 * v - 0.1, 3. * v * v - 0.5),
        }));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let path = search(&c, &stop);
        // J_F + C/h vanishes at h = 1. Retrying at h/4 must follow
        // the positive branch, just as if started there directly.
        assert!(path.rosenbrock_step(&[-0.], &[0.1], 1.).is_err());
        let root = path.pta(&[-0.], 1.)?;
        assert!(root[0] > 0.7 && c.dc_balanced(0., &root, DcTerms::CLEAN)?);
        assert_eq!(root[0].to_bits(), path.pta(&[-0.], 0.25)?[0].to_bits());
        Ok(root[0].to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn pta_preserves_balanced_negative_zero_after_a_stall() -> Result<()> {
    for workers in [1, 20] {
        // Outside the knee, a flat residual cannot improve at any step size.
        let c = one_port(|v| if v >= 1. { (1., 0.) } else { (v, 1.) })?;
        c.set_osdi_workers(workers);
        let stop = AtomicBool::new(false);
        let path = search(&c, &stop);
        let error = path.pta(&[2.], 1e-15).unwrap_err();
        assert!(error
            .to_string()
            .contains("pseudo-time continuation stalled"));
        let root = path.pta(&[-0.], 1e-15)?;
        assert_eq!(root[0].to_bits(), (-0.0_f64).to_bits());
    }
    Ok(())
}

#[test]
fn scaled_warm_start_matches_explicit_sweep_through_negative_zero() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("out");
        b.device(Box::new(crate::TabulatedPassive::resistor(
            [p, GROUND],
            300.,
            &[0.5, 0.75],
            &[300.],
            &[1., 0.25],
        )?));
        b.current(GROUND, p, Source::Dc(1.));
        b.named_current_scaled("drive", p, GROUND, Source::Dc(0.), Default::default(), 4.)?;
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        // Net drive rises from -1 to 1 A. The direct probe cycles across
        // the knee. Quarter steps reach it at 0.5 A before the final solve.
        let biases = [0.5, -0.0];
        let points = c.dc_sweep_values("drive", &biases, &Backend::Sparse)?;
        assert_eq!(points.len(), 2);
        assert_eq!(c.dc_stats().stage, 2);
        assert_eq!(c.dc_stats().steps.sources, 4);
        assert_eq!(points[0].x[p.0], -1.);
        assert_eq!(points[1].x[p.0], 0.625);
        assert_eq!(points[1].value.to_bits(), (-0.0_f64).to_bits());

        // The caller supplies both coordinates in declared source units.
        let x = c.operating_point_at_with_prev_bias(
            0.,
            Some(&points[0].x),
            Some(("drive", biases[1])),
            Some(biases[0]),
            &Backend::Sparse,
        )?;
        assert_eq!(c.dc_stats().stage, 2);
        assert_eq!(c.dc_stats().steps.sources, 4);
        assert_eq!(x[p.0].to_bits(), points[1].x[p.0].to_bits());
        Ok(points
            .into_iter()
            .flat_map(|point| point.x)
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn homotopy_releases_shunt_at_negative_swept_current() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let p = b.node("bias");
        b.device(Box::new(Polynomial {
            node: [p],
            law: |v| {
                let u = (-v - 0.45).max(0.);
                (-1e-3 * u * u, 2e-3 * u)
            },
        }));
        b.named_current("drive", GROUND, p, Source::Dc(-10e-6), Default::default())?;
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        // The zero-bias tangent is singular. Only the full swept current
        // gives 0.2 V of overdrive after the temporary shunt is removed.
        let terms = DcTerms {
            swept: Some(c.sweep_source("drive")?.swept(-40e-6)?),
            ..DcTerms::CLEAN
        };
        let stop = AtomicBool::new(false);
        let mut path = DcSearch::new(&c, 0., &Backend::Sparse, terms, &stop);
        assert!(path.newton(&[-0.], terms).is_err());
        let root = path.lane(&[-0.], 6, false)?;
        assert!(path.steps.sources > 0 && path.steps.gmin > 0);
        assert!(c.dc_balanced(0., &root, terms)?);
        assert!(!c.dc_balanced(0., &root, DcTerms::CLEAN)?);
        let op = c.operating_point(None, Some(("drive", -40e-6)), &Backend::Sparse)?;
        for x in [&root, &op] {
            assert!((x[p.0] + 0.65).abs() < 1e-12);
        }
        Ok([root[p.0].to_bits(), op[p.0].to_bits()])
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn operating_point_rejects_switch_cycle_and_recovers_at_stable_bias() -> Result<()> {
    let run = |workers| -> Result<_> {
        // At 1 mA the off state gives 1 V and turns the switch on.
        // The on state gives 0.1 V and immediately turns it off again.
        let mut c = crate::parse_netlist("I1 0 out 1m\nS1 out 0 out 0 100 1000 0.5 0.1")?;
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap().0;
        let err = c.operating_point(None, None, &Backend::Sparse).unwrap_err();
        assert_eq!(err, error("DC operating point switch state did not settle"));
        let x = c.operating_point(None, Some(("i1", 10e-3)), &Backend::Sparse)?;
        assert!((x[out] - 1.).abs() < 1e-14);
        let err = c
            .operating_point(Some(&x), None, &Backend::Sparse)
            .unwrap_err();
        assert_eq!(err, error("DC operating point switch state did not settle"));
        Ok(x[out].to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn cold_start_restores_nodeset_branches_after_opposite_warm_roots() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        // Independent cubics give wide sparse levels and roots at -1, 0 and 1.
        for i in 0..2048 {
            let name = format!("q{i}");
            b.nodeset(&name, -0.8);
            let q = b.node(&name);
            if i == 0 {
                b.spice_ic(q, -0.0);
            }
            if i % 2 == 0 {
                b.nodeset(&name.to_uppercase(), 0.8);
            }
            b.device(Box::new(Polynomial {
                node: [q],
                law: |v| (v * (v * v - 1.), 3. * v * v - 1.),
            }));
        }
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        let seed = cold_seed(&c);
        assert_eq!(seed[0].to_bits(), (-0.0_f64).to_bits());
        let cold = c.operating_point(None, None, &Backend::Sparse)?;
        for (i, &v) in cold.iter().enumerate() {
            let expected = if i == 0 {
                0.
            } else if i % 2 == 0 {
                1.
            } else {
                -1.
            };
            assert!((v - expected).abs() < 1e-9, "row {i}: {v}");
        }
        // Only reverse the nonzero branches. The zero root is shared.
        let mut opposite = cold.clone();
        for v in &mut opposite[1..] {
            *v = -*v;
        }
        let warm = c.operating_point(Some(&opposite), None, &Backend::Sparse)?;
        let replay = c.operating_point(None, None, &Backend::Sparse)?;
        for x in [&cold, &warm, &replay] {
            assert!(c.dc_balanced(0., x, DcTerms::CLEAN)?);
        }
        let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits(&warm), bits(&opposite));
        assert_eq!(bits(&replay), bits(&cold));
        Ok((bits(&cold), bits(&warm)))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

// Eight metal layers with lateral and vertical resistors, grounded and
// coupling capacitances, three supply contacts and distributed MOS loads.
fn rc_mesh(nx: usize, ny: usize, taps: usize, current_fed: bool) -> CircuitBuilder {
    let mut b = CircuitBuilder::new();
    let rail = b.node("vdd");
    if current_fed {
        b.current(GROUND, rail, Source::Dc(5e-3));
    } else {
        b.voltage(rail, GROUND, Source::Dc(1.2));
    }
    let plane = nx * ny;
    let nodes: Vec<_> = (0..8 * plane).map(|_| b.private_node()).collect();
    for i in [0, nx - 1, plane - nx] {
        b.resistor(rail, nodes[i], 5.);
    }
    for (i, &v) in nodes.iter().enumerate() {
        let x = i % nx;
        let y = i / nx % ny;
        b.capacitor(v, GROUND, 2e-15);
        for (coord, stride, r) in [(x, 1, 1.3), (y, nx, 1.6), (i / plane, plane, 3.8)] {
            if coord > 0 {
                b.resistor(v, nodes[i - stride], r);
            }
        }
        if x > 0 && y > 0 {
            b.capacitor(v, nodes[i - nx - 1], 0.3e-15);
        }
    }
    for j in 0..64 {
        let x = (2 * (j % 8) + 1) * nx / 16;
        let y = (2 * (j / 8) + 1) * ny / 16;
        let mut v = nodes[7 * plane + y * nx + x];
        if j < taps {
            let tap = b.private_node();
            b.resistor(v, tap, 2.);
            b.capacitor(tap, GROUND, 0.5e-15);
            v = tap;
        }
        let mut m = Mos1::new(crate::MosType::Nmos, v, v, GROUND, GROUND);
        m.w = (1 + j % 4) as f64 * 1e-6;
        m.l = 0.18e-6;
        b.mos1(m);
    }
    b
}

fn mesh_residual(c: &Circuit, x: &[f64]) -> Result<f64> {
    let r = c.dc_residual(0., x)?;
    assert!(r.iter().all(|v| v.is_finite() && v.abs() < 1e-11));
    Ok(r.into_iter().map(f64::abs).fold(0., f64::max))
}

// Cascaded paths share the input and supply. Each extracted net joins
// two drain contacts and (except at the output) the next gate. Only the
// coupling capacitors cross between adjacent wires.
fn pex_inverters(count: usize, depth: usize, bias: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    b.rshunt = Some(1e12);
    let vdd = b.node("vdd");
    let input = b.node("input");
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    b.voltage(input, GROUND, Source::Dc(bias));
    let mut gate = input;
    let mut previous = [GROUND; 18];
    for i in 0..count {
        let wire: [_; 18] = std::array::from_fn(|j| b.node(&format!("w{i}_{j}")));
        b.mos1(Mos1::new(crate::MosType::Pmos, wire[0], gate, vdd, vdd));
        b.mos1(Mos1::new(
            crate::MosType::Nmos,
            wire[17],
            gate,
            GROUND,
            GROUND,
        ));
        for j in 1..18 {
            b.resistor(wire[j - 1], wire[j], 2. + ((i + j) % 7) as f64);
            if j % 2 == 0 {
                b.capacitor(wire[j], previous[j], 1e-15);
            }
        }
        b.resistor(wire[3], wire[8], 12.);
        b.current(wire[6], GROUND, Source::Dc(1e-9));
        gate = if (i + 1).is_multiple_of(depth) {
            input
        } else {
            wire[11]
        };
        previous = wire;
    }
    b.build()
}

fn pex_dc(c: &Circuit, backend: Backend) -> Result<(Vec<f64>, std::time::Duration)> {
    let run = |c: &Circuit, workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let start = Instant::now();
        let x = c.dc(0., &backend)?;
        let elapsed = start.elapsed();
        let residual = mesh_residual(c, &x)?;
        eprintln!(
            "{} rows {backend:?} {workers}T {elapsed:?} KCL {residual:e} iterations {} LU {:?}",
            x.len(),
            c.dc_stats().iterations,
            c.sparse_calls(),
        );
        assert!(residual < 1e-12);
        assert_eq!(c.dc_stats().stage, 0);
        let w = c.workspace.lock().unwrap();
        assert_eq!(
            w.sparse.sparse.iter().any(Option::is_some),
            backend == Backend::Sparse || !c.core.nodeset.is_empty()
        );
        Ok((x, elapsed))
    };
    let parallel = c.worker_clone()?;
    let (one, elapsed) = run(c, 1)?;
    let (four, _) = run(&parallel, 4)?;
    for (i, (a, b)) in one.iter().zip(four).enumerate() {
        assert_eq!(a.to_bits(), b.to_bits(), "{backend:?} row {i}");
    }
    Ok((one, elapsed))
}

fn compare_pex_dc(c: &Circuit) -> Result<Vec<f64>> {
    let reference = c.worker_clone()?;
    let (full, direct) = pex_dc(&reference, Backend::Sparse)?;
    // Absolute LU can lose a few pV to cancellation in the metal
    // drops. Polish only the independent full reference with physical
    // currents, outside the cold operating-point timing.
    let full = reference
        .refine_nonlinear_dc(
            0.,
            &full,
            &Backend::Sparse,
            DcTerms::CLEAN,
            &mut reference.workspace.lock().unwrap(),
            ResidualCheck::Strict,
        )?
        .expect("strict full Newton reference");
    let (one, reduced) = pex_dc(c, Backend::Auto)?;
    let peak = one
        .iter()
        .zip(full)
        .map(|(a, b)| (a - b).abs())
        .fold(0., f64::max);
    eprintln!(
        "maximum difference {peak:e}, 1T speedup {:.2}x",
        direct.as_secs_f64() / reduced.as_secs_f64()
    );
    assert!(peak <= 1e-12);
    Ok(one)
}

#[test]
fn dc_sparse_pex_matches_full_lu_and_worker_bits() -> Result<()> {
    compare_pex_dc(&pex_inverters(256, 4, 0.52)?)?;
    Ok(())
}

fn pex_latches() -> CircuitBuilder {
    let mut b = CircuitBuilder::new();
    let vdd = b.node("vdd");
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    // Four device pins and sixteen interior rows per cross-coupled pair.
    for i in 0..128 {
        let q = b.node(&format!("q{i}"));
        let qb = b.node(&format!("qb{i}"));
        for (d, feedback) in [(q, qb), (qb, q)] {
            let mut gate = feedback;
            for _ in 0..9 {
                let next = b.private_node();
                b.resistor(gate, next, 10.);
                b.capacitor(next, GROUND, 1e-15);
                gate = next;
            }
            b.mos1(Mos1::new(crate::MosType::Pmos, d, gate, vdd, vdd));
            b.mos1(Mos1::new(crate::MosType::Nmos, d, gate, GROUND, GROUND));
        }
    }
    b
}

#[test]
fn dc_mesh_rejects_small_grids_and_low_resistor_density() -> Result<()> {
    let small = rc_mesh(16, 31, 0, false).build()?;
    // RSHUNT grounds the added taps without counting toward the
    // minimum of one physical resistor per two rows.
    let mut sparse = pex_latches();
    sparse.rshunt = Some(1e12);
    for i in 0..2304 {
        let tap = sparse.node(&format!("cap{i}"));
        sparse.capacitor(tap, GROUND, 1e-15);
    }
    let stop = AtomicBool::new(false);
    for c in [small, sparse.build()?] {
        let path = search(&c, &stop);
        let guess = c.initial();
        assert!(!dc_local::eligible_amg(&path, &guess));
        assert!(dc_local::Mesh::new(&path, &guess).is_none());
    }
    Ok(())
}

#[test]
fn dc_sparse_pex_latch_nodeset() -> Result<()> {
    for (hint, expected) in [(None, 0.6), (Some(1.1), 1.2), (Some(0.1), 0.)] {
        let mut b = pex_latches();
        if let Some(v) = hint {
            for i in 0..128 {
                b.nodeset(&format!("q{i}"), v);
                b.nodeset(&format!("qb{i}"), 1.2 - v);
            }
        }
        let c = b.build()?;
        let stop = AtomicBool::new(false);
        assert_eq!(
            dc_local::Mesh::new(&search(&c, &stop), &c.initial()).is_some(),
            hint.is_none()
        );
        let x = compare_pex_dc(&c)?;
        for i in 0..128 {
            let q = x[c.node(&format!("q{i}")).unwrap().0];
            let qb = x[c.node(&format!("qb{i}")).unwrap().0];
            assert!((q - expected).abs() < 1e-8 && (qb - (1.2 - expected)).abs() < 1e-8);
        }
    }
    Ok(())
}

#[test]
fn dc_sparse_pex_floating_island() -> Result<()> {
    let mut b = pex_latches();
    // Rounding at the middle node leaves a tiny positive diagonal surplus.
    let [a, mid, z] = ["island_a", "island_b", "island_c"].map(|name| b.node(name));
    b.resistor(a, mid, 3e3);
    b.resistor(mid, z, 5e3);
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    assert!(dc_local::Mesh::new(&search(&c, &stop), &c.initial()).is_none());
    for backend in [Backend::Sparse, Backend::Auto] {
        for workers in [1, 4] {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            let err = c.dc(0., &backend).unwrap_err();
            assert!(
                err.to_string().contains("no DC path to ground at island"),
                "{err}"
            );
        }
    }
    Ok(())
}

#[test]
fn dc_mesh_expansion_restores_diagonals_and_clears_native_scratch() -> Result<()> {
    let mut b = CircuitBuilder::new();
    for _ in 0..2 {
        let p = b.private_node();
        b.diode(p, GROUND, 1e-14, 0.026);
    }
    let c = b.build()?;
    let mut w = c.workspace.lock().unwrap();
    w.stamp(&c, 0., &[0.; 2], Equation::Dc(DcTerms::CLEAN));
    let original = w.matrix.value_bits().collect::<Vec<_>>();
    let shift = 1e-3;
    w.newton_scratch.flow.r = (0..2).map(|i| w.matrix.get(i, i) + shift).collect();
    for (rows, step, pass) in [
        (&[0, 1][..], [1.; 2], true),
        (&[0, 1], [0.; 2], false),
        (&[0, 0, 1], [1.; 2], false),
        (&[0, 1, 0], [1.; 2], false),
    ] {
        w.newton_scratch.native_rows.push(f64::NAN);
        assert_eq!(
            dc_local::check_expansion(&mut w, &step, shift, rows.iter().copied()),
            pass
        );
        assert!(w.matrix.value_bits().eq(original.iter().copied()));
        assert!(w.newton_scratch.native_rows.is_empty());
    }
    Ok(())
}

#[test]
fn dc_sparse_pex_releases_damping_on_a_shunt_only_drain() -> Result<()> {
    let mut b = pex_latches();
    b.rshunt = Some(1e12);
    let weak = b.node("weak");
    let mut off = Mos1::new(crate::MosType::Nmos, weak, GROUND, GROUND, GROUND);
    off.isat = 0.;
    off.gmin = 0.;
    b.mos1(off);
    b.ic(weak, 1.);
    let c = b.build()?;
    assert_eq!(c.dc_residual(0., &cold_seed(&c))?[weak.0], 1e-12);
    let expected = compare_pex_dc(&c)?;
    assert!(expected[weak.0].abs() < 1e-12);

    // Start before cold_dc_seed sets VDD, with all channels at cutoff.
    // A shifted step leaves nearly 1 V on the drain at less than 1 pA.
    let stop = AtomicBool::new(false);
    for workers in [1, 4] {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let path = search(&c, &stop);
        let seed = c.initial();
        let mesh = dc_local::Mesh::new(&path, &seed).unwrap();
        let x = mesh.solve(&path, &seed)?;
        // Shifted retries add factors beyond one per step and the final check.
        let iterations = c.dc_stats().iterations as u64;
        assert!(iterations > 0);
        assert!(c.factorization_calls() > iterations + 1);
        assert_eq!(x[weak.0].to_bits(), expected[weak.0].to_bits());
    }

    // Isolate the weak row at an otherwise converged point. Its voltage
    // after a 1 mS shifted correction already passes the residual test.
    let mut trial = expected;
    trial[weak.0] = 1. - 1e-12 / (1e-3 + 1e-12);
    assert!(mesh_residual(&c, &trial)? < 1e-12);
    let mut path = search(&c, &stop);
    path.terms.cold_init = true;
    let mesh = dc_local::Mesh::new(&path, &trial).unwrap();
    assert!(mesh.solve(&path, &trial)?[weak.0].abs() < 1e-12);
    Ok(())
}

#[test]
fn dc_sparse_pex_cascade_converges_past_24_iterations() -> Result<()> {
    // 599 and 607 boundary rows. Bias the first gate near threshold
    // so downstream stages leave cutoff in sequence.
    for (depth, bias) in [(6, 0.44), (8, 0.47)] {
        let c = pex_inverters(210, depth, bias)?;
        let (x, _) = pex_dc(&c, Backend::Auto)?;
        assert!(c.dc_stats().iterations >= 24);
        assert!(x[c.node("w0_11").unwrap().0] > 1.19);
        let out = c.node(&format!("w{}_11", depth - 1)).unwrap();
        assert!(x[out.0].abs() < 1e-5);
    }
    Ok(())
}

#[test]
fn dc_sparse_pex_splits_a_wide_osdi_supply() -> Result<()> {
    let path = std::path::Path::new("offmos");
    let mut cache = DeckModelCache::default();
    cache.register_library(path, &CircuitBuilder::mock_osdi_library("offmos")?);
    for rshunt in [None, Some(1e6)] {
        let mut b = CircuitBuilder::new();
        b.rshunt = rshunt;
        cache.attach_registered(&mut b, path)?;
        let rail = b.node("rail");
        let hub = b.node("hub");
        b.voltage(rail, GROUND, Source::Dc(1.));
        b.resistor(rail, hub, 1.);
        for i in 0..520 {
            let mut tap = hub;
            for j in 0..5 {
                let next = b.node(&format!("run{i}_{j}"));
                b.resistor(tap, next, 10.);
                tap = next;
            }
            b.add_osdi_instance("offmos", &[], &[], &[], &[tap, rail, GROUND, GROUND], 27.)?;
        }
        let x = compare_pex_dc(&b.build()?)?;
        // At Vgs = 1 V the mock channel conducts. Work back from the
        // drain through each 10 ohm section, including its tap shunt.
        let shunt = rshunt.map_or(0., f64::recip);
        let mut g = 1e-10 + 1e-3 * (1. - 0.45);
        for _ in 0..5 {
            g = 1. / (10. + 1. / (g + shunt));
        }
        let expected = 1. / (1. + shunt + 520. * g);
        assert!(1. - x[hub.0] > 0.1);
        assert!((x[hub.0] - expected).abs() < 1e-12);
    }
    Ok(())
}

#[test]
#[ignore = "release 45k-row extracted CMOS operating point"]
fn large_pex_dc() -> Result<()> {
    compare_pex_dc(&pex_inverters(2500, 4, 0.52)?)?;
    Ok(())
}

#[test]
fn reduced_mesh_factor_and_expansion_match_at_zero_ulp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    // Keep the grid on the nonlinear boundary and eliminate its current feeds.
    for (i, tap) in dc_grid(&mut b, GROUND, 4096).into_iter().enumerate() {
        let feed = b.private_node();
        b.current(GROUND, feed, Source::Dc((1 + i % 7) as f64 * 1e-8));
        b.resistor(feed, tap, 10.);
        b.diode(tap, GROUND, 1e-14, 0.026);
    }
    let c = b.build()?;
    let stop = AtomicBool::new(false);
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let path = search(&c, &stop);
        let seed = c.initial();
        let mesh = dc_local::Mesh::new(&path, &seed).expect("eligible reduced mesh");
        let x = mesh.solve(&path, &seed)?;
        assert!(c.sparse_calls().0 > 0 && c.sparse_calls().1 > 0);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        let bits = x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        Ok((bits, c.dc_stats().iterations, c.sparse_calls()))
    };
    let expected = run(1)?;
    assert_eq!(run(4)?, expected);
    assert_eq!(run(8)?, expected);
    Ok(())
}

#[test]
fn dc_mesh_matches_full_newton() -> Result<()> {
    let c = rc_mesh(16, 32, 8, false).build()?;
    let x = c.dc(0., &Backend::Auto)?;
    mesh_residual(&c, &x)?;
    // Only the small LU was needed. No full-size sparse factors were cached.
    assert!(c
        .workspace
        .lock()
        .unwrap()
        .sparse
        .sparse
        .iter()
        .all(Option::is_none));
    let stop = AtomicBool::new(false);
    let full = c.dc_newton(0., &c.initial(), &Backend::Sparse, DcTerms::CLEAN, &stop)?;
    for (i, (&a, b)) in x.iter().zip(full).enumerate() {
        assert!((a - b).abs() < 1e-10, "row {i}: {a} versus {b}");
    }
    Ok(())
}

#[test]
fn dc_mesh_releases_cutoff_damping_and_rejects_a_floating_gate() -> Result<()> {
    let stop = AtomicBool::new(false);
    for floating in [false, true] {
        let mut b = rc_mesh(16, 32, 0, true);
        if floating {
            let gate = b.node("floating_gate");
            b.mos1(Mos1::new(
                crate::MosType::Nmos,
                GROUND,
                gate,
                GROUND,
                GROUND,
            ));
        }
        let c = b.build()?;
        let path = DcSearch::new(&c, 0., &Backend::Sparse, DcTerms::CLEAN, &stop);
        let seed = c.initial();
        let mesh = dc_local::Mesh::new(&path, &seed).expect("eligible DC mesh");
        let result = mesh.solve(&path, &seed);
        if floating {
            assert!(result.is_err());
        } else {
            mesh_residual(&c, &result?)?;
        }
    }
    Ok(())
}

#[test]
#[ignore = "large cold DC timing and bitwise reproducibility"]
fn large_rc_mesh_dc() -> Result<()> {
    use crate::profiling::{Stage, StageTimings};
    for (nx, ny, taps) in [(50, 50, 0), (70, 63, 32)] {
        let mut reference = None;
        for workers in [1, 4, 8, 20] {
            let c = rc_mesh(nx, ny, taps, false).build()?;
            c.set_osdi_workers(workers);
            let mut profile = StageTimings::default();
            let start = Instant::now();
            let x = profile.measure(|| c.dc(0., &Backend::Auto))?;
            let elapsed = start.elapsed();
            let residual = mesh_residual(&c, &x)?;
            let stats = c.dc_stats();
            eprintln!(
                "{} rows {workers}T {elapsed:?} KCL {residual:e} stage {} iterations {} \
                 LU {:?} factor {:?} refactor {:?} solve {:?}",
                x.len(),
                stats.stage,
                stats.iterations,
                c.sparse_calls(),
                profile.elapsed(Stage::Factor),
                profile.elapsed(Stage::Refactor),
                profile.elapsed(Stage::Solve),
            );
            let expected = reference.get_or_insert_with(|| x.clone());
            for (i, (&a, &b)) in x.iter().zip(expected.iter()).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "{workers}T row {i}");
            }
        }
    }
    Ok(())
}

#[test]
fn issue_1354_cold_osdi_ptc_after_portfolio_exhaustion() -> Result<()> {
    // A flat cutoff region defeats both the initial tangent and the
    // residual-decrease test. Limit ordinary iterations to expose the
    // fallback, including its unshunted final Newton solve.
    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let p = b.node("p");
    // A native limiter with tied pins exercises rollback without
    // introducing another conductance into this one-port characteristic.
    b.add_osdi_instance("limiter", &[], &[], &[], &[p, p], 27.)?;
    b.itl1 = Some(1);
    b.device(Box::new(Polynomial {
        node: [p],
        law: |x| if x < 4. { (-1e-3, 0.) } else { (x - 4.001, 1.) },
    }));
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let x = c.dc(0., &Backend::Auto)?;
        let stats = c.dc_stats();
        assert!(stats.candidates.iter().all(|l| l.attempts > 0));
        assert_eq!(stats.stage, 7);
        assert!(stats.portfolio_index.is_none());
        assert_eq!(x[p.0], 4.001);
        assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(4)?);
    let warm = c.dc_op(0., &c.initial(), &Backend::Auto).unwrap_err();
    assert!(
        matches!(warm, AmsError::ProtocolViolation(s) if s.starts_with("DC portfolio exhausted"))
    );
    Ok(())
}

#[test]
fn issue_1354_failed_ptc_preserves_error_and_native_history() -> Result<()> {
    for (model, name) in [("limiter", "limiter"), ("limit_history", "resistor")] {
        let mut b = CircuitBuilder::with_mock_model(model)?;
        let p = b.node("p");
        b.add_osdi_instance(name, &[], &[], &[], &[p, p], 27.)?;
        b.itl1 = Some(1);
        b.device(Box::new(Polynomial {
            node: [p],
            law: |_| (-1e-3, 0.),
        }));
        let c = b.build()?;
        // A warm attempt stops at the original portfolio boundary.
        // Recreate the normal history restore there. For replayable
        // limiters it restores state words but leaves voltage scratch.
        let control = c.worker_clone()?;
        let history = control.native_snapshot();
        let original = control
            .dc_op(0., &control.initial(), &Backend::Auto)
            .unwrap_err();
        control.native_restore(&history)?;
        let entry = control.sweep_snapshot().unwrap();
        let failure = c.dc(0., &Backend::Auto).unwrap_err();
        assert_eq!(failure.to_string(), original.to_string());
        assert!(matches!(failure, AmsError::ProtocolViolation(s)
            if s.starts_with("DC portfolio exhausted") && s.contains("Gmin stepping")));
        let after = c.sweep_snapshot().unwrap();
        assert_eq!(after[0].1.epoch(), entry[0].1.epoch());
        assert_eq!(after[0].1.prev_solve(), entry[0].1.prev_solve(), "{model}");
        assert_eq!(after[0].1.state_values(), entry[0].1.state_values());
    }
    Ok(())
}

#[test]
fn issue_1354_implicit_step_shunts_private_potentials() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let p = b.node("p");
    b.voltage(p, GROUND, Source::Dc(1.));
    b.add_osdi_instance("series", &[], &[], &[], &[p, GROUND], 27.)?;
    let internal = b.arenas[0].scatter().external_node(2).unwrap() as usize;
    let c = b.build()?;
    assert!(!c.core.gmin_nodes.contains(&Node(internal)));
    let stop = AtomicBool::new(false);
    let search = search(&c, &stop);
    let old = c.initial();
    let q = c.charges(&old)?;
    let h = 1e-10;
    let (trial, q1, _) = search.implicit_step(&old, &q, h)?;
    let (r, _) = search.sample(&trial)?;
    let shunt = 1e-12 * (trial[internal] - old[internal]) / h;
    assert!(shunt.abs() > 1e-10);
    assert!((r[internal] + (q1[internal] - q[internal]) / h + shunt).abs() < 1e-12);
    Ok(())
}

#[test]
fn bjt_collector_current_feedback_uses_forward_transport() -> Result<()> {
    for (reference, gain, series) in [
        (1e-3, 1000., false),
        (1e-4, 10., false),
        (5e-3, 1000., true),
    ] {
        for (model, sign) in [("npn", 1.), ("pnp", -1.)] {
            let (base, choke) = if series {
                ("drive", "L1 drive b 1")
            } else {
                ("b", "")
            };
            let parasitics = if series { "rb=15 re=1.2 rc=8" } else { "" };
            let mut c = crate::parse_netlist(&format!(
                "Vce rail 0 {}\nVs rail c 0\nF1 0 {base} Vs -{gain}\n{choke}\nIc 0 c {}\nQ1 c b 0 q\n.model q {model} (is=1e-16 bf=100 {parasitics})",
                sign * 3., sign * reference,
            ))?;
            c.enable_convergence_trace();
            let root = c.operating_point(None, None, &Backend::Auto)?;
            let trace = c.convergence_trace();
            assert_eq!(trace.attempts[0].stage, "newton");
            assert_eq!(trace.attempts[0].success, !series);
            let retry = trace.attempts.last().unwrap();
            assert_eq!(retry.stage, "bjt_feedback");
            assert!(retry.success);
            // Ic = Iref - Ib/gain. Add the series drops to intrinsic Vbe.
            let ic = reference / (1. + 1. / (100. * gain));
            let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
            let drop = if series {
                ic * (1.01 * 1.2 + 15. / 100.)
            } else {
                0.
            };
            let expected = vt * (ic / 1e-16_f64).ln() + drop;
            let base = sign * root[c.node("b").unwrap().0];
            assert!((base - expected).abs() < 1e-7, "{model} {base} {expected}");
            assert!(c.dc_stats().iterations < 200);
        }
    }
    Ok(())
}

fn assert_no_bjt_retry(c: &Circuit) {
    let trace = c.convergence_trace();
    assert!(
        trace.attempts.iter().all(|a| a.stage != "bjt_feedback"),
        "{trace:?}"
    );
}

#[test]
fn bjt_feedback_respects_explicit_seeds_even_above_the_reverse_floor() -> Result<()> {
    // The servo also has an unstable mathematical root. An explicit
    // request for its basin takes precedence over cold-start recovery.
    for hint in ["", ".nodeset v(b)=-1e9", ".ic v(b)=-1e9"] {
        let mut c = crate::parse_netlist(&format!(
            "Vce rail 0 3\nVs rail c 0\nF1 0 b Vs -1000\nIc 0 c 1m\nQ1 c b 0 q\n.model q npn (is=1e-16 bf=100)\n{hint}"
        ))?;
        c.enable_convergence_trace();
        let base = c.node("b").unwrap().0;
        let mut seed = c.initial();
        seed[base] = -1e9;
        let root = c.operating_point(hint.is_empty().then_some(&seed), None, &Backend::Auto)?;
        assert!(root[base] < -1e9);
        assert_no_bjt_retry(&c);
    }
    Ok(())
}

#[test]
fn bjt_feedback_preserves_both_schmitt_roots() -> Result<()> {
    // Efb drives the second base 4 V below the first collector. Either
    // transistor can take the tail current, leaving the other >1 V off.
    let deck = ".options reltol=1e-3 abstol=1e-15
Vdd d 0 10
Vin in 0 4
Vmid mid 0 8
Efb b in c1 mid 1
R1 d c1 2k
R2 d c2 2k
It e 0 2m
Q1 c1 in e q
Q2 c2 b e q
.model q npn (is=1e-16 bf=100)";
    for (hint, off_base, off_collector) in [(6., "b", "c2"), (10., "in", "c1")] {
        let mut hinted = crate::parse_netlist(&format!("{deck}\n.nodeset v(c1)={hint}"))?;
        hinted.enable_convergence_trace();
        let root = hinted.operating_point(None, None, &Backend::Auto)?;
        let v = |name| root[hinted.node(name).unwrap().0];
        assert!(v("e") - v(off_base) > 1. && v(off_collector) - v(off_base) > 1.);
        assert_eq!(hinted.dc_root_sign(&root)?, 1);
        assert_no_bjt_retry(&hinted);

        // Replay the selected root without the hint, both as an independent
        // search seed and as the previous point of a source sweep.
        let mut c = crate::parse_netlist(deck)?;
        c.enable_convergence_trace();
        for bias in [None, Some(("vin", 4.))] {
            let x = c.operating_point(Some(&root), bias, &Backend::Auto)?;
            assert!(x.iter().zip(&root).all(|(a, b)| (a - b).abs() < 1e-10));
            assert_no_bjt_retry(&c);
        }
    }
    Ok(())
}

#[test]
fn bjt_feedback_does_not_retry_normal_cutoff() -> Result<()> {
    // Keep both nodes in one block so only the reverse-voltage guard
    // protects this unseeded cold solution.
    for option in ["abstol=1e-15", "gmin=1e-9"] {
        let mut c = crate::parse_netlist(&format!(
            ".options reltol=1e-3 {option}\nI1 0 c 3m\nR1 c 0 1k\nR2 b 0 1k\nG1 b 0 c 0 1m\nQ1 c b 0 q\n.model q npn"
        ))?;
        assert_eq!(c.dc_blocks()?.len(), 1);
        c.enable_convergence_trace();
        let x = c.operating_point(None, None, &Backend::Auto)?;
        assert!((x[c.node("b").unwrap().0] + 3.).abs() < 1e-4);
        assert_no_bjt_retry(&c);
    }
    Ok(())
}

#[test]
fn rejected_bjt_feedback_restores_direct_device_history() -> Result<()> {
    for (model, name) in [("limiter", "limiter"), ("limit_history", "resistor")] {
        let mut b = CircuitBuilder::with_mock_model(model)?;
        let base = b.node("b");
        let collector = b.node("c");
        // The ideal supply forces even the retry back to excessive reverse
        // bias. The native load must retain its converged 0.2 V history.
        b.voltage(base, GROUND, Source::Dc(-20_000.));
        b.vcvs(collector, GROUND, base, GROUND, -1e-5);
        b.netlist_bjt(
            Bjt::new(
                crate::BjtType::Npn,
                [collector, base, GROUND, GROUND],
                crate::BjtModel::default(),
                300.15,
            )?,
            1.,
        )?;
        b.add_osdi_instance(name, &[], &[], &[], &[collector, GROUND], 27.)?;
        let mut c = b.build()?;
        c.enable_convergence_trace();
        let stop = AtomicBool::new(false);
        let terms = DcTerms {
            cold_init: true,
            ..DcTerms::CLEAN
        };
        let search = DcSearch::new(&c, 0., &Backend::Auto, terms, &stop);
        // Start at the forced voltage so the direct solve doesn't spend
        // its iteration budget walking the native trust radius.
        let mut seed = c.initial();
        seed[base.0] = -20_000.;
        let direct = search.newton(&seed, terms)?;
        let before = c.sweep_snapshot().unwrap();
        assert_ne!(
            before[0].1.epoch(),
            search.history.as_ref().unwrap()[0].1.epoch()
        );
        assert!(search.bjt_feedback(&seed, Some(&direct))?.is_none());
        assert_eq!(c.convergence_trace().attempts[0].stage, "bjt_feedback");
        let after = c.sweep_snapshot().unwrap();
        assert_eq!(after[0].1.epoch(), before[0].1.epoch());
        assert_eq!(after[0].1.prev_solve(), before[0].1.prev_solve());
        assert_eq!(after[0].1.state_values(), before[0].1.state_values());
    }
    Ok(())
}

#[test]
fn long_wire_needs_a_resolved_dc_return() -> Result<()> {
    let mut deck = String::new();
    for i in 0..1000 {
        deck.push_str(&format!("R{i} t{i} t{} 0.1\n", i + 1));
    }
    let floating = crate::parse_netlist(&deck)?;
    assert!(floating.dc(0., &Backend::Sparse).is_err());
    deck.push_str("V1 v 0 2\nRu v t0 10meg\nRd t1000 0 10meg");
    let c = crate::parse_netlist(&deck)?;
    let x = c.dc(0., &Backend::Sparse)?;
    let far = x[c.node("t1000").unwrap().0];
    assert!((far - 20e6 / (20e6 + 100.)).abs() < 1e-7, "{far}");
    Ok(())
}

// Measure the first numeric factors directly. A later Newton iteration can
// return to the static order and hide arbitrarily large pivoted fill.
fn check_dc_factor(
    a: &Matrix,
    rhs: &[f64],
    workers: usize,
    slots_per_row: usize,
) -> Result<Vec<f64>> {
    let mut f = Factorization::symbolic_sparse(a, workers, &Default::default())?;
    let lu = f.sparse_numeric().unwrap();
    let start = std::time::Instant::now();
    lu.factor(a)?;
    let elapsed = start.elapsed();
    let stats = lu.stats();
    let nnz = stats.nnz_l + stats.nnz_u + stats.nnz_off_block - a.dim();
    let mut x = rhs.to_vec();
    lu.solve(&mut x, &mut vec![0.; a.dim()]);
    let (eta, relative) = a.ldl_residual(&x, rhs, 1);
    eprintln!(
        "{workers}T n={} first LU={elapsed:?} nnz={nnz} eta={eta:e} relative={relative:e}",
        a.dim()
    );
    assert!(nnz <= slots_per_row * a.dim());
    assert!(eta <= crate::linear::BACKWARD_LIMIT && relative <= crate::linear::RELATIVE_LIMIT);
    Ok(x)
}

#[test]
fn issue_2354_inverter_ring_first_factor_and_dc_bits() -> Result<()> {
    use std::fmt::Write;
    for n in [2047, 2048] {
        let mut deck = String::from("CMOS inverter ring\nVd vd 0 1\n.model n nmos level=1 vto=0.3 kp=100u\n.model p pmos level=1 vto=-0.3 kp=50u\n");
        for i in 0..n {
            let j = (i + 1) % n;
            writeln!(deck, "MN{i} s{j} s{i} 0 0 n w=1u l=1u\nMP{i} s{j} s{i} vd vd p w=2u l=1u\nC{i} s{i} 0 1f").unwrap();
        }
        deck.push_str(".tran 1p 20p\n.end\n");
        let run = |workers| -> Result<_> {
            let c = crate::parse_spice_str(&deck, None)?
                .builtin_builder()?
                .build()?;
            c.set_osdi_workers(workers);
            let bias = c.dc(0., &Backend::Sparse)?;
            for i in 0..n {
                assert!((bias[c.node(&format!("s{i}")).unwrap().0] - 0.5).abs() < 1e-12);
            }
            assert!(c.dc_residual(0., &bias)?.iter().all(|v| v.abs() < 1e-12));
            // In saturation gm dominates gds. Exercise this pivot search
            // with a nonzero RHS even at the symmetric operating point.
            let (a, _) = c.jacobians(0., &bias)?;
            let rhs: Vec<_> = (0..a.dim()).map(|i| (i % 7) as f64 * 1e-6).collect();
            let x = check_dc_factor(&a, &rhs, workers, 12)?;
            Ok(bias
                .into_iter()
                .chain(x)
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        let serial = run(1)?;
        assert_eq!(serial, run(4)?);
        assert_eq!(serial, run(8)?);
    }
    Ok(())
}

#[test]
fn issue_2307_milliohm_mesh_first_factor_and_dc_bits() -> Result<()> {
    use std::fmt::Write;
    // Corner resistance of the unit grid from its separable Laplacian:
    // sum (phi(0,0) - phi(n-1,n-1))^2 / lambda over nonconstant
    // normalized cosine modes. At DC each series branch is a short.
    for (n, grid_r, r, kind) in [
        (20, 3.89226554090401, 0.001, "L"),
        (30, 4.408152874811061, 0.001, "L"),
        (30, 4.408152874811061, 0.001, "V"),
        (30, 4.408152874811061, 0.05, "L"),
        (30, 4.408152874811061, 0.1, "L"),
        (40, 4.774312176047022, 0.001, "L"),
    ] {
        let last = n - 1;
        let mut deck = String::from("* series mesh\nV1 s 0 1\nRs s a0_0 1m\n");
        let value = if kind == "L" { "0.15n" } else { "0" };
        for i in 0..n {
            for j in 0..n {
                for (d, x, y) in [('x', i + 1, j), ('y', i, j + 1)] {
                    if x < n && y < n {
                        let e = format!("{d}{i}_{j}");
                        writeln!(
                            deck,
                            "R{e} a{i}_{j} b{e} {r}\n{kind}{e} b{e} a{x}_{y} {value}"
                        )
                        .unwrap();
                    }
                }
            }
        }
        let load = format!("a{last}_{last}");
        writeln!(deck, "Rt {load} 0 1\n.op\n.end").unwrap();
        let run = |workers| -> Result<_> {
            let c = crate::parse_spice_str(&deck, None)?
                .builtin_builder()?
                .build()?;
            c.set_osdi_workers(workers);
            let bias = c.dc(0., &Backend::Auto)?;
            let source = c.branch("v1").unwrap().0;
            let (a, _) = c.jacobians(0., &bias)?;
            let mut rhs = vec![0.; a.dim()];
            rhs[source] = 1.;
            let x = check_dc_factor(&a, &rhs, workers, 20)?;
            // The 1 mΩ reproducer refines to the correctly rounded
            // 1000 / (1001 + grid_r) in both volts and amperes.
            if n == 30 && r == 0.001 {
                let exact = 0.9946209379152663;
                assert_eq!(bias[c.node(&load).unwrap().0], exact);
                assert_eq!(bias[source], -exact);
            }
            let current = 1. / (1.001 + grid_r * r);
            for z in [&bias, &x] {
                assert!(a.backward_error(z, &rhs) <= crate::linear::BACKWARD_LIMIT);
                assert!(c.dc_residual(0., z)?.iter().all(|v| v.abs() < 1e-9));
                assert!((z[c.node(&load).unwrap().0] - current).abs() < 1e-11);
                assert!((z[source] + current).abs() < 2e-10);
                // The two edges out of the drive corner split equally.
                for d in ['x', 'y'] {
                    let branch = c.branch(&format!("{kind}{d}0_0")).unwrap();
                    assert!((z[branch.0] - 0.5 * current).abs() < 2e-10);
                }
            }
            Ok(bias
                .into_iter()
                .chain(x)
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        let serial = run(1)?;
        assert_eq!(serial, run(4)?);
        assert_eq!(serial, run(8)?);
    }
    Ok(())
}

#[test]
fn series_kvl_rejects_a_resolvable_high_voltage_error() -> Result<()> {
    let mut b = CircuitBuilder::new();
    b.series_branch_mode = SeriesBranchMode::Dc;
    let a = b.node("a");
    let load = b.node("b");
    b.voltage(a, GROUND, Source::Dc(30e3));
    b.series_resistor(a, load, 1e-3, 300.);
    b.resistor(load, GROUND, 1e8);
    let c = b.build()?;
    let mut x = c.dc(0., &Backend::Auto)?;
    assert!(c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    x[load.0] = x[load.0].next_up().next_up();
    assert!(!c.dc_balanced(0., &x, DcTerms::CLEAN)?);
    Ok(())
}

#[test]
fn issue_2259_high_gain_diode_clamps() -> Result<()> {
    let comparator = "comparator: gain 1e5, 75 ohm output, clamp diodes to +/-5 V
vin in 0 0
vr p 0 0.5
e1 x 0 p in 1e5
ro x out 75
d1 out vp d
d2 vm out d
vp vp 0 5
vm vm 0 -5
.model d d is=1e-14
.op
.end";
    for sign in [1., -1.] {
        let run = |workers| -> Result<_> {
            let deck = comparator.replace("0.5", &format!("{}", sign * 0.5));
            let mut c = crate::parse_spice_str(&deck, None)?
                .builtin_builder()?
                .build()?;
            c.set_osdi_workers(workers);
            let x = c.operating_point(None, None, &Backend::Auto)?;
            let v = x[c.node("out").unwrap().0];
            assert!((v - sign * 6.00196).abs() < 2e-5, "{v}");
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        let serial = run(1)?;
        assert_eq!(serial, run(4)?);
        assert_eq!(serial, run(8)?);
    }
    Ok(())
}
