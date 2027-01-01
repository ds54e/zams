use super::*;

#[test]
fn lumped_boundary_strict_threshold_budget_and_interior() {
    let mut c = Matrix::new(11);
    for i in 0..11 {
        c.add(i, i, 1000.);
    }
    for i in 1..11 {
        let value = match i {
            7 => 1.,
            8 => 2.,
            _ => 1.5,
        };
        c.add(0, i, -value);
        c.add(i, 0, -value);
    }
    c.add(1, 8, -2.);
    c.add(8, 1, -2.);
    c.add(1, 10, -1.);
    c.add(10, 1, -1.);
    c.freeze();
    let (pairs, sums) = ReducedNewton::lump_boundary(&mut c, 10);
    assert_eq!(pairs.len(), 6);
    assert_eq!(sums[0], 9.);
    assert_eq!(c.get(0, 7), -1.); // exactly 1% cumulative
    assert_eq!(c.get(8, 1), -2.); // exactly 0.2% per pair
    assert_eq!(c.get(10, 1), -1.);
    assert_eq!(c.get(1, 10), -1.);
    assert_eq!(c.get(0, 0), 1000.);
    for (i, j, _) in pairs {
        assert_eq!(c.get(i as usize, j as usize), 0.);
        assert_eq!(c.get(j as usize, i as usize), 0.);
    }
}

#[test]
fn lumped_boundary_only_linear_stage_refines_from_zero() -> Result<()> {
    let mut b = CircuitBuilder::new();
    b.set_newton_tolerances(1e-11, 1e-14, 1e-13)?;
    let [p, q] = ["p", "q"].map(|name| b.node(name));
    for n in [p, q] {
        b.current(GROUND, n, Source::Dc(0.));
        b.resistor(n, GROUND, 1.);
        b.capacitor(n, GROUND, 1.);
    }
    let dust = 1. / 1024.;
    b.capacitor(p, q, dust);
    let mut c = b.build()?;
    c.reduced_newton = true;
    let (x, _) = c.reduced_stage(0., &[1e30; 2], 1., &[1., -1.])?.unwrap();
    let expected = 1. / (2. + 2. * dust);
    assert!((x[0] - expected).abs() < 1e-13);
    assert!((x[1] + expected).abs() < 1e-13);
    let w = c.workspace.lock().unwrap();
    let plan = w.reduced.as_ref().unwrap();
    assert!(plan.interior.is_empty());
    assert_eq!(plan.dropped_caps, [(0, 1, dust)]);
    assert_eq!(plan.stage.h.nnz(), 2);
    Ok(())
}

#[test]
fn lumped_boundary_exact_rhs_charge_chord_and_rank_retry() -> Result<()> {
    let mut trace = None;
    for workers in [1, 12, 20] {
        let mut b = CircuitBuilder::new();
        let [a, m, z] = ["a", "m", "z"].map(|n| b.node(n));
        b.set_newton_tolerances(1e-10, 1e-14, 1e-12)?;
        b.resistor(a, m, 2.);
        b.resistor(m, GROUND, 2.);
        b.resistor(z, GROUND, 4.);
        for n in [a, z] {
            b.current(GROUND, n, Source::Dc(0.));
            b.capacitor(n, GROUND, 1.);
        }
        let dust = 1. / 1024.;
        b.capacitor(a, z, dust);
        b.capacitor(a, m, dust);
        b.capacitor(m, GROUND, 1.);
        b.diode(z, GROUND, 1e-10, 0.026);
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        let zero = [0.; 3];
        let hist = [0.125, 0., -0.25];
        let (exact, _) = c.reduced_stage(0., &zero, 2., &hist)?.unwrap();
        {
            let mut w = c.workspace.lock().unwrap();
            let plan = w.reduced.take().unwrap();
            assert!(plan.dropped_caps.is_empty());
            assert_eq!(plan.stage.h.get(0, 1), -2. * dust);
        }
        c.reduced_newton = true;
        let (x, report) = c.reduced_stage(0., &zero, 2., &hist)?.unwrap();
        assert!(x.iter().zip(exact).all(|(a, b)| (a - b).abs() < 1e-12));
        let bits = x.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
        assert_eq!(&bits, trace.get_or_insert_with(|| bits.clone()));
        {
            let mut w = c.workspace.lock().unwrap();
            assert_eq!(
                report.balance.unwrap().builtin_charge,
                c.builtin_charge(0., &x, &mut w)?
            );
            let plan = w.reduced.as_mut().unwrap();
            assert_eq!(plan.dropped_caps, [(0, 1, dust)]);
            assert_eq!(plan.stage.h.nnz(), 2);
            assert_eq!(plan.values.len(), 2);
            assert_eq!(plan.factored.len(), 2);
            assert_eq!(plan.stage.h.get(1, 1), 0.25 + 2. * (1. + dust));
            assert_eq!(plan.boundary_couplings, 1);
            plan.values.copy_from_slice(&plan.factored);
            plan.delta.fill(0.);
            assert!(plan.chord_accurate(2., c.core.tolerances));
            assert_eq!(plan.chord_defect, [0., 0.]);
            plan.delta.fill(1e-4);
            assert!(!plan.chord_accurate(2., c.core.tolerances));
            assert_eq!(plan.chord_defect, [2. * dust * 1e-4; 2]);
            plan.delta[0] = 0.;
            assert!(!plan.chord_accurate(2., c.core.tolerances));
            assert_eq!(plan.chord_defect, [2. * dust * 1e-4, 0.]);
            // Make the perturbation screen inconclusive on this plan.
            plan.row_norms[0][0] = f64::INFINITY;
        }
        let (retried, _) = c.reduced_stage(0., &zero, 2., &hist)?.unwrap();
        assert_eq!(c.newton_timing().condense_fallbacks, 1);
        assert!(retried.iter().zip(x).all(|(a, b)| (a - b).abs() < 1e-12));
        assert!(c.workspace.lock().unwrap().reduced.is_none());
    }
    Ok(())
}

#[test]
fn lumped_boundary_checkpoint_after_exact_retry_matches_live_bits() -> Result<()> {
    use crate::{Config, Method, Simulator};
    let mut b = CircuitBuilder::new();
    let [a, z] = ["a", "z"].map(|n| b.node(n));
    let h = 2_f64.powi(-30);
    b.current(GROUND, a, Source::Pwl(vec![(0., 0.), (4. * h, 1.)]));
    b.current(GROUND, z, Source::Dc(0.));
    for n in [a, z] {
        b.resistor(n, GROUND, 1.);
        b.capacitor(n, GROUND, h);
    }
    let dust = h / 1024.;
    b.capacitor(a, z, dust);
    let config = Config {
        method: Method::BackwardEuler,
        adaptive: false,
        max_step: h,
        initial_step: h,
        reduced_newton: true,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    // The first transient step latches reduced_newton and builds the plan.
    sim.step(3. * h)?;
    {
        let mut w = sim.circuit.workspace.lock().unwrap();
        w.reduced.as_mut().unwrap().row_norms[0][0] = f64::INFINITY;
    }
    sim.step(3. * h)?;
    assert_eq!(sim.circuit.newton_timing().condense_fallbacks, 1);
    let checkpoint = sim.checkpoint(b"")?;
    let advance = |sim: &mut Simulator| -> Result<_> {
        sim.step(3. * h)?;
        let w = sim.circuit.workspace.lock().unwrap();
        assert_eq!(w.reduced.as_ref().unwrap().dropped_caps, [(0, 1, dust)]);
        Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
    };
    let live = advance(&mut sim)?;
    sim.resume(&checkpoint)?;
    assert_eq!(advance(&mut sim)?, live);
    Ok(())
}

#[test]
fn reduced_stage_one_restores_accepted_image_on_rank_failure() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let [p, mid] = ["p", "mid"].map(|n| b.node(n));
    b.resistor(p, mid, 1.);
    b.resistor(mid, GROUND, 1.);
    b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
    let mut c = b.build()?;
    c.reduced_newton = true;
    let image = c.native_snapshot();
    c.native_restore(&image)?;
    {
        let mut w = c.workspace.lock().unwrap();
        assert!(w.reduced_entry_image.is_some());
        assert!(w.prepare_reduced(&c));
        w.reduced.as_mut().unwrap().row_norms[0][0] = f64::INFINITY;
    }
    assert!(c.reduced_stage(0., &[0.; 2], 1., &[0.; 2])?.is_none());
    assert!(c.workspace.lock().unwrap().reduced_entry_image.is_none());
    assert_eq!(
        c.native_snapshot().unwrap()[0].1.epoch(),
        image.unwrap()[0].1.epoch()
    );
    Ok(())
}

#[test]
fn reduced_entry_rejects_intervening_limiter_writes_and_unpins_retry() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let [p, mid] = ["p", "mid"].map(|name| b.node(name));
    b.resistor(p, mid, 1.);
    b.resistor(mid, GROUND, 1.);
    b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
    let mut c = b.build()?;
    c.reduced_newton = true;
    let image = c.native_snapshot();
    c.native_restore(&image)?;
    assert_eq!(Arc::strong_count(image.as_ref().unwrap()), 3);
    c.restore_rejected_trial(&image)?;
    assert_eq!(Arc::strong_count(image.as_ref().unwrap()), 2);
    c.native_restore(&image)?;
    let epoch = {
        let mut w = c.workspace.lock().unwrap();
        assert!(w.prepare_reduced(&c));
        w.reduced.as_mut().unwrap().row_norms[0][0] = f64::INFINITY;
        let native = w.native.as_mut().unwrap();
        native.eval(1., &[0.125, 0.], EvalMode::SAMPLE, c.core.gmin, false)?;
        native.snapshots()[0].1.epoch()
    };
    assert_ne!(epoch, image.unwrap()[0].1.epoch());
    assert!(c.reduced_stage(1., &[0.; 2], 1., &[0.; 2])?.is_none());
    assert_eq!(c.native_snapshot().unwrap()[0].1.epoch(), epoch);
    Ok(())
}

#[test]
fn reduced_newton_damping_skips_passive_stamps_but_keeps_external_limiters() -> Result<()> {
    struct Limiter([Node; 1], f64);
    impl DeviceEval for Limiter {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, _: &EvalPoint<'_>, _: &mut LocalStamp) -> crate::EvalFlags {
            Default::default()
        }
        fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
            assert_eq!((old, new), (&[0.][..], &[0.01][..]));
            self.1
        }
    }
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 1e-12, 1.));
    let first = b.device(Box::new(Limiter([p], 0.25)));
    b.diode_with_capacitance(
        p,
        GROUND,
        1e-14,
        0.026,
        DiodeCapacitance::new(1e-12, 1., 0.5, 0.5, 0.)?,
    );
    b.tabulated_passive(
        crate::TabulatedPassive::resistor([p, GROUND], 300., &[-1., 1.], &[300.], &[1., 2.])?,
        None,
    );
    let last = b.device(Box::new(Limiter([p], f64::NAN)));
    let c = b.build()?;
    assert_eq!(c.core.damping_devices, [first, last]);
    let mut w = c.workspace.lock().unwrap();
    w.limited = false;
    assert_eq!(c.newton_damping(&[0.], &[0.01], &mut w, false), 0.25);
    assert!(w.limited);
    Ok(())
}

#[test]
fn reduced_newton_expansion_charge_and_rank_match_full_row_bits() -> Result<()> {
    for coupled in [false, true] {
        let mut b = CircuitBuilder::new();
        let [p, a, q, z] = ["p", "a", "q", "z"].map(|s| b.node(s));
        b.current(GROUND, a, Source::Dc(1e-4));
        b.resistor(a, p, 100.);
        b.resistor(p, z, 300.);
        b.resistor(q, GROUND, 200.);
        b.capacitor(p, a, 1e-12);
        b.capacitor(q, GROUND, 2e-12);
        if coupled {
            b.capacitor(p, q, 3e-12);
        }
        b.diode_with_capacitance(
            z,
            GROUND,
            1e-8,
            0.026,
            DiodeCapacitance::new(1e-12, 1., 0.5, 0.5, 0.)?,
        );
        b.resistor(z, GROUND, 50.);
        let c = b.build()?;
        let mut guess = c.initial();
        for k in [1e9, 1e9, 2e9, 1e9] {
            let history = [1e-6, 0., -2e-6, 0.];
            let (y, report) = c.reduced_stage(0., &guess, k, &history)?.unwrap();
            let mut w = c.workspace.lock().unwrap();
            let expected = c.builtin_charge(0., &y, &mut w)?;
            let actual = report.balance.unwrap().builtin_charge;
            assert!(actual
                .iter()
                .map(|v| v.to_bits())
                .eq(expected.into_iter().map(f64::to_bits)));
            let plan = w.reduced.as_mut().unwrap();
            assert_eq!(plan.fuse_charge, !coupled);
            assert_eq!(plan.interior, [p.0, q.0]);
            let map = plan.lu.factorization.sparse_numeric().unwrap().csr_to_csc();
            let threshold = crate::linear::schur_warning_threshold(y.len());
            for (i, &[g, c]) in plan.row_norms.iter().enumerate() {
                let norm = plan
                    .stage
                    .h
                    .row_slots(i)
                    .map(|s| {
                        let j = map[s];
                        let a = plan.factored[j];
                        if plan.chord {
                            plan.values[j].abs() + (plan.values[j] - a).abs() / threshold
                        } else {
                            a.abs()
                        }
                    })
                    .sum::<f64>();
                assert_eq!(plan.rank_scratch[i].to_bits(), (g + k * c + norm).to_bits());
            }
            guess = y;
        }
    }
    Ok(())
}

#[test]
fn reduced_newton_reuses_sparse_factor_after_balance_miss() -> Result<()> {
    // The first correction is 100 uV, within vntol, but leaves about
    // 1.93 nA of nonlinear diode current in the unlimited equation.
    for (reltol, abstol, expected) in [(1e-6, 3e-9, 1), (1e-2, 1e-12, 1), (1e-6, 1e-12, 2)] {
        let mut b = CircuitBuilder::new();
        b.set_newton_tolerances(reltol, abstol, 2e-4)?;
        let [a, mid] = ["a", "mid"].map(|name| b.node(name));
        b.current(GROUND, a, Source::Dc(1.5e-6));
        b.resistor(a, mid, 100.);
        b.resistor(mid, GROUND, 100.);
        b.diode(a, GROUND, 2.6e-4, 0.026);
        let c = b.build()?;
        let solve = || c.reduced_stage(0., &[0.; 2], 1., &[0.; 2]);
        for stage in 1..=2 {
            let (x, report) = solve()?.expect("reduced stage");
            assert_eq!(report.iterations, expected);
            assert!((x[a.0] - 1e-4).abs() < 2e-7);
            let mut w = c.workspace.lock().unwrap();
            let plan = w.reduced.as_mut().unwrap();
            assert!(plan.assembler.is_some());
            let phases = plan.phases();
            assert_eq!(phases.rhs_reductions, stage as u64);
            assert_eq!(phases.endpoint_expansions, (stage * expected) as u64);
            let lu = plan.lu.factorization.sparse_numeric().unwrap();
            let stats = lu.stats();
            assert_eq!(stats.factor_calls, 1);
            assert_eq!(stats.refactor_calls, (stage * expected - 1) as u64);
        }
        assert_eq!(c.newton_timing().condense_fallbacks, 0);
        c.set_osdi_workers(2);
        assert!(c.workspace.lock().unwrap().reduced.is_none());
        assert!(solve()?.is_some());
        c.reset_replay_caches();
        assert!(c.workspace.lock().unwrap().reduced.is_none());
        assert!(solve()?.is_some());
        c.prepare_branch(1);
        assert!(c.workspace.lock().unwrap().reduced.is_none());
    }
    Ok(())
}

fn reduced_diode_mesh() -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    b.set_newton_tolerances(1e-10, 1e-16, 1e-12)?;
    let [a, mid] = ["a", "mid"].map(|name| b.node(name));
    b.current(GROUND, a, Source::Dc(1e-5));
    b.resistor(a, mid, 100.);
    b.resistor(mid, GROUND, 100.);
    b.capacitor(mid, GROUND, 1e-12);
    b.diode(a, GROUND, 1e-6, 0.026);
    b.build()
}

#[test]
fn reduced_iterations_only_read_the_boundary_after_rhs_reduction() -> Result<()> {
    let c = reduced_diode_mesh()?;
    let mut w = c.workspace.lock().unwrap();
    let mut plan = ReducedNewton::build(&c, 1, &w.matrix).unwrap();
    let k = 1e9;
    let mut history = [-0., 1e-5];
    plan.assemble(k, &history)?;
    plan.sources(&c, 0.);
    assert_eq!(plan.interior, [1]);
    let phases = plan.phases();
    let matrix = w.matrix.value_bits().collect::<Vec<_>>();
    let mut reference = None;
    for jacobian in [true, false, true] {
        assert!(plan
            .stamp_iteration(&c, &mut w, 0., k, &history, jacobian)
            .is_ok());
        assert!(plan.rhs.iter().all(|v| v.is_finite()));
        let bits = plan.rhs.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(bits, *reference.get_or_insert_with(|| bits.clone()));
        assert_eq!(plan.phases(), phases);
        assert!(w.matrix.value_bits().eq(matrix.iter().copied()));
        // Neither a residual probe nor a fresh Jacobian may revisit
        // the eliminated state or reload the full matrix.
        history[1] = f64::NAN;
        plan.x[1] = f64::NAN;
        w.frozen_linear.fill((0, f64::NAN));
    }
    Ok(())
}

#[test]
fn borrowed_passive_history_matches_gathered_bits_without_allocation() -> Result<()> {
    use super::workspace_tests::ALLOCATIONS;
    let c = reduced_diode_mesh()?;
    let w = c.workspace.lock().unwrap();
    for workers in [1, 6, 12, 20] {
        let mut plan = ReducedNewton::build(&c, workers, &w.matrix).unwrap();
        let span = plan.interior_span.take().unwrap();
        assert_eq!(span, 1..2);
        let mut q = vec![0.; 2];
        plan.xb[0] = 0.17;
        for (k, source) in [(1e9, -0.), (2e9, 1e-5), (1e9, -3e-5)] {
            let history = [-0., source];
            plan.assemble(k, &history)?;
            plan.expand_endpoint(k, &history, &c.core.q, &mut q)?;
            let reference = (plan.base.clone(), plan.y.clone(), q.clone());
            plan.interior_span = Some(span.clone());
            plan.bi.fill(f64::NAN);
            q.fill(f64::NAN);
            ALLOCATIONS.set(Some(0));
            let result = plan
                .assemble(k, &history)
                .and_then(|()| plan.expand_endpoint(k, &history, &c.core.q, &mut q));
            assert_eq!(ALLOCATIONS.take(), Some(0));
            result?;
            assert!(plan.bi[0].is_nan());
            assert!(crate::sparse_lu::same_stamp(&plan.base, &reference.0));
            assert!(crate::sparse_lu::same_stamp(&plan.y, &reference.1));
            assert!(crate::sparse_lu::same_stamp(&q, &reference.2));
            plan.interior_span = None;
        }
    }
    Ok(())
}

#[test]
fn reduced_private_history_and_sparse_charge_match_gathered_bits() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let node = b.node("pin");
    b.resistor(node, GROUND, 40.);
    for i in 0..65 {
        let mid = b.node(&format!("mid{i}"));
        b.resistor(node, mid, 100.);
        if i == 1 {
            b.capacitor(mid, GROUND, 1e-12);
        }
    }
    b.add_osdi_instance("series", &[], &[], &[], &[node, GROUND], 25.)?;
    let c = b.build()?;
    let x = c.initial();
    let mut history = vec![-0.; x.len()];
    *history.last_mut().unwrap() = 1e-5;
    let mut reference = None;
    for workers in [1, 6, 12, 20] {
        for borrowed in [false, true] {
            let c = c.worker_clone()?;
            c.set_osdi_workers(workers);
            {
                let mut w = c.workspace.lock().unwrap();
                assert!(w.prepare_reduced(&c));
                let plan = w.reduced.as_mut().unwrap();
                assert_eq!(plan.private_x.len(), 2);
                assert!(plan.private_span.is_some() && plan.sparse_charge_rows.is_some());
                if !borrowed {
                    plan.private_span = None;
                    plan.private_history.resize(2, 0.);
                    plan.sparse_charge_rows = None;
                }
            }
            let (y, report) = c.reduced_stage(0., &x, 1e9, &history)?.unwrap();
            let balance = report.balance.unwrap();
            let bits = y
                .iter()
                .chain(&balance.flow)
                .chain(&balance.builtin_charge)
                .map(|v| v.to_bits())
                .collect::<Vec<_>>();
            assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
        }
    }
    Ok(())
}

#[test]
fn reduced_stage_seed_lru_replays_eight_exact_rungs() -> Result<()> {
    let c = reduced_diode_mesh()?;
    let w = c.workspace.lock().unwrap();
    let mut plan = ReducedNewton::build(&c, 1, &w.matrix).unwrap();
    let keys = [1e9, 1e9_f64.next_up(), 2e9, 3e9, 4e9, 5e9, 6e9, 7e9, 8e9];
    let bits = |s: &StageSeed| {
        s.values
            .iter()
            .map(|v| v.to_bits())
            .chain(s.h.value_bits())
            .chain(s.rank_prefix.iter().map(|p| p.1.to_bits()))
            .collect::<Vec<_>>()
    };
    let mut cold = Vec::new();
    for &k in &keys[..8] {
        plan.assemble(k, &[0.; 2])?;
        cold.push((bits(&plan.stage), plan.stage.values.as_ptr()));
        plan.values.fill(99.);
        plan.factored.fill(-99.);
    }
    assert_eq!(plan.older.len(), 7);
    let before = plan.phases().cache_hits;
    plan.assemble(keys[0], &[0., 1e-6])?;
    assert_eq!(plan.phases().cache_hits, before + 1);
    assert_ne!(plan.base[0], 0.);
    assert_eq!(bits(&plan.stage), cold[0].0);
    assert_eq!(plan.stage.values.as_ptr(), cold[0].1);
    assert!(crate::sparse_lu::same_stamp(
        &plan.values,
        &plan.stage.values
    ));
    assert!(crate::sparse_lu::same_stamp(
        &plan.factored,
        &plan.stage.values
    ));
    plan.assemble(keys[8], &[0.; 2])?;
    assert_eq!(plan.older.len(), 7);
    assert_eq!(plan.stage.values.as_ptr(), cold[1].1);
    assert!(plan
        .older
        .iter()
        .all(|s| s.k_bits != Some(keys[1].to_bits())));
    assert_eq!(plan.older.last().unwrap().k_bits, Some(keys[0].to_bits()));
    plan.assemble(keys[1], &[0.; 2])?;
    assert_eq!(bits(&plan.stage), cold[1].0);
    Ok(())
}

#[test]
fn reduced_short_boundary_products_keep_csr_rounding_and_zero_signs() {
    let x = [-0., 1., 1., 1., -1., 1.];
    let mut a = Matrix::new(x.len());
    for len in 0..=5 {
        let v = [1., 1e25, -1e25, 1., 2.];
        a.replace_row(len, (0..len).map(|i| (i, v[i])).collect());
    }
    a.freeze();
    for (i, reference) in a.product_rows(&x).enumerate() {
        assert_eq!(a.boundary_product(i, &x).to_bits(), reference.to_bits());
    }
}

#[test]
fn reduced_sample_endpoint_reuses_only_exact_full_newton_bias() -> Result<()> {
    let run = |workers, retain: bool, passive: f64| -> Result<_> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let [p, mid] = ["p", "mid"].map(|s| b.node(s));
        b.resistor(mid, GROUND, 1.);
        b.resistor(p, GROUND, 1.);
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        c.chord_depth = 0;
        {
            let mut w = c.workspace.lock().unwrap();
            assert!(w.prepare_reduced(&c));
            let plan = w.reduced.as_mut().unwrap();
            assert!(plan.full_newton.is_some());
            if !retain {
                plan.full_newton = None;
            }
        }
        let before = c.newton_timing().osdi_residual_evals;
        // Exactly representable leakage and quadratic charge at one volt.
        let history = [1. + 2f64.powi(-26) + 2f64.powi(-20), 0.];
        let (x, report) = c.reduced_stage(1., &[1., passive], 1., &history)?.unwrap();
        assert_eq!(report.iterations, 1);
        let end = c.sample_endpoint(1., &x, report, true)?;
        assert_eq!(end.charge[p.0], 2f64.powi(-20));
        let bits = x
            .iter()
            .chain(&end.flow)
            .chain(&end.charge)
            .chain(end.native_truncation.as_deref().unwrap())
            .chain([&end.bound_step])
            .map(|v| v.to_bits())
            .collect::<Vec<_>>();
        Ok((bits, c.newton_timing().osdi_residual_evals - before))
    };
    let (reference, calls) = run(1, false, 0.)?;
    assert_eq!(calls, 1);
    for workers in [1, 6, 12, 20] {
        let (sample, calls) = run(workers, true, 0.)?;
        assert_eq!(calls, 0);
        assert_eq!(sample, reference);
        // A signed-zero mismatch on an expanded row still vetoes reuse.
        let (sample, calls) = run(workers, true, -0.)?;
        assert_eq!(calls, 1);
        assert_eq!(sample, reference);
    }
    Ok(())
}

#[test]
fn reduced_newton_warm_iterations_reuse_storage() -> Result<()> {
    use super::workspace_tests::ALLOCATIONS;
    let c = reduced_diode_mesh()?;
    let solve = || c.reduced_stage(0., &[0.; 2], 1e9, &[0.; 2]);
    for _ in 0..2 {
        let (x, report) = solve()?.unwrap();
        let mut w = c.workspace.lock().unwrap();
        w.newton_scratch.recycle(x);
        w.newton_scratch.recycle_balance(report.balance.unwrap());
    }
    let before = c.newton_timing().chord_solves;
    ALLOCATIONS.set(Some(0));
    let stage = solve();
    let count = ALLOCATIONS.take().unwrap();
    let (_, report) = stage?.unwrap();
    assert!(report.iterations > 1);
    assert!(report.balance.is_some());
    assert_eq!(count, 0);
    let timing = c.newton_timing();
    assert!(timing.chord_solves > before);
    assert_eq!(timing.condense_fallbacks, 0);
    Ok(())
}

#[test]
fn shamanskii_rejected_probe_stays_off_for_the_stage() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    let [pin, passive] = ["pin", "passive"].map(|name| b.node(name));
    b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.resistor(pin, GROUND, 1.);
    b.resistor(passive, GROUND, 1.);
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    // The initial correction is below 10 mV, but k Q = 64 v^2
    // leaves half the initial residual and fails the contraction test.
    let (_, report) = c
        .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[1. / 128., 0.])?
        .unwrap();
    assert!(report.iterations >= 4 && report.balance.is_some());
    let timing = c.newton_timing();
    // Discard the bad factor, then start a new chain from the
    // refreshed stamp in this same stage.
    assert!(timing.osdi_residual_evals >= timing.chord_solves + 2);
    assert!(timing.osdi_newton_evals < report.iterations as u64);
    assert_eq!(c.workspace.lock().unwrap().chords.deepest, 3);
    assert_eq!(timing.condense_fallbacks, 0);
    Ok(())
}

#[test]
fn mx_third_chord_needs_two_strong_contractions() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_newton_tolerances(1e-9, 1e-12, 1e-12)?;
    let pin = b.node("pin");
    b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.resistor(pin, GROUND, 1.);
    let passive = b.node("passive");
    b.resistor(passive, GROUND, 1.);
    let c = b.build()?;
    for mx in [false, true] {
        let mut c = c.worker_clone()?;
        if mx {
            c.set_reduced_preset(Some(ReducedPreset::Mx {
                reference_max_step: 1.,
            }));
        }
        c.reduced_newton = true;
        c.chord_depth = 2;
        // First two residual ratios are about 0.031 and 0.062.
        let drive = 1. / 2048.;
        let (x, report) = c
            .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[drive, 0.])?
            .unwrap();
        assert!(report.balance.is_some());
        assert!(((1. + 2f64.powi(-26) + 64. * x[0]) * x[0] - drive).abs() < 1e-12);
        let depth = c.workspace.lock().unwrap().chords.deepest;
        assert_eq!(depth, if mx { 3 } else { 2 });
    }
    Ok(())
}

#[test]
fn shamanskii_terminal_probe_after_refactor() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_newton_tolerances(1e-6, 4e-5, 2e-4)?;
    let [pin, passive] = ["pin", "passive"].map(|name| b.node(name));
    b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.resistor(pin, GROUND, 1.);
    b.resistor(passive, GROUND, 1.);
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    // The first residual contracts by only 1/2. The second LU yields
    // a contracting chord that passes both the step and KCL checks.
    let drive = 1. / 128.;
    let (x, report) = c
        .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[drive, 0.])?
        .unwrap();
    assert_eq!(report.iterations, 3);
    assert!(report.metrics.reused_factor && report.balance.is_some());
    assert_eq!(c.newton_timing().osdi_newton_evals, 2);
    let v = x[pin.0];
    assert!(((1. + 2f64.powi(-26) + 64. * v) * v - drive).abs() < 4e-5);
    Ok(())
}

#[test]
fn reduced_private_entry_uses_live_stamp_at_carry_boundary() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    b.set_newton_tolerances(1e-6, 1e-12, 1e-4)?;
    let pin = b.node("pin");
    b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    for change in [1e-5, 1e-5_f64.next_up()] {
        let c = c.worker_clone()?;
        let zero = [0.; 3];
        c.reduced_stage(0., &zero, 1., &zero)?.unwrap();
        let before = c.newton_timing();
        let (_, report) = c.reduced_stage(1., &[0., change, 0.], 1., &zero)?.unwrap();
        assert_eq!(report.iterations, 1);
        assert_eq!(report.metrics.reused_factor, change == 1e-5);
        let after = c.newton_timing();
        assert_eq!(after.osdi_newton_evals - before.osdi_newton_evals, 1);
        // Only the unlimited SAMPLE, no speculative residual pass.
        assert_eq!(after.osdi_residual_evals - before.osdi_residual_evals, 1);
    }
    Ok(())
}

#[test]
fn shamanskii_terminal_private_refresh_checks_interior_kcl() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let pin = b.node("pin");
    b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    let mut history = [1e-6, 1e-10, 0.];
    let (x, report) = c.reduced_stage(1., &[0.; 3], 1., &history)?.unwrap();
    assert!(report.metrics.reused_factor && report.balance.is_some());
    assert_eq!(c.newton_timing().osdi_newton_evals, 1);
    let mut w = c.workspace.lock().unwrap();
    let plan = w.reduced.take().unwrap();
    history[2] = 1e-6;
    let (balance, _) =
        c.reduced_balance(&mut w, 1., ReducedEndpoint::Sample(&x), &history, &plan, 1.)?;
    assert!(balance.is_none());
    Ok(())
}

#[test]
fn mx_private_probe_requires_contraction_even_with_loose_updates() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    b.set_newton_tolerances(2.5e-4, 5e-12, 1e-4)?;
    let pin = b.node("pin");
    b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.diode(pin, GROUND, 2.6e-5, 0.026);
    let mut c = b.build()?;
    c.tighten_initial_dc();
    c.initial_dc(&[0.; 3], true, &Backend::Auto)?;
    assert_eq!(c.core.tolerances[0], 2.5e-4);
    c.reduced_newton = true;
    c.chord_depth = 2;
    let mut timings = crate::profiling::StageTimings::default();
    let (_, report) = timings
        .measure(|| c.reduced_stage(1., &[0.; 3], 1., &[1.6e-6, 0., 0.]))?
        .unwrap();
    assert!(report.balance.is_some());
    let w = c.workspace.lock().unwrap();
    let profile = w.reduced_profile.as_ref().unwrap();
    assert_eq!(profile.frozen_endpoint_attempts, 0);
    Ok(())
}

#[test]
fn frozen_private_endpoint_skips_large_steps_and_refactors_after_failure() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    b.set_newton_tolerances(1e-6, 5e-12, 1e-4)?;
    let pin = b.node("pin");
    b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.diode(pin, GROUND, 2.6e-5, 0.026);
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    let mut timings = crate::profiling::StageTimings::default();
    // The larger drive leaves a ~32 uV chord with poor predicted KCL.
    // The smaller drive leaves ~8 uV, but the frozen diode slope still
    // misses KCL. A fresh correction at the probe bias passes directly.
    for (drive, attempts) in [(1.6e-6, 0), (8e-7, 1), (8e-7, 2)] {
        let (_, report) = timings
            .measure(|| c.reduced_stage(1., &[0.; 3], 1., &[drive, 0., 0.]))?
            .unwrap();
        assert!(report.balance.is_some());
        let w = c.workspace.lock().unwrap();
        let profile = w.reduced_profile.as_ref().unwrap();
        assert_eq!(profile.frozen_endpoint_attempts, attempts);
        assert_eq!(profile.frozen_endpoint_failed, attempts);
        if drive == 8e-7 {
            assert_eq!(report.iterations, 2);
            assert!(!report.metrics.reused_factor);
            assert!(w.reduced.as_ref().unwrap().carry.is_none());
        }
    }
    Ok(())
}

#[test]
fn frozen_expansion_failure_rolls_back_to_the_live_tangent() -> Result<()> {
    // As above, plus a passive row for the endpoint to expand.
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    b.set_newton_tolerances(1e-6, 5e-12, 1e-4)?;
    let [pin, mid] = ["pin", "mid"].map(|name| b.node(name));
    b.add_osdi_instance("series", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.diode(pin, GROUND, 2.6e-5, 0.026);
    b.resistor(pin, mid, 1e9);
    b.resistor(mid, GROUND, 1e9);
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    let mut zero = vec![0.; c.core.init.len()];
    let guess = zero.clone();
    zero[pin.0] = 8e-7;
    let history = zero;
    // Count failed expansions from the first endpoint of the stage. Without
    // one, the frozen endpoint expands and then misses KCL. Both causes must
    // reach the same live tangent from the same restored iterate.
    let run = |rejected: u32| -> Result<_> {
        let c = c.worker_clone()?;
        {
            let mut w = c.workspace.lock().unwrap();
            assert!(w.prepare_reduced(&c));
            let plan = w.reduced.as_mut().unwrap();
            plan.assembler.as_mut().unwrap().reject_expansions(rejected);
        }
        let mut timings = crate::profiling::StageTimings::default();
        let stage = timings.measure(|| c.reduced_stage(1., &guess, 1., &history))?;
        let w = c.workspace.lock().unwrap();
        let profile = w.reduced_profile.as_ref().unwrap();
        assert_eq!(profile.frozen_endpoint_attempts, 1);
        assert_eq!(profile.frozen_endpoint_failed, 1);
        let recovered = w.reduced_recovery.frozen_expand_fallback;
        let state = (w.reduced_failures, w.timing.condense_fallbacks);
        Ok((stage, recovered, state))
    };
    let bits = |x: &[f64]| x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    let (natural, recovered, state) = run(0)?;
    let (x, report) = natural.unwrap();
    assert_eq!((recovered, state), (0, (0, 0)));
    let (rolled_back, recovered, state) = run(1)?;
    let (y, retried) = rolled_back.unwrap();
    assert_eq!((recovered, state), (1, (0, 0)));
    assert!(retried.balance.is_some() && !retried.metrics.reused_factor);
    assert_eq!(retried.iterations, report.iterations);
    assert_eq!(bits(&y), bits(&x));
    // The live endpoint fails too. That is an ordinary reduced failure.
    let (stage, recovered, state) = run(2)?;
    assert!(stage.is_none());
    assert_eq!((recovered, state), (1, (1, 1)));

    // The probe itself returns every packed vector.
    c.reduced_stage(1., &guess, 1., &history)?.unwrap();
    let mut w = c.workspace.lock().unwrap();
    let mut plan = w.reduced.take().unwrap();
    plan.y.resize(guess.len(), 0.);
    for (i, v) in plan.next_xb.iter_mut().enumerate() {
        *v = 1e-3 * (i + 1) as f64;
    }
    for (i, v) in plan.private_dx.iter_mut().enumerate() {
        *v = 2e-3 * (i + 1) as f64;
    }
    let image = |plan: &ReducedNewton| {
        [&plan.xb, &plan.next_xb, &plan.private_x, &plan.private_dx].map(|v| bits(v))
    };
    let before = image(&plan);
    assert!(!plan.private_x.is_empty() && before[0] != before[1]);
    plan.assembler.as_mut().unwrap().reject_expansions(1);
    let stage = ReducedHistory {
        rhs: &history,
        iteration: &[],
    };
    let probe = plan.try_frozen_endpoint(&c, &mut w, 1., 1., stage);
    assert!(matches!(probe, Ok(None)));
    assert_eq!(image(&plan), before);
    assert_eq!(w.reduced_failures, 0);
    Ok(())
}

#[test]
fn exact_retry_success_is_counted_without_a_latch() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, q] = ["p", "q"].map(|name| b.node(name));
    for n in [p, q] {
        b.current(GROUND, n, Source::Dc(0.));
        b.resistor(n, GROUND, 1.);
        b.capacitor(n, GROUND, 1.);
    }
    b.capacitor(p, q, 1. / 1024.);
    let mut c = b.build()?;
    c.reduced_newton = true;
    let stage = || c.reduced_stage(0., &[0.; 2], 1., &[1., -1.]);
    stage()?.unwrap();
    assert_eq!(
        c.workspace.lock().unwrap().reduced_recovery,
        ReducedRecovery::default()
    );
    c.workspace
        .lock()
        .unwrap()
        .reduced
        .as_mut()
        .unwrap()
        .row_norms[0][0] = f64::INFINITY;
    stage()?.unwrap();
    let w = c.workspace.lock().unwrap();
    assert_eq!(w.reduced_recovery.exact_retry_succeeded, 1);
    assert_eq!(w.reduced_recovery.first_latch, None);
    Ok(())
}

#[test]
fn shamanskii_terminal_probe_certifies_without_another_jacobian() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    let [pin, passive] = ["pin", "passive"].map(|name| b.node(name));
    b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.resistor(pin, GROUND, 1.);
    b.resistor(passive, GROUND, 1.);
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    let mut reference = None;
    for workers in [1, 12, 20] {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let current = 1e-4;
        let (y, report) = c.reduced_stage(1., &[0.; 2], 1., &[current, 0.])?.unwrap();
        let timing = c.newton_timing();
        assert_eq!(report.iterations, 2);
        assert!(report.metrics.reused_factor && report.balance.is_some());
        // One initial tangent, followed by the probe and unlimited SAMPLE.
        assert_eq!(timing.osdi_newton_evals, 1);
        let w = c.workspace.lock().unwrap();
        let plan = w.reduced.as_ref().unwrap();
        assert!(plan.chord);
        assert!(!plan.healthy_rank.is_empty());
        drop(w);
        assert_eq!(timing.osdi_residual_evals, 2); // chord and unlimited SAMPLE
        assert_eq!(timing.chord_solves, 1);
        assert_eq!(timing.condense_fallbacks, 0);
        let v = y[pin.0];
        assert!(((1. + 2f64.powi(-26)) * v + 2f64.powi(-20) * v * v - current).abs() < 1e-18);
        assert_eq!(*reference.get_or_insert(v.to_bits()), v.to_bits());
    }
    Ok(())
}

#[test]
fn mos1_junction_charges_use_local_dc_and_reduced_newton() -> Result<()> {
    use crate::{parse_netlist, Config, Method, Simulator};

    for caps in [
        "cj=1m",
        "cjsw=1e-10",
        "cbd=1f",
        "cbs=1f",
        "cj=1m cjsw=1e-10",
    ] {
        let deck = format!(
            "* Junctions on both polarities with a passive output ladder
.model mn nmos level=1 vto=0.45 kp=300u lambda=0.1 {caps}
.model mp pmos level=1 vto=-0.45 kp=100u lambda=0.1 {caps}
Vdd vdd 0 1.8
Vin in 0 PWL(0 0 10p 0 60p 1.8)
Mn d in 0 0 mn w=1u l=0.15u ad=0.29p as=0.29p pd=2.58u ps=2.58u
Mp d in vdd vdd mp w=2u l=0.15u ad=0.58p as=0.58p pd=4.58u ps=4.58u
R1 d x 60
C1 x 0 2f
R2 x y 60
C2 y 0 2f
R3 y out 60
C3 out 0 2f"
        );
        let run = |reduced_newton, osdi_workers| -> Result<_> {
            let mut c = parse_netlist(&deck)?;
            let [d, x, y, out] = ["d", "x", "y", "out"].map(|name| c.node(name).unwrap().0);
            c.set_dc_block_local(reduced_newton);
            let config = Config {
                reduced_newton,
                osdi_workers,
                backend: Backend::Sparse,
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 2e-12,
                max_step: 2e-12,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            assert_eq!(
                sim.circuit.dc_stats().scc_local_blocks > 0,
                reduced_newton,
                "{caps}"
            );
            assert!(sim.x[out] > 1.7);
            let mut trace = Vec::new();
            let mut timings = crate::profiling::StageTimings::default();
            while sim.time < 100e-12 {
                timings.measure(|| sim.step(100e-12))?;
                trace.push((
                    sim.time.to_bits(),
                    [d, x, y, out].map(|i| sim.x[i].to_bits()),
                ));
            }
            assert!(sim.x[out] < 0.1);
            let w = sim.circuit.workspace.lock().unwrap();
            assert_eq!(
                w.reduced_profile.as_ref().unwrap().active,
                reduced_newton,
                "{caps}"
            );
            Ok(trace)
        };
        let full = run(false, 1)?;
        let reduced = run(true, 1)?;
        assert_eq!(full.len(), reduced.len());
        for ((t, a), (u, b)) in full.iter().zip(&reduced) {
            assert_eq!(t, u);
            for (&v, &w) in a.iter().zip(b) {
                let delta = (f64::from_bits(v) - f64::from_bits(w)).abs();
                assert!(
                    delta <= 1e-6,
                    "{caps} at {} s: {delta} V",
                    f64::from_bits(*t)
                );
            }
        }
        for workers in [4, 8] {
            assert_eq!(run(true, workers)?, reduced, "{caps}, {workers} workers");
        }
    }
    Ok(())
}

#[test]
fn reduced_newton_chords_match_full_and_replay_across_workers() -> Result<()> {
    let mut reference = None;
    for workers in [1, 4] {
        let mut reduced = reduced_diode_mesh()?;
        let mut disabled = reduced.worker_clone()?;
        let full = reduced.worker_clone()?;
        reduced.reduced_newton = true;
        disabled.reduced_newton = false;
        for c in [&reduced, &disabled, &full] {
            c.set_osdi_workers(workers);
        }
        let mut trace = Vec::new();
        let mut guess = vec![0.; 2];
        for (step, k) in [1e9, 1e9, 1e9, 2e9, 2e9].into_iter().enumerate() {
            let t = step as f64 * 1e-9;
            let history = [0., step as f64 * 1e-15];
            let (expected, _) = full
                .newton(
                    t,
                    &guess,
                    Equation::Transient(k, &history),
                    &Backend::Sparse,
                    &mut None,
                    &AtomicBool::new(false),
                )
                .map_err(|e| e.cause)?;
            let (off, _) = disabled.stage(t, &guess, k, &history, &Backend::Sparse)?;
            assert!(off
                .iter()
                .zip(&expected)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
            let (x, report) = reduced
                .factored_stage(t, &guess, k, &history, &Backend::Sparse, &mut None)
                .map_err(|e| e.cause)?;
            assert!(report.balance.is_some());
            assert!(x.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-9));
            trace.extend(x.iter().map(|v| v.to_bits()));
            guess = x;
        }
        let timing = reduced.newton_timing();
        assert!(timing.chord_solves > 0);
        assert_eq!(timing.condense_fallbacks, 0);
        assert!(disabled.workspace.lock().unwrap().reduced.is_none());
        if let Some(previous) = &reference {
            assert_eq!(previous, &trace);
        }
        reference = Some(trace);
    }
    Ok(())
}

#[test]
fn reduced_newton_mixed_stamps_reuse_private_inputs_across_workers() -> Result<()> {
    let mut reference = None;
    for workers in [1, 4] {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let a = b.node("a");
        b.current(GROUND, a, Source::Dc(1e-5));
        b.diode(a, GROUND, 1e-8, 0.026);
        for _ in 0..8 {
            b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 25.)?;
        }
        let mut c = b.build()?;
        let full = c.worker_clone()?;
        c.reduced_newton = true;
        c.set_osdi_workers(workers);
        let mut guess = vec![0.; c.core.init.len()];
        let mut history = guess.clone();
        let mut trace = Vec::new();
        let mut input_storage = None;
        for step in 0..4 {
            history[1] = step as f64 * 1e-10;
            let stage = |c: &Circuit| c.stage(step as f64, &guess, 1., &history, &Backend::Sparse);
            let (expected, _) = stage(&full)?;
            let (x, _) = stage(&c)?;
            assert!(x.iter().zip(expected).all(|(a, b)| (a - b).abs() < 1e-9));
            trace.extend(x.iter().map(|v| v.to_bits()));
            guess = x;
            let w = c.workspace.lock().unwrap();
            let inputs = &w.reduced.as_ref().unwrap().inputs;
            assert!(inputs.is_empty() && inputs.capacity() >= 8);
            assert_eq!(
                *input_storage.get_or_insert(inputs.as_ptr()),
                inputs.as_ptr()
            );
        }
        let timing = c.newton_timing();
        assert!(timing.chord_solves > 0);
        assert_eq!(timing.condense_fallbacks, 0);
        if let Some(previous) = reference.replace(trace.clone()) {
            assert_eq!(previous, trace);
        }
    }
    Ok(())
}

#[test]
fn reduced_private_expansion_is_serial_through_2048_blocks() -> Result<()> {
    // Keep the one-worker baseline through the former serial cutoff.
    check_private_expansion_bits(511, 0)?;
    check_private_expansion_bits(512, 2)?;
    check_private_expansion_bits(2048, 4)
}

#[test]
fn reduced_parallel_private_expansion_matches_serial_bits() -> Result<()> {
    check_private_expansion_bits(2049, 4)
}

fn check_private_expansion_bits(blocks: usize, parallel_views: usize) -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let pins = ["p", "q", "r"].map(|name| b.node(name));
    for (i, &pin) in pins.iter().enumerate() {
        b.current(GROUND, pin, Source::Dc((i + 1) as f64 * 1e-5));
    }
    // Uneven job tails with different terminal bindings and private RHSs.
    for i in 0..blocks {
        b.add_osdi_instance("series", &[], &[], &[], &[pins[i % 3], GROUND], 25.)?;
    }
    let c = b.build()?;
    let guess = c.initial();
    let history: Vec<_> = (0..guess.len()).map(|i| i as f64 * 1e-13).collect();
    let mut reference = None;
    for workers in [1, 4, 6, 12, 20] {
        c.set_osdi_workers(workers);
        let (x, _) = c.reduced_stage(0., &guess, 1., &history)?.unwrap();
        let w = c.workspace.lock().unwrap();
        let plan = w.reduced.as_ref().unwrap();
        assert_eq!(plan.private_count, blocks);
        assert_eq!(
            plan.expansion.len(),
            if workers == 1 { 0 } else { parallel_views }
        );
        let bits: Vec<_> = x
            .iter()
            .chain(&plan.private_dx)
            .map(|v| v.to_bits())
            .collect();
        if let Some(expected) = reference.replace(bits.clone()) {
            assert_eq!(bits, expected);
        }
    }
    Ok(())
}

#[test]
fn scaled_norm_matches_row_division_and_rejects_nonfinite_rows() {
    let scales = [(1, 1e-6), (6, 1e-12), (7, 1e-6)];
    let mut rhs = [0.5, -0., 1e-12, -5e-7, 5e-7_f64.next_up(), 0., -0.125];
    for seed in [0_f64, 1e6] {
        let mut expected = seed;
        for (i, r) in rhs.iter().enumerate() {
            let scale = if i == 0 || i == 6 { 1e-6 } else { 1e-12 };
            expected = expected.max(r.abs() / scale);
        }
        assert_eq!(
            scaled_boundary_norm(seed, &rhs, &scales).to_bits(),
            expected.to_bits()
        );
    }
    for r in [f64::NAN, f64::NEG_INFINITY, f64::INFINITY] {
        rhs[2] = r;
        assert_eq!(scaled_boundary_norm(0., &rhs, &scales), f64::INFINITY);
    }
}

#[test]
fn private_correction_matches_rounded_scalar_changes() {
    let x = [1., -0., -2., 0.5, 1e30, 1., 0., -2., f64::MAX];
    let dx = [1e-18, 0., -0., 1e-7, -1., 0.125, -0.25, 0.5, f64::MAX];
    let atol = [0., 0., 0., 1e-8, 0., 0.125, 0.25, 1e-8, 1.];
    for nonlinear in [true, false] {
        for n in 0..=x.len() {
            let mut candidate = dx;
            let (small, largest) =
                private_correction(&x[..n], &mut candidate[..n], &atol[..n], nonlinear, 1e-4);
            let mut expected = (true, 0_f64);
            for i in 0..n {
                let y = if nonlinear { x[i] + dx[i] } else { dx[i] };
                assert_eq!(candidate[i].to_bits(), y.to_bits());
                let change = (x[i] - y).abs();
                expected.0 &= y.is_finite() && change <= atol[i] + 1e-4 * y.abs();
                expected.1 = expected.1.max(change);
            }
            assert_eq!(
                (small, largest.to_bits()),
                (expected.0, expected.1.to_bits())
            );
        }
    }
    for i in 0..4 {
        let mut step = [0.; 4];
        step[i] = f64::MAX;
        assert_eq!(
            private_correction(&[f64::MAX; 4], &mut step, &[0.; 4], true, 1e-4),
            (false, f64::INFINITY)
        );
    }
}

#[test]
fn rollback_borrow_expires_even_when_the_replay_pool_is_dropped() -> Result<()> {
    let mut c = Circuit::test_probe_bank(None)?;
    c.reduced_newton = true;
    let image = c.native_snapshot();
    c.native_restore(&image)?;
    let can_borrow = || {
        let w = c.workspace.lock().unwrap();
        w.native
            .as_ref()
            .unwrap()
            .restored
            .load(std::sync::atomic::Ordering::Relaxed)
    };
    assert!(can_borrow());
    // A replay can change a limiter without advancing the original
    // workspace's SAMPLE generation. Dropping it restores exclusivity.
    let replay = c.replay_circuit()?;
    {
        let w = replay.workspace.lock().unwrap();
        let mut arenas = w.native.as_ref().unwrap().pool.lock().unwrap();
        arenas.devices[0]
            .eval(&[-0.], 0., zams_osdi::abi::ANALYSIS_TRAN)
            .map_err(native_error)?;
    }
    drop(replay);
    assert!(!can_borrow());
    c.native_restore(&image)?;
    assert!(can_borrow());
    c.native_snapshot();
    assert!(!can_borrow());
    Ok(())
}

#[test]
fn mx_verified_charge_survives_history_rotation_and_midpoint_reuse() -> Result<()> {
    for workers in [1, 6, 12, 20] {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        b.set_osdi_bypass(false);
        let [p, mid] = ["p", "mid"].map(|s| b.node(s));
        b.resistor(mid, GROUND, 1.);
        b.resistor(p, GROUND, 1.);
        b.capacitor(mid, GROUND, 0.25);
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
        let mut c = b.build()?;
        c.set_reduced_preset(Some(ReducedPreset::Mx {
            reference_max_step: 1.,
        }));
        c.reduced_newton = true;
        c.set_osdi_workers(workers);
        let mut sample = EndpointSample::default();

        let mut pinned = Vec::new();
        for step in 0..10 {
            let t = f64::from(step);
            let v = t / 8.;
            let history = [1. + 2f64.powi(-26) + 2f64.powi(-20), 1.25 * v];
            let (x, report) = c.reduced_stage(t, &[1., v], 1., &history)?.unwrap();
            let total = report
                .balance
                .as_ref()
                .unwrap()
                .total_charge
                .as_ref()
                .unwrap()
                .as_ptr();
            let flow = report.balance.as_ref().unwrap().flow.as_ptr();
            let expected = [2f64.powi(-20), 0.25 * v];
            if step % 3 == 2 {
                let mut out = [f64::NAN; 2];
                let combine = |i: usize, q: f64| 1.3 * q + history[i];
                c.stage_history(t, &x, report, &mut out, None, combine)?;
                for i in 0..2 {
                    assert_eq!(out[i].to_bits(), combine(i, expected[i]).to_bits());
                }
            } else {
                c.sample_endpoint_into(t, &x, report, true, &mut sample)?;
                assert_eq!(sample.charge.as_ptr(), total);
                assert_eq!(sample.flow.as_ptr(), flow);
                assert!(crate::sparse_lu::same_stamp(&sample.charge, &expected));
                pinned.push((sample.native_truncation.clone().unwrap(), expected));
            }
            for (q, expected) in &pinned {
                assert_eq!(q[mid.0].to_bits(), expected[mid.0].to_bits());
                assert_eq!(q[x.len()].to_bits(), expected[p.0].to_bits());
            }
            c.recycle_solution(x);
        }
    }
    Ok(())
}

#[test]
fn seeded_noise_save_preserves_native_rollback_image() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let pin = b.node("pin");
    b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.voltage(pin, GROUND, Source::Dc(0.001));
    let mut sim = crate::Simulator::new(
        b.build()?,
        crate::Config {
            reduced_newton: true,
            white_noise_seed: Some(123),
            noise_fmax: Some(1e6),
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.step(1e-6)?;
    let c = &sim.circuit;
    c.native_restore(&c.native_snapshot())?;
    // Even shared access through WorkspaceNative::deref revokes this token.
    let restored = || {
        let w = c.workspace.lock().unwrap();
        w.native.as_ref().unwrap().restored.load(Ordering::Relaxed)
    };
    assert!(restored());
    sim.save_analog(std::io::sink())?;
    assert!(restored());
    Ok(())
}

#[test]
fn mx_resident_endpoint_requires_exclusive_uninterrupted_arena() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let pin = b.node("pin");
    let mid = b.node("mid");
    b.resistor(pin, mid, 1.);
    b.resistor(mid, GROUND, 1.);
    b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
    let mut c = b.build()?;
    c.set_reduced_preset(Some(ReducedPreset::Mx {
        reference_max_step: 1.,
    }));
    c.reduced_newton = true;
    let sample = || -> Result<_> {
        let (x, report) = c.reduced_stage(0., &[0.; 2], 1., &[0.; 2])?.unwrap();
        assert!(report.balance.as_ref().unwrap().total_charge.is_some());
        c.sample_endpoint(0., &x, report, true)
    };
    let image = sample()?.native.unwrap();
    {
        let mut w = c.workspace.lock().unwrap();
        let n = w.native.as_mut().unwrap();
        assert!(n.take_residency(&image));
        assert!(!n.take_residency(&image));
    }
    let current = sample()?.native.unwrap();
    assert!(!c
        .workspace
        .lock()
        .unwrap()
        .native
        .as_mut()
        .unwrap()
        .take_residency(&image));
    let next = sample()?.native.unwrap();
    drop(c.replay_circuit()?);
    assert!(!c
        .workspace
        .lock()
        .unwrap()
        .native
        .as_mut()
        .unwrap()
        .take_residency(&next));
    c.restore_rejected_trial(&Some(current))?;
    assert!(c.workspace.lock().unwrap().reduced_entry_image.is_none());
    let last = sample()?.native;
    c.restore_accepted_trial(&last)?;
    let w = c.workspace.lock().unwrap();
    assert!(Arc::ptr_eq(
        &w.reduced_entry_image.as_ref().unwrap().image,
        last.as_ref().unwrap()
    ));
    Ok(())
}

#[test]
fn limiter_delta_keeps_signed_zero_and_clears_old_dirty_words() -> Result<()> {
    let c = Circuit::test_probe_bank(None)?;
    let image = c.native_snapshot().unwrap();
    let w = c.workspace.lock().unwrap();
    let mut arenas = w.native.as_ref().unwrap().pool.lock().unwrap();
    let mut delta = LimiterRollback::default();
    arenas.workers = 12;
    delta.capture(&image, &mut arenas)?;
    assert_eq!(delta.dirty.indices(0, image.len()).count(), 0);
    assert!(delta.saved.is_empty());
    for (i, v) in [
        (0, -0.),
        (63, 0.125),
        (64, -0.125),
        (255, 1.),
        (256, -1.),
        (511, 0.25),
    ] {
        arenas.devices[i]
            .eval(&[v], 0., zams_osdi::abi::ANALYSIS_TRAN)
            .map_err(native_error)?;
    }
    delta.capture(&image, &mut arenas)?;
    assert_eq!(
        delta.dirty.indices(0, image.len()).collect::<Vec<_>>(),
        [0, 63, 64, 255, 256, 511]
    );
    // A second capture refreshes existing slots and adds a new one
    // without retaining dirty bits from the previous capture.
    arenas.devices[64]
        .restore(&image[64].1)
        .map_err(native_error)?;
    for (i, v) in [(255, -0.), (257, 0.75)] {
        arenas.devices[i]
            .eval(&[v], 0., zams_osdi::abi::ANALYSIS_TRAN)
            .map_err(native_error)?;
    }
    delta.capture(&image, &mut arenas)?;
    assert_eq!(
        delta.dirty.indices(0, image.len()).collect::<Vec<_>>(),
        [0, 63, 255, 256, 257, 511]
    );
    let before = arenas.snapshots();
    arenas.devices[65]
        .eval(&[0.5], 0., zams_osdi::abi::ANALYSIS_TRAN)
        .map_err(native_error)?;
    delta.restore(&image, &mut arenas)?;
    for (i, state) in before {
        assert!(crate::sparse_lu::same_stamp(
            arenas.devices[i].state_slice(),
            state.state_values()
        ));
    }
    arenas.restore(&image)?;
    delta.capture(&image, &mut arenas)?;
    assert_eq!(delta.dirty.indices(0, image.len()).count(), 0);
    delta.restore(&image, &mut arenas)?;
    for (i, state) in image.iter() {
        assert!(crate::sparse_lu::same_stamp(
            arenas.devices[*i].state_slice(),
            state.state_values()
        ));
    }
    Ok(())
}

#[test]
fn reduced_history_reuses_limiter_images_and_rolls_back_exactly() -> Result<()> {
    use super::workspace_tests::ALLOCATIONS;
    let mut b = CircuitBuilder::with_mock_resistor_model(true)?;
    let [pin, mid] = ["p", "mid"].map(|name| b.node(name));
    b.resistor(pin, mid, 1.);
    b.resistor(mid, GROUND, 1.);
    for _ in 0..513 {
        b.add_osdi_instance("limiter", &[], &[], &[], &[pin, GROUND], 27.)?;
    }
    let c = b.build()?;
    c.set_osdi_workers(4);
    let solve = || c.reduced_stage(0., &[0.; 2], 1., &[0.; 2]);
    for _ in 0..2 {
        let (x, report) = solve()?.unwrap();
        let mut w = c.workspace.lock().unwrap();
        w.newton_scratch.recycle(x);
        w.newton_scratch.recycle_balance(report.balance.unwrap());
    }
    ALLOCATIONS.set(Some(0));
    let result = solve();
    let allocations = ALLOCATIONS.take();
    assert!(result?.is_some());
    assert_eq!(allocations, Some(0));

    let bits = |n: &Native| {
        n.snapshots()
            .into_iter()
            .map(|(i, s)| (i, s.epoch(), s.state_values()[0].to_bits()))
            .collect::<Vec<_>>()
    };
    let before = {
        let mut w = c.workspace.lock().unwrap();
        // Fail the rank screen after the limited stamp writes its state.
        w.reduced.as_mut().unwrap().row_norms[0][0] = f64::INFINITY;
        let n = w.native.as_ref().unwrap();
        for (i, arena) in n.pool.lock().unwrap().devices.iter_mut().enumerate() {
            let v = if i % 2 == 0 { -0. } else { 1. / 1024. };
            arena
                .eval(&[v], 0., zams_osdi::abi::ANALYSIS_TRAN)
                .map_err(native_error)?;
        }
        bits(n)
    };
    assert!(before.iter().any(|s| s.2 == (-0_f64).to_bits()));
    assert!(solve()?.is_none());
    let w = c.workspace.lock().unwrap();
    assert_eq!(bits(w.native.as_ref().unwrap()), before);
    Ok(())
}

#[test]
fn reduced_newton_entry_probe_checks_peak_rms_and_live_defect() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_newton_tolerances(1e-6, 1e-12, 1e-6)?;
    let pin = b.node("pin");
    b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.resistor(pin, GROUND, 1.);
    for i in 1..32 {
        let passive = b.node(&format!("passive{i}"));
        b.resistor(passive, GROUND, 1.);
    }
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    let mut reference = None;
    let k = 2f64.powi(26);
    for workers in [1, 12, 20] {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let zero = [0.; 32];
        c.reduced_stage(0., &zero, k, &zero)?.unwrap();
        let mut guess = zero;
        guess[31] = 5e-3;
        {
            let w = c.workspace.lock().unwrap();
            let plan = w.reduced.as_ref().unwrap();
            assert!(plan.nearby_predictor(&guess, 5e-3));
            guess[31] = guess[31].next_up();
            assert!(!plan.nearby_predictor(&guess, 5e-3));
            assert!(!plan.nearby_predictor(&[1.1e-3; 32], 5e-3));
            assert!(!plan.nearby_predictor(&[f64::NAN; 32], 5e-3));
        }
        guess[31] = 5e-3;
        let mut history = zero;
        history[0] = 1e-9;
        let before = c.newton_timing();
        let (x, report) = c.reduced_stage(1., &guess, k, &history)?.unwrap();
        assert!(report.metrics.reused_factor && report.balance.is_some());
        let after = c.newton_timing();
        assert_eq!(after.osdi_residual_evals - before.osdi_residual_evals, 2);
        assert_eq!(after.osdi_newton_evals, before.osdi_newton_evals);

        // At 1 mV the predicted update is tiny. The changed slope
        // still violates the live defect bound, forcing a cold solve.
        guess = zero;
        guess[0] = 1e-3;
        let current = |v: f64| (1. + 2f64.powi(-26) + 64. * v) * v;
        history[0] = current(guess[0]) + 1e-8;
        let (y, report) = c.reduced_stage(2., &guess, k, &history)?.unwrap();
        assert_eq!(report.iterations, 1);
        assert!(!report.metrics.reused_factor && report.balance.is_some());
        assert!((current(y[0]) - history[0]).abs() < 1e-12);
        let timing = c.newton_timing();
        // The changed bias goes straight to the live stamp and SAMPLE.
        assert_eq!(timing.osdi_residual_evals - after.osdi_residual_evals, 1);
        assert_eq!(timing.osdi_newton_evals - after.osdi_newton_evals, 1);
        assert_eq!(timing.condense_fallbacks, 0);
        let bits = x.iter().chain(&y).map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(reference.get_or_insert_with(|| bits.clone()), &bits);
    }
    Ok(())
}

#[test]
fn shamanskii_terminal_balance_miss_refreshes_at_probe_bias() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_newton_tolerances(1e-6, 1e-12, 2e-5)?;
    let [pin, passive] = ["pin", "passive"].map(|n| b.node(n));
    b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    b.resistor(pin, GROUND, 1.);
    b.resistor(passive, GROUND, 1.);
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    // The 15 uV chord contracts and meets vntol but fails unlimited KCL.
    let drive = 1. / 2048.;
    let (x, report) = c
        .reduced_stage(1., &[0.; 2], 2f64.powi(26), &[drive, 0.])?
        .unwrap();
    assert!(report.iterations > 2 && report.balance.is_some());
    let timing = c.newton_timing();
    assert!(timing.osdi_newton_evals >= 2);
    assert!(timing.osdi_residual_evals >= 4);
    assert_eq!(timing.condense_fallbacks, 0);
    let v = x[pin.0];
    assert!(((1. + 2f64.powi(-26) + 64. * v) * v - drive).abs() < 1e-8);
    Ok(())
}

#[test]
fn reduced_newton_entry_chord_requires_matching_coefficient() -> Result<()> {
    let mut c = reduced_diode_mesh()?;
    c.chord_depth = 2;
    let (x, _) = c.reduced_stage(0., &[0.; 2], 1e9 + 1., &[0.; 2])?.unwrap();
    // Prime the carry with a single smooth correction.
    let (x, _) = c.reduced_stage(1e-9, &x, 1e9, &[0.; 2])?.unwrap();
    let before = c.workspace.lock().unwrap().lu_calls;
    let (x, report) = c.reduced_stage(2e-9, &x, 1e9, &[0., 1e-15])?.unwrap();
    assert_eq!(report.iterations, 1);
    assert!(report.metrics.reused_factor && report.balance.is_some());
    assert_eq!(c.workspace.lock().unwrap().lu_calls, before);
    let (_, report) = c.reduced_stage(3e-9, &x, 1e9 + 1., &[0., 1e-15])?.unwrap();
    assert!(!report.metrics.reused_factor);
    assert_eq!(c.newton_timing().condense_fallbacks, 0);
    Ok(())
}

#[test]
fn reduced_newton_snapshot_and_checkpoint_restart_with_fresh_chords() -> Result<()> {
    use crate::{Config, Method, Simulator};
    let h = 2_f64.powi(-30);
    for chord_depth in [1, 2] {
        let config = Config {
            method: Method::Gear2,
            adaptive: false,
            initial_step: h,
            max_step: h,
            reduced_newton: true,
            chord_depth,
            ..Default::default()
        };
        let mut sim = Simulator::new(reduced_diode_mesh()?, config, vec![], true)?;
        // The second and third Gear steps have bit-identical k.
        sim.step(3. * h)?;
        sim.step(3. * h)?;
        let carry = |sim: &Simulator| {
            let w = sim.circuit.workspace.lock().unwrap();
            w.reduced.as_ref().unwrap().carry
        };
        assert_eq!(carry(&sim), Some(0));
        let mark = sim.snapshot()?;
        assert_eq!(carry(&sim), Some(0));
        let checkpoint = sim.checkpoint(b"")?;
        let advance = |sim: &mut Simulator| -> Result<_> {
            let before = sim.circuit.newton_timing().chord_solves;
            sim.step(3. * h)?;
            let timing = sim.circuit.newton_timing();
            assert_eq!(timing.chord_solves, before + u64::from(chord_depth > 1));
            assert_eq!(timing.condense_fallbacks, 0);
            Ok(sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
        };
        let live = advance(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(live, advance(&mut sim)?);
        sim.resume(&checkpoint)?;
        assert_eq!(live, advance(&mut sim)?);
    }
    Ok(())
}

pub(super) fn check_rail_restart(
    mut b: CircuitBuilder,
    cells: usize,
    method: crate::Method,
    weak_gate: bool,
    add_device: impl Fn(&mut CircuitBuilder, Node, Node) -> Result<()>,
) -> Result<()> {
    use crate::{Config, Simulator};

    let h = if weak_gate { 1e-9 } else { 2f64.powi(-34) };
    let stop = 32. * h;
    // Declare the head of the rail before the two source branches. A
    // structural matching search can then reach the gate through a drain.
    let [supply, gate, mut rail] = ["supply", "gate", "rail"].map(|s| b.node(s));
    b.voltage(supply, GROUND, Source::Dc(1.));
    let v0 = if weak_gate { 0.8 } else { 0.7 };
    let segment = if weak_gate { 1e-3 } else { 10. };
    b.voltage(gate, GROUND, Source::Pwl(vec![(0., v0), (stop, 1.1)]));
    b.resistor(supply, rail, 1.);
    b.capacitor(rail, GROUND, 1e-12);
    for _ in 0..cells {
        let gate = if weak_gate {
            // A genuinely weak pivot still needs numerical equilibration.
            let g = b.private_node();
            b.resistor(gate, g, 1e6);
            b.capacitor(g, GROUND, 1e-15);
            g
        } else {
            gate
        };
        let d = b.private_node();
        let load = b.private_node();
        let next = b.private_node();
        b.resistor(rail, next, segment);
        b.capacitor(next, GROUND, 1e-14);
        rail = next;
        b.resistor(rail, d, 1e3);
        add_device(&mut b, d, gate)?;
        // These loads remain reducible even if the whole rail is retained.
        b.resistor(d, load, 200.);
        b.capacitor(load, GROUND, 1e-13);
    }
    let c = b.build()?;
    let start = |osdi_workers| -> Result<_> {
        let config = Config {
            method,
            initial_step: h,
            max_step: h,
            adaptive: false,
            reduced_newton: true,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        // Save after later Jacobians have reused the first retry's scales.
        for _ in 0..5 {
            sim.step(stop)?;
        }
        let mut w = sim.circuit.workspace.lock().unwrap();
        let plan = w.reduced.as_mut().unwrap();
        let lu = plan.lu.factorization.sparse_numeric().unwrap();
        assert_eq!(lu.used_reduced_retry(), weak_gate);
        drop(w);
        Ok(sim)
    };
    let trace = |sim: &mut Simulator| -> Result<_> {
        let mut trace = Vec::new();
        for _ in 0..3 {
            sim.step(stop)?;
            let mut bits = vec![sim.time.to_bits()];
            for row in [&sim.x[..], sim.accepted_charge(), sim.accepted_qdot()]
                .into_iter()
                .chain((0..c.core.layouts.len()).map(|i| sim.accepted_osdi_states(i).unwrap()))
            {
                bits.extend(row.iter().map(|x| x.to_bits()));
            }
            bits.push(sim.trajectory_hash);
            trace.push(bits);
        }
        assert_eq!(sim.circuit.newton_timing().condense_fallbacks, 0);
        Ok(trace)
    };
    // Keep the reference free of captures, even after a weighted retry.
    let mut reference = start(1)?;
    let expected = trace(&mut reference)?;
    for workers in [1, 4, 8, 20] {
        let mut warm = start(workers)?;
        {
            let w = warm.circuit.workspace.lock().unwrap();
            let shape = w.reduced_shape.unwrap();
            assert_eq!(shape.max_comp_b, cells + 1);
            assert_eq!(shape.retained_components, usize::from(cells >= 256));
        }
        let mark = warm.snapshot()?;
        let check = |sim: &mut Simulator, path: &str| -> Result<()> {
            let actual = trace(sim)?;
            for (step, (a, b)) in actual.iter().zip(&expected).enumerate() {
                assert_eq!(a.len(), b.len());
                for (word, (x, y)) in a.iter().zip(b).enumerate() {
                    assert_eq!(
                        x, y,
                        "{method:?}, {cells} cells, {workers}T, weak gate {weak_gate}, {path}, step {step}, word {word}"
                    );
                }
            }
            Ok(())
        };
        check(&mut warm, "warm")?;
        warm.restore(&mark)?;
        check(&mut warm, "restore")?;

        let mut writer = start(workers)?;
        let mut bytes = vec![];
        writer.save_analog(&mut bytes)?;
        check(&mut writer, "warm after save")?;
        let (mut restart, _) = Simulator::from_analog_checkpoint(
            c.worker_clone()?,
            writer.config.clone(),
            true,
            &bytes[..],
        )?;
        check(&mut restart, "disk")?;
    }
    Ok(())
}

#[test]
fn reduced_rail_restart_zero_ulp() -> Result<()> {
    use crate::Method::{Gear2, TrBdf2};
    for (cells, method, weak_gate) in [
        (255, Gear2, false),
        (256, Gear2, false),
        (300, Gear2, false),
        (256, Gear2, true),
        (256, TrBdf2, false),
    ] {
        check_rail_restart(
            CircuitBuilder::new(),
            cells,
            method,
            weak_gate,
            |b, d, g| {
                b.mos1(Mos1::new(crate::MosType::Nmos, d, g, GROUND, GROUND));
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn reduced_newton_repivots_only_after_ordinary_iterations() {
    let mut progress = PivotProgress::default();
    let iterations = [
        false, false, true, true, false, false, true, false, true, false,
    ];
    let pivots: Vec<_> = iterations
        .into_iter()
        .enumerate()
        .filter_map(|(i, woke)| {
            let k = progress.iteration(i, woke);
            assert_eq!(k == 0, i == 0);
            (k == crate::sparse_lu::REPIVOT_ITER).then_some(i)
        })
        .collect();
    assert_eq!(pivots, [7]);
}

#[test]
fn reduced_newton_dirty_columns_follow_the_factored_stamp() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, z, mid] = ["a", "z", "mid"].map(|name| b.node(name));
    b.resistor(a, mid, 1.);
    b.resistor(mid, GROUND, 1.);
    b.resistor(z, GROUND, 1.);
    b.diode(a, z, 1e-6, 0.026);
    let c = b.build()?;
    c.reduced_stage(0., &[0.; 3], 1., &[0.; 3])?.unwrap();
    let mut w = c.workspace.lock().unwrap();
    let mut plan = w.reduced.take().unwrap();
    let j = plan.index[a.0];
    let slots: Vec<_> = plan
        .device_slots
        .iter()
        .enumerate()
        .filter_map(|(csr, slot)| (plan.devices.column_at(csr) == j).then_some(slot.csc))
        .collect();
    assert_eq!(slots.len(), 2);
    for off_diagonal in [0., -0.] {
        plan.values.copy_from_slice(&plan.factored);
        plan.values[slots[0]] = 2.;
        plan.values[slots[1]] = off_diagonal;
        assert!(plan.update_factor(&mut w, 1., 1).is_ok());
        // After the swap, values holds the previous factor's stamp.
        let mut changed = plan
            .device_slots
            .iter()
            .enumerate()
            .filter(|(_, slot)| {
                plan.values[slot.csc].to_bits() != plan.factored[slot.csc].to_bits()
            })
            .map(|(csr, _)| plan.devices.column_at(csr));
        assert_eq!(changed.next(), Some(j));
        assert!(changed.all(|col| col == j));
        assert_eq!(plan.factored[slots[1]].to_bits(), off_diagonal.to_bits());
    }
    plan.values.copy_from_slice(&plan.factored);
    assert!(plan.update_factor(&mut w, 1., 2).is_ok());
    assert!(crate::sparse_lu::same_stamp(&plan.values, &plan.factored));
    plan.rhs.copy_from_slice(&[2., 0.]);
    assert!(plan.solve_correction(1, RankPolicy::Strict, None).is_ok());
    assert_eq!(plan.delta, [1., 0.]);
    Ok(())
}

#[test]
fn reduced_jacobian_matches_full_stage_through_repivot_and_gp() -> Result<()> {
    use crate::{linear::ReducedPlan, profiling::StageTimings, sparse_lu::REPIVOT_ITER};

    // Independent two-row blocks leave room for a single dirty column.
    let mut b = CircuitBuilder::new();
    for i in 0..8 {
        let a = b.node(&format!("a{i}"));
        let z = b.node(&format!("z{i}"));
        let mid = b.node(&format!("mid{i}"));
        b.resistor(a, mid, 1.);
        b.resistor(mid, GROUND, 1.);
        b.resistor(z, GROUND, 1.);
        b.diode(a, z, 1e-6, 0.026);
    }
    let c = b.build()?;
    let mut w = c.workspace.lock().unwrap();
    assert!(w.prepare_reduced(&c));
    let mut plan = w.reduced.take().unwrap();
    let n = plan.stage.h.dim();
    assert_eq!(n, 16);
    let symbolic = ReducedPlan::analyze(&plan.stage.h)?;
    let mut reference = symbolic.factorization(&plan.stage.h, 1)?;
    let full = reference.sparse_numeric().unwrap();
    let rhs: Vec<_> = (1..=n).map(|i| i as f64 / 7.).collect();
    let mut timings = StageTimings::default();
    // Swapping the first block consumes the reduced LU's weighted
    // rematch. Restoring a diagonal block then forces GP fallback.
    for (k, iter, block) in [
        (1., 0, [4., 1., 1., 4.]),
        (1., 1, [3., 1., 1., 4.]),
        (2., 0, [3., 1., 1., 5.]),
        (2., REPIVOT_ITER, [3., 1., 1., 5.]),
        (2., 1, [0., 2., 3., 0.]),
        (2., 2, [4., 0., 0., 5.]),
        (2., 3, [6., 0., 0., 5.]),
        (3., 0, [4., 1., 1., 4.]),
    ] {
        plan.values.as_chunks_mut::<4>().0.fill([4., 1., 1., 4.]);
        plan.values[..4].copy_from_slice(&block);
        full.update_stage(&plan.stage.h, Some(&plan.values), iter, None)?;
        assert!(timings
            .measure(|| plan.update_factor(&mut w, k, iter))
            .is_ok());
        let lu = plan.lu.factorization.sparse_numeric().unwrap();
        assert!(lu.matches_chord(k, &plan.factored));
        assert!(!lu.matches_chord(k + 1., &plan.factored));
        let mut expected = rhs.clone();
        let mut actual = rhs.clone();
        let mut work = vec![0.; n];
        full.solve(&mut expected, &mut work);
        lu.solve(&mut actual, &mut work);
        assert!(crate::sparse_lu::same_stamp(&actual, &expected));
        assert_eq!(lu.stats().factor_calls, full.stats().factor_calls);
    }
    assert!(timings.counters.helix_gp_fallbacks > 0);
    Ok(())
}

#[test]
fn reduced_newton_candidate_solves_once() -> Result<()> {
    let mut c = reduced_diode_mesh()?;
    c.chord_depth = 0;
    let mut times = crate::profiling::StageTimings::default();
    let (_, report) = times
        .measure(|| c.reduced_stage(0., &[0.; 2], 1e9, &[0.; 2]))?
        .unwrap();
    assert!(report.balance.is_some());
    assert_eq!(times.counters.reduced_solves, report.iterations as u64);
    assert!(times.counters.residual_check_ns > 0);
    Ok(())
}

#[test]
fn reduced_rank_rechecks_perturbed_chords_before_reusing_the_factor() -> Result<()> {
    use crate::profiling::{Other, StageTimings};
    let c = reduced_diode_mesh()?;
    let k = 1e9;
    c.reduced_stage(0., &[0.; 2], k, &[0.; 2])?.unwrap();
    let mut w = c.workspace.lock().unwrap();
    let plan = w.reduced.as_mut().unwrap();
    plan.chord = true;
    plan.values.copy_from_slice(&plan.factored);
    let slot = plan.device_slots[0].csc;
    let exact = plan.factored[slot];
    // A passing perturbation cannot certify another chord or the
    // unperturbed LU. Only the second exact stamp can skip the screen.
    for (value, hit) in [
        (exact.next_up(), false),
        (exact.next_up(), false),
        (exact, false),
        (exact, true),
    ] {
        plan.values[slot] = value;
        let mut timings = StageTimings::default();
        assert!(!timings.measure(|| plan.unresolved_rank(k, c.core.gmin)));
        assert_eq!(timings.other_entries(Other::InverseNorm1) == 0, hit);
    }
    Ok(())
}

#[test]
fn deferred_rank_certifies_only_the_original_lu_and_preserves_delta() -> Result<()> {
    let c = reduced_diode_mesh()?;
    let k = 1e9;
    let gmin = c.core.gmin;
    c.reduced_stage(0., &[0.; 2], k, &[0.; 2])?.unwrap();
    let mut w = c.workspace.lock().unwrap();
    let mut plan = w.reduced.take().unwrap();
    plan.healthy_rank.clear();
    let generation = plan.factor_generation(k, gmin);
    let mut cert = FactorCertificate::Pending(generation);
    plan.chord = true;
    plan.values.fill(0.);
    plan.delta.fill(-0.);
    assert!(plan.certified_factor(&mut cert, k, gmin));
    assert!(matches!(cert, FactorCertificate::Healthy(g) if g == generation));
    assert!(plan.delta.iter().all(|v| v.to_bits() == (-0_f64).to_bits()));
    assert!(plan.unresolved_rank(k, gmin));
    assert!(!plan.certified_factor(&mut cert, k.next_up(), gmin));
    assert!(matches!(cert, FactorCertificate::Unavailable));
    plan.values.copy_from_slice(&plan.factored);
    assert!(plan.update_factor(&mut w, k, 1).is_ok());
    let mut stale = FactorCertificate::Pending(generation);
    assert!(!plan.certified_factor(&mut stale, k, gmin));
    assert!(plan.healthy_rank.is_empty());
    plan.row_norms[0][0] = f64::INFINITY;
    let mut failed = FactorCertificate::Pending(plan.factor_generation(k, gmin));
    assert!(!plan.certified_factor(&mut failed, k, gmin));
    assert!(matches!(failed, FactorCertificate::Failed(_)));
    Ok(())
}

#[test]
fn reduced_newton_rank_memo_tracks_the_numeric_factor() -> Result<()> {
    use crate::profiling::{Other, StageTimings};
    let c = reduced_diode_mesh()?;
    let k = 1e9;
    let gmin = c.core.gmin;
    c.reduced_stage(0., &[0.; 2], k, &[0.; 2])?.unwrap();
    let mut w = c.workspace.lock().unwrap();
    let mut plan = w.reduced.take().unwrap();
    plan.values.copy_from_slice(&plan.factored);
    for iter in [1, crate::sparse_lu::REPIVOT_ITER] {
        // Even an identical restamp must revoke the prior check.
        assert!(plan.update_factor(&mut w, k, iter).is_ok());
        assert!(plan.healthy_rank.is_empty());
        let mut timings = StageTimings::default();
        assert!(!timings.measure(|| plan.unresolved_rank(k, gmin)));
        assert_eq!(timings.other_entries(Other::InverseNorm1), 1);
        plan.chord = true;
        let mut hit = StageTimings::default();
        assert!(!hit.measure(|| plan.unresolved_rank(k, gmin)));
        assert_eq!(hit.other_entries(Other::InverseNorm1), 0);
    }
    let first = plan.healthy_rank.clone();
    assert!(!plan.unresolved_rank(k, gmin.next_up()));
    assert_ne!(plan.healthy_rank, first);
    plan.row_norms[0][0] *= 2.;
    assert!(!plan.unresolved_rank(k, gmin));
    assert_ne!(plan.healthy_rank, first);
    // A changed chord can destroy rank even with the original LU.
    plan.values.fill(0.);
    assert!(plan.unresolved_rank(k, gmin));
    assert!(plan.healthy_rank.is_empty());
    Ok(())
}

#[test]
fn reduced_newton_parallel_balance_checks_and_retains_every_row() -> Result<()> {
    let mut b = CircuitBuilder::new();
    // Exceed the linear worker threshold and cross a chunk boundary.
    let n = 16_385;
    for i in 0..n {
        let node = b.node(&format!("r{i}"));
        b.resistor(node, GROUND, 1.);
        b.capacitor(node, GROUND, 1.);
        if i == 0 {
            b.current(GROUND, node, Source::Dc(0.5));
        }
    }
    b.resistor(Node(0), Node(n - 1), 2.);
    let c = b.build()?;
    let mut y = vec![1.; n];
    y[n - 1] = 2.;
    let mut history = vec![2.; n];
    history[0] = 1.;
    history[n - 1] = 4.5;
    for workers in [1, 4] {
        c.set_osdi_workers(workers);
        let mut w = c.workspace.lock().unwrap();
        let plan = ReducedNewton::build(&c, workers, &w.matrix).unwrap();
        let (balance, woke) =
            c.reduced_balance(&mut w, 0., ReducedEndpoint::Sample(&y), &history, &plan, 1.)?;
        assert_eq!(c.core.plans.flow_branches.get().is_some(), workers > 1);
        assert!(!woke);
        let balance = balance.unwrap();
        assert_eq!(balance.builtin_charge, y);
        assert_eq!(balance.flow[0].to_bits(), 0f64.to_bits());
        assert_eq!(balance.flow[1..n - 1], y[1..n - 1]);
        assert_eq!(balance.flow[n - 1], 2.5);
        history[n - 1] = 0.;
        let (balance, woke) =
            c.reduced_balance(&mut w, 0., ReducedEndpoint::Sample(&y), &history, &plan, 1.)?;
        assert!(balance.is_none() && !woke);
        history[n - 1] = 4.5;
    }
    Ok(())
}

#[test]
fn reduced_newton_linear_stage_ignores_large_predictor() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, mid] = ["a", "mid"].map(|name| b.node(name));
    b.current(GROUND, a, Source::Dc(0.25));
    b.resistor(a, mid, 1.);
    b.resistor(mid, GROUND, 1.);
    let c = b.build()?;
    let (x, report) = c.reduced_stage(0., &[1e30; 2], 1., &[0.; 2])?.unwrap();
    assert_eq!(x, [0.5, 0.25]);
    assert_eq!(report.iterations, 1);
    assert_eq!(c.newton_timing().condense_fallbacks, 0);
    Ok(())
}

#[test]
fn reduced_newton_fallback_revokes_trial_candidates() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let a = b.node("a");
    b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 25.)?;
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.configure_tral(Some(Default::default()));
    let zero = c.initial();
    c.begin_tral(None, 1., false);
    assert!(c.reduced_stage(1., &zero, 1., &zero)?.is_some());
    // A second solve at the same trial endpoint fails after stamping.
    // The previous unlimited candidate can no longer be published.
    c.workspace
        .lock()
        .unwrap()
        .reduced
        .as_mut()
        .unwrap()
        .private_dx
        .clear();
    assert!(c.reduced_stage(1., &zero, 1., &zero)?.is_none());
    let image = c.finish_tral().unwrap();
    assert_eq!(image.step, 1);
    assert!(image.anchors[0].is_none());
    c.begin_tral(Some(&image), 2., false);
    assert!(c.reduced_stage(2., &zero, 1., &zero)?.is_some());
    let next = c.finish_tral().unwrap();
    assert_eq!(next.step, 2);
    assert!(next.anchors[0].is_some());
    assert_eq!(c.newton_timing().condense_fallbacks, 1);
    Ok(())
}

#[test]
fn reduced_newton_wakes_bank_when_failed_row_has_no_device() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let [a, mid] = ["a", "mid"].map(|name| b.node(name));
    b.resistor(a, mid, 1.);
    for _ in 0..2 {
        b.add_osdi_instance("series", &[], &[], &[], &[a, GROUND], 25.)?;
    }
    let mut c = b.build()?;
    c.configure_tral(Some(Default::default()));
    let zero = c.initial();
    c.begin_tral(None, 0., false);
    c.charges_at(0., &zero)?;
    let image = c.finish_tral().unwrap();
    c.begin_tral(Some(&image), 1., false);
    let mut failed = vec![false; zero.len()];
    failed[mid.0] = true;
    let mut w = c.workspace.lock().unwrap();
    let native = w.native.as_mut().unwrap();
    assert!(native.has_latent());
    assert!(!wake_failed_rows(native, &failed));
    assert!(native.has_latent());
    assert_eq!(native.tral_stats.defect_wakes, 0);
    failed[a.0] = true;
    assert!(wake_failed_rows(native, &failed));
    assert!(!native.has_latent());
    assert_eq!(native.tral_stats.defect_wakes, 1);
    Ok(())
}

#[test]
fn reduced_newton_restarts_small_steps_after_tral_wake() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    b.set_newton_tolerances(1e-6, 1e-12, 2e-4)?;
    let [p, q, mid] = ["p", "q", "mid"].map(|name| b.node(name));
    for pin in [p, q] {
        b.resistor(pin, GROUND, 1000.);
        b.resistor(pin, mid, 500.);
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, GROUND], 27.)?;
    }
    let circuit = b.build()?;
    let k = 2_f64.powi(20);
    // The zero-bias affine stamps miss kQ = v². Equal drives wake
    // both devices together, then the next small step still misses KCL.
    // Opposing drives keep q near zero until the correction at p wakes it.
    for (history, wakes) in [([1e-7, 1e-7, 0.], 1), ([2e-7, -1e-7, 0.], 2)] {
        let mut c = circuit.worker_clone()?;
        c.reduced_newton = true;
        c.configure_tral(Some(TralConfig::default()));
        c.begin_tral(None, 0., false);
        c.charges_at(0., &[0.; 3])?;
        let anchor = c.finish_tral().unwrap();
        c.begin_tral(Some(&anchor), 1. / k, false);
        let (x, report) = c.reduced_stage(1. / k, &[0.; 3], k, &history)?.unwrap();
        let stats = c.tral_stats();
        assert_eq!((stats.defect_wakes, stats.wake_events), (wakes, 2));
        assert_eq!(report.iterations, 3);
        assert!(report.balance.is_some());
        for i in [p.0, q.0] {
            let residual =
                (1e-3 + 2_f64.powi(-26) + x[i]) * x[i] + (x[i] - x[mid.0]) / 500. - history[i];
            assert!(residual.abs() <= 1e-12);
        }
        assert_eq!(c.newton_timing().condense_fallbacks, 0);
    }
    Ok(())
}

#[test]
fn reduced_newton_screens_cancelled_pivot_even_at_zero_residual() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, stub] = ["a", "stub"].map(|name| b.node(name));
    b.current(GROUND, a, Source::Dc(0.));
    b.resistor(a, stub, 1.);
    b.resistor(a, GROUND, 1e12);
    let c = b.build()?;
    assert!(c.reduced_stage(0., &[0.; 2], 1., &[0.; 2])?.is_none());
    assert_eq!(c.newton_timing().condense_fallbacks, 1);
    Ok(())
}

#[test]
fn reduced_newton_only_attaches_replayable_native_samples() -> Result<()> {
    for (model, reusable) in [("tnom", true), ("time_charge", false)] {
        let mut b = CircuitBuilder::with_mock_model(model)?;
        b.set_osdi_bypass(false);
        let [a, mid] = ["a", "mid"].map(|name| b.node(name));
        b.resistor(a, mid, 100.);
        b.resistor(mid, GROUND, 100.);
        b.add_osdi_instance("resistor", &[], &[], &[], &[a, GROUND], 25.)?;
        let mut c = b.build()?;
        let (_, report) = c.reduced_stage(0., &[0.; 2], 1., &[0.; 2])?.unwrap();
        assert_eq!(report.balance.unwrap().generation.is_some(), reusable);
        assert!(c.tral_arena_stats()[0].active_evals > 0);
        c.configure_tral(Some(Default::default()));
        assert!(c.workspace.lock().unwrap().reduced.is_none());
        assert_eq!(c.tral_arena_stats()[0].active_evals, 0);
    }
    Ok(())
}

#[test]
fn reduced_tral_mixed_mos1_keeps_refreshed_charge_and_replays_stale_midpoint() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    let [p, d, mid] = ["p", "d", "mid"].map(|name| b.node(name));
    b.add_osdi_instance("quadratic", &[], &[], &[], &[p, GROUND], 27.)?;
    b.mos1(Mos1::new(crate::MosType::Nmos, d, d, GROUND, GROUND));
    b.resistor(d, mid, 1024.);
    b.resistor(mid, GROUND, 1024.);
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.configure_tral(Some(TralConfig::default()));
    let zero = c.initial();
    c.begin_tral(None, 0., false);
    c.charges_at(0., &zero)?;
    let image = c.finish_tral().unwrap();
    c.begin_tral(Some(&image), 1., false);
    // The zero-bias affine law gives Q = 0 even at the displaced solution.
    let history = [2f64.powi(-56), 0., 0.];
    let solve = || c.reduced_stage(1., &zero, 2f64.powi(20), &history);
    let (x, report) = solve()?.unwrap();
    assert!(report.balance.as_ref().unwrap().generation.is_none());
    let q = 2f64.powi(-20) * x[p.0] * x[p.0];
    assert_ne!(q, 0.);
    let before = c.tral_stats();
    let end = c.sample_endpoint(1., &x, report, true)?;
    assert_eq!(c.tral_stats(), before);
    assert_eq!(end.charge[p.0].to_bits(), q.to_bits());
    assert_eq!(
        end.native_truncation.unwrap()[x.len()].to_bits(),
        q.to_bits()
    );

    let (midpoint, report) = solve()?.unwrap();
    c.charges_at(1., &zero)?;
    let mut stored = [0.; 3];
    c.stage_history(1., &midpoint, report, &mut stored, None, |_, q| q)?;
    assert_eq!(stored[p.0].to_bits(), q.to_bits());
    assert_eq!(c.tral_stats().wake_events, 0);
    Ok(())
}

#[test]
fn reduced_tral_shared_row_retains_charge_below_affine_roundoff() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("quadratic")?;
    let [p, n, mid] = ["p", "n", "mid"].map(|name| b.node(name));
    let bias = 2f64.powi(-45);
    for pin in [p, n] {
        b.voltage(pin, GROUND, Source::Dc(bias));
    }
    b.resistor(mid, GROUND, 1024.);
    for pin in [n, GROUND] {
        b.add_osdi_instance("quadratic", &[], &[], &[], &[p, pin], 27.)?;
    }
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.configure_tral(Some(TralConfig::default()));
    let mut x = c.initial();
    x[p.0] = bias;
    x[n.0] = bias - 2f64.powi(-12);
    c.begin_tral(None, 0., false);
    c.charges_at(0., &x)?;
    let image = c.finish_tral().unwrap();
    c.begin_tral(Some(&image), 1., false);
    // The first device's tangent gives -2^-44 at zero branch voltage.
    // Its native charge vanishes, exposing the second device's 2^-110.
    x[n.0] = bias;
    let (x, report) = c.reduced_stage(1., &x, 1., &[0.; 5])?.unwrap();
    let end = c.sample_endpoint(1., &x, report, true)?;
    let local = end.native_truncation.unwrap();
    assert_eq!(local[x.len()], 0.);
    assert_eq!(local[x.len() + 2], 2f64.powi(-110));
    assert_eq!(end.charge[p.0], local[x.len() + 2]);
    assert_eq!(c.tral_stats().wake_events, 0);
    Ok(())
}

fn anchored_endpoint_bank(
    mut b: CircuitBuilder,
    count: usize,
    workers: usize,
) -> Result<(Circuit, TralImage, Vec<f64>)> {
    let [still, moving, rail, mid] = ["still", "moving", "rail", "mid"].map(|s| b.node(s));
    let bias = 2f64.powi(-12);
    b.voltage(still, GROUND, Source::Dc(bias));
    b.voltage(moving, GROUND, Source::Dc(bias + 2f64.powi(-22)));
    b.voltage(rail, GROUND, Source::Dc(bias));
    b.resistor(mid, GROUND, 1024.);
    for i in 0..count {
        let pin = if i % 8 == 3 { moving } else { still };
        b.add_osdi_instance("quadratic", &[], &[], &[], &[pin, rail], 27.)?;
    }
    let mut c = b.build()?;
    c.reduced_newton = true;
    c.set_osdi_workers(workers);
    c.configure_tral(Some(Default::default()));
    let mut x = c.initial();
    for pin in [still, moving, rail] {
        x[pin.0] = bias;
    }
    c.begin_tral(None, 0., false);
    c.charges_at(0., &x)?;
    let image = c.finish_tral().unwrap();
    Ok((c, image, x))
}

#[test]
fn reduced_tral_indexed_endpoint_skips_stationary_rail_writers_zero_ulp() -> Result<()> {
    // Twenty full batches of displaced survivors, then a partial batch.
    let count = 20 * 16 * 8 + 5;
    let run = |workers| -> Result<_> {
        let b = CircuitBuilder::with_mock_model("quadratic")?;
        let (c, image, guess) = anchored_endpoint_bank(b, count, workers)?;
        c.begin_tral(Some(&image), 1., false);
        let before = c.tral_arena_stats();
        let (x, report) = c
            .reduced_stage(1., &guess, 1., &vec![0.; guess.len()])?
            .unwrap();
        assert!(report
            .balance
            .as_ref()
            .unwrap()
            .refreshed_generation
            .is_some());
        let stats = c.tral_stats();
        assert_eq!((stats.wake_events, stats.certify_evals), (0, 0));
        let end = c.sample_endpoint(1., &x, report, true)?;
        assert_eq!(stats, c.tral_stats());
        let local = end.native_truncation.unwrap();
        let next = c.finish_tral().unwrap();
        for (i, (a, b)) in before.iter().zip(c.tral_arena_stats()).enumerate() {
            let moving = i % 8 == 3;
            assert_eq!(b.active_evals - a.active_evals, u64::from(moving));
            let q = if moving { 2f64.powi(-64) } else { 0. };
            assert_eq!(local[x.len() + 2 * i], q);
            assert_eq!(local[x.len() + 2 * i + 1], -q);
            assert!(Arc::ptr_eq(
                image.anchors[i].as_ref().unwrap(),
                next.anchors[i].as_ref().unwrap()
            ));
        }
        let bits: Vec<_> = x
            .iter()
            .chain(&end.flow)
            .chain(&end.charge)
            .chain(local.iter())
            .map(|v| v.to_bits())
            .collect();
        Ok((bits, stats))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn reduced_tral_indexed_endpoint_propagates_compacted_batch_failure() -> Result<()> {
    // The V1 fixture stops at t=42 only on a four-lane call. Each
    // original tile has two moving devices, separated by latent hits.
    let library = crate::native::build_dir().join("endpoint_probe.osdi");
    crate::native::compile(
        &std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/support/mock_quadratic.c"),
        &library,
        &["-DMOCK_BATCH", "-DBATCH_PROBE"],
    );
    for workers in [1, 20] {
        let mut b = CircuitBuilder::new();
        // SAFETY: the in-tree fixture implements the V1 lane contract.
        unsafe { b.load_osdi_library(&library)? };
        let (c, image, guess) = anchored_endpoint_bank(b, 32, workers)?;
        {
            let w=c.workspace.lock().unwrap();
            for arena in &mut w.native.as_ref().unwrap().pool.lock().unwrap().devices {arena.set_batch_policy(zams_osdi::BatchPolicy::Native);}
        }
        c.begin_tral(Some(&image), 42., false);
        let result = c.reduced_stage(42., &guess, 1., &vec![0.; guess.len()]);
        assert!(result.is_err_and(|err| is_fatal_osdi_error(&err)));
        assert_eq!(c.newton_timing().condense_fallbacks, 0);
    }
    Ok(())
}

#[test]
fn reduced_newton_reuses_schur_and_refreshes_interior_history() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, mid, z] = ["in", "mid", "out"].map(|name| b.node(name));
    b.current(GROUND, a, Source::Dc(1e-4));
    b.resistor(a, mid, 100.);
    b.resistor(mid, z, 100.);
    b.capacitor(mid, GROUND, 1e-12);
    b.resistor(z, GROUND, 100.);
    b.diode(z, GROUND, 1e-12, 0.026);
    let mut c = b.build()?;
    let full = c.worker_clone()?;
    c.reduced_newton = true;
    c.condense = true;
    let matrix = || {
        c.workspace
            .lock()
            .unwrap()
            .matrix
            .value_bits()
            .collect::<Vec<_>>()
    };
    let before = matrix();
    for (k, current) in [(1e10, 0.), (1e10, 1e-5), (2e10, 1e-5), (1e10, 0.)] {
        let history = [0., current, 0.];
        let (expected, _) = full.stage(0., &[0.; 3], k, &history, &Backend::Sparse)?;
        // Bypass the dispatch entirely to check the unmodified Newton
        // equations against the default path on an eligible topology.
        let (baseline, _) = full
            .newton(
                0.,
                &[0.; 3],
                Equation::Transient(k, &history),
                &Backend::Sparse,
                &mut None,
                &AtomicBool::new(false),
            )
            .map_err(|failure| failure.cause)?;
        assert!(expected
            .iter()
            .zip(baseline)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        let (actual, _) = c.stage(0., &[0.; 3], k, &history, &Backend::Sparse)?;
        assert!(expected
            .iter()
            .zip(actual)
            .all(|(a, b)| (a - b).abs() < 1e-12));
        assert_eq!(matrix(), before);
    }
    let w = c.workspace.lock().unwrap();
    assert!(w.condense.is_none() && w.sparse.sparse[0].is_none());
    let plan = w.reduced.as_ref().unwrap();
    assert_eq!(plan.interior, [mid.0]);
    let stats = plan.phases();
    assert_eq!(stats.cache_misses, 2);
    assert_eq!(stats.rhs_reductions, 4);
    assert_eq!(stats.endpoint_expansions, 4);
    Ok(())
}

#[test]
fn reduced_newton_private_pair_history_bypasses_full_matrix() -> Result<()> {
    for mesh in [false, true] {
        let mut b = CircuitBuilder::with_mock_model("series2")?;
        let input = b.node("in");
        let out = b.node("out");
        b.current(GROUND, input, Source::Dc(1e-4));
        if mesh {
            let mid = b.node("mid");
            b.resistor(input, mid, 30.);
            b.capacitor(mid, GROUND, 1e-12);
            b.resistor(mid, out, 40.);
        } else {
            b.resistor(input, out, 70.);
        }
        b.add_osdi_instance("series", &[], &[], &[], &[out, GROUND], 25.)?;
        let tap = Node(b.init.len() - 1);
        b.capacitor(tap, GROUND, 2e-12);
        let mut c = b.build()?;
        let full = c.worker_clone()?;
        c.condense = true;
        c.reduced_newton = true;
        let matrix = || {
            c.workspace
                .lock()
                .unwrap()
                .matrix
                .value_bits()
                .collect::<Vec<_>>()
        };
        let before = matrix();
        let guess = vec![0.; c.core.init.len()];
        let mut history = guess.clone();
        let mut timings = crate::profiling::StageTimings::default();
        for source in [1e-5, 2e-5] {
            history[tap.0] = source;
            let stage = |c: &Circuit| c.stage(0., &guess, 1e9, &history, &Backend::Sparse);
            let (expected, _) = stage(&full)?;
            let (actual, _) = timings.measure(|| stage(&c))?;
            assert!(actual
                .iter()
                .zip(expected)
                .all(|(a, b)| (a - b).abs() < 1e-12));
            assert_eq!(matrix(), before);
        }
        let w = c.workspace.lock().unwrap();
        assert_eq!(w.timing.condensed_rows, 2 + usize::from(mesh));
        assert_eq!(w.timing.condense_fallbacks, 0);
        assert!(w.condense.is_none() && w.sparse.sparse[0].is_none());
        let plan = w.reduced.as_ref().unwrap();
        assert_eq!(plan.private_count, 1);
        assert_eq!(plan.phases().endpoint_expansions, if mesh { 2 } else { 0 });
        let profile = w.reduced_profile.as_ref().unwrap();
        assert!(profile.active && profile.active_osdi > 0);
        assert_eq!(profile.timings.tral_active_blocks, profile.active_osdi);
    }
    Ok(())
}

fn biased_series(capacitive: bool) -> Result<(Circuit, Node, Vec<f64>)> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let [out, reference] = ["out", "ref"].map(|s| b.node(s));
    let branch = b.voltage(reference, GROUND, Source::Dc(1.));
    b.add_osdi_instance("series", &[], &[], &[], &[out, reference], 25.)?;
    if capacitive {
        // At k = 2^40, k*C = 2^20. The current moves out by only
        // 2^-54 V at a 1 V common bias, with zero charge history.
        b.capacitor(out, reference, 2_f64.powi(-20));
        b.current(reference, out, Source::Dc(2_f64.powi(-34)));
    } else {
        b.set_newton_tolerances(1e-6, 1e-24, 1e-6)?;
        b.current(reference, out, Source::Dc(1e-20));
    }
    let c = b.build()?;
    let mut bias = vec![1.; c.core.init.len()];
    bias[branch.0] = 0.;
    Ok((c, out, bias))
}

#[test]
fn transient_source_update_uses_incident_charge_roundoff_only_in_reduced_mode() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_resistor()?;
    let [pin, load] = ["pin", "load"].map(|name| b.node(name));
    let branch = b.voltage(pin, GROUND, Source::Dc(1.));
    b.capacitor(pin, GROUND, 2_f64.powi(-20));
    b.add_osdi_instance("resistor", &[], &[], &[], &[load, GROUND], 25.)?;
    let mut c = b.build()?;
    let k = 2_f64.powi(40);
    let stored = 2_f64.powi(20);
    let history = [stored, 0., 0.];
    // One ulp of k*Q exceeds abstol. A larger branch error must still
    // take a second Newton iteration even on the reduced fallback.
    for (reduced, ulps, iterations) in [(false, 1., 2), (true, 1., 1), (true, 32., 2)] {
        c.reduced_newton = reduced;
        let mut guess = [1., 0., 0.];
        guess[branch.0] = ulps * f64::EPSILON * stored;
        // The dense solve isolates the update test from the direct
        // sparse solver's independent near-endpoint chord check.
        let (y, report) = c
            .newton(
                0.,
                &guess,
                Equation::Transient(k, &history),
                &Backend::Auto,
                &mut None,
                &AtomicBool::new(false),
            )
            .map_err(|e| e.cause)?;
        assert_eq!(report.iterations, iterations, "{reduced} {ulps}");
        assert!(report.balance.is_some());
        assert_eq!(y[branch.0], 0.);
    }
    Ok(())
}

#[test]
fn reduced_newton_class_b_physical_roundoff() -> Result<()> {
    let (mut c, out, bias) = biased_series(true)?;
    let k = 2_f64.powi(40);
    let history = vec![0.; bias.len()];
    let full = c.worker_clone()?;
    c.reduced_newton = true;
    let stage = |c: &Circuit| c.stage(0., &bias, k, &history, &Backend::Sparse);
    let (expected, _) = stage(&full)?;
    let (actual, _) = stage(&c)?;
    assert!(actual
        .iter()
        .zip(&expected)
        .all(|(a, b)| (a - b).abs() <= f64::EPSILON));
    let timing = c.newton_timing();
    assert_eq!(timing.condense_fallbacks, 0);
    assert_eq!(timing.condensed_rows, 2);
    assert_eq!(timing.osdi_newton_evals, 1);
    let w = c.workspace.lock().unwrap();
    let plan = w.reduced.as_ref().unwrap();
    // The physical contact is 1/1024 S. A Schur tangent would instead
    // see the conductance through all three series resistors.
    let floor = w.transient_roundoff(out.0, &actual, &c.core, Some((plan, k, &plan.factored)));
    assert_eq!(
        floor,
        Some(8. * f64::EPSILON * (2. * (2_f64.powi(20) + 1. / 1024.)))
    );
    assert_eq!(
        floor,
        full.workspace
            .lock()
            .unwrap()
            .transient_roundoff(out.0, &expected, &full.core, None)
    );
    Ok(())
}

#[test]
fn frozen_class_b_endpoint_uses_physical_roundoff() -> Result<()> {
    let (mut c, out, mut guess) = biased_series(true)?;
    c.reduced_newton = true;
    c.chord_depth = 3;
    // Force a nonterminal first correction. At the final 1 V common
    // bias the remaining current would move the node by only 2^-54 V.
    guess[out.0] += 0.005;
    let history = vec![0.; guess.len()];
    let (x, report) = c
        .reduced_stage(0., &guess, 2_f64.powi(40), &history)?
        .unwrap();
    assert_eq!(x[out.0], 1.);
    assert!(report.metrics.reused_factor);
    assert!(report.balance.unwrap().flow[out.0].abs() > c.current_tolerance());
    assert_eq!(c.newton_timing().osdi_newton_evals, 1);
    Ok(())
}

#[test]
fn late_newton_tolerances_reach_native_setup_and_worker_replays() -> Result<()> {
    let mut builder = CircuitBuilder::with_mock_model("simparam")?;
    let out = builder.node("out");
    builder.current(GROUND, out, Source::Dc(2.));
    for key in ["abstol", "vntol"] {
        builder.add_osdi_instance(
            "simparam",
            &[],
            &[("key".into(), key.into())],
            &[],
            &[out, GROUND],
            27.,
        )?;
    }
    let (abstol, vntol) = (2.5e-14, 3.75e-8);
    builder.set_newton_tolerances(1e-4, abstol, vntol)?;
    let circuit = builder.build()?;
    for c in [circuit.worker_clone()?, circuit] {
        let bias = c.dc(0., &Backend::Sparse)?;
        for (i, expected) in [abstol, vntol].into_iter().enumerate() {
            let [value] = c.dc_opvars(i, &bias, ["value"])?;
            assert_eq!(value.map(f64::to_bits), Some(expected.to_bits()));
        }
    }
    Ok(())
}

#[test]
fn reduced_newton_class_b_refreshes_shared_builtin_and_native_slopes() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    // SAFETY: the repository's resistor fixture implements the OSDI ABI.
    unsafe { b.load_osdi_library(crate::mock_fixture::compile_mock("tnom"))? };
    let out = b.node("out");
    b.add_osdi_instance("series", &[], &[], &[], &[out, GROUND], 25.)?;
    b.add_osdi_instance("resistor", &[], &[], &[], &[out, GROUND], 25.)?;
    b.capacitor(out, GROUND, 1e-12);
    b.diode(out, GROUND, 1e-16, 0.026);
    b.mos1(Mos1::new(crate::MosType::Nmos, out, out, GROUND, GROUND));
    let c = b.build()?;
    let k = 1e9;
    let mut guess = c.initial();
    for current in [2e-4, 1.3e-3, 2e-4] {
        let mut history = vec![0.; guess.len()];
        history[out.0] = current;
        (guess, _) = c.reduced_stage(0., &guess, k, &history)?.unwrap();
        let w = c.workspace.lock().unwrap();
        let plan = w.reduced.as_ref().unwrap();
        let mut diag = k * 1e-12 + c.core.diodes[0].operating_point(&plan.x).2;
        // The drain and gate share the same row and column.
        let mos = &w.prepared[0].out;
        for pin in [0, 1, 4, 5] {
            diag += mos.jf[pin] + k * mos.jq[pin];
        }
        diag += 1. / 1024.;
        diag += 1. / 1000.;
        let mut physical = plan.physical_row(&c.core, k, out.0).unwrap();
        assert_eq!(physical.next().unwrap().1.to_bits(), diag.to_bits());
        assert_eq!(physical.next().unwrap().1, -1. / 1024.);
    }
    Ok(())
}

#[test]
fn reduced_newton_class_b_rejects_corrupted_history() -> Result<()> {
    let (c, out, bias) = biased_series(true)?;
    let k = 2_f64.powi(40);
    let mut history = vec![0.; bias.len()];
    let (x, report) = c.reduced_stage(0., &bias, k, &history)?.unwrap();
    let balance = report.balance.unwrap();
    assert_eq!(balance.builtin_charge[out.0], 0.);
    assert!(balance.flow[out.0].abs() > c.current_tolerance());
    let mut w = c.workspace.lock().unwrap();
    let plan = w.reduced.take().unwrap();
    history[out.0] = 1e-7;
    let (balance, woke) =
        c.reduced_balance(&mut w, 0., ReducedEndpoint::Sample(&x), &history, &plan, k)?;
    assert!(balance.is_none() && !woke);
    Ok(())
}

#[test]
fn reduced_newton_fails_balance_after_two_small_steps() -> Result<()> {
    // Without storage the same sub-ulp voltage motion cannot excuse
    // a persistent DC imbalance.
    let (c, _, bias) = biased_series(false)?;
    let mut w = c.workspace.lock().unwrap();
    let mut plan = ReducedNewton::build(&c, 1, &w.matrix).unwrap();
    let history = vec![0.; bias.len()];
    assert!(matches!(
        plan.solve(
            &c,
            &mut w,
            0.,
            &bias,
            1.,
            ReducedHistory {
                rhs: &history,
                iteration: &[]
            }
        ),
        Err(ReducedFailure::Balance)
    ));
    assert_eq!(w.reduced_native_passes, 2);
    Ok(())
}

#[test]
fn reduced_newton_preserves_strict_dc_corrections_at_zero_ulp() -> Result<()> {
    // Unrefined sparse substitution loses the tiny first voltage.
    // Nonlinear storage engages Newton without changing the DC tangent.
    let mut b = CircuitBuilder::new();
    let [a, d] = ["a", "d"].map(|name| b.node(name));
    let tiny = 2_f64.powi(-60);
    b.resistor(a, GROUND, 1.);
    b.vccs(a, GROUND, d, GROUND, 1.);
    b.vccs(d, GROUND, a, GROUND, 1.);
    b.vccs(d, GROUND, d, GROUND, tiny);
    b.current(GROUND, a, Source::Dc(1.));
    b.nonlinear_capacitor(NonlinearCapacitor::new(a, GROUND, 0.2, 0.05));
    let circuit = b.build()?;
    let mut reference = None;
    for enabled in [false, true] {
        let mut c = circuit.worker_clone()?;
        c.reduced_newton = enabled;
        c.workspace.lock().unwrap().newton_scratch.dc_trace = Some(Vec::new());
        let root = c.dc_newton(
            0.,
            &[0.; 2],
            &Backend::Sparse,
            DcTerms::CLEAN,
            &AtomicBool::new(false),
        )?;
        let mut w = c.workspace.lock().unwrap();
        if enabled {
            assert_eq!(w.newton_scratch.dc_csc, [1., 1., 1., tiny]);
        }
        let mut trace = w.newton_scratch.dc_trace.take().unwrap();
        assert_eq!(trace[1], [(-tiny).to_bits(), 1_f64.to_bits()]);
        trace.push(root.iter().map(|v| v.to_bits()).collect());
        assert_eq!(reference.get_or_insert_with(|| trace.clone()), &trace);
    }
    Ok(())
}

#[test]
fn reduced_newton_disabled_matches_full_newton_bits() -> Result<()> {
    let (mut c, out, bias) = biased_series(true)?;
    c.reduced_newton = false;
    let full = c.worker_clone()?;
    let mut history = vec![0.; bias.len()];
    for k in [2_f64.powi(40), 1e9] {
        let (actual, _) = c.stage(0., &bias, k, &history, &Backend::Sparse)?;
        let (expected, _) = full
            .newton(
                0.,
                &bias,
                Equation::Transient(k, &history),
                &Backend::Sparse,
                &mut None,
                &AtomicBool::new(false),
            )
            .unwrap();
        assert!(actual
            .iter()
            .zip(expected)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
        history[out.0] = 0.125;
    }
    assert_eq!(c.workspace.lock().unwrap().reduced_native_passes, 0);
    Ok(())
}

#[test]
fn reduced_newton_profiles_private_expansion_retry() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let out = b.node("out");
    b.current(GROUND, out, Source::Dc(1e-5));
    b.add_osdi_instance("series", &[], &[], &[], &[out, GROUND], 25.)?;
    let mut c = b.build()?;
    c.reduced_newton = true;
    let mut timings = crate::profiling::StageTimings::default();
    let stage = || c.stage(0., &[0.; 3], 1e9, &[0.; 3], &Backend::Sparse);
    let (expected, _) = timings.measure(stage)?;
    // Simulate a missing output block after a successful reduced stage.
    // The full retry must restore the device and report exactly one miss.
    {
        let mut w = c.workspace.lock().unwrap();
        w.reduced.as_mut().unwrap().private_dx.clear();
    }
    let (actual, _) = timings.measure(stage)?;
    assert!(actual
        .iter()
        .zip(expected)
        .all(|(a, b)| (a - b).abs() < 1e-12));
    assert_eq!(c.newton_timing().condense_fallbacks, 1);
    let w = c.workspace.lock().unwrap();
    let profile = w.reduced_profile.as_ref().unwrap();
    assert!(profile.active && !profile.pending);
    assert_eq!(
        profile.fallbacks,
        FallbackCounts {
            private_expand: 1,
            ..Default::default()
        }
    );
    Ok(())
}

#[test]
fn reduced_newton_private_osdi_rows_use_full_newton() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("series2")?;
    let [a, mid, z] = ["in", "mid", "out"].map(|name| b.node(name));
    b.voltage(a, GROUND, Source::Pwl(vec![(0., 0.), (1e-9, 0.1)]));
    b.resistor(a, mid, 100.);
    b.resistor(mid, z, 100.);
    b.capacitor(mid, GROUND, 1e-12);
    b.add_osdi_instance("series", &[], &[], &[], &[z, GROUND], 25.)?;
    // A second device consumes the first device's private tap.
    // Neither device can eliminate that shared row independently.
    let tap = Node(b.init.len() - 1);
    b.add_osdi_instance("series", &[], &[], &[], &[tap, GROUND], 25.)?;
    let c = b.build()?;
    assert_eq!(
        ReducedNewton::build(&c, 1, &c.workspace.lock().unwrap().matrix).unwrap_err(),
        "ClassC_osdi_ownership"
    );
    let run = |reduced_newton| -> Result<_> {
        let config = crate::Config {
            reduced_newton,
            ..Default::default()
        };
        let mut sim = crate::Simulator::new(c.worker_clone()?, config, vec![], true)?;
        sim.advance(1e-10)?;
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(false)?, run(true)?);
    Ok(())
}

fn mixed_circuit(passives: bool) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [input, out, sense] = ["in", "out", "sense"].map(|s| b.node(s));
    b.voltage(input, GROUND, Source::Dc(0.5));
    b.current(GROUND, out, Source::Pwl(vec![(0., 0.), (1., 1e-5)]));
    b.vcvs(sense, GROUND, out, GROUND, 2.);
    // Exactly the same stencil as the grounded 2 kOhm resistor below.
    b.vccs(out, GROUND, out, GROUND, 0.0005);
    b.diode(out, GROUND, 1e-12, 0.026);
    b.nonlinear_capacitor(NonlinearCapacitor::new(out, input, 2e-9, 3e-9));
    if passives {
        b.resistor(input, out, 1000.);
        b.resistor(out, GROUND, 2000.);
        b.capacitor(out, GROUND, 1e-9);
        b.capacitor(input, out, 4e-9);
        b.capacitor(out, input, 5e-9);
    }
    b.build()
}

#[test]
fn passive_rc_plus_independent_active_stamps_reconstruct_jacobians() -> Result<()> {
    let full = mixed_circuit(true)?;
    let active = mixed_circuit(false)?;
    let split = full.passive_linear_decomposition();
    assert_eq!(
        split.active,
        ActiveStampSummary {
            diodes: 1,
            devices: 1,
            voltage_sources: 1,
            current_sources: 1,
            controlled_sources: 2,
            ..Default::default()
        }
    );
    for bias in [-0.2, 0., 0.45] {
        let x = [0.5, bias, 2. * bias, 0., 0.];
        let (g, c) = full.transient_jacobians(0.25, &x)?;
        let (ga, ca) = active.transient_jacobians(0.25, &x)?;
        for (expected, mut sum, linear) in [(g, ga, &split.g_lin), (c, ca, &split.c_lin)] {
            for &(i, j, value) in linear {
                sum.add(i, j, value);
            }
            for i in 0..x.len() {
                for j in 0..x.len() {
                    let diff = (sum.get(i, j) - expected.get(i, j)).abs();
                    assert!(diff < 1e-13, "bias={bias}, ({i},{j}) diff={diff}");
                }
            }
        }
    }
    Ok(())
}

#[test]
fn passive_stiff_resistor_keeps_branch_current_equation() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    b.resistor(p, n, 1e-7);
    b.nonlinear_capacitor(NonlinearCapacitor::new(n, GROUND, 1e-9, 1e-9));
    let c = b.build()?;
    let split = c.passive_linear_decomposition();
    assert_eq!(
        split.g_lin,
        [
            (0, 2, 1.),
            (1, 2, -1.),
            (2, 0, 1.),
            (2, 1, -1.),
            (2, 2, -1e-7)
        ]
    );
    assert!(split.c_lin.is_empty());
    assert_eq!(split.active.devices, 1);
    Ok(())
}

#[test]
fn behavioral_rc_stays_active_even_at_a_linear_bias() -> Result<()> {
    struct TimedRc([Node; 2]);
    impl DeviceEval for TimedRc {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_resist(&self) -> bool {
            false // Linear in voltage, but time dependent.
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> crate::EvalFlags {
            let v = p.x[0] - p.x[1];
            let g = 1. + p.time;
            let c = 2. + p.time;
            s.f.copy_from_slice(&[g * v, -g * v]);
            s.q.copy_from_slice(&[c * v, -c * v]);
            s.jf.copy_from_slice(&[g, -g, -g, g]);
            s.jq.copy_from_slice(&[c, -c, -c, c]);
            Default::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let pins = [p, GROUND];
    b.device(Box::new(TimedRc(pins)));
    let voltages = [-1., 0., 1.];
    b.tabulated_passive(
        crate::TabulatedPassive::resistor(pins, 300., &voltages, &[300.], &[1., 2., 4.])?,
        None,
    );
    b.tabulated_passive(
        crate::TabulatedPassive::capacitor(pins, 300., &voltages, &[300.], &[-1., 0., 3.])?,
        None,
    );
    let c = b.build()?;
    let split = c.passive_linear_decomposition();
    assert!(split.g_lin.is_empty() && split.c_lin.is_empty());
    assert_eq!(split.active.devices, 3);
    let (g, q) = c.transient_jacobians(0., &[0.])?;
    let (gt, qt) = c.transient_jacobians(1., &[0.])?;
    assert_eq!((g.get(0, 0), q.get(0, 0)), (1.5, 5.));
    assert_eq!((gt.get(0, 0), qt.get(0, 0)), (2.5, 6.));
    assert_eq!(split, c.passive_linear_decomposition());
    Ok(())
}

#[test]
fn passive_queries_preserve_circuit_results_zero_ulp() -> Result<()> {
    let run = |inspect| -> Result<Vec<u64>> {
        let c = mixed_circuit(true)?;
        if inspect {
            let _ = c.passive_linear_decomposition();
        }
        let x = c.dc(0., &Backend::Sparse)?;
        let mut bits: Vec<_> = x.iter().map(|v| v.to_bits()).collect();
        for t in [0., 0.25, 1.] {
            if inspect {
                let _ = c.passive_linear_decomposition();
                assert!(c.tral_block_activity_stats(&[], None)?.is_empty());
            }
            let (g, cap) = c.jacobians(t, &x)?;
            for matrix in [g, cap] {
                for i in 0..x.len() {
                    bits.extend((0..x.len()).map(|j| matrix.get(i, j).to_bits()));
                }
            }
            bits.extend(c.flow(t, &x)?.into_iter().map(f64::to_bits));
            let q = c.charges_at(t, &x)?;
            bits.extend(q.iter().map(|v| v.to_bits()));
            let history: Vec<_> = q.iter().map(|v| 1e6 * v).collect();
            let (y, _) = c.stage(t, &x, 1e6, &history, &Backend::Sparse)?;
            bits.extend(y.into_iter().map(f64::to_bits));
        }
        Ok(bits)
    };
    assert_eq!(run(false)?, run(true)?);
    Ok(())
}

#[test]
fn tral_activity_counts_each_instance_once_per_iteration() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("time_charge")?;
    let fixed = b.node("fixed");
    let moving = b.node("moving");
    for i in 0..65 {
        let pin = if i == 1 || i == 64 { moving } else { fixed };
        b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 27.)?;
    }
    let mut c = b.build()?;
    c.configure_tral(Some(Default::default()));
    c.begin_tral(None, 0., false);
    c.charges_at(0., &[0., 0.])?;
    let anchor = c.finish_tral().unwrap();
    c.begin_tral(Some(&anchor), 0.5, false);
    let before = c.tral_arena_stats();
    let x = [1e-4, 0.1];
    let q = c.charges_at(0.5, &x)?;
    let totals = c.tral_stats();
    let after = c.tral_arena_stats();
    // The first instance ran a time probe and still used its anchor.
    assert!(after[0].active_evals > before[0].active_evals);
    assert!(after[0].latent_hits > before[0].latent_hits);
    let block = |block, active, latent, idle| TralBlockActivityStats {
        block,
        active,
        latent,
        idle,
    };
    assert_eq!(
        c.tral_block_activity_stats(&before, None)?,
        [block(0, 1, 63, 0), block(1, 1, 0, 0)]
    );
    let ids: Vec<_> = (0..65)
        .map(|i| if i == 1 || i == 64 { 3 } else { 7 })
        .collect();
    assert_eq!(
        c.tral_block_activity_stats(&before, Some(&ids))?,
        [block(3, 2, 0, 0), block(7, 0, 63, 0)]
    );
    assert!(c
        .tral_block_activity_stats(&before, Some(&ids[1..]))
        .is_err());
    assert!(c.tral_block_activity_stats(&before[1..], None).is_err());
    let split = c.passive_linear_decomposition();
    assert!(split.g_lin.is_empty() && split.c_lin.is_empty());
    assert_eq!(split.active.osdi_instances, 65);
    assert_eq!(c.tral_stats(), totals);
    assert_eq!(c.tral_arena_stats(), after);
    let cached = c.charges_at(0.5, &x)?;
    assert!(cached
        .iter()
        .zip(q)
        .all(|(a, b)| a.to_bits() == b.to_bits()));
    assert_eq!(
        c.tral_block_activity_stats(&after, None)?,
        [block(0, 0, 0, 64), block(1, 0, 0, 1)]
    );
    c.finish_tral();
    c.configure_tral(None);
    assert!(c.tral_block_activity_stats(&after, None).is_err());
    Ok(())
}

#[test]
fn repeated_reduced_fallbacks_latch_without_changing_bits() -> Result<()> {
    use crate::{Config, Method, Simulator};
    // The current source feeds an RC, and the resistive island beside it has
    // a pivot that cancels to 1 pS. The reduced screen rejects that pivot in
    // every stage while the full matrix solves it.
    let h = 2_f64.powi(-20);
    let end = 24. * h;
    let build = || -> Result<Simulator> {
        let mut b = CircuitBuilder::new();
        let [a, stub, out] = ["a", "stub", "out"].map(|n| b.node(n));
        b.current(GROUND, a, Source::Dc(0.));
        b.resistor(a, stub, 1.);
        b.resistor(a, GROUND, 1e12);
        b.current(GROUND, out, Source::Pwl(vec![(0., 0.), (end, 1e-3)]));
        b.resistor(out, GROUND, 1e3);
        b.capacitor(out, GROUND, 1e-9);
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            max_step: h,
            initial_step: h,
            reduced_newton: true,
            ..Default::default()
        };
        Simulator::new(b.build()?, config, vec![], true)
    };
    let bits = |sim: &Simulator| sim.x.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
    // Clearing the streak before each step restores the old behavior, in
    // which every stage rebuilt the plan and failed again.
    let run = |sim: &mut Simulator, retry: bool| -> Result<Vec<Vec<u64>>> {
        let mut trace = Vec::new();
        while sim.time < end {
            if retry {
                sim.circuit.workspace.lock().unwrap().reset_reduced();
            }
            sim.step(end)?;
            trace.push(bits(sim));
        }
        Ok(trace)
    };

    let mut old = build()?;
    let start = old.circuit.sparse_calls().0;
    let expected = run(&mut old, true)?;
    let old_factors = old.circuit.sparse_calls().0 - start;
    let stages = old.circuit.newton_timing().condense_fallbacks;
    assert!(stages >= expected.len() as u64 && expected.len() == 24);

    let mut new = build()?;
    let start = new.circuit.sparse_calls().0;
    assert_eq!(run(&mut new, false)?, expected);
    let new_factors = new.circuit.sparse_calls().0 - start;
    assert_eq!(new.trajectory_hash, old.trajectory_hash);
    assert_eq!(new.circuit.newton_timing().condense_fallbacks, 2);
    assert_eq!(
        new.circuit.workspace.lock().unwrap().reduced_ineligible,
        Some("reduced_fallback_latched")
    );
    let latch = new
        .circuit
        .workspace
        .lock()
        .unwrap()
        .reduced_recovery
        .first_latch;
    assert_eq!(latch.map(|l| (l.cause, l.eta)), Some(("rank", None)));
    // Each failed stage factored the reduced matrix before giving up.
    assert_eq!(old_factors - new_factors, stages - 2);

    // One failure is not enough, and only an explicit reset clears the latch.
    let w = &mut *new.circuit.workspace.lock().unwrap();
    w.reset_reduced();
    assert_eq!((w.reduced_failures, w.reduced_ineligible), (0, None));
    w.record_reduced_failure();
    assert_eq!((w.reduced_failures, w.reduced_ineligible), (1, None));
    w.record_reduced_failure();
    w.record_reduced_failure();
    assert_eq!(w.reduced_failures, 2);
    assert!(!w.prepare_reduced(&old.circuit));
    Ok(())
}

#[test]
fn reduced_fallback_streak_follows_every_snapshot_kind() -> Result<()> {
    use crate::{Config, Simulator};
    let config = Config {
        reduced_newton: true,
        ..Default::default()
    };
    let deck = "I1 0 a PWL(0 0 1u 1m)\nR1 a 0 1k\nC1 a 0 1n";
    let build = || Simulator::new(crate::parse_netlist(deck)?, config.clone(), vec![], true);
    for streak in 0..=REDUCED_FAILURE_LIMIT {
        let mut sim = build()?;
        sim.advance(1e-7)?;
        let mut untagged = Vec::new();
        sim.save_analog(&mut untagged)?;
        sim.circuit.set_reduced_failures(streak);
        let live = sim.snapshot()?;
        let portable = sim.checkpoint(b"")?;
        let mut image = Vec::new();
        sim.save_analog(&mut image)?;
        // Images are unchanged unless there is something to record.
        assert_eq!(
            image.len() - untagged.len(),
            if streak == 0 { 0 } else { 16 }
        );

        let mut resumed = build()?;
        resumed.restart_analog(&image[..])?;
        let cloned = sim.worker_clone(&portable)?;
        let other = (streak + 1) % (REDUCED_FAILURE_LIMIT + 1);
        sim.circuit.set_reduced_failures(other);
        let replay = sim.replay(&live)?;
        // A replay owns its streak. The live workspace keeps its own.
        assert_eq!(sim.circuit.reduced_failures(), other);
        for circuit in [&resumed.circuit, &cloned.circuit, &replay.circuit] {
            assert_eq!(circuit.reduced_failures(), streak);
            let latched = circuit.workspace.lock().unwrap().reduced_ineligible;
            assert_eq!(latched.is_some(), streak == REDUCED_FAILURE_LIMIT);
        }
        sim.restore(&live)?;
        assert_eq!(sim.circuit.reduced_failures(), streak);
        sim.circuit.set_reduced_failures(other);
        sim.resume(&portable)?;
        assert_eq!(sim.circuit.reduced_failures(), streak);
    }
    Ok(())
}

// A resistive island whose pivot cancels to 1 pS. The reduced screen rejects
// it in every stage while the full matrix solves it.
fn always_rejected_island(b: &mut CircuitBuilder) {
    let [a, stub] = ["a", "stub"].map(|n| b.node(n));
    b.current(GROUND, a, Source::Dc(0.));
    b.resistor(a, stub, 1.);
    b.resistor(a, GROUND, 1e12);
}

#[test]
fn reduced_replay_from_an_equal_streak_never_touches_the_live_latch() -> Result<()> {
    use crate::{Config, Method, Simulator};
    let h = 2_f64.powi(-20);
    let end = 24. * h;
    let build = || -> Result<Simulator> {
        let mut b = CircuitBuilder::new();
        always_rejected_island(&mut b);
        let out = b.node("out");
        b.current(GROUND, out, Source::Pwl(vec![(0., 0.), (end, 1e-3)]));
        b.resistor(out, GROUND, 1e3);
        b.capacitor(out, GROUND, 1e-9);
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            max_step: h,
            initial_step: h,
            reduced_newton: true,
            ..Default::default()
        };
        Simulator::new(b.build()?, config, vec![], true)
    };
    let latched = |sim: &Simulator| {
        let w = sim.circuit.workspace.lock().unwrap();
        (w.reduced_failures, w.reduced_ineligible)
    };
    // Branch before the first step too, when only the configuration knows
    // that reduced Newton will run.
    for steps in 0..=3 {
        let mut control = build()?;
        let mut sim = build()?;
        for _ in 0..steps {
            control.step(end)?;
            sim.step(end)?;
        }
        let start = latched(&sim);
        let mark = sim.snapshot()?;
        let mut branch = sim.replay(&mark)?;
        assert_eq!(latched(&branch), start);
        while branch.time < end {
            branch.step(end)?;
        }
        assert_eq!(latched(&branch).0, REDUCED_FAILURE_LIMIT);
        assert_eq!(latched(&sim), start, "failures after {steps} steps");
        // A streak ending in the branch must stay there as well.
        branch.circuit.set_reduced_failures(0);
        assert_eq!(latched(&sim), start, "success after {steps} steps");

        let fallbacks = |sim: &Simulator| sim.circuit.newton_timing().condense_fallbacks;
        assert_eq!(fallbacks(&sim), fallbacks(&control));
        while control.time < end {
            control.step(end)?;
            sim.step(end)?;
            assert_eq!(latched(&sim), latched(&control));
        }
        assert_eq!(fallbacks(&sim), fallbacks(&control));
        assert_eq!(sim.trajectory_hash, control.trajectory_hash);
        assert_eq!(branch.trajectory_hash, control.trajectory_hash);
    }
    Ok(())
}

#[test]
fn adaptive_rejection_keeps_the_accepted_reduced_streak() -> Result<()> {
    use crate::{Config, Method, Simulator};
    // At h = previous_h = 1, Gear's k = 1.5 cancels the conductance at x and
    // the trial fails. The initial Euler step and the shorter retry succeed.
    let build = || -> Result<Simulator> {
        let mut b = CircuitBuilder::new();
        always_rejected_island(&mut b);
        let x = b.node("x");
        b.vccs(x, GROUND, x, GROUND, -1.5);
        b.capacitor(x, GROUND, 1.);
        let config = Config {
            method: Method::Gear2,
            backend: Backend::Sparse,
            initial_step: 1.,
            max_step: 1.,
            reduced_newton: true,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        assert_eq!(sim.step(1.)?.0.end, 1.);
        assert_eq!(sim.stats.rejection_reasons.newton, 0);
        Ok(sim)
    };
    // The rejected and the retried stage both fall back unless the accepted
    // streak is already latched. Only the retry extends that streak.
    for (streak, expected, after) in [(0, 2, 1), (1, 2, 2), (REDUCED_FAILURE_LIMIT, 0, 2)] {
        let mut sim = build()?;
        sim.circuit.set_reduced_failures(streak);
        let before = sim.circuit.newton_timing().condense_fallbacks;
        assert_eq!(sim.step(2.)?.0.end, 1.25);
        assert_eq!(sim.stats.rejection_reasons.newton, 1);
        let fallbacks = sim.circuit.newton_timing().condense_fallbacks - before;
        assert_eq!(
            (fallbacks, sim.circuit.reduced_failures()),
            (expected, after),
            "streak {streak}"
        );
    }
    Ok(())
}

#[test]
fn lte_retries_only_count_the_accepted_reduced_fallback() -> Result<()> {
    use crate::{Config, Method, Simulator};
    let mut b = CircuitBuilder::new();
    always_rejected_island(&mut b);
    let out = b.node("out");
    b.current(GROUND, out, Source::Pwl(vec![(0., 11.), (1., -3.)]));
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, 1.);
    let config = Config {
        method: Method::Gear2,
        backend: Backend::Sparse,
        initial_step: 1.,
        max_step: 1.,
        rtol: 1e-7,
        reduced_newton: true,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    let mark = sim.snapshot()?;
    let mut replay = sim.replay(&mark)?;
    for run in [&mut sim, &mut replay] {
        let before = run.circuit.newton_timing().condense_fallbacks;
        run.step(1.)?;
        assert!(run.stats.lte_rejected > 0);
        assert_eq!(run.stats.rejected, run.stats.lte_rejected);
        let fallbacks = run.circuit.newton_timing().condense_fallbacks - before;
        assert_eq!(fallbacks, run.stats.lte_rejected + 1);
        let w = run.circuit.workspace.lock().unwrap();
        assert_eq!((w.reduced_failures, w.reduced_ineligible), (1, None));
    }
    assert_eq!(sim.trajectory_hash, replay.trajectory_hash);
    Ok(())
}

#[test]
fn reduced_shape_is_observed_before_the_border_budget_declines() -> Result<()> {
    const PORTS: usize = 192;
    const N: usize = 8192;
    // One capacitor chain joins every net into a component whose border is
    // too wide. Optionally add a short net that still can be eliminated.
    for tail in [0, 3] {
        let mut b = CircuitBuilder::new();
        let ports: Vec<_> = (0..PORTS).map(|_| b.private_node()).collect();
        for &p in &ports {
            b.current(GROUND, p, Source::Dc(1e-4));
            b.resistor(p, GROUND, 1000.);
        }
        let mut prev = GROUND;
        for i in 0..N {
            let node = b.private_node();
            b.resistor(node, ports[i * PORTS / N], 100.);
            b.capacitor(node, prev, 1e-13);
            prev = node;
        }
        let mut prev = ports[0];
        for _ in 0..tail {
            let node = b.private_node();
            b.resistor(node, prev, 100.);
            b.capacitor(node, GROUND, 1e-13);
            prev = node;
        }
        let c = b.build()?;
        let w = c.workspace.lock().unwrap();
        let mut shape = None;
        let plan =
            ReducedNewton::build_observed(&c, 1, &w.matrix, &mut shape, w.mx_lanczos_disabled);
        if tail == 0 {
            assert_eq!(plan.unwrap_err(), "passive_border_budget");
        } else {
            assert_eq!(plan.unwrap().interior.len(), tail);
        }
        assert_eq!(
            shape,
            Some(ReducedShape {
                boundary_dim: PORTS + N,
                interior_dim: tail,
                private_rows: 0,
                retained_components: 1,
                retained_rows: N,
                max_comp_n: N,
                // Width before the retained border is discarded.
                max_comp_b: PORTS,
                // Only the two ends of the chain have fewer than three.
                deg12_remaining_rows: 2,
            })
        );
    }
    // A circuit that never reaches the partition has no shape to report.
    let c = crate::parse_netlist("I1 0 a 0\nR1 a 0 1\nS1 a 0 a 0 sw\n.model sw sw vt=1 ron=1")?;
    let mut shape = None;
    let w = c.workspace.lock().unwrap();
    assert!(
        ReducedNewton::build_observed(&c, 1, &w.matrix, &mut shape, w.mx_lanczos_disabled).is_err()
    );
    assert_eq!(shape, None);
    Ok(())
}

#[test]
fn auto_reduction_requires_a_large_dominant_interior_within_budget() -> Result<()> {
    use crate::ReducedMode;
    // Short chains hang between their own port and ground.
    let build = |ports: usize, chain: usize, wide: bool| -> Result<Circuit> {
        let mut b = CircuitBuilder::new();
        let mut last = Vec::new();
        for _ in 0..ports {
            let port = b.private_node();
            b.current(GROUND, port, Source::Dc(1e-4));
            b.resistor(port, GROUND, 1000.);
            let mut prev = port;
            for _ in 0..chain {
                let node = b.private_node();
                b.resistor(prev, node, 100.);
                b.capacitor(node, GROUND, 1e-13);
                prev = node;
            }
            last.push(prev);
        }
        if wide {
            for pair in last.windows(2) {
                b.capacitor(pair[0], pair[1], 1e-14);
            }
        }
        b.build()
    };
    for (ports, chain, wide, expected) in [
        (1, 2047, false, false),
        (1, 2048, false, true),
        (683, 3, false, true),
        // More than a quarter of the rows are ports.
        (1024, 2, false, false),
        // Joining the nets gives one component with too wide a border.
        (683, 3, true, false),
    ] {
        let c = build(ports, chain, wide)?;
        assert_eq!(
            ReducedMode::Auto.resolve(&c),
            expected,
            "{ports} {chain} {wide}"
        );
        // Resolving must not leave a plan or an ineligibility behind.
        let w = c.workspace.lock().unwrap();
        assert!(w.reduced.is_none() && w.reduced_ineligible.is_none());
        assert!(w.reduced_shape.is_none());
        drop(w);
        assert!(!ReducedMode::Off.resolve(&c) && ReducedMode::On.resolve(&c));
    }
    assert_eq!(ReducedMode::default(), ReducedMode::Off);

    let shape = |boundary_dim, interior_dim, retained_components| ReducedShape {
        boundary_dim,
        interior_dim,
        retained_components,
        ..Default::default()
    };
    assert!(shape(1024, 3072, 0).favors_reduction(4096));
    assert!(!shape(1025, 3071, 0).favors_reduction(4096));
    assert!(!shape(1024, 3072, 1).favors_reduction(4096));

    // Large, but the solver has no reduced form for a switch.
    let c = crate::parse_netlist("I1 0 a 0\nR1 a 0 1\nS1 a 0 a 0 sw\n.model sw sw vt=1 ron=1")?;
    assert!(!ReducedMode::Auto.resolve(&c));
    Ok(())
}

#[test]
fn lu_updates_match_the_workspace_refactor_count_across_evictions() -> Result<()> {
    use crate::{Config, Method, Simulator};
    // A nonlinear ladder drives every cached Newton path. The run toggles
    // reduction and drops caches, and no update may be lost or doubled.
    let build = |n: usize| -> Result<Circuit> {
        let mut b = CircuitBuilder::with_mock_model("quadratic")?;
        let mut prev = b.node("in");
        b.current(GROUND, prev, Source::Pwl(vec![(0., 0.), (1e-7, 1e-3)]));
        b.resistor(prev, GROUND, 1e4);
        for i in 0..n {
            let node = b.private_node();
            b.resistor(prev, node, 100.);
            b.capacitor(node, GROUND, 1e-12);
            if i % 16 == 0 {
                b.add_osdi_instance("quadratic", &[], &[], &[], &[node, GROUND], 27.)?;
            }
            prev = node;
        }
        b.build()
    };
    // Condensation needs at least 512 eliminated rows.
    let circuit = build(1200)?;
    let mut sources = std::collections::BTreeSet::new();
    for (reduced_newton, condense) in [(false, false), (true, false), (false, true)] {
        let config = Config {
            method: Method::TrBdf2,
            reduced_newton,
            condense,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let start = {
            let w = &mut *sim.circuit.workspace.lock().unwrap();
            w.observe_lu();
            w.sparse.lu_updates = LuUpdates::default();
            w.lu_calls.1
        };
        for i in 1..=8 {
            sim.advance(f64::from(i) * 1e-8)?;
            let w = &mut *sim.circuit.workspace.lock().unwrap();
            let (shape, u) = w.observe_lu();
            sources.insert(shape.source);
            let refactors = w.lu_calls.1 - start;
            assert!(refactors > 0);
            assert_eq!(u.identity + u.partial + u.full, refactors, "{shape:?}");
            // Without a pivoted retry every update has a static root.
            assert_eq!(u.root_m_hist.iter().sum::<u64>(), refactors);
            // Observation does not consume the totals.
            assert_eq!(w.observe_lu(), (shape, u));
            match i % 4 {
                1 => w.reset_reduced(),
                2 => w.drop_condense(),
                3 => w.sparse.reset_replay_caches(),
                _ => w.sparse.drop_linear_factors(),
            }
        }
    }
    assert!(sources.contains("reduced") && sources.contains("full"));
    assert!(
        sources.iter().any(|s| s.starts_with("condense")),
        "{sources:?}"
    );
    Ok(())
}

#[test]
fn lu_profile_lines_cannot_shadow_existing_keys() {
    let mut profile = ReducedProfile::default();
    assert_eq!(
        profile.shape_line(),
        "profile reduced_shape lu_source=unavailable lu_kind=unavailable factor_nnz=0 root_width=0 root_flops_pct=0.000"
    );
    profile.shape = Some(ReducedShape::default());
    profile.lu_updates.root_m_hist = [4, 3, 2, 1];
    let log = format!("{}\n{}\n", profile.shape_line(), profile.updates_line());
    assert!(log.contains(" deg12_remaining_rows=0 lu_source="));
    assert!(log.ends_with(" root_m_hist=[4,3,2,1]\n"));
    // Readers split the whole log at the first match of these.
    for key in [
        "sparse_refactors=",
        "sparse_factors=",
        "newton_iterations=",
        "accepted=",
        "rejected=",
        "phase=",
    ] {
        assert!(!log.contains(key), "{key}");
    }
    // One key=value token per field, as zrsb_run.py expects.
    for line in log.lines() {
        assert!(line.split(' ').skip(2).all(|t| t.matches('=').count() == 1));
    }
}
