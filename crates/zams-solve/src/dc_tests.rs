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

#[test]
fn watchdog_backtracks_until_terminal_residual_decreases() -> Result<()> {
    let c = one_port(|x| (x.powi(3) - 2. * x + 2., 3. * x * x - 2.))?;
    let mut w = c.workspace.lock().unwrap();
    w.mode = DC_MODE;
    w.stamp(&c, 0., &[1.], Equation::Dc(DcTerms::CLEAN));
    let (next, _) = c.watchdog(
        0.,
        &[1.],
        &[0.],
        DcTerms::CLEAN,
        1.,
        1.,
        &mut w,
        None,
        &[],
        &AtomicBool::new(false),
    )?;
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
        watchdog: false,
        ..DcTerms::CLEAN
    };
    assert_eq!(path.newton(&[2.], terms).unwrap_err(), cancelled);

    STOP.store(false, Ordering::Relaxed);
    assert_eq!(path.pta(&[1.], 1e-9).unwrap_err(), cancelled);
    STOP.store(false, Ordering::Relaxed);
    assert_eq!(path.scc(&[1.]).unwrap_err(), cancelled);

    let mut w = c.workspace.lock().unwrap();
    w.stamp(&c, 0., &[2.], Equation::Dc(terms));
    STOP.store(false, Ordering::Relaxed);
    assert_eq!(
        c.watchdog(0., &[2.], &[1.], terms, 1., 1., &mut w, None, &[], &STOP)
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
    let (_, d) = path.rosenbrock_step(&[0., 0.], &r, h)?;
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
            watchdog: false,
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
        assert!((x[root.0] - 1.).abs() < 1e-12);
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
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
    let x = search(&c, &stop).scc(&c.initial())?;
    assert!((x[0] - 1.).abs() < 1e-10 && x[1] == 2.);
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
    c.set_osdi_workers(3);
    let worker = c.worker_clone()?;
    threads.lock().unwrap().clear();
    worker.dc(0., &Backend::Sparse)?;
    assert_eq!(worker.dc_stats().portfolio_index, Some(0));
    assert_eq!(worker.workspace.lock().unwrap().workers, 3);
    assert!(threads.lock().unwrap().len() <= 3);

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
    let x = path.lane(&[0.], 6)?;
    assert!((x[0] - 0.65).abs() < 1e-12);
    assert!(c.dc_residual(0., &x)?[0].abs() < 1e-15);
    Ok(())
}

#[test]
fn gmin_release_continues_below_a_picosiemens_when_needed() -> Result<()> {
    // The 1 pS shunt holds a 100 Tohm node near 1 V. The clean
    // correction exceeds the watchdog's 100 one-volt updates.
    let c = one_port(|x| (1e-14 * (x - 120.), 1e-14))?;
    let stop = AtomicBool::new(false);
    let path = search(&c, &stop);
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
