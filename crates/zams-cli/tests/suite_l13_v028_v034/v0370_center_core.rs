use zams_cli::campaign::center::{Failure::*, *};

fn setup() -> TrustRegionStepper {
    TrustRegionStepper {
        wcc: false,
        freeze: CenterFreeze {
            deck_sha256: "d".repeat(64),
            spec_sha256: "e".repeat(64),
            osdi_manifest_sha256: "a".repeat(64),
            pdk_bundle_sha256: "b".repeat(64),
            seed: 13,
            budget: Budget {
                max_steps: 64,
                max_evals: 20,
                ..Default::default()
            },
            radius: 0.125,
            radius_min: 0.001,
            design_axes: vec!["M1.W".into(), "M1.L".into()],
            initial: vec![0.25, 0.25],
            grid_step: GridSnap::SKY130.to_vec(),
            bounds: vec![(0.1, 1.); 2],
        },
    }
}

#[derive(Default)]
struct Model {
    calls: u64,
    interrupt: u64,
    saved: String,
    fault: Option<Failure>,
}
impl CenterOracle for Model {
    fn evaluate(&mut self, d: &[f64]) -> Result<Evaluation, Failure> {
        self.calls += 1;
        let mut e = Evaluation {
            distance: 1.,
            lsb: 1.,
            sigma_n: 0.25,
            tangent: 0.002,
            surfaces: vec![CenterSurface {
                spec_name: "v\"out".into(),
                surface_id: 2,
                beta: d[0] + d[1],
                gradient: vec![1., 1.],
            }],
            ..Default::default()
        };
        match self.fault {
            Some(Nominal) => e.nominal_g = 1.,
            Some(UnmodeledRegion) if self.calls > 1 => e.tangent = 0.00201,
            Some(UnmodeledRegion) => (),
            Some(SigmaNExceeded) => e.sigma_n = 0.251,
            Some(NonFinite) => e.surfaces[0].beta = f64::NAN,
            Some(NoGradient) => e.surfaces[0].gradient.fill(0.),
            Some(x) => return Err(x),
            None => (),
        }
        Ok(e)
    }
    fn checkpoint(&mut self, p: &CenterProgress) -> std::io::Result<()> {
        if self.interrupt == p.step {
            self.saved = p.json();
            return Err(std::io::Error::other("interrupted"));
        }
        Ok(())
    }
}

#[test]
fn pelgrom_chain_matches_central_difference() {
    for seed in 0..8 {
        for fingers in [1, 4] {
            let w = 1.2 + seed as f64 * 0.1;
            let l = 0.35 + seed as f64 * 0.02;
            let z = [0.6 + seed as f64 * 0.04, -0.8];
            let sigma = |w: f64, l: f64| 0.15 / (w * l).sqrt();
            let m = |w: f64, l: f64, z: [f64; 2]| w + 2. * l + sigma(w, l) * (z[0] - 2. * z[1]);
            let coords: Vec<_> = (0..2 * fingers)
                .map(|_| PelgromCoord::new(sigma(w, l), w, l, 0, 1))
                .collect();
            let (dz, dd) = assemble_pelgrom_gradients(
                &z.repeat(fingers),
                &[1., -2.].repeat(fingers),
                &coords,
                &[fingers as f64, 2. * fingers as f64],
            );
            let h = 1e-6;
            for k in 0..2 {
                let mut plus = z;
                let mut minus = z;
                plus[k] += h;
                minus[k] -= h;
                let numeric = (m(w, l, plus) - m(w, l, minus)) / (2. * h);
                assert!((dz[k] / numeric - 1.).abs() < 1e-6);
                let mut a = [w, l];
                let mut b = a;
                a[k] += h;
                b[k] -= h;
                let numeric = (m(a[0], a[1], z) - m(b[0], b[1], z)) / (2. * h);
                assert!((dd[k] / (numeric * fingers as f64) - 1.).abs() < 1e-6);
            }
            // Linear limit state, beta is the nominal margin divided by ||dm/dz||.
            let beta = |w: f64, l: f64| (w + 2. * l) / (5f64.sqrt() * sigma(w, l));
            let point = [-beta(w, l) / 5f64.sqrt(), 2. * beta(w, l) / 5f64.sqrt()];
            let (dz, dd) = assemble_pelgrom_gradients(&point, &[1., -2.], &coords[..2], &[1., 2.]);
            for (g, delta) in dd.iter().zip([
                beta(w + h, l) - beta(w - h, l),
                beta(w, l + h) - beta(w, l - h),
            ]) {
                assert!((g / dz[0].hypot(dz[1]) / (delta / (2. * h)) - 1.).abs() < 1e-6);
            }
        }
    }
}

#[test]
fn grid_snap_idempotency_and_dedup() {
    for steps in [GridSnap::SKY130, GridSnap::SG13G2] {
        let bounds = [(0.011, 1.993); 2];
        for i in 0..1024 {
            let x = i as f64 / 500.;
            let (a, _) = snap(&[x, 2. - x], &steps, &bounds);
            assert_eq!(snap(&a, &steps, &bounds), (a, false));
        }
    }
    assert_eq!(
        snap(&[0.5, 1.5, 2.5, 0.37], &[1., 1., 1., 0.], &[(0., 3.); 4]).0,
        [0., 2., 2., 0.37]
    );
    let mut s = setup();
    s.freeze.radius = 0.002;
    s.freeze.budget.max_evals = 1;
    let mut m = Model::default();
    let r = s.run(&mut m).unwrap();
    assert_eq!(
        (r.steps_used, r.evals_used, m.calls, r.exit, r.improved),
        (2, 1, 1, 0, false)
    );
    s.freeze.design_axes[0] = "M1.nf".into();
    assert_eq!(s.run(&mut m).unwrap_err().status().0, 2);
}

#[test]
fn budget_and_exit_code_contract() {
    let mut s = setup();
    let mut m = Model::default();
    let r = s.run(&mut m).unwrap();
    assert_eq!(
        (r.exit, r.improved, r.final_beta, r.evals_used),
        (0, true, 2., 4)
    );
    assert_eq!(r.write(&mut [0u8; 1][..]).unwrap_err().status().0, 6);
    for (fault, code, reason) in [
        (Nominal, 1, "NOMINAL_FAIL"),
        (DrivenOrbitUnstable, 4, "DRIVEN_ORBIT_UNSTABLE"),
        (SolverFailures, 4, "SOLVER_FAILURES"),
        (NonFinite, 4, "NON_FINITE"),
        (NoGradient, 5, "NO_GRADIENT"),
        (SigmaNExceeded, 5, "SIGMA_N_EXCEEDED"),
    ] {
        m.fault = Some(fault);
        assert_eq!(s.run(&mut m).unwrap_err().status(), (code, reason));
    }
    s.freeze.budget.max_evals = 0;
    assert_eq!(s.run(&mut m).unwrap_err().status(), (5, "LOW_BUDGET"));
    s.freeze.initial[0] = 4.;
    assert_eq!(s.run(&mut m).unwrap_err().status().0, 3);
    s.wcc = true;
    assert_eq!(s.run(&mut m).unwrap_err().status().0, 2);
}

#[test]
fn resume_restores_radius_and_rejects_pdk_change() {
    let mut s = setup();
    let expected = s.run(&mut Model::default()).unwrap();
    let mut m = Model {
        interrupt: 2,
        ..Default::default()
    };
    assert_eq!(s.run(&mut m).unwrap_err(), Write);
    let p = CenterProgress::parse(&m.saved).unwrap();
    assert_eq!(p.json(), m.saved);
    assert_eq!((p.step, p.radius, p.evals_used), (2, 0.5, 3));
    assert_eq!(s.resume(&mut m, p.clone()).unwrap().json(), expected.json());
    assert_eq!(m.calls, expected.evals_used);
    for manifest in [true, false] {
        s = setup();
        if manifest {
            s.freeze.osdi_manifest_sha256 = "c".repeat(64);
        } else {
            s.freeze.pdk_bundle_sha256 = "c".repeat(64);
        }
        assert_eq!(
            s.resume(&mut m, p.clone()).unwrap_err().status(),
            (3, "FREEZE_PDK_MISMATCH")
        );
        assert_eq!(m.calls, expected.evals_used);
    }
}

#[test]
fn envelope_veto_never_swallowed() {
    let mut m = Model {
        fault: Some(UnmodeledRegion),
        ..Default::default()
    };
    assert_eq!(
        setup().run(&mut m).unwrap_err().status(),
        (5, "UNMODELED_REGION")
    );
    assert_eq!(m.calls, 2);
}

#[test]
fn zero_ulp_determinism_under_parallel_invocations() {
    let run = || setup().run(&mut Model::default()).unwrap().json();
    let expected = run();
    for n in 1..=8 {
        let threads: Vec<_> = (0..n).map(|_| std::thread::spawn(run)).collect();
        for t in threads {
            assert_eq!(t.join().unwrap(), expected);
        }
    }
}

#[test]
fn active_cutoff_and_conservative_prediction() {
    let mut surfaces: Vec<_> = (0..10)
        .rev()
        .map(|i| CenterSurface {
            spec_name: if i == 0 { "z" } else { "a" }.into(),
            surface_id: i,
            beta: 2.,
            gradient: if i == 0 || i == 9 {
                vec![-100., 0.]
            } else {
                vec![1., 0.5]
            },
        })
        .collect();
    let propose =
        |s: &[CenterSurface]| cauchy_propose(s, &[0., 0.], &[(0., 0.125), (0., 1.)], 0.5).unwrap();
    assert_eq!(propose(&surfaces), (vec![0.125, 0.25], 0.25));
    surfaces.reverse();
    assert_eq!(propose(&surfaces), (vec![0.125, 0.25], 0.25));
    surfaces[1].gradient = vec![0., 0.];
    assert_eq!(propose(&surfaces).1, 0.);
}

#[test]
fn ratio_thresholds_control_acceptance_and_radius() {
    struct Slope(f64, Option<CenterProgress>);
    impl CenterOracle for Slope {
        fn evaluate(&mut self, d: &[f64]) -> Result<Evaluation, Failure> {
            Ok(Evaluation {
                surfaces: vec![CenterSurface {
                    beta: self.0 * (d[0] - 0.25),
                    gradient: vec![1., 0.],
                    ..Default::default()
                }],
                ..Default::default()
            })
        }
        fn checkpoint(&mut self, p: &CenterProgress) -> std::io::Result<()> {
            self.1 = Some(p.clone());
            Err(std::io::Error::other("stop"))
        }
    }
    let mut s = setup();
    s.freeze.grid_step.fill(GridSnap::FREE);
    for (ratio, x, r) in [
        (-1., 0.25, 0.0625),
        (0.099, 0.25, 0.0625),
        (0.1, 0.375, 0.0625),
        (0.749, 0.375, 0.0625),
        (0.75, 0.375, 0.25),
    ] {
        let mut m = Slope(ratio, None);
        assert_eq!(s.run(&mut m).unwrap_err(), Write);
        let p = m.1.unwrap();
        assert_eq!((p.current_design[0], p.radius, p.evals_used), (x, r, 2));
    }
}

#[test]
fn inverted_radius_bounds_are_rejected() {
    // The loop never ran for radius < radius_min, and exited 0.
    let mut s = setup();
    let mut m = Model::default();
    s.freeze.radius_min = 0.25;
    assert_eq!(s.run(&mut m).unwrap_err(), Bounds);
    assert_eq!(m.calls, 0);
    s.freeze.radius_min = s.freeze.radius;
    s.run(&mut m).unwrap();
}

#[test]
fn repeated_surface_identifiers_do_not_depend_on_arrival_order() {
    // Ten surfaces share one identifier and beta. Only eight are active, so
    // a stable sort on the identifier alone kept whichever came first.
    let surfaces: Vec<_> = (0..10)
        .map(|i| CenterSurface {
            spec_name: "gain".into(),
            surface_id: 1,
            beta: 2.,
            gradient: vec![0.1 + i as f64 / 3., -1. / (1. + i as f64)],
        })
        .collect();
    let bits = |s: &[CenterSurface]| {
        let (x, p) = cauchy_propose(s, &[0.; 2], &[(-1., 1.); 2], 0.5).unwrap();
        [x[0], x[1], p].map(f64::to_bits)
    };
    let expected = bits(&surfaces);
    let mut order = surfaces;
    for _ in 0..10 {
        order.rotate_left(1);
        assert_eq!(bits(&order), expected);
        order.reverse();
        assert_eq!(bits(&order), expected);
        order.reverse();
    }
}
