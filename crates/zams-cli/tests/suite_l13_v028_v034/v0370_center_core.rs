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

// `zams study center` drives the same stepper through a frozen linear
// surrogate. The plan below reproduces `setup()` with `Model`'s surface.
fn center_plan(overrides: &[(&str, &str)]) -> String {
    let mut fields = vec![
        ("schema", r#""zams.center/1""#.to_owned()),
        ("deck_sha256", format!(r#""{}""#, "d".repeat(64))),
        ("spec_sha256", format!(r#""{}""#, "e".repeat(64))),
        ("osdi_manifest_sha256", format!(r#""{}""#, "a".repeat(64))),
        ("pdk_bundle_sha256", format!(r#""{}""#, "b".repeat(64))),
        ("seed", "13".into()),
        ("max_steps", "64".into()),
        ("max_evals", "20".into()),
        ("radius", "0.125".into()),
        ("radius_min", "0.001".into()),
        ("design_axes", r#"["M1.W","M1.L"]"#.into()),
        ("initial", "[0.25,0.25]".into()),
        ("grid_step", "[0.01,0.005]".into()),
        ("bounds", "[[0.1,1.0],[0.1,1.0]]".into()),
        (
            "surfaces",
            r#"[{"spec_name":"v\"out","surface_id":2,"beta":0.5,"gradient":[1,1]}]"#.into(),
        ),
        (
            "envelope",
            r#"{"nominal_g":0,"tangent":0.002,"distance":1,"sigma_n":0.25,"lsb":1}"#.into(),
        ),
    ];
    for (key, value) in overrides {
        match fields.iter_mut().find(|(k, _)| k == key) {
            Some(slot) => slot.1 = (*value).into(),
            None => fields.push((key, (*value).into())),
        }
    }
    let body: Vec<_> = fields
        .iter()
        .map(|(k, v)| format!(r#""{k}":{v}"#))
        .collect();
    format!("{{{}}}", body.join(","))
}

struct CenterCli(std::path::PathBuf);
impl CenterCli {
    fn new(name: &str) -> Self {
        let dir = std::path::PathBuf::from(env!("CARGO_TARGET_TMPDIR"))
            .join(format!("center-{name}-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        Self(dir)
    }
    fn plan(&self, overrides: &[(&str, &str)]) -> &Self {
        std::fs::write(self.0.join("plan.json"), center_plan(overrides)).unwrap();
        self
    }
    fn run(&self, args: &[&str], code: i32) -> String {
        let out = std::process::Command::new(env!("CARGO_BIN_EXE_zams"))
            .current_dir(&self.0)
            .args(args)
            .output()
            .unwrap();
        let stdout = String::from_utf8(out.stdout).unwrap();
        assert_eq!(
            out.status.code(),
            Some(code),
            "{args:?}\n{stdout}\n{}",
            String::from_utf8_lossy(&out.stderr)
        );
        stdout
    }
}
impl Drop for CenterCli {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

#[test]
fn cli_center_help_lists_subcommand() {
    let cli = CenterCli::new("help");
    for args in [&["study", "--help"][..], &["study", "center", "--help"]] {
        let help = cli.run(args, 0);
        assert!(
            help.contains("zams study center PLAN.json [--out FILE] [--json]"),
            "{help}"
        );
    }
}

#[test]
fn cli_center_pass_matches_core_report_bit_for_bit() {
    let cli = CenterCli::new("pass");
    cli.plan(&[]);
    // Keep the core prediction bit-for-bit, but only a verified deck can pass.
    let mut prediction = setup().run(&mut Model::default()).unwrap();
    prediction.exit = 5;
    let expected = prediction.json();
    let text = cli.run(&["study", "center", "plan.json", "--out", "center.json"], 5);
    assert_eq!(
        text,
        format!("{expected}\nINCONCLUSIVE center.final_beta 2 SURROGATE_UNVERIFIED\n")
    );
    assert_eq!(
        std::fs::read_to_string(cli.0.join("center.json")).unwrap(),
        expected
    );
    let json = cli.run(&["study", "center", "plan.json", "--json"], 5);
    assert_eq!(json.lines().count(), 1, "{json}");
    for needle in [
        r#"{"schema":"zams.result/3","#,
        r#""status":"INCONCLUSIVE","exit_code":5"#,
        &format!(r#""center":{expected}"#),
        r#""name":"center.final_beta","kind":"center","status":"INCONCLUSIVE""#,
        r#""reason":"SURROGATE_UNVERIFIED""#,
    ] {
        assert!(json.contains(needle), "missing {needle} in {json}");
    }
    // Repeated invocations are byte-identical.
    assert_eq!(
        cli.run(&["study", "center", "plan.json", "--json"], 5),
        json
    );
}

#[test]
fn cli_center_follows_a_shared_improving_direction_on_a_ridge() {
    let cli = CenterCli::new("ridge");
    for (a, b) in [(10, -9), (3, -2), (10, -10)] {
        let surfaces = format!(
            r#"[{{"spec_name":"a","surface_id":0,"beta":-1,"gradient":[{a},1]}},
                {{"spec_name":"b","surface_id":1,"beta":-1,"gradient":[{b},1]}}]"#
        );
        cli.plan(&[
            ("initial", "[0,0]"),
            ("bounds", "[[-3,3],[-3,3]]"),
            ("grid_step", "[0,0]"),
            ("radius", "0.5"),
            ("surfaces", &surfaces),
        ]);
        let text = cli.run(&["study", "center", "plan.json"], 5);
        // The smaller margin cannot exceed y - 1, with equality at x = 0.
        assert!(text.contains(r#""final":[0.0, 3.0]"#), "{text}");
        assert!(text.ends_with("INCONCLUSIVE center.final_beta 2 SURROGATE_UNVERIFIED\n"));
    }
}

#[test]
fn cli_center_fails_an_improved_but_nonpositive_prediction() {
    let cli = CenterCli::new("nonpositive");
    for (initial, end) in [(-2., "-0.5"), (-1.5, "0.0")] {
        let surfaces =
            format!(r#"[{{"spec_name":"gain","surface_id":1,"beta":{initial},"gradient":[1,1]}}]"#);
        cli.plan(&[("surfaces", &surfaces)]);
        let report = cli.run(
            &[
                "study",
                "center",
                "plan.json",
                "--json",
                "--out",
                "center.json",
            ],
            1,
        );
        assert!(
            report.contains(r#""status":"FAIL","exit_code":1"#),
            "{report}"
        );
        assert!(report.contains("NON_POSITIVE_BETA"), "{report}");
        let saved = std::fs::read_to_string(cli.0.join("center.json")).unwrap();
        assert!(
            saved.contains(&format!(r#""final_beta":{end},"#)),
            "{saved}"
        );
        assert!(saved.contains(r#""exit":1,"improved":true"#), "{saved}");
    }
}

#[test]
fn cli_center_budget_and_infeasible_outcomes() {
    let cli = CenterCli::new("budget");
    for (overrides, code, status, reason) in [
        (&[("max_evals", "2")][..], 5, "INCONCLUSIVE", "LOW_BUDGET"),
        (&[("max_steps", "1")], 5, "INCONCLUSIVE", "LOW_BUDGET"),
        (
            &[("envelope", r#"{"sigma_n":0.3,"lsb":1}"#)],
            5,
            "INCONCLUSIVE",
            "SIGMA_N_EXCEEDED",
        ),
        (
            &[("envelope", r#"{"nominal_g":1}"#)],
            1,
            "FAIL",
            "NOMINAL_FAIL",
        ),
    ] {
        let json = cli
            .plan(overrides)
            .run(&["study", "center", "plan.json", "--json"], code);
        for needle in [
            r#"{"schema":"zams.result/3","#.to_owned(),
            format!(r#""status":"{status}","exit_code":{code}"#),
            format!(r#""reason":"{reason}""#),
        ] {
            assert!(json.contains(&needle), "{overrides:?}: {needle} in {json}");
        }
        let text = cli.run(&["study", "center", "plan.json"], code);
        assert_eq!(text, format!("{status} center.final_beta null {reason}\n"));
    }
    // Infeasible plans are input or usage errors before any evaluation.
    for (overrides, code, reason) in [
        (&[("initial", "[4,0.25]")][..], 3, "BOUNDS_VIOLATION"),
        (&[("radius_min", "0.25")], 3, "BOUNDS_VIOLATION"),
        (&[("design_axes", r#"["M1.nf","M1.L"]"#)], 2, "INVALID_AXIS"),
        (&[("wcc", "true")], 2, "WCC_UNSUPPORTED"),
    ] {
        let json = cli
            .plan(overrides)
            .run(&["study", "center", "plan.json", "--json"], code);
        assert!(json.contains(r#""status":"ERROR""#), "{json}");
        assert!(json.contains(reason), "{overrides:?}: {json}");
    }
}

#[test]
fn cli_center_rejects_invalid_arguments() {
    let cli = CenterCli::new("usage");
    cli.plan(&[]);
    cli.run(&["study", "center"], 2);
    cli.run(&["study", "center", "plan.json", "--bogus"], 2);
    cli.run(&["study", "center", "plan.json", "--out"], 2);
    let json = cli.run(&["study", "center", "missing.json", "--json"], 3);
    assert!(json.contains("missing.json"), "{json}");
    std::fs::write(cli.0.join("plan.json"), r#"{"schema":"zams.center/2"}"#).unwrap();
    cli.run(&["study", "center", "plan.json"], 3);
    cli.plan(&[("extra", "1")])
        .run(&["study", "center", "plan.json"], 3);
}

#[test]
fn cli_center_preserves_plan_on_output_collision() {
    let cli = CenterCli::new("collision");
    cli.plan(&[]);
    std::fs::create_dir(cli.0.join("sub")).unwrap();
    for out in ["plan.json", "sub/../plan.json"] {
        let json = cli.run(&["study", "center", "plan.json", "--out", out, "--json"], 3);
        assert!(json.contains("overwrite center plan"), "{json}");
        assert_eq!(
            std::fs::read_to_string(cli.0.join("plan.json")).unwrap(),
            center_plan(&[])
        );
    }
}

#[test]
fn cli_center_rejects_invalid_surfaces_as_input() {
    let cli = CenterCli::new("surfaces");
    for (surfaces, reason) in [
        ("[]", "surfaces"),
        (
            r#"[{"spec_name":"v","surface_id":1,"beta":1,"gradient":[1]}]"#,
            "gradient",
        ),
        (
            r#"[{"spec_name":"v","surface_id":1,"beta":1,"gradient":[1,2,3]}]"#,
            "gradient",
        ),
    ] {
        let json = cli
            .plan(&[("surfaces", surfaces)])
            .run(&["study", "center", "plan.json", "--json"], 3);
        assert!(
            json.contains("plan.json") && json.contains(reason),
            "{json}"
        );
    }
}

#[test]
fn cli_center_requires_bounded_regular_plan_file() {
    let cli = CenterCli::new("files");
    std::fs::create_dir(cli.0.join("dir.json")).unwrap();
    std::fs::File::create(cli.0.join("large.json"))
        .unwrap()
        .set_len(64 * 1024 * 1024 + 1)
        .unwrap();
    for (path, reason) in [("dir.json", "regular file"), ("large.json", "64 MiB")] {
        let json = cli.run(&["study", "center", path, "--json"], 3);
        assert!(json.contains(path) && json.contains(reason), "{json}");
    }
}
