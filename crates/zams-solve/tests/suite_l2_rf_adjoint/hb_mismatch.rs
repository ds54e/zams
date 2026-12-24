#[allow(unused_imports)]
use crate::geometry_probe as probe;
#[allow(unused_imports)]
use crate::native;
use zams_solve::{
    adjoint::{ParamScope, ScopedParam},
    parse_spice_str, Circuit, Complex64 as Z, HbMismatchParameter as Axis, HbMismatchPoint, Result,
    GROUND,
};

fn primitive(name: &str) -> Axis {
    Axis::Primitive(name.into())
}
fn scoped(scope: ParamScope, name: &str) -> Axis {
    ScopedParam {
        instance: 0,
        scope,
        name: name.into(),
        step: 0.001,
    }
    .into()
}

fn bits(p: &HbMismatchPoint) -> Vec<u64> {
    let mut v = vec![p.frequency_hz, p.sigma_re, p.sigma_im, p.rms];
    v.extend(p.covariance.into_iter().flatten());
    v.extend(p.hd_dbc);
    v.extend(p.sigma_dbc);
    if let Some(a) = &p.polar {
        v.extend([a.magnitude, a.db, a.phase_deg]);
    }
    for z in std::iter::once(&p.output)
        .chain(&p.derivatives)
        .chain(&p.sensitivities)
    {
        v.extend([z.re, z.im]);
    }
    v.into_iter().map(f64::to_bits).collect()
}

fn close(got: f64, want: f64) {
    assert!((got - want).abs() < 1e-5 * want.abs(), "{got} vs {want}");
}

#[test]
fn periodic_shared_draws_against_rebuilt_hb() -> Result<()> {
    let lib = probe::geometry_probe(Some("-DGEOMETRY_BATCH"));
    let build = |x: f64, y: f64| -> Result<Circuit> {
        let net = format!(
            "pumped junction\npre_osdi {}\n.model geom geometry_probe
V1 in 0 SIN(0.45 {} 1 0 0 27)
R1 in d 0.025
N1 d 0 geom w={} l=1
D1 d 0 dm
.model dm D(IS={} TT=0.1 CJO={} VJ=1 M=0.4)",
            lib.display(),
            0.08 + 0.01 * x,
            1. + 0.05 * x,
            1e-8 * (1. + 0.2 * y),
            0.1 + 0.02 * y
        );
        unsafe { parse_spice_str(&net, None)?.build_circuit() }
    };
    let c = build(0., 0.)?;
    let node = c.node("d").unwrap();
    let axes = [
        primitive("D1.is"),
        scoped(ParamScope::Instance, "width"),
        primitive("v1.amplitude"),
        primitive("d1.cjo"),
    ];
    let draws = [[(1, 0.05), (2, 0.01)], [(0, 2e-9), (3, 0.02)]];
    let r = [vec![1., 0.4], vec![0.4, 1.]];
    let run = |workers, hs: &[usize]| {
        c.set_osdi_workers(workers);
        c.hb_mismatch(
            &c.harmonic_balance(1., 31)?,
            hs,
            (node, GROUND),
            &axes,
            &draws,
            Some(&r),
        )
    };
    let hs = [3, 0, 1, 2, 3];
    let a = run(1, &hs)?;
    let b = run(20, &hs)?;
    assert_eq!(a.parameters, b.parameters);
    assert_eq!(bits(&a.points[0]), bits(&run(1, &[3])?.points[0]));
    let eps = 1e-3;
    let solve = |x, y| build(x, y)?.harmonic_balance(1., 31);
    let pairs = [
        (solve(eps, 0.)?, solve(-eps, 0.)?),
        (solve(0., eps)?, solve(0., -eps)?),
    ];
    for ((p, q), h) in a.points.iter().zip(&b.points).zip(hs) {
        assert_eq!(bits(p), bits(q));
        assert_eq!(p.harmonic, h);
        let fd = |f: fn(Z, Z) -> f64| {
            pairs.each_ref().map(|(hi, lo)| {
                let eval = |o: &zams_solve::HarmonicBalance| {
                    f(o.harmonics[h][node.0], o.harmonics[1][node.0])
                };
                (eval(hi) - eval(lo)) / (2. * eps)
            })
        };
        let sigma = |[x, y]: [f64; 2]| (x * x + y * y + 0.8 * x * y).sqrt();
        let re = fd(|z, _| z.re);
        let im = fd(|z, _| z.im);
        for i in 0..2 {
            let want = Z::new(re[i], im[i]);
            assert!(
                (p.sensitivities[i] - want).abs() < 1e-5 * want.abs(),
                "h={h} {p:?} vs {want:?}"
            );
        }
        close(p.sigma_re, sigma(re));
        if h == 0 {
            assert_eq!(p.sigma_im, 0.);
            assert!(p.polar.is_none());
        } else {
            close(p.sigma_im, sigma(im));
            let polar = p.polar.as_ref().unwrap();
            close(polar.db, sigma(fd(|z, _| 20. * z.abs().log10())));
            close(
                polar.phase_deg,
                sigma(fd(|z, _| z.im.atan2(z.re).to_degrees())),
            );
        }
        if h >= 2 {
            close(
                p.sigma_dbc.unwrap(),
                sigma(fd(|z, c| 20. * (z.abs() / c.abs()).log10())),
            );
        }
    }
    Ok(())
}

#[test]
fn selected_scoped_cards_and_budget_before_tangent() -> Result<()> {
    let lib = probe::geometry_probe(Some("-DCONVERTED_DEFAULT"));
    let net = format!("scoped\npre_osdi {}\n.model geom geometry_probe gain=2\nV1 d 0 SIN(1 2 1 0 0 90)\nN1 d 0 geom w=3", lib.display());
    let c = unsafe { parse_spice_str(&net, None)?.build_circuit()? };
    let mut orbit = c.harmonic_balance(1., 3)?;
    let axes = [
        scoped(ParamScope::Model, "gain"),
        scoped(ParamScope::Instance, "w"),
    ];
    let out = (c.branch("v1").unwrap(), GROUND);
    let t = c.hb_mismatch(&orbit, &[1], out, &axes, &[[(0, 1.), (1, 1.)]], None)?;
    close(t.parameters[0].1, 2.);
    close(t.points[0].derivatives[0].re, -400.);
    close(t.points[0].derivatives[1].im, -std::f64::consts::TAU);
    orbit.harmonics[0].clear();
    let e = c
        .hb_mismatch(
            &orbit,
            &vec![1; 20000],
            out,
            &axes,
            &vec![[(0, 1.)]; 1024],
            None,
        )
        .unwrap_err();
    assert!(e.to_string().contains("byte budget"), "{e}");
    Ok(())
}

#[test]
fn selected_winding_includes_mutual_charge() -> Result<()> {
    use zams_solve::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
    struct Mutual([Node; 2], f64);
    impl DeviceEval for Mutual {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_constant_jacobian(&self) -> bool {
            true
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn charge_conserving_terminals(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.q[0] = -self.1 * p.x[1];
            s.q[1] = -self.1 * p.x[0];
            s.jq[1] = -self.1;
            s.jq[2] = -self.1;
            EvalFlags::default()
        }
    }
    let build = |l: f64, k: f64| {
        let net =
            format!("transformer\nV1 a 0 SIN(0 1 1)\nR1 a p 2\nL1 p 0 {l}\nL2 b 0 1\nR2 b 0 5");
        let mut b = unsafe { parse_spice_str(&net, None)?.circuit_builder()? };
        let (p, q) = (b.lookup_branch("l1")?, b.lookup_branch("l2")?);
        b.record_sens_mutual("k1", (p, q), (l, 1.), k);
        b.device(Box::new(Mutual([p, q], k * l.sqrt())));
        b.build()
    };
    let c = build(2., 0.4)?;
    let out = c.node("b").unwrap();
    let hb = c.harmonic_balance(1., 3)?;
    let t = c.hb_mismatch(
        &hb,
        &[1],
        (out, GROUND),
        &["L1", "k1", "l1"].map(primitive),
        &[[(0, 1.), (2, -1.)]],
        None,
    )?;
    assert_eq!(t.points[0].rms, 0.);
    let y = |l, k| -> Result<_> { Ok(build(l, k)?.harmonic_balance(1., 3)?.harmonics[1][out.0]) };
    let d = 1e-5;
    for (i, delta) in [
        y(2. + d, 0.4)? - y(2. - d, 0.4)?,
        y(2., 0.4 + d)? - y(2., 0.4 - d)?,
    ]
    .into_iter()
    .enumerate()
    {
        let fd = delta * (0.5 / d);
        assert!((t.points[0].derivatives[i] - fd).abs() < 1e-5 * fd.abs());
    }
    Ok(())
}

#[test]
fn verifies_only_selected_flow_and_charge_on_both_grids() -> Result<()> {
    let lib = probe::geometry_probe(Some("-DGEOMETRY_ALIAS"));
    let deck = format!("alias\npre_osdi {}\n.model geom geometry_probe\nV1 d 0 SIN(0 1 1 0 0 90)\nN1 d 0 geom w=1 l=1", lib.display());
    let c = unsafe { parse_spice_str(&deck, None)?.build_circuit()? };
    let hb = c.harmonic_balance(1., 1)?;
    let out = (c.branch("v1").unwrap(), GROUND);
    let run = |h, name| {
        let axis = scoped(ParamScope::Instance, name);
        c.hb_mismatch(&hb, &[h], out, &[axis], &[[(0, 1.)]], None)
    };
    for (h, name, kind) in [(0, "w", "flow"), (1, "l", "charge")] {
        let e = run(h, name).unwrap_err();
        assert!(e.to_string().contains(&format!("{kind} projection")), "{e}");
        run(1 - h, name)?;
    }
    Ok(())
}

#[test]
fn builder_sources_and_null_carrier() -> Result<()> {
    use zams_solve::{AnalyticWaveform, CircuitBuilder, Source};
    let mut b = CircuitBuilder::new();
    let (a, d) = (b.node("a"), b.node("d"));
    let sin = AnalyticWaveform::parse("sin", &[1., 2., 1.], 0.1, 1.)?;
    b.named_voltage("tone", a, GROUND, Source::Analytic(sin), Z::default())?;
    b.named_voltage("trim", d, GROUND, Source::Dc(1.), Z::default())?;
    let c = b.build()?;
    let hb = c.harmonic_balance(1., 3)?;
    let axes = ["Trim", "tone.offset", "tone.amplitude"].map(primitive);
    let draws = [[(0, 0.1), (1, 0.1), (2, 1.)]];
    let m = c.hb_mismatch(&hb, &[0, 1], (a, d), &axes, &draws, None)?;
    assert_eq!(m.points[0].rms, 0.);
    close(m.points[1].sigma_im, 0.5);
    let m = c.hb_mismatch(&hb, &[2], (d, GROUND), &axes, &draws, None)?;
    let p = &m.points[0];
    assert!(p.polar.is_none() && p.hd_dbc.is_none() && p.sigma_dbc.is_none());
    Ok(())
}
