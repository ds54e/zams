use zams_solve::{
    passive::{Mode, PassiveModel},
    Complex64 as C, Result,
};

#[test]
fn reciprocal_32_by_64() -> Result<()> {
    let n = 32;
    // 64 equal poles per input split a single known residue. Each
    // conductor has a different simple crossing.
    let mut r = vec![C::default(); n * n];
    for i in 0..n {
        r[i * n + i].re = (1.1 + i as f64 / 32.) / 64.;
    }
    let roots = PassiveModel::unit_gain_crossings(
        n,
        vec![0.; n * n],
        vec![
            Mode {
                pole: C::new(-1., 0.),
                residue: r
            };
            64
        ],
        128,
    )?;
    for i in 0..n {
        let w = ((1.1 + i as f64 / 32.).powi(2) - 1.).sqrt();
        assert!(roots.iter().any(|x| (*x - w).abs() < 1e-9), "{w} {roots:?}");
    }
    Ok(())
}

#[test]
fn narrow_peak_tangent_and_qr_failure() -> Result<()> {
    // H(s)=2 a g s / (s² + 2 a s + 1)
    for (a, g) in [(5e-6_f64, 1.05_f64), (0.1, 1.)] {
        let b = (1. - a * a).sqrt();
        let mode = Mode {
            pole: C::new(-a, b),
            residue: vec![C::new(g, g * a / b)],
        };
        let roots = PassiveModel::unit_gain_crossings(1, vec![0.], vec![mode.clone()], 128)?;
        let d = a * (g * g - 1.).sqrt();
        for w in [d.hypot(1.) + d, d.hypot(1.) - d] {
            assert!(roots.iter().any(|v| (*v - w).abs() < 1e-7), "{roots:?}");
        }
        let model = PassiveModel::from_modes(vec![0.], vec![0.], vec![mode])?;
        assert!(model.scattering(1. / std::f64::consts::TAU)[0].abs() <= 1. + 1e-13);
    }
    let modes = (1..=4)
        .map(|i| Mode {
            pole: C::new(-(i as f64), 0.),
            residue: vec![C::new(0.35, 0.)],
        })
        .collect();
    assert!(PassiveModel::unit_gain_crossings(1, vec![0.], modes, 0)
        .unwrap_err()
        .to_string()
        .contains("QR"));
    Ok(())
}

#[test]
fn dense_reciprocal_distinct_modes() -> Result<()> {
    // An orthogonal common-mode projector, with 64 different relaxation
    // rates. Normalize the analytic common-mode response at w=1.
    let rates: Vec<_> = (0..64).map(|k| 0.5 + k as f64 / 64.).collect();
    let gain = rates
        .iter()
        .fold(C::default(), |v, &p| v + C::new(p, 0.) / C::new(p, 1.))
        .abs();
    let modes = rates
        .iter()
        .map(|&p| Mode {
            pole: C::new(-p, 0.),
            residue: vec![C::new(1. / (32. * gain), 0.); 1024],
        })
        .collect();
    let roots = PassiveModel::unit_gain_crossings(32, vec![0.; 1024], modes, 128)?;
    assert!(roots.iter().any(|w| (w - 1.).abs() < 1e-9), "{roots:?}");
    Ok(())
}

#[test]
fn nonreciprocal_rank_one_crossing() -> Result<()> {
    let roots = PassiveModel::unit_gain_crossings(
        2,
        vec![0.; 4],
        vec![Mode {
            pole: C::new(-1., 0.),
            residue: vec![C::default(), C::new(2., 0.), C::default(), C::default()],
        }],
        128,
    )?;
    assert!(
        roots.iter().any(|w| (w - 3_f64.sqrt()).abs() < 1e-9),
        "{roots:?}"
    );
    Ok(())
}

#[test]
fn nonreciprocal_high_q_contacts() -> Result<()> {
    // Each rank-one transfer u v^T has a single nonzero
    // singular value |2 a g s / (s² + 2 a s + 1)|, Q = 100000.
    let a = 5e-6_f64;
    let b = (1. - a * a).sqrt();
    for g in [1.0001_f64, 1.005, 1.05, 1.5, 2.] {
        for i in 0..16 {
            let (s, c) = (i as f64 * 0.1).sin_cos();
            let residue = [s * c, -s * s, c * c, -c * s]
                .map(|r| C::new(g, g * a / b) * r)
                .to_vec();
            let roots = PassiveModel::unit_gain_crossings(
                2,
                vec![0.; 4],
                vec![Mode {
                    pole: C::new(-a, b),
                    residue,
                }],
                128,
            )?;
            let d = a * (g * g - 1.).sqrt();
            assert_eq!(roots.len(), 2, "gain {g}: {roots:?}");
            for (root, w) in roots.iter().zip([d.hypot(1.) - d, d.hypot(1.) + d]) {
                assert!((*root - w).abs() <= 1e-9, "gain {g}: {root} vs {w}");
            }
        }
    }
    Ok(())
}

fn forward_mode(rate: f64, gain: f64) -> Mode {
    Mode {
        pole: C::new(-rate, 0.),
        residue: vec![C::default(), C::new(gain, 0.), C::default(), C::default()],
    }
}

#[test]
fn slow_pole_does_not_create_a_dc_contact() -> Result<()> {
    let modes = vec![
        forward_mode(1e-7, -0.25),
        forward_mode(0.01, -0.25),
        forward_mode(1., 1.05),
    ];
    let model = PassiveModel::from_modes(vec![0.; 2], vec![0.; 4], modes.clone())?;
    assert!((model.scattering(0.)[1].re - 0.55).abs() < 1e-12);
    assert!(model.scattering(0.02)[1].abs() <= 1. + 1e-13);
    let roots = PassiveModel::unit_gain_crossings(2, vec![0.; 4], modes, 128)?;
    assert_eq!(roots.len(), 2, "{roots:?}");
    assert!(roots[0] > 0.01 && roots[0] < 0.1 && roots[1] > 0.1);
    Ok(())
}

#[test]
fn slow_real_eigenvalues_are_off_axis_even_with_active_dc() -> Result<()> {
    // Both residues are positive, so there is only one crossing. A false
    // DC candidate would be unresolved because the gain there exceeds one.
    let modes = vec![forward_mode(1e-7, 0.25), forward_mode(1., 1.05)];
    let roots = PassiveModel::unit_gain_crossings(2, vec![0.; 4], modes, 128)?;
    assert_eq!(roots.len(), 1, "{roots:?}");
    assert!(roots[0] > 0.3 && roots[0] < 0.4);
    Ok(())
}

#[test]
fn mild_feedthrough_violation_with_two_decades_of_poles() -> Result<()> {
    let model = PassiveModel::from_modes(
        vec![0.; 2],
        vec![0., 1.0005, 0., 0.],
        vec![forward_mode(1., -0.25), forward_mode(100., -0.25)],
    )?;
    assert!((model.scattering(0.)[1].re - 0.5005).abs() < 1e-12);
    assert!(model.scattering(1e5)[1].abs() <= 1. + 1e-13);
    Ok(())
}

#[test]
fn passive_high_q_spur_preserves_violation_crossings_and_repair() -> Result<()> {
    let resonance = |w: f64, q: f64, gain: f64| {
        let a = w / (2. * q);
        let b = (w * w - a * a).sqrt();
        Mode {
            pole: C::new(-a, b),
            residue: vec![C::new(gain, gain * a / b)],
        }
    };
    let modes = vec![resonance(1., 1e3, 1.001), resonance(2., 1e7, 0.5)];
    let roots = PassiveModel::unit_gain_crossings(1, vec![0.], modes.clone(), 128)?;
    assert_eq!(roots.len(), 2, "{roots:?}");
    // The spur contributes less than 4e-8 near the main resonance.
    // Its two crossings stay within 1e-9 rad/s of the isolated peak's.
    let d = (1.001_f64.powi(2) - 1.).sqrt() / 2e3;
    for (root, w) in roots.iter().zip([d.hypot(1.) - d, d.hypot(1.) + d]) {
        assert!((*root - w).abs() <= 1e-9, "{roots:?}");
    }
    let model = PassiveModel::from_modes(vec![0.], vec![0.], modes)?;
    assert!(model.passivity_scale() < 1.);
    assert!(model.scattering(1. / std::f64::consts::TAU)[0].abs() <= 1. + 1e-13);
    Ok(())
}
