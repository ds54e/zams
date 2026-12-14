use zams_solve::{
    dbeta::{ascend, x4_input_sigma, Evaluation, MosSizing, Surface},
    *,
};

fn plane(beta: f64, gradient: &[f64]) -> Surface {
    // m = beta(d) - z.
    Surface::envelope(&[beta], &[-1.], gradient).unwrap()
}

#[test]
fn new_worst_surface_outside_top_eight_vetoes_improvement() -> Result<()> {
    let evaluate = |x: &[f64]| -> Result<Evaluation> {
        let mut surfaces: Vec<_> = (0..8)
            .map(|i| plane(2. + x[0] + (i as f64) * 0.01, &[1.]))
            .collect();
        surfaces.push(plane(2.2 - 2. * x[0], &[-2.]));
        Ok(Evaluation {
            surfaces,
            sigma_n: 0.,
        })
    };
    // First trial x=1 improves every modeled surface and loses 1.8 on the ninth.
    let mut visited = vec![];
    let rejected = ascend(&[0.], &[[0., 10.]], 1., 1, |x| {
        visited.push(x[0]);
        evaluate(x)
    })?;
    assert_eq!(visited, [0., 1.]);
    assert_eq!(rejected.accepted, 0);
    assert_eq!(rejected.design, [0.]);
    assert_eq!(rejected.evaluation.worst_beta(), 2.);
    // Check every accepted state across the switch against the independent envelope.
    let mut last = 2.;
    for budget in 2..=20 {
        let result = ascend(&[0.], &[[0., 10.]], 1., budget, evaluate)?;
        let x = result.design[0];
        let actual = (2. + x).min(2.2 - 2. * x);
        assert_eq!(result.evaluation.worst_beta(), actual);
        assert!(actual >= last);
        last = actual;
    }
    assert!((last - (2. + 0.2 / 3.)).abs() < 1e-9);
    Ok(())
}

#[test]
fn tied_surfaces_ascend_together_to_constrained_optimum() -> Result<()> {
    // Both surfaces must increase. Moving along either single gradient
    // decreases the other surface. The ascending ridge ends at the x bound.
    let result = ascend(&[0., 0.], &[[0., 1.], [0., 2.]], 1., 50, |d| {
        Ok(Evaluation {
            surfaces: vec![
                plane(3. + 2. * d[0] - d[1], &[2., -1.]),
                plane(3. - d[0] + 2. * d[1], &[-1., 2.]),
            ],
            sigma_n: 0.,
        })
    })?;
    assert!((result.design[0] - 1.).abs() < 1e-8);
    assert!((result.design[1] - 1.).abs() < 1e-8);
    assert!((result.evaluation.worst_beta() - 4.).abs() < 1e-8);
    Ok(())
}

#[test]
fn rotated_mismatch_normal_and_twenty_design_axes() -> Result<()> {
    let d: Vec<_> = (1..=20).map(|i| 0.5 + i as f64 / 20.).collect();
    // m = offset - a*z0 - b*z1. Geometry changes both the mean and the normal.
    let coefficients = |d: &[f64]| {
        let mut offset = 1.;
        let mut a = 0.5;
        let mut b = 0.7;
        for (j, &x) in d.iter().enumerate() {
            offset += x * x / (j + 1) as f64;
            a += 0.02 * x.sqrt();
            b += 0.013 * (j + 1) as f64 / x;
        }
        (offset, a, b)
    };
    let (offset, a, b) = coefficients(&d);
    let z = [offset * a / (a * a + b * b), offset * b / (a * a + b * b)];
    let dm_dd: Vec<_> = d
        .iter()
        .enumerate()
        .map(|(j, &x)| {
            2. * x / (j + 1) as f64 - z[0] * 0.01 / x.sqrt()
                + z[1] * 0.013 * (j + 1) as f64 / (x * x)
        })
        .collect();
    let surface = Surface::envelope(&z, &[-a, -b], &dm_dd)?;
    let beta = |d: &[f64]| {
        let (offset, a, b) = coefficients(d);
        offset / a.hypot(b)
    };
    assert!((surface.beta() - beta(&d)).abs() < 1e-14);
    for (j, &x) in d.iter().enumerate() {
        let mut varied = d.clone();
        varied[j] = 1.02 * x;
        let plus = beta(&varied);
        varied[j] = 0.98 * x;
        let fd = (plus - beta(&varied)) / (0.04 * x);
        assert!(
            ((surface.gradient()[j] - fd) / fd).abs() <= 0.05,
            "axis {j}"
        );
    }
    assert!(Surface::envelope(&z, &[b, -a], &dm_dd).is_err());
    assert!(Surface::envelope(&z, &[0., 0.], &dm_dd).is_err());
    Ok(())
}

#[test]
fn hard_input_noise_guard_rejects_above_limit_and_accepts_equality() -> Result<()> {
    let evaluate = |x: &[f64]| {
        Ok(Evaluation {
            surfaces: vec![plane(2. + x[0], &[1.])],
            sigma_n: x[0] * 0.001,
        })
    };
    let result = ascend(&[0.], &[[0., 1.]], 0.001, 50, evaluate)?;
    assert!(result.trials > result.accepted);
    assert_eq!(result.design, [0.25]);
    assert_eq!(result.evaluation.sigma_n, 0.00025);
    assert!(ascend(&[0.25_f64.next_up()], &[[0., 1.]], 0.001, 1, evaluate).is_err());
    assert!(ascend(&[0.], &[[0., 1.]], 0.001, 1, |x| Ok(Evaluation {
        surfaces: vec![plane(2., x)],
        sigma_n: f64::NAN,
    }))
    .is_err());
    Ok(())
}

#[test]
fn x4_guard_uses_input_referred_ensemble_at_the_strobe() -> Result<()> {
    const C: f64 = 1e-12;
    let mut builder = CircuitBuilder::new();
    let node = builder.node("v");
    builder.capacitor(node, GROUND, C);
    builder.resistor(node, GROUND, 1000.);
    let sim = Simulator::new(
        builder.build()?,
        Config {
            method: Method::SpiceTrap,
            initial_step: 1e-9,
            max_step: 1e-9,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let sigma = x4_input_sigma(&sim, 8e-9, 512, 17, |s| Ok(s.voltage(node)))?;
    let expected = (1.380649e-23_f64 * 300.15 / C).sqrt();
    assert!((sigma / expected - 1.).abs() < 0.12);
    assert_eq!(sim.time, 0.);
    let result = ascend(&[1.], &[[0.5, 1.5]], 4. * sigma, 1, |x| {
        Ok(Evaluation {
            surfaces: vec![plane(3. - x[0], &[-1.])],
            sigma_n: x4_input_sigma(&sim, 8e-9, 512, 17, |s| Ok(s.voltage(node) / x[0]))?,
        })
    })?;
    assert_eq!(result.accepted, 0);
    assert_eq!(result.evaluation.sigma_n, sigma);
    Ok(())
}

#[test]
fn resizing_deck_updates_all_four_junctions_and_preserves_other_cards() -> Result<()> {
    let mut deck = parse_spice_str("geometry\n.model mos PSP103VA\nN1 a b 0 0 mos w=1u ad=2p mult=3 ad=1p\nN2 b a 0 0 mos w=2u\n.end",None)?;
    let other = deck.elements()[1].args.clone();
    let sizing = MosSizing {
        width: 2e-6,
        length: 0.13e-6,
        fingers: 2,
        diffusion_depth: 0.34e-6,
    };
    deck.set_mos_sizing("N1", sizing)?;
    deck.set_mos_sizing("N1", sizing)?;
    let args = &deck.elements()[0].args[1..];
    let pairs = args.as_chunks::<2>().0;
    assert_eq!(pairs.len(), 8);
    for (key, expected) in [
        ("w", 2e-6),
        ("l", 1.3e-7),
        ("nf", 2.),
        ("as", 6.8e-13),
        ("ad", 3.4e-13),
        ("ps", 5.36e-6),
        ("pd", 2.68e-6),
        ("mult", 3.),
    ] {
        let value = pairs.iter().find(|[name, _]| name == key).unwrap()[1]
            .parse::<f64>()
            .unwrap();
        assert!((value / expected - 1.).abs() < 1e-14, "{key}");
    }
    assert!(deck
        .set_mos_sizing(
            "N1",
            MosSizing {
                fingers: 0,
                ..sizing
            }
        )
        .is_err());
    assert_eq!(deck.elements()[1].args, other);
    Ok(())
}

#[test]
fn opposing_steep_gradients_meet_at_three_surface_optimum() -> Result<()> {
    // The first two planes form a narrow ridge. The third caps it at
    // (x0, y0). A wide box magnifies cancellation of the scaled gradients.
    for (half_width, x0, y0) in [(1., 0., 0.05), (10., 0.001, 0.)] {
        let result = ascend(&[0., 0.], &[[-half_width, half_width]; 2], 1., 10, |d| {
            let x = d[0] - x0;
            let y = d[1] - y0;
            Ok(Evaluation {
                surfaces: vec![
                    plane(3. + 100. * x + y, &[100., 1.]),
                    plane(3. - 100. * x + y, &[-100., 1.]),
                    plane(3. - y, &[0., -1.]),
                ],
                sigma_n: 0.,
            })
        })?;
        assert!((result.design[0] - x0).abs() < 1e-10);
        assert!((result.design[1] - y0).abs() < 1e-10);
        assert!((result.evaluation.worst_beta() - 3.).abs() < 1e-10);
    }
    Ok(())
}
