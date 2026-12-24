//! Independent circuit and Fourier oracles for a harmonic power-wave load.
use std::f64::consts::TAU;
use zams_solve::{Complex64 as Z, *};

const F0: f64 = 1e6;
const Z0: f64 = 50.;
const ONE: Z = Z::new(1., 0.);

fn cosine(dc: f64) -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[dc, 1., F0, 0., 0., 90.],
        1e-9,
        1e-6,
    )?))
}

fn thevenin() -> Result<(Circuit, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let [source, mid, p, n] = ["src", "mid", "p", "return"].map(|s| b.node(s));
    b.voltage(source, GROUND, cosine(1.25)?);
    b.resistor(source, mid, 70.);
    b.inductor(mid, p, 40. / (TAU * F0));
    b.resistor(n, GROUND, 10.);
    Ok((b.build()?, p, n))
}

fn same_bits(a: &LoadPullPoint, b: &LoadPullPoint) {
    assert_eq!(a.orbit.harmonics.len(), b.orbit.harmonics.len());
    assert_eq!(a.load_current.len(), b.load_current.len());
    let coeffs = |point: &LoadPullPoint| -> Vec<_> {
        point
            .orbit
            .harmonics
            .iter()
            .flatten()
            .chain(&point.load_current)
            .map(|v| [v.re.to_bits(), v.im.to_bits()])
            .collect()
    };
    assert_eq!(coeffs(a), coeffs(b));
}

#[test]
fn thevenin_conjugate_match_and_power_circles() -> Result<()> {
    let (c, p, n) = thevenin()?;
    let zs = Z::new(80., 40.);
    let gs = (zs - ONE * Z0) / (zs + ONE * Z0);
    let t = 1. - gs.abs().powi(2);
    let available = 1. / (8. * zs.re); // 1 V peak open circuit
                                       // Constant-power circles in the reflection-coefficient plane. Ratio one
                                       // collapses to the conjugate match, ratio zero is the entire unit circle.
    for ratio in [1., 0.9, 0.5, 0.1, 0.] {
        let denominator = t + ratio * gs.abs().powi(2);
        let center = gs.conj() * (ratio / denominator);
        let radius = t * (1. - ratio).sqrt() / denominator;
        for i in 0..8 {
            let (sin, cos) = (i as f64 * TAU / 8.).sin_cos();
            // Use exact cardinal points. Round the diagonal directions inward
            // so their binary64 coordinates still describe passive loads.
            let direction = match i {
                0 => ONE,
                2 => Z::new(0., 1.),
                4 => Z::new(-1., 0.),
                6 => Z::new(0., -1.),
                _ => Z::new(cos, sin) * (1. - f64::EPSILON),
            };
            let gamma = center + direction * radius;
            c.set_osdi_workers(1);
            let point = c.harmonic_balance_load_pull(F0, (p, n), Z0, &[gamma])?;
            c.set_osdi_workers(20);
            same_bits(
                &point,
                &c.harmonic_balance_load_pull(F0, (p, n), Z0, &[gamma])?,
            );
            let block = &point.orbit.harmonics[1];
            let v = block[p.0] - block[n.0];
            let i = point.load_current[1];
            let power = 2. * (v * i.conj()).re;
            assert!(
                (power / available - ratio).abs() <= 1e-10,
                "{gamma:?}: {power:e}"
            );
            assert!((v + zs * i - ONE * 0.5).abs() <= 1e-10);
            assert!(((ONE + gamma) * Z0 * i - (ONE - gamma) * v).abs() <= 1e-10);
            assert_eq!(
                point.orbit.harmonics[0][p.0] - point.orbit.harmonics[0][n.0],
                ONE * 1.25
            );
            assert_eq!(point.load_current[0], Z::default());
        }
    }
    Ok(())
}

// Drive a Norton PA model with u=cos(wt). Its output injection is
// 10 mA * (u² + u³), giving nonzero independent DC, h=2 and h=3 oracles.
struct PolynomialPa([Node; 2]);
impl DeviceEval for PolynomialPa {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        row == 1 && col == 0
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let u = p.x[0];
        s.f[1] = -0.01 * (u * u + u * u * u);
        s.jf[2] = -0.01 * (2. * u + 3. * u * u);
        EvalFlags::default()
    }
}

#[test]
fn class_f_short_and_open_with_generated_harmonics() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [input, out] = ["in", "out"].map(|s| b.node(s));
    b.voltage(input, GROUND, cosine(0.)?);
    b.device(Box::new(PolynomialPa([input, out])));
    b.resistor(out, GROUND, 80.);
    let c = b.build()?;
    let matched = c.harmonic_balance_load_pull(F0, (out, GROUND), Z0, &[Z::default(); 5])?;
    let gamma = [
        Z::new(0.3, -0.4),
        Z::new(-1., 0.),
        ONE,
        Z::default(),
        Z::default(),
    ];
    c.set_osdi_workers(1);
    let point = c.harmonic_balance_load_pull(F0, (out, GROUND), Z0, &gamma)?;
    c.set_osdi_workers(20);
    same_bits(
        &point,
        &c.harmonic_balance_load_pull(F0, (out, GROUND), Z0, &gamma)?,
    );
    let v = |h: usize| point.orbit.harmonics[h][out.0];
    let i = &point.load_current;
    for orbit in [&point, &matched] {
        assert!((orbit.orbit.harmonics[0][out.0] - ONE * 0.4).abs() < 1e-12);
        assert!(orbit.load_current[0].abs() < 1e-14);
    }
    assert!(v(2).abs() < 1e-12);
    assert!((i[2] - ONE * 0.0025).abs() < 1e-14);
    assert!((v(3) - ONE * 0.1).abs() < 1e-12);
    assert!(i[3].abs() < 1e-14);
    for (index, g) in gamma.into_iter().enumerate() {
        let h = index + 1;
        assert!(((ONE + g) * Z0 * i[h] - (ONE - g) * v(h)).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn load_pull_preserves_a_sub_ulp_drive_on_a_linear_row_of_a_nonlinear_circuit() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [port, input, out] = ["port", "in", "out"].map(|s| b.node(s));
    let peak = 2_f64.powi(-60);
    let wave = AnalyticWaveform::parse("sin", &[1., peak, F0, 0., 0., 90.], 1e-9, 1.)?;
    b.voltage(port, GROUND, Source::Analytic(wave));
    b.resistor(input, GROUND, 1.);
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(PolynomialPa([input, out])));
    let point = b
        .build()?
        .harmonic_balance_load_pull(F0, (port, GROUND), Z0, &[Z::default()])?;
    let v = point.orbit.harmonics[1][port.0];
    assert!((v - ONE * (0.5 * peak)).abs() < 1e-12 * peak);
    assert!((point.load_current[1] * Z0 - v).abs() < 1e-12 * peak);
    Ok(())
}

#[test]
fn validates_load_and_preserves_near_boundary_coefficients() -> Result<()> {
    let (c, p, n) = thevenin()?;
    let solve = |pair, z0, gamma: &[Z]| c.harmonic_balance_load_pull(F0, pair, z0, gamma);
    for z0 in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(solve((p, n), z0, &[ONE]).is_err());
    }
    for g in [
        Z::new(1. + f64::EPSILON, 0.),
        Z::new(0.8, 0.8),
        Z::new(-1., 2_f64.powi(-30)),
        Z::new(1_f64.next_down(), 2_f64.powi(-26)), // squared norm is 1 + 2^-106
        Z::new(f64::from_bits(1), 1.),
        Z::new(0.6, 0.8), // the represented squares sum to just above one
        Z::new(0., f64::NAN),
    ] {
        assert!(!g.on_closed_unit_disk());
        assert!(solve((p, n), Z0, &[g]).is_err());
    }
    for g in [ONE, Z::new(0.6, 0.8_f64.next_down())] {
        assert!(g.on_closed_unit_disk());
        solve((p, n), Z0, &[g])?;
    }
    for pair in [(p, p), (Node(1234), n)] {
        assert!(solve(pair, Z0, &[ONE]).is_err());
    }
    for k in [0, 32] {
        assert!(solve((p, n), Z0, &vec![ONE; k]).is_err());
    }
    // Ground on the positive side also exercises the load-current orientation.
    // A small reactive part either side of the chart is still distinguishable
    // from the ideal short/open by orders of magnitude above roundoff.
    for re in [-1., 1.] {
        let g = Z::new(re * (1. - 1e-9), 2e-8);
        let point = solve((GROUND, p), Z0, &[g])?;
        let v = Z::default() - point.orbit.harmonics[1][p.0];
        let i = point.load_current[1];
        let zs = Z::new(70., 40.);
        let den = (ONE + g) * Z0 + (ONE - g) * zs;
        let vr = (ONE + g) * (-0.5 * Z0) / den;
        let ir = (ONE - g) * -0.5 / den;
        assert!((v - vr).abs() <= 1e-10 * vr.abs());
        assert!((i - ir).abs() <= 1e-10 * ir.abs());
    }
    Ok(())
}

#[test]
fn capacitor_blocked_bias_supplies_no_dc_power() -> Result<()> {
    // The open 1.8 V, 75 ohm Norton port loses one ulp in the DC solve,
    // which would give 5.33e-18 W and an unbounded apparent efficiency.
    let bias = 1.8;
    let z = 75.;
    for leak in [None, Some(1e12)] {
        let mut b = CircuitBuilder::new();
        let [input, mid, out] = ["in", "mid", "out"].map(|s| b.node(s));
        b.rf_port(input, GROUND, z, bias)?;
        b.current(
            GROUND,
            input,
            Source::Analytic(AnalyticWaveform::parse("sin", &[0., 0.02, F0], 1e-9, 1e-6)?),
        );
        b.capacitor(input, mid, 1e-6);
        if let Some(r) = leak {
            b.resistor(input, GROUND, r);
        }
        b.resistor(mid, GROUND, 50.);
        b.device(Box::new(PolynomialPa([mid, out])));
        b.resistor(out, GROUND, 80.);
        let c = b.build()?;
        let solve = |workers| {
            c.set_osdi_workers(workers);
            c.harmonic_balance_load_pull(F0, (out, GROUND), Z0, &[Z::default(); 3])
        };
        let point = solve(1)?;
        same_bits(&point, &solve(20)?);
        let v = point.orbit.harmonics[0][input.0].re;
        let dc = bias * ((bias - v) / z);
        if let Some(r) = leak {
            assert!((dc / (bias * bias / (z + r)) - 1.).abs() < 1e-5);
        } else {
            assert_eq!(dc, 0.);
        }
    }
    Ok(())
}

#[test]
fn capacitor_blocked_voltage_source_has_zero_mean_branch_current() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [source, input, out] = ["src", "in", "out"].map(|s| b.node(s));
    let branch = b.voltage(source, GROUND, cosine(1.2)?);
    b.resistor(source, input, 50.);
    b.capacitor(input, out, 1e-6);
    b.resistor(out, GROUND, 50.);
    let c = b.build()?;
    let solve = |workers| {
        c.set_osdi_workers(workers);
        c.harmonic_balance_load_pull(F0, (out, GROUND), Z0, &[Z::default()])
    };
    let point = solve(1)?;
    same_bits(&point, &solve(20)?);
    assert_eq!(point.orbit.harmonics[0][branch.0], Z::default());
    assert!(point.load_current[1].abs() > 0.);
    Ok(())
}
