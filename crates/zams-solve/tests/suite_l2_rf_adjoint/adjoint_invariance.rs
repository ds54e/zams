use std::f64::consts::TAU;
use zams_solve::{
    linear::Backend, parse_netlist, AcMismatchParameter, AcMismatchPolar, Complex64 as Z,
    DcMismatchParameter, Result, SensitivityTable, GROUND,
};

fn bits(z: Z) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

fn same_table(a: &SensitivityTable, b: &SensitivityTable) {
    assert_eq!(a.parameters.len(), b.parameters.len());
    for ((name, value), (other, nominal)) in a.parameters.iter().zip(&b.parameters) {
        assert_eq!(name, other);
        assert_eq!(value.to_bits(), nominal.to_bits());
    }
    assert_eq!(a.points.len(), b.points.len());
    for (p, q) in a.points.iter().zip(&b.points) {
        assert_eq!(
            p.frequency_hz.map(f64::to_bits),
            q.frequency_hz.map(f64::to_bits)
        );
        assert_eq!(bits(p.output), bits(q.output));
        assert_eq!(p.derivatives.len(), a.parameters.len());
        assert_eq!(q.derivatives.len(), a.parameters.len());
        for (&x, &y) in p.derivatives.iter().zip(&q.derivatives) {
            assert_eq!(bits(x), bits(y));
        }
    }
}

fn column(t: &SensitivityTable, name: &str) -> usize {
    t.parameters.iter().position(|(n, _)| n == name).unwrap()
}

#[test]
fn dc_common_resistance_scale_cancels_before_correlated_projection() -> Result<()> {
    let c = parse_netlist("V1 in 0 3\nRt in out 1024\nRb out 0 2048")?;
    let out = (c.node("out").unwrap(), GROUND);
    let names = ["rb", "rt"];
    let axes = names.map(|n| DcMismatchParameter::Primitive(n.into()));
    // Common and opposite fractional shifts of 1/16. Only the latter
    // changes 3 Rb / (Rt + Rb), even when the draws are correlated.
    let draws = [[(0, 128.), (1, 64.)], [(0, 128.), (1, -64.)]];
    let corr = [vec![1., -0.5], vec![-0.5, 1.]];
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let t = c.dc_sensitivity(out, &Backend::Sparse)?;
        let m = c.dc_mismatch_projected(out, &axes, &draws, Some(&corr), &Backend::Sparse)?;
        assert_eq!(m.output.to_bits(), t.points[0].output.re.to_bits());
        assert!((m.output - 2.).abs() < 1e-14);
        assert_eq!(m.parameters.len(), names.len());
        for (p, name) in m.parameters.iter().zip(names) {
            let j = column(&t, name);
            assert_eq!(p.nominal.to_bits(), t.parameters[j].1.to_bits());
            assert_eq!(
                p.derivative.to_bits(),
                t.points[0].derivatives[j].re.to_bits()
            );
        }
        assert_eq!(m.factors.len(), 2);
        assert!(m.factors[0].sensitivity.abs() < 1e-15);
        assert!(m.factors[0].contribution.abs() < 1e-15);
        assert!((m.factors[1].sensitivity - 1. / 12.).abs() < 1e-15);
        assert!((m.variance - 1. / 144.).abs() < 1e-15);
        assert!((m.factors[1].contribution - m.variance).abs() < 1e-15);
        let factors = m
            .factors
            .iter()
            .map(|f| [f.sensitivity.to_bits(), f.contribution.to_bits()])
            .collect::<Vec<_>>();
        Ok((t, (m.variance.to_bits(), factors)))
    };
    let (serial, a) = run(1)?;
    let (parallel, b) = run(20)?;
    same_table(&serial, &parallel);
    assert_eq!(a, b);
    Ok(())
}

// For unit R and C, H = 1/(1+jw). Both logarithmic derivatives
// equal -jw H², so opposite shifts preserve the time constant.
fn check_rc(t: &SensitivityTable, i: usize, drive: Z, output: Z, derivatives: &[Z], draws: &[Z]) {
    let p = &t.points[i];
    let jw = Z::new(0., TAU * p.frequency_hz.unwrap());
    let h = Z::new(1., 0.) / (Z::new(1., 0.) + jw);
    let expected = drive * h;
    let gradient = expected * h * jw * -1.;
    assert!((output - expected).abs() < 1e-12);
    assert_eq!(bits(output), bits(p.output));
    assert_eq!(derivatives.len(), 2);
    for (&d, name) in derivatives.iter().zip(["c1", "r1"]) {
        assert_eq!(bits(d), bits(p.derivatives[column(t, name)]));
        assert!((d - gradient).abs() < 1e-12);
    }
    assert_eq!(draws.len(), 2);
    assert!(draws[0].abs() < 1e-12);
    assert!((draws[1] - gradient * 2.).abs() < 1e-12);
}

fn projection_bits(
    draws: &[Z],
    covariance: [[f64; 2]; 2],
    rms: f64,
    polar: Option<&AcMismatchPolar>,
) -> Vec<u64> {
    // Independent draws, with only the common shift contributing.
    let v = [draws[1].re, draws[1].im];
    for i in 0..2 {
        for j in 0..2 {
            assert!((covariance[i][j] - v[i] * v[j]).abs() < 1e-12);
        }
    }
    assert!((rms - draws[1].abs()).abs() < 1e-12);
    let mut values = vec![rms];
    values.extend(covariance.into_iter().flatten());
    for z in draws {
        values.extend([z.re, z.im]);
    }
    if let Some(p) = polar {
        values.extend([p.magnitude, p.db, p.phase_deg]);
    }
    values.into_iter().map(f64::to_bits).collect()
}

fn rc_axes() -> [AcMismatchParameter; 2] {
    ["c1", "r1"].map(|n| AcMismatchParameter::Primitive(n.into()))
}
const DRAWS: [[(usize, f64); 2]; 2] = [[(0, 1.), (1, -1.)], [(0, 1.), (1, 1.)]];

#[test]
fn ac_time_constant_and_signed_zero_survive_parallel_sweep() -> Result<()> {
    let c = parse_netlist("V1 in 0 1 AC 1 -0\nR1 in out 1\nC1 out 0 1")?;
    let out = (c.node("out").unwrap(), GROUND);
    let hz: [f64; 40] = std::array::from_fn(|i| [1., -0., 0., 0.25][i % 4]);
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let t = c.ac_sensitivity(&hz, out, &Backend::Sparse)?;
        assert_eq!(
            t.parameters[column(&t, "v1.acphase")].1.to_bits(),
            (-0.0f64).to_bits()
        );
        let m = c.ac_mismatch(&hz, out, &rc_axes(), &DRAWS, None, &Backend::Sparse)?;
        assert_eq!(m.points.len(), hz.len());
        assert_eq!(t.points.len(), hz.len());
        let mut stats = Vec::new();
        for (i, p) in m.points.iter().enumerate() {
            assert!(p.polar.is_some());
            assert_eq!(p.frequency_hz.to_bits(), hz[i].to_bits());
            assert_eq!(t.points[i].frequency_hz.unwrap().to_bits(), hz[i].to_bits());
            check_rc(
                &t,
                i,
                Z::new(1., 0.),
                p.output,
                &p.derivatives,
                &p.sensitivities,
            );
            stats.push(projection_bits(
                &p.sensitivities,
                p.covariance,
                p.rms,
                p.polar.as_ref(),
            ));
        }
        Ok((t, stats))
    };
    let (serial, a) = run(1)?;
    let (parallel, b) = run(20)?;
    same_table(&serial, &parallel);
    assert_eq!(a, b);
    Ok(())
}

#[test]
fn hb_time_constant_invariance_at_repeated_fundamental_and_dc() -> Result<()> {
    let c = parse_netlist("V1 in 0 SIN(1 2 1)\nR1 in out 1\nC1 out 0 1")?;
    let out = (c.node("out").unwrap(), GROUND);
    let hs = [1, 0, 1];
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(1., 3)?;
        let t = c.hb_sensitivities(&orbit, &hs, out)?;
        let m = c.hb_mismatch(&orbit, &hs, out, &rc_axes(), &DRAWS, None)?;
        assert_eq!(t.points.len(), hs.len());
        assert_eq!(m.points.len(), hs.len());
        let mut stats = Vec::new();
        for (i, p) in m.points.iter().enumerate() {
            assert_eq!(p.harmonic, hs[i]);
            assert_eq!(p.frequency_hz.to_bits(), (hs[i] as f64).to_bits());
            assert_eq!(p.polar.is_some(), hs[i] != 0);
            assert_eq!(t.points[i].frequency_hz, Some(hs[i] as f64));
            let drive = if hs[i] == 0 {
                Z::new(1., 0.)
            } else {
                Z::new(0., -1.)
            };
            check_rc(&t, i, drive, p.output, &p.derivatives, &p.sensitivities);
            stats.push(projection_bits(
                &p.sensitivities,
                p.covariance,
                p.rms,
                p.polar.as_ref(),
            ));
        }
        assert_eq!(stats[0], stats[2]);
        Ok((t, stats))
    };
    let (serial, a) = run(1)?;
    let (parallel, b) = run(20)?;
    same_table(&serial, &parallel);
    assert_eq!(a, b);
    Ok(())
}
