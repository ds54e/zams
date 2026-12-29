//! Split an unresolved phase/transverse pair in the continuous HB pencil.
use super::*;
use crate::linear::SparseFactor;

// Independently reduce J+sC to a two-quadrature port. Clamp its real and
// imaginary parts in turn. The returned port currents give Y(0), and the
// currents after backsolving -C x give Y'(0). One root is free phase, so
// the slow amplitude exponent is -tr(Y'(0)^-1 Y(0)) to first order.
// The transposed pencil gives Y^T with the same trace estimate.
fn port_rate(j: &Matrix, c: &Matrix, port: [usize; 2]) -> Result<f64> {
    let n = j.dim();
    let mut clamp = Matrix::new(n);
    for i in 0..n {
        if port.contains(&i) || i == n - 1 {
            clamp.add(i, i, 1.);
        } else {
            for &(col, value) in j.row(i) {
                clamp.add(i, col, value);
            }
        }
    }
    let mut lu = SparseFactor::analyze(&clamp)?;
    lu.factor(&clamp)?;
    let mut work = vec![0.; n];
    let mut y = [Z::default(); 2];
    let mut d = y;
    let read = |v: &[f64]| Z::new(v[port[0]], v[port[1]]);
    for (i, &p) in port.iter().enumerate() {
        let mut x = vec![0.; n];
        x[p] = 1.;
        lu.solve(&mut x, &mut work);
        y[i] = read(&j.product(&x));
        let mut rhs = c.product(&x);
        let direct = read(&rhs);
        for row in port {
            rhs[row] = 0.;
        }
        lu.solve(&mut rhs, &mut work);
        d[i] = direct - read(&j.product(&rhs));
    }
    let det = |a: Z, b: Z| a.re * b.im - a.im * b.re;
    Ok(-(det(y[0], d[1]) + det(d[0], y[1])) / det(d[0], d[1]))
}

pub(super) fn certify(
    j: &Matrix,
    c: &Matrix,
    dim: usize,
    phase_slot: usize,
    f0: f64,
) -> Result<(f64, f64)> {
    // Work with the same bordered transpose as the timing adjoint.
    // Each nonzero left mode satisfies b^T v = 0 since b = C x' and
    // J x' = 0. This avoids the large phase shift of the right mode
    // when a slow bias perturbation changes the oscillator frequency.
    let size = j.dim() - 1;
    let p = phase_slot % dim;
    let expected = port_rate(j, c, [dim + p, 2 * dim + p])?;
    let mut lu = SparseFactor::analyze(j)?;
    lu.factor(j)?;
    let mut work = vec![0.; size + 1];
    let mut inverse = |v: &[f64]| {
        let mut rhs = c.product(v);
        lu.solve(&mut rhs, &mut work);
        rhs.truncate(size);
        for a in &mut rhs {
            *a = -*a;
        }
        rhs
    };
    let roots = crate::floquet::projected_values(size, size, 24, |v| Ok(inverse(v)))
        .map_err(|e| error(e.to_string()))?;
    let root = roots[0];
    let lambda = root.re.recip();
    if !(lambda.is_finite() && lambda < 0. && root.im.abs() <= 1e-6 * root.re.abs()) {
        return Err(error(format!(
            "unresolved exponent {lambda:e}, port estimate {expected:e}"
        )));
    }
    // Start densely since the orbit itself need not excite a bias pole.
    let mut v: Vec<_> = (1..=size).map(|i| (i as f64).cos()).collect();
    let norm = |a: &[f64]| a.iter().fold(0_f64, |r, x| r.hypot(*x));
    for _ in 0..8 {
        v = inverse(&v);
        let scale = norm(&v);
        for a in &mut v {
            *a /= scale;
        }
    }
    // A one-way bias network has a left mode supported entirely at DC.
    // If the port estimate cannot confirm the mode, require the DC part
    // alone to satisfy every harmonic of the original pencil.
    let amplitude = (expected / lambda - 1.).abs() <= 0.02;
    if !amplitude {
        v[dim..].fill(0.);
    }
    // Drop the border reaction to test every physical equation of the
    // unbordered pencil, including the one at the phase slot.
    v.push(0.);
    let mut residual = j.product(&v);
    let cv = c.product(&v);
    for (r, q) in residual.iter_mut().zip(&cv) {
        *r += lambda * q;
    }
    let charge = norm(&cv);
    let defect = norm(&residual[..size]) / charge;
    if !charge.is_finite() || !defect.is_finite() || defect > 1e-3 * lambda.abs() {
        return Err(error(format!(
            "eigen-residual {defect:e} for exponent {lambda:e}"
        )));
    }
    Ok(((lambda / f0).exp(), -(lambda / f0).exp_m1()))
}

// Exercise deflation directly. A floating capacitor stops the CLI at DC,
// and the mesh can reject a third near-neutral mode before this check.
#[test]
fn deflation_rejects_hidden_growth_and_isolated_charge() {
    // Parallel LC at omega=1, C=1/2, L=2. The differential conductance
    // g(1+2cos(2t)) damps only the cosine quadrature at K=1. Append an
    // independent unit capacitor whose voltage grows at rate lambda.
    let f0 = TAU.recip();
    let certify_mode = |lambda: f64| {
        let jacs: Vec<_> = (0..16)
            .map(|i| {
                let mut g = Matrix::new(3);
                g.add(0, 0, 5e-8 * (1. + 2. * (TAU * i as f64 / 8.).cos()));
                g.add(0, 1, 1.);
                g.add(1, 0, -1.);
                g.add(2, 2, -lambda);
                let mut c = Matrix::new(3);
                c.add(0, 0, 0.5);
                c.add(1, 1, 2.);
                c.add(2, 2, 1.);
                (g, c)
            })
            .collect();
        let bins = |v, i| [vec![Z::default(); 3], vec![v, i, Z::default()]];
        let x = bins(Z::new(0.5, 0.), Z::new(0., -0.25));
        let b = bins(Z::new(0., 0.25), Z::new(0.5, 0.));
        let border = phase_border(&x)?;
        let j = bordered_transpose(&jacs, &b, border, TAU * f0);
        let c = harmonic_transpose(&jacs, 1, 0., true);
        certify(&j, &c, 3, border.0, f0)
    };
    let (_, gap) = certify_mode(-1.).unwrap();
    assert!((gap / -(-1e-7 / f0).exp_m1() - 1.).abs() < 1e-6);
    let (_, gap) = certify_mode(-1e-8 * f0).unwrap();
    assert!((gap / -(-1e-8_f64).exp_m1() - 1.).abs() < 1e-6);
    let err = certify_mode(1e-8 * f0).unwrap_err().to_string();
    assert!(err.contains("unresolved exponent"), "{err}");
    let err = certify_mode(0.).unwrap_err().to_string();
    assert!(err.contains("singular"), "{err}");
}
