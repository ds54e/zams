//! Split an unresolved phase/amplitude pair in the continuous HB pencil.
use super::*;
use crate::linear::SparseFactor;

fn transpose(a: &Matrix) -> Matrix {
    let mut t = Matrix::new(a.dim());
    for i in 0..a.dim() {
        for &(j, v) in a.row(i) {
            t.add(j, i, v);
        }
    }
    t
}

// Independently reduce J+sC to a two-quadrature port. Clamp its real and
// imaginary parts in turn. The returned port currents give Y(0), and the
// currents after backsolving -C x give Y'(0). One root is free phase, so
// the slow amplitude exponent is -tr(Y'(0)^-1 Y(0)) to first order.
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
    jacs: &[Jacobian],
    x: &[Vec<Z>],
    ppv: &[Vec<Z>],
    b: &[Vec<Z>],
    f0: f64,
) -> Result<(f64, f64)> {
    let k = x.len() - 1;
    let dim = x[0].len();
    let mut j = transpose(&harmonic_transpose(jacs, k, TAU * f0, false));
    let ct = harmonic_transpose(jacs, k, 0., true);
    let c = transpose(&ct);
    let size = j.dim() - 1;
    let (slot, _) = phase_border(x)?;
    let p = slot % dim;
    let expected = port_rate(&j, &c, [dim + p, 2 * dim + p])?;
    // The packed left vector has double weight on non-DC harmonics.
    let mut left = pack(ppv);
    for a in &mut left[dim..] {
        *a *= 2.;
    }
    left.push(0.);
    let row = ct.product(&left);
    for (i, value) in pack(b).into_iter().enumerate() {
        j.add(i, size, value);
        j.add(size, i, row[i]);
    }
    let mut lu = SparseFactor::analyze(&j)?;
    lu.factor(&j)?;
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
    if !(lambda.is_finite()
        && lambda < 0.
        && root.im.abs() <= 1e-6 * root.re.abs()
        && (expected / lambda - 1.).abs() <= 0.02)
    {
        return Err(error(format!(
            "unresolved exponent {lambda:e}, port estimate {expected:e}"
        )));
    }
    // Recover the isolated eigenvector and test the original pencil,
    // including the physical phase row omitted by the constrained solve.
    let mut v = pack(x);
    let norm = |a: &[f64]| a.iter().fold(0_f64, |r, x| r.hypot(*x));
    for _ in 0..8 {
        v = inverse(&v);
        let scale = norm(&v);
        for a in &mut v {
            *a /= scale;
        }
    }
    v.push(0.);
    let mut residual = j.product(&v);
    let cv = c.product(&v);
    for (r, q) in residual.iter_mut().zip(&cv) {
        *r += lambda * q;
    }
    let defect = norm(&residual[..size]) / norm(&cv);
    if !defect.is_finite() || defect > 1e-3 * lambda.abs() {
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
        let ppv = bins(Z::new(0., 1.), Z::new(0.5, 0.));
        certify(&jacs, &x, &ppv, &b, f0)
    };
    let (_, gap) = certify_mode(-1.).unwrap();
    assert!((gap / -(-1e-7 / f0).exp_m1() - 1.).abs() < 1e-6);
    let err = certify_mode(1e-8 * f0).unwrap_err().to_string();
    assert!(err.contains("unresolved exponent"), "{err}");
    let err = certify_mode(0.).unwrap_err().to_string();
    assert!(err.contains("singular"), "{err}");
}
