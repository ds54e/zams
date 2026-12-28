//! Finely segmented RLC networks with the 50 Ω port terminations of pdk rc.

use super::*;
use crate::wide_touchstone::{convert, Parameter};
use std::f64::consts::TAU;

const Z0: f64 = 50.;
const BAND: f64 = TAU * 10e9;

// Each section is series R, series L and a shunt C. The Y has three
// equal arms, each half a line, so every port pair spans n sections.
fn network(n: usize, ports: usize) -> Result<Rlc> {
    let (arms, length) = if ports == 3 { (3, n / 2) } else { (1, n) };
    let m = arms * length;
    let nodes = 2 * m + 1;
    let mut g = Matrix::new(nodes);
    let mut c = Matrix::new(nodes);
    let mut l = Matrix::new(m);
    let mut e = Matrix::new(m);
    let mut b = vec![vec![0.; nodes]; ports];
    for (i, port) in b.iter_mut().enumerate() {
        port[i] = 1.;
        g.add(i, i, 1. / Z0);
    }
    let mut internal = ports.max(2)..nodes;
    let root = if arms == 1 {
        0
    } else {
        internal.next().unwrap()
    };
    for arm in 0..arms {
        let far = if arms == 1 { 1 } else { arm };
        g.add(far, far, 1e-3);
        let mut start = root;
        for i in 0..length {
            let k = arm * length + i;
            let mid = internal.next().unwrap();
            let end = if i + 1 == length {
                far
            } else {
                internal.next().unwrap()
            };
            let conductance = n as f64 / 20.;
            for (p, q) in [(start, mid), (mid, start)] {
                g.add(p, p, conductance);
                g.add(p, q, -conductance);
            }
            l.add(k, k, 2.5e-9 / n as f64);
            e.add(k, mid, 1.);
            e.add(k, end, -1.);
            c.add(end, end, 0.5e-12 / n as f64);
            start = end;
        }
    }
    Rlc::new(g, c, l, e, b)
}

// Independent normalized ABCD cascade. The 1 kΩ load belongs to the device.
fn line_s(n: usize, w: f64) -> [Z; 4] {
    let one = Z::new(1., 0.);
    let z = Z::new(20., w * 2.5e-9) * (1. / (Z0 * n as f64));
    let y = Z::new(0., w * 0.5e-12 * Z0 / n as f64);
    let (mut a, mut b, mut c, mut d) = (one, Z::default(), Z::default(), one);
    for _ in 0..n {
        b += a * z;
        d += c * z;
        a += b * y;
        c += d * y;
    }
    a += b * (Z0 / 1000.);
    c += d * (Z0 / 1000.);
    let sum = a + b + c + d;
    let t = (one * 2.) / sum;
    [(a + b - c - d) / sum, t, t, (d + b - c - a) / sum]
}

// A 1 V step through a 50 Ω source. Reuse the backward Euler factor
// of the signed MNA pencil at every step from zero initial conditions.
fn step_response(a: &Rlc, dt: f64) -> Result<Columns> {
    let shift = dt.recip();
    let lu = a.factor(shift, 1)?;
    let mut x = vec![0.; a.states()];
    let mut work = x.clone();
    let mut out = vec![];
    for _ in 0..500 {
        let (v, i) = x.split_at(a.g.dim());
        let mut rhs: Vec<_> = a.c.product_rows(v).map(|u| shift * u).collect();
        rhs.extend(a.l.product_rows(i).map(|u| -shift * u));
        for (f, &b) in rhs.iter_mut().zip(&a.b_v[0]) {
            *f += b / Z0;
        }
        lu.solve(&mut rhs, &mut work);
        x = rhs;
        out.push(a.b_v.iter().map(|b| dot(b, &x)).collect());
    }
    Ok(out)
}

// Compare the coefficients as well as output samples, including signed zeros.
fn bits(model: &SprimModel) -> Result<Vec<u64>> {
    let (g, c, l, e, b) = model.reduced().blocks();
    let mut bits = vec![];
    for a in [g, c, l, e] {
        bits.push(a.dim() as u64);
        for i in 0..a.dim() {
            bits.push(a.row(i).len() as u64);
            for &(j, value) in a.row(i) {
                bits.extend([j as u64, value.to_bits()]);
            }
        }
    }
    bits.extend(b.iter().flatten().map(|x| x.to_bits()));
    for z in model
        .sweep(&[0., 1., BAND / 100., BAND / 2., BAND])?
        .iter()
        .flatten()
    {
        bits.extend([z.re.to_bits(), z.im.to_bits()]);
    }
    Ok(bits)
}

fn relative(x: &[Z], y: &[Z]) -> f64 {
    let delta = x.iter().zip(y).map(|(&a, &b)| (a - b).norm2()).sum::<f64>();
    (delta / y.iter().map(|a| a.norm2()).sum::<f64>()).sqrt()
}

fn check_network(n: usize, ports: usize) -> Result<()> {
    let full = network(n, ports)?;
    let omega: [_; 101] = std::array::from_fn(|i| TAU * (i as f64 * 1e8));
    for order in 2..=16 {
        let case = format!("{n} sections, {ports} ports, order {order}");
        let points = [(0., order), (0.65 * BAND, order)];
        let model = full.reduce(&points, 1e-11, 1)?;
        assert!(model.reduced().states() < full.states(), "{case}");
        let one = bits(&model)?;
        for threads in [4, 8] {
            let other = full.reduce(&points, 1e-11, threads)?;
            assert!(one == bits(&other)?, "{case}, {threads} threads");
        }

        // Match the CLI's full MNA comparison at all 101 frequencies.
        let cert = model.certify(&full, &omega, 1e-12)?;
        let tol = match order {
            2 => 3e-6,
            3 => 3e-9,
            _ => 1e-10,
        };
        assert!(cert.max_relative_error < tol, "{case} {cert:?}");
        let a = model.reduced();
        let peak_g = (0..a.g.dim()).map(|i| a.g.get(i, i)).fold(0., f64::max);
        assert!(cert.min_eig_g >= -1e-12 * peak_g, "{case} {cert:?}");
        assert!(cert.min_eig_c >= 0. && cert.min_eig_l > 0., "{case}");
        assert!(cert.min_passivity_margin > 0., "{case}");
        assert!(cert.max_reciprocity_defect < 1e-12, "{case}");
        for m in [&a.g, &a.c, &a.l] {
            for i in 0..m.dim() {
                for &(j, x) in m.row(i) {
                    assert_eq!(x.to_bits(), m.get(j, i).to_bits(), "{case}");
                }
            }
        }

        // H already includes the terminations. S = 2H/Z0 - I.
        for (mut s, w) in model.sweep(&omega)?.into_iter().zip(omega) {
            for (k, z) in s.iter_mut().enumerate() {
                *z = *z * (2. / Z0);
                if k / ports == k % ports {
                    z.re -= 1.;
                }
            }
            let (_, sigma_sq) = eigen_bounds("S* S", ports, |i, j| {
                s.chunks_exact(ports)
                    .fold(Z::default(), |sum, row| sum + row[i].conj() * row[j])
            })?;
            assert!(sigma_sq < 1., "{case}, ω={w:e}, σ²={sigma_sq:e}");
            if ports == 2 {
                let exact = line_s(n, w);
                let admittance =
                    |x: &[Z]| convert(x, Parameter::S, Parameter::Y, &[Z0; 2]).unwrap();
                let s_error = relative(&s, &exact);
                let y_error = relative(&admittance(&s), &admittance(&exact));
                assert!(
                    s_error < 3. * tol && y_error < 3. * tol,
                    "{case}, ω={w:e}, S error {s_error:e}, Y error {y_error:e}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn two_port_lines_through_10_ghz() -> Result<()> {
    for n in [50, 100, 200, 400] {
        check_network(n, 2)?;
    }
    Ok(())
}

#[test]
fn three_port_y_through_10_ghz() -> Result<()> {
    for n in [50, 200, 400] {
        check_network(n, 3)?;
    }
    Ok(())
}

#[test]
fn near_end_only() -> Result<()> {
    let full = network(200, 1)?;
    let model = full.reduce(&[(0., 6), (0.65 * BAND, 6)], 1e-11, 1)?;
    let cert = model.certify(&full, &[0., BAND / 100., BAND / 2., BAND], 1e-12)?;
    assert!(cert.max_relative_error < 1e-8, "{cert:?}");
    Ok(())
}

#[test]
fn numerical_errors_identify_the_failed_check() -> Result<()> {
    let mut full = network(50, 2)?;
    let model = full.reduce(&[(0., 2)], 1e-11, 1)?;
    // A zero excitation spans no voltage directions and makes the
    // reference impedance norm zero for a nonzero reduced response.
    for port in &mut full.b_v {
        port.fill(0.);
    }
    let err = full.reduce(&[(0., 2)], 1e-11, 1).unwrap_err();
    assert!(err.to_string().contains("empty voltage basis"), "{err}");
    let err = model.certify(&full, &[TAU], 1e-12).unwrap_err();
    assert!(
        err.to_string()
            .contains("relative impedance error at 1e0 Hz"),
        "{err}"
    );
    Ok(())
}

#[test]
fn step_tracks_full_mna_at_both_ends() -> Result<()> {
    for n in [200, 400] {
        let full = network(n, 2)?;
        let reference = step_response(&full, 1e-12)?;
        // At DC only the source, the 20 Ω line and the parallel loads remain.
        let dc = 1. / (1. + 70. * (1. / Z0 + 1e-3));
        assert!((reference.last().unwrap()[1] - dc).abs() < 1e-6);
        for (order, limit) in [(8, 1e-3), (16, 2e-6)] {
            let model = full.reduce(&[(0., order), (0.65 * BAND, order)], 1e-11, 1)?;
            let step = step_response(model.reduced(), 1e-12)?;
            for (k, (actual, expected)) in step.iter().zip(&reference).enumerate() {
                for (port, (x, y)) in actual.iter().zip(expected).enumerate() {
                    assert!(
                        (x - y).abs() < limit,
                        "{n} sections, order {order}, port {port}, t={} ps, {x} vs {y}",
                        k + 1
                    );
                }
            }
        }
    }
    Ok(())
}
