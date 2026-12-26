//! Package-scale tests for multi-point SPRIM. The reference keeps every
//! series resistor, branch current and mutual term in the complex MNA.
use std::f64::consts::TAU;
use std::hint::black_box;
use std::time::{Duration, Instant};
use zams_solve::linear::{solve, Backend, Matrix};
use zams_solve::sprim_rlc::{Rlc, SprimError, SprimModel};
use zams_solve::Complex64 as Z;

const BAND: f64 = TAU * 20e9;
const TOL: f64 = 1e-11;

fn link(a: &mut Matrix, i: usize, j: usize, v: f64) {
    a.add(i, i, v);
    a.add(j, j, v);
    a.add(i, j, -v);
    a.add(j, i, -v);
}

// One segment is a series R, a coupled L, and distributed ground and
// inter-wire capacitance. Every cross section has a dense mutual block.
// The 50-ohm port drivers are Norton stamped, so BᵀX is in siemens.
fn package(lines: usize, sections: usize, length_mm: f64) -> Rlc {
    let n = lines * (2 * sections + 1);
    let m = lines * sections;
    let (mut g, mut c, mut l, mut e) = (
        Matrix::new(n),
        Matrix::new(n),
        Matrix::new(m),
        Matrix::new(m),
    );
    let mut b = vec![vec![0.; n]; lines];
    let dx = length_mm / sections as f64;
    for (wire, port) in b.iter_mut().enumerate() {
        port[wire] = 1. / 50.;
        g.add(wire, wire, 1. / 50.);
        g.add(
            2 * m + wire,
            2 * m + wire,
            1. / (36. + (wire % 5) as f64 * 6.),
        );
        for h in 0..=sections {
            let i = 2 * h * lines + wire;
            let weight = if h == 0 || h == sections { 0.5 } else { 1. };
            c.add(i, i, 0.10e-12 * dx * weight);
            if wire > 0 {
                link(&mut c, i, i - 1, 0.014e-12 * dx * weight);
            }
            if h == sections {
                break;
            }
            let branch = h * lines + wire;
            link(&mut g, i, i + lines, 1. / (0.6 * dx));
            e.add(branch, i + lines, 1.);
            e.add(branch, i + 2 * lines, -1.);
            for j in 0..lines {
                let d = j.abs_diff(wire);
                let coupling = if d == 0 {
                    1.
                } else {
                    0.18 * 0.36_f64.powi(d as i32 - 1)
                };
                l.add(branch, h * lines + j, 0.32e-9 * dx * coupling);
            }
        }
    }
    Rlc::new(g, c, l, e, b).unwrap()
}

fn verify(rom: &SprimModel, full: &Rlc, omega: &[f64]) {
    let (g, c, l, _, _) = rom.reduced().blocks();
    for a in [g, c, l] {
        for i in 0..a.dim() {
            for &(j, x) in a.row(i) {
                assert_eq!(x.to_bits(), a.get(j, i).to_bits());
            }
        }
    }
    for i in 0..c.dim() {
        assert!(c.row(i).iter().all(|&(j, x)| j == i && x >= 0.));
    }
    let cert = rom.certify(full, omega, 1e-13).unwrap();
    eprintln!(
        "{} -> {} states ({} + {}) {cert:?}",
        full.states(),
        rom.reduced().states(),
        g.dim(),
        l.dim()
    );
    assert!(cert.min_eig_g >= 0.);
    assert!(cert.min_eig_c >= 0.);
    assert!(cert.min_eig_l > 0.);
    assert!(cert.min_passivity_margin >= 0.);
    assert!(cert.max_reciprocity_defect < 1e-13);
    assert!(cert.max_relative_error < 1e-6);

    // Three DC blocks match six Taylor coefficients. Compare each order
    // separately since the coefficients carry different powers of seconds.
    let exact = full.moments(0., 6).unwrap();
    let reduced = rom.reduced().moments(0., 6).unwrap();
    for (i, (x, y)) in reduced.iter().zip(&exact).enumerate() {
        let error = relative(x, y);
        assert!(error < 1e-10, "DC moment {i} relative error {error:e}");
    }
}

fn median_time(mut run: impl FnMut() -> Vec<Vec<Z>>) -> Duration {
    let mut timings = [Duration::ZERO; 3];
    for dt in &mut timings {
        let start = Instant::now();
        let data = black_box(run());
        *dt = start.elapsed();
        assert!(!data.is_empty());
    }
    timings.sort();
    timings[1]
}

fn verify_bus(full: &Rlc, rom: &SprimModel) {
    let states = rom.reduced().states();
    assert!(full.states() >= 2000 && (80..=160).contains(&states));
    assert!(full.states() >= 15 * states);
    let grid: Vec<_> = (0..=100).map(|i| BAND * (i as f64 / 100.)).collect();
    // Warm both solvers, including the DC path. Time identical grids and
    // all port responses, including symbolic setup in each sweep.
    verify(rom, full, &grid);
    let reference = median_time(|| full.sweep(&grid).unwrap());
    let reduced = median_time(|| rom.sweep(&grid).unwrap());
    let speed = reference.as_secs_f64() / reduced.as_secs_f64();
    eprintln!("{states} states, 101 samples, full {reference:?}, SPRIM {reduced:?}, {speed:.2}x");
    assert!(speed >= 20., "sweep speedup {speed:.2}x");
}

#[test]
fn eight_wire_package_broadband_and_sweep_speed() {
    let full = package(8, 160, 2.);
    let rom = full.reduce(&[(0., 3), (0.65 * BAND, 2)], TOL, 4).unwrap();
    verify_bus(&full, &rom);
}

#[test]
fn sixteen_wire_package_random_complex_power() {
    let full = package(16, 80, 1.);
    let rom = full.reduce(&[(0., 3), (0.7 * BAND, 1)], TOL, 4).unwrap();
    verify_bus(&full, &rom);
    let mut seed = 0x5a17_0043_2026_u64;
    let mut random = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    let omega: Vec<_> = (0..100).map(|_| BAND * random()).collect();
    for y in rom.sweep(&omega).unwrap() {
        let z: Vec<_> = (0..16)
            .map(|_| Z::new(2. * random() - 1., 2. * random() - 1.))
            .collect();
        let mut power = Z::default();
        for (i, row) in y.as_chunks::<16>().0.iter().enumerate() {
            for (j, &x) in row.iter().enumerate() {
                power += z[i].conj() * x * z[j];
            }
        }
        assert!(power.re >= 0.);
    }
}

// Stacked 8×8 planes with nearest-neighbor rails, via resistance,
// bypass capacitance, and magnetic coupling between neighboring vias.
fn mesh() -> Rlc {
    let side = 8;
    let ports = side * side;
    let layers = 6;
    let m = layers * ports;
    let n = ports + 2 * m;
    let (mut g, mut c, mut l, mut e) = (
        Matrix::new(n),
        Matrix::new(n),
        Matrix::new(m),
        Matrix::new(m),
    );
    let mut b = vec![vec![0.; n]; ports];
    for (j, port) in b.iter_mut().enumerate() {
        port[j] = 1. / 50.;
        g.add(j, j, 1. / 50.);
        g.add(2 * m + j, 2 * m + j, 1. / 12.);
        for h in 0..=layers {
            let i = 2 * h * ports + j;
            let branch = h * ports + j;
            c.add(i, i, 12e-15);
            for (connected, d) in [(j % side > 0, 1), (j >= side, side)] {
                if connected {
                    link(&mut g, i, i - d, 1. / 5.);
                    link(&mut c, i, i - d, 2e-15);
                    if h < layers {
                        l.add(branch, branch - d, 0.6e-12);
                        l.add(branch - d, branch, 0.6e-12);
                    }
                }
            }
            if h < layers {
                link(&mut g, i, i + ports, 20.);
                e.add(branch, i + ports, 1.);
                e.add(branch, i + 2 * ports, -1.);
                l.add(branch, branch, 6e-12);
            }
        }
    }
    Rlc::new(g, c, l, e, b).unwrap()
}

#[test]
fn sixty_four_port_power_mesh() {
    let full = mesh();
    let rom = full.reduce(&[(0., 3), (0.6 * BAND, 1)], TOL, 8).unwrap();
    assert!(rom.reduced().states() < full.states() / 2);
    verify(
        &rom,
        &full,
        &[0., BAND * 0.01, BAND * 0.25, BAND * 0.5, BAND * 0.75, BAND],
    );
}

// Dimensionless, lightly damped coupled resonant lines. Units are chosen
// so Taylor coefficients of successive orders fit on the same scale.
fn ladder() -> Rlc {
    let n = 18;
    let (mut g, mut c, mut l, mut e) = (
        Matrix::new(n),
        Matrix::new(n),
        Matrix::new(n - 2),
        Matrix::new(n - 2),
    );
    let mut b = vec![vec![0.; n]; 2];
    b[0][0] = 1.;
    b[1][1] = 1.;
    for i in 0..n {
        g.add(i, i, 0.015 + 0.002 * (i % 3) as f64);
        c.add(i, i, 0.65 + 0.1 * (i % 5) as f64);
        if i >= 2 {
            e.add(i - 2, i - 2, 1.);
            e.add(i - 2, i, -1.);
            l.add(i - 2, i - 2, 1. + 0.04 * (i % 3) as f64);
            l.add(i - 2, (i - 2) ^ 1, 0.22);
        }
    }
    Rlc::new(g, c, l, e, b).unwrap()
}

fn dot(x: &[f64], y: &[f64]) -> f64 {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

// Plain PRIMA reference built independently on the original (unflipped)
// pencil. Project A and D with a single basis of the first q state blocks.
fn prima(full: &Rlc, shift: f64, q: usize) -> Vec<Vec<f64>> {
    let (g, c, l, e, b) = full.blocks();
    let n = g.dim();
    let mut a = Matrix::new(full.states());
    let mut d = Matrix::new(full.states());
    for i in 0..n {
        for &(j, x) in g.row(i) {
            a.add(i, j, x);
        }
        for &(j, x) in c.row(i) {
            d.add(i, j, x);
            a.add(i, j, x * shift);
        }
    }
    for i in 0..l.dim() {
        for &(j, x) in l.row(i) {
            d.add(n + i, n + j, x);
            a.add(n + i, n + j, x * shift);
        }
        for &(j, x) in e.row(i) {
            a.add(j, n + i, x);
            a.add(n + i, j, -x);
        }
    }
    let mut basis: Vec<Vec<f64>> = vec![];
    let mut rhs = b.to_vec();
    for x in &mut rhs {
        x.resize(full.states(), 0.);
    }
    for _ in 0..q {
        for x in &mut rhs {
            let mut u = solve(&a, x, &Backend::Auto).unwrap().0;
            *x = d.product(&u).into_iter().map(|t| -t).collect();
            for _ in 0..2 {
                for v in &basis {
                    let s = dot(v, &u);
                    for (t, w) in u.iter_mut().zip(v) {
                        *t -= s * w;
                    }
                }
            }
            let h = dot(&u, &u).sqrt();
            assert!(h > 1e-10);
            for t in &mut u {
                *t /= h;
            }
            basis.push(u);
        }
    }
    let project = |m: &Matrix| {
        let mut r = Matrix::new(basis.len());
        for (j, u) in basis.iter().enumerate() {
            let x = m.product(u);
            for (i, v) in basis.iter().enumerate() {
                r.add(i, j, dot(v, &x));
            }
        }
        r
    };
    let (a, d) = (project(&a), project(&d));
    let ports: Vec<Vec<f64>> = b
        .iter()
        .map(|x| basis.iter().map(|v| dot(v, x)).collect())
        .collect();
    let mut rhs = ports.clone();
    let mut out = vec![];
    for _ in 0..2 * q {
        let x: Vec<_> = rhs
            .iter()
            .map(|u| solve(&a, u, &Backend::Auto).unwrap().0)
            .collect();
        out.push(
            ports
                .iter()
                .flat_map(|b| x.iter().map(|v| dot(b, v)))
                .collect(),
        );
        rhs = x
            .iter()
            .map(|u| d.product(u).into_iter().map(|t| -t).collect())
            .collect();
    }
    out
}

fn relative(x: &[f64], y: &[f64]) -> f64 {
    (x.iter().zip(y).map(|(u, v)| (u - v).powi(2)).sum::<f64>() / dot(y, y)).sqrt()
}

#[test]
fn twice_the_moments_of_unsplit_prima() {
    let full = ladder();
    let (s, q) = (0.32, 3);
    let rom = full.reduce(&[(s, q)], TOL, 1).unwrap();
    let reference = full.moments(s, 2 * q).unwrap();
    let split = rom.reduced().moments(s, 2 * q).unwrap();
    let plain = prima(&full, s, q);
    assert_eq!(rom.reduced().states(), 2 * q * 2);
    for (i, m) in reference.iter().enumerate() {
        let a = relative(&split[i], m);
        let b = relative(&plain[i], m);
        eprintln!("Taylor term {i} SPRIM {a:e}, PRIMA {b:e}");
        assert!(a < 1e-10);
        if i < q {
            assert!(b < 1e-10);
        } else {
            assert!(b > 1e-5);
        }
    }
}

#[test]
fn interpolates_both_shifts_after_deflation() {
    let full = ladder();
    let points = [(0.15, 2), (0.85, 2)];
    let once = full.reduce(&points, TOL, 1).unwrap();
    let twice = full.reduce(&[points, points].concat(), TOL, 2).unwrap();
    assert_eq!(once.reduced().states(), twice.reduced().states());
    for (s, k) in points {
        let r = full.moments(s, 2 * k).unwrap();
        let m = twice.reduced().moments(s, 2 * k).unwrap();
        for (x, y) in m.iter().zip(r) {
            assert!(relative(x, &y) < 1e-10);
        }
    }
}

#[test]
fn dc_moments_and_nodal_solve_agree_with_the_coupled_equations() {
    let full = ladder();
    let rom = full.reduce(&[(0., 2), (0.65, 2)], TOL, 2).unwrap();
    let exact = full.moments(0., 4).unwrap();
    let reduced = rom.reduced().moments(0., 4).unwrap();
    for (x, y) in reduced.iter().zip(exact) {
        assert!(relative(x, &y) < 1e-10);
    }
    let omega = [0., 1e-14, -1e-9, 0.01, 0.1, 0.8, 2., -2.];
    let expected = rom.reduced().sweep(&omega).unwrap();
    let actual = rom.sweep(&omega).unwrap();
    for (x, y) in actual.iter().flatten().zip(expected.iter().flatten()) {
        assert!((*x - *y).abs() < 1e-11 * (1. + y.abs()));
    }
}

#[test]
fn negative_mutual_matches_common_and_differential_modes() {
    let (mut g, mut c, mut l, mut e) = (
        Matrix::new(2),
        Matrix::new(2),
        Matrix::new(2),
        Matrix::new(2),
    );
    for i in 0..2 {
        g.add(i, i, 1.5);
        c.add(i, i, 0.25);
        e.add(i, i, 1.);
        l.add(i, i, 2.);
        l.add(i, 1 - i, -0.5);
    }
    let full = Rlc::new(g, c, l, e, vec![vec![1., 0.], vec![0., 1.]]).unwrap();
    let rom = full.reduce(&[(0., 1)], TOL, 2).unwrap();
    let grid = [0., 1e-8, -0.4, 1., 3.5];
    for sweep in [full.sweep(&grid).unwrap(), rom.sweep(&grid).unwrap()] {
        for (&w, y) in grid.iter().zip(sweep) {
            let mode = |inductance| {
                if w == 0. {
                    Z::default()
                } else {
                    Z::new(1., 0.) / Z::new(1.5, 0.25 * w - 1. / (w * inductance))
                }
            };
            let diagonal = (mode(1.5) + mode(2.5)) * 0.5;
            let cross = (mode(1.5) - mode(2.5)) * 0.5;
            for (value, exact) in y.into_iter().zip([diagonal, cross, cross, diagonal]) {
                assert!((value - exact).abs() < 1e-14);
            }
        }
    }
}

#[test]
fn worker_counts_preserve_every_projected_bit() {
    let full = package(8, 48, 1.8);
    let bits = |workers| {
        let rom = full
            .reduce(&[(0., 2), (BAND * 0.6, 3)], TOL, workers)
            .unwrap();
        let (g, c, l, e, b) = rom.reduced().blocks();
        let mut bits = vec![];
        for a in [g, c, l, e] {
            bits.push(a.dim() as u64);
            for i in 0..a.dim() {
                bits.push(a.row(i).len() as u64);
                for &(j, x) in a.row(i) {
                    bits.extend([j as u64, x.to_bits()]);
                }
            }
        }
        bits.extend(b.iter().flatten().map(|x| x.to_bits()));
        for z in rom
            .sweep(&[0., BAND * 0.1, BAND * 0.7, BAND])
            .unwrap()
            .into_iter()
            .flatten()
        {
            bits.extend([z.re.to_bits(), z.im.to_bits()]);
        }
        bits
    };
    let one = bits(1);
    assert_eq!(one, bits(4));
    assert_eq!(one, bits(8));
}

#[test]
fn rejects_bad_stamps_ports_and_singular_expansions() {
    use SprimError::*;
    let diagonal = |n, d| {
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, d);
        }
        a
    };
    let pair = |x, y| {
        let mut a = diagonal(2, 1.);
        a.add(0, 1, x);
        a.add(1, 0, y);
        a
    };
    let build = |g, c, l, b| Rlc::new(g, c, l, diagonal(2, 1.), b);
    let eye = || diagonal(2, 1.);
    let port = || vec![vec![1., 0.]];
    for k in [1., -1., 1.001, -1.2] {
        assert_eq!(
            build(eye(), eye(), pair(k, k), port()).unwrap_err(),
            NotPassive("L")
        );
    }
    // Every two-branch principal minor is positive, yet the uniform
    // three-branch current has negative magnetic energy.
    let mut l = diagonal(3, 1.);
    for i in 0..3 {
        for j in 0..i {
            l.add(i, j, -0.75);
            l.add(j, i, -0.75);
        }
    }
    assert_eq!(
        Rlc::new(eye(), eye(), l, Matrix::new(3), port()).unwrap_err(),
        NotPassive("L")
    );
    assert_eq!(
        build(eye(), eye(), pair(0.5, 0.2), port()).unwrap_err(),
        Asymmetric("L")
    );
    assert_eq!(
        build(pair(2., 2.), eye(), eye(), port()).unwrap_err(),
        NotPassive("G")
    );
    assert_eq!(
        build(eye(), pair(-2., -2.), eye(), port()).unwrap_err(),
        NotPassive("C")
    );
    assert_eq!(
        build(diagonal(2, f64::NAN), eye(), eye(), port()).unwrap_err(),
        NonFinite
    );
    assert_eq!(
        build(eye(), eye(), diagonal(2, f64::NAN), port()).unwrap_err(),
        NonFinite
    );
    let mut e = eye();
    e.add(0, 2, -1.);
    assert_eq!(
        Rlc::new(eye(), eye(), eye(), e, port()).unwrap_err(),
        Dimensions
    );
    assert_eq!(
        build(eye(), eye(), eye(), vec![vec![1., f64::INFINITY]]).unwrap_err(),
        NonFinite
    );
    for p in [0, 513] {
        assert_eq!(
            build(eye(), eye(), eye(), vec![vec![1., 0.]; p]).unwrap_err(),
            PortCount(p)
        );
    }
    let many = build(eye(), eye(), eye(), vec![vec![1., 0.]; 512]).unwrap();
    assert_eq!(
        many.reduce(&[(1., 2)], TOL, 4).unwrap().reduced().states(),
        2
    );
    let mut e = Matrix::new(1);
    e.add(0, 0, 1.);
    e.add(0, 1, -1.);
    let floating = Rlc::new(Matrix::new(2), eye(), diagonal(1, 1.), e, port()).unwrap();
    assert_eq!(
        floating.reduce(&[(1., 2), (0., 1)], TOL, 2).unwrap_err(),
        SingularShift(0.)
    );
    for s in [-1., f64::NAN, f64::INFINITY] {
        assert_eq!(
            floating.reduce(&[(s, 1)], TOL, 1).unwrap_err(),
            InvalidOptions
        );
    }
    for (steps, tol, workers) in [(0, TOL, 1), (1, f64::NAN, 1), (1, TOL, 0)] {
        assert_eq!(
            floating.reduce(&[(1., steps)], tol, workers).unwrap_err(),
            InvalidOptions
        );
    }
    assert_eq!(floating.sweep(&[f64::NAN]).unwrap_err(), NonFinite);
}
