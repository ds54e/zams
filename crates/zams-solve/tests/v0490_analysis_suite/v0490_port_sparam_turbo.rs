//! Build this target in release mode against 405dff43 and the candidate.
//! Save the two executables as base and new. Run in both orders, for example
//! ```sh
//! flock -x /tmp/zams-gate.lock flock -x /tmp/zams-host.lock taskset -c 0-3 sh -c '
//!   for exe in base new new base; do ./"$exe" paired_port_sweep --ignored --nocapture; done'
//! ```
//! Compare like worker counts. Set SPARAM_DUMP_BITS=1 and compare the "bits "
//! lines on the same host for a full cross-revision check, including signed zeros.

use std::{f64::consts::TAU, fmt::Write, time::Instant};
use zams_solve::{
    linear::Backend,
    passive::touchstone64::{check_passivity, check_reciprocity, parse_touchstone},
    Circuit, CircuitBuilder, Complex64 as Z, PortPoint, Result, GROUND,
};

const ONE: Z = Z::new(1., 0.);
const KT: f64 = 1.380649e-23 * 300.15;
const CASES: [(usize, usize); 3] = [(8, 1), (16, 1), (16, 8)];

fn grid() -> Vec<f64> {
    (0..=200)
        .map(|i| 1e5 * 10_f64.powf(i as f64 / 40.))
        .collect()
}

fn reference(i: usize) -> f64 {
    37. + 3. * i as f64
}

fn arm(i: usize) -> (f64, f64) {
    (17. + i as f64, (2. + (i % 5) as f64) * 1e-12)
}

// Each arm is a series chain of parallel RC sections. Changing the number
// of sections changes the LU and source counts while keeping the same DUT.
fn star(n: usize, sections: usize) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let hub = b.node("hub");
    b.resistor(hub, GROUND, 63.);
    b.capacitor(hub, GROUND, 8e-12);
    for i in 0..n {
        let (r, c) = arm(i);
        let mut node = hub;
        for _ in 0..sections {
            let next = b.private_node();
            b.resistor(node, next, r / sections as f64);
            b.capacitor(node, next, c * sections as f64);
            node = next;
        }
        assert_eq!(b.rf_port(node, GROUND, reference(i), 0.)?, i);
    }
    b.build()
}

fn bits(points: &[PortPoint], hz: &[f64], n: usize) -> Vec<u64> {
    assert_eq!(points.len(), hz.len());
    let mut words = Vec::with_capacity(hz.len() * (1 + 10 * n * n));
    for (p, f) in points.iter().zip(hz) {
        assert_eq!(p.frequency_hz.to_bits(), f.to_bits());
        words.push(f.to_bits());
        for matrix in [
            Some(&p.s),
            p.y.as_ref(),
            p.z.as_ref(),
            Some(&p.c_b),
            p.c_y.as_ref(),
        ] {
            let matrix = matrix.expect("nonsingular star");
            assert_eq!(matrix.len(), n);
            for row in matrix {
                assert_eq!(row.len(), n);
                for v in row {
                    assert!(v.is_finite());
                    words.extend([v.re.to_bits(), v.im.to_bits()]);
                }
            }
        }
    }
    words
}

fn identical(expected: &[u64], actual: &[u64], workers: usize) {
    assert_eq!(expected.len(), actual.len());
    for (k, (a, b)) in expected.iter().zip(actual).enumerate() {
        assert_eq!(a, b, "{workers}T at word {k}");
    }
}

fn physical(points: &[PortPoint], n: usize) {
    let mut data = format!("[Version] 2.0\n# Hz S RI R 50\n[Number of Ports] {n}\n[Reference]");
    for i in 0..n {
        write!(data, " {}", reference(i)).unwrap();
    }
    data.push_str("\n[Network Data]\n");
    for p in points {
        let w = TAU * p.frequency_hz;
        let hub = Z::new(1. / 63., w * 8e-12);
        let admittance = |i| {
            let (r, c) = arm(i);
            Z::new(r.recip(), w * c)
        };
        // Z = diag(arm impedances) + a common hub impedance. Eliminate
        // the hub once for Y and once with the series reference loads.
        let loaded = |i| ONE / (ONE / admittance(i) + ONE * reference(i));
        let open_sum = (0..n).fold(hub, |a, i| a + admittance(i));
        let load_sum = (0..n).fold(hub, |a, i| a + loaded(i));
        write!(data, "{}", p.frequency_hz).unwrap();
        for (i, row) in p.s.iter().enumerate() {
            for (j, &s) in row.iter().enumerate() {
                let delta = ONE * f64::from(i == j);
                let inv = delta * loaded(i) - loaded(i) * loaded(j) / load_sum;
                let expected = delta - inv * (2. * (reference(i) * reference(j)).sqrt());
                assert!(
                    (s - expected).abs() < 1e-10,
                    "{} Hz S[{i},{j}]",
                    p.frequency_hz
                );
                let y = delta * admittance(i) - admittance(i) * admittance(j) / open_sum;
                let z = delta / admittance(i) + ONE / hub;
                assert!((p.y.as_ref().unwrap()[i][j] - y).abs() < 1e-10);
                assert!((p.z.as_ref().unwrap()[i][j] - z).abs() < 1e-10);
                let power = row
                    .iter()
                    .zip(&p.s[j])
                    .fold(Z::default(), |a, (&x, &y)| a + x * y.conj());
                assert!((p.c_b[i][j] * KT.recip() - (delta - power)).abs() < 1e-10);
                let cy = p.c_y.as_ref().unwrap()[i][j] * (4. * KT).recip();
                assert!((cy - ONE * y.re).abs() < 1e-10);
                write!(data, " {} {}", s.re, s.im).unwrap();
            }
        }
        data.push('\n');
    }
    data.push_str("[End]\n");
    let parsed = parse_touchstone(&data, Some(n)).unwrap();
    assert_eq!(parsed.samples().len(), points.len());
    assert!(check_reciprocity(&parsed, 1e-10).reciprocal);
    assert!(check_passivity(&parsed, 1e-10).passive);
}

#[test]
fn multiport_star_accuracy_touchstone_and_zero_ulp() -> Result<()> {
    for (n, sections) in CASES {
        let c = star(n, sections)?;
        let mut hz = grid();
        let mut serial = c.port_sweep_with_workers(&hz, 1, &Backend::Auto)?;
        let expected = bits(&serial, &hz, n);
        physical(&serial, n);
        for workers in [4, 8] {
            let actual = c.port_sweep_with_workers(&hz, workers, &Backend::Auto)?;
            identical(&expected, &bits(&actual, &hz, n), workers);
        }
        hz.swap(3, 150);
        hz[95] = hz[3];
        serial.swap(3, 150);
        serial[95] = serial[3].clone();
        let expected = bits(&serial, &hz, n);
        for workers in [1, 4, 8] {
            let actual = c.port_sweep_with_workers(&hz, workers, &Backend::Auto)?;
            identical(&expected, &bits(&actual, &hz, n), workers);
        }
    }
    Ok(())
}

#[test]
#[ignore = "paired release .sp benchmark including bias, factorization, conversions and noise"]
fn paired_port_sweep() -> Result<()> {
    let hz = grid();
    for (n, sections) in CASES {
        let c = star(n, sections)?;
        let mut expected = Vec::new();
        for workers in [1, 4, 8] {
            let begin = Instant::now();
            let points = c.port_sweep_with_workers(&hz, workers, &Backend::Auto)?;
            let elapsed = begin.elapsed();
            eprintln!(
                ".sp {n} ports {sections} sections {} frequencies {workers}T {:.6} ms",
                hz.len(),
                elapsed.as_secs_f64() * 1e3
            );
            let words = bits(&points, &hz, n);
            if workers == 1 {
                expected = words;
            } else {
                identical(&expected, &words, workers);
            }
        }
        if std::env::var_os("SPARAM_DUMP_BITS").is_some() {
            for row in expected.chunks(1 + 10 * n * n) {
                println!("bits {row:016x?}");
            }
        }
    }
    Ok(())
}

#[test]
fn differential_active_ports_match_fresh_pivoted_solves() -> Result<()> {
    // Two full panels and a scalar tail. Reverse some selectors and drive
    // the last arm from the first to make a transpose error observable.
    let mut b = CircuitBuilder::new();
    let ret = b.node("return");
    let hub = b.node("hub");
    b.resistor(ret, GROUND, 10.);
    b.resistor(hub, ret, 73.);
    let mut tips = Vec::new();
    for i in 0..11 {
        let mut p = hub;
        for _ in 0..4 {
            let q = b.private_node();
            b.resistor(p, q, 12. + i as f64);
            b.capacitor(q, ret, 1e-12);
            p = q;
        }
        let (a, z) = if i % 3 == 0 { (ret, p) } else { (p, ret) };
        b.rf_port(a, z, reference(i), 0.)?;
        tips.push(p);
    }
    b.vccs(tips[10], ret, tips[0], ret, 0.003);
    let c = b.build()?;
    let hz = [1e6, 1e9, 1e4, 1e4, 2.5e7].repeat(5);
    let mut expected = Vec::new();
    for &f in &hz {
        let single = c.port_sweep_with_workers(&[f], 1, &Backend::Auto)?;
        assert!((single[0].s[0][10] - single[0].s[10][0]).abs() > 1e-5);
        expected.extend(bits(&single, &[f], 11));
    }
    for workers in [1, 4, 8] {
        let points = c.port_sweep_with_workers(&hz, workers, &Backend::Auto)?;
        identical(&expected, &bits(&points, &hz, 11), workers);
    }
    Ok(())
}

#[test]
fn rejected_impedances_distinct_indices_and_singular_bases() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    for r in [0., -0., -50., f64::NAN, f64::INFINITY, f64::from_bits(1)] {
        assert!(b.rf_port(p, GROUND, r, 0.).is_err());
    }
    // Builder indices are assigned, never supplied. Failed registrations
    // consume no indices. Sharing terminals still creates two distinct ports.
    assert_eq!(b.rf_port(p, GROUND, 64., 0.)?, 0);
    assert!(b.rf_port(p, p, 64., 0.).is_err());
    assert_eq!(b.rf_port(p, GROUND, 64., 0.)?, 1);
    b.resistor(p, GROUND, 32.);
    let c = b.build()?;
    for workers in [1, 4, 8] {
        for invalid in [0., -0., -1., f64::NAN, f64::INFINITY] {
            let grid = [1., invalid, 1e9];
            assert!(c
                .port_sweep_with_workers(&grid, workers, &Backend::Auto)
                .is_err());
        }
        assert!(c
            .port_sweep_with_workers(&[], workers, &Backend::Auto)
            .is_err());
        let points = c.port_sweep_with_workers(&[1e6; 23], workers, &Backend::Auto)?;
        for pt in points {
            assert!(pt.y.is_none() && pt.c_y.is_none());
            for z in pt.z.unwrap().iter().flatten() {
                assert!((*z - ONE * 32.).abs() < 1e-10);
            }
            assert_eq!(pt.s[0], [ONE * -0.5, ONE * 0.5]);
        }
        // S-only two-port mode permits DC, whereas noise requires f > 0.
        let dc = c.two_port_sweep(&[0.], workers, false, &Backend::Auto)?;
        assert_eq!(dc[0].0.s[1], [ONE * 0.5, ONE * -0.5]);
        assert!(c
            .two_port_sweep(&[0.], workers, true, &Backend::Auto)
            .is_err());
    }
    // An open DUT loses the current basis but still returns Y and noise.
    let mut b = CircuitBuilder::new();
    for _ in 0..8 {
        let node = b.private_node();
        b.rf_port(node, GROUND, 64., 0.)?;
    }
    let c = b.build()?;
    for workers in [1, 4, 8] {
        for p in c.port_sweep_with_workers(&[1e6; 23], workers, &Backend::Auto)? {
            assert!(p.z.is_none() && p.y.is_some() && p.c_y.is_some());
            assert!(p.s.iter().enumerate().all(|(i, row)| row[i] == ONE));
        }
    }
    Ok(())
}

#[test]
fn singular_terminated_circuit_returns_an_error() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.rf_port(p, GROUND, 64., 0.)?;
    // Exactly cancel the matched Norton conductance.
    b.vccs(p, GROUND, p, GROUND, -1. / 64.);
    let c = b.build()?;
    for workers in [1, 4, 8] {
        assert!(c
            .port_sweep_with_workers(&grid(), workers, &Backend::Auto)
            .is_err());
    }
    Ok(())
}
