//! Synthetic two-ended package. Analytic modal gains supply an independent
//! reference for the complete complex projected matrices as well as their norms.
use std::{f64::consts::PI, fmt::Write, time::Instant};
use zams_solve::{
    wide_touchstone::{Parameter::*, *},
    Complex64 as C, Result,
};

fn reference(port: usize) -> f64 {
    [45., 50., 52.5, 55.][port % 4]
}

// Nearest-neighbor coupled lanes have sine eigenvectors. Split each lane
// mode into even/odd end excitations with slightly different loss and delay.
// D H diag(g) H^T D is reciprocal and has singular values |g| because H is
// real orthogonal and D models the unitary phase shifts of the launches.
fn package(n: usize, ghz: f64, injected: &[f64]) -> Vec<C> {
    let lanes = n / 2;
    let angle = PI / (lanes + 1) as f64;
    let mut basis = vec![vec![0.; n]; n];
    let mut launch = Vec::new();
    let mut gains = Vec::new();
    for (i, row) in basis.iter_mut().enumerate() {
        for (k, h) in row.iter_mut().enumerate() {
            let sign = if i >= lanes && k >= lanes { -1. } else { 1. };
            let index = (i % lanes + 1) * (k % lanes + 1);
            *h = sign * (index as f64 * angle).sin() / ((lanes + 1) as f64).sqrt();
        }
        let delay_ps = 1. + 0.3 * (i % 7) as f64;
        launch.push(C::unit_degrees(-0.36 * ghz * delay_ps));
        let coupling = ((i % lanes + 1) as f64 * angle).cos();
        let odd = i >= lanes;
        let loss = if odd { 0.86 } else { 0.92 } + 0.025 * coupling - 0.008 * ghz;
        let gain = injected.get(i).copied().unwrap_or(loss);
        let phase = -0.36 * ghz * (67. + 2. * coupling + f64::from(odd));
        gains.push(C::unit_degrees(phase) * if odd { -gain } else { gain });
    }
    let mut s = vec![C::default(); n * n];
    for i in 0..n {
        for j in 0..=i {
            let mut z = C::default();
            for (k, &g) in gains.iter().enumerate() {
                z += g * (basis[i][k] * basis[j][k]);
            }
            s[i * n + j] = launch[i] * z * launch[j];
            s[j * n + i] = s[i * n + j];
        }
    }
    s
}

fn file(n: usize, format: &str, points: &[(f64, Vec<C>)]) -> String {
    let mut text = format!(
        "! Package launches, near end then far end\n[Version] 2.0\n# GHz S RI R 50\n\
         [Number of Ports] {n}\n[Number of Frequencies] {}\n[Reference]",
        points.len()
    );
    for i in 0..n {
        if i % 16 == 0 {
            text.push('\n');
        }
        write!(text, " {}", reference(i)).unwrap();
    }
    writeln!(text, "\n[Matrix Format] {format}\n[Network Data]").unwrap();
    for (ghz, s) in points {
        write!(text, "{ghz}").unwrap();
        for i in 0..n {
            let entries = match format {
                "Lower" => 0..i + 1,
                "Upper" => i..n,
                _ => 0..n,
            };
            for (offset, j) in entries.enumerate() {
                if offset > 0 && offset % 4 == 0 {
                    text.push('\n');
                }
                let z = s[i * n + j];
                write!(text, " {:e} {:e}", z.re, z.im).unwrap();
            }
            text.push('\n');
        }
    }
    text.push_str("[End]\n");
    text
}

fn distance(a: &[C], b: &[C]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(&x, &y)| (x - y).abs().powi(2))
        .sum::<f64>()
        .sqrt()
}

#[test]
fn coupled_128_port_sweep_roundtrip_and_interpolation() -> Result<()> {
    let n = 128;
    let points: Vec<_> = (0..=10)
        .map(|k| (k as f64, package(n, k as f64, &[])))
        .collect();
    let full = file(n, "Full", &points);
    let lower = file(n, "Lower", &points);
    let start = Instant::now();
    let data = parse_touchstone(&full, Some(n))?;
    assert_eq!(data, parse_touchstone(&lower, None)?);
    assert_eq!(data.ports(), n);
    assert_eq!(data.references(), (0..n).map(reference).collect::<Vec<_>>());
    assert_eq!(data.samples().len(), points.len());
    let mut worst = 0_f64;
    for (sample, (f, s)) in data.samples().iter().zip(&points) {
        assert_eq!(sample.freq_hz, f * 1e9);
        assert_eq!(sample.s, *s);
        let y = convert(&sample.s, S, Y, data.references())?;
        let back = convert(&y, Y, S, data.references())?;
        worst = worst.max(distance(&back, s));
    }
    assert!(worst < 1e-12, "S-Y-S Frobenius error {worst:e}");
    let report = audit_passivity(&data, 8)?;
    eprintln!("128 ports x 11, Full + Lower parse, S-Y-S and audit: {:?}, worst Frobenius error {worst:e}", start.elapsed());
    assert_eq!(report.violation_count, 0);
    assert_eq!(report.worst_freq_hz, 0.);
    assert_eq!(report.max_reciprocity_defect, 0.);
    for point in &report.samples {
        let expected = 0.92 + 0.025 * (PI / 65.).cos() - 0.008 * point.freq_hz * 1e-9;
        assert!((point.max_sigma - expected).abs() < 1e-12);
    }

    let grid: Vec<_> = (0..=40).map(|k| k as f64 * 250e6).collect();
    let resampled = data.interpolate(&grid)?;
    let audit = audit_passivity(&resampled, 8)?;
    assert_eq!(audit.violation_count, 0);
    for (i, point) in resampled.samples().iter().enumerate() {
        let (k, t) = (i / 4, (i % 4) as f64 / 4.);
        let hi = (k + 1).min(10);
        let bound = report.samples[k].max_sigma * (1. - t) + report.samples[hi].max_sigma * t;
        assert!(audit.samples[i].max_sigma <= 1.);
        assert!(audit.samples[i].max_sigma <= bound + 1e-13);
        assert_eq!(point.freq_hz, grid[i]);
        for (j, &z) in point.s.iter().enumerate() {
            assert_eq!(z, points[k].1[j] * (1. - t) + points[hi].1[j] * t);
        }
    }
    Ok(())
}

#[test]
fn upper_triangle_at_256_port_limit() -> Result<()> {
    assert_eq!(MAX_WIDE_PORTS, 256);
    let n = MAX_WIDE_PORTS;
    let s = package(n, 5., &[]);
    let data = parse_touchstone(&file(n, "Upper", &[(5., s.clone())]), Some(n))?;
    assert_eq!(data.samples()[0].s, s);
    let z = convert(&s, S, Z, data.references())?;
    assert!(distance(&convert(&z, Z, S, data.references())?, &s) < 1e-12);
    let report = audit_passivity(&data, 1)?;
    let peak = 0.92 + 0.025 * (PI / 129.).cos() - 0.04;
    assert!((report.max_sigma - peak).abs() < 1e-12);
    assert_eq!(report.max_reciprocity_defect, 0.);
    Ok(())
}

#[test]
fn clipped_vna_modes_minimize_the_frobenius_distance() -> Result<()> {
    let epsilon = 1e-4;
    let cap = 1. - epsilon;
    // The third mode is passive but lies above the requested margin.
    let gains: [f64; 4] = [1.03, 1.0125, 0.99995, 0.974];
    let clipped = [cap, cap, cap, gains[3]];
    let expected = gains
        .iter()
        .zip(clipped)
        .map(|(&x, y)| (x - y).powi(2))
        .sum::<f64>()
        .sqrt();
    for n in [64, 128] {
        let points = [(2., package(n, 2., &[])), (5., package(n, 5., &gains))];
        let input = parse_touchstone(&file(n, "Lower", &points), Some(n))?;
        let before = audit_passivity(&input, 1)?;
        assert_eq!(before.violation_count, 1);
        assert_eq!(before.worst_freq_hz, 5e9);
        assert!((before.max_sigma - 1.03).abs() < 1e-13);
        assert!(enforce_passivity(&input, epsilon, expected - 1e-8, 2).is_err());
        let projection = enforce_passivity(&input, epsilon, expected + 1e-8, 2)?;
        let corrected = &projection.network;
        assert_eq!(input.samples()[1].s, points[1].1);
        assert_eq!(corrected.samples()[0], input.samples()[0]);
        assert_eq!(corrected.references(), input.references());
        let actual = &corrected.samples()[1].s;
        assert!(distance(actual, &package(n, 5., &clipped)) < 1e-12);
        assert!((distance(actual, &points[1].1) - expected).abs() < 1e-13);
        assert!((projection.frobenius_delta - expected).abs() < 1e-13);
        let after = audit_passivity(corrected, 2)?;
        assert!(after.max_sigma <= 1. && (after.max_sigma - cap).abs() < 1e-13);
        assert_eq!(after.violation_count, 0);
        assert_eq!(after.max_reciprocity_defect, 0.);
    }
    Ok(())
}

#[test]
fn rank_one_at_256_ports_converges_after_projection() -> Result<()> {
    // Three quarters of the common-mode couplings have a nonzero phase.
    // The other 255 singular values vanish, even after clipping.
    let n = 256;
    let s: Vec<_> = (0..n * n)
        .map(|k| {
            let phase = ((k / n + k % n) * 90) as f64;
            C::unit_degrees(phase) * (1.03 / n as f64)
        })
        .collect();
    let data = parse_touchstone(&file(n, "Lower", &[(1., s)]), None)?;
    let projected = enforce_passivity(&data, 0., 0.031, 1)?;
    assert!((projected.frobenius_delta - 0.03).abs() < 1e-13);
    let report = audit_passivity(&projected.network, 1)?;
    assert!(report.max_sigma <= 1. && report.max_sigma > 1. - 1e-13);
    assert_eq!(report.max_reciprocity_defect, 0.);
    Ok(())
}

#[test]
fn coherent_coupling_just_above_unity_is_active() -> Result<()> {
    // The common mode of (1 - g) I + g 11^T has gain 1 + (n - 1) g,
    // even when an individual dot product looks like roundoff.
    let n = 128;
    let g = 2e-16;
    let mut s = vec![C::new(g, 0.); n * n];
    for i in 0..n {
        s[i * n + i].re = 1.;
    }
    let data = parse_touchstone(&file(n, "Lower", &[(1., s)]), None)?;
    let report = audit_passivity(&data, 1)?;
    assert_eq!(report.violation_count, 1);
    assert!((report.max_sigma - (1. + 127. * g)).abs() < 1e-15);
    Ok(())
}

#[test]
fn many_clipped_modes_share_the_unit_boundary() -> Result<()> {
    let n = 64;
    let gains: Vec<_> = (0..48).map(|k| 1.005 + 0.025 * k as f64 / 47.).collect();
    let measured = package(n, 6., &gains);
    let data = parse_touchstone(&file(n, "Full", &[(6., measured)]), None)?;
    let projection = enforce_passivity(&data, 0., 0.2, 1)?;
    let expected = package(n, 6., &[1.; 48]);
    assert!(distance(&projection.network.samples()[0].s, &expected) < 1e-12);
    let report = audit_passivity(&projection.network, 1)?;
    assert!(report.max_sigma <= 1. && report.max_sigma > 1. - 1e-13);
    assert_eq!(report.max_reciprocity_defect, 0.);
    Ok(())
}

#[test]
fn one_four_and_eight_workers_match_every_bit() -> Result<()> {
    // At least one real frequency job per worker, with dissimilar costs.
    let points: Vec<_> = (1..=8)
        .map(|k| {
            let f = k as f64;
            let peak = if k % 2 == 0 { 1. + 0.003 * f } else { 0.83 };
            (f, package(128, f, &[peak]))
        })
        .collect();
    let data = parse_touchstone(&file(128, "Full", &points), None)?;
    let measure = |workers| -> Result<Vec<u64>> {
        let report = audit_passivity(&data, workers)?;
        assert_eq!(report.violation_count, 4);
        assert_eq!(report.worst_freq_hz, 8e9);
        let projection = enforce_passivity(&data, 1e-5, 0.05, workers)?;
        let mut bits = vec![
            report.max_sigma.to_bits(),
            report.worst_freq_hz.to_bits(),
            report.max_reciprocity_defect.to_bits(),
            projection.frobenius_delta.to_bits(),
        ];
        for point in report.samples {
            bits.extend(
                [point.freq_hz, point.max_sigma, point.reciprocity_defect].map(f64::to_bits),
            );
        }
        for sample in projection.network.samples() {
            bits.push(sample.freq_hz.to_bits());
            for z in &sample.s {
                bits.extend([z.re.to_bits(), z.im.to_bits()]);
            }
        }
        Ok(bits)
    };
    let expected = measure(1)?;
    for workers in [4, 8] {
        assert!(
            measure(workers)? == expected,
            "diverged with {workers} workers"
        );
    }
    Ok(())
}

fn v2(options: &str, n: usize, count: usize, headers: &str, data: &str) -> String {
    format!("[Version] 2.0\n# {options}\n[Number of Ports] {n}\n[Number of Frequencies] {count}\n{headers}\n[Network Data]\n{data}\n[End]")
}

#[test]
fn reject_missing_two_port_data_order() {
    let text = v2("Hz S RI R 50", 2, 1, "", "1 0 0 3 4 0.1 -0.2 0 0");
    assert!(parse_touchstone(&text, None).is_err());
}

#[test]
fn both_two_port_orders_preserve_nonreciprocal_transmission() -> Result<()> {
    for (order, terms) in [("12_21", "0.1 -0.2 3 4"), ("21_12", "3 4 0.1 -0.2")] {
        let header = format!("[Two-Port Data Order] {order}");
        let row = format!("1 0 0 {terms} 0 0");
        let data = parse_touchstone(&v2("Hz S RI R 50", 2, 1, &header, &row), None)?;
        let s = &data.samples()[0].s;
        assert_eq!(s[1], C::new(0.1, -0.2)); // S12
        assert_eq!(s[2], C::new(3., 4.)); // S21
    }
    Ok(())
}

#[test]
fn physical_y_z_and_polar_formats() -> Result<()> {
    for (options, order, row) in [
        ("kHz S mA R 50", "12_21", "1000 0 0 0.5 90 0 0 0 0"),
        (
            "mHz s DB r 50",
            "12_21",
            "1 -8000 0 -6.020599913279624 90 -8000 0 -8000 0",
        ),
        ("Hz Y RI R 25", "12_21", "1e6 0.04 0 0 -0.02\n0 0 0.01 0"),
        ("GHz Z RI R 100", "21_12", "0.001 25 0 0 0 0 50 100 0"),
    ] {
        let header = format!("[Two-Port Data Order] {order}\n[Reference] 25 ! near\n100 ! far");
        let data = parse_touchstone(&v2(options, 2, 1, &header, row), Some(2))?;
        let point = &data.samples()[0];
        assert_eq!(point.freq_hz, 1e6);
        let zero = C::default();
        assert!(distance(&point.s, &[zero, C::new(0., 0.5), zero, zero]) < 1e-14);
        let report = audit_passivity(&data, 1)?;
        assert!((report.max_reciprocity_defect - 2_f64.sqrt()).abs() < 1e-14);
    }
    Ok(())
}

#[test]
fn strict_boundary_and_budget_across_the_grid() -> Result<()> {
    let source = v2(
        "Hz S RI R 75",
        1,
        4,
        "",
        "0 0 0\n1 1 0\n2 1.0000000000000002 0\n3 0 -1.03",
    );
    let data = parse_touchstone(&source, None)?;
    assert_eq!(data.references(), [75.]);
    let report = audit_passivity(&data, 1)?;
    assert_eq!(report.violation_count, 2);
    assert_eq!(report.max_sigma, 1.03);
    assert_eq!(report.worst_freq_hz, 3.);
    let clipped = enforce_passivity(&data, 0., 0.031, 1)?;
    let result = audit_passivity(&clipped.network, 1)?;
    assert_eq!(result.violation_count, 0);
    assert_eq!(result.max_sigma, 1.);
    assert_eq!(result.worst_freq_hz, 1.);
    assert_eq!(clipped.network.samples()[3].s, [C::new(0., -1.)]);
    assert_eq!(
        enforce_passivity(&clipped.network, 0., 0., 1)?.frobenius_delta,
        0.
    );

    let pair = parse_touchstone(&v2("Hz S RI R 50", 1, 2, "", "0 1.03 0\n1 1.03 0"), None)?;
    assert!(enforce_passivity(&pair, 0., 0.04, 2).is_err());
    let delta = enforce_passivity(&pair, 0., 0.043, 2)?.frobenius_delta;
    assert!((delta - 0.03 * 2_f64.sqrt()).abs() < 1e-15);
    for invalid in [f64::NAN, f64::INFINITY, -1.] {
        assert!(enforce_passivity(&data, invalid, 1., 1).is_err());
        assert!(enforce_passivity(&data, 0., invalid, 1).is_err());
    }
    assert!(enforce_passivity(&data, 1., 1., 1).is_err());
    assert!(enforce_passivity(&data, 0., 1., 0).is_err());
    assert!(audit_passivity(&data, 0).is_err());
    for grid in [
        &[][..],
        &[-1.],
        &[-0.0],
        &[4.],
        &[2., 2.],
        &[2., 1.],
        &[f64::NAN],
        &[f64::INFINITY],
    ] {
        assert!(data.interpolate(grid).is_err());
    }
    Ok(())
}

#[test]
fn nonreciprocal_rank_one_projection_preserves_phase_and_direction() -> Result<()> {
    // Only the first row is driven. Its norm is 5, so the exact projection
    // divides that row by 5 with no transmission in the opposite direction.
    let text = v2(
        "Hz S RI R 50",
        2,
        1,
        "[Two-Port Data Order] 12_21",
        "1 0 3 4 0 0 0 0 0",
    );
    let data = parse_touchstone(&text, None)?;
    assert!((audit_passivity(&data, 1)?.max_sigma - 5.).abs() < 1e-14);
    let projected = enforce_passivity(&data, 0., 4.1, 1)?;
    let zero = C::default();
    let expected = [C::new(0., 0.6), C::new(0.8, 0.), zero, zero];
    assert!(distance(&projected.network.samples()[0].s, &expected) < 1e-14);
    assert!((projected.frobenius_delta - 4.).abs() < 1e-14);
    Ok(())
}

#[test]
fn reject_malformed_headers_counts_matrices_and_frequencies() {
    let valid = v2(
        "GHz S RI R 50",
        2,
        2,
        "[Two-Port Data Order] 12_21\n[Reference] 25 75\n[Matrix Format] Lower",
        "0 0 0 0.2 0 0 0\n1 0 0 0.3 0 0 0",
    );
    assert!(parse_touchstone(&valid, Some(2)).is_ok());
    assert!(parse_touchstone(&valid, Some(3)).is_err());
    let bad = |text: &str| assert!(parse_touchstone(text, None).is_err(), "accepted {text}");
    bad(&v2(
        "Hz S RI R 50",
        1,
        1,
        "[Two-Port Data Order] 12_21",
        "0 0 0",
    ));
    for (old, new) in [
        ("[Version] 2.0", ""),
        ("2.0", "1.1"),
        ("[Version]", "[Version"),
        ("# GHz S RI R 50", ""),
        ("# GHz", "# THz"),
        ("S RI", "H RI"),
        ("S RI", "S XY"),
        ("R 50", ""),
        ("R 50", "R 0"),
        ("R 50", "R -1"),
        ("R 50", "R inf"),
        ("R 50", "R 50 50"),
        ("R 50", "R 50\n# Hz S RI R 50"),
        ("[Number of Ports] 2", ""),
        ("Ports] 2", "Ports] 0"),
        ("Ports] 2", "Ports] 257"),
        ("Ports] 2", "Ports] 1.5"),
        ("[Two-Port Data Order] 12_21", ""),
        ("12_21", "11_22"),
        ("12_21", "12_21\n[Two-Port Data Order] 21_12"),
        ("[Number of Frequencies] 2", ""),
        ("Frequencies] 2", "Frequencies] 0"),
        ("Frequencies] 2", "Frequencies] 1"),
        ("Frequencies] 2", "Frequencies] 3"),
        ("Frequencies] 2", "Frequencies] 18446744073709551615"),
        ("[Reference]", "[Number of Ports] 2\n[Reference]"),
        ("25 75", "75"),
        ("25 75", "25 75 50"),
        ("25 75", "25 0"),
        ("25 75", "-50 25"),
        ("25 75", "25 NaN"),
        ("Lower", "Diagonal"),
        ("Lower", "Lower\n[Matrix Format] Upper"),
        ("[Network Data]", ""),
        ("[Network Data]", "[Noise Data]"),
        ("[Network Data]", "[Network Data] 2"),
        ("[End]", ""),
        ("[End]", "[End]\n1"),
        ("0.3 0 0 0", "0.3 0"),
        ("0.3 0 0 0", "0.3 0 0"),
        ("0.3 0 0 0", "0.3 0 0 0 1 0"),
        ("0.2", "NaN"),
        ("0.2", "inf"),
        ("0.2", "-1e400"),
        ("0.3", "x"),
        ("\n1 0 0", "\n0 0 0"),
        ("\n1 0 0", "\n-1 0 0"),
        ("\n1 0 0", "\n1e308 0 0"),
        ("\n1 0 0", "\nNaN 0 0"),
        ("\n0 0 0", "\n-0.0 0 0"),
        ("\n0 0 0", "\n2 0 0"),
    ] {
        assert!(valid.contains(old));
        bad(&valid.replace(old, new));
    }
    for (options, value) in [
        ("S MA", "-1"),
        ("S DB", "99999"),
        ("Y RI", "-0.02"),
        ("Z RI", "-50"),
    ] {
        bad(&v2(
            &format!("Hz {options} R 50"),
            1,
            1,
            "",
            &format!("0 {value} 0"),
        ));
    }
}
