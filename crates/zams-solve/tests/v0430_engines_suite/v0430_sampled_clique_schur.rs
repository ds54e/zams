use std::f64::consts::TAU;
use std::time::Instant;
use zams_solve::passive::sampled_clique_schur::{
    reduce, CliqueOptions, PencilCertStatus, PencilOptions, PencilPoint,
};
use zams_solve::ticer::{Branch, Edge};
use zams_solve::{passive::scattering_gain, Complex64 as C};

fn link(i: usize, j: usize, g: f64, c: f64) -> Edge {
    (i as u32, j as u32, Branch { g, c })
}

struct Mesh {
    nodes: usize,
    edges: Vec<Edge>,
    ports: Vec<u32>,
}

// Ground 0, distributed pad taps 1..=p and a row-major coupled metal grid.
// Nonuniform wire/via resistances, shunt C and both parallel and diagonal CC.
fn mesh(cols: usize, rows: usize, dx: usize, dy: usize) -> Mesh {
    let p = cols * rows;
    let width = cols * dx;
    let height = rows * dy;
    let nodes = 1 + p + width * height;
    let mut edges = Vec::new();
    for y in 0..height {
        for x in 0..width {
            let i = 1 + p + x + y * width;
            let f = 1. + ((i * 13) % 17) as f64 / 31.;
            edges.push(link(i, 0, 0., f * 2.7e-15));
            if x > 0 {
                edges.push(link(i - 1, i, 0.8 / f, 0.6e-15 * f));
            }
            if y > 0 {
                edges.push(link(i, i - width, 0.45 * f, 1.1e-15 / f));
                if x > 0 {
                    edges.push(link(i, i - width - 1, 0., 0.4e-15 * f));
                }
            }
            if x % dx == dx / 2 && y % dy == dy / 2 {
                let port = 1 + x / dx + (y / dy) * cols;
                edges.push(link(port, i, 1.5 / f, 0.2e-15));
                edges.push(link(0, port, 1e-3 * f, 6e-15));
            }
        }
    }
    Mesh {
        nodes,
        edges,
        ports: (1..=p as u32).collect(),
    }
}

fn band() -> PencilOptions {
    PencilOptions {
        omega_min: TAU * 1e3,
        omega_max: TAU * 1e9,
        points: 7,
        probes: 6,
        power_iters: 8,
        seed: 0x9fe5,
        rtol: 0.05,
        threads: 4,
    }
}

// An independent oracle. Inject unit port currents into a dense nodal
// matrix, extract the impedance block of its inverse, then invert that
// block for Y. No use of the reducer's Dirichlet solve or power iteration.
fn inverse(mut a: Vec<C>, n: usize) -> Vec<C> {
    let mut inv = vec![C::default(); n * n];
    for i in 0..n {
        inv[i * n + i] = C::new(1., 0.);
    }
    for k in 0..n {
        let d = a[k * n + k];
        assert!(d.abs() > 0.);
        for j in 0..n {
            a[k * n + j] = a[k * n + j] / d;
            inv[k * n + j] = inv[k * n + j] / d;
        }
        for i in 0..n {
            if i == k {
                continue;
            }
            let scale = a[i * n + k];
            if scale == C::default() {
                continue;
            }
            for j in 0..n {
                let v = scale * a[k * n + j];
                a[i * n + j] -= v;
                let v = scale * inv[k * n + j];
                inv[i * n + j] -= v;
            }
        }
    }
    inv
}

fn dense(edges: &[Edge], n: usize, p: usize, omega: f64) -> (Vec<C>, Vec<C>) {
    let mut nodal = vec![C::default(); n * n];
    for &(a, b, y) in edges {
        let val = C::new(y.g, omega * y.c);
        for (i, j) in [(a as usize, b as usize), (b as usize, a as usize)] {
            if i != 0 {
                nodal[(i - 1) * n + i - 1] += val;
                if j != 0 {
                    nodal[(i - 1) * n + j - 1] -= val;
                }
            }
        }
    }
    let full = inverse(nodal, n);
    let z: Vec<_> = full
        .chunks_exact(n)
        .take(p)
        .flat_map(|row| row[..p].iter().copied())
        .collect();
    (inverse(z.clone(), p), z)
}

fn relative(p: usize, original: &[C], reduced: &[C]) -> f64 {
    let delta: Vec<_> = original.iter().zip(reduced).map(|(&a, &b)| a - b).collect();
    // Public one-sided complex Jacobi SVD.
    scattering_gain(&delta, p).unwrap() / scattering_gain(original, p).unwrap()
}

fn close(a: f64, b: f64, relative: f64) {
    assert!(
        (a - b).abs() <= relative * a.abs().max(b.abs()),
        "{a:e} vs {b:e} (rtol {relative:e})"
    );
}

fn shunts(edges: &[Edge]) -> Branch {
    let mut sum = Branch::default();
    for &(a, b, y) in edges {
        if a == 0 || b == 0 {
            sum.g += y.g;
            sum.c += y.c;
        }
    }
    sum
}

fn assert_passive(m: &Mesh, edges: &[Edge]) {
    let p = m.ports.len();
    let mut g = vec![0.; p * p];
    let mut c = vec![0.; p * p];
    for &(a, b, y) in edges {
        assert!(a < b && b as usize <= p);
        assert!(y.g >= 0. && y.g.is_finite() && y.c >= 0. && y.c.is_finite());
        assert!(y.g > 0. || y.c > 0.);
        for (i, j) in [(a as usize, b as usize), (b as usize, a as usize)] {
            if i > 0 {
                for (matrix, value) in [(&mut g, y.g), (&mut c, y.c)] {
                    matrix[(i - 1) * p + i - 1] += value;
                    if j > 0 {
                        matrix[(i - 1) * p + j - 1] -= value;
                    }
                }
            }
        }
    }
    for matrix in [g, c] {
        for (i, row) in matrix.chunks_exact(p).enumerate() {
            assert!(row[i] >= 0.);
            let mut radius = 0.;
            for (j, &entry) in row.iter().enumerate() {
                if i != j {
                    assert!(entry <= 0.);
                    assert_eq!(entry, matrix[j * p + i]);
                    radius -= entry;
                }
            }
            assert!(radius <= row[i] * (1. + 2e-13));
        }
        for t in 0..5 {
            let v: Vec<_> = (0..p)
                .map(|i| ((i * 137 + t * 31) as f64 * t as f64).cos())
                .collect();
            let energy: f64 = matrix
                .chunks_exact(p)
                .enumerate()
                .map(|(i, row)| v[i] * row.iter().zip(&v).map(|(x, y)| x * y).sum::<f64>())
                .sum();
            assert!(energy >= 0.);
        }
    }
    let (a, b) = (shunts(&m.edges), shunts(edges));
    close(a.g, b.g, 1e-12);
    close(a.c, b.c, 1e-12);
}

#[test]
fn distributed_taps_compress_dense_schur_and_preserve_both_m_matrices() {
    for (x, y, dx, dy) in [(16, 16, 4, 6), (16, 32, 4, 6), (32, 32, 4, 4)] {
        let m = mesh(x, y, dx, dy);
        let p = m.ports.len();
        let now = Instant::now();
        let r = reduce(m.nodes, &m.edges, &m.ports, 0, CliqueOptions::default()).unwrap();
        let elapsed = now.elapsed();
        assert!(r.sampled_stars > 0);
        // All the taps and the reference touch the same internal component.
        assert_eq!(r.exact_schur_edges, (p * (p + 1) / 2) as u64);
        assert!(r.edges.len() <= 4 * p * p.ilog2() as usize);
        assert!(r.compression_ratio() >= 5.);
        assert_passive(&m, &r.edges);
        let start = Instant::now();
        let c = r
            .certify(PencilOptions {
                points: 3,
                probes: 4,
                power_iters: 6,
                rtol: 0.10,
                ..band()
            })
            .unwrap();
        eprintln!("{p} ports, {} interiors, {} -> {} edges ({:.2}x), reduction {elapsed:?}, certificate {:?}, estimate {:.3}%, bound {:.3}%",
            m.nodes-1-p,r.exact_schur_edges,r.edges.len(),r.compression_ratio(),start.elapsed(),
            100.*c.worst.relative_error,100.*c.worst.upper_bound);
        assert_eq!(r.compression_ratio(), c.compression_ratio);
        assert_eq!(c.status, PencilCertStatus::Certified, "{c:?}");
        let d = c.passivity.min_diag;
        let off = c.passivity.max_off_diagonal;
        assert!(d.g > 0. && d.c > 0. && off.g <= 0. && off.c <= 0.);
    }
}

#[test]
fn full_pencil_matches_dense_impedance_solves_and_fails_closed() {
    let m = mesh(6, 4, 3, 2);
    let p = m.ports.len();
    let run = |draws| {
        reduce(
            m.nodes,
            &m.edges,
            &m.ports,
            0,
            CliqueOptions {
                samples_per_spoke: draws,
                ..Default::default()
            },
        )
        .unwrap()
    };
    let opts = PencilOptions {
        rtol: 0.025,
        probes: 8,
        power_iters: 14,
        ..band()
    };
    let r = run(12);
    assert!(r.sampled_stars > 0);
    let c = r.certify(opts).unwrap();
    assert_eq!(c.points.len(), opts.points + 1);
    assert_eq!(c.status, PencilCertStatus::Certified, "{c:?}");
    assert_eq!(c.points[0].omega, 0.);
    assert_eq!(c.points[1].omega, opts.omega_min);
    assert_eq!(c.points.last().unwrap().omega, opts.omega_max);
    for pair in c.points[1..].windows(2) {
        close(pair[1].omega / pair[0].omega, 10., 1e-14);
    }
    for point in &c.points {
        let (y, z) = dense(&m.edges, m.nodes - 1, p, point.omega);
        let (yr, zr) = dense(&r.edges, p, p, point.omega);
        let ey = relative(p, &y, &yr);
        let ez = relative(p, &z, &zr);
        eprintln!(
            "omega {:.3e} rad/s, dense Y {ey:.6e}, dense Z {ez:.6e}, HMT {:.6e}, upper {:.6e}",
            point.omega, point.relative_error, point.upper_bound
        );
        close(ey, point.relative_error, 0.04);
        assert!(ey <= point.upper_bound && point.upper_bound <= c.worst.upper_bound);
        assert!(ez < opts.rtol);
    }
    for bad in [
        run(1).certify(opts).unwrap(),
        r.certify(PencilOptions { rtol: 1e-8, ..opts }).unwrap(),
        r.certify(PencilOptions {
            rtol: c.worst.upper_bound.next_down(),
            ..opts
        })
        .unwrap(),
    ] {
        assert_eq!(bad.status, PencilCertStatus::ExceededBudget);
    }
}

fn bits(point: PencilPoint) -> [u64; 3] {
    [point.omega, point.relative_error, point.upper_bound].map(f64::to_bits)
}

#[test]
fn thread_budget_preserves_every_edge_and_probe_bit() {
    let m = mesh(8, 6, 3, 3);
    let run = |threads| {
        let r = reduce(m.nodes, &m.edges, &m.ports, 0, CliqueOptions::default()).unwrap();
        let c = r.certify(PencilOptions { threads, ..band() }).unwrap();
        let edges: Vec<_> = r
            .edges
            .iter()
            .map(|&(i, j, b)| (i, j, b.g.to_bits(), b.c.to_bits()))
            .collect();
        let points: Vec<_> = c.points.iter().copied().map(bits).collect();
        let diag = c.passivity.min_diag;
        let off = c.passivity.max_off_diagonal;
        let metadata = [diag.g, diag.c, off.g, off.c, c.compression_ratio].map(f64::to_bits);
        (
            edges,
            r.sampled_stars,
            points,
            bits(c.worst),
            metadata,
            c.status,
        )
    };
    let serial = run(1);
    assert_eq!(serial, run(4));
    assert_eq!(serial, run(8));
    let other = reduce(
        m.nodes,
        &m.edges,
        &m.ports,
        0,
        CliqueOptions {
            seed: 44,
            ..Default::default()
        },
    )
    .unwrap();
    let edges: Vec<_> = other
        .edges
        .iter()
        .map(|&(i, j, b)| (i, j, b.g.to_bits(), b.c.to_bits()))
        .collect();
    assert_ne!(serial.0, edges);
}

#[test]
fn dc_exact_can_still_fail_at_ghz() {
    // At DC the two one-ohm arms are in series. The 1 nF internal
    // capacitor creates a pole which a port-only RC model cannot reproduce.
    let edges = [link(1, 3, 1., 0.), link(2, 3, 1., 0.), link(3, 0, 0., 1e-9)];
    let r = reduce(4, &edges, &[1, 2], 0, CliqueOptions::default()).unwrap();
    assert_eq!(
        r.edges,
        [
            link(0, 1, 0., 5e-10),
            link(0, 2, 0., 5e-10),
            link(1, 2, 0.5, 0.)
        ]
    );
    let c = r.certify(band()).unwrap();
    assert_eq!(c.status, PencilCertStatus::ExceededBudget);
    assert!(c.points[0].upper_bound < 1e-13);
    assert_eq!(c.worst.omega, band().omega_max);
    // Exact common-mode eigenvalue sC/(2+sC), differential eigenvalue 1.
    close(c.worst.relative_error, band().omega_max * 5e-10, 0.02);
}

#[test]
fn low_degree_common_time_constant_and_pure_coupling() {
    // Non-contiguous terminals, nonzero reference, parallel cards,
    // a self loop, and a proportional star exactly at the crossover.
    let ports = [6, 0, 9, 3, 4, 7, 5, 8];
    let mut edges = Vec::new();
    for &p in &ports {
        edges.push(link(2, p as usize, 0.75, 0.75e-12));
        edges.push(link(p as usize, 2, 0.25, 0.25e-12));
    }
    edges.push(link(1, 1, 2., 4.));
    let r = reduce(10, &edges, &ports, 1, CliqueOptions::default()).unwrap();
    assert_eq!(r.sampled_stars, 0);
    assert_eq!(r.exact_schur_edges, 28);
    assert_eq!(r.edges.len(), 28);
    for &(_, _, b) in &r.edges {
        close(b.g, 0.125, 1e-15);
        close(b.c, 0.125e-12, 1e-15);
    }
    let c = r
        .certify(PencilOptions {
            rtol: 1e-12,
            ..band()
        })
        .unwrap();
    assert_eq!(c.status, PencilCertStatus::Certified);
    assert!(c.passivity.max_off_diagonal.g < 0. && c.passivity.max_off_diagonal.c < 0.);
    let crossed = reduce(
        10,
        &edges,
        &ports,
        1,
        CliqueOptions {
            exact_degree: 7,
            samples_per_spoke: 1,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(crossed.sampled_stars, 1);
    assert_eq!(crossed.edges.len(), 7);

    let cc = [
        link(1, 3, 2., 0.),
        link(3, 2, 0., 1e-13),
        link(3, 0, 0., 2e-13),
    ];
    let open = reduce(4, &cc, &[1, 2], 0, CliqueOptions::default()).unwrap();
    assert_eq!(open.edges, [link(0, 1, 0., 2e-13), link(1, 2, 0., 1e-13)]);
    assert_eq!(open.certify(band()).unwrap().points[0].relative_error, 0.);
}

#[test]
fn one_draw_reproduces_unequal_star_weights_in_expectation() {
    // All ten ports have distinct weights. C/G is constant, so the two
    // exact cliques are proportional. Check all 45 pairs across fixed seeds.
    let p = 10;
    let ports: Vec<_> = (1..=p as u32).collect();
    let arms: Vec<_> = (1..=p)
        .map(|i| link(i, p + 1, i as f64, i as f64 * 1e-12))
        .collect();
    let trials = 8192;
    let mut avg = vec![0.; (p + 1) * (p + 1)];
    for seed in 0..trials {
        let r = reduce(
            p + 2,
            &arms,
            &ports,
            0,
            CliqueOptions {
                seed,
                samples_per_spoke: 1,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(r.edges.len(), p - 1);
        for (i, j, b) in r.edges {
            assert!(b.g > 0.);
            close(b.c, b.g * 1e-12, 1e-14);
            avg[i as usize * (p + 1) + j as usize] += b.g / trials as f64;
        }
    }
    for i in 1..=p {
        for j in i + 1..=p {
            let expected = (i * j) as f64 / 55.;
            // 6 standard errors for the Bernoulli event j is drawn by i.
            let prob = j as f64 / (55. - (i * (i + 1) / 2) as f64);
            let tol = 6. * ((1. - prob) / (prob * trials as f64)).sqrt() + 1e-11;
            close(expected, avg[i * (p + 1) + j], tol);
        }
    }
}

#[test]
fn ten_thousand_port_hub_uses_a_linear_sample_budget() {
    let p = 10_000;
    let ports: Vec<_> = (1..=p as u32).collect();
    let mut edges: Vec<_> = (1..=p)
        .map(|i| link(i, p + 1, 1. + (i % 31) as f64 * 0.01, 1e-15))
        .collect();
    edges.push(link(0, p + 1, 0., 1e-12));
    let opts = CliqueOptions::default();
    let r = reduce(p + 2, &edges, &ports, 0, opts).unwrap();
    assert_eq!(r.exact_schur_edges, (p * (p + 1) / 2) as u64);
    assert_eq!(r.sampled_stars, 1);
    assert!(r.edges.len() <= p + opts.samples_per_spoke * (p - 1));
    assert!(r.compression_ratio() > 800.);
    close(shunts(&r.edges).c, 1e-12, 1e-12);
    let mut incident = vec![false; p + 1];
    for (a, b, y) in r.edges {
        if a != 0 {
            assert!(y.g > 0. && y.c > 0.);
            incident[a as usize] = true;
            incident[b as usize] = true;
        }
    }
    assert!(incident[1..].iter().all(|&b| b));
}

#[test]
fn sampled_interior_ground_paths_preserve_exact_dc_port_row_sums() {
    let mut m = mesh(4, 4, 3, 2);
    let p = m.ports.len();
    for i in (p + 1..m.nodes).step_by(7) {
        m.edges.push(link(0, i, 0.07, 0.));
    }
    let r = reduce(
        m.nodes,
        &m.edges,
        &m.ports,
        0,
        CliqueOptions {
            samples_per_spoke: 1,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(r.sampled_stars > 0);
    let (y, _) = dense(&m.edges, m.nodes - 1, p, 0.);
    let (yr, _) = dense(&r.edges, p, p, 0.);
    assert!(relative(p, &y, &yr) > 0.01);
    let sum = |row: &[C]| row.iter().map(|z| z.re).sum::<f64>();
    for (a, b) in y.chunks_exact(p).zip(yr.chunks_exact(p)) {
        close(sum(a), sum(b), 1e-11);
    }
    close(shunts(&m.edges).c, shunts(&r.edges).c, 1e-12);
}

#[test]
fn structural_count_unions_overlapping_cliques_and_direct_links() {
    // Boundaries {1,2,3} and {2,3,4} overlap at one mutual.
    let edges: Vec<_> = [
        (1, 5),
        (2, 5),
        (3, 5),
        (2, 6),
        (3, 6),
        (4, 6),
        (1, 2),
        (4, 0),
    ]
    .map(|(i, j)| link(i, j, 1., 0.))
    .to_vec();
    let r = reduce(7, &edges, &[1, 2, 3, 4], 0, CliqueOptions::default()).unwrap();
    assert_eq!(r.exact_schur_edges, 6);
    assert_eq!(r.compression_ratio(), 1.);
    assert_eq!(
        r.certify(band()).unwrap().status,
        PencilCertStatus::Certified
    );
}

#[test]
fn invalid_topology_values_and_unresolved_probes_are_rejected() {
    let opts = CliqueOptions::default();
    for edge in [
        link(1, 2, -1., 0.),
        link(1, 2, 1., -1.),
        link(2, 1, f64::NAN, 0.),
        link(1, 2, 0., f64::INFINITY),
        link(1, 2, 0., 1.),
        link(1, 3, 1., 0.),
    ] {
        assert!(reduce(3, &[edge], &[1], 0, opts).is_err());
    }
    let edges = [link(1, 2, 1., 0.), link(2, 0, 0., 2.)];
    for ports in [&[0][..], &[3], &[1, 1], &[]] {
        assert!(reduce(3, &edges, ports, 0, opts).is_err());
    }
    assert!(reduce(
        3,
        &edges,
        &[1],
        0,
        CliqueOptions {
            samples_per_spoke: 0,
            ..opts
        }
    )
    .is_err());
    let mut r = reduce(3, &edges, &[1], 0, opts).unwrap();
    for invalid in [
        PencilOptions {
            omega_min: 0.,
            ..band()
        },
        PencilOptions {
            omega_max: 1.,
            ..band()
        },
        PencilOptions {
            omega_max: f64::MAX,
            ..band()
        },
        PencilOptions {
            points: 0,
            ..band()
        },
        PencilOptions {
            probes: 0,
            ..band()
        },
        PencilOptions {
            power_iters: 0,
            ..band()
        },
        PencilOptions {
            threads: 0,
            ..band()
        },
        PencilOptions {
            rtol: f64::NAN,
            ..band()
        },
    ] {
        assert!(r.certify(invalid).is_err());
    }
    r.edges[0].2.c = -1.;
    assert!(r.certify(band()).is_err());
}

#[test]
fn loaded_mesh_impedance_and_admittance_across_a_resolved_pole() {
    // With equal 50 milliohm returns, the port matrices are well
    // conditioned and the two relative errors are comparable. Increase
    // mutual and shunt C to put the internal dynamics inside the grid.
    let mut m = mesh(5, 5, 2, 2);
    let p = m.ports.len();
    for (a, b, y) in &mut m.edges {
        if *a == 0 && *b as usize <= p {
            y.g = 20.;
        }
        y.c *= 1000.;
    }
    let r = reduce(m.nodes, &m.edges, &m.ports, 0, CliqueOptions::default()).unwrap();
    let cert = r
        .certify(PencilOptions {
            power_iters: 12,
            probes: 8,
            ..band()
        })
        .unwrap();
    assert_eq!(cert.status, PencilCertStatus::Certified);
    for point in &cert.points {
        let (y, z) = dense(&m.edges, m.nodes - 1, p, point.omega);
        let (yr, zr) = dense(&r.edges, p, p, point.omega);
        let ey = relative(p, &y, &yr);
        let ez = relative(p, &z, &zr);
        close(point.relative_error, ey, 0.04);
        close(point.relative_error, ez, 0.1);
        assert!(ey <= point.upper_bound);
    }
    assert!(cert.points.last().unwrap().relative_error > 2. * cert.points[0].relative_error);
}

#[test]
fn million_element_segmented_feeders_and_coupled_mesh() {
    // Synthetic scale case. Each extra feeder segment adds a series
    // resistor and a shunt capacitor. Count G and C on a parallel card
    // as two distinct physical elements.
    let m = mesh(16, 32, 4, 6);
    let p = m.ports.len();
    let count = |edges: &[Edge]| {
        edges
            .iter()
            .map(|e| usize::from(e.2.g > 0.) + usize::from(e.2.c > 0.))
            .sum::<usize>()
    };
    let extra = 1_000_000 - count(&m.edges);
    let segments = extra / 2;
    let shift = |id: usize| if id > p { id + segments } else { id };
    let mut edges = Vec::with_capacity(1_000_000);
    for (a, b, y) in m.edges {
        let mut i = shift(a as usize);
        let j = shift(b as usize);
        if (1..=p).contains(&i) && j > p {
            for k in (i - 1..segments).step_by(p) {
                let next = 1 + p + k;
                edges.push(link(i, next, 1000., 0.));
                edges.push(link(next, 0, 0., 0.03e-15));
                i = next;
            }
        }
        edges.push(link(i, j, y.g, y.c));
    }
    if extra % 2 == 1 {
        edges.push(link(0, 1, 0., 1e-15));
    }
    assert_eq!(count(&edges), 1_000_000);
    let start = Instant::now();
    let r = reduce(
        m.nodes + segments,
        &edges,
        &m.ports,
        0,
        CliqueOptions {
            samples_per_spoke: 6,
            ..Default::default()
        },
    )
    .unwrap();
    let elapsed = start.elapsed();
    assert_eq!(r.exact_schur_edges, (p * (p + 1) / 2) as u64);
    assert!(r.compression_ratio() > 5.);
    let (a, b) = (shunts(&edges), shunts(&r.edges));
    close(a.g, b.g, 1e-12);
    close(a.c, b.c, 2e-11);
    let start = Instant::now();
    let cert = r
        .certify(PencilOptions {
            points: 3,
            probes: 4,
            power_iters: 6,
            rtol: 0.15,
            ..band()
        })
        .unwrap();
    eprintln!("1M elements, {} interiors, {} edges ({:.2}x), reduction {elapsed:?}, certificate {:?}, worst {:?}",
        m.nodes+segments-p-1,r.edges.len(),r.compression_ratio(),start.elapsed(),cert.worst);
    assert_eq!(cert.status, PencilCertStatus::Certified);
}
