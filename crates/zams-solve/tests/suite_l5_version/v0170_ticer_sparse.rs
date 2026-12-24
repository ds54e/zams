//! Connected interiors are deliberate. Eliminating down to the terminals
//! of either fixture would produce a full port clique.
use std::time::{Duration, Instant};
use zams_solve::{
    linear::Backend,
    ticer::{reduce, Branch, Edge, Reduction},
    CircuitBuilder, Config, Method, Result, Simulator, Source, GROUND,
};

const R: Branch = Branch { g: 1., c: 0. };
const C: Branch = Branch { g: 0., c: 1e-15 };

fn fan(p: u32) -> (Vec<Edge>, Vec<u32>) {
    let mut edges = Vec::new();
    let mut ports = Vec::new();
    let hub = 4 * p + 1;
    for start in (1..hub).step_by(4) {
        ports.push(start);
        for i in start..start + 4 {
            edges.push((i, if i == start + 3 { hub } else { i + 1 }, R));
            edges.push((i, 0, C));
        }
    }
    (edges, ports)
}

// One resistive tap per 31 backbone nodes. No tap cuts the backbone.
fn chain(n: u32) -> (Vec<Edge>, Vec<u32>) {
    let mut edges = Vec::new();
    let mut ports = Vec::new();
    let mut previous = 0;
    for i in 1..=n {
        edges.push((i, 0, C));
        if i % 32 == 0 {
            ports.push(i);
            edges.push((i, i - 16, R));
        } else {
            if previous != 0 {
                edges.push((previous, i, R));
            }
            previous = i;
        }
    }
    (edges, ports)
}

fn same(a: &Reduction, b: &Reduction) {
    assert_eq!(a.verification, b.verification);
    assert_eq!(a.original, b.original);
    assert_eq!(a.reduced, b.reduced);
    assert_eq!(a.eliminated, b.eliminated);
    assert_eq!(a.block_eliminated, b.block_eliminated);
    let bits = |&(i, j, b): &Edge| (i, j, b.g.to_bits(), b.c.to_bits());
    assert!(a.edges.iter().map(bits).eq(b.edges.iter().map(bits)));
    let bits = |(f, d, r)| [f, d, r].map(f64::to_bits);
    assert_eq!(a.delta_y.map(bits), b.delta_y.map(bits));
}

#[test]
fn grounded_through_wire_splits_shunt_only() -> Result<()> {
    // Ground is deliberately neither zero nor the smallest node ID.
    let wire = [(0, 1, R), (1, 2, R), (1, 3, C)];
    let r = reduce(4, &wire, &[0, 2], Some(3), 1e9, 0.01, 1)?;
    assert_eq!(r.eliminated, 1);
    let half = Branch { g: 0., c: C.c / 2. };
    assert_eq!(
        r.edges,
        [(0, 2, Branch { g: 0.5, c: 0. }), (0, 3, half), (2, 3, half)]
    );
    assert!(r.delta_y.iter().all(|&(_, _, rel)| rel > 0. && rel < 0.01));
    let mut junction = wire.to_vec();
    junction.push((1, 4, R));
    assert_eq!(
        reduce(5, &junction, &[0, 2, 4], Some(3), 1e9, 0.01, 1)?.eliminated,
        0
    );
    Ok(())
}

#[test]
fn fan_51200_checks_all_12800_ports_with_bounded_storage() -> Result<()> {
    if !crate::isolated::enter() {
        return Ok(());
    }
    let (edges, ports) = fan(12_800);
    let start = Instant::now();
    let r = reduce(51_202, &edges, &ports, Some(0), 1e9, 0.01, 1)?;
    eprintln!(
        "fan_51200 {:?}, eliminated {}",
        start.elapsed(),
        r.eliminated
    );
    assert_eq!(r.eliminated, 38_400);
    assert_eq!(r.original.pivots, 38_401);
    assert_eq!(r.reduced.pivots, 1);
    assert!(r.original.nnz_lu < 6 * 51_200);
    assert!(r.delta_y.iter().all(|&(_, _, rel)| rel > 0. && rel <= 0.01));
    #[cfg(target_os = "linux")]
    {
        let status = std::fs::read_to_string("/proc/self/status").unwrap();
        let kib = status
            .lines()
            .find_map(|s| s.strip_prefix("VmHWM:"))
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<usize>()
            .unwrap();
        eprintln!("peak {kib} KiB");
        assert!(kib < 512 * 1024);
    }
    Ok(())
}

#[test]
fn chain_51200_release_budget_and_zero_ulp() -> Result<()> {
    let (edges, ports) = chain(51_200);
    let mut serial = None;
    for workers in [1, 4, 8] {
        let start = Instant::now();
        let r = reduce(51_201, &edges, &ports, Some(0), 1e9, 0.01, workers)?;
        let elapsed = start.elapsed();
        eprintln!(
            "chain_51200 {workers}T {elapsed:?}, eliminated {}",
            r.eliminated
        );
        if !cfg!(debug_assertions) {
            assert!(elapsed <= Duration::from_secs(2));
        }
        assert_eq!(r.eliminated, 48_002);
        assert!(r.block_eliminated > 0);
        assert!(r.delta_y.iter().all(|&(_, _, rel)| rel > 0. && rel <= 0.01));
        if let Some(first) = &serial {
            same(first, &r);
        } else {
            serial = Some(r);
        }
    }
    Ok(())
}

#[test]
fn calibrate_probes_against_exact_schur() -> Result<()> {
    for p in [64, 128, 256, 512] {
        for ((edges, mut ports), n) in [(fan(p), 4 * p + 2), (chain(32 * p), 32 * p + 1)] {
            let exact = reduce(n as usize, &edges, &ports, Some(0), 1e9, 0.01, 1)?;
            // Isolated ports append zero rows and columns. Force the probe
            // path on the same live operator without a production test knob.
            ports.extend(n..n + 513 - p);
            let probe = reduce(
                (n + 513 - p) as usize,
                &edges,
                &ports,
                Some(0),
                1e9,
                0.01,
                1,
            )?;
            assert_eq!(exact.edges, probe.edges);
            assert!(exact.eliminated > 0);
            // Only the exact factor includes the dense port front.
            assert!(exact.original.max_degree >= p as usize);
            assert!(probe.original.max_degree < p as usize);
            for ((hz, abs, rel), (_, a, r)) in exact.delta_y.into_iter().zip(probe.delta_y) {
                eprintln!("P={p} Hz={hz} abs={abs:e}/{a:e} rel={rel:e}/{r:e}");
                assert!(rel > 0. && (1.0..1.02).contains(&(r / rel)));
                assert!(abs > 0. && (a / abs - 1.).abs() < 0.1);
            }
        }
    }
    Ok(())
}

#[test]
fn sampled_mutual_uses_the_weaker_endpoint_and_keeps_good_pivots() -> Result<()> {
    // At 1 rad/s the missing 1-2 mutual costs nearly 10% of row 1,
    // although every diagonal changes by less than 1%. A second pivot
    // has the same C/G, so a global retry would also discard that one.
    let ports: Vec<_> = (1..=513).collect();
    let cap = |c| Branch { g: 0., c };
    let mut edges = vec![
        (1, 514, cap(0.001)),
        (2, 514, cap(0.098)),
        (3, 514, R),
        (2, 0, R),
        (3, 0, R),
        (4, 515, R),
        (515, 0, cap(0.099)),
        (4, 0, R),
    ];
    let run = |input: &[Edge]| {
        reduce(
            516,
            input,
            &ports,
            Some(0),
            std::f64::consts::TAU.recip(),
            0.02,
            1,
        )
    };
    let r = run(&edges)?;
    assert_eq!(r.eliminated, 1);
    assert!(r.edges.iter().any(|&(_, j, _)| j == 514));
    // With a real load on the weak row both replacements are accurate.
    edges.push((1, 0, R));
    assert_eq!(run(&edges)?.eliminated, 2);

    // Now each mutual costs <1.5% of row 3, but their sum on its
    // diagonal costs >2.5%. Only the independent pivot should survive.
    edges[0].2 = cap(0.0495);
    edges[1].2 = cap(0.0495);
    edges[4].2.g = 0.33;
    let r = run(&edges)?;
    assert_eq!(r.eliminated, 1);
    assert!(r.edges.iter().any(|&(_, j, _)| j == 514));
    Ok(())
}

#[test]
fn probes_still_reject_accumulated_local_errors() -> Result<()> {
    // At fmax each R-C arm incurs 6% error relative to its own admittance.
    // The other arm loads the same port, so each local change costs at most
    // 3% of the row. Together they exceed 4% and require a global retry.
    let ports: Vec<_> = (1..=513).collect();
    let cap = Branch {
        g: 0.,
        c: 0.06 / (std::f64::consts::TAU * 1e9),
    };
    let edges = [(1, 514, R), (514, 0, cap), (1, 515, R), (515, 0, cap)];
    let run = |tol| reduce(516, &edges, &ports, Some(0), 1e9, tol, 1);
    let loose = run(0.07)?;
    assert_eq!(loose.eliminated, 2);
    assert!((0.06..0.061).contains(&loose.delta_y[3].2));
    let strict = run(0.04)?;
    assert_eq!(strict.eliminated, 0);
    assert_eq!(strict.edges, edges);
    Ok(())
}

#[test]
fn probes_reject_over_reduction_at_a_weak_port() -> Result<()> {
    let ports: Vec<_> = (1..=1024).collect();
    let mut edges: Vec<_> = (1..1023)
        .map(|p| (p, 0, Branch { g: 1e6, c: 0. }))
        .collect();
    edges.extend([
        (1023, 1025, R),
        (1025, 1024, R),
        (1025, 0, Branch { g: 0., c: 2e-8 }),
    ]);
    let run = |tol| reduce(1026, &edges, &ports, Some(0), 1e6, tol, 1);
    let loose = run(0.1)?;
    assert_eq!(loose.eliminated, 1);
    assert!(loose.delta_y[3].2 > 0.05);
    let strict = run(0.01)?;
    assert_eq!(strict.eliminated, 0);
    assert_eq!(strict.edges, edges);
    assert!(strict.original.pivots > 0);
    Ok(())
}

// Compare like-for-like integrations of the exported RC values. Interpolate
// the far-end half-supply crossing on the common time grid.
fn transient(edges: &[Edge]) -> Result<(Vec<f64>, f64)> {
    const DT: f64 = 2e-12;
    let mut b = CircuitBuilder::new();
    let mut nodes = [GROUND; 2049];
    for &(i, j, branch) in edges {
        for k in [i as usize, j as usize] {
            if k != 0 && nodes[k] == GROUND {
                nodes[k] = b.private_node();
            }
        }
        let (a, z) = (nodes[i as usize], nodes[j as usize]);
        if branch.g > 0. {
            b.resistor(a, z, branch.g.recip());
        }
        if branch.c > 0. {
            b.capacitor(a, z, branch.c);
        }
    }
    b.voltage(nodes[1], GROUND, Source::Pwl(vec![(0., 0.), (100e-12, 1.)]));
    let cfg = Config {
        backend: Backend::Sparse,
        method: Method::BackwardEuler,
        initial_step: DT,
        max_step: DT,
        adaptive: false,
        ..Config::default()
    };
    let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
    let mut trace = vec![sim.voltage(nodes[2048])];
    for step in 1..=2000 {
        sim.advance(f64::from(step) * DT)?;
        trace.push(sim.voltage(nodes[2048]));
    }
    assert!(trace.iter().all(|v| v.is_finite()));
    let crossing = trace
        .windows(2)
        .position(|w| w[0] < 0.5 && w[1] >= 0.5)
        .unwrap();
    let t =
        (crossing as f64 + (0.5 - trace[crossing]) / (trace[crossing + 1] - trace[crossing])) * DT;
    Ok((trace, t))
}

#[test]
fn chain_2048_transient_accuracy() -> Result<()> {
    let mut wire = Vec::new();
    for i in 1..=2048 {
        if i > 1 {
            wire.push((i - 1, i, R));
        }
        wire.push((i, 0, C));
    }
    let r = reduce(2049, &wire, &[1, 2048], Some(0), 1e9, 1e-4, 4)?;
    assert!(r.eliminated > 1024);
    let (full, t0) = transient(&wire)?;
    let (small, t1) = transient(&r.edges)?;
    let dv = full
        .iter()
        .zip(small)
        .map(|(a, b)| (a - b).abs())
        .fold(0., f64::max);
    eprintln!(
        "{} eliminated, peak {dv:e} V, crossing shift {:e} s",
        r.eliminated,
        (t1 - t0).abs()
    );
    assert!(dv <= 5e-6);
    assert!((t1 - t0).abs() <= 100e-15);
    Ok(())
}
