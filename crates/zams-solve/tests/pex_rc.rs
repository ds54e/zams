//! DSPF topology after node interning. Shared supply, branched subnodes,
//! irregular via loops, ground and lateral capacitance, protected MOS pins.
#[path = "support/mock_mos.rs"]
mod mock_mos;
#[path = "../../zams-osdi/tests/support/native.rs"]
mod native;
use zams_solve::{linear::Backend, ticer::*, *};

const N: u32 = 120_000;

fn extraction() -> (Vec<Edge>, Vec<u32>) {
    let mut edges = vec![];
    let mut ports = vec![1];
    let mut seed = 73_u32;
    for i in 2..N + 2 {
        seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
        let offset = (i - 2) % 60;
        let parent = if offset == 0 {
            1
        } else {
            i - 1 - (seed >> 16) % offset.min(6)
        };
        let g = 0.25 + f64::from(seed % 113) / 128.;
        edges.push((parent, i, Branch { g, c: g * 1e-14 }));
        if seed.is_multiple_of(5) {
            edges.push((i, 0, Branch { g: 0., c: 2e-15 }));
        }
        if offset > 9 && seed.is_multiple_of(7) {
            edges.push((i, i - 9, Branch { g: 0.125, c: 0. }));
        }
        if offset == 31 && !((i - 2) / 60).is_multiple_of(8) {
            edges.push((i, i - 60, Branch { g: 0., c: 3e-15 }));
        }
        if offset == 59 {
            ports.push(i);
        }
    }
    (edges, ports)
}

fn check_reduction(
    nodes: usize,
    edges: &[Edge],
    ports: &[u32],
    ground: u32,
    min_eliminated: usize,
) -> Result<()> {
    let mut reference = None;
    for workers in [1, 4, 8, 20] {
        let r = reduce(nodes, edges, ports, Some(ground), 1e8, 1e-5, workers)?;
        eprintln!(
            "{workers}T {:?} -> {:?}, eliminated {} ({} local)",
            r.original, r.reduced, r.eliminated, r.block_eliminated
        );
        assert_eq!(r.original.pivots, nodes - ports.len() - 1);
        assert!(r.original.nnz_lu < 12 * r.original.pivots);
        assert!(r.eliminated > min_eliminated && r.block_eliminated > 0);
        // Bound both row-relative error and absolute port error (100 nS)
        // across the entire check grid, independently of thread agreement.
        for ((hz, delta, relative), expected) in r.delta_y.into_iter().zip([1e5, 1e6, 1e7, 1e8]) {
            assert_eq!(hz, expected);
            assert!(
                (0.0..=1e-5).contains(&relative),
                "{hz} Hz: relative error {relative}"
            );
            assert!((0.0..=1e-7).contains(&delta), "{hz} Hz: |ΔY| {delta} S");
        }
        assert_eq!(r.reduced.pivots + r.eliminated, r.original.pivots);
        let bits = r
            .edges
            .iter()
            .map(|&(a, b, y)| (a, b, y.g.to_bits(), y.c.to_bits()))
            .collect::<Vec<_>>();
        let image = (
            r.original,
            r.reduced,
            r.eliminated,
            r.block_eliminated,
            bits,
            r.delta_y.map(|(a, b, c)| [a, b, c].map(f64::to_bits)),
        );
        if let Some(serial) = &reference {
            assert!(
                serial == &image,
                "{workers}T reduction differs from 1T (0 ULP required)"
            );
        } else {
            reference = Some(image);
        }
    }
    Ok(())
}

#[test]
fn irregular_pex_and_active_mos() -> Result<()> {
    let (edges, ports) = extraction();
    assert_eq!(ports.len(), 2001);
    check_reduction(N as usize + 2, &edges, &ports, 0, N as usize / 2)?;

    // Exercise the full unreduced matrix and active nonlinear devices.
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..N + 2)
        .map(|i| if i == 0 { GROUND } else { b.private_node() })
        .collect();
    for (a, d, y) in edges {
        let (p, n) = (nodes[a as usize], nodes[d as usize]);
        if y.g > 0. {
            b.resistor(p, n, 1. / y.g);
        }
        if y.c > 0. {
            b.capacitor(p, n, y.c);
        }
    }
    let gate = b.node("gate");
    b.voltage(nodes[1], GROUND, Source::Pwl(vec![(0., 0.8), (0.02, 1.)]));
    b.voltage(gate, GROUND, Source::Dc(0.75));
    unsafe { b.load_osdi_library(mock_mos::mock_mos())? };
    for &pin in &ports[1..] {
        b.add_osdi_instance(
            "mos4",
            &[],
            &[],
            &[("rd".into(), 0.)],
            &[nodes[pin as usize], gate, GROUND, GROUND],
            27.,
        )?;
    }
    let cfg = Config {
        method: Method::BackwardEuler,
        backend: Backend::Sparse,
        initial_step: 0.01,
        max_step: 0.01,
        adaptive: false,
        ..Config::default()
    };
    let circuit = b.build()?;
    let drain = nodes[ports[1] as usize];
    let mut reference = None;
    for workers in [1, 4, 8, 20] {
        let config = Config {
            osdi_workers: workers,
            ..cfg.clone()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let dc = sim.voltage(drain);
        assert!(dc > 0. && dc < 0.799);
        let mut trace: Vec<_> = sim.x.iter().map(|v| v.to_bits()).collect();
        let active = sim.tral_stats().active_evals;
        for step in [0.01, 0.02] {
            sim.advance(step)?;
            assert!(sim.x.iter().all(|v| v.is_finite()));
            trace.extend(sim.x.iter().map(|v| v.to_bits()));
        }
        assert!(sim.voltage(drain) > dc + 0.01);
        assert!(sim.tral_stats().active_evals >= active + 4000);
        let m = sim.stats.last_linear;
        let nnz_lu = m.factor_nnz + sim.x.len() - m.off_block_nnz;
        eprintln!(
            "{workers}T nnz(L+U)={nnz_lu} hash={:016x}",
            sim.trajectory_hash
        );
        assert!(nnz_lu > 2 * sim.x.len() && nnz_lu < 16 * sim.x.len());
        let image = (trace, nnz_lu, sim.trajectory_hash);
        assert!(reference.as_ref().is_none_or(|v| v == &image));
        reference = Some(image);
    }
    #[cfg(target_os = "linux")]
    {
        let status = std::fs::read_to_string("/proc/self/status").unwrap();
        let peak = status
            .lines()
            .find_map(|l| l.strip_prefix("VmHWM:"))
            .unwrap()
            .split_whitespace()
            .next()
            .unwrap()
            .parse::<usize>()
            .unwrap();
        eprintln!("VmHWM {peak} KiB");
        assert!(peak < 2 * 1024 * 1024);
    }
    Ok(())
}

#[path = "support/pex_mesh.rs"]
mod pex_mesh;

#[test]
fn reproducible_connected_mesh() {
    let mesh = pex_mesh::Mesh::new(512);
    assert_eq!(mesh, pex_mesh::Mesh::new(512));
    assert_connected(&mesh);
    // Lock down the number of independent loops and lateral couplings.
    assert_eq!(mesh.resistors.len() - (mesh.nodes as usize - 1), 170);
    assert_eq!(mesh.capacitors.len() - mesh.nodes as usize, 143);
}

fn assert_connected(mesh: &pex_mesh::Mesh) {
    let mut reached = vec![false; mesh.nodes as usize];
    reached[0] = true;
    for &(a, b, r) in &mesh.resistors {
        assert!(a < b && reached[a as usize] && r.is_finite() && r > 0.);
        reached[b as usize] = true;
    }
    assert!(reached.into_iter().all(|v| v));
    assert!(mesh.resistors.len() > mesh.nodes as usize);
    let mut grounded = vec![false; mesh.nodes as usize];
    let mut lateral = 0;
    for &(a, b, c) in &mesh.capacitors {
        assert!(a < b && b <= mesh.nodes && c.is_finite() && c > 0.);
        if b == mesh.nodes {
            assert!(!grounded[a as usize]);
            grounded[a as usize] = true;
        } else {
            lateral += 1;
        }
    }
    assert!(grounded.into_iter().all(|v| v));
    assert!(lateral > 0);
}

#[test]
fn synthetic_mos_diode_mesh() -> Result<()> {
    let mesh = pex_mesh::Mesh::new(512);
    mesh.qualify(
        mesh.synthetic(),
        "synthetic",
        &mut pex_mesh::Trace::default(),
    )
}

#[test]
fn coupled_100k_resistive_mesh_with_active_capacitors() -> Result<()> {
    let mesh = pex_mesh::Mesh::new(102_400);
    let n = mesh.nodes;
    // Every metal node has a resistive path to the first, independent of
    // the rails. Extra vias close loops across successive rows of tracks.
    assert!(n >= 100_000);
    assert_connected(&mesh);
    let mut edges = Vec::with_capacity(mesh.resistors.len() + mesh.capacitors.len());
    for &(a, b, r) in &mesh.resistors {
        edges.push((
            a,
            b,
            Branch {
                g: r.recip(),
                c: 0.,
            },
        ));
    }
    for &(a, b, c) in &mesh.capacitors {
        edges.push((a, b, Branch { g: 0., c }));
    }
    // Check the passive three-port before attaching the distributed loads.
    check_reduction(
        n as usize + 1,
        &edges,
        &[0, n / 2, n - 1],
        n,
        n as usize / 20,
    )?;
    drop(edges);
    mesh.qualify(mesh.synthetic(), "coupled", &mut pex_mesh::Trace::default())
}
