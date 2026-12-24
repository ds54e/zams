//! DSPF topology after node interning. Shared supply, branched subnodes,
//! irregular via loops, ground and lateral capacitance, protected MOS pins.
#[path = "../support/mock_mos.rs"]
mod mock_mos;
#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;
use zams_solve::{
    linear::{Backend, Matrix},
    ticer::*,
    *,
};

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
    if !crate::isolated::enter() {
        return Ok(());
    }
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
    load_mock_mos(&mut b)?;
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

#[path = "../support/pex_mesh.rs"]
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

#[test]
fn pitched_rc_factor_fill_and_signed_zero() -> Result<()> {
    for nodes in [6_400, 51_200] {
        let mesh = pex_mesh::Mesh::new(nodes);
        // Two shared rails, one contact per track and one per 64-node tile.
        // Stamp a backward Euler matrix at 1 ps, including lateral C.
        let rail = nodes as usize;
        let n = rail + 2;
        let mut matrix = Matrix::new(n);
        let mut connect = |a, b, g: f64| {
            matrix.add(a, a, g);
            matrix.add(b, b, g);
            matrix.add(a, b, -g);
            matrix.add(b, a, -g);
        };
        for (i, j, r) in mesh.resistors {
            connect(i as usize, j as usize, r.recip());
        }
        for &(i, j, c) in &mesh.capacitors {
            if j != nodes {
                connect(i as usize, j as usize, c * 1e12);
            }
        }
        for i in (0..rail).step_by(8) {
            connect(i, rail, 0.001);
            if i % 64 == 0 {
                connect(i + 63, rail + 1, 0.001);
            }
        }
        for (i, j, c) in mesh.capacitors {
            if j == nodes {
                matrix.add(i as usize, i as usize, c * 1e12);
            }
        }
        check_factor_fill_and_signed_zero(&matrix, rail, 4)?;
    }
    Ok(())
}

#[test]
fn pdn_grid_factor_fill_and_signed_zero() -> Result<()> {
    // 100 x 100 grid with 25 package bumps and a 1 pF shunt per node
    // stamped at 100 ps, as in the switched-sink PDN.
    let mut matrix = Matrix::new(10_000);
    for i in 0..matrix.dim() {
        let (x, y) = (i % 100, i / 100);
        matrix.add(i, i, 0.01);
        if x % 20 == 10 && y % 20 == 10 {
            matrix.add(i, i, 50.);
        }
        for (coordinate, offset, g) in [(x, 1, 20.), (y, 100, 12.5)] {
            if coordinate > 0 {
                let j = i - offset;
                matrix.add(i, i, g);
                matrix.add(j, j, g);
                matrix.add(i, j, -g);
                matrix.add(j, i, -g);
            }
        }
    }
    assert_eq!(matrix.nnz(), 49_600);
    check_factor_fill_and_signed_zero(&matrix, 0, 9)
}

fn check_factor_fill_and_signed_zero(
    matrix: &Matrix,
    drive: usize,
    fill_limit: usize,
) -> Result<()> {
    use zams_solve::sparse_lu::{CscPattern, HelixLu};
    let n = matrix.dim();
    // The stamped matrix is symmetric, so its rows are also its columns.
    let mut a = CscPattern {
        n,
        col_ptr: vec![0],
        row_idx: Vec::new(),
    };
    let mut values = Vec::new();
    for j in 0..n {
        for &(i, x) in matrix.row(j) {
            a.row_idx.push(i);
            values.push(x);
        }
        a.col_ptr.push(values.len());
    }
    let run = |workers| -> Result<_> {
        let mut lu = HelixLu::analyze(&a, &values, workers)?;
        lu.factor(&values)?;
        let stats = lu.stats();
        let fill = stats.nnz_l + stats.nnz_u - n;
        eprintln!("{n} rows {workers}T factor={fill} input={}", values.len());
        assert!((values.len()..fill_limit * values.len()).contains(&fill));
        let mut rhs = vec![-0.; n];
        let mut work = vec![0.; n];
        lu.solve(&mut rhs, &mut work);
        assert!(rhs.iter().all(|x| x.to_bits() == (-0_f64).to_bits()));
        rhs[drive] = 1.;
        lu.solve(&mut rhs, &mut work);
        assert!(rhs.iter().all(|x| x.is_finite() && *x > 0.));
        Ok((fill, rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn unbuffered_rc_chain_sparse_and_condensed_scaling() -> Result<()> {
    const STAGES: usize = 16;
    const STEP: f64 = 1. / (1u64 << 32) as f64;
    for (length, coupled) in [(400, true), (3_200, true), (3_200, false)] {
        let mut b = CircuitBuilder::new();
        let vdd = b.node("vdd");
        b.voltage(vdd, GROUND, Source::Pwl(vec![(0., 0.4), (STEP, 0.5)]));
        let mut tail = None;
        let mut pads = Vec::new();
        let mut taps = vec![GROUND; length / 8];
        for stage in 0..STAGES {
            let pad = b.private_node();
            pads.push(pad);
            let mut driver = SsL2e::new(vdd, pad, GROUND, 50., api::Coupling::Pin4);
            driver.drive(
                0.,
                if stage % 2 == 0 {
                    Logic::High
                } else {
                    Logic::Low
                },
                6,
                6,
            );
            b.l2e(driver);
            b.diode(pad, GROUND, 1e-14, 0.026);
            // Keep a continuous resistive path through every stage.
            if let Some(end) = tail {
                b.resistor(end, pad, 8.);
            }
            let mut prev = pad;
            for k in 1..=length {
                let node = b.private_node();
                b.resistor(prev, node, 8.);
                b.capacitor(node, GROUND, 2e-15);
                // Lateral coupling turns every eighth node into a junction.
                if coupled && k % 8 == 0 {
                    let other = std::mem::replace(&mut taps[k / 8 - 1], node);
                    if stage != 0 {
                        b.capacitor(node, other, 5e-16);
                    }
                }
                prev = node;
            }
            tail = Some(prev);
        }
        let circuit = b.build()?;
        let run = |condense, workers| -> Result<_> {
            let config = Config {
                method: Method::BackwardEuler,
                backend: Backend::Sparse,
                osdi_workers: workers,
                initial_step: STEP,
                max_step: STEP,
                adaptive: false,
                condense,
                ..Config::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            let dc = sim.voltage(pads[0]);
            sim.advance(STEP)?;
            assert!(sim.voltage(pads[0]) > dc);
            let timing = sim.circuit.newton_timing();
            assert_eq!(timing.condense_fallbacks, 0);
            if condense {
                assert!(timing.condensed_rows > STAGES * length * 4 / 5);
            } else {
                assert_eq!(timing.condensed_rows, 0);
            }
            let m = sim.stats.last_linear;
            let reduced = sim.x.len() - timing.condensed_rows;
            eprintln!("{length} chain coupled={coupled} {workers}T rows={reduced} {m:?}");
            assert!(!m.sparse_fallback);
            // The second pass can connect all four neighbors of a tap.
            // A chain without cross-coupling stays tridiagonal plus rails.
            let width = if coupled && condense { 10 } else { 4 };
            assert!((reduced..width * reduced).contains(&m.structural_nnz));
            let ratio = match (coupled, condense) {
                (true, true) => 6,
                (true, false) => 3,
                (false, _) => 1,
            };
            assert!((m.structural_nnz..=ratio * m.structural_nnz).contains(&m.factor_nnz));
            let trace = sim
                .x
                .iter()
                .chain(sim.accepted_charge())
                .chain(sim.accepted_qdot())
                .map(|x| {
                    assert!(x.is_finite());
                    x.to_bits()
                })
                .collect::<Vec<_>>();
            Ok((trace, sim.trajectory_hash, m.factor_nnz))
        };
        let full = run(false, 1)?;
        assert_eq!(full, run(false, 20)?);
        let condensed = run(true, 1)?;
        assert_eq!(condensed, run(true, 20)?);
        assert!(condensed.2 < full.2);
        for (&x, &y) in full.0[..full.0.len() / 3].iter().zip(&condensed.0) {
            assert!((f64::from_bits(x) - f64::from_bits(y)).abs() < 1e-9);
        }
    }
    Ok(())
}

fn load_mock_mos(b: &mut CircuitBuilder) -> Result<()> {
    // The test fixture builds this library from the in-tree MOS model.
    unsafe { b.load_osdi_library(mock_mos::mock_mos()) }
}

#[test]
fn inverter_rc_chain_initialization_scaling() -> Result<()> {
    use std::time::{Duration, Instant};
    use zams_solve::profiling::{Stage, StageTimings};

    const STAGES: usize = 16;
    let mut baseline = None;
    for length in [1_600, 3_200, 6_400] {
        let mut b = CircuitBuilder::new();
        let vdd = b.node("vdd");
        let mut gate = b.node("in");
        let supply = b.voltage(vdd, GROUND, Source::Dc(1.8));
        load_mock_mos(&mut b)?;
        let params = [("rd".into(), 0.)];
        // A current-biased, diode-connected input starts in cutoff. This
        // forces Gmin recovery even without external foundry models.
        b.current(GROUND, gate, Source::Dc(500e-6));
        b.add_osdi_instance(
            "mos4",
            &[],
            &[],
            &params,
            &[gate, gate, GROUND, GROUND],
            27.,
        )?;
        let mut taps = vec![GROUND; length / 8];
        let mut ends = Vec::new();
        for stage in 0..STAGES {
            // Each resistively loaded inverter drives the next gate through
            // the full chain. Lateral capacitors are open during DC.
            let mut tail = b.private_node();
            b.resistor(vdd, tail, 1000.);
            b.add_osdi_instance(
                "mos4",
                &[],
                &[],
                &params,
                &[tail, gate, GROUND, GROUND],
                27.,
            )?;
            for k in 1..=length {
                let node = b.private_node();
                b.resistor(tail, node, 50.);
                b.capacitor(node, GROUND, 2e-15);
                if k % 8 == 0 {
                    let other = std::mem::replace(&mut taps[k / 8 - 1], node);
                    if stage != 0 {
                        b.capacitor(node, other, 5e-16);
                    }
                }
                tail = node;
            }
            gate = tail;
            ends.push(gate);
        }
        let circuit = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let c = circuit.worker_clone()?;
            let mut profile = StageTimings::default();
            let cfg = Config {
                osdi_workers,
                backend: Backend::Sparse,
                condense: true,
                ..Default::default()
            };
            let start = Instant::now();
            let sim = profile.measure(|| Simulator::new(c, cfg, vec![], true))?;
            let wall = start.elapsed();
            let other = profile.elapsed(Stage::Other);
            let stats = sim.circuit.dc_stats();
            eprintln!(
                "{} nodes {osdi_workers}T initialization={wall:?} Other={other:?} iterations={}",
                STAGES * length,
                stats.iterations
            );
            assert_eq!(stats.portfolio_index, Some(0));
            assert_eq!(stats.candidates[0].attempts, 1);
            assert!(stats.candidates[1..].iter().all(|s| s.attempts == 0));
            for (stage, &end) in ends.iter().enumerate() {
                let v = sim.voltage(end);
                assert!(if stage % 2 == 0 { v > 1.2 } else { v < 0.3 });
            }
            assert!(sim
                .circuit
                .dc_residual(0., &sim.x)?
                .iter()
                .all(|r| r.abs() < 1e-10));
            // The balanced voltage source has zero KVL defect. The accepted
            // derivative is the negated flow, including its zero sign.
            assert_eq!(
                sim.accepted_qdot()[supply.0].to_bits(),
                (-0.0_f64).to_bits()
            );
            let bits = sim
                .x
                .iter()
                .chain(sim.accepted_charge())
                .chain(sim.accepted_qdot())
                .map(|v| {
                    assert!(v.is_finite());
                    v.to_bits()
                })
                .collect::<Vec<_>>();
            Ok(((bits, sim.trajectory_hash, stats.iterations), wall, other))
        };
        let (serial, mut wall, mut other) = run(1)?;
        let (parallel, mut wall20, mut other20) = run(20)?;
        assert!(serial == parallel, "{length} sections: 0 ULP required");

        // Bound the number of full-network passes independently of host
        // load. Combine both budgets for timing and allow a factor of two
        // in cost per node for cache effects and test-runner contention.
        let (iterations, base_wall, base_other) =
            *baseline.get_or_insert((serial.2, wall + wall20, other + other20));
        assert!(serial.2 <= iterations + 2);
        let scale = 2 * (length / 1_600) as u32;
        let slack = Duration::from_millis(100);
        // Preemption only ever adds time. If a sample exceeds its budget, let
        // sibling tests drain and take up to two fresh serial/parallel pairs.
        // A real scaling regression slows every sample and still fails.
        for retry in 1..=2 {
            if wall + wall20 <= base_wall * scale + slack
                && other + other20 <= base_other * scale + slack
            {
                break;
            }
            eprintln!("{length}: over budget, retry {retry}");
            std::thread::sleep(Duration::from_secs(2 * retry));
            let (again, w, o) = run(1)?;
            let (again20, w20, o20) = run(20)?;
            assert!(
                serial == again && serial == again20,
                "{length} sections: 0 ULP required on retry"
            );
            // Replace the whole attempt. Minima taken across attempts could
            // pass without any single run meeting both budgets.
            (wall, other, wall20, other20) = (w, o, w20, o20);
        }
        let wall = wall + wall20;
        let other = other + other20;
        assert!(
            wall <= base_wall * scale + slack,
            "{length}: {wall:?} vs {base_wall:?}"
        );
        assert!(
            other <= base_other * scale + slack,
            "{length}: Other {other:?} vs {base_other:?}"
        );
    }
    Ok(())
}
