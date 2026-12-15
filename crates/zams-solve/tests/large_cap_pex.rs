//! C-only extraction with shared control lines and local plate coupling.
use zams_solve::{
    linear::Backend, profiling::StageTimings, CircuitBuilder, Config, Method, Mos1, MosType,
    Result, Simulator, Source, GROUND,
};

const BITS: usize = 11;
const N: usize = 1 << BITS;
const H: f64 = 1. / (1u64 << 36) as f64;

#[test]
fn switched_array_sparse_transient() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let gate = b.node("clk");
    b.voltage(gate, GROUND, Source::Pwl(vec![(0., 0.7), (8. * H, 1.1)]));
    let plates: Vec<_> = (0..N).map(|_| b.private_node()).collect();
    for (bit, &p) in plates[..BITS].iter().enumerate() {
        b.current(
            GROUND,
            p,
            Source::Pwl(vec![(0., 0.), (8. * H, 1e-5 * (bit + 1) as f64)]),
        );
    }
    for (i, &p) in plates.iter().enumerate() {
        b.mos1(Mos1::new(MosType::Nmos, p, gate, GROUND, GROUND));
        b.capacitor(p, GROUND, 3e-15);
        for offset in [1, 2, 4, 8] {
            b.capacitor(p, plates[(i + offset) % N], 2e-16);
        }
        if i >= BITS {
            // Binary-weighted loading of the eleven bit lines.
            let bit = i.trailing_zeros() as usize;
            b.capacitor(plates[bit], p, 7e-16);
        }
    }
    let circuit = b.build()?;
    let run = |workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            osdi_workers: workers,
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        let mut trace = Vec::new();
        let mut timings = StageTimings::default();
        let calls = sim.circuit.sparse_calls();
        for step in 1..=4 {
            let old = sim.accepted_charge().to_vec();
            timings.measure(|| sim.advance(step as f64 * H))?;
            assert_eq!(sim.stats.accepted, step);
            let m = sim.stats.last_linear;
            assert!(!m.sparse_fallback);
            assert!((10 * N..20 * N).contains(&m.structural_nnz), "{m:?}");
            assert!(m.factor_nnz < 8 * m.structural_nnz, "{m:?}");
            for ((q, prev), flow) in sim
                .accepted_charge()
                .iter()
                .zip(old)
                .zip(sim.accepted_qdot())
            {
                let residual = (q - prev) / H - flow;
                assert!(residual.abs() < 1e-10, "KCL residual {residual} A");
            }
            // Compare the reused unlimited stamp against fresh device samples.
            let q = sim.circuit.charges_at(sim.time, &sim.x)?;
            let f = sim.circuit.flow(sim.time, &sim.x)?;
            for (i, (&charge, &flow)) in q.iter().zip(&f).enumerate() {
                assert_eq!(charge.to_bits(), sim.accepted_charge()[i].to_bits());
                assert_eq!((-flow).to_bits(), sim.accepted_qdot()[i].to_bits());
            }
            for field in [&sim.x[..], sim.accepted_charge(), sim.accepted_qdot()] {
                assert!(field.iter().all(|v| v.is_finite()));
                trace.extend(field.iter().map(|v| v.to_bits()));
            }
        }
        let (full, updates) = sim.circuit.sparse_calls();
        eprintln!(
            "{workers}T {timings:?} {:?} LU {} full {} updates",
            sim.stats.last_linear,
            full - calls.0,
            updates - calls.1
        );
        assert!(updates > calls.1 && full - calls.0 < sim.stats.accepted);
        assert!(sim.voltage(plates[BITS - 1]) > 1e-3);
        let (g, c) = sim.circuit.transient_jacobians(sim.time, &sim.x)?;
        let p = plates[100].0;
        assert_eq!(c.get(p, plates[101].0), -2e-16);
        assert!(g.get(p, p) > 0. && c.get(p, p) > 3e-15);
        for matrix in [g, c] {
            for i in 0..matrix.dim() {
                trace.extend(matrix.row(i).iter().map(|e| e.1.to_bits()));
            }
        }
        Ok(trace)
    };
    let serial = run(1)?;
    let parallel = run(20)?;
    assert!(serial == parallel, "1T and 20T transient traces differ");
    Ok(())
}

// A floating array stores only differences. With these tiny steps on a
// one-volt common mode even a few ulps of diagonal rounding dominate Q.
#[test]
fn floating_array_rejects_common_mode_charge() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let top = b.private_node();
    let plates: Vec<_> = (0..N).map(|_| b.private_node()).collect();
    // Ground the common mode resistively. No capacitor touches ground.
    b.resistor(top, GROUND, 1000.);
    b.current(GROUND, top, Source::Dc(1e-3));
    let unit = 1.3e-15;
    for (i, &p) in plates.iter().enumerate().rev() {
        b.capacitor(top, p, unit);
        for offset in [1, 3, 5, 7] {
            b.capacitor(p, plates[(i + offset) % N], 2e-16);
        }
    }
    let c = b.build()?;
    let delta = 16. * f64::EPSILON;
    let mut x = vec![1.; N + 1];
    assert!(c.charges(&x)?.iter().all(|&q| q == 0.));
    x[top.0] += delta;
    let run = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let q = c.charges(&x)?;
        let expected = unit * delta;
        assert_eq!(q[top.0], N as f64 * expected);
        for p in &plates {
            assert_eq!(q[p.0], -expected);
        }
        let (_, jac) = c.transient_jacobians(0., &x)?;
        assert_eq!(jac.get(top.0, top.0), N as f64 * unit);
        assert_eq!(jac.nnz(), 11 * N + 1);
        let mut incompatible = q.clone();
        incompatible[top.0] *= 1.1;
        let err = c
            .jump_with_charge(0., &x, &incompatible, &Backend::Sparse)
            .unwrap_err();
        assert!(err.to_string().contains("inconsistent floating"));
        Ok(q.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

// A dense coupling block exceeds the bounded LU scatter cache. Its
// differential eigenvalue is C_ground + n * C_pair, independent of row.
#[test]
fn dense_coupling_refactors_at_changed_step_size() -> Result<()> {
    const WIDTH: usize = 160;
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..WIDTH).map(|_| b.private_node()).collect();
    let ground = 4e-15;
    let pair = 3e-16;
    for (i, &p) in nodes.iter().enumerate() {
        b.capacitor(p, GROUND, ground);
        for &n in &nodes[..i] {
            b.capacitor(n, p, pair);
        }
    }
    let drive = 1e-5;
    b.current(nodes[1], nodes[0], Source::Dc(drive));
    let circuit = b.build()?;
    let run = |workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            osdi_workers: workers,
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], false)?;
        let mut bits = Vec::new();
        for t in [H, 1.5 * H, 2. * H, 3. * H] {
            sim.advance(t)?;
            let expected = drive * t / (ground + WIDTH as f64 * pair);
            for (i, &v) in sim.x.iter().enumerate() {
                let sign = match i {
                    0 => 1.,
                    1 => -1.,
                    _ => 0.,
                };
                assert!((v - sign * expected).abs() < 1e-12 * expected);
                bits.push(v.to_bits());
                bits.push(sim.accepted_charge()[i].to_bits());
            }
        }
        assert!(sim.circuit.sparse_calls().1 > 0);
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn large_c_only_ring_integrates_differential_mode() -> Result<()> {
    differential_ring(false)
}

#[test]
fn large_rc_ring_integrates_differential_mode() -> Result<()> {
    differential_ring(true)
}

// Alternating drives excite one mode of the ring. Each node sees Cground
// + 4*Cpair. Supply the resistive current as a ramp so the exact trajectory
// in both circuits is Q(t) = ±drive*t, including at the internal TR stage.
fn differential_ring(resistive: bool) -> Result<()> {
    const COUNT: usize = 8198;
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..COUNT).map(|_| b.private_node()).collect();
    let ground = 3.1e-15;
    let pair = 4.7e-16;
    let drive = 1.25e-6;
    let cap = ground + 4. * pair;
    let resistance = 16_000.;
    let source = if resistive {
        let end = 4. * H;
        let loss = 4. * drive * end / (cap * resistance);
        Source::Pwl(vec![(0., drive), (end, drive + loss)])
    } else {
        Source::Dc(drive)
    };
    for (i, &p) in nodes.iter().enumerate() {
        b.capacitor(p, GROUND, ground);
        let next = nodes[(i + 1) % COUNT];
        b.capacitor(next, p, pair);
        if resistive {
            b.resistor(next, p, resistance);
        }
        if i % 2 == 0 {
            b.current(next, p, source.clone());
        }
    }
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::TrBdf2,
            backend: Backend::Sparse,
            osdi_workers,
            adaptive: false,
            initial_step: H,
            max_step: H,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], false)?;
        let mut bits = Vec::new();
        for t in [H, 2. * H, 2.5 * H, 3.5 * H] {
            let (step, _) = sim.step(t)?;
            assert_eq!(step.end, t);
            for (i, &v) in sim.x.iter().enumerate() {
                let current = if i % 2 == 0 { drive } else { -drive };
                let q = current * t;
                let expected = q / cap;
                let mid = current * step.time_at(step.middle) / cap;
                assert!((step.stage[i] - mid).abs() < 1e-12 * mid.abs());
                assert!((v - expected).abs() < 1e-12 * expected.abs());
                assert!((sim.accepted_charge()[i] - q).abs() < 1e-12 * q.abs());
                assert!((sim.accepted_qdot()[i] - current).abs() < 1e-12 * drive);
            }
            for field in [
                &step.stage[..],
                &sim.x,
                sim.accepted_charge(),
                sim.accepted_qdot(),
            ] {
                bits.extend(field.iter().map(|v| v.to_bits()));
            }
            bits.push(sim.trajectory_hash);
        }
        Ok(bits)
    };
    assert!(run(1)? == run(20)?);
    Ok(())
}
