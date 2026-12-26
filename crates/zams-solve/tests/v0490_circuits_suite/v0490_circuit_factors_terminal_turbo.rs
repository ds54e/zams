//! Build this target in release mode on 405dff43, save the test executable,
//! then set CIRCUIT_BASELINE to its path. Run the candidate suite with
//! `v0490_circuit_factors_terminal_turbo:: --ignored --nocapture`.
//! The child processes use the same test and compare local floating-point words.
use std::{hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::Backend, parse_netlist, Bjt, BjtModel, BjtType, Circuit, CircuitBuilder, Config,
    CurrentProbe, DeviceEval, DevicePoint, DiodeCapacitance, EvalPoint, LocalStamp, Method, Mos1,
    MosType, Node, NonlinearCapacitor, Reduction, Result, Simulator, Source, SparseLuMode,
    TerminalCaps, GROUND,
};

// Dyadic times keep both trapezoidal coefficients constant across the run.
// The ramp and charge history supply a different RHS on every solve.
const H: f64 = 1. / 1_073_741_824.;
fn ladder(n: usize, backend: Backend, workers: usize, mode: SparseLuMode) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let mut prev = GROUND;
    for i in 0..n {
        let v = b.node(&format!("v{i}"));
        b.resistor(v, prev, 250.);
        b.capacitor(v, GROUND, 4e-12);
        if (i + 1).is_multiple_of(64) || i + 1 == n {
            b.current(GROUND, v, Source::Pwl(vec![(0., 0.), (8192. * H, 1e-3)]));
            prev = GROUND;
        } else {
            prev = v;
        }
    }
    let mut sim = Simulator::new(
        b.build()?,
        Config {
            method: Method::Trapezoidal,
            backend,
            osdi_workers: workers,
            sparse_lu_mode: mode,
            initial_step: H,
            max_step: H,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    sim.current_probes
        .push(CurrentProbe::new(Node(0), GROUND, 1. / 250.));
    Ok(sim)
}

fn trajectory(mut s: Simulator) -> Result<Vec<u64>> {
    let mut bits = vec![];
    for _ in 0..16 {
        let (step, _) = s.step(16. * H)?;
        assert_eq!(step.method, Method::Trapezoidal);
        let start = s.circuit.flow(step.start, &step.first)?;
        for (u, x) in [(0.5, &step.stage[..]), (1., &step.last[..])] {
            let end = s.circuit.flow(step.time_at(u), x)?;
            for i in 0..x.len() {
                let storage = 2. * 4e-12 * (x[i] - step.first[i]) / (u * H);
                assert!((start[i] + end[i] + storage).abs() < 1e-11);
            }
            bits.extend(x.iter().map(|x| x.to_bits()));
        }
        bits.extend(s.accepted_charge().iter().map(|x| x.to_bits()));
        bits.push(s.current_probes[0].charge.to_bits());
        s.recycle_step(step);
    }
    assert!(s.current_probes[0].charge > 0.);
    Ok(bits)
}

fn devices(workers: usize, count: usize) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let [d, g, s] = ["d", "g", "s"].map(|name| b.node(name));
    for i in 0..count {
        let (a, z) = if i % 2 == 0 { (d, s) } else { (s, d) };
        let mut m = Mos1::new(MosType::Nmos, a, g, z, GROUND);
        m.w += i as f64 * 1e-7;
        b.named_mos1(&format!("m{i}"), m);
        let cap = b.nonlinear_capacitor(NonlinearCapacitor::new(a, z, 2e-12, 1e-12));
        b.record_charge_device("q", cap, 2);
    }
    b.diode_with_capacitance(
        s,
        d,
        1e-14,
        0.026,
        DiodeCapacitance::new(1e-12, 1., 0.5, 0.5, 0.)?,
    );
    let mut model = BjtModel::default();
    for (name, value) in [
        ("rc", 3.),
        ("rb", 12.),
        ("re", 1.),
        ("cje", 2e-12),
        ("cjc", 1e-12),
        ("tf", 1e-10),
    ] {
        model.set(name, value)?;
    }
    let q = Bjt::with_prime_nodes(BjtType::Npn, [d, g, s, GROUND], model, 300.15, 1., || {
        b.private_node()
    })?;
    b.bjt(q);
    let circuit = b.build()?;
    circuit.set_osdi_workers(workers);
    Ok(circuit)
}

fn bias(c: &Circuit) -> Vec<f64> {
    let mut x = c.initial();
    x[..3].copy_from_slice(&[1., 0.65, 0.]);
    for (i, &pin) in c.bjt_nodes(0)[..3].iter().enumerate() {
        x[pin.0] = x[i];
    }
    x
}

fn caps(bits: &mut Vec<u64>, caps: &TerminalCaps) {
    let (error, budget) = caps.conservation();
    assert!(error <= budget && error < 1e-11);
    assert!(caps.c.iter().any(|&v| v > 0.));
    bits.extend(caps.c.iter().map(|x| x.to_bits()));
}

fn point(bits: &mut Vec<u64>, p: &DevicePoint) {
    caps(bits, &p.caps);
    bits.extend([p.gm, p.gds, p.drive, p.headroom].map(f64::to_bits));
    bits.extend(p.vov.map(f64::to_bits));
    bits.push(u64::from(p.reversed));
}

fn terminals(workers: usize) -> Result<Vec<u64>> {
    let c = devices(workers, 2)?;
    let mut x = bias(&c);
    let mut bits = vec![];
    for k in 0..8 {
        x[0] = 0.125 * (k + 1) as f64;
        let mut points = c.mos1_points(&x);
        for i in 0..2 {
            let p = points.next().unwrap()?;
            let model = c.mos1_instance(&format!("m{i}")).unwrap();
            let local = model
                .terminals
                .map(|n| if n == GROUND { 0. } else { x[n.0] });
            let mut raw = LocalStamp::default();
            raw.clear(4);
            model.evaluate_ac(
                &EvalPoint {
                    x: &local,
                    time: 0.,
                    init_lim: false,
                    enable_lim: false,
                    tran: false,
                },
                &mut raw,
            );
            assert!(raw.f.iter().sum::<f64>().abs() < 1e-11);
            assert_eq!(p.reversed, i == 1);
            assert_eq!(p.caps.nodes, model.terminals);
            assert!(raw
                .jq
                .iter()
                .map(|x| x.to_bits())
                .eq(p.caps.c.iter().map(|x| x.to_bits())));
            point(&mut bits, &p);
        }
        assert!(points.next().is_none());
        let bjt = c.bjt_point(0, &x)?;
        assert_eq!(bjt.caps.reduction, Reduction::Schur1);
        point(&mut bits, &bjt);
        caps(&mut bits, &c.diode_caps(0, &x)?);
        // Equal query names must preserve both results and their terminal order.
        let mut queries = c.charge_caps(&x, k as f64 * H);
        for pins in [[Node(0), Node(2)], [Node(2), Node(0)]] {
            let (name, result) = queries.next().unwrap();
            let cap = result?;
            assert_eq!(name, "q");
            assert_eq!(cap.nodes, pins);
            let expected = 2e-12 + 3. * (1e-12 * x[0] * x[0]);
            assert_eq!(cap.c[0].to_bits(), expected.to_bits());
            caps(&mut bits, &cap);
        }
        assert!(queries.next().is_none());
    }
    // Both series resistances and the Meyer rate rows must be eliminated.
    // The tied source/bulk pins still have different local coordinates.
    let c = parse_netlist(
        "Vd d 0 1\nVg g 0 1\nM1 d g 0 0 n w=4u l=1u ad=1p pd=4u\n\
         .model n nmos level=1 tox=5n vto=.4 cgdo=1e-10 cj=.001 rd=20 rs=12\n\
         J1 d 0 0 j\n.model j njf rd=30 rs=15 cgd=1p cgs=2p",
    )?;
    c.set_osdi_workers(workers);
    let x = c.dc(0., &Backend::Auto)?;
    let mos = c.mos1_points(&x).next().unwrap()?;
    assert_eq!(mos.caps.reduction, Reduction::Schur1);
    assert_eq!(mos.caps.nodes[2..], [GROUND; 2]);
    point(&mut bits, &mos);
    let jf = c.jfet_caps(0, &x)?;
    assert_eq!(jf.reduction, Reduction::Schur1);
    caps(&mut bits, &jf);
    Ok(bits)
}

fn regression() -> Result<Vec<u64>> {
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut bits = terminals(workers)?;
        for (n, backend) in [
            (1, Backend::Auto),
            (28, Backend::Auto),
            (64, Backend::Sparse),
        ] {
            let cold = ladder(
                n,
                backend.clone(),
                workers,
                SparseLuMode::FullFactorPerStage,
            )?;
            let warm = ladder(n, backend, workers, SparseLuMode::CrossStageRefactor)?;
            let trace = trajectory(warm)?;
            assert_eq!(trace, trajectory(cold)?);
            bits.extend(trace);
        }
        // Independent 64-row blocks cross the solve and row-parallel thresholds.
        let mut wide = ladder(
            16_384,
            Backend::Sparse,
            workers,
            SparseLuMode::CrossStageRefactor,
        )?;
        wide.advance(3. * H)?;
        assert!(wide.circuit.linear_lu_hits() >= 4);
        assert!(wide.x[63] > 0.);
        bits.extend(wide.x.iter().map(|x| x.to_bits()));
        let expected = reference.get_or_insert_with(|| bits.clone());
        assert_eq!(expected.len(), bits.len());
        for (i, (a, b)) in expected.iter().zip(&bits).enumerate() {
            assert_eq!(a, b, "1T vs {workers}T at word {i}");
        }
    }
    Ok(reference.unwrap())
}

#[test]
fn physical_and_bit_exact_across_workers() -> Result<()> {
    regression()?;
    let empty = CircuitBuilder::new().build()?;
    assert!(empty.mos1_points(&[]).next().is_none());
    assert!(empty.charge_caps(&[], 0.).next().is_none());
    assert!(empty.bjt_point(0, &[]).is_err());
    let mut missing = CircuitBuilder::new();
    missing.record_charge_device("missing", 0, 2);
    let missing = missing.build()?;
    assert!(missing.charge_caps(&[], 0.).next().unwrap().1.is_err());
    let c = devices(1, 2)?;
    let mut x = bias(&c);
    assert!(c.diode_caps(1, &x).is_err());
    assert!(c.jfet_caps(0, &x).is_err());
    assert!(c.bjt_point(0, &[]).is_err());
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        x[0] = bad;
        assert!(c.mos1_points(&x).all(|p| p.is_err()));
        assert!(c.bjt_point(0, &x).is_err());
        assert!(c.diode_caps(0, &x).is_err());
        assert!(c.charge_caps(&x, 0.).all(|(_, c)| c.is_err()));
        assert!(c.charge_caps(&bias(&c), bad).all(|(_, c)| c.is_err()));
    }
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    b.current(GROUND, a, Source::Dc(1.));
    let singular = b.build()?;
    for backend in [Backend::Auto, Backend::Sparse] {
        assert!(empty.dc(0., &backend)?.is_empty());
        assert!(singular.dc(0., &backend).is_err());
    }
    Ok(())
}

fn measure(workers: usize) -> Result<([u128; 3], [u64; 2])> {
    let mut times = [0; 3];
    let mut traces = [0; 2];
    for (i, (n, backend)) in [(28, Backend::Auto), (64, Backend::Sparse)]
        .into_iter()
        .enumerate()
    {
        let mut s = ladder(n, backend, workers, SparseLuMode::CrossStageRefactor)?;
        s.advance(8. * H)?;
        let start = Instant::now();
        s.advance(4104. * H)?;
        times[i] = start.elapsed().as_nanos();
        traces[i] = s.trajectory_digest().unwrap();
    }
    let c = devices(workers, 16)?;
    let mut x = bias(&c);
    let start = Instant::now();
    for k in 0..4096 {
        x[0] = 0.5 + k as f64 / 8192.;
        for p in c.mos1_points(&x) {
            black_box(p?);
        }
        for (_, cap) in c.charge_caps(&x, k as f64 * H) {
            black_box(cap?);
        }
        black_box(c.bjt_point(0, &x)?);
        black_box(c.diode_caps(0, &x)?);
    }
    times[2] = start.elapsed().as_nanos();
    Ok((times, traces))
}

fn child(exe: &Path, mode: &str) -> String {
    let out = Command::new(exe)
        .args([
            "--ignored",
            "--exact",
            "paired_release",
            "v0490_circuit_factors_terminal_turbo::paired_release",
            "--nocapture",
            "--test-threads=1",
        ])
        .env("CIRCUIT_SAMPLE", mode)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let text = String::from_utf8(out.stdout).unwrap();
    text.split_once("sample=")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .to_owned()
}

#[test]
#[ignore = "paired release timings"]
fn paired_release() -> Result<()> {
    if let Ok(mode) = std::env::var("CIRCUIT_SAMPLE") {
        if mode == "words" {
            println!("sample={:016x?}", regression()?);
        } else {
            let ([dense, sparse, terminal], [a, b]) = measure(mode.parse().unwrap())?;
            println!("sample={dense} {sparse} {terminal} {a} {b}");
        }
        return Ok(());
    }
    let Some(base) = std::env::var_os("CIRCUIT_BASELINE") else {
        println!("standalone dense/sparse/terminal ns {:?}", measure(1)?.0);
        return Ok(());
    };
    let new = std::env::current_exe().unwrap();
    let pair = [Path::new(&base), new.as_path()];
    assert!(
        child(pair[0], "words") == child(pair[1], "words"),
        "release parity failed"
    );
    let mut reference = None;
    for workers in ["1", "4", "8"] {
        let mut samples = [[[0u128; 5]; 3]; 2];
        for round in 0..5 {
            for i in [round % 2, 1 - round % 2] {
                let result = child(pair[i], workers);
                let mut times = result
                    .split_whitespace()
                    .map(|ns| ns.parse::<u128>().unwrap());
                for case in &mut samples[i] {
                    case[round] = times.next().unwrap();
                }
                let traces = [times.next().unwrap(), times.next().unwrap()];
                assert_eq!(
                    *reference.get_or_insert(traces),
                    traces,
                    "{workers}T round {round}"
                );
            }
        }
        for (i, label) in ["dense", "sparse", "terminal"].into_iter().enumerate() {
            let [a, b] = samples.map(|mut s| {
                s[i].sort_unstable();
                s[i][2] as f64 / 1e6
            });
            println!("{workers}T {label} {a:.6} ms -> {b:.6} ms ({:.3}×)", a / b);
        }
    }
    Ok(())
}
