//! Gate 1 runs the full transient driver, including the nonlinear MOS
//! stamps, variable-step history, endpoint reconstruction and charge update.
use super::*;
use crate::{parse_netlist, Circuit, Config, Method, Simulator};
use std::fmt::Write;
use std::time::{Duration, Instant};

const SIDE: usize = 16;
const PLANE: usize = SIDE * SIDE;
const N: usize = PLANE * 4;
const STOP: f64 = 1e-9;
const GRID: f64 = 1e-12;

// A CMOS inverter drives a distributed via array into a second inverter.
// Stagger the contact stripes on opposite faces so the signal travels
// laterally as well as through the four layers. The repeated geometry
// leaves only a small fraction of interior modes visible to the ports.
fn via_array() -> Result<Circuit> {
    let mut deck = String::from(
        "* CMOS driver, via array and receiver
.model mn nmos level=1 vto=0.45 kp=300u lambda=0.1 cbd=1f
.model mp pmos level=1 vto=-0.45 kp=100u lambda=0.1 cbd=1f
Vdd vdd 0 1.8
Vin in 0 SIN(0.9 0.9 2G 0 0 -90)
Mn1 tx in 0 0 mn w=4u l=0.15u
Mp1 tx in vdd vdd mp w=12u l=0.15u
Mn2 out rx 0 0 mn w=1u l=0.15u
Mp2 out rx vdd vdd mp w=3u l=0.15u
Cgate rx 0 5f
Cload out 0 25f
",
    );
    for i in 0..N {
        let layer = i / PLANE;
        writeln!(deck, "C{i} p{i} 0 {}e-18", 115 + 7 * layer).unwrap();
        for (stride, live, r) in [
            (1, i % SIDE != 0, 620),
            (SIDE, i % PLANE >= SIDE, 830),
            (PLANE, i >= PLANE, 1000 + 43 * layer),
        ] {
            if live {
                writeln!(deck, "R{i}_{stride} p{i} p{} {r}", i - stride).unwrap();
                if stride == 1 {
                    writeln!(deck, "Cc{i} p{i} p{} 0.02f", i - stride).unwrap();
                }
            }
        }
        if i < PLANE && matches!(i % 4, 0 | 3) {
            writeln!(deck, "Rt{i} tx p{i} 1300").unwrap();
        }
        if i >= N - PLANE && matches!(i % 4, 1 | 2) {
            writeln!(deck, "Rr{i} rx p{i} 1700").unwrap();
        }
    }
    parse_netlist(&deck)
}

fn simulator(circuit: Circuit) -> Result<Simulator> {
    let cfg = Config {
        reduced_newton: true,
        method: Method::Gear2,
        initial_step: 2e-12,
        max_step: 8e-12,
        chgtol: Some(5e-17),
        rtol: 2.5e-4,
        ..Default::default()
    };
    Simulator::new(circuit, cfg, vec![], true)
}

struct Run {
    samples: Vec<[f64; 4]>,
    edges: [Vec<f64>; 4],
    wall: Duration,
}

fn simulate(circuit: Circuit, modal: bool) -> Result<Run> {
    let nodes = ["tx", "p568", "rx", "out"].map(|s| circuit.node(s).unwrap());
    let mut sim = simulator(if modal {
        circuit.with_modal_rc(1e11, 1e12, 6, 1e-6)
    } else {
        circuit
    })?;
    let mut samples = vec![nodes.map(|n| sim.x[n.0])];
    let mut edges: [Vec<f64>; 4] = Default::default();
    // Allow each controller its own accepted grid. Charge the symbolic
    // analysis and modal build to the first step, including all retries.
    let start = Instant::now();
    while sim.time < STOP {
        let (step, _) = sim.step(STOP)?;
        while samples.len() as f64 * GRID <= step.end {
            let time = samples.len() as f64 * GRID;
            let u = (time - step.start) / (step.end - step.start);
            samples.push(nodes.map(|n| step.node_at(n, u)));
        }
        // Use the dense 50% VDD roots, independent of the RMSE sample grid.
        for (node, times) in nodes.iter().zip(&mut edges) {
            let mut poly = step.polynomial(*node);
            poly.c -= 0.9;
            for u in poly.roots() {
                if u > 0. {
                    times.push(step.time_at(u));
                }
            }
        }
        if sim.stats.accepted.is_multiple_of(64) {
            let w = sim.circuit.workspace.lock().unwrap();
            let a = w.reduced.as_ref().unwrap().assembler.as_ref().unwrap();
            if modal {
                assert!(a.modal.as_ref().unwrap().audits >= sim.stats.accepted);
            } else {
                assert!(a.stats().endpoint_expansions >= sim.stats.accepted);
            }
        }
    }
    let wall = start.elapsed();
    let w = sim.circuit.workspace.lock().unwrap();
    let plan = w.reduced.as_ref().unwrap();
    let a = plan.assembler.as_ref().unwrap();
    assert_eq!(plan.interior.len(), N);
    assert_eq!(w.timing.condense_fallbacks, 0);
    assert!(sim.stats.accepted >= 64);
    assert_eq!(samples.len(), 1001);
    assert_eq!(modal, a.modal.is_some());
    let stats = a.stats();
    eprintln!(
        "modal={modal} wall={wall:?} accepted={} rejected={} exact builds={}",
        sim.stats.accepted, sim.stats.rejected, stats.cache_misses
    );
    if let Some(m) = &a.modal {
        let q = m.model.mode_count();
        eprintln!(
            "q={q} audits={} max eta={:e} max theta={:e} declined={}",
            m.audits, m.worst_eta, m.worst_theta, m.declined
        );
        assert!(q > 0 && q < N);
        assert!(m.audits >= sim.stats.accepted);
        assert!(m.worst_eta <= RESIDUAL_TAU);
        assert!(m.worst_theta <= m.tolerance);
        assert_eq!(m.declined, 0);
        assert_eq!(stats.cache_misses, 0);
    } else {
        assert!(stats.cache_misses > 0);
        assert!(stats.endpoint_expansions >= sim.stats.accepted);
    }
    Ok(Run {
        samples,
        edges,
        wall,
    })
}

#[test]
fn gate_one_modal_cmos_transient() -> Result<()> {
    let c = via_array()?;
    let exact = simulate(c.worker_clone()?, false)?;
    let modal = simulate(c, true)?;
    let mut worst = 0_f64;
    let mut edge = 0_f64;
    for i in 0..4 {
        let mse = exact
            .samples
            .iter()
            .zip(&modal.samples)
            .map(|(x, y)| (x[i] - y[i]).powi(2))
            .sum::<f64>()
            / exact.samples.len() as f64;
        assert!(mse.sqrt() < 0.05e-3);
        worst = worst.max(mse.sqrt());
        assert_eq!(exact.edges[i].len(), 4);
        assert_eq!(modal.edges[i].len(), 4);
        for (x, y) in exact.edges[i].iter().zip(&modal.edges[i]) {
            assert!((x - y).abs() < 0.1e-12);
            edge = edge.max((x - y).abs());
        }
    }
    // Report wall time, never make CI depend on machine load.
    eprintln!("CMOS via array n={N} 1T exact={:?} modal={:?} speedup={:.2}x max RMSE={:e} mV max edge={:e} ps",
        exact.wall, modal.wall, exact.wall.as_secs_f64() / modal.wall.as_secs_f64(), worst * 1e3, edge * 1e12);
    Ok(())
}

#[test]
fn gate_one_failed_certificate_uses_exact_schur() -> Result<()> {
    let c = via_array()?;
    let mut exact = simulator(c.worker_clone()?)?;
    // One shift leaves too much omitted mass at the actual Gear coefficients.
    let mut low = simulator(c.with_modal_rc(1e11, 1e12, 1, 1e-6))?;
    for _ in 0..64 {
        exact.step(STOP)?;
        low.step(STOP)?;
        assert_eq!(exact.trajectory_hash, low.trajectory_hash);
    }
    let w = low.circuit.workspace.lock().unwrap();
    let a = w.reduced.as_ref().unwrap().assembler.as_ref().unwrap();
    let m = a.modal.as_ref().unwrap();
    assert_eq!(m.audits, 0);
    assert!(m.declined >= 64);
    assert_eq!(m.declined, a.stats().rhs_reductions);
    assert!(a.stats().endpoint_expansions >= 64);
    assert_eq!(w.timing.condense_fallbacks, 0);
    Ok(())
}

#[test]
fn gate_one_omitted_history_retries_the_whole_stage() -> Result<()> {
    // At k0 even a zero-mode projection has the right port admittance,
    // but cannot reproduce the interior charge of the initial DC bias.
    let c = parse_netlist("Vin in 0 1\nR1 in x 1\nR2 x y 2\nC1 x 0 1\nC2 y 0 1")?;
    let run = |c: Circuit| -> Result<_> {
        let cfg = Config {
            reduced_newton: true,
            method: Method::Gear2,
            adaptive: false,
            initial_step: 1.,
            max_step: 1.,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        sim.step(1.)?;
        sim.step(2.)?;
        let w = sim.circuit.workspace.lock().unwrap();
        let a = w.reduced.as_ref().unwrap().assembler.as_ref().unwrap();
        assert!(a.modal.is_none());
        assert_eq!(a.stats().endpoint_expansions, 2);
        Ok((
            sim.trajectory_hash,
            w.reduced_recovery.exact_retry_succeeded,
        ))
    };
    let (reference, retries) = run(c.worker_clone()?)?;
    assert_eq!(retries, 0);
    assert_eq!(run(c.with_modal_rc(1., 10., 1, 1e-6))?, (reference, 1));
    Ok(())
}
