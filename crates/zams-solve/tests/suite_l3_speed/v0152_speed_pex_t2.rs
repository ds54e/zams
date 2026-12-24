//! Block Newton work and bitwise oracles on feed-forward MOS1 networks.
use std::time::{Duration, Instant};
use zams_solve::{
    linear::Backend, parse_netlist, Circuit, CircuitBuilder, DeviceEval, EvalFlags, EvalPoint,
    LocalStamp, Mos1, MosType, Node, Result, Source, GROUND,
};

struct Run {
    x: Vec<f64>,
    elapsed: Duration,
    evaluations: usize,
    blocks: usize,
    iterations: usize,
}

fn solve(c: &mut Circuit, local: bool, workers: usize) -> Result<Run> {
    c.set_dc_block_local(local);
    c.set_osdi_workers(workers);
    let start = Instant::now();
    let x = c.dc(0., &Backend::Auto)?;
    let elapsed = start.elapsed();
    let stats = c.dc_stats();
    eprintln!(
        "local={local} workers={workers} n={} elapsed={elapsed:?} SCC evals={} local blocks={} iterations={} stage={}",
        x.len(), stats.scc_device_evals, stats.scc_local_blocks, stats.iterations, stats.stage
    );
    assert!(stats.scc_device_evals > 0, "SCC solve was bypassed");
    assert_eq!(stats.stage, 0);
    Ok(Run {
        x,
        elapsed,
        evaluations: stats.scc_device_evals,
        blocks: stats.scc_local_blocks,
        iterations: stats.iterations,
    })
}

fn identical(a: &Run, b: &Run) {
    assert_eq!(a.x.len(), b.x.len());
    assert_eq!(a.iterations, b.iterations);
    for (row, (&x, &y)) in a.x.iter().zip(&b.x).enumerate() {
        assert!(
            x.is_finite() && (x - y).abs() <= 1e-12,
            "row {row}: {x} vs {y}"
        );
        assert_eq!(x.to_bits(), y.to_bits(), "row {row}: {x} vs {y}");
    }
}

fn compare(mut c: Circuit, eligible: bool) -> Result<Run> {
    // Give each run independent LU and Newton storage.
    let full = solve(&mut c.worker_clone()?, false, 1)?;
    let local = solve(&mut c.worker_clone()?, true, 1)?;
    let parallel = solve(&mut c, true, 4)?;
    assert_eq!(full.blocks, 0);
    assert_eq!(local.blocks > 1, eligible);
    assert_eq!(parallel.blocks, local.blocks);
    assert_eq!(parallel.evaluations, local.evaluations);
    identical(&full, &local);
    identical(&local, &parallel);
    eprintln!(
        "full/local {:.2}x, maximum difference 0 V, 0 ULP",
        full.elapsed.as_secs_f64() / local.elapsed.as_secs_f64()
    );
    Ok(local)
}

fn chain(stages: usize, segments: usize) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let vdd = b.node("vdd");
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    let mut gate = b.node("in");
    b.voltage(gate, GROUND, Source::Dc(0.1));
    for _ in 0..stages {
        let drain = b.private_node();
        b.mos1(Mos1::new(MosType::Pmos, drain, gate, vdd, vdd));
        b.mos1(Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND));
        gate = drain;
        for _ in 0..segments {
            let next = b.private_node();
            b.resistor(gate, next, 20.);
            b.capacitor(next, GROUND, 1e-15);
            gate = next;
        }
    }
    b.build()
}

// Unsigned shift/add array. Each cell has two NANDs for the partial
// product and nine for the full adder, with shared carry and XOR terms.
fn multiplier(bits: usize, segments: usize) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let vdd = b.node("vdd");
    b.voltage(vdd, GROUND, Source::Dc(1.2));
    let mut input = |pattern: usize| {
        (0..bits)
            .map(|i| {
                let node = b.private_node();
                b.voltage(
                    node,
                    GROUND,
                    Source::Dc(if pattern & (1 << i) != 0 { 1.2 } else { 0. }),
                );
                node
            })
            .collect::<Vec<_>>()
    };
    let a = input(0xa6ad);
    let y = input(0xd35b);
    let mut nand = |p, q| {
        let out = b.private_node();
        let mid = b.private_node();
        for gate in [p, q] {
            b.mos1(Mos1::new(MosType::Pmos, out, gate, vdd, vdd));
        }
        b.mos1(Mos1::new(MosType::Nmos, out, p, mid, GROUND));
        b.mos1(Mos1::new(MosType::Nmos, mid, q, GROUND, GROUND));
        let mut wire = out;
        for _ in 0..segments {
            let next = b.private_node();
            b.resistor(wire, next, 20.);
            b.capacitor(next, GROUND, 1e-15);
            wire = next;
        }
        wire
    };
    let mut sum = vec![GROUND; 2 * bits];
    for (j, yj) in y.into_iter().enumerate() {
        let mut carry = GROUND;
        for (i, &ai) in a.iter().enumerate() {
            let n = nand(ai, yj);
            let p = nand(n, n);
            let q = sum[i + j];
            let u = nand(p, q);
            let v = nand(p, u);
            let w = nand(q, u);
            let xor = nand(v, w);
            let z = nand(xor, carry);
            let l = nand(xor, z);
            let r = nand(carry, z);
            sum[i + j] = nand(l, r);
            carry = nand(u, z);
        }
        sum[bits + j] = carry;
    }
    b.build()
}

#[test]
fn rc_chain_bitwise_and_linear_work() -> Result<()> {
    let small = compare(chain(8, 50)?, true)?;
    let large = compare(chain(40, 50)?, true)?;
    assert!(large.x.len() >= 2000);
    assert!(large.evaluations > small.evaluations);
    assert!(large.evaluations <= 6 * small.evaluations);
    compare(chain(256, 7)?, true)?;
    Ok(())
}

#[test]
fn nand_multiplier_bitwise_and_work() -> Result<()> {
    let run = compare(multiplier(6, 0)?, true)?;
    assert!(run.blocks > 300);
    Ok(())
}

#[test]
fn mixed_devices_and_branch_controls() -> Result<()> {
    let c = parse_netlist(
        "* mixed DC controls
Vdd vdd 0 1.2
Vb base 0 0.58
Q1 collector base 0 np
.model np npn(is=1e-15 bf=110)
Rc vdd collector 1k
D1 base 0 dm
.model dm d(is=1e-14 cjo=1p)
M1 drain collector 0 0 mn w=2u l=1u
.model mn nmos(level=1 vto=0.4 kp=100u)
R1 vdd drain 2k
C1 drain 0 1p
E1 ev 0 drain 0 0.5
G1 gv 0 ev 0 0.001
Rg gv 0 1k
F1 fi 0 Vb 2
Rf fi 0 1k
H1 hi 0 Vdd 100
L1 hi load 1u
Rl load 0 1k
I1 0 load 10u",
    )?;
    compare(c, true)?;
    Ok(())
}

struct Square([Node; 3]);
impl DeviceEval for Square {
    fn behavioral_source(&self) -> Option<&str> {
        Some("B1 out 0 V=V(in)^2")
    }
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        row < 2 && col == 2
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[0] = p.x[2] * p.x[2];
        s.f[1] = -s.f[0];
        s.jf[2] = 2. * p.x[2];
        s.jf[5] = -s.jf[2];
        EvalFlags::default()
    }
}

#[test]
fn behavioral_probe_uses_full_netlist() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let input = b.node("in");
    let out = b.node("out");
    b.voltage(input, GROUND, Source::Dc(0.5));
    let branch = b.dependent_voltage("b1", out, GROUND)?;
    b.device(Box::new(Square([GROUND, branch, input])));
    b.resistor(out, GROUND, 100.);
    let run = compare(b.build()?, false)?;
    assert_eq!(run.x[out.0], 0.25);
    Ok(())
}

#[test]
#[ignore = "release wall-clock benchmark including the quadratic reference"]
fn large_multiplier_timings() -> Result<()> {
    compare(multiplier(8, 8)?, true)?;
    compare(multiplier(16, 0)?, true)?;
    Ok(())
}

#[test]
#[ignore = "large RC chain including the quadratic reference"]
fn large_chain_timings() -> Result<()> {
    compare(chain(800, 255)?, true)?;
    Ok(())
}

#[test]
fn hostile_start_overflow_in_downstream_row_matches_full_assembly() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let control = b.node("control");
    let out = b.node("out");
    b.resistor(a, GROUND, 1.);
    b.resistor(control, GROUND, 1.);
    b.vccs(out, GROUND, a, control, 1e308);
    b.resistor(out, GROUND, 1.);
    b.diode(out, GROUND, 1e-14, 0.026);
    let mut c = b.build()?;
    // The initial differential voltage is zero. Solving either input first
    // overflows the controlled current only in the downstream output row.
    let mut guess = c.initial();
    guess[a.0] = 4.;
    guess[control.0] = 4.;
    c.set_dc_block_local(false);
    let full = c.dc_op(0., &guess, &Backend::Auto)?;
    let reference = c.dc_stats();
    c.set_dc_block_local(true);
    let local = c.dc_op(0., &guess, &Backend::Auto)?;
    let stats = c.dc_stats();
    assert_eq!(reference.scc_local_blocks, 0);
    assert_eq!(stats.scc_local_blocks, 1);
    assert_eq!(stats.iterations, reference.iterations);
    assert_eq!(stats.stage, reference.stage);
    assert_eq!(stats.portfolio_index, reference.portfolio_index);
    assert_eq!(full.len(), local.len());
    for (x, y) in full.into_iter().zip(local) {
        assert_eq!(x.to_bits(), y.to_bits());
    }
    Ok(())
}
