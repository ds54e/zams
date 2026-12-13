//! Shared by the solver fixture and the CLI's production DSPF reader test.
use zams_solve::{
    linear::Backend,
    profiling::{Stage, StageTimings},
    CircuitBuilder, Config, Method, Mos1, MosType, Node, Result, Simulator, Source, SparseLuMode,
    GROUND,
};

const WIDTH: u32 = 8;
const PITCH: u32 = 64;
// A binary step keeps the requested endpoints exactly on the integration grid.
const STEP: f64 = 1. / (1u64 << 33) as f64;

#[derive(Debug, PartialEq)]
pub struct Mesh {
    pub nodes: u32,
    pub resistors: Vec<(u32, u32, f64)>,
    pub capacitors: Vec<(u32, u32, f64)>,
}

impl Mesh {
    pub fn new(nodes: u32) -> Self {
        assert!(nodes >= 2 * PITCH && nodes.is_multiple_of(PITCH));
        let mut seed = 0x73e5_8a91u32;
        let mut draw = || {
            seed = seed.wrapping_mul(1_664_525).wrapping_add(1_013_904_223);
            seed >> 8
        };
        let mut resistors = Vec::new();
        let mut capacitors = Vec::new();
        for i in 0..nodes {
            let col = i % WIDTH;
            // Introduce nodes in index order along the tracks. Column zero
            // joins all rows, so even a row without extra vias is connected.
            if i > 0 {
                let previous = if col == 0 { i - WIDTH } else { i - 1 };
                resistors.push((previous, i, 4. + f64::from(draw() % 29)));
            }
            if i >= WIDTH && col != 0 && draw() % 5 < 2 {
                resistors.push((i - WIDTH, i, 2. + f64::from(draw() % 17)));
            }
            // Ground is interned after all metal nodes, on the first C card.
            capacitors.push((i, nodes, f64::from(1 + draw() % 4) * 1e-15));
            if i >= WIDTH && col != 0 && draw().is_multiple_of(3) {
                capacitors.push((i - WIDTH - 1, i, f64::from(1 + draw() % 9) * 1e-16));
            }
        }
        Self {
            nodes,
            resistors,
            capacitors,
        }
    }

    pub fn synthetic(&self) -> CircuitBuilder {
        let mut b = CircuitBuilder::new();
        let node = |i: u32| {
            if i == self.nodes {
                GROUND
            } else {
                Node(i as usize)
            }
        };
        for i in 0..self.nodes {
            assert_eq!(b.node(&format!("bus:{i}")), node(i));
        }
        for &(a, d, r) in &self.resistors {
            b.resistor(node(a), node(d), r);
        }
        for &(a, d, c) in &self.capacitors {
            b.capacitor(node(a), node(d), c);
        }
        b
    }

    pub fn qualify(&self, mut b: CircuitBuilder, label: &str, reference: &mut Trace) -> Result<()> {
        let vdd = b.node("vdd");
        let gate = b.node("gate");
        b.voltage(vdd, GROUND, Source::Dc(0.8));
        b.voltage(
            gate,
            GROUND,
            Source::Pwl(vec![(0., 0.65), (4. * STEP, 1.1)]),
        );
        for i in (0..self.nodes).step_by(PITCH as usize) {
            let drain = b.probe_node(&format!("bus:{i}")).unwrap();
            let far = b.probe_node(&format!("bus:{}", i + PITCH - 1)).unwrap();
            b.resistor(vdd, drain, 4_000.);
            b.mos1(Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND));
            b.diode(far, GROUND, 1e-13, 0.026);
        }
        let circuit = b.build()?;
        let n = self.nodes as usize;
        for workers in [1, 4, 8, 20] {
            let config = Config {
                method: Method::BackwardEuler,
                backend: Backend::Sparse,
                sparse_lu_mode: SparseLuMode::FullFactorPerStage,
                osdi_workers: workers,
                initial_step: STEP,
                max_step: STEP,
                adaptive: false,
                ..Config::default()
            };
            let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
            assert_eq!(sim.x.len(), n + 4); // two rails and two source currents
            let (dc_factors, dc_refactors) = sim.circuit.sparse_calls();
            let mut timing = StageTimings::default();
            let dc = sim.x[..n].to_vec();
            let mut previous = Vec::new();
            for step in 0..=4 {
                let time = step as f64 * STEP;
                if step != 0 {
                    timing.measure(|| sim.advance(time))?;
                    let m = sim.stats.last_linear;
                    assert!(!m.sparse_fallback);
                    assert!((3 * n..8 * n).contains(&m.structural_nnz), "{m:?}");
                    assert!((3 * n..32 * n).contains(&m.factor_nnz), "{m:?}");
                }
                assert_eq!(sim.time, time);
                assert_eq!(sim.stats.accepted, step);
                assert_eq!(sim.stats.rejected, 0);
                reference.check(&sim, label, step as usize);

                // The accepted charge derivative is sampled from terminal
                // currents. Independently check backward Euler KCL on the mesh.
                let q = &sim.accepted_charge()[..n];
                for (i, &flow) in sim.accepted_qdot()[..n].iter().enumerate() {
                    let slope = if step == 0 {
                        0.
                    } else {
                        (q[i] - previous[i]) / STEP
                    };
                    assert!(
                        (slope - flow).abs() < 1e-9,
                        "{label} {workers}T step {step} node {i}: {slope} vs {flow} A"
                    );
                }
                if step == 1 {
                    // Reconstruct the first step's capacitor currents from
                    // metal voltages alone, including cross-track couplings.
                    let dv = |i: u32| sim.x[i as usize] - dc[i as usize];
                    let mut currents = vec![0.; n];
                    let mut peak_lateral = 0_f64;
                    for &(a, b, c) in &self.capacitors {
                        let drop = if b == self.nodes {
                            dv(a)
                        } else {
                            dv(a) - dv(b)
                        };
                        let amps = c * drop / STEP;
                        currents[a as usize] += amps;
                        if b != self.nodes {
                            currents[b as usize] -= amps;
                            peak_lateral = peak_lateral.max(amps.abs());
                        }
                    }
                    assert!(peak_lateral > 1e-9, "lateral current {peak_lateral} A");
                    for (i, amps) in currents.into_iter().enumerate() {
                        // Skip the MOS and diode pins, which can store charge.
                        if (1..PITCH - 1).contains(&(i as u32 % PITCH)) {
                            assert!((amps - sim.accepted_qdot()[i]).abs() < 1e-9, "node {i}");
                        }
                    }
                }
                previous.clear();
                previous.extend_from_slice(q);

                // The remote diode must conduct at DC. Removing the clamp
                // raises the bias, while removing the MOS prevents discharge.
                let pitch = PITCH as usize;
                for i in (pitch - 1..n).step_by(pitch) {
                    let v = sim.x[i];
                    if step == 0 {
                        assert!((0.49..0.55).contains(&v), "node {i} diode bias {v}");
                    } else if step == 4 {
                        assert!(v > 0. && v < 0.46, "node {i} remote discharge {v}");
                    }
                }
            }
            let (factors, refactors) = sim.circuit.sparse_calls();
            let factors = factors - dc_factors;
            let refactors = refactors - dc_refactors;
            assert!(factors >= sim.stats.accepted && refactors > 0);
            if n >= 100_000 && !cfg!(debug_assertions) {
                check_throughput(&sim, label, n, factors, refactors, &timing);
            }
        }
        Ok(())
    }
}

// Only keep the serial synthetic trace, including signed zeros. Check each
// accepted point directly so a failure identifies the first differing row.
#[derive(Default)]
pub struct Trace {
    samples: Vec<[Vec<u64>; 3]>,
    hashes: Vec<u64>,
}

impl Trace {
    fn check(&mut self, sim: &Simulator, label: &str, step: usize) {
        let workers = sim.config.osdi_workers;
        let fields = [&sim.x[..], sim.accepted_charge(), sim.accepted_qdot()];
        for (field, values) in fields.iter().enumerate() {
            let name = ["x", "q", "qdot"][field];
            assert_eq!(values.len(), sim.x.len());
            for (i, &x) in values.iter().enumerate() {
                assert!(
                    x.is_finite(),
                    "{label} {workers}T step {step} {name}[{i}]={x}"
                );
                if let Some(expected) = self.samples.get(step) {
                    assert_eq!(
                        expected[field][i],
                        x.to_bits(),
                        "{label} {workers}T step {step} {name}[{i}] (0 ULP required)"
                    );
                }
            }
        }
        if step == self.samples.len() {
            self.samples
                .push(fields.map(|v| v.iter().map(|x| x.to_bits()).collect()));
            self.hashes.push(sim.trajectory_hash);
        } else {
            assert_eq!(sim.trajectory_hash, self.hashes[step]);
        }
    }
}

fn check_throughput(
    sim: &Simulator,
    label: &str,
    n: usize,
    factors: u64,
    refactors: u64,
    timing: &StageTimings,
) {
    // FullFactorPerStage exercises fresh pivot searches as well as updates.
    // Exclusive stage timings charge a numerical repivot to Factor. Each
    // successful Newton iteration performs one factor or update and one RHS.
    let workers = sim.config.osdi_workers;
    let m = sim.stats.last_linear;
    eprintln!(
        "{label} {workers}T nodes={n} nnz={} factor_nnz={} hash={:016x}",
        m.structural_nnz, m.factor_nnz, sim.trajectory_hash
    );
    for (stage, calls, minimum) in [
        (Stage::Factor, factors, 100_000.),
        (Stage::Refactor, refactors, 100_000.),
        (Stage::Solve, factors + refactors, 500_000.),
    ] {
        let seconds = timing.elapsed(stage).as_secs_f64();
        let rate = calls as f64 * n as f64 / seconds;
        eprintln!("  {stage:?} calls={calls} seconds={seconds:.6} nodes/s={rate:.0}");
        assert!(
            rate.is_finite() && rate >= minimum,
            "{label} {workers}T {stage:?} {rate} nodes/s below {minimum}"
        );
    }
}
