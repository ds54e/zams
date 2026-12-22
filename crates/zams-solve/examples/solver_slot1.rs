// SPDX-License-Identifier: Apache-2.0
//! Cold-process benchmark. Arguments: method, workers, steps, optional binary trace.
use std::time::Instant;
use zams_solve::{
    linear::Backend, CircuitBuilder, Config, Method, Result, Simulator, Source, GROUND,
};

fn main() -> Result<()> {
    let mut args = std::env::args().skip(1);
    let name = args.next().unwrap();
    let method = match name.as_str() {
        "be" | "adaptive-be" => Method::BackwardEuler,
        "gear" => Method::Gear2,
        "trap" => Method::SpiceTrap,
        "trbdf2" => Method::TrBdf2,
        _ => panic!("unknown method"),
    };
    let workers = args.next().unwrap().parse().unwrap();
    let steps: usize = args.next().unwrap().parse().unwrap();
    let output = args.next();
    let mut trace = Vec::new();
    let start = Instant::now();
    const SIDE: usize = 100;
    const H: f64 = 1. / (1_u64 << 42) as f64;
    let mut builder = CircuitBuilder::new();
    let nodes: Vec<_> = (0..SIDE * SIDE).map(|_| builder.private_node()).collect();
    for (i, &p) in nodes.iter().enumerate() {
        builder.capacitor(p, GROUND, 2e-12);
        builder.resistor(p, GROUND, 1e5);
        for stride in [1, SIDE] {
            if i >= stride && (stride != 1 || !i.is_multiple_of(SIDE)) {
                builder.resistor(p, nodes[i - stride], 100.);
                builder.capacitor(p, nodes[i - stride], 2e-13);
            }
        }
        if i.is_multiple_of(251) {
            builder.current(GROUND, p, Source::Pwl(vec![(0., 0.), (1024. * H, 1e-4)]));
        }
    }
    let cfg = Config {
        backend: Backend::Sparse,
        method,
        osdi_workers: workers,
        initial_step: H,
        max_step: H,
        adaptive: name == "adaptive-be",
        ..Default::default()
    };
    let mut sim = Simulator::new(builder.build()?, cfg, vec![], false)?;
    let tran = Instant::now();
    for _ in 0..steps {
        let step = sim.step(steps as f64 * H)?.0;
        if output.is_some() {
            for x in [step.start, step.middle, step.end]
                .iter()
                .chain(step.first.iter())
                .chain(&step.stage)
                .chain(step.last.iter())
            {
                trace.extend(x.to_bits().to_le_bytes());
            }
        }
    }
    let elapsed = tran.elapsed();
    let total = start.elapsed();
    let (f, r) = sim.circuit.sparse_calls();
    println!(
        "{} {} {} {} {} {} {} {} {} {} {}",
        name,
        workers,
        steps,
        sim.time / H,
        sim.stats.rejected,
        f,
        r,
        sim.trajectory_hash,
        elapsed.as_nanos(),
        total.as_nanos(),
        sim.x[0]
    );
    if let Some(path) = output {
        std::fs::write(path, trace).unwrap();
    }
    Ok(())
}
