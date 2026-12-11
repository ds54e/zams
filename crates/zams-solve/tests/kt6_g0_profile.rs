#[path = "support/archived_deck.rs"]
mod archived_deck;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;
#[path = "support/psp_chain.rs"]
mod psp_chain;
use psp_chain::chain;
use std::time::{Duration, Instant};
use zams_solve::{
    profiling::{Stage, StageTimings},
    voltage, Method, Node, Simulator, SpiceDeck,
};

fn profile(deck: &SpiceDeck, mos_count: usize, method: Method, stop: f64) -> Duration {
    let mut config = deck.transient_config().unwrap();
    config.method = method;
    config.osdi_workers = 1;
    let build_start = Instant::now();
    let circuit = unsafe { deck.build_circuit() }.unwrap();
    println!("{mos_count} MOS circuit build {:?}", build_start.elapsed());
    let terminals: Vec<[Node; 4]> = deck
        .elements()
        .iter()
        .filter(|e| matches!(e.kind, 'n' | 'm'))
        .map(|mos| {
            mos.nodes
                .iter()
                .map(|name| circuit.node(name).unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect();
    assert_eq!(terminals.len(), mos_count);
    let dc_start = Instant::now();
    let mut sim = Simulator::new(circuit, config, vec![], true).unwrap();
    println!(
        "{mos_count} MOS simulator initialization with DC {:?}",
        dc_start.elapsed()
    );
    let mut timings = StageTimings::default();
    let mut wall = Duration::ZERO;
    let mut active = [0_u64; 2];
    while sim.time < stop {
        let start = Instant::now();
        let (step, _) = timings.measure(|| sim.step(stop)).unwrap();
        wall += start.elapsed();
        if mos_count == 1000 {
            for pins in &terminals {
                let delta = pins
                    .iter()
                    .map(|&pin| (voltage(&step.last, pin) - voltage(&step.first, pin)).abs())
                    .fold(0_f64, f64::max);
                active[0] += u64::from(delta > 1e-3);
                active[1] += u64::from(delta > 1e-5);
            }
        }
    }
    let mut accounted = Duration::ZERO;
    println!("{mos_count} MOS {method:?} 1T window={:.3} ns accepted={} rejected={} transient_wall={:.9} s",
        stop * 1e9, sim.stats.accepted, sim.stats.rejected, wall.as_secs_f64());
    for stage in [
        Stage::Eval,
        Stage::Scatter,
        Stage::Assembly,
        Stage::Factor,
        Stage::Refactor,
        Stage::Solve,
        Stage::Lte,
        Stage::Other,
    ] {
        let elapsed = timings.elapsed(stage);
        // The DC solve can leave valid pivots for the whole transient.
        if !matches!(stage, Stage::Factor | Stage::Refactor) {
            assert!(!elapsed.is_zero(), "{stage:?} was never measured");
        }
        println!(
            "  {stage:?} {:.9} s ({:.4}%)",
            elapsed.as_secs_f64(),
            100. * elapsed.div_duration_f64(wall)
        );
        accounted += elapsed;
    }
    assert!(timings.elapsed(Stage::Factor) + timings.elapsed(Stage::Refactor) > Duration::ZERO);
    let gap = wall.abs_diff(accounted).div_duration_f64(wall);
    println!("  closure error {:.6}%", 100. * gap);
    assert!(gap <= 0.05);
    if mos_count == 1000 {
        let observations = sim.stats.accepted * mos_count as u64;
        for (threshold, count) in ["1 mV", "10 uV"].into_iter().zip(active) {
            println!(
                "  alpha(>{threshold}) = {count}/{observations} = {:.9}",
                count as f64 / observations as f64
            );
        }
    }
    wall
}

#[test]
#[ignore = "requires third_party/osdi toolchain"]
fn kt6_g0_profile() {
    let small = chain(500);
    let small_trap = profile(&small, 1000, Method::SpiceTrap, 45e-9);
    profile(&small, 1000, Method::TrBdf2, 5e-9);
    profile(&chain(5000), 10000, Method::SpiceTrap, 1e-9);
    profile(&chain(10000), 20000, Method::SpiceTrap, 1e-9);
    assert!(
        small_trap < Duration::from_secs(45),
        "1k SpiceTrap took {small_trap:?}"
    );
}
