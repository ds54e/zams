use zams_solve::{
    api::Coupling, Circuit, CircuitBuilder, Config, Logic, Result, Simulator, SsL2e, GROUND,
};

fn circuit(starts: impl IntoIterator<Item = f64>) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    b.resistor(pad, GROUND, 1e3);
    for start in starts {
        let mut d = SsL2e::new(GROUND, pad, GROUND, 1e3, Coupling::Pin4);
        d.transition = 2.;
        d.drive(start, Logic::Low, 6, 6);
        b.l2e(d);
    }
    b.build()
}

fn schedule(c: &Circuit) -> Vec<u64> {
    let mut result = Vec::new();
    let mut t = f64::NEG_INFINITY;
    while let Some(next) = c.next_break(t) {
        assert!(next > t);
        result.push(next.to_bits());
        t = next;
    }
    result
}

#[test]
fn interrupted_and_coincident_ramps_restore_across_snapshots_and_workers() -> Result<()> {
    let mut sim = Simulator::new(circuit([1., 1., 4.])?, Config::default(), vec![], true)?;
    sim.circuit.driver_mut(2).drive(5., Logic::High, 6, 6);
    let saved = schedule(&sim.circuit);
    assert_eq!(saved, [1., 3., 5., 7.].map(f64::to_bits));
    let mark = sim.snapshot()?;
    let checkpoint = sim.checkpoint(&[])?;

    // Cancelling one ramp must leave its coincident neighbour present.
    sim.circuit.driver_mut(0).drive(2., Logic::High, 6, 6);
    assert_eq!(sim.circuit.next_break(2.), Some(3.));
    sim.circuit.driver_mut(1).drive(2., Logic::High, 6, 6);
    assert_eq!(schedule(&sim.circuit), [2., 4., 5., 7.].map(f64::to_bits));
    let worker = sim.worker_clone(&checkpoint)?;
    assert_eq!(schedule(&worker.circuit), saved);
    sim.resume(&checkpoint)?;
    assert_eq!(schedule(&sim.circuit), saved);

    sim.circuit.driver_mut(1).transition = 0.;
    sim.circuit.driver_mut(0).transition = 0.;
    assert_eq!(sim.circuit.next_break(1.), Some(5.));
    sim.restore(&mark)?;
    assert_eq!(schedule(&sim.circuit), saved);
    Ok(())
}

#[test]
fn out_of_order_queries_match_driver_scan_through_edits() -> Result<()> {
    const N: usize = 127;
    let mut c = circuit((0..N).map(|i| i as f64))?;
    // Reproducible churn interleaves arbitrary successor queries, tied times,
    // adjacent floats and direct edits to the public transition duration.
    let mut state = 37_u32;
    let mut draw = || {
        state = state.wrapping_mul(1664525).wrapping_add(1013904223);
        state
    };
    for _ in 0..1500 {
        let i = draw() as usize % N;
        let t = (draw() % 64) as f64;
        let start = match draw() % 8 {
            0 => -0.,
            1 => t.next_up(),
            _ => t,
        };
        let d = c.driver_mut(i);
        d.drive(start, Logic::High, 6, 6);
        d.transition = match draw() % 8 {
            0 => f64::INFINITY,
            1 => f64::NAN,
            n => (n - 2) as f64,
        };
        for q in [
            f64::NEG_INFINITY,
            -0.,
            start.next_down(),
            start,
            (draw() % 160) as f64,
            f64::NAN,
        ] {
            let scan = (0..N)
                .flat_map(|j| c.driver(j).breakpoints())
                .filter(|&v| v > q)
                .min_by(f64::total_cmp);
            assert_eq!(c.next_break(q).map(f64::to_bits), scan.map(f64::to_bits));
        }
    }
    Ok(())
}
