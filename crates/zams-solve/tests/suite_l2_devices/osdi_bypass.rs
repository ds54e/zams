use zams_solve::{
    linear::Backend, CircuitBuilder, Config, Method, Result, Simulator, Source, GROUND,
};

#[test]
fn stationary_limiter_bank_replays_accepted_steps_bit_for_bit() -> Result<()> {
    const H: f64 = 1. / 1048576.;
    const V: f64 = 1. / 262144.;
    const COUNT: usize = 1025;
    let mut b = CircuitBuilder::new();
    // SAFETY: this is the repository's replayable limiter fixture.
    unsafe { b.load_osdi_library(crate::mock_mos::compile_mock("limiter"))? };
    b.set_osdi_bypass(true);
    let p = b.node("p");
    for _ in 0..COUNT {
        b.add_osdi_instance("limiter", &[], &[], &[], &[p, GROUND], 27.)?;
    }
    let drive = COUNT as f64 * V;
    b.current(
        GROUND,
        p,
        Source::Pwl(vec![
            (0., drive),
            (2. * H, drive),
            (3. * H, 2. * drive),
            (4. * H, drive),
        ]),
    );
    let circuit = b.build()?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::BackwardEuler,
            backend: Backend::Sparse,
            adaptive: false,
            initial_step: H,
            max_step: H,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, config, vec![], true)?;
        sim.step(8. * H)?;
        let saved = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::new();
            for v in [V, 2. * V, V] {
                sim.step(8. * H)?;
                assert_eq!(sim.voltage(p).to_bits(), v.to_bits());
                bits.push(sim.trajectory_hash);
                bits.extend(
                    sim.x
                        .iter()
                        .chain(sim.accepted_charge())
                        .chain(sim.accepted_qdot())
                        .map(|x| x.to_bits()),
                );
                for i in 0..COUNT {
                    let state = sim.accepted_osdi_states(i).unwrap()[0].to_bits();
                    assert_eq!(state, v.to_bits());
                    bits.push(state);
                }
            }
            Ok(bits)
        };
        let forward = trace(&mut sim)?;
        sim.restore(&saved)?;
        assert_eq!(trace(&mut sim)?, forward);
        Ok(forward)
    };
    let expected = run(1)?;
    for workers in [4, 20] {
        assert_eq!(run(workers)?, expected);
    }
    Ok(())
}
