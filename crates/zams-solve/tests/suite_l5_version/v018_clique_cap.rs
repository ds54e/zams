//! Gate G7. Bound passive Schur fill per connected interior.
use zams_solve::{
    linear::Backend, parse_netlist, Config, Method, ReducedPreset, Result, Simulator,
};

fn simulator(deck: &str, ax: bool, workers: usize, h: f64) -> Result<Simulator> {
    let mut circuit = parse_netlist(deck)?;
    if ax {
        circuit.set_reduced_preset(Some(ReducedPreset::Ax));
    }
    Simulator::new(
        circuit,
        Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            initial_step: h,
            max_step: h,
            adaptive: false,
            osdi_workers: workers,
            reduced_newton: ax,
            reduced_step_control: ax,
            step_ladder: ax,
            chord_depth: if ax { 3 } else { 1 },
            ..Config::default()
        },
        vec![],
        true,
    )
}

#[test]
fn pex_baselines() -> Result<()> {
    // b5910187, fixed print steps. The digest includes the accepted time
    // and every MNA value, including unprobed interior rows, as raw bits.
    for (deck, h, stop, rows, hash) in [
        (
            include_str!("../../../../tests/real_circuits/pex_chain/circuit.sp"),
            5e-12,
            5e-9,
            3,
            0x8527_e7c4_c97f_3a36,
        ),
        (
            include_str!("../../../../tests/real_circuits/pex_hold/circuit.sp"),
            1e-11,
            16e-9,
            0,
            0xf27d_eafb_e698_a2aa,
        ),
        (
            include_str!("../../../../tests/real_circuits/pex_dac/circuit.sp"),
            5e-11,
            62e-9,
            4,
            0xcea9_6b86_c74f_9f32,
        ),
    ] {
        let (_, body) = deck.split_once('\n').unwrap();
        let (body, _) = body.split_once(".tran").unwrap();
        let mut sim = simulator(body, true, 1, h)?;
        sim.advance(stop)?;
        assert_eq!(sim.circuit.newton_timing().condensed_rows, rows);
        assert_eq!(
            sim.trajectory_hash,
            hash,
            "{}",
            deck.lines().next().unwrap()
        );
    }
    Ok(())
}

// A driven drain is itself one of the taps. All nets share that terminal,
// but their interiors are disjoint. Both R and C touch each drain.
fn fanout(nets: &[usize]) -> String {
    use std::fmt::Write;
    let mut deck = String::from(
        "* RC trunks with active taps\n.model nch nmos level=1 vto=0.48 kp=160u lambda=0.08\n\
         Vg gate 0 0.8\nVdd dd 0 PWL(0 1.2 1n 1.8)\n",
    );
    for (net, &taps) in nets.iter().enumerate() {
        for i in 0..taps {
            let tap = if i == 0 {
                "dd".into()
            } else {
                format!("d{net}_{i}")
            };
            let id = format!("{net}_{i}");
            writeln!(deck, "M{id} {tap} gate 0 0 nch w=1u l=1u").unwrap();
            writeln!(deck, "Rt{id} x{id} {tap} 10\nCt{id} x{id} {tap} 1f").unwrap();
            writeln!(deck, "C{id} x{id} 0 10f").unwrap();
            if i > 0 {
                writeln!(deck, "R{id} x{id} x{net}_{} 0.05", i - 1).unwrap();
            }
        }
    }
    deck
}

#[test]
fn at_cap() -> Result<()> {
    let mut sim = simulator(&fanout(&[256]), true, 1, 1e-10)?;
    sim.advance(2e-10)?;
    assert_eq!(sim.circuit.newton_timing().condensed_rows, 256);
    assert_eq!(sim.stats.last_linear.structural_nnz, 66_053);
    assert_eq!(sim.trajectory_hash, 0x7f33_713a_f772_c0df); // b5910187
    Ok(())
}

#[test]
fn high_fanout_matches_cx_bitwise() -> Result<()> {
    for taps in [257, 512, 1024] {
        let deck = fanout(&[taps]);
        let mut reference = None;
        for ax in [false, true] {
            for workers in [1, 4, 8] {
                let mut sim = simulator(&deck, ax, workers, 1e-10)?;
                let far = sim.circuit.node(&format!("d0_{}", taps - 1)).unwrap();
                let dc = sim.voltage(far);
                sim.advance(4e-10)?;
                assert!(sim.voltage(far) > dc);
                let timing = sim.circuit.newton_timing();
                assert_eq!(timing.condensed_rows, 0);
                assert_eq!(timing.condense_fallbacks, 0);
                let nnz = sim.stats.last_linear.structural_nnz;
                assert!(
                    (taps..=9 * taps).contains(&nnz),
                    "{taps} taps, {nnz} entries"
                );
                assert_eq!(
                    *reference.get_or_insert(sim.trajectory_hash),
                    sim.trajectory_hash,
                    "{taps} taps, ax={ax}, {workers}T"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn mixed_nets_keep_signal_reduction() -> Result<()> {
    let mut sim = simulator(&fanout(&[16, 512, 16]), true, 4, 1e-10)?;
    sim.advance(2e-10)?;
    let timing = sim.circuit.newton_timing();
    assert_eq!(timing.condensed_rows, 2 * 16);
    assert_eq!(timing.condense_fallbacks, 0);
    let nnz = sim.stats.last_linear.structural_nnz;
    assert!(
        (512..=9 * 512 + 2 * 16 * 16).contains(&nnz),
        "{nnz} entries"
    );
    Ok(())
}

#[test]
fn shared_terminal_does_not_join_interiors_but_a_capacitor_does() -> Result<()> {
    let mut deck = fanout(&[256, 256]);
    // The total exceeds 256², but both components individually fit.
    let mut separate = simulator(&deck, true, 1, 1e-10)?;
    separate.advance(2e-10)?;
    assert_eq!(separate.circuit.newton_timing().condensed_rows, 512);

    deck.push_str("Cbridge x0_255 x1_255 1f\n");
    let mut joined = simulator(&deck, true, 1, 1e-10)?;
    joined.advance(2e-10)?;
    assert_eq!(joined.circuit.newton_timing().condensed_rows, 0);
    assert!(joined.stats.last_linear.structural_nnz <= 9 * 512);
    Ok(())
}
