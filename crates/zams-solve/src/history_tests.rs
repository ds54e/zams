use super::*;
use crate::{CircuitBuilder, NonlinearCapacitor, GROUND};

const METHODS: [Method; 5] = [
    Method::BackwardEuler,
    Method::Trapezoidal,
    Method::TrBdf2,
    Method::SpiceTrap,
    Method::Gear2,
];

// REBASELINE-2 with canonical MNA ordering and deterministic step control.
// Digests follow METHODS order and cover every accepted LTE.
fn check_transient(c: Circuit, dc: bool, stop: f64, baseline: [u64; 5]) -> Result<()> {
    for (method, expected) in METHODS.into_iter().zip(baseline) {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                initial_step: stop / 64.,
                max_step: stop / 32.,
                rtol: 1e-3,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], dc)?;
            let mut trace = Vec::new();
            while sim.time < stop {
                let (s, _) = sim.step(stop)?;
                assert!(s.end - s.start <= sim.config.max_step, "{method:?}");
                trace.extend([
                    s.method as u64,
                    s.start.to_bits(),
                    s.middle.to_bits(),
                    s.end.to_bits(),
                    sim.scratch.accepted_lte.to_bits(),
                    sim.controller.next_h.to_bits(),
                    sim.stats.rejected,
                    sim.stats.lte_rejected,
                ]);
                for field in [
                    &s.first[..],
                    &s.stage,
                    &s.last,
                    &sim.x,
                    &sim.accepted.q,
                    &sim.accepted.qdot,
                ] {
                    trace.extend(field.iter().map(|v| v.to_bits()));
                }
            }
            Ok(trace)
        };
        let trace = run(1)?;
        for workers in [4, 8, 20] {
            assert_eq!(trace, run(workers)?, "{method:?} with {workers} workers");
        }
        let digest = trace
            .iter()
            .fold(FNV_OFFSET, |h, w| fnv1a(h, &w.to_le_bytes()));
        #[cfg(all(target_os = "linux", target_env = "gnu"))]
        assert_eq!(digest, expected, "{method:?}");
        #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
        let _ = (digest, expected);
    }
    Ok(())
}

fn oscillator() -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.inductor(out, GROUND, 1.);
    b.nonlinear_capacitor(NonlinearCapacitor::new(out, GROUND, 1., 0.1));
    b.ic(out, 0.8);
    b.build()
}

#[test]
fn nonlinear_lc_history_matches_bit_for_bit() -> Result<()> {
    check_transient(
        oscillator()?,
        false,
        8.,
        [
            0x099e45d613da050a,
            0x25672d1f47222eb1,
            0x75a196b9144b772e,
            0x4564be605cbfa082,
            0x6f1dc911e2b68635,
        ],
    )
}

#[test]
fn switched_rc_history_matches_bit_for_bit() -> Result<()> {
    let c = crate::parse_netlist(
        "Vctl ctl 0 PWL(0 0 2n 1 4n 0 6n 1 8n 0)
Vdd dd 0 1
R1 dd cap 1k
C1 cap 0 1p
S1 cap 0 ctl 0 500 1meg 0.5 0.05",
    )?;
    check_transient(
        c,
        true,
        8e-9,
        [
            0x6798ae97ba756ba1,
            0x849249f66e9f3482,
            0xe9bc219425e63c4f,
            0x25a27f60f0dafd13,
            0x224c07e0f983f089,
        ],
    )
}

#[test]
fn accepted_history_rotates_without_reallocating() -> Result<()> {
    for method in METHODS {
        let h = 1. / 1024.;
        let config = Config {
            method,
            initial_step: h,
            max_step: h,
            ..Default::default()
        };
        let mut sim = Simulator::new(oscillator()?, config, vec![], false)?;
        let mut charges = Vec::new();
        let mut rates = Vec::new();
        let mut endpoints = Vec::new();
        for _ in 0..16 {
            sim.step(1.)?;
            charges.push(sim.accepted.q.as_ptr());
            rates.push(sim.accepted.qdot.as_ptr());
            let endpoint = &sim.scratch.endpoint;
            endpoints.push((endpoint.charge.as_ptr(), endpoint.flow.as_ptr()));
        }
        let period = match method {
            Method::Gear2 | Method::SpiceTrap => 4,
            Method::TrBdf2 => 3, // nonlinear predictor
            _ => 2,
        };
        assert_eq!(charges[..16 - period], charges[period..], "{method:?}");
        assert_eq!(rates[..14], rates[2..], "{method:?}");
        assert_eq!(endpoints[..14], endpoints[2..], "{method:?}");
    }
    Ok(())
}

#[test]
fn snapshot_pins_the_full_gear_stencil_across_wraps() -> Result<()> {
    let config = Config {
        method: Method::Gear2,
        initial_step: 0.01,
        max_step: 0.05,
        ..Default::default()
    };
    let mut sim = Simulator::new(oscillator()?, config, vec![], false)?;
    sim.advance(0.5)?;
    let mark = sim.snapshot()?;
    assert_eq!(mark.controller.charge_history.len(), 2);
    let run = |sim: &mut Simulator| -> Result<_> {
        let mut trace = Vec::new();
        for _ in 0..16 {
            sim.step(2.)?;
            trace.push((sim.trajectory_hash, sim.scratch.accepted_lte.to_bits()));
        }
        Ok(trace)
    };
    let expected = run(&mut sim)?;
    sim.restore(&mark)?;
    assert_eq!(run(&mut sim)?, expected);
    Ok(())
}

#[path = "../tests/support/small_decks.rs"]
mod small;

#[test]
fn warmed_step_loop_allocates_nothing() -> Result<()> {
    use crate::circuit::workspace_tests::ALLOCATIONS;
    for (name, deck) in [
        ("chain", small::chain(48, false)),
        ("ladder", small::chain(48, true)),
        ("ring", small::RING.into()),
    ] {
        let c = crate::parse_netlist(&deck)?;
        for method in METHODS {
            let h = 2f64.powi(-41);
            let config = Config {
                method,
                spd_ldlt: name == "ladder",
                initial_step: h,
                max_step: h,
                osdi_workers: 1,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
            let mut run = |n| -> Result<()> {
                for _ in 0..n {
                    let (step, _) = sim.step(1e-8)?;
                    sim.recycle_step(step);
                }
                Ok(())
            };
            run(512)?;
            ALLOCATIONS.set(Some(0));
            let result = run(256);
            let count = ALLOCATIONS.take().unwrap();
            result?;
            assert_eq!(count, 0, "{name} {method:?}");
        }
    }
    Ok(())
}

#[test]
fn breakpoint_and_switch_allocation_budgets() -> Result<()> {
    use crate::circuit::workspace_tests::ALLOCATIONS;
    let c = crate::parse_netlist(
        "V1 ctl 0 PWL(0 0 2n 1 4n 0)
Vdd dd 0 1
R1 dd cap 1k
C1 cap 0 1p
S1 cap 0 ctl 0 500 1meg 0.5 0.05",
    )?;
    let mut sim = Simulator::new(
        c,
        Config {
            initial_step: 1e-11,
            max_step: 1e-11,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(1e-9)?;
    let mut switched = false;
    while sim.time < 2e-9 {
        let start = sim.time;
        ALLOCATIONS.set(Some(0));
        let result = sim.step(2e-9);
        let count = ALLOCATIONS.take().unwrap();
        let (step, _) = result?;
        if start < 1.1e-9 && step.end >= 1.1e-9 {
            assert!(count <= 512, "switch {count}");
            switched = true;
        }
        if step.end == 2e-9 {
            assert!(count <= 128, "breakpoint {count}");
        }
        sim.recycle_step(step);
    }
    assert!(switched);
    Ok(())
}
