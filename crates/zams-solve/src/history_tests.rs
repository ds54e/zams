use super::*;
use crate::{CircuitBuilder, NonlinearCapacitor, GROUND};

const METHODS: [Method; 5] = [
    Method::BackwardEuler,
    Method::Trapezoidal,
    Method::TrBdf2,
    Method::SpiceTrap,
    Method::Gear2,
];

// Digests recorded before buffer rotation, in METHODS order. Compare the
// complete traces directly across workers, including every accepted LTE.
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
        assert_eq!(trace, run(20)?, "{method:?}");
        let digest = trace
            .iter()
            .fold(FNV_OFFSET, |h, w| fnv1a(h, &w.to_le_bytes()));
        assert_eq!(digest, expected, "{method:?}");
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
            0x9715ca614aae1068,
            0x101de37e993cc8ba,
            0x90d416a9475ce7e5,
            0x50d09711e34b75d1,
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
            0x620fb23b1082ed63,
            0xc42d922d045f773b,
            0xe9d436131c6ccf24,
            0x4231d0c58e698d41,
            0x532cd2a8ea96a86e,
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
