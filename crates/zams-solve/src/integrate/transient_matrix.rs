//! Accepted-mesh comparisons for extracted differential pairs and a 555 timer.
//! Run with `cargo test -p zams-solve --lib transient_matrix -- --nocapture`
//! to see charge discrepancies and cycle spread.
mod metrics;

use super::{Config, Method, Simulator};
use crate::{
    Circuit, CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Mos1, MosType, Node,
    Result, Source, Switch, GROUND,
};
use metrics::{current_error, period_spread_pct};

/// Compare the operating point and *every* accepted state at zero ULP,
/// including the time grid, branch currents and discrete switch state.
fn replay(
    circuit: &Circuit,
    config: Config,
    stop: f64,
    mut observe: impl FnMut(&Simulator),
) -> Result<Simulator> {
    let make = |osdi_workers| {
        Simulator::new(
            circuit.worker_clone()?,
            Config {
                osdi_workers,
                ..config.clone()
            },
            vec![],
            !config.uic,
        )
    };
    let mut serial = make(1)?;
    let mut parallel = [make(4)?, make(8)?];
    loop {
        for other in &parallel {
            assert_eq!(serial.time.to_bits(), other.time.to_bits());
            assert_eq!(serial.stats.rejected, other.stats.rejected);
            assert_eq!(
                serial.stats.rejection_reasons,
                other.stats.rejection_reasons
            );
            assert_eq!(serial.x.len(), other.x.len());
            for (row, (a, b)) in serial.x.iter().zip(other.x.iter()).enumerate() {
                assert_eq!(
                    a.to_bits(),
                    b.to_bits(),
                    "row {row}, t={}, {} workers",
                    serial.time,
                    other.config.osdi_workers
                );
            }
            for (a, b) in serial
                .circuit
                .switches
                .iter()
                .zip(other.circuit.switches.iter())
            {
                assert_eq!(a.on, b.on);
            }
            assert_eq!(serial.trajectory_hash, other.trajectory_hash);
        }
        observe(&serial);
        if serial.time == stop {
            return Ok(serial);
        }
        serial.step(stop)?;
        for other in &mut parallel {
            other.step(stop)?;
        }
    }
}

// Parallel 1 kΩ contacts give both fixtures eight 16-instance OSDI
// evaluation jobs, even though their extracted meshes are small.
fn contacts(b: &mut CircuitBuilder, p: Node, n: Node, count: usize) -> Result<()> {
    for _ in 0..count {
        b.add_osdi_instance("resistor", &[], &[], &[], &[p, n], 25.)?;
    }
    Ok(())
}

fn amplifier(reltol: f64) -> Result<(Circuit, Node, Node, Node)> {
    let mut b = CircuitBuilder::with_mock_resistor()?;
    b.set_newton_tolerances(reltol, 1e-12, 1e-6)?;
    let [rail, sense, left, right, bias, input] =
        ["rail", "sense", "left", "right", "bias", "in"].map(|n| b.node(n));
    b.voltage(rail, GROUND, Source::Dc(1.8));
    let branch = b.voltage(rail, sense, Source::Dc(0.));
    b.voltage(bias, GROUND, Source::Dc(0.9));
    b.voltage(
        input,
        GROUND,
        Source::Pwl(vec![
            (0., 0.9),
            (1e-9, 0.9),
            (2e-9, 0.96),
            (5e-9, 0.84),
            (8e-9, 0.9),
        ]),
    );
    // Split loads with distributed ground capacitance and inter-wire coupling.
    let mut wires = [sense, rail];
    for i in 0..6 {
        let taps = [b.node(&format!("a{i}")), b.node(&format!("b{i}"))];
        for (from, to) in wires.into_iter().zip(taps) {
            b.resistor(from, to, 1000.);
            b.capacitor(to, GROUND, 20e-15);
        }
        b.capacitor(taps[0], taps[1], 5e-15);
        wires = taps;
    }
    contacts(&mut b, wires[0], left, 64)?;
    contacts(&mut b, wires[1], right, 64)?;
    // Sum two differential inputs with opposite polarity at the drains.
    let reference = b.node("reference");
    b.voltage(
        reference,
        GROUND,
        Source::Pwl(vec![(0., 0.9), (2e-9, 0.89), (5e-9, 0.91), (8e-9, 0.9)]),
    );
    for (name, gates) in [("tail1", [input, bias]), ("tail2", [bias, reference])] {
        let tail = b.node(name);
        b.current(tail, GROUND, Source::Dc(80e-6));
        for (drain, gate) in [left, right].into_iter().zip(gates) {
            b.mos1(Mos1::new(MosType::Nmos, drain, gate, tail, GROUND));
        }
    }
    Ok((b.build()?, branch, left, right))
}

#[test]
fn extracted_rc_fdda_normal_start_newton_matrix() -> Result<()> {
    let nominal = 80e-6 * 10e-9;
    let compare = |rtol| -> Result<_> {
        let (c, branch, left, right) = amplifier(rtol)?;
        let run = |reduced_newton| -> Result<_> {
            let config = Config {
                reduced_newton,
                rtol,
                initial_step: 1e-11,
                max_step: 2e-10,
                // Keep the step policy independent of the factorization.
                mx_step_policy: Some(false),
                ..Default::default()
            };
            let mut current = Vec::new();
            let (mut low, mut high) = (0_f64, 0_f64);
            let sim = replay(&c, config, 10e-9, |s| {
                let output = s.voltage(left) - s.voltage(right);
                low = low.min(output);
                high = high.max(output);
                current.push((s.time, s.voltage(branch)));
            })?;
            // Balanced DC splits both 80 µA tails equally. Both polarities
            // must subsequently reach the differential output.
            assert!((current[0].1 - 80e-6).abs() < 1e-9);
            assert!(low < -0.08 && high > 0.08, "{low} to {high}");
            let timing = sim.circuit.newton_timing();
            assert_eq!(timing.condensed_rows > 0, reduced_newton);
            assert_eq!(timing.condense_fallbacks, 0);
            Ok(current)
        };
        let full = run(false)?;
        let reduced = run(true)?;
        let error = current_error(&full, &reduced);
        eprintln!("FDDA reduced vs full at reltol={rtol:e} {error:?}");
        // At fixed RELTOL allow 0.1 ppm of the nominal 80 µA × 10 ns.
        assert!(error.l1_c < 1e-7 * nominal, "{error:?}");
        Ok((full, reduced))
    };
    let (reference, _) = compare(1e-4)?;
    let (full, reduced) = compare(2.5e-4)?;
    // Mesh changes have a separate budget of 50 ppm in L1,
    // 10 ppm in peak drift and 5 ppm in residual charge.
    for (solver, trace) in [("full", full), ("reduced", reduced)] {
        let error = current_error(&reference, &trace);
        eprintln!("FDDA {solver} at reltol=2.5e-4 vs full at 1e-4 {error:?}");
        assert!(error.l1_c < 50e-6 * nominal, "{error:?}");
        assert!(error.peak_c < 10e-6 * nominal, "{error:?}");
        assert!(error.net_c < 5e-6 * nominal, "{error:?}");
    }
    Ok(())
}

// A discharge-pin capacitance whose limiter stalls Newton only inside
// the initial access transient. Exercise the one-shot UIC Euler retry.
struct StartupCap([Node; 2]);

impl DeviceEval for StartupCap {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let c = 1e-14;
        let q = c * (p.x[0] - p.x[1]);
        s.q.copy_from_slice(&[q, -q]);
        s.jq.copy_from_slice(&[c, -c, -c, c]);
        EvalFlags {
            limited: p.time > 0. && p.time < 1e-11,
            bound_step: None,
        }
    }
}

#[test]
fn hysteretic_555_uic_tmax_matrix() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_resistor()?;
    let [vdd, discharge, cap] = ["vdd", "discharge", "cap"].map(|n| b.node(n));
    b.voltage(
        vdd,
        GROUND,
        Source::Pwl(vec![(0., 3.), (0.4e-6, 3.), (0.45e-6, 2.8), (0.5e-6, 3.)]),
    );
    // RA (including contacts) and RB are each 1 kΩ. The discharge
    // switch trips at 2/3 VDD and releases at 1/3 VDD after the dip.
    let tap = b.node("tap");
    b.resistor(vdd, tap, 1e3 - 1e3 / 128.);
    contacts(&mut b, tap, discharge, 128)?;
    b.resistor(discharge, cap, 1e3);
    b.capacitor(cap, GROUND, 1e-9);
    b.device(Box::new(StartupCap([discharge, GROUND])));
    b.switch(Switch {
        p: discharge,
        n: GROUND,
        control: Some((cap, GROUND)),
        ron: 1.,
        roff: 1e10,
        threshold: 1.5,
        hysteresis: 0.5,
        on: false,
    });
    let c = b.build()?;
    let run = |max_step| -> Result<f64> {
        let config = Config {
            uic: true,
            method: Method::SpiceTrap,
            initial_step: 1e-9,
            max_step,
            ..Default::default()
        };
        let mut was_discharging = false;
        let mut rising = Vec::new();
        let mut corners = Vec::new();
        let mut retried_from = Vec::new();
        let (mut last, mut rejected) = (0., 0);
        let mut hmax = 0_f64;
        replay(&c, config, 14e-6, |s| {
            if s.stats.accepted == 1 {
                // LTE rejects the converged first trial, Newton stalls on
                // cutback, then UIC retries the original interval once.
                assert!(s.stats.lte_rejected > 0 && s.stats.rejection_reasons.newton > 0);
                assert_eq!(s.time, s.config.initial_step);
                assert_eq!(s.controller.next_h, s.time);
                assert!(s.controller.charge_history.is_empty());
            }
            if corners.last() == Some(&last) && s.stats.rejected > rejected {
                retried_from.push(last);
            }
            if s.time > 0. && s.circuit.is_corner(s.time) {
                corners.push(s.time);
            }
            hmax = hmax.max(s.time - last);
            last = s.time;
            rejected = s.stats.rejected;
            let discharging = s.circuit.switches[0].on;
            if discharging != was_discharging {
                was_discharging = discharging;
                let threshold = if discharging { 2. } else { 1. };
                assert!((s.voltage(cap) - threshold).abs() < 1e-8);
                if discharging {
                    rising.push(s.time);
                }
            }
        })?;
        assert_eq!(corners, [0.4e-6, 0.45e-6, 0.5e-6]);
        assert_eq!(retried_from, corners);
        assert!(hmax <= max_step && hmax > 0.99 * max_step);
        assert_eq!(rising.len(), 6);
        assert!(!was_discharging);
        let spread = period_spread_pct(&rising);
        let period = (rising[5] - rising[0]) / 5.;
        eprintln!("555 TMAX={max_step:e} period_s={period:e} period_spread_pct={spread:e}");
        assert!(spread < 0.01);
        // Ideal astable period is ln(2) (RA + 2 RB) C. Allow 0.2%
        // for finite switch resistance, pin charge and time integration.
        let ideal = std::f64::consts::LN_2 * 3e-6;
        assert!((period / ideal - 1.).abs() < 0.002);
        Ok(period)
    };
    // Coarser TMAX values must agree with the finest run to 0.05%.
    let fine = run(25e-9)?;
    for max_step in [50e-9, 100e-9] {
        let period = run(max_step)?;
        assert!((period / fine - 1.).abs() < 0.0005, "{period} vs {fine}");
    }
    Ok(())
}
