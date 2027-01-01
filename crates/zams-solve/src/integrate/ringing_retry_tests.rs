use super::*;
use crate::{CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Source, GROUND};

fn assert_same_bits(a: &[f64], b: &[f64]) {
    assert_eq!(a.len(), b.len());
    for (x, y) in a.iter().zip(b) {
        assert_eq!(x.to_bits(), y.to_bits(), "{x:e} vs {y:e}");
    }
}

// Public issue #1258.
fn monostable() -> Result<(Circuit, Config)> {
    let cards = ".model qn NPN(is=1e-15 bf=150 cje=4p cjc=2p tf=0.3n tr=20n)
        .model dt D(is=1e-12 cjo=4p)
        VP vp 0 5
        R1 vp c1 2.2k
        R2 vp c2 1k
        RB vp b2 68k
        CT c1 b2 10n
        RF c2 b1 10k
        CF c2 b1 10p
        Q1 c1 b1 0 qn
        Q2 c2 b2 0 qn
        VT t 0 PULSE(0 5 1m 1u 1u 10u 5m)
        CTR t x 1n
        RX x 0 10k
        DT x b1 dt";
    let deck = crate::parse_spice_str(
        &format!("two-transistor monostable\n{cards}\n.tran 5u 5m\n.end"),
        None,
    )?;
    let config = deck.transient_config()?;
    assert_eq!(config.method, Method::SpiceTrap);
    assert_eq!(config.osdi_workers, 1);
    Ok((crate::parse_netlist(cards)?, config))
}

#[test]
fn monostable_pulse_and_trap_trajectory_across_workers() -> Result<()> {
    let (c, config) = monostable()?;
    let out = c.node("c2").unwrap();
    let make = |cfg| Simulator::new(c.worker_clone()?, cfg, vec![], true);
    let pulse = |cfg, peers: &mut [Simulator]| -> Result<f64> {
        let mut sim = make(cfg)?;
        let mut edges = Vec::new();
        while sim.time < 5e-3 {
            let (step, _) = sim.step(5e-3)?;
            // .meas tran tw TRIG v(c2) VAL=1 RISE=1 TARG v(c2) VAL=1 FALL=1
            let mut p = step.polynomial(out);
            p.c -= 1.;
            edges.extend(p.roots().into_iter().map(|u| step.time_at(u)));
            for peer in peers.iter_mut() {
                let (other, _) = peer.step(5e-3)?;
                assert_eq!(other.end.to_bits(), step.end.to_bits());
                assert_eq!(other.middle.to_bits(), step.middle.to_bits());
                assert_eq!(other.method, step.method);
                assert_same_bits(&other.first, &step.first);
                assert_same_bits(&other.stage, &step.stage);
                assert_same_bits(&other.last, &step.last);
                assert_eq!(peer.stats.rejection_reasons, sim.stats.rejection_reasons);
                assert_eq!(peer.trajectory_digest(), sim.trajectory_digest());
            }
        }
        assert_eq!(edges.len(), 2);
        Ok(edges[1] - edges[0])
    };
    let trap = |osdi_workers| {
        make(Config {
            osdi_workers,
            ..config.clone()
        })
    };
    let width = pulse(config.clone(), &mut [trap(4)?, trap(8)?])?;
    assert!((width - 519.8e-6).abs() < 0.1e-6, "{width:e}");
    // First-order Euler has a larger time bias on the 5 us mesh.
    for (method, max_step, tolerance) in [
        (Method::Gear2, 5e-6, 0.1e-6),
        (Method::TrBdf2, 5e-6, 0.1e-6),
        (Method::BackwardEuler, 5e-6, 1e-6),
        (Method::BackwardEuler, 0.1e-6, 0.1e-6),
    ] {
        let other = pulse(
            Config {
                method,
                max_step,
                ..config.clone()
            },
            &mut [],
        )?;
        assert!((width - other).abs() < tolerance, "{method:?} {other:e}");
    }
    Ok(())
}

#[test]
fn monostable_second_half_failure_quarters_the_parent_interval() -> Result<()> {
    let (c, config) = monostable()?;
    let mut sim = Simulator::new(c, config, vec![], true)?;
    while sim.time < 5e-3 {
        let origin = sim.snapshot()?;
        let (step, _) = sim.step(5e-3)?;
        if sim.stats.rejection_reasons.newton == 0 {
            continue;
        }
        // Recreate the failed parent from the accepted quarter-step. The
        // full solve and its LTE pass, then the second half hits the limit.
        let h = 4. * (step.end - step.start);
        assert!((h - 67e-9).abs() < 1e-9, "{h:e}");
        let end = step.start + h;
        let mut probe = sim.replay(&origin)?;
        let trial = probe
            .trial(end, Method::SpiceTrap, false, true, &[])
            .map_err(|e| e.cause)?;
        assert!(trial.lte_failure.is_none());
        let mut scratch = std::mem::take(&mut probe.scratch);
        let failure = probe
            .ringing(
                end,
                trial.method,
                &trial.last,
                trial.error,
                false,
                &mut scratch,
            )
            .unwrap_err();
        assert_eq!(failure.cause, error("Newton iteration limit"));
        assert_eq!(failure.newton_time, Some(end));
        return Ok(());
    }
    panic!("expected a failed refinement during turn-over");
}

// Only the ringing midpoints lie inside this window. A finite
// sign-changing current makes Newton alternate across zero.
struct MidpointLoad([Node; 2], f64, Option<f64>);

impl DeviceEval for MidpointLoad {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn behavioral_source(&self) -> Option<&str> {
        self.2.map(|_| "bload")
    }
    fn has_dc_discontinuity(&self) -> bool {
        self.2.is_some()
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.clear(2);
        if p.time > 1.25 && p.time < 1.75 {
            let i = if p.x[0] > self.2.unwrap_or(0.) {
                self.1
            } else {
                -self.1
            };
            s.f.copy_from_slice(&[i, -i]);
        }
        EvalFlags::default()
    }
}

fn ringing_discharge(current: f64) -> Result<Simulator> {
    discharge_with_load(current, None)
}

fn discharge_with_load(current: f64, threshold: Option<f64>) -> Result<Simulator> {
    let mut b = CircuitBuilder::with_mock_model("limit_history")?;
    b.set_osdi_bypass(false);
    let p = b.node("p");
    b.ic(p, 1.);
    b.resistor(p, GROUND, 0.25);
    b.capacitor(p, GROUND, 1.);
    b.device(Box::new(MidpointLoad([p, GROUND], current, threshold)));
    // This limiter remembers the incoming voltage of each trial.
    let pin = b.node("pin");
    b.voltage(pin, GROUND, Source::Pwl(vec![(0., 0.125), (4., 0.625)]));
    b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 27.)?;
    let config = Config {
        method: Method::SpiceTrap,
        adaptive: false,
        initial_step: 1.,
        max_step: 1.,
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
    // Euler leaves 0.2 V. The following full Trap step reverses sign.
    sim.step(2.)?;
    sim.config.adaptive = true;
    Ok(sim)
}

#[test]
fn failed_half_step_replays_from_accepted_charge_and_limiter() -> Result<()> {
    for method in [Method::SpiceTrap, Method::Gear2] {
        let mut sim = ringing_discharge(1.)?;
        if method == Method::Gear2 {
            // Exercise the alternate stencil without an earlier Gear LTE cut.
            sim.controller.set_damping(3);
            sim.config.trtol = Some(1e6);
        }
        let mark = sim.snapshot()?;
        let step = sim.step(2.)?.0;
        assert_eq!(step.method, method);
        assert_eq!(step.end, 1.25);
        assert_eq!(sim.stats.rejection_reasons.newton, 1);
        assert_eq!(sim.stats.rejected, 1);
        assert_eq!(sim.accepted_osdi_states(0).unwrap(), [0.28125, 1.25, 0.25]);
        let mut direct = sim.replay(&mark)?;
        direct.step(1.25)?;
        assert_eq!(sim.trajectory_digest(), direct.trajectory_digest());
        assert_same_bits(&sim.accepted.q, &direct.accepted.q);
        assert_same_bits(&sim.accepted.qdot, &direct.accepted.qdot);
        assert_same_bits(
            sim.accepted_osdi_states(0).unwrap(),
            direct.accepted_osdi_states(0).unwrap(),
        );
    }
    Ok(())
}

#[test]
fn terminal_probe_failures_preserve_the_accepted_state() -> Result<()> {
    for (current, adaptive, min_step, reason) in [
        (1., false, 1e-12, "Newton iteration limit"),
        (1., true, 1., "Newton iteration limit"),
        (f64::NAN, true, 1e-12, "non-finite"),
        (f64::INFINITY, true, 1e-12, "non-finite"),
    ] {
        let mut sim = ringing_discharge(current)?;
        sim.config.adaptive = adaptive;
        sim.config.min_step = min_step;
        let before = sim.snapshot()?;
        let err = sim.step(2.).unwrap_err().to_string();
        assert!(err.contains(reason), "{err}");
        assert!(err.contains("Newton t=1.5e0 h=1e0"), "{err}");
        assert_eq!(sim.stats.rejected, 0);
        assert_eq!(sim.time, before.time);
        assert_eq!(sim.trajectory_hash, before.trajectory_hash);
        assert!(Arc::ptr_eq(&sim.accepted.q, &before.q));
        assert!(Arc::ptr_eq(&sim.accepted.qdot, &before.qdot));
        assert_eq!(sim.accepted_osdi_states(0).unwrap()[0], 0.25);
    }
    Ok(())
}

#[test]
fn failed_probe_cut_to_the_floor_stops_on_the_second_failure() -> Result<()> {
    let mut sim = ringing_discharge(1.)?;
    sim.config.min_step = 0.75;
    let err = sim.step(2.).unwrap_err().to_string();
    assert!(err.contains("Newton iteration limit"), "{err}");
    assert!(err.contains("Newton t=1.5e0 h=1e0"), "{err}");
    assert!(err.contains("Newton t=1.375e0 h=7.5e-1"), "{err}");
    assert_eq!(sim.stats.rejection_reasons.newton, 1);
    assert_eq!(sim.stats.rejected, 1);
    assert_eq!(sim.time, 1.);
    assert_eq!(sim.accepted_osdi_states(0).unwrap()[0], 0.25);
    // Let the caller resume with a smaller floor after the terminal error.
    sim.config.min_step = 1e-12;
    sim.step(1.25)?;
    assert_eq!(sim.accepted_osdi_states(0).unwrap(), [0.28125, 1.25, 0.25]);
    Ok(())
}

#[test]
fn singular_half_step_at_the_floor_reports_the_failed_time() -> Result<()> {
    // G + kC is nonsingular for Euler and full Trap, zero for half Trap.
    let c = crate::parse_netlist("G1 p 0 p 0 -4\nC1 p 0 1\n.ic v(p)=1")?;
    let config = Config {
        method: Method::SpiceTrap,
        initial_step: 1.,
        min_step: 1.,
        max_step: 1.,
        ..Default::default()
    };
    let mut sim = Simulator::new(c, config, vec![], false)?;
    sim.step(2.)?;
    let err = sim.step(2.).unwrap_err().to_string();
    assert!(err.contains("singular"), "{err}");
    assert!(err.contains("Newton t=1.5e0 h=1e0"), "{err}");
    assert_eq!(sim.time, 1.);
    assert_eq!(sim.stats.rejected, 0);
    Ok(())
}

#[test]
fn comparator_probe_retries_before_reporting_chatter() -> Result<()> {
    let mut sim = discharge_with_load(1., Some(0.))?;
    // Keep the 1 s trial below the explicit time-law sampling resolution
    // so the ringing midpoint is the first probe to encounter the switch.
    sim.config.max_step = 16.;
    let mark = sim.snapshot()?;
    let mut floor = sim.replay(&mark)?;
    floor.config.min_step = 0.75;
    let err = floor.step(2.).unwrap_err();
    assert!(
        matches!(&err, crate::api::AmsError::ComparatorChatter { source, .. } if source == "bload"),
        "{err}"
    );
    assert!(err.to_string().contains("Newton t=1.375e0 h=7.5e-1"));
    assert_eq!(floor.stats.rejected, 1);
    assert_eq!(floor.time, 1.);

    let step = sim.step(2.)?.0;
    assert_eq!(step.end, 1.25);
    assert_eq!(sim.stats.rejection_reasons.newton, 1);
    let mut direct = sim.replay(&mark)?;
    direct.step(1.25)?;
    assert_eq!(sim.trajectory_digest(), direct.trajectory_digest());
    Ok(())
}

#[test]
fn native_balance_cannot_mask_a_comparator_flip() -> Result<()> {
    let mut b = CircuitBuilder::with_mock_model("limit_history")?;
    let p = b.node("p");
    b.capacitor(p, GROUND, 1.);
    b.device(Box::new(MidpointLoad([p, GROUND], 0.0005, Some(1.))));
    let pin = b.node("pin");
    b.add_osdi_instance("resistor", &[], &[], &[], &[pin, GROUND], 27.)?;
    let circuit = b.build()?;
    let mut x = circuit.initial();
    x[p.0] = 1.;
    let mut history = vec![0.; x.len()];
    history[p.0] = 1e12;
    // The full 1 mA flip fits inside 8 eps * kQ at this bias.
    let Err(failure) = circuit.factored_stage(1.5, &x, 1e12, &history, &Backend::Auto, &mut None)
    else {
        panic!("accepted inconsistent comparator level");
    };
    assert!(failure.evidence.unwrap().comparator.is_some());
    Ok(())
}
