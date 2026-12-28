#![forbid(unsafe_code)]

use zams_solve::{
    linear::Backend, parse_netlist, passive::RlgcLine, CircuitBuilder, Complex64, Config, Method,
    Node, Result, Simulator, GROUND,
};

#[test]
fn lossy_step_echoes_have_bounded_work_and_preserve_the_wavefront() -> Result<()> {
    let run = |uic, osdi_workers| -> Result<_> {
        let drive = if uic { "DC 1" } else { "PWL(0 0 10n 0 10n 1)" };
        let c = parse_netlist(&format!(
            "V1 in 0 {drive}
R1 in a 1k
O1 a 0 b 0 lm
.model lm ltra(r=1 l=250n c=100p g=0 len=1)
R2 b 0 1k
C9 b 0 1p"
        ))?;
        let far = c.node("b").unwrap();
        let cfg = Config {
            method: Method::SpiceTrap,
            uic,
            osdi_workers,
            initial_step: 1e-11,
            max_step: 1e-9,
            atol: 1e-6,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], true)?;
        let launch = if uic { 0. } else { 10e-9 };
        let arrival = launch + (250e-9_f64).sqrt() * (100e-12_f64).sqrt();
        let stop = launch + 60e-9;
        let mut landed = false;
        while sim.time < stop {
            let step = sim.step(stop)?.0;
            assert!(sim.stats.accepted < 3000, "t={:e}", sim.time);
            assert!(step.end - step.start > 1e-18, "t={:e}", sim.time);
            if step.end <= arrival {
                assert_eq!(sim.voltage(far), 0.);
                landed |= step.end == arrival;
            }
        }
        assert!(landed);
        // ngspice-47, 60 ns after the step.
        assert!((sim.voltage(far) - 0.34872).abs() < 1e-3);
        if uic {
            while sim.time < 1e-6 {
                sim.step(1e-6)?;
                assert!(sim.stats.accepted < 8000, "t={:e}", sim.time);
            }
            assert!((sim.voltage(far) - 1000. / 2001.).abs() < 1e-4);
        }
        Ok(sim.trajectory_hash)
    };
    for uic in [true, false] {
        assert_eq!(run(uic, 1)?, run(uic, 4)?);
    }
    Ok(())
}

#[test]
fn dc_separates_inductively_coupled_series_and_shunt_losses() -> Result<()> {
    // At DC the mutual inductance drops out. One conductor has 50 ohms
    // in series, the other has a 50 ohm shunt, so their reflections have
    // opposite signs and both transmissions are 2/3.
    let line = RlgcLine {
        length: 2.,
        r: vec![25., 0., 0., 0.],
        l: vec![250e-9, 50e-9, 50e-9, 250e-9],
        g: vec![0., 0., 0., 0.01],
        c: vec![100e-12, 0., 0., 100e-12],
        rs: None,
        gd: None,
    };
    let s = line.scattering(0., 50.)?;
    assert_eq!(s.len(), 16);
    for (i, row) in s.as_chunks::<4>().0.iter().enumerate() {
        for (j, &value) in row.iter().enumerate() {
            if i % 2 != j % 2 {
                assert_eq!(value, Complex64::default());
            } else {
                let expected = if i != j {
                    2.
                } else if i % 2 == 0 {
                    1.
                } else {
                    -1.
                };
                assert!(
                    (value - Complex64::new(expected / 3., 0.)).abs() < 1e-13,
                    "S[{i},{j}] = {value:?}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn shorted_ltra_stub_at_either_end_matches_a_zero_volt_source() -> Result<()> {
    let response = |pins, workers| -> Result<_> {
        let c = parse_netlist(&format!(
            "V1 s 0 1 AC 1
Rs s a 48
Vs short 0 0
O1 {pins} line
.model line LTRA(R=10 L=250n G=0 C=100p LEN=0.2)"
        ))?;
        let a = c.node("a").unwrap().0;
        c.set_osdi_workers(workers);
        let dc = c.dc(0., &Backend::Auto)?[a];
        assert!((dc - 0.04).abs() < 1e-12);
        let ac = c.map_ac_frequencies(&[1., 1e8], None, workers, &Backend::Auto, |p| p.x[a])?;
        Ok((dc.to_bits(), ac))
    };
    let (_, reference) = response("a 0 short 0", 1)?;
    assert!((reference[0].abs() - 0.04).abs() < 1e-12);
    // ngspice-47, rounded to six decimal places.
    assert!((reference[1] - Complex64::new(0.374027, 0.448312)).abs() < 1e-6);
    for pins in ["a 0 0 0", "0 0 a 0", "a 0 s s"] {
        let (dc, ac) = response(pins, 1)?;
        let (dc4, ac4) = response(pins, 4)?;
        assert_eq!(dc, dc4);
        for ((v, other), expected) in ac.into_iter().zip(ac4).zip(&reference) {
            assert_eq!(v.re.to_bits(), other.re.to_bits());
            assert_eq!(v.im.to_bits(), other.im.to_bits());
            assert!((v - *expected).abs() < 1e-12, "{pins}: {v:?}");
        }
    }
    Ok(())
}

#[test]
fn grounded_guard_preserves_modal_and_nonmodal_line_coupling() -> Result<()> {
    // With distinct flight times (C12 = 0), unequal series losses
    // couple the modes and require the cascade.
    for (c12, guard_r) in [("-10p", 10), ("-10p", 20), ("0", 20)] {
        let run = |guard, far, meters, osdi_workers| -> Result<_> {
            let c = parse_netlist(&format!(
                "V1 s 0 PWL(0 1 1n 2)
Rs s a 48
O1 a 0 {guard} b 0 {far} line
Rl b 0 50
{meters}
.model line MTL(len=0.2 l11=250n l12=25n l22=250n c11=100p c12={c12} c22=100p r11=10 r22={guard_r})"
            ))?;
            let a = c.node("a").unwrap();
            let b = c.node("b").unwrap();
            // The extra source rows can change the adaptive time grid.
            let config = Config {
                adaptive: false,
                initial_step: 10e-12,
                max_step: 10e-12,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            assert!((sim.voltage(a) - 0.52).abs() < 1e-12);
            sim.advance(1.5e-9)?;
            Ok(([sim.voltage(a), sim.voltage(b)], sim.trajectory_hash))
        };
        let (reference, _) = run("g 0", "h 0", "Vg g 0 0\nVh h 0 0", 1)?;
        for guard in ["0 0", "s s"] {
            let (values, hash) = run(guard, guard, "", 1)?;
            let (other, hash4) = run(guard, guard, "", 4)?;
            assert_eq!(hash, hash4);
            assert_eq!(values.map(f64::to_bits), other.map(f64::to_bits));
            for (actual, expected) in values.into_iter().zip(reference) {
                assert!(
                    (actual - expected).abs() < 1e-9,
                    "{guard_r}: {actual} vs {expected}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn zero_series_guard_keeps_the_dc_through_and_shunt() -> Result<()> {
    // Equal shunts share the LC modes. Unequal shunts with distinct flight
    // times require the cascade. Only the signal shunt loads the divider.
    for (c12, g11, g22) in [("-10p", 0., 0.), ("0", 0.001, 0.001), ("0", 0.001, 0.002)] {
        for guard in ["0 0", "s s"] {
            let c = parse_netlist(&format!(
                "V1 s 0 PWL(0 1 1n 2) AC 1
Rs s a 48
O1 a 0 {guard} b 0 {guard} line
Rl b 0 50
.model line MTL(len=0.2 l11=250n l12=25n l22=250n c11=100p c12={c12} c22=100p r11=0 r22=0 g11={g11} g22={g22})"
            ))?;
            let nodes = ["a", "b"].map(|name| c.node(name).unwrap());
            let expected = 50. / (98. + 48. * 50. * 0.2 * g11);
            let run = |osdi_workers| -> Result<_> {
                c.set_osdi_workers(osdi_workers);
                let dc = c.dc(0., &Backend::Auto)?;
                let ac = c.map_ac_frequencies(
                    &[0., 1e7, 1e8, 250e6 / 0.99_f64.sqrt()],
                    None,
                    osdi_workers,
                    &Backend::Auto,
                    |p| p.x,
                )?;
                let config = Config {
                    osdi_workers,
                    ..Default::default()
                };
                let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
                for node in nodes {
                    let (v, z) = (dc[node.0], ac[0][node.0]);
                    assert!((v - expected).abs() < 1e-12, "DC {v} vs {expected}");
                    assert!(
                        (z - Complex64::new(expected, 0.)).abs() < 1e-12,
                        "0 Hz {z:?} vs {expected}"
                    );
                    assert!((sim.voltage(node) - expected).abs() < 1e-12);
                }
                if g11 == 0. {
                    // LC is scalar. With the guard shorted, the signal's
                    // quarter-wave impedance is the flight time / (C11 len).
                    let z = 50. * 0.99_f64.sqrt();
                    let far = Complex64::new(0., -50. * z / (48. * 50. + z * z));
                    assert!((ac[3][nodes[1].0] - far).abs() < 1e-12);
                }
                let mut bits: Vec<_> = dc.iter().map(|x| x.to_bits()).collect();
                bits.extend(sim.x.iter().map(|x| x.to_bits()));
                bits.extend(
                    ac.iter()
                        .flatten()
                        .flat_map(|z| [z.re.to_bits(), z.im.to_bits()]),
                );
                sim.advance(1.5e-9)?;
                assert!(sim.voltage(nodes[1]) > expected + 0.1);
                bits.extend(sim.x.iter().map(|x| x.to_bits()));
                Ok((bits, sim.trajectory_hash))
            };
            assert_eq!(run(1)?, run(4)?);
        }
    }
    Ok(())
}

#[test]
fn two_guards_leave_both_independent_signal_constraints() -> Result<()> {
    // Each coupled pair has a guard. The last signal is shorted only at
    // the far end, so its through must still ground x at DC.
    // With rank-one R the first pair has just one ideal mode, which
    // must keep a and b at equal voltage even with the guard tied.
    for loss in ["", "r11=10 r12=10 r22=10"] {
        let c = parse_netlist(&format!(
            "V1 s 0 1 AC 1
Rs s a 48
Rl b 0 50
Rx s x 10
O1 s s a 0 0 0 x 0 s s b 0 0 0 0 0 line
.model line MTL(len=0.2 l11=250n l12=25n l22=250n l33=250n l34=25n l44=250n c11=100p c22=100p c33=100p c44=100p {loss})"
        ))?;
        let dc = c.dc(0., &Backend::Auto)?;
        let ac = c.map_ac_frequencies(&[0.], None, 1, &Backend::Auto, |p| p.x)?;
        for (name, expected) in [("a", 50. / 98.), ("b", 50. / 98.), ("x", 0.)] {
            let i = c.node(name).unwrap().0;
            assert!((dc[i] - expected).abs() < 1e-12);
            assert!((ac[0][i] - Complex64::new(expected, 0.)).abs() < 1e-12);
        }
    }
    Ok(())
}

#[test]
fn shorted_line_ports_still_require_allocated_terminals() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let line = RlgcLine::single(0.2, 10., 250e-9, 0., 100e-12).transient_model(None)?;
    let bad = Node(a.0 + 1);
    assert!(line.stamp(&mut b, &[(a, GROUND), (bad, bad)]).is_err());
    assert!(line.stamp(&mut b, &[(a, a)]).is_err());
    assert_eq!(b.node("next"), bad);
    Ok(())
}
