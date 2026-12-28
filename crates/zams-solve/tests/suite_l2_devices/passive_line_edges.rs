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
    let response = |pins| -> Result<_> {
        let c = parse_netlist(&format!(
            "V1 s 0 1 AC 1
Rs s a 48
Vs short 0 0
O1 {pins} line
.model line LTRA(R=10 L=250n G=0 C=100p LEN=0.2)"
        ))?;
        let a = c.node("a").unwrap().0;
        assert!((c.dc(0., &Backend::Auto)?[a] - 0.04).abs() < 1e-12);
        c.map_ac_frequencies(&[1., 1e8], None, 1, &Backend::Auto, |p| p.x[a])
    };
    let reference = response("a 0 short 0")?;
    assert!((reference[0].abs() - 0.04).abs() < 1e-12);
    // ngspice-47, rounded to six decimal places.
    assert!((reference[1] - Complex64::new(0.374027, 0.448312)).abs() < 1e-6);
    for pins in ["a 0 0 0", "0 0 a 0", "a 0 s s"] {
        for (v, &expected) in response(pins)?.iter().zip(&reference) {
            assert!((*v - expected).abs() < 1e-12, "{pins}: {v:?}");
        }
    }
    Ok(())
}

#[test]
fn grounded_guard_preserves_modal_and_nonmodal_line_coupling() -> Result<()> {
    // Unequal series losses couple the modes, requiring the cascade.
    for guard_r in [10, 20] {
        let run = |guard, far, meters| -> Result<_> {
            let c = parse_netlist(&format!(
                "V1 s 0 PWL(0 1 1n 2)
Rs s a 48
O1 a 0 {guard} 0 b 0 {far} 0 line
Rl b 0 50
{meters}
.model line MTL(len=0.2 l11=250n l12=25n l22=250n c11=100p c12=-10p c22=100p r11=10 r22={guard_r})"
            ))?;
            let a = c.node("a").unwrap();
            let b = c.node("b").unwrap();
            // The extra source rows can change the adaptive time grid.
            let config = Config {
                adaptive: false,
                initial_step: 10e-12,
                max_step: 10e-12,
                ..Default::default()
            };
            let mut sim = Simulator::new(c, config, vec![], true)?;
            assert!((sim.voltage(a) - 0.52).abs() < 1e-12);
            sim.advance(1.5e-9)?;
            Ok([sim.voltage(a), sim.voltage(b)])
        };
        let reference = run("g", "h", "Vg g 0 0\nVh h 0 0")?;
        for (actual, expected) in run("0", "0", "")?.into_iter().zip(reference) {
            assert!(
                (actual - expected).abs() < 1e-9,
                "{guard_r}: {actual} vs {expected}"
            );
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
