#![forbid(unsafe_code)]

use zams_solve::{
    linear::Backend, parse_netlist, passive::RlgcLine, CircuitBuilder, Complex64, Config, Node,
    Result, Simulator, GROUND,
};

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
