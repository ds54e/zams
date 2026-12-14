use std::f64::consts::TAU;
use zams_solve::{linear::Backend, *};

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() < 2e-14 + 2e-12 * expected.abs(),
        "actual={actual:e} expected={expected:e}"
    );
}

#[test]
fn parsed_dc_divider_preserves_nominal_bias_and_branch_sign() -> Result<()> {
    let deck = parse_spice_str(
        "divider\nVbias in 0 DC 3\nR1 in out 1k\nR2 out 0 2k\n.dc vbias 1 -1 -0.25",
        None,
    )?;
    let c = unsafe { deck.build_circuit() }?;
    let out = c.node("out").unwrap().0;
    let branch = c.branch("Vbias").unwrap().0;
    let sweep = deck.dc.unwrap();
    let points = c.dc_sweep(&sweep, &Backend::Sparse)?;
    assert_eq!(points.len(), 9);
    for (i, point) in points.iter().enumerate() {
        close(point.value, 1. - 0.25 * i as f64);
        close(point.x[out], point.value * 2. / 3.);
        close(point.x[branch], -point.value / 3000.);
    }
    close(c.dc(0., &Backend::Sparse)?[out], 2.);
    assert!(c
        .dc_sweep(
            &DcSweep {
                source: "r1".into(),
                ..sweep
            },
            &Backend::Auto
        )
        .is_err());
    Ok(())
}

#[test]
fn rc_transfer_with_phased_voltage_and_floating_current_source() -> Result<()> {
    // I1 flows from input to output. Vout = (Vin + R*I1)/(1+jwRC).
    let deck = parse_spice_str("RC\n.param r=2k\nV1 in 0 DC 9 AC 2 90\nI1 in out AC {1m/2} 180\nR1 in out {r}\nC1 out 0 1u\n.control\nac dec 4 1 10k\n.endc", None)?;
    let c = unsafe { deck.build_circuit() }?;
    let out = c.node("out").unwrap().0;
    let input = c.node("in").unwrap().0;
    let data = c.ac_sweep(&deck.ac.unwrap(), &Backend::Auto)?;
    assert_eq!(data.len(), 17);
    for point in data {
        let u = TAU * point.frequency_hz * 2e-3;
        close(point.x[input].re, 0.);
        close(point.x[input].im, 2.);
        close(point.x[out].re, (-1. + 2. * u) / (1. + u * u));
        close(point.x[out].im, (2. + u) / (1. + u * u));
    }
    close(c.dc(0., &Backend::Auto)?[out], 9.);
    Ok(())
}

#[test]
fn rlc_series_current_matches_impedance_on_both_sides_of_resonance() -> Result<()> {
    let deck = parse_spice_str(
        "RLC\nV1 in 0 AC\nR1 in a 10\nL1 a b 1m\nC1 b 0 1u\n.ac oct 4 1k 64k",
        None,
    )?;
    let c = unsafe { deck.build_circuit() }?;
    let inductor = c.branch("l1").unwrap().0;
    let src = c.branch("v1").unwrap().0;
    let data = c.ac_sweep(&deck.ac.unwrap(), &Backend::Sparse)?;
    assert_eq!(data.len(), 25);
    for point in data {
        let w = TAU * point.frequency_hz;
        let x = w * 1e-3 - 1. / (w * 1e-6);
        let norm = 100. + x * x;
        close(point.x[inductor].re, 10. / norm);
        close(point.x[inductor].im, -x / norm);
        close(point.x[src].re, -point.x[inductor].re);
        close(point.x[src].im, -point.x[inductor].im);
    }
    Ok(())
}

#[test]
fn diode_conductance_and_differential_charge_at_dc_bias() -> Result<()> {
    let mut deck = parse_spice_str(
        "biased diode\nV1 p 0 AC 1 DC 0.1\nD1 p 0 1p 25m\n.ac lin 3 0 2k",
        None,
    )?;
    for bias in [0.1, 0.4] {
        deck.set_dc_source("v1", bias)?;
        let mut b = unsafe { deck.circuit_builder() }?;
        let p = b.node("p");
        b.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 1e-9, 4e-9));
        let c = b.build()?;
        let branch = c.branch("v1").unwrap().0;
        let gd = 1e-12 / 0.025 * (bias / 0.025).exp() + 1e-12;
        let cd = 1e-9 + 3. * 4e-9 * bias * bias;
        for point in c.ac_sweep(&deck.ac.unwrap(), &Backend::Auto)? {
            close(point.x[branch].re, -gd);
            close(point.x[branch].im, -TAU * point.frequency_hz * cd);
        }
    }
    Ok(())
}

#[test]
fn controlled_switch_settles_at_each_bias_and_holds_state_in_deadband() -> Result<()> {
    let deck = parse_spice_str("switch\nVctrl ctl 0 1\nI1 0 out DC 1m AC 2m\nS1 out 0 ctl 0 2 20 0.5 0.2\n.dc vctrl 1 0 -0.25\n.ac lin 1 10 10", None)?;
    let c = unsafe { deck.build_circuit() }?;
    let out = c.node("out").unwrap().0;
    let points = c.dc_sweep(&deck.dc.unwrap(), &Backend::Auto)?;
    assert_eq!(points.len(), 5);
    for (point, resistance) in points.iter().zip([2., 2., 2., 20., 20.]) {
        close(point.x[out], 1e-3 * resistance);
    }
    close(
        c.ac_sweep(&deck.ac.unwrap(), &Backend::Auto)?[0].x[out].re,
        4e-3,
    );
    Ok(())
}

#[test]
fn rejects_invalid_ac_decks_and_singular_bias() {
    for card in [
        ".ac dec 0 1 10",
        ".ac oct 1 0 1",
        ".ac lin 2.5 1 2",
        ".ac bad 1 1 1",
        "V1 in 0 DC 0 AC 1 2 3",
    ] {
        assert!(
            parse_spice_str(&format!("bad deck\n{card}"), None).is_err(),
            "{card}"
        );
    }
    let deck = parse_spice_str("floating\nI1 0 n AC 1\nC1 n 0 1n\n.ac lin 1 1 1", None).unwrap();
    let c = unsafe { deck.build_circuit() }.unwrap();
    assert!(c.ac_sweep(&deck.ac.unwrap(), &Backend::Auto).is_err());
}

#[test]
fn singular_ac_frequency_is_reported_even_with_a_valid_dc_bias() -> Result<()> {
    // A lossless parallel LC has zero admittance at omega=1 rad/s.
    let c = parse_netlist("I1 0 p AC 1\nL1 p 0 1\nC1 p 0 1")?;
    let sweep = AcSweep {
        scale: AcScale::Lin,
        points: 2,
        start: 0.,
        stop: 1. / TAU,
    };
    assert!(c.dc(0., &Backend::Sparse).is_ok());
    let err = c.ac_sweep(&sweep, &Backend::Sparse).unwrap_err();
    assert!(err.to_string().contains("singular sparse pivot"), "{err}");
    Ok(())
}

#[test]
fn nested_dc_continues_from_each_row_start_in_a_switch_deadband() -> Result<()> {
    let deck = parse_spice_str(
        "switch grid\nVctrl ctl 0 0.5\nIload 0 out 3m\nS1 out 0 ctl 0 2 20 0.5 0.2\n\
         .param hi=1\n.dc Vctrl .5 {hi} .5 Iload 3m 1m -1m",
        None,
    )?;
    let c = unsafe { deck.build_circuit()? };
    let out = c.node("out").unwrap().0;
    let (inner, outer) = (deck.dc.unwrap(), deck.dc2.unwrap());
    let single = c.dc_sweep(&inner, &Backend::Sparse)?;
    let grid = c.dc_sweep_nested(&inner, &outer, &Backend::Sparse)?;
    assert_eq!(grid.len(), 6);
    for (i, point) in grid.iter().enumerate() {
        let load = [3e-3, 2e-3, 1e-3][i / 2];
        close(point.outer, load);
        close(point.inner, [0.5, 1.][i % 2]);
        close(point.x[out], [20., 2.][i % 2] * load);
        if i < 2 {
            assert_eq!(point.inner.to_bits(), single[i].value.to_bits());
            for (a, b) in point.x.iter().zip(&single[i].x) {
                assert_eq!(a.to_bits(), b.to_bits());
            }
        }
    }
    close(c.dc(0., &Backend::Sparse)?[out], 0.06);
    assert!(c.dc_sweep_nested(&inner, &inner, &Backend::Sparse).is_err());
    Ok(())
}

fn transfer(src: &str) -> Result<TransferFunction> {
    let deck = parse_spice_str(src, None)?;
    let c = unsafe { deck.build_circuit()? };
    let analysis = deck.tf.unwrap();
    c.dc_transfer_function(&analysis.output, &analysis.input, &Backend::Sparse)
}

#[test]
fn transfer_function_resistances_and_signed_gain_at_floating_ports() -> Result<()> {
    let check = |tf: TransferFunction, expected: [f64; 3]| {
        for (value, target) in [tf.gain, tf.r_in, tf.r_out].into_iter().zip(expected) {
            assert!((value - target).abs() <= 1e-10, "{value} vs {target}");
        }
    };
    // The dependent source makes this DC Jacobian nonsymmetric.
    let c = parse_netlist("Vin in 0 DC 3 AC 99\nR1 in 0 1000\nG1 out 0 in 0 0.002\nR2 out 0 300")?;
    let tf = parse_spice_str("analysis\n.control\ntf v(0,out) VIN\n.endc", None)?
        .tf
        .unwrap();
    let v = c.dc_transfer_function(&tf.output, &tf.input, &Backend::Sparse)?;
    check(v, [0.6, 1000., 300.]);

    // Current from p to n sees (400 || 400) + 600 ohms. Half of
    // the current at p returns through the voltage probe with negative sign.
    let floating =
        "floating input\nI1 p n DC 1m AC 7\nR1 p a 400\nVm a 0 0\nR2 p 0 400\nR3 n 0 600";
    let v = transfer(&format!("{floating}\n.tf V(n,p) I1"))?;
    check(v, [800., 800., 800.]);
    let i = transfer(&format!("{floating}\n.tf I(Vm) I1"))?;
    check(i, [-0.5, 800., 800.]);
    let open = transfer("open input\nV1 in 0 1\n.tf I(V1) V1")?;
    assert_eq!(
        (open.gain, open.r_in, open.r_out),
        (0., f64::INFINITY, f64::INFINITY)
    );
    Ok(())
}

#[test]
fn diode_transfer_function_matches_centered_dc_differences() -> Result<()> {
    let deck = parse_spice_str(
        "diode load\nV1 in 0 0.8\nR1 in out 1500\nD1 out 0 1p 25m\nItest 0 out 0\n.tf V(out) V1",
        None,
    )?;
    let mut c = unsafe { deck.build_circuit()? };
    let analysis = deck.tf.unwrap();
    let tf = c.dc_transfer_function(&analysis.output, &analysis.input, &Backend::Sparse)?;
    let branch = c.branch("v1").unwrap().0;
    let out = c.node("out").unwrap().0;
    let mut difference = |name, bias, step, index: usize| -> Result<f64> {
        let plus = c.operating_point(None, Some((name, bias + step)), &Backend::Sparse)?;
        let minus = c.operating_point(None, Some((name, bias - step)), &Backend::Sparse)?;
        Ok((plus[index] - minus[index]) / (2. * step))
    };
    for (actual, fd) in [
        (tf.gain, difference("v1", 0.8, 1e-5, out)?),
        (tf.r_in, -1. / difference("v1", 0.8, 1e-5, branch)?),
        (tf.r_out, difference("itest", 0., 1e-9, out)?),
    ] {
        assert!(
            (actual - fd).abs() <= 1e-4 && (actual / fd - 1.).abs() <= 1e-4,
            "analytic={actual}, FD={fd}"
        );
    }
    Ok(())
}

#[test]
fn invalid_nested_axes_and_transfer_ports_report_errors() {
    for axes in [
        "v1 0 1 1 V1 3 2 -1",
        "v1 0 1 1 i2 0 1",
        "v1 0 1 1 i2 0 1 -1",
        "v1 0 1 1 i2 0 1 1 v3 0 1 1",
    ] {
        assert!(parse_spice_str(&format!("invalid axes\n.dc {axes}"), None).is_err());
    }
    for card in ["v(out) R1", "v(missing) V1", "i(missing) V1", "i(L1) V1"] {
        assert!(transfer(&format!(
            "invalid port\nV1 in 0 1\nR1 in out 100\nL1 out 0 1m\n.tf {card}"
        ))
        .is_err());
    }
}

#[test]
fn ac_inverting_gain_ring() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let reference = b.node("ref");
    b.named_voltage(
        "vref",
        reference,
        GROUND,
        Source::Dc(1.),
        Complex64::new(1., 0.),
    )?;
    // V[i] = 3 (1 - V[i-1]). The unique periodic solution is 3/4.
    let nodes: Vec<_> = (0..101).map(|i| b.node(&format!("n{i}"))).collect();
    for (i, &node) in nodes.iter().enumerate() {
        b.vcvs(
            node,
            GROUND,
            reference,
            nodes[(i + nodes.len() - 1) % nodes.len()],
            3.,
        );
    }
    let c = b.build()?;
    let frequencies: Vec<_> = (1..=41).map(f64::from).collect();
    let run = |workers| c.map_ac_frequencies(&frequencies, None, workers, &Backend::Auto, |p| p.x);
    let serial = run(1)?;
    for (x, parallel) in serial.iter().zip(run(20)?) {
        for (a, b) in x.iter().zip(parallel) {
            assert_eq!(
                (a.re.to_bits(), a.im.to_bits()),
                (b.re.to_bits(), b.im.to_bits())
            );
        }
        for &node in &nodes {
            close(x[node.0].re, 0.75);
            close(x[node.0].im, 0.);
        }
    }
    Ok(())
}

fn step_template(text: &str) -> Result<SpiceTemplate> {
    SpiceTemplate::from_lines(
        text.lines()
            .map(|line| SpiceLine {
                text: line.into(),
                source: None,
            })
            .collect(),
    )
}

fn step_dc(c: &Circuit) -> Result<Vec<f64>> {
    c.set_osdi_workers(1);
    let serial = c.dc(0., &Backend::Auto)?;
    c.set_osdi_workers(20);
    let parallel = c.dc(0., &Backend::Auto)?;
    assert!(serial
        .iter()
        .map(|v| v.to_bits())
        .eq(parallel.iter().map(|v| v.to_bits())));
    Ok(serial)
}

#[test]
fn octave_steps_preserve_integral_leg_counts() -> Result<()> {
    let template = step_template("V1 in 0 1\nR1 in 0 {1k/int(n)}\n.step oct param n 1 16 1")?;
    let legs = [1., 2., 4., 8., 16.];
    assert_eq!(template.grid().axes()[0].1, legs);
    for (i, n) in legs.into_iter().enumerate() {
        let deck = template.point(i)?;
        let c = unsafe { deck.build_circuit()? };
        let x = step_dc(&c)?;
        close(x[c.branch("v1").unwrap().0], -n * 1e-3);
    }
    Ok(())
}

#[test]
fn bare_steps_apply_to_top_level_independent_sources() -> Result<()> {
    let template = step_template(
        "V2 out 0 DC 1 AC 4 PWL(0 3 1n 4)
I1 0 load 9 m=3
R1 load 0 2
V3 other 0 7
.subckt cell n
V2 n 0 5
.ends
X1 local cell
.step V2 list 1 2
.step lin I1 2 1 -1
.step param V3 list 9",
    )?;
    for (i, (volts, amps)) in [(1., 2.), (1., 1.), (2., 2.), (2., 1.)]
        .into_iter()
        .enumerate()
    {
        for deck in [template.point(i)?, template.point_flat(i)?] {
            assert_eq!(deck.ac_polar(0), Some((4., 0.)));
            let c = unsafe { deck.build_circuit()? };
            let x = step_dc(&c)?;
            let v = |name| x[c.node(name).unwrap().0];
            assert_eq!(
                (v("out"), v("load"), v("local"), v("other")),
                (volts, 6. * amps, 5., 7.)
            );
            let out = c.node("out").unwrap();
            let sim = Simulator::new(c, Config::default(), vec![], true)?;
            assert_eq!(sim.voltage(out), 3.);
        }
    }
    Ok(())
}
