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
fn issue_1997_latch_cache_and_sweep_use_only_settled_switch_states() -> Result<()> {
    let c = parse_netlist(
        "Vdd vdd 0 5
R1 vdd q 11k
R2 vdd qb 10k
S1 q 0 qb 0 100 1g 2.5 0.2
S2 qb 0 q 0 100 1g 2.5 0.2
.nodeset v(q)=5 v(qb)=0",
    )?;
    let q = c.node("q").unwrap().0;
    let qb = c.node("qb").unwrap().0;
    let mut cached = c.clone();
    let mut cache = DcopCache::new();
    let x = cache.operating_point(&mut cached, None, &Backend::Sparse)?;
    assert_eq!(cached.switch_state_snapshot(), [false, true]);
    close(x[q], 5. * 1e9 / (1e9 + 11e3));
    close(x[qb], 5. / 101.);
    let mut direct = c.clone();
    assert_eq!(direct.operating_point(None, None, &Backend::Sparse)?, x);
    let sweep = c.dc_sweep_values("vdd", &[5., 4.], &Backend::Sparse)?;
    assert_eq!(sweep[0].x, x);
    close(sweep[1].x[qb], 4. / 101.);
    assert_eq!(c.switch_state_snapshot(), [false, false]);

    // Neither state is self-consistent for the self-controlled switch.
    let mut cycle = parse_netlist("I1 0 q 1m\nS1 q 0 q 0 100 1000 0.5 0.1")?;
    assert!(cache
        .operating_point(&mut cycle, None, &Backend::Sparse)
        .is_err());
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

#[test]
fn nested_dc_rebuilt_switches_continue_from_the_first_column() -> Result<()> {
    let mut deck = parse_spice_str(
        "switch grid
Vinner hi 0 2
Vouter lo 0 0
Iload 0 out 1m
S1 out 0 hi lo gate
.model gate SW(Vt=1 Vh=0.5 Ron=10 Roff=1000)
.dc Vinner 2 0 -1 Vouter 0 1.2 0.6",
        None,
    )?;
    let circuit = build_primitives(&deck)?;
    let inner = deck.dc.clone().unwrap();
    let outer = deck.dc2.clone().unwrap();
    let grid = circuit.dc_sweep_nested(&inner, &outer, &Backend::Sparse)?;
    assert_eq!(grid.len(), 9);
    // Row starts see 2, 1.4 and 0.8 V. Only the first forces ON. Every
    // row ends below 0.5 V, so carrying its last state would lose ON.
    let mut anchor = circuit.switch_state_snapshot();
    assert_eq!(anchor, [false]);
    for (row, points) in grid.as_chunks::<3>().0.iter().enumerate() {
        let mut seed = anchor.clone();
        for (col, point) in points.iter().enumerate() {
            deck.set_dc_source(&outer.source, point.outer)?;
            deck.set_dc_source(&inner.source, point.inner)?;
            let mut rebuilt = build_primitives(&deck)?;
            rebuilt.seed_switch_state(&seed)?;
            let x = rebuilt.operating_point(None, None, &Backend::Sparse)?;
            seed = rebuilt.switch_state_snapshot();
            let on = col == 0 || (row == 0 && col == 1);
            assert_eq!(seed, [on]);
            let out = rebuilt.node("out").unwrap().0;
            close(x[out], if on { 0.01 } else { 1. });
            close(point.x[out], x[out]);
            if col == 0 {
                anchor = seed.clone();
            }
        }
    }
    Ok(())
}

#[test]
fn switch_seeds_are_explicit_and_local_to_one_circuit() -> Result<()> {
    let mut deck = parse_spice_str(
        "switch isolation
Vctrl ctl 0 2
Iload 0 out 1m
S1 out 0 ctl 0 gate
.model gate SW(Vt=1 Vh=0.5 Ron=10 Roff=1000)
.dc Vctrl 1 0 -1 Iload 1m 2m 1m",
        None,
    )?;
    let measure = |c: &Circuit| -> Result<f64> {
        Ok(c.dc_mismatch_projected(
            (c.node("out").unwrap(), GROUND),
            &[DcMismatchParameter::Primitive("iload.dc".into())],
            &[[(0, 1.)]],
            None,
            &Backend::Sparse,
        )?
        .output)
    };
    let high = build_primitives(&deck)?;
    close(measure(&high)?, 0.01);
    assert_eq!(high.switch_state_snapshot(), [false]);
    // Reuse the very same source cards for an independent deadband solve.
    deck.set_dc_source("vctrl", 1.)?;
    let cold = build_primitives(&deck)?;
    close(measure(&cold)?, 1.);
    let mut warm = cold.clone();
    warm.seed_switch_state(&[true])?;
    assert!(warm.seed_switch_state(&[]).is_err());
    assert!(warm.seed_switch_state(&[false, false]).is_err());
    let grid = warm.dc_sweep_nested(
        deck.dc.as_ref().unwrap(),
        deck.dc2.as_ref().unwrap(),
        &Backend::Sparse,
    )?;
    let out = warm.node("out").unwrap().0;
    assert_eq!(grid.len(), 4);
    for (point, expected) in grid.iter().zip([0.01, 1., 0.02, 2.]) {
        close(point.x[out], expected);
    }
    // The last column turned OFF only in the sweep's private copy.
    assert_eq!(warm.switch_state_snapshot(), [true]);
    close(measure(&warm)?, 0.01);
    close(measure(&cold)?, 1.);
    close(measure(&build_primitives(&deck)?)?, 1.);
    Ok(())
}

fn transfer(src: &str) -> Result<TransferFunction> {
    let deck = parse_spice_str(src, None)?;
    let analysis = deck.tf.as_ref().unwrap();
    build_primitives(&deck)?.dc_transfer_function(
        &analysis.output,
        &analysis.input,
        &Backend::Sparse,
    )
}

pub(super) fn build_primitives(deck: &SpiceDeck) -> Result<Circuit> {
    // No native libraries can be loaded by these test decks.
    assert!(deck.libraries.is_empty());
    let c = unsafe { deck.build_circuit()? };
    Ok(c)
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

#[test]
fn dcmatch_rebuilt_points_follow_dc_switch_hysteresis() -> Result<()> {
    let run = |workers, list| -> Result<_> {
        let mut deck = parse_spice_str(
            "hysteretic divider
Vdd vdd 0 2
Vin in 0 0
Rtop vdd out 1010
S1 out 0 in 0 swmod
.model swmod SW(Vt=1 Vh=0.5 Ron=10 Roff=1e9)
.dc Vin 2 -0 -1",
            None,
        )?;
        let axis = deck.dc.clone().unwrap();
        let reference = if list {
            // A caller-owned list can visit 1 V on both branches.
            deck.dc = None;
            build_primitives(&deck)?.dc_sweep_values(
                "vin",
                &[2., 1., -0., 1., 2., 1.],
                &Backend::Auto,
            )?
        } else {
            build_primitives(&deck)?.dc_sweep(&axis, &Backend::Auto)?
        };
        assert_eq!(reference[2].value.to_bits(), (-0.0_f64).to_bits());
        // The front end builds the first point before visiting the grid.
        deck.set_dc_source("vin", axis.start)?;
        let mut first = Some(build_primitives(&deck)?);
        let measure = |c: &Circuit| {
            c.set_osdi_workers(workers);
            c.dc_mismatch_projected(
                (c.node("out").unwrap(), GROUND),
                &["rtop", "vin.dc"].map(|name| DcMismatchParameter::Primitive(name.into())),
                &[[(0, 10.)]],
                None,
                &Backend::Auto,
            )
        };
        let mut bits = Vec::new();
        let mut on = None;
        let mut seed = None::<Vec<bool>>;
        for (index, point) in reference.into_iter().enumerate() {
            deck.set_dc_source("vin", point.value)?;
            let mut c = match first.take() {
                Some(c) => c,
                None => build_primitives(&deck)?,
            };
            if let Some(state) = &seed {
                c.seed_switch_state(state)?;
            }
            let out = c.node("out").unwrap();
            let result = measure(&c)?;
            // The projected readout is private. Settle the same bias on
            // this circuit to obtain the seed for the next rebuild.
            c.operating_point(None, None, &Backend::Auto)?;
            seed = Some(c.switch_state_snapshot());
            if index == 1 {
                // A different draw starts cold, even at the same file and line.
                let independent = build_primitives(&deck.clone())?;
                assert!(measure(&independent)?.output > 1.99);
                on = Some(c);
            } else if index == 2 {
                // Re-reading a retained point after turn-off must not rewind the sweep.
                assert!(measure(on.as_ref().unwrap())?.output < 0.02);
            }
            assert_eq!(result.output.to_bits(), point.x[out.0].to_bits());
            assert_eq!(
                result.parameters[1].nominal.to_bits(),
                point.value.to_bits()
            );
            let r = if matches!(index, 2 | 3) { 1e9 } else { 10. };
            let expected = -20. * r / (1010_f64 + r).powi(2);
            let s = result.factors[0].sensitivity;
            assert!((s / expected - 1.).abs() < 1e-9, "{s}");
            bits.push([point.value, result.output, s, result.variance].map(f64::to_bits));
        }
        Ok(bits)
    };
    for list in [false, true] {
        assert_eq!(run(1, list)?, run(20, list)?);
    }
    Ok(())
}

#[test]
fn bare_steps_apply_passive_values_before_multiplicity_and_preserve_parameters() -> Result<()> {
    let deck = ".param r2=9k cl=1p
V1 in 0 1
R1 in out 1k
R2 out 0 1000
C1 out 0 1p ic=0.1 m=2
L1 out b l=1u
CL b 0 {cl/2}
.step R2 list 1k 3k
.step C1 list 4p
.step L1 list 2u
.step CL list 6p";
    // A stream without an upper bound packs the two literal resistors.
    let packed = SpiceTemplate::from_stream(deck.lines().map(|line| (line, None)))?;
    for template in [step_template(deck)?, packed] {
        for (i, resistance) in [1000., 3000.].into_iter().enumerate() {
            for point in [template.point(i)?, template.point_flat(i)?] {
                let args = |name| {
                    &point
                        .elements()
                        .iter()
                        .find(|e| e.name == name)
                        .unwrap()
                        .args
                };
                assert_eq!(args("r2")[0].parse::<f64>().unwrap(), resistance);
                assert_eq!(point.parameters["r2"], 9000.);
                assert_eq!(args("c1")[0].parse::<f64>().unwrap(), 8e-12);
                assert_eq!(&args("c1")[1..], ["ic", "0.1"]);
                assert_eq!(args("l1").last().unwrap().parse::<f64>().unwrap(), 2e-6);
                assert_eq!(args("cl")[0].parse::<f64>().unwrap(), 3e-12);
            }
        }
    }
    Ok(())
}

#[test]
fn bare_passive_steps_follow_parameter_dependencies() -> Result<()> {
    for params in ["cl=1p ceff={cl/2}", "ceff={mid/2} mid={CL} cl=1p"] {
        let deck =
            format!(".param {params}\nV1 in 0 1\nR1 in b 1k\nCL b 0 {{ceff}}\n.step CL list 6p");
        let template = step_template(&deck)?;
        for point in [template.point(0)?, template.point_flat(0)?] {
            assert_eq!(point.parameters["cl"], 6e-12);
            assert_eq!(point.elements()[2].args[0].parse::<f64>().unwrap(), 3e-12);
        }
    }
    Ok(())
}

#[test]
fn bare_passive_steps_reject_a_parameter_used_elsewhere() -> Result<()> {
    let deck = ".param rl=1k\nRL a 0 1k\nR5 b 0 {rl}\n.step rl list 3k";
    for result in [
        step_template(deck),
        SpiceTemplate::from_stream(deck.lines().map(|line| (line, None))),
    ] {
        let err = result.and_then(|t| t.point(0)).unwrap_err();
        let message = err.to_string();
        assert!(
            message.contains("ambiguous") && message.contains(".step param rl"),
            "{err}"
        );
    }
    let template = step_template(&deck.replace(".step rl", ".step param rl"))?;
    for point in [template.point(0)?, template.point_flat(0)?] {
        assert_eq!(point.elements()[0].args, ["1k"]);
        assert_eq!(point.elements()[1].args, ["3000"]);
    }
    Ok(())
}

#[test]
fn bare_steps_reject_unknown_targets_but_allow_free_parameters() -> Result<()> {
    for name in ["foo", "r2", "v2"] {
        let deck = format!("V1 in 0 1\nR1 in 0 1k\n.step {name} list 2");
        let err = step_template(&deck).and_then(|t| t.point(0)).unwrap_err();
        assert!(err.to_string().contains("unknown .step target"), "{err}");
    }
    let deck = step_template("R1 in 0 {load}\n.step load list 2k")?.point(0)?;
    assert_eq!(deck.elements()[0].args, ["2000"]);
    Ok(())
}

#[test]
fn bare_steps_on_waveform_sources_set_only_dc_and_reject_transient_use() -> Result<()> {
    let point = step_template("V1 in 0 PWL(0 0 1n 1)\nR1 in 0 1k\n.step V1 list 2\n.tran 1n 4n")?
        .point(0)?;
    assert_eq!(&point.elements()[0].args[..3], ["dc", "2", "pwl"]);
    let err = point
        .transient_config()
        .expect_err("ignored transient step");
    assert!(
        err.to_string().contains("cannot .step waveform source v1"),
        "{err}"
    );
    Ok(())
}
