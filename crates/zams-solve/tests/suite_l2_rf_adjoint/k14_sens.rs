use std::hint::black_box;
use std::time::{Duration, Instant};
use zams_solve::{linear::Backend, parse_spice_str, Circuit, Complex64 as Z, GROUND};

fn circuit(body: &str) -> Circuit {
    // All test decks use built-in elements.
    unsafe {
        parse_spice_str(body, None)
            .unwrap()
            .build_circuit()
            .unwrap()
    }
}

// Check independent full forward solves (including the new nonlinear bias),
// real and imaginary components together. Exercise an RLC network with
// voltage-source and inductor branch currents, and nonzero source phases.
#[test]
fn dc_and_ac_against_central_differences() {
    let names = [
        "v1.dc",
        "v1.acmag",
        "v1.acphase",
        "i1.dc",
        "i1.acmag",
        "i1.acphase",
        "r1",
        "r2",
        "d1.is",
        "d1.vt",
        "c1",
        "l1",
    ];
    let nominal = [
        0.77, 1.2, 31., 4e-5, 1e-4, -20., 1400., 700., 1e-13, 0.026, 3e-7, 0.012,
    ];
    let build = |p: &[f64; 12]| {
        let [v, vm, vp, i, im, ip, r, s, is, vt, c, l] = *p;
        circuit(&format!("diode filter\n.temp 65\nV1 in 0 DC {v} AC {vm} {vp}\nI1 a 0 DC {i} AC {im} {ip}\nR1 in a {r}\nR2 b 0 {s}\nD1 a 0 {is} {vt}\nC1 b a {c}\nL1 a b {l}\n.option reltol=1e-12 vntol=1e-13 abstol=1e-16"))
    };
    let base = build(&nominal);
    let branch = base.branch("l1").unwrap();
    let output = (branch, GROUND);
    let dc = base.dc_sensitivity(output, &Backend::Auto).unwrap();
    let hz = 1.2e4;
    let ac = base.ac_sensitivity(&[hz], output, &Backend::Auto).unwrap();
    let forward = |p: &[f64; 12]| {
        let mut c = build(p);
        let v = c.operating_point(None, None, &Backend::Auto).unwrap()[branch.0];
        let z = c
            .map_ac_frequencies(&[hz], None, 1, &Backend::Auto, |s| s.x[branch.0])
            .unwrap()[0];
        [Z::new(v, 0.), z]
    };
    let expected = forward(&nominal);
    assert_eq!(ac.points[0].output, expected[1]);
    assert!((dc.points[0].output - expected[0]).abs() < 1e-15);
    let mut worst = 0.0_f64;
    for (i, name) in names.iter().enumerate() {
        let mut hi = nominal;
        let mut lo = nominal;
        let step = nominal[i].abs() * 1e-4;
        hi[i] += step;
        lo[i] -= step;
        let plus = forward(&hi);
        let minus = forward(&lo);
        for (axis, t) in [&dc, &ac].into_iter().enumerate() {
            if axis == 0 && name.contains(".ac") {
                continue;
            }
            let k = t.parameters.iter().position(|p| p.0 == *name).unwrap();
            let got = t.points[0].derivatives[k];
            let fd = (plus[axis] - minus[axis]) * (1. / (hi[i] - lo[i]));
            let relative = if fd.abs() == 0. {
                got.abs()
            } else {
                (got - fd).abs() / fd.abs()
            };
            worst = worst.max(relative);
            assert!(
                relative <= 1e-6,
                "{name} axis {axis}: {got:?} vs {fd:?}, relative {relative:e}"
            );
        }
    }
    println!("Maximum DC/AC central-difference error {worst:.3e}");
}

// Interleave these short solves so both medians see the same changes in
// load on shared runners. Alternate the order to balance cache effects.
fn paired_medians(
    c: &mut Circuit,
    forward: impl Fn(&mut Circuit),
    adjoint: impl Fn(&mut Circuit),
) -> (Duration, Duration) {
    forward(c);
    adjoint(c);
    let mut elapsed = |run: &dyn Fn(&mut Circuit)| {
        let start = Instant::now();
        run(c);
        start.elapsed()
    };
    const SAMPLES: usize = 31;
    let mut primal = [Duration::ZERO; SAMPLES];
    let mut dual = [Duration::ZERO; SAMPLES];
    for i in 0..SAMPLES {
        if i % 2 == 0 {
            primal[i] = elapsed(&forward);
            dual[i] = elapsed(&adjoint);
        } else {
            dual[i] = elapsed(&adjoint);
            primal[i] = elapsed(&forward);
        }
    }
    primal.sort_unstable();
    dual.sort_unstable();
    (primal[SAMPLES / 2], dual[SAMPLES / 2])
}

#[test]
fn thousand_parameter_cost() {
    // 500 series/shunt pairs. A driven line avoids measuring a trivial scalar
    // solve with 1000 duplicate elements or including deck parsing in either time.
    let mut body = String::from("loaded line\nV1 n0 0 DC 1 AC 1\n");
    for i in 0..500 {
        let j = i + 1;
        body.push_str(&format!("R{i} n{i} n{j} 10\nRload{i} n{j} 0 1meg\n"));
    }
    let mut c = circuit(&body);
    let node = c.node("n500").unwrap();
    let backend = Backend::Auto;
    for ac in [false, true] {
        let forward = |c: &mut Circuit| {
            if ac {
                black_box(
                    c.map_ac_frequencies(&[1000.], None, 1, &backend, |p| p.x)
                        .unwrap(),
                );
            } else {
                black_box(c.operating_point(None, None, &backend).unwrap());
            }
        };
        let adjoint = |c: &mut Circuit| {
            let table = if ac {
                c.ac_sensitivity(&[1000.], (node, GROUND), &backend)
            } else {
                c.dc_sensitivity((node, GROUND), &backend)
            }
            .unwrap();
            assert!(table.points[0].derivatives.len() >= 1000);
            black_box(table);
        };
        let (forward, adjoint) = paired_medians(&mut c, forward, adjoint);
        let ratio = adjoint.as_secs_f64() / forward.as_secs_f64();
        let mode = if ac { "AC" } else { "DC" };
        eprintln!("{mode} forward {forward:?}, sensitivity {adjoint:?}, ratio {ratio:.3}");
        if std::env::var_os("CI").is_none() {
            eprintln!("[TIMING_ENFORCED] thousand_parameter_cost {mode}");
            let limit = if cfg!(windows) { 8. } else { 3. };
            assert!(ratio <= limit, "ratio {ratio:.3} > {limit}");
        } else {
            eprintln!("[TIMING_CI_REPORT] thousand_parameter_cost {mode}");
        }
    }
}

#[test]
fn file_source_phasor_and_current_switch_derivatives() -> zams_solve::Result<()> {
    use zams_solve::{CircuitBuilder, Source, Switch};

    // Exercise the registration used by the file source and W front ends.
    let run = |workers, on, branch| -> zams_solve::Result<_> {
        let mut b = CircuitBuilder::new();
        let input = b.node("in");
        let output = b.node("out");
        let sense = b.node("sense");
        let wave = Source::Pwl(vec![(0., 2.), (1., 3.)]);
        b.named_voltage("v1", input, GROUND, wave, Z::new(0., 2.))?;
        b.record_sens_source("v1", Some((2., 450.)))?;
        b.named_current(
            "i2",
            GROUND,
            output,
            Source::Pwl(vec![(0., 0.), (1., 0.)]),
            Z::default(),
        )?;
        b.record_sens_source("i2", None)?;
        b.resistor(input, output, 4.);
        let control = b.voltage(sense, GROUND, Source::Dc(0.));
        b.current(GROUND, sense, Source::Dc(if on { 1. } else { 0. }));
        let switch = Switch {
            p: output,
            n: GROUND,
            control: Some((control, GROUND)),
            ron: 4.,
            roff: 12.,
            threshold: 0.5,
            hysteresis: 0.,
            on: false,
        };
        let index = if branch {
            b.branch_switch(switch).0
        } else {
            b.switch(switch)
        };
        b.record_sens_switch("w1", index)?;
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let ac = c.ac_sensitivity(&[1e3], (output, GROUND), &Backend::Auto)?;
        let dc = c.dc_sensitivity((output, GROUND), &Backend::Auto)?;
        for table in [&ac, &dc] {
            assert!(!table
                .parameters
                .iter()
                .any(|(name, _)| name == "v1.dc" || name.starts_with("i2.")));
        }
        let r: f64 = if on { 4. } else { 12. };
        let gain = r / (4. + r);
        let dr = 8. / (4. + r).powi(2);
        let mut bits = Vec::new();
        for (label, expected) in [
            ("v1.acmag", Z::new(0., gain)),
            ("v1.acphase", Z::new(-2_f64.to_radians() * gain, 0.)),
            ("w1.ron", Z::new(0., if on { dr } else { 0. })),
            ("w1.roff", Z::new(0., if on { 0. } else { dr })),
        ] {
            let j = ac
                .parameters
                .iter()
                .position(|(name, _)| name == label)
                .unwrap();
            let d = ac.points[0].derivatives[j];
            assert!((d - expected).abs() < 1e-14, "{label}: {d:?}");
            bits.push((d.re.to_bits(), d.im.to_bits()));
        }
        Ok(bits)
    };
    for on in [false, true] {
        for branch in [false, true] {
            assert_eq!(run(1, on, branch)?, run(20, on, branch)?);
        }
    }
    Ok(())
}

#[test]
fn waveform_bias_uses_explicit_dc_or_the_time_zero_value() -> zams_solve::Result<()> {
    let c = circuit(
        "waveform bias
V1 a 0 SIN(1 0.5 1meg 0 0 90) AC 1
I1 b 0 PWL(0 2m 1n 3m)
V2 c 0 DC 0 PULSE(4 5 1n 1n 1n 2n 10n)
R1 a b 1000
R2 b c 1000",
    );
    let output = (c.node("b").unwrap(), GROUND);
    let dc = c.dc_sensitivity(output, &Backend::Auto)?;
    let ac = c.ac_sensitivity(&[1000.], output, &Backend::Auto)?;
    for (name, nominal, gain) in [
        ("v1.dc", 1.5, 0.5),
        ("i1.dc", 0.002, -500.),
        ("v2.dc", 0., 0.5),
    ] {
        for (table, derivative) in [(&dc, gain), (&ac, 0.)] {
            let i = table.parameters.iter().position(|p| p.0 == name).unwrap();
            assert_eq!(table.parameters[i].1, nominal);
            assert_eq!(table.points[0].derivatives[i], Z::new(derivative, 0.));
        }
    }
    Ok(())
}
