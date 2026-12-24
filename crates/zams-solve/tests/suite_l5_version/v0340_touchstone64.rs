use std::fmt::Write;
use zams_solve::{passive::touchstone64::*, Complex64 as C};

fn v2(n: usize, headers: &str, rows: &str) -> String {
    format!(
        "[Version] 2.0\n# Hz S RI\n[Number of Ports] {n}\n{headers}\n[Network Data]\n{rows}\n[End]"
    )
}

#[test]
fn one_port_defaults_and_formats() {
    let default = parse_touchstone("! default\n1 0.5 90 ! comment", Some(1)).unwrap();
    assert_eq!(default.references(), [50.]);
    assert_eq!(default.samples()[0].freq_hz, 1e9);
    assert_eq!(default.samples()[0].s, [C::new(0., 0.5)]);
    for (options, pair) in [
        ("hz s ri", "0.3 -0.4"),
        ("hz S mA", "0.5 -53.13010235415598"),
        ("Hz s DB", "-6.020599913279624 -53.13010235415598"),
    ] {
        let d = parse_touchstone(&format!("# {options} r 75\n0 {pair}"), Some(1)).unwrap();
        assert_eq!(d.references(), [75.]);
        assert!((d.samples()[0].s[0] - C::new(0.3, -0.4)).abs() < 1e-12);
    }
}

#[test]
fn two_port_defaults_by_version() {
    let row = "1 1 0 2 0 3 0 4 0";
    let legacy = parse_touchstone(&format!("# Hz S RI\n{row}"), Some(2)).unwrap();
    let modern = parse_touchstone(&v2(2, "", row), Some(2)).unwrap();
    assert_eq!(
        legacy.samples()[0].s,
        [1., 3., 2., 4.].map(|x| C::new(x, 0.))
    );
    assert_eq!(
        modern.samples()[0].s,
        [1., 2., 3., 4.].map(|x| C::new(x, 0.))
    );
}

#[test]
fn two_port_orders() {
    let row = "1 1 0 2 0 3 0 4 0";
    let legacy = parse_touchstone(&format!("# kHz RI\n{row}"), Some(2)).unwrap();
    assert_eq!(legacy.samples()[0].freq_hz, 1000.);
    assert_eq!(legacy.samples()[0].s[2].re, 2.);
    for (order, through) in [("21_12", 2.), ("12_21", 3.)] {
        let d = parse_touchstone(
            &v2(
                2,
                &format!("[Two-Port Data Order] {order}\n[Matrix Format] Full"),
                row,
            ),
            Some(2),
        )
        .unwrap();
        let early = format!("[Two-Port Data Order] {order}\n{}", v2(2, "", row));
        let early = parse_touchstone(&early, Some(2)).unwrap();
        assert_eq!(early.samples()[0].s, d.samples()[0].s);
        assert_eq!(d.samples()[0].s[2].re, through);
        assert_eq!(d.samples()[0].s[1].re, 5. - through);
    }
}

#[test]
fn four_port_wrapped() {
    let d=parse_touchstone("# MHz S RI\n2 1 0 2 0 3 0 4 0\n5 0 6 0 7 0 8 0\n! wrapped\n9 0 10 0 11 0 12 0\n13 0 14 0 15 0 16 0",Some(4)).unwrap();
    assert_eq!(d.samples()[0].freq_hz, 2e6);
    for (i, z) in d.samples()[0].s.iter().enumerate() {
        assert_eq!(z.re, (i + 1) as f64);
    }
}

#[test]
fn triangular_symmetry_and_references() {
    for (format, row) in [
        ("Full", "1 0 2 1 3 0 2 1 4 0 5 0 3 0 5 0 6 0"),
        ("Lower", "1 0\n2 1 4 0\n3 0 5 0 6 0"),
        ("Upper", "1 0 2 1 3 0\n4 0 5 0\n6 0"),
    ] {
        let text = v2(
            3,
            &format!("[Number of Frequencies] 1\n[Reference] 25 50\n75\n[Matrix Format] {format}"),
            &format!("0 {row}"),
        );
        let d = parse_touchstone(&text, None).unwrap();
        assert_eq!(d.references(), [25., 50., 75.]);
        let s = &d.samples()[0].s;
        assert_eq!(
            s.iter().map(|z| z.re).collect::<Vec<_>>(),
            [1., 2., 3., 2., 4., 5., 3., 5., 6.]
        );
        assert_eq!(s[3].im, 1.);
        assert!(check_reciprocity(&d, 0.).reciprocal);
    }
}

// D (a I + b 11^T) D has singular values a + nb and a (multiplicity n-1).
// Diagonal unitary phases exercise complex Jacobi rotations.
fn attenuator(n: usize, a: f64, b: f64) -> Touchstone {
    let mut row = String::from("1");
    for i in 0..n {
        for j in 0..n {
            let z = C::unit_degrees(((i + j) * 90) as f64) * (b + if i == j { a } else { 0. });
            write!(row, " {} {}", z.re, z.im).unwrap();
        }
        row.push('\n');
    }
    parse_touchstone(&v2(n, "[Number of Frequencies] 1", &row), None).unwrap()
}

#[test]
fn large_dense_attenuators() {
    for n in [33, 64] {
        for (a, b) in [(1., 0.), (0.25, 0.5 / n as f64), (0., 1. / n as f64)] {
            let d = attenuator(n, a, b);
            assert_eq!(d.ports(), n);
            let report = check_passivity(&d, 1e-12);
            assert!(report.passive && report.violations.is_empty());
            assert!((report.max_sigma - (a + n as f64 * b)).abs() < 1e-12);
            assert!(check_reciprocity(&d, 0.).reciprocal);
        }
    }
}

#[test]
fn active_isolator_and_worst_frequency() {
    let d = parse_touchstone(
        "# Hz S RI\n1 0 0 1 0 1 0 0 0\n2 0 0 0 1.5 0 0 0 0\n3 0 0 1.2 0 1.2 0 0 0",
        Some(2),
    )
    .unwrap();
    let p = check_passivity(&d, 0.);
    assert!(!p.passive);
    assert_eq!(p.max_sigma, 1.5);
    assert_eq!(p.worst_freq_hz, 2.);
    assert_eq!(p.violations.len(), 2);
    assert_eq!(p.violations[1].freq_hz, 3.);
    let r = check_reciprocity(&d, 0.);
    assert!(!r.reciprocal);
    assert_eq!((r.max_asymmetry, r.worst_freq_hz), (1.5, 2.));
}

#[test]
fn delay_and_steps() {
    let through = |sign: f64| {
        let mut text = String::from("# Hz S MA\n");
        for f in [0., 1., 3., 4., 6., 7.] {
            writeln!(text, "{f} 0 0 1 {} 0 0 0 0", sign * f * 60.).unwrap();
        }
        check_causality_delay(&parse_touchstone(&text, Some(2)).unwrap())
    };
    assert!(through(-1.).causal);
    assert!(!through(1.).causal);
    for row in ["2 1 0", "2 0.1 -90"] {
        let d = parse_touchstone(&format!("0 0.1 0\n1 0.1 0\n{row}"), Some(1)).unwrap();
        assert!(!check_causality_delay(&d).causal);
    }
}

#[test]
fn malformed_inputs() {
    for (text, code) in [
        ("1 NaN 0", "NON_FINITE"),
        ("Inf 0 0", "NON_FINITE"),
        ("1 0 -inf", "NON_FINITE"),
        ("# DB\n0 99999 0", "NON_FINITE"),
        ("1e308 1 0", "NON_FINITE"),
        ("# R 0", "INVALID_REFERENCE"),
        ("# R -1", "INVALID_REFERENCE"),
        ("1 0 0\n1 0 0", "INVALID_FREQUENCY"),
        ("2 0 0\n1 0 0", "INVALID_FREQUENCY"),
        ("-1 0 0", "INVALID_FREQUENCY"),
        ("0 1", "TRUNCATED_DATA"),
        ("0", "TRUNCATED_DATA"),
        ("1 1 0 1 0", "PORT_COUNT_MISMATCH"),
    ] {
        assert_eq!(parse_touchstone(text, Some(1)).unwrap_err().code, code);
    }
    for p in ["Y", "Z", "G", "H"] {
        assert_eq!(
            parse_touchstone(&format!("# Hz {p} RI"), Some(1))
                .unwrap_err()
                .code,
            "UNSUPPORTED_PARAMETER"
        );
    }
    for n in [0, 65] {
        assert_eq!(
            parse_touchstone(&v2(n, "", ""), None).unwrap_err().code,
            "INVALID_PORT_COUNT"
        );
    }
    for (headers, code) in [
        ("[Reference] 50", "REFERENCE_COUNT_MISMATCH"),
        ("[Reference] 50 -1", "INVALID_REFERENCE"),
        ("[Number of Frequencies] 2", "FREQUENCY_COUNT_MISMATCH"),
    ] {
        assert_eq!(
            parse_touchstone(&v2(2, headers, "1 0 0 0 0 0 0 0 0"), None)
                .unwrap_err()
                .code,
            code
        );
    }
    assert_eq!(
        parse_touchstone(&v2(2, "", ""), Some(3)).unwrap_err().code,
        "PORT_COUNT_MISMATCH"
    );
    assert_eq!(
        parse_touchstone(&v2(2, "", "1 0 0"), None)
            .unwrap_err()
            .code,
        "TRUNCATED_DATA"
    );
}

#[test]
fn bit_exact_across_workers() {
    let d = parse_touchstone("# RI\n0 1 2 3 4 5 6 7 8 9 1 2 3 4 5 6 7 8 9", Some(3)).unwrap();
    let measure = || {
        (
            check_passivity(&d, 0.).max_sigma.to_bits(),
            check_reciprocity(&d, 0.).max_asymmetry.to_bits(),
        )
    };
    let expected = measure();
    for workers in 1..=20 {
        std::thread::scope(|scope| {
            let jobs: Vec<_> = (0..workers).map(|_| scope.spawn(measure)).collect();
            for job in jobs {
                assert_eq!(job.join().unwrap(), expected);
            }
        });
    }
}

#[test]
fn complex_hermitian_chain_and_ties() {
    // Hermitian tridiagonal chain with eigenvalues 1 and 1 +/- sqrt(2).
    let s = "1 0 0 1 0 0  0 -1 1 0 1 0  0 0 1 0 1 0";
    let d = parse_touchstone(&format!("# Hz RI\n5 {s}\n6 {s}"), Some(3)).unwrap();
    let p = check_passivity(&d, 0.);
    assert!((p.max_sigma - (1. + 2f64.sqrt())).abs() < 1e-14);
    assert_eq!(p.worst_freq_hz, 5.);
    assert_eq!(p.violations.len(), 2);
    let r = check_reciprocity(&d, 2.);
    assert!(r.reciprocal);
    assert_eq!(r.worst_freq_hz, 5.);
    assert_eq!(r.max_asymmetry, 2.);
}

#[test]
fn extreme_finite_gains() {
    for gain in [1e-250, 1e250] {
        let d = parse_touchstone(&format!("# RI\n0 {gain} 0"), Some(1)).unwrap();
        assert_eq!(check_passivity(&d, 0.).max_sigma, gain);
    }
}

mod nport_simulation {
    use std::{f64::consts::TAU, sync::Arc};
    use zams_solve::{
        linear::Backend,
        passive::{Mode, PassiveModel, MAX_PORTS},
        Complex64 as C, *,
    };

    const RISE: f64 = 1e-10;
    const STEP: f64 = 2e-12;

    fn direct(n: usize) -> Vec<f64> {
        (0..n * n)
            .map(|k| 0.05 * ((k % 7) as f64 - 3.) / (3 * n) as f64)
            .collect()
    }

    // Strong cyclic paths over dense, nonreciprocal coupling. Row and column
    // sums of |S| stay below one, so no passivity correction is needed.
    fn modes(n: usize) -> Vec<Mode> {
        let mode = |pole: C, through: f64, coupling: f64| Mode {
            pole,
            residue: (0..n * n)
                .map(|k| {
                    let (i, j) = (k / n, k % n);
                    let dense = coupling * (1. + 0.4 * ((3 * i + 5 * j) as f64).cos()) / n as f64;
                    let cyclic = if j == (i + 1) % n { through } else { 0. };
                    let im = if pole.im == 0. { 0. } else { 0.3 * dense };
                    C::new(dense + cyclic, im)
                })
                .collect(),
        };
        vec![
            mode(C::new(-TAU * 1e9, 0.), 0.4, 0.1),
            mode(C::new(-TAU * 2e9, TAU * 3e9), 0.05, 0.05),
        ]
    }

    fn fitted(n: usize, delays: Vec<f64>) -> Result<(PassiveModel, Arc<PassiveModel>)> {
        let truth = PassiveModel::from_modes(delays, direct(n), modes(n))?;
        assert_eq!(truth.passivity_scale(), 1.);
        let hz: Vec<_> = (0..=60).map(|k| f64::from(k) * 4e8).collect();
        let data: Vec<_> = hz.iter().flat_map(|&f| truth.scattering(f)).collect();
        let model = PassiveModel::fit(n, &hz, &data, 3, Some(truth.delays()))?;
        Ok((truth, Arc::new(model)))
    }

    fn z0(port: usize) -> f64 {
        25. + port as f64
    }

    fn check_ac(truth: &PassiveModel, model: &Arc<PassiveModel>) -> Result<()> {
        let n = truth.ports();
        let mut b = CircuitBuilder::new();
        let (mut ports, mut incident) = (Vec::new(), Vec::new());
        for i in 0..n {
            let p = b.node(&format!("p{i}"));
            // A matched Norton source fixes the incident wave.
            let a = C::new(0.1 + 0.01 * i as f64, -0.15);
            b.resistor(p, GROUND, z0(i));
            let drive = a * (2. / z0(i).sqrt());
            b.named_current(&format!("drive{i}"), GROUND, p, Source::Dc(0.), drive)?;
            ports.push((p, GROUND, z0(i)));
            incident.push(a);
        }
        b.passive_nport(&ports, model.clone())?;
        let grid = [0., 1.3e8, 1.1e9, 3.05e9, 1.77e10];
        b.build()?
            .map_ac_frequencies(&grid, None, 1, &Backend::Auto, |pt| {
                let s = truth.scattering(pt.frequency_hz);
                for (i, row) in s.chunks_exact(n).enumerate() {
                    let got = pt.x[ports[i].0 .0] * z0(i).sqrt().recip() - incident[i];
                    let want = row
                        .iter()
                        .zip(&incident)
                        .fold(C::default(), |sum, (&s, &a)| sum + s * a);
                    assert!(
                        (got - want).abs() < 1e-8,
                        "{n} ports, row {i}: {got:?} vs {want:?}"
                    );
                }
            })?;
        Ok(())
    }

    // Response of -Re(p)/(s-p) to a unit ramp lasting RISE, t after it starts.
    fn ramp(p: C, t: f64) -> C {
        let exp = |t: f64| {
            let (sin, cos) = (p.im * t).sin_cos();
            C::new(cos, sin) * (p.re * t).exp()
        };
        let m = t.min(RISE);
        ((exp(t) - exp(t - m)) / p - C::new(m, 0.)) / p * (-p.re / RISE)
    }

    fn check_transient(truth: &PassiveModel, model: &Arc<PassiveModel>) -> Result<u64> {
        let n = truth.ports();
        let last = n - 1;
        let mut b = CircuitBuilder::new();
        let src = b.node("src");
        // Launch a unit incident wave into the highest port.
        let level = 2. * z0(last).sqrt();
        b.voltage(src, GROUND, Source::Pwl(vec![(0., 0.), (RISE, level)]));
        let mut ports = Vec::new();
        for i in 0..n {
            let p = b.node(&format!("p{i}"));
            b.resistor(p, if i == last { src } else { GROUND }, z0(i));
            ports.push((p, GROUND, z0(i)));
        }
        let id = b.passive_nport(&ports, model.clone())?;
        let cfg = Config {
            initial_step: STEP,
            max_step: STEP,
            adaptive: false,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let (direct, modes) = (direct(n), modes(n));
        // Both stops fall on the picosecond grid of delayed arrivals.
        for (round, end) in [2e-10, 6e-10].into_iter().enumerate() {
            sim.advance(end)?;
            for (i, &(port, _, z)) in ports.iter().enumerate() {
                let k = i * n + last;
                let exact = |t: f64| {
                    let start = direct[k] * (t / RISE).min(1.);
                    modes.iter().fold(start, |sum, m| {
                        let pair = if m.pole.im == 0. { 1. } else { 2. };
                        sum + pair * (m.residue[k] * ramp(m.pole, t)).re
                    })
                };
                let delay = truth.delays()[i] + truth.delays()[last];
                let t = (end - delay).max(0.);
                let want = exact(t);
                // Delayed waves are held over each step, so they may be
                // displaced in time by up to one step.
                let slack = if delay > 0. {
                    (exact(t + STEP) - want).abs()
                } else {
                    0.
                };
                let incident = if i == last { 1. } else { 0. };
                let got = sim.voltage(port) / z.sqrt() - incident;
                assert!(
                    (got - want).abs() < 1e-4 + slack,
                    "{n} ports, row {i}, {end} s: {got} vs {want}"
                );
            }
            assert!(sim.passive_channel_energy(id) > 0.);
            if round == 0 {
                let mut image = Vec::new();
                sim.save_analog(&mut image)?;
                sim.restart_analog(image.as_slice())?;
            }
        }
        Ok(sim.trajectory_hash)
    }

    fn check(n: usize, delays: Vec<f64>) -> Result<u64> {
        let (truth, model) = fitted(n, delays)?;
        check_ac(&truth, &model)?;
        check_transient(&truth, &model)
    }

    #[test]
    fn wide_networks_fit_and_simulate() -> Result<()> {
        // Run in a stack as small as the Windows main thread's.
        std::thread::Builder::new()
            .stack_size(1 << 20)
            .spawn(|| -> Result<()> {
                for n in [32, 33, 40, MAX_PORTS] {
                    check(n, vec![0.; n])?;
                }
                // Every port has its own reference plane, up to 80 ps away.
                check(40, (1..=40).map(|i| f64::from(i) * 2e-12).collect())?;
                Ok(())
            })
            .unwrap()
            .join()
            .unwrap()
    }

    // The end of the ramp reaches port 1 within a few ulps of a stop. An extra
    // step of about 1e-26 s there used to report -0.041 instead of 0.081.
    #[test]
    fn delayed_arrival_within_roundoff_of_stop() -> Result<()> {
        const GAIN: f64 = 0.081;
        let delays = vec![2e-11, 8e-11];
        let arrival = RISE + (delays[0] + delays[1]);
        let model = Arc::new(PassiveModel::from_modes(
            delays,
            vec![0., 0., GAIN, 0.],
            vec![],
        )?);
        for ulps in -4_i64..=4 {
            let stop = f64::from_bits(arrival.to_bits().wrapping_add_signed(ulps));
            let mut b = CircuitBuilder::new();
            let [src, near, far] = ["src", "near", "far"].map(|name| b.node(name));
            b.voltage(src, GROUND, Source::Pwl(vec![(0., 0.), (RISE, 2.)]));
            b.resistor(src, near, 1.);
            b.resistor(far, GROUND, 1.);
            b.passive_nport(&[(near, GROUND, 1.), (far, GROUND, 1.)], model.clone())?;
            let cfg = Config {
                initial_step: STEP,
                max_step: STEP,
                adaptive: false,
                ..Default::default()
            };
            let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
            // Continue past the stop: a bad endpoint also corrupts the
            // following steps, and an arrival can lie just after it.
            for (round, end) in [stop, stop + 0.5 * STEP, stop + 5. * STEP]
                .into_iter()
                .enumerate()
            {
                while sim.time < end {
                    let (step, _) = sim.step(end)?;
                    let h = step.end - step.start;
                    assert!(h > 1e-20, "{ulps} ulps: {h:e} s step at {}", step.end);
                    let want = GAIN * ((step.end - (arrival - RISE)) / RISE).clamp(0., 1.);
                    let got = sim.voltage(far);
                    assert!(
                        (got - want).abs() < GAIN * STEP / RISE,
                        "{ulps} ulps, {} s: {got} vs {want}",
                        step.end
                    );
                }
                assert_eq!(sim.time, end);
                if round == 0 {
                    let mut image = Vec::new();
                    sim.save_analog(&mut image)?;
                    sim.restart_analog(image.as_slice())?;
                }
            }
        }
        Ok(())
    }

    // Every launched step is held in the delay history and arrives as a small
    // jump. One-step methods used to stop at the first of these jumps with
    // "LTE tolerance at minimum step".
    #[test]
    fn adaptive_steps_cross_delayed_arrivals() -> Result<()> {
        const GAIN: f64 = 0.081;
        const END: f64 = 4e-10;
        const CAP: f64 = 2e-11;
        let pole = C::new(-5e10, 0.);
        for delays in [[2e-11, 8e-11], [1e-10, 0.], [0., 1e-10]] {
            let flight = delays[0] + delays[1];
            for (modal, cap) in [(false, 0.), (true, 0.), (false, CAP)] {
                let (direct, modes) = if modal {
                    let residue = vec![C::default(), C::default(), C::new(GAIN, 0.), C::default()];
                    (vec![0.; 4], vec![Mode { pole, residue }])
                } else {
                    (vec![0., 0., GAIN, 0.], vec![])
                };
                let model = PassiveModel::from_modes(delays.to_vec(), direct, modes)?;
                let model = Arc::new(model);
                for method in [
                    Method::Trapezoidal,
                    Method::TrBdf2,
                    Method::BackwardEuler,
                    Method::SpiceTrap,
                    Method::Gear2,
                ] {
                    // The second step size keeps the mesh off the arrivals.
                    for step in [STEP, 0.83 * STEP] {
                        let case =
                            format!("{method:?}, {delays:?}, {modal}, {cap:e} F, {step:e} s");
                        let mut b = CircuitBuilder::new();
                        let [src, near, far] = ["src", "near", "far"].map(|name| b.node(name));
                        b.voltage(src, GROUND, Source::Pwl(vec![(0., 0.), (RISE, 2.)]));
                        b.resistor(src, near, 1.);
                        b.resistor(far, GROUND, 1.);
                        if cap > 0. {
                            b.capacitor(far, GROUND, cap);
                        }
                        b.passive_nport(&[(near, GROUND, 1.), (far, GROUND, 1.)], model.clone())?;
                        let cfg = Config {
                            initial_step: step,
                            max_step: step,
                            method,
                            ..Default::default()
                        };
                        assert!(cfg.adaptive);
                        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
                        while sim.time < END {
                            sim.step(END).unwrap_or_else(|e| panic!("{case}: {e}"));
                            let t = (sim.time - flight).max(0.);
                            let want = GAIN
                                * if modal {
                                    ramp(pole, t).re
                                } else if cap > 0. {
                                    ramp(C::new(-2. / cap, 0.), t).re
                                } else {
                                    (t / RISE).min(1.)
                                };
                            let got = sim.voltage(far);
                            // A held wave can be displaced by up to one step.
                            assert!(
                                (got - want).abs() < GAIN * step / RISE,
                                "{case}, {} s: {got} vs {want}",
                                sim.time
                            );
                        }
                        // Steps grow back after each arrival. Capacitors and
                        // local modes relax towards each held level, so their
                        // LTE still refines around it.
                        let mesh = (END / step) as usize;
                        let most = if modal || cap > 0. { 12 } else { 2 } * mesh;
                        assert!(
                            sim.stats.accepted as usize <= most,
                            "{case}: {:?}",
                            sim.stats
                        );
                    }
                }
            }
        }
        Ok(())
    }

    // The TR stage of TR-BDF2 enters the accepted charge. Moving its delayed
    // wave for LTE control must not move the endpoint: replaying the accepted
    // mesh without step control has to give the same capacitor voltage.
    #[test]
    fn tr_bdf2_error_control_keeps_the_physical_stage() -> Result<()> {
        const GAIN: f64 = 0.081;
        const END: f64 = 4e-10;
        const CAP: f64 = 2e-11;
        let build = |delays: [f64; 2], step: f64, adaptive: bool| -> Result<_> {
            let model = PassiveModel::from_modes(delays.to_vec(), vec![0., 0., GAIN, 0.], vec![])?;
            let mut b = CircuitBuilder::new();
            let [src, near, far] = ["src", "near", "far"].map(|name| b.node(name));
            b.voltage(src, GROUND, Source::Pwl(vec![(0., 0.), (RISE, 2.)]));
            b.resistor(src, near, 1.);
            b.resistor(far, GROUND, 1.);
            b.capacitor(far, GROUND, CAP);
            b.passive_nport(&[(near, GROUND, 1.), (far, GROUND, 1.)], Arc::new(model))?;
            let cfg = Config {
                initial_step: step,
                max_step: step,
                method: Method::TrBdf2,
                adaptive,
                ..Default::default()
            };
            Ok((Simulator::new(b.build()?, cfg, vec![], true)?, far))
        };
        for delays in [[2e-11, 8e-11], [1e-10, 0.], [0., 1e-10]] {
            for step in [STEP, 0.83 * STEP] {
                let (mut sim, far) = build(delays, step, true)?;
                let (mut replay, _) = build(delays, END, false)?;
                let (mut fine, _) = build(delays, STEP / 40., false)?;
                while sim.time < END {
                    sim.step(END)?;
                    let end = sim.time;
                    replay.step(end)?;
                    assert_eq!(replay.time, end);
                    fine.advance(end)?;
                    let got = sim.voltage(far);
                    let want = replay.voltage(far);
                    assert!(
                        (got - want).abs() < 1e-12,
                        "{delays:?}, {step:e} s, {end}: {got} vs {want}"
                    );
                    let error = (got - fine.voltage(far)).abs();
                    // Launches are held, which delays them by up to one step.
                    assert!(
                        error < 0.5 * GAIN * step / RISE,
                        "{delays:?}, {step:e} s, {end}: off by {error}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn port_limit_is_sixty_four() {
        assert_eq!(MAX_PORTS, 64);
        let fit = |n: usize| {
            let data = vec![C::default(); 2 * n * n];
            PassiveModel::fit(n, &[0., 1e9], &data, 0, Some(&vec![0.; n]))
        };
        assert_eq!(fit(64).unwrap().ports(), 64);
        assert!(fit(65).is_err());
        assert!(PassiveModel::from_modes(vec![0.; 65], vec![0.; 65 * 65], vec![]).is_err());
        assert!(passive::scattering_sigma_max(65, &vec![C::default(); 65 * 65]).is_err());
    }
}
