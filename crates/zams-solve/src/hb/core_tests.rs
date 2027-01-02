//! Bitwise oracles for the HB transforms and harmonic preconditioner.
use super::*;

#[test]
fn hb_grounded_private_contact_uses_voltage_roundoff_only() {
    let mut g = Matrix::new(3);
    g.add(0, 0, 0.04);
    g.add(0, 1, -0.02);
    g.add(0, 2, 1.);
    g.add(1, 1, 1.);
    g.add(2, 2, 1.);
    let mut c = Matrix::new(3);
    c.add(0, 0, 470e-18);
    c.add(0, 1, -470e-18);
    let mut sample = PhaseSamples {
        roundoff: vec![(0., 0.); 3],
        ..Default::default()
    };
    // Row 1 is a public pin and row 2 is a current unknown.
    let update = |s: &mut PhaseSamples, vntol| {
        s.private_voltage_roundoff([0, 2].into_iter(), |i| i != 2, vntol, &g, &c);
    };
    update(&mut sample, 1e-7);
    let (f, q) = sample.roundoff[0];
    assert!((2.1e-23..2.2e-23).contains(&f));
    assert!((3.3e-37..3.4e-37).contains(&q));
    assert_eq!(sample.roundoff[1..], [(0., 0.); 2]);
    let peak = |a| {
        scaled_block_peak(
            &[Z::new(a, 0.)],
            &[6e-20],
            &sample.roundoff,
            TAU * 1e8,
            1e-11,
        )
    };
    assert!(peak(2e-24) < 1.);
    assert!(peak(1e-22) > 1.);
    update(&mut sample, 1.);
    assert!(sample.roundoff[0].0 < 2.2e-22);
}

#[test]
fn verification_separates_dc_and_uses_each_rows_ac_peak_only_on_fine_grids() {
    let mut e = Evaluation {
        residual: vec![vec![Z::default(); 2]; 4],
        scale: vec![
            vec![0.01, 1.],
            vec![1., 0.1],
            vec![1e-6, 0.2],
            vec![1., 0.2],
        ],
        jacobians: vec![],
        roundoff: vec![(0., 0.); 2],
    };
    let mut check = Verification::default();
    e.residual[2][0].re = 0.5 * VERIFY_RTOL;
    assert_eq!(check.measure(&e, 1., VERIFY_RTOL), 0.5);
    assert!(check.local[2] > 1.);
    assert_eq!(
        scaled_peak(&e.residual, &e.scale, &e.roundoff, 1., VERIFY_RTOL),
        check.local[2]
    );
    e.residual[0][0].re = 0.02 * VERIFY_RTOL;
    assert!(check.measure(&e, 1., VERIFY_RTOL) > 1.);
    e.residual[0][0].re = 0.;
    e.residual[3][1].im = 0.3 * VERIFY_RTOL;
    assert!(check.measure(&e, 1., VERIFY_RTOL) > 1.);
}

fn bits(z: Z) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

#[test]
fn pmos_ideal_supply_has_zero_ac_but_carries_signal_current() -> Result<()> {
    let deck = ".model pm pmos level=1 vto=-0.5 kp=100u rs=0.1
                Vdd vdd 0 1.8
                Vin g 0 dc 1 sin(1 0.05 200meg)
                M1 o g vdd vdd pm w=10u l=0.5u
                RL o 0 3k
                CL o 0 200f";
    let run = |deck: &str, threads| -> Result<_> {
        let c = crate::parse_netlist(deck)?;
        c.set_osdi_workers(threads);
        let hb = c.harmonic_balance(200e6, 9)?;
        let rail = c.node("vdd").unwrap().0;
        let out = c.node("o").unwrap().0;
        let x = &hb.harmonics;
        assert_eq!(x[0][rail].re, 1.8);
        assert!(x[1..].iter().all(|band| band[rail] == Z::default()));
        assert!(x[1][c.branch("vdd").unwrap().0].abs() > 1e-5);
        // Last-period .four of a 100 ns transient with a 5 ps step.
        assert!((x[0][out].re - 0.273733131).abs() < 1e-7);
        assert!((2. * x[1][out].abs() - 0.071855876).abs() < 1e-7);

        let two = crate::parse_netlist(&deck.replace("Vin g", "V2 g x SIN(0 0.02 137meg)\nVin x"))?;
        two.set_osdi_workers(threads);
        let qp = two.harmonic_balance_qp(200e6, 137e6, QpLattice::Diamond { order: 3 })?;
        let rail = two.node("vdd").unwrap().0;
        assert!(qp.harmonics[1..].iter().all(|b| b[rail] == Z::default()));
        assert!(qp.coefficient(1, -1, two.node("o").unwrap()).unwrap().abs() > 1e-3);
        Ok(hb
            .harmonics
            .into_iter()
            .chain(qp.harmonics)
            .flatten()
            .map(bits)
            .collect::<Vec<_>>())
    };
    // A series ammeter or jumper leaves the terminal voltage prescribed.
    for supply in [
        "Vdd vdd 0 1.8",
        "Vsense rail vdd 0\nVdd rail 0 1.8",
        "Rwire vdd rail 0\nVdd rail 0 1.8",
    ] {
        let stage = deck.replace("Vdd vdd 0 1.8", supply);
        assert_eq!(run(&stage, 1)?, run(&stage, 4)?);

        // An ideal connection must also pass a real drive below the bias ULP.
        let weak = crate::parse_netlist(&stage.replace("0 1.8", "0 sin(1.8 1e-20 200meg)"))?;
        let err = weak.harmonic_balance(200e6, 9).unwrap_err();
        assert!(err.to_string().contains("retained AC rounds"), "{err}");
    }

    // Even a milliohm leaves a real AC drop at the device terminal.
    let series = crate::parse_netlist(&deck.replace("Vdd vdd", "Rx rail vdd 1m\nVdd rail"))?;
    let hb = series.harmonic_balance(200e6, 9)?;
    let v = hb.harmonics[1][series.node("vdd").unwrap().0];
    let i = hb.harmonics[1][series.branch("vdd").unwrap().0];
    assert!(v.abs() > 1e-8 && (v - i * 1e-3).abs() < 1e-15);
    Ok(())
}

#[test]
fn implied_zeros_propagate_back_through_open_branches_and_buffered_rails() -> Result<()> {
    // Both chains are listed in the opposite order to propagation. The
    // gate fixes I(Lg) first, and E1 fixes the control voltage of E2.
    let c = crate::parse_netlist(
        "Vg in 0 sin(0.7 10m 100meg)
         Vm in a 0
         Lg a g 8n
         E2 vdd 0 mid 0 2
         E1 mid 0 ref 0 1
         Vref ref 0 0.9
         M1 d g 0 0 nm w=10u l=1u
         Rd vdd d 5k
         .model nm nmos level=1 vto=0.5 kp=300u lambda=0.1",
    )?;
    let (driven, _) = c.driven_hb(1e8, 7, None)?;
    let currents = ["vm", "lg"].map(|name| c.branch(name).unwrap().0);
    let rails = ["mid", "vdd"].map(|name| c.node(name).unwrap().0);
    for open in [driven.open_currents(), driven.dc_open_currents()] {
        assert!(currents.iter().all(|i| open.contains(i)));
    }
    let fixed = driven.dc_rails();
    assert!(rails.iter().all(|i| fixed.contains(i)));
    let run = |threads| -> Result<_> {
        c.set_osdi_workers(threads);
        let hb = c.harmonic_balance(1e8, 7)?;
        for (h, band) in hb.harmonics.iter().enumerate() {
            assert!(currents.iter().all(|&i| band[i] == Z::default()));
            assert!(h == 0 || rails.iter().all(|&i| band[i] == Z::default()));
        }
        let peak = 2. * hb.harmonics[1][c.node("d").unwrap().0].abs();
        assert!((peak - 0.03336446).abs() < 1e-7);
        Ok(hb
            .harmonics
            .into_iter()
            .flatten()
            .map(bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn comparator_rejects_a_sub_ulp_second_harmonic_without_a_fundamental() -> Result<()> {
    use crate::{AnalyticWaveform, CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};

    struct Comparator([Node; 2]);
    impl DeviceEval for Comparator {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.f[1] = -f64::from(p.x[0] > 1.);
            EvalFlags::default()
        }
    }

    let mut b = CircuitBuilder::new();
    let [input, out] = ["input", "out"].map(|name| b.node(name));
    let tone = AnalyticWaveform::parse("sin", &[1., 1e-18, 1e6], 1e-6, 1e-6)?;
    b.current(GROUND, input, Source::Analytic(tone));
    b.resistor(input, GROUND, 1.);
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(Comparator([input, out])));
    let (driven, mut x) = b.build()?.driven_hb(1e6, 3, None)?;
    // At K=3, 1 - 5e-19 cos(2 theta) crosses the threshold twice per
    // half period, but every reconstructed sample rounds to 1.
    assert_eq!(x[0][input.0].re, 1.);
    x[2][input.0].re = -2.5e-19;
    let states = synthesize(&x, verification_size(driven.system.n, true));
    let err = driven.check_nonlinear_inputs(&x, &states).unwrap_err();
    assert!(err.to_string().contains("retained AC rounds"), "{err}");
    Ok(())
}

#[test]
fn quiet_terminal_rejects_remote_drives_waves_and_loads() -> Result<()> {
    let c = crate::parse_netlist(
        "Vin in 0 sin(0 1 1meg)
         Rin in 0 1k
         Vcc vcc 0 1
         L2 vcc m 1u
         R2 m b 1k
         D1 0 b dm
         .model dm d(is=1e-16)",
    )?;
    let (mut driven, mut x) = c.driven_hb(1e6, 3, None)?;
    let b = c.node("b").unwrap();
    let m = c.node("m").unwrap();
    let l = c.branch("l2").unwrap().0;
    x[1][b.0].re = 1e-20;
    x[1][m.0].re = 1e-20;
    assert!(driven.quiet_terminal(&x, b.0));
    x[1][m.0].re = 1e-15;
    assert!(!driven.quiet_terminal(&x, b.0));
    x[1][m.0].re = 1e-20;
    driven.system.drive[0][l].re = 1e-20;
    assert!(!driven.quiet_terminal(&x, b.0));
    driven.system.drive[0][l].re = 0.;
    driven.system.waves[1].push((l, m.0, Z::new(1., 0.)));
    assert!(!driven.quiet_terminal(&x, b.0));
    driven.system.waves[1].clear();
    for pin in [b, m] {
        driven.system.load = Some(load_pull::Boundary::new(&c, [pin, GROUND], 50.)?);
        assert!(!driven.quiet_terminal(&x, b.0));
    }
    Ok(())
}

#[test]
fn open_branch_has_zero_current_at_every_harmonic() -> Result<()> {
    let circuit = |stub: &str| {
        crate::parse_netlist(&format!(
            "V1 in 0 sin(0.4 0.2 1g)
             R1 in out 1k
             R2 out 0 1k
             D1 out 0 dm
             .model dm D(is=1e-14 cjo=5f)
             {stub}"
        ))
    };
    let base = circuit("")?;
    let reference = base.harmonic_balance(1e9, 7)?;
    let out = base.node("out").unwrap().0;
    // The HB front end stamps a sub-ohm resistor as a self-controlled
    // voltage source so its branch current is an explicit unknown.
    for (card, name, pin) in [
        ("Hs out x Hs 0.1", "hs", "out"),
        ("Hs x in Hs 1m", "hs", "in"),
        ("Ls out x 1p", "ls", "out"),
    ] {
        let run = |threads| -> Result<_> {
            let c = circuit(card)?;
            c.set_osdi_workers(threads);
            let hb = c.harmonic_balance(1e9, 7)?;
            for (band, expected) in hb.harmonics.iter().zip(&reference.harmonics) {
                assert_eq!(band[c.branch(name).unwrap().0], Z::default());
                assert!(
                    (band[c.node("x").unwrap().0] - band[c.node(pin).unwrap().0]).abs() < 1e-14
                );
                assert!((band[out] - expected[out]).abs() < 1e-14);
            }
            Ok(hb
                .harmonics
                .into_iter()
                .flatten()
                .map(bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(4)?);
    }

    // The same G row with storage must carry displacement current.
    let loaded = circuit("Hs out x Hs 0.1\nCx x 0 10f")?;
    let band = &loaded.harmonic_balance(1e9, 7)?.harmonics[1];
    let current = band[loaded.branch("hs").unwrap().0];
    let expected = band[loaded.node("x").unwrap().0] * Z::new(0., TAU * 1e9 * 10e-15);
    assert!(expected.abs() > 1e-6 && (current - expected).abs() < 1e-15);

    // Independent currents are on the RHS, outside both sparse matrices.
    let driven = circuit("Hs out x Hs 0.1\nIs x 0 sin(1u 0.2u 1g)")?;
    let hb = driven.harmonic_balance(1e9, 7)?;
    let i = driven.branch("hs").unwrap().0;
    assert!((hb.harmonics[0][i].re - 1e-6).abs() < 1e-15);
    assert!((hb.harmonics[1][i] - Z::new(0., -1e-7)).abs() < 1e-15);
    Ok(())
}

fn detector(stub: &str, second: bool) -> Result<Circuit> {
    let input = if second {
        "V1 in mid sin(0.4 0.2 1g)\nV2 mid 0 sin(0 0.02 1.1g)"
    } else {
        "V1 in 0 sin(0.4 0.2 1g)"
    };
    crate::parse_netlist(&format!(
        "{input}
         R1 in out 1k
         R2 out 0 1k
         D1 out 0 dm
         .model dm D(is=1e-14 cjo=5f)
         {stub}"
    ))
}

#[test]
fn open_resistor_keeps_the_full_driven_spectrum() -> Result<()> {
    for second in [false, true] {
        let solve = |c: &Circuit| -> Result<_> {
            if second {
                Ok(
                    c.harmonic_balance_qp(1e9, 1.1e9, QpLattice::Diamond { order: 7 })?
                        .harmonics,
                )
            } else {
                Ok(c.harmonic_balance(1e9, 7)?.harmonics)
            }
        };
        let base = detector("", second)?;
        let reference = solve(&base)?;
        let out = base.node("out").unwrap().0;
        for stub in ["Rs out x 0.1", "Hs x out Hs 0.1"] {
            let c = detector(stub, second)?;
            let x = c.node("x").unwrap().0;
            let run = |threads| -> Result<_> {
                c.set_osdi_workers(threads);
                let h = solve(&c)?;
                assert_eq!(h.len(), reference.len());
                for (band, expected) in h.iter().zip(&reference) {
                    assert_eq!(bits(band[out]), bits(expected[out]), "{stub}");
                    assert_eq!(band[x], band[out]);
                    if let Some(i) = c.branch("hs") {
                        assert_eq!(band[i.0], Z::default());
                    }
                }
                Ok(h.into_iter().flatten().map(bits).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(4)?);
        }
    }

    Ok(())
}

#[test]
fn qp_open_branch_can_drive_a_voltage_observer() -> Result<()> {
    // A voltage observer prevents separating the tip, but contributes
    // no current to its KCL. QPHB still needs an exactly zero branch.
    let observed = detector("Hs out x Hs 0.1\nEbuf copy 0 x 0 1", true)?;
    let qp = observed.harmonic_balance_qp(1e9, 1.1e9, QpLattice::Diamond { order: 7 })?;
    for band in qp.harmonics {
        assert_eq!(band[observed.branch("hs").unwrap().0], Z::default());
        let [out, copy] = ["out", "copy"].map(|name| band[observed.node(name).unwrap().0]);
        assert!((out - copy).abs() < 1e-14);
    }

    Ok(())
}

#[test]
fn open_resistor_retains_probe_and_noise_currents() -> Result<()> {
    use crate::floquet::{NoiseSource, NoiseSpectrum};

    // A PAC test current injected at the open tip flows through the resistor.
    // Conversely its own series noise is visible only across the resistor.
    let c = detector("Rs out x 0.1", false)?;
    let (out, x) = (c.node("out").unwrap(), c.node("x").unwrap());
    let hb = c.harmonic_balance(1e9, 7)?;
    let mut rhs = vec![Z::default(); hb.harmonics[0].len()];
    rhs[x.0].re = 1.;
    let pac = c.hb_pac(&hb, 1e6, &rhs)?;
    assert!((pac[7][x.0] - pac[7][out.0] - Z::new(0.1, 0.)).abs() < 1e-12);

    let noise = |pin| {
        c.hb_pnoise(&hb, 1e6, pin, |_, _| {
            Ok(vec![NoiseSource::between(out, x, NoiseSpectrum::White(1.))])
        })
    };
    assert_eq!(noise((out, GROUND))?.output_psd, 0.);
    assert!((noise((x, out))?.output_psd - 0.01).abs() < 1e-15);
    Ok(())
}

#[test]
fn load_pull_keeps_both_series_branch_currents() -> Result<()> {
    // The diode forces the Newton path without changing the ideal drive.
    let c = crate::parse_netlist(
        "V1 in 0 sin(0 0.1 1g)
         D1 in 0 dm
         .model dm D(is=1e-14)
         L1 in p 1n
         Hs n 0 Hs 0.1",
    )?;
    let [p, n] = ["p", "n"].map(|name| c.node(name).unwrap());
    let [l, r] = ["l1", "hs"].map(|name| c.branch(name).unwrap().0);
    // Check the boundary itself before its harmonic wave stamps are installed.
    let (mut driven, _) = c.driven_hb(1e9, 7, None)?;
    let open = driven.open_currents();
    assert!(open.contains(&l) && open.contains(&r));
    driven.system.load = Some(load_pull::Boundary::new(&c, [p, GROUND], 50.)?);
    assert_eq!(driven.open_currents(), [r]);
    driven.system.load = Some(load_pull::Boundary::new(&c, [p, n], 50.)?);
    assert!(driven.open_currents().is_empty());

    let run = |threads| -> Result<_> {
        c.set_osdi_workers(threads);
        let point = c.harmonic_balance_load_pull(1e9, (p, n), 50., &[Z::default(); 7])?;
        let expected = Z::new(0., -0.05) / Z::new(50.1, TAU);
        assert_eq!(point.load_current[0], Z::default());
        for i in [
            point.load_current[1],
            point.orbit.harmonics[1][l],
            point.orbit.harmonics[1][r],
        ] {
            assert!((i - expected).abs() < 1e-15, "{i:?}");
        }
        Ok(point
            .orbit
            .harmonics
            .into_iter()
            .flatten()
            .chain(point.load_current)
            .map(bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn charge_knee_alias_budget_excludes_dc_and_other_jacobians() {
    let check = |knee, dc, error| {
        let pair = |v, delta| (Z::new(v, 0.), Z::new(v + delta, 0.));
        pac::unresolved(
            1.,
            knee,
            [pair(1., dc), pair(1e-3, 0.), pair(0., error)].into_iter(),
        )
    };
    assert_eq!(check(true, 0., 1e-10), None);
    assert_eq!(check(false, 0., 1e-10), Some(2));
    assert_eq!(check(true, 0., 2e-9), Some(2));
    assert_eq!(check(true, 2e-8, 0.), Some(0));
}

#[test]
fn two_tone_conversion_through_diode_knee() -> Result<()> {
    let run = |threads, fc| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "V1 a a1 SIN(0.5 5m 1meg) AC 1
             V2 a1 0 SIN(0 5m 1.1meg)
             R1 a b 1k
             C1 b 0 100p
             D1 b 0 dm
             .model dm d(is=1e-14 cjo=2p fc={fc} tnom=27)"
        ))?;
        c.set_osdi_workers(threads);
        let b = c.node("b").unwrap();
        let orbit = c.harmonic_balance_qp(1e6, 1.1e6, QpLattice::Diamond { order: 5 })?;
        let pac = c.hb_qpac(&orbit, 130e3, &c.ac_rhs(None)?)?;
        let pxf = c.hb_qpxf(&orbit, 130e3, (b, GROUND))?;
        let center = pac.len() / 2;
        let gain = pac[center][b.0];
        assert!((pxf.points[center].gains[0] - gain).abs() < 1e-10);
        Ok((
            gain,
            pac.into_iter()
                .flatten()
                .chain(pxf.points.into_iter().flat_map(|p| p.gains))
                .map(bits)
                .collect::<Vec<_>>(),
        ))
    };
    let (gain, result) = run(1, 0.5)?;
    assert_eq!(result, run(4, 0.5)?.1);
    assert!((gain - run(1, 0.8)?.0).abs() < 1e-6);
    Ok(())
}

#[test]
fn diode_knee_conversion_noise_and_charge_sensitivity() -> Result<()> {
    let circuit = |pump: &str, vj: f64| {
        crate::parse_netlist(&format!(
            "V1 a 0 SIN(0.5 {pump} 1meg) AC 1
             R1 a b 1k
             C1 b 0 100p
             D1 b 0 dm
             .model dm d(is=1e-14 cjo=2p vj={vj} tnom=27)"
        ))
    };
    // Complex center gain and one-sided PSD from time-domain shooting.
    for (pump, low, gain, expected_psd) in [
        ("5m", 3, Z::new(0.913329342, -0.070478075), 1.452490498e-17),
        ("50m", 7, Z::new(0.881137167, -0.065813642), 1.382361464e-17),
    ] {
        let y = |vj| -> Result<_> {
            let c = circuit(pump, vj)?;
            let b = c.node("b").unwrap();
            Ok(c.harmonic_balance(1e6, 31)?.harmonics[1][b.0])
        };
        let step = 1e-5;
        let fd = (y(1. + step)? - y(1. - step)?) * (0.5 / step);
        let run = |threads, k| -> Result<_> {
            let c = circuit(pump, 1.)?;
            c.set_osdi_workers(threads);
            let b = c.node("b").unwrap();
            let probe = (b, GROUND);
            let orbit = c.harmonic_balance(1e6, k)?;
            let pac = c.hb_pac(&orbit, 130e3, &c.ac_rhs(None)?)?;
            let pxf = c.hb_pxf(&orbit, 130e3, probe)?;
            assert!((pac[k][b.0] - gain).abs() < 1e-7, "{:?}", pac[k][b.0]);
            assert!((pxf.points[k].gains[0] - pac[k][b.0]).abs() < 1e-10);
            let noise = c.hb_pnoise_devices(&orbit, 130e3, [probe; 2])?;
            let psd = noise.output_psd[0][0];
            assert!((psd.re / expected_psd - 1.).abs() < 1e-7, "{psd:?}");
            let readouts: &[usize] = if k == low { &[1] } else { &[1, 3] };
            let sens = c.hb_sensitivities(&orbit, readouts, probe)?;
            let j = sens.parameters.iter().position(|p| p.0 == "d1.vj").unwrap();
            let dvj = sens.points[0].derivatives[j];
            assert!((dvj - fd).abs() < 2e-6 * fd.abs(), "{dvj:?} vs {fd:?}");
            Ok(pac
                .into_iter()
                .flatten()
                .chain(pxf.points.into_iter().flat_map(|p| p.gains))
                .chain([psd])
                .chain(sens.points.into_iter().flat_map(|p| p.derivatives))
                .map(bits)
                .collect::<Vec<_>>())
        };
        for k in [low, 31] {
            assert_eq!(run(1, k)?, run(4, k)?);
        }
    }
    Ok(())
}

// Integrate the complex peak phasor on the actual TR-BDF2 shooting mesh.
// The last interval can be shorter than the requested step.
pub(super) fn shooting_peak(
    circuit: Circuit,
    period: f64,
    harmonic: usize,
    probe: impl Fn(&[f64]) -> f64,
) -> Result<Z> {
    use crate::floquet::{ForcedOrbit, Shooting};

    let sim = Simulator::new(
        circuit,
        Config {
            method: crate::Method::TrBdf2,
            initial_step: 1e-9,
            max_step: 1e-9,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let orbit = ForcedOrbit::shoot(
        &sim,
        Shooting {
            period,
            max_newton: 10,
            atol: 1e-12,
            rtol: 1e-10,
        },
    )?;
    // A constant integrates to zero at nonzero harmonics. Remove the bias
    // before quadrature so mesh spacing errors cannot leak it into the AC.
    let mut samples = orbit.samples();
    let (start, initial) = samples.next().unwrap();
    let bias = probe(initial);
    let mut peak = Z::default();
    let mut previous = (start, Z::default());
    for (t, x) in samples {
        let (s, c) = (-TAU * harmonic as f64 * t / period).sin_cos();
        let value = Z::new(c, s) * (probe(x) - bias);
        peak += (previous.1 + value) * ((t - previous.0) / period);
        previous = (t, value);
    }
    Ok(peak)
}

#[test]
fn driven_hb_reltol_controls_threshold_crossing_truncation() -> Result<()> {
    let deck = "V1 g 0 SIN(0.6 0.3 1meg)
                Vdd vdd 0 3
                M1 d g 0 0 mn w=10u l=1u
                Rd vdd d 500
                .model mn nmos(level=1 vto=0.5 kp=200u)";
    let strict = crate::parse_netlist(&format!("{deck}\n.options reltol=1e-6"))?;
    let err = strict.harmonic_balance(1e6, 31).unwrap_err();
    assert!(err.to_string().contains("exceeds tolerance 1e-6"), "{err}");

    // At K=31 the defect is about 9.807e-6. Even loose absolute tolerances
    // must not mask it when RELTOL / 10 is just below that value.
    let tight = crate::parse_netlist(&format!(
        "{deck}\n.options reltol=9e-5 abstol=1e-5 vntol=1e-3"
    ))?;
    let err = tight.harmonic_balance(1e6, 31).unwrap_err();
    assert!(err.to_string().contains("exceeds tolerance 9e-6"), "{err}");

    let loose = crate::parse_netlist(&format!("{deck}\n.options reltol=1e-2"))?;
    let err = loose.harmonic_balance(1e6, 9).unwrap_err();
    assert!(err.to_string().contains("exceeds tolerance 1e-4"), "{err}");
    loose.harmonic_balance(1e6, 15)?;
    let reference = crate::parse_netlist(deck)?;
    let drain = reference.probe_node("d").unwrap().0;
    let shot = shooting_peak(reference, 1e-6, 1, |x| x[drain])?;
    let run = |workers| -> Result<_> {
        let c = crate::parse_netlist(deck)?;
        c.set_osdi_workers(workers);
        let err = c.harmonic_balance(1e6, 15).unwrap_err();
        assert!(err.to_string().contains("exceeds tolerance 1e-5"), "{err}");
        let hb = c.harmonic_balance(1e6, 31)?;
        // First harmonic of 3 - 0.5 * max(0.1 + 0.3 sin(theta), 0)^2.
        let peak = hb.harmonics[1][c.probe_node("d").unwrap().0] * 2.;
        assert!((peak - Z::new(0., 0.0372518812)).abs() < 2e-8, "{peak:?}");
        assert!((peak - shot).abs() < 2e-8, "{peak:?} vs {shot:?}");
        Ok(hb
            .harmonics
            .into_iter()
            .flatten()
            .map(bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

// Uncached transform, computing each angle at the point of use. Preserve
// the original butterfly order and odd-grid DC subtraction.
fn reference_fft(x: &mut [Z], synthesis: bool) {
    let n = x.len();
    if n.is_power_of_two() {
        for i in 1..n {
            let j = i.reverse_bits() >> (usize::BITS - n.trailing_zeros());
            if i < j {
                x.swap(i, j);
            }
        }
        let mut width = 2;
        while width <= n {
            let half = width / 2;
            for j in 0..half {
                let angle = TAU * j as f64 / width as f64;
                let w = phase(if synthesis { angle } else { -angle });
                for block in x.chunks_exact_mut(width) {
                    let (a, b) = (block[j], w * block[j + half]);
                    block[j] = a + b;
                    block[j + half] = a - b;
                }
            }
            width *= 2;
        }
    } else {
        let input = x.to_vec();
        let sign = if synthesis { 1. } else { -1. };
        for (k, out) in x.iter_mut().enumerate() {
            let dc = if !synthesis && k != 0 {
                input[0]
            } else {
                Z::default()
            };
            *out = Z::default();
            for (j, &z) in input.iter().enumerate() {
                *out += (z - dc) * phase(sign * TAU * (k * j % n) as f64 / n as f64);
            }
        }
    }
    if !synthesis {
        for z in x {
            *z = *z * (1. / n as f64);
        }
    }
}

#[test]
fn fft_matches_uncached_bits_in_both_directions() {
    for n in [
        0, 1, 2, 3, 7, 16, 17, 64, 65, 128, 257, 1024, 2048, 8192, 16384,
    ] {
        let input: Vec<_> = (0..n)
            .map(|j| match j % 5 {
                0 => Z::new(-0., 0.),
                1 => Z::new(0., -0.),
                _ => Z::new(j as f64 / 7. - 9., (j % 17) as f64 / 13.),
            })
            .collect();
        for synthesis in [false, true] {
            let mut expected = input.clone();
            reference_fft(&mut expected, synthesis);
            for _ in 0..2 {
                let mut actual = input.clone();
                fft(&mut actual, synthesis);
                for (i, (&a, &e)) in actual.iter().zip(&expected).enumerate() {
                    assert_eq!(bits(a), bits(e), "n={n} synthesis={synthesis} bin={i}");
                }
            }
        }
    }
}

#[test]
fn selected_rows_and_balance_preserve_zero_signs() {
    let x = vec![
        vec![Z::new(2., 0.), Z::new(-0., -0.), Z::new(1., 0.)],
        vec![Z::new(-0.4, 1.), Z::new(-0., 0.), Z::new(1e-22, -0.)],
    ];
    for n in [16, verification_size(16, false)] {
        let states = synthesize(&x, n);
        let mut bins = vec![Z::default(); n];
        for row in [2, 0, 1] {
            let mut expected = vec![Z::default(); n];
            expected[0] = x[0][row];
            expected[1] = x[1][row];
            expected[n - 1] = x[1][row].conj();
            reference_fft(&mut expected, true);
            synthesize_row(&x, row, &mut bins);
            for ((sample, &actual), &z) in states.iter().zip(&bins).zip(&expected) {
                assert_eq!(bits(actual), bits(z));
                assert_eq!(sample[row].to_bits(), z.re.to_bits());
            }
        }
        assert!(states
            .iter()
            .any(|s| s[1].to_bits() == (-0.0_f64).to_bits()));
        let mut column = vec![vec![Z::default(); 3]; n / 2 + 1];
        let residual =
            balance_with_frequency_column(&states, &states, n / 2, TAU, Some(&mut column));
        for row in 0..3 {
            let mut f: Vec<_> = states.iter().map(|s| Z::new(s[row], 0.)).collect();
            let mut q: Vec<_> = states
                .iter()
                .map(|s| Z::new(s[row] - states[0][row], 0.))
                .collect();
            reference_fft(&mut f, false);
            reference_fft(&mut q, false);
            for h in 0..=n / 2 {
                let displacement = Z::new(0., TAU * h as f64) * q[h];
                assert_eq!(bits(column[h][row]), bits(displacement));
                assert_eq!(bits(residual[h][row]), bits(f[h] + displacement));
            }
        }
    }
}

fn matrix(dim: usize, entries: &[(usize, usize, f64)]) -> Matrix {
    let mut m = Matrix::new(dim);
    for &(i, j, v) in entries {
        m.add(i, j, v);
    }
    m
}

#[test]
fn changing_csr_slots_and_shared_factors_match_fresh_gathers_bitwise() -> Result<()> {
    // Include a load border absent from the sampled Jacobians.
    let pattern = matrix(
        4,
        &[
            (0, 0, 1.),
            (0, 1, 1.),
            (1, 0, 1.),
            (1, 1, 1.),
            (1, 2, 1.),
            (2, 2, 1.),
            (2, 3, 1.),
            (3, 2, 1.),
            (3, 3, 1.),
        ],
    );
    let mut blocks = Blocks::new(&pattern, 2)?;
    blocks.extend(3)?;
    // Equal nnz with changed row boundaries and column numbers, an entry
    // outside the target pattern, and a cancellation sensitive to order.
    let mut samples = vec![
        (
            matrix(3, &[(0, 0, 4.), (0, 1, 1e16), (1, 1, 5.), (2, 2, 7.)]),
            matrix(3, &[(0, 1, 0.1), (2, 2, 0.3)]),
        ),
        (
            matrix(3, &[(0, 0, 3.), (0, 1, 1.), (1, 0, -1.), (2, 2, 8.)]),
            matrix(3, &[(1, 1, 0.7), (2, 0, 0.4)]),
        ),
        (
            matrix(3, &[(0, 0, 1.), (0, 1, -1e16), (1, 1, 4.), (2, 2, 9.)]),
            matrix(3, &[(0, 0, 0.2), (1, 2, -0.6)]),
        ),
    ];
    samples[1].0.freeze();
    samples[2].1.freeze();
    let waves = vec![vec![(3, 3, Z::new(1., 0.))]; 4];
    let omega = |h| h as f64 * TAU;
    for _ in 0..3 {
        let mut expected = Vec::new();
        for (j, col) in blocks.pattern.col_ptr.windows(2).enumerate() {
            for &i in &blocks.pattern.row_idx[col[0]..col[1]] {
                let (mut g, mut c) = (0., 0.);
                if i < 3 && j < 3 {
                    for (jf, jq) in &samples {
                        g += jf.get(i, j);
                        c += jq.get(i, j);
                    }
                }
                expected.push(Z::new(g / samples.len() as f64, c / samples.len() as f64));
            }
        }
        blocks.factor(2, &samples, &waves, omega)?;
        for (&(g, c), &z) in blocks.mean.iter().zip(&expected) {
            assert_eq!(bits(Z::new(g, c)), bits(z));
        }
        for (h, block) in blocks.factors.iter().enumerate() {
            let mut a: Vec<_> = expected
                .iter()
                .map(|z| Z::new(z.re, omega(h) * z.im))
                .collect();
            *a.last_mut().unwrap() += waves[h][0].2;
            let mut fresh = ComplexGpLu::analyze(&blocks.pattern)?;
            fresh.factor(&a)?;
            let mut rhs = [Z::new(-1., 0.25); 4];
            let mut reference = rhs;
            fresh.solve(&mut reference, &mut [Z::default(); 4]);
            block.lu.solve(&mut rhs, &mut [Z::default(); 4]);
            assert_eq!(rhs.map(bits), reference.map(bits));
        }
        samples.rotate_left(1);
    }
    Ok(())
}

// Use fresh circuits for all four runs. The reference uses allocating circuit
// samples and matrix products, so it cannot observe the candidate's buffers.
fn four_way(run: impl Fn(&DrivenSystem, Spectrum, bool) -> Result<Vec<u64>>) -> Result<()> {
    let solve = |workers, reuse| {
        let mut b = crate::CircuitBuilder::new();
        let input = b.node("in");
        let out = b.node("out");
        let idle = b.node("idle");
        let f = 1048576.;
        let drive = crate::AnalyticWaveform::parse("sin", &[0.35, 0.06, f], 1e-9, 1.)?;
        b.voltage(input, GROUND, Source::Analytic(drive));
        b.resistor(input, out, 1000.);
        b.diode(out, GROUND, 1e-9, 0.035);
        b.nonlinear_capacitor(crate::NonlinearCapacitor::new(out, GROUND, 1e-12, 0.5));
        b.resistor(idle, GROUND, 2.);
        let circuit = b.build()?;
        circuit.set_osdi_workers(workers);
        let (driven, mut seed) = circuit.driven_hb(f, 7, None)?;
        assert_eq!(driven.system.workers.len(), workers);
        seed[0][idle.0] = Z::new(-0., 0.);
        seed[1][idle.0] = Z::new(-0., 0.);
        seed[1][out.0] = Z::new(0.012, -0.019);
        seed[3][out.0] = Z::new(-0.004, 0.003);
        run(&driven, seed, reuse)
    };
    let baseline_1t = solve(1, false)?;
    let baseline_20t = solve(20, false)?;
    let candidate_1t = solve(1, true)?;
    let candidate_20t = solve(20, true)?;
    assert!(!baseline_1t.is_empty());
    for (name, actual) in [
        ("baseline 20T", baseline_20t),
        ("candidate 1T", candidate_1t),
        ("candidate 20T", candidate_20t),
    ] {
        assert_eq!(actual.len(), baseline_1t.len(), "{name}");
        for (i, (&a, &b)) in actual.iter().zip(&baseline_1t).enumerate() {
            assert_eq!(a, b, "{name} vs baseline 1T at word {i}");
        }
    }
    Ok(())
}

fn reference_states(x: &[Vec<Z>], n: usize) -> Vec<Vec<f64>> {
    let mut states = vec![vec![0.; x[0].len()]; n];
    for row in 0..x[0].len() {
        let mut bins = vec![Z::default(); n];
        bins[0] = x[0][row];
        for h in 1..x.len() {
            bins[h] = x[h][row];
            bins[n - h] = x[h][row].conj();
        }
        reference_fft(&mut bins, true);
        for (state, z) in states.iter_mut().zip(bins) {
            state[row] = z.re;
        }
    }
    states
}

fn grid_bits(grid: &PhaseGrid) -> impl Iterator<Item = u64> + '_ {
    [&grid.states, &grid.flow, &grid.charge]
        .into_iter()
        .flatten()
        .flatten()
        .map(|v| v.to_bits())
}

// Evaluate each AC scale as a separate scalar sum. This also checks that
// worker-local maxima and roundoff floors are reset between evaluations.
fn reference_samples(
    system: &System,
    x: &[Vec<Z>],
    mode: SampleMode,
    grid: &mut PhaseGrid,
) -> Result<PhaseSamples> {
    grid.states = reference_states(x, system.n);
    let batches = sample_grid(&system.workers, &grid.states, Vec::new(), |c, s, batch| {
        let (flow, scale, _) = c.terminal_balance(0., s, DcTerms::CLEAN, true)?;
        let charge = c.charges(s)?;
        let jac = if mode == SampleMode::LineSearch {
            None
        } else {
            Some(c.transient_jacobians(0., s)?)
        };
        batch.push((flow, charge, scale, jac));
        Ok(())
    })?;
    let dim = x[0].len();
    let mut scale = vec![vec![0.; dim]; x.len() + 1];
    scale[0] = system.dc_drive.iter().map(|v| v.abs()).collect();
    scale[system.drive_bin] = system.drive[0].iter().map(|z| z.abs()).collect();
    let mut roundoff = vec![(0_f64, 0_f64); dim];
    if mode != SampleMode::LineSearch {
        for h in 1..x.len() {
            system.add_branch_magnitudes(h, &x[h], &mut scale[h]);
            for (floor, &s) in roundoff.iter_mut().zip(&scale[h]) {
                floor.0 += 16. * f64::EPSILON * s;
            }
        }
    }
    let mut jacobians = Vec::new();
    grid.flow.clear();
    grid.charge.clear();
    for (s, (f, q, peaks, jac)) in grid.states.iter().zip(batches.into_iter().flatten()) {
        grid.flow.push(f);
        grid.charge.push(q);
        for (peak, v) in scale[0].iter_mut().zip(peaks) {
            *peak = peak.max(v);
        }
        if let Some((g, c)) = jac {
            for (i, floor) in roundoff.iter_mut().enumerate() {
                let dc = |m: &Matrix| m.row(i).iter().map(|&(j, v)| (v * s[j]).abs()).sum::<f64>();
                floor.0 = floor.0.max(16. * f64::EPSILON * dc(&g));
                floor.1 = floor.1.max(16. * f64::EPSILON * dc(&c));
                for h in 1..x.len() {
                    let ac = |m: &Matrix| {
                        m.row(i)
                            .iter()
                            .map(|&(j, v)| (v * x[h][j].abs()).abs())
                            .sum::<f64>()
                    };
                    scale[h][i] = scale[h][i].max(ac(&g) + system.omega * h as f64 * ac(&c));
                }
            }
            if mode == SampleMode::Newton {
                jacobians.push((g, c));
            }
        }
    }
    Ok(PhaseSamples {
        jacobians,
        scale,
        roundoff,
        ..Default::default()
    })
}

#[test]
fn hb_sample_phase_four_way_zero_ulp() -> Result<()> {
    four_way(|driven, mut x, reuse| {
        let system = &driven.system;
        let mut grid = PhaseGrid::default();
        let mut words = Vec::new();
        for mode in [
            SampleMode::Newton,
            SampleMode::LineSearch,
            SampleMode::Verify,
            SampleMode::Newton,
        ] {
            let sample = if reuse {
                system.phase_samples(&x, 1., mode, system.n, &mut grid)?
            } else {
                reference_samples(system, &x, mode, &mut grid)?
            };
            words.extend(grid_bits(&grid));
            words.extend(sample.scale.iter().flatten().map(|v| v.to_bits()));
            words.extend(
                sample
                    .roundoff
                    .iter()
                    .flat_map(|(f, q)| [f.to_bits(), q.to_bits()]),
            );
            for (g, c) in sample.jacobians {
                for matrix in [g, c] {
                    for row in 0..matrix.dim() {
                        words.extend(matrix.row(row).iter().map(|(_, v)| v.to_bits()));
                    }
                }
            }
            // Overwrite a formerly nonzero direction with signed zeros.
            for z in x[1..].iter_mut().flatten() {
                *z = Z::new(-0., 0.);
            }
        }
        assert!(words.contains(&(-0.0_f64).to_bits()));
        Ok(words)
    })
}

#[test]
fn hb_gmres_scratch_four_way_zero_ulp() -> Result<()> {
    four_way(|driven, x, reuse| {
        let system = &driven.system;
        let states = reference_states(&x, system.n);
        let jacobians: Vec<_> =
            sample_grid(&system.workers, &states, Vec::new(), |c, s, batch| {
                batch.push(c.transient_jacobians(0., s)?);
                Ok(())
            })?
            .into_iter()
            .flatten()
            .collect();
        let mut blocks = Blocks::new(&driven.jacobian.0, x.len())?;
        system.factor(&mut blocks, &jacobians)?;
        let mut scratch = scratch::HbMatvec::default();
        let mut words = Vec::new();
        let mut apply = |v: &[f64], out: &mut [f64]| {
            if reuse {
                scratch.apply_into(v, out, &blocks, |direction, grid, result| {
                    system.product_into(direction, &jacobians, grid, result);
                    words.extend(grid_bits(grid));
                    words.extend(result.iter().flatten().flat_map(|&z| bits(z)));
                });
            } else {
                let direction = unpack(v, x[0].len());
                let states = reference_states(&direction, system.n);
                let (flow, charge): (Vec<_>, Vec<_>) = states
                    .iter()
                    .zip(&jacobians)
                    .map(|(s, (g, c))| (g.product(s), c.product(s)))
                    .unzip();
                let mut r = balance(&flow, &charge, x.len() - 1, system.omega);
                system.add_spectral_terms(&mut r, &direction);
                for rows in [&states, &flow, &charge] {
                    words.extend(rows.iter().flatten().map(|v| v.to_bits()));
                }
                words.extend(r.iter().flatten().flat_map(|&z| bits(z)));
                out.copy_from_slice(&blocks.solve(r));
            }
            words.extend(out.iter().map(|v| v.to_bits()));
        };
        let rhs = pack(&x);
        let mut out = vec![f64::NAN; rhs.len()];
        apply(&rhs, &mut out);
        apply(&vec![-0.0; rhs.len()], &mut out);
        let mut krylov = GmresWorkspace::default();
        let correction = krylov.solve(&rhs, 1e-14, 1e-10, NEWTON_RESTART, apply)?;
        words.extend(correction.iter().map(|v| v.to_bits()));
        Ok(words)
    })
}

#[test]
fn empty_and_stored_zero_rows_keep_distinct_sum_signs() {
    let mut sums = [f64::NAN; MAX_HARMONICS];
    let ac = [1.; MAX_HARMONICS];
    for row in [&[][..], &[(0, -0.)][..], &[][..]] {
        scratch::row_ac(row, &ac, &mut sums);
        let expected = row.iter().map(|&(_, v)| (v * ac[0]).abs()).sum::<f64>();
        assert_eq!(sums.map(f64::to_bits), [expected.to_bits(); MAX_HARMONICS]);
    }
}

// Run the complete fixed-frequency correction loop with fresh storage for
// every trial and matvec. Keep the production damping and restart policy.
fn reference_newton(
    driven: &DrivenSystem,
    mut x: Spectrum,
    blocks: &mut Blocks,
) -> Result<Spectrum> {
    let system = &driven.system;
    let evaluate = |x: &[Vec<Z>], mode| {
        let mut grid = PhaseGrid::default();
        let samples = reference_samples(system, x, mode, &mut grid)?;
        let mut e = system.balance_samples(x, 1., x.len() - 1, None, samples, &mut grid)?;
        let forced =
            driven.forced_balance(x, 1., &mut e.residual, 1e-11, &mut Forcing::default())?;
        Ok::<_, crate::api::AmsError>((e, forced))
    };
    let mut guard = NewtonGuard::default();
    loop {
        let (e, forced) = evaluate(&x, SampleMode::Newton)?;
        if forced && scaled_peak(&e.residual, &e.scale, &e.roundoff, system.omega, 1e-11) <= 1. {
            return Ok(x);
        }
        x = guard.fixed_frequency_step(e.residual, |guard, residual, reuse| {
            if !reuse {
                driven.factor(blocks, &e.jacobians)?;
            }
            let rhs = blocks.solve(residual);
            guard.begin(&rhs)?;
            blocks.linear_solves += 1;
            let mut krylov = GmresWorkspace::default();
            let dx = krylov.solve(&rhs, 1e-14, 1e-10, NEWTON_RESTART, |v, out| {
                let direction = unpack(v, x[0].len());
                let states = reference_states(&direction, system.n);
                let mut r = tangent_product(&states, &e.jacobians, x.len() - 1, system.omega);
                system.add_spectral_terms(&mut r, &direction);
                out.copy_from_slice(&blocks.solve(r));
            })?;
            guard.backtrack(&x, &unpack(dx, x[0].len()), |trial| {
                Ok(newton::norm(&blocks.solve(
                    evaluate(trial, SampleMode::LineSearch)?.0.residual,
                )))
            })
        })?;
    }
}

#[test]
fn hb_newton_scratch_four_way_zero_ulp() -> Result<()> {
    four_way(|driven, seed, reuse| {
        let mut blocks = Blocks::new(&driven.jacobian.0, seed.len())?;
        let solution = if reuse {
            driven.newton(seed, 1., &mut blocks)?
        } else {
            reference_newton(driven, seed, &mut blocks)?
        };
        assert!(blocks.linear_solves > 1);
        let mut words = vec![blocks.linear_solves as u64];
        words.extend(solution.iter().flatten().flat_map(|&z| bits(z)));
        Ok(words)
    })
}

#[test]
fn harmonic_factors_reuse_only_valid_bit_identical_stamps() -> Result<()> {
    let run = |workers| -> Result<_> {
        let g = matrix(1, &[(0, 0, 2.)]);
        let mut blocks = Blocks::new(&g, 20)?;
        let samples = [(g, Matrix::new(1))];
        let mut waves = vec![vec![]; 21];
        let calls = |b: &Blocks, i: usize| b.factors[i].lu.stats().factor_calls;
        let storage = |b: &Blocks| {
            (
                b.mean.as_ptr(),
                b.factors
                    .iter()
                    .map(|h| h.values.as_ptr())
                    .collect::<Vec<_>>(),
            )
        };
        blocks.factor(workers, &samples, &waves, |_| 0.)?;
        let first = storage(&blocks);
        blocks.factor(workers, &samples, &waves, |_| 0.)?;
        assert_eq!(storage(&blocks), first);
        assert!((0..20).all(|i| calls(&blocks, i) == 1));

        // Only one imaginary word changes, from +0 to -0. A floating
        // equality check would silently keep the positive-zero factor.
        let omega = |i| if i == 3 { -0. } else { 0. };
        blocks.extend(20)?;
        blocks.factor(workers, &samples, &waves, omega)?;
        assert_eq!(bits(blocks.factors[3].values[0]), bits(Z::new(2., -0.)));
        assert!((0..21).all(|i| calls(&blocks, i) == 1 + u64::from(i == 3)));

        waves[1].push((0, 0, Z::new(0.25, -0.5)));
        blocks.factor(workers, &samples, &waves, omega)?;
        assert_eq!(calls(&blocks, 1), 2);
        waves[1][0].2 = Z::new(-2., 0.);
        for _ in 0..2 {
            assert!(blocks.factor(workers, &samples, &waves, omega).is_err());
        }
        waves[1][0].2 = Z::new(0.25, -0.5);
        blocks.factor(workers, &samples, &waves, omega)?;
        assert_eq!(calls(&blocks, 1), 3);
        assert_eq!(calls(&blocks, 3), 2);
        let rhs = vec![vec![Z::new(-0., 1.)]; 21];
        let actual = blocks.solve(rhs.clone());
        let mut fresh = Blocks::new(&samples[0].0, 21)?;
        fresh.factor(workers, &samples, &waves, omega)?;
        let words = |v: Vec<f64>| v.into_iter().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(words(fresh.solve(rhs)), words(actual.clone()));
        Ok(words(actual))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn weak_drive_survives_opposing_sources_on_both_grids() -> Result<()> {
    let mut b = crate::CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    let small = 2_f64.powi(-60);
    for peak in [1., small, -1.] {
        let wave = crate::AnalyticWaveform::parse("sin", &[0., peak, 1.], 1e-3, 1.)?;
        b.current(GROUND, out, Source::Analytic(wave));
    }
    let c = b.build()?;
    let expected = Z::new(0., -0.5 * small);
    assert_eq!(c.harmonic_balance(1., 1)?.harmonics[1][out.0], expected);
    let qp = c.harmonic_balance_qp(1., 1.5, QpLattice::Diamond { order: 1 })?;
    assert_eq!(qp.coefficient(1, 0, out), Some(expected));
    Ok(())
}

#[test]
fn singular_unforced_retained_harmonic_is_not_a_unique_linear_orbit() -> Result<()> {
    let mut b = crate::CircuitBuilder::new();
    let node = b.node("tank");
    b.inductor(node, GROUND, 1.);
    b.capacitor(node, GROUND, 1.);
    // The parallel LC pencil is regular at the drive and singular at 2*f0.
    let f0 = 0.5 / TAU;
    let wave = crate::AnalyticWaveform::parse("sin", &[0., 1., f0], 1e-3, 1.)?;
    b.current(GROUND, node, Source::Analytic(wave));
    let c = b.build()?;
    // Distinguish uniqueness of the projected solution from stability.
    let solve = |k| {
        let (system, seed) = c.driven_hb(f0, k, None)?;
        system.stationary_counted(seed)
    };
    solve(1)?;
    assert!(solve(2).is_err());
    let err = c.harmonic_balance(f0, 1).unwrap_err();
    assert_eq!(
        HbInputDiagnostic::from_error(&err),
        Some(HbInputDiagnostic::StabilityUndecidable)
    );
    assert!(c.harmonic_balance(f0, 2).is_err());
    Ok(())
}

#[test]
fn homogeneous_driven_bin_accepts_roundoff_but_preserves_small_drives() -> Result<()> {
    let mut b = crate::CircuitBuilder::new();
    let [pump, clamped, weak] = ["pump", "clamped", "weak"].map(|name| b.node(name));
    let sin = |peak| {
        crate::AnalyticWaveform::parse("sin", &[0., peak, 1.], 1e-3, 1.).map(Source::Analytic)
    };
    b.voltage(pump, GROUND, sin(1.)?);
    b.voltage(clamped, GROUND, Source::Dc(1.8));
    b.current(GROUND, weak, sin(1e-15)?);
    b.resistor(weak, GROUND, 1.);
    let c = b.build()?;
    let (driven, mut seed) = c.driven_hb(1., 1, None)?;
    let mut blocks = Blocks::new(&driven.jacobian.0, 2)?;
    driven.linear_drives(&mut blocks, &mut seed)?;
    let mut residual = seed[1].clone();
    let mut balanced =
        |tone: &[Z]| driven.balance_bin(1, tone, 1., &mut residual, 1e-11, &mut Forcing::default());
    seed[1][clamped.0].re = f64::EPSILON;
    assert!(balanced(&seed[1])?);
    seed[1][clamped.0].re = 1e-7;
    assert!(!balanced(&seed[1])?);
    seed[1][clamped.0].re = 0.;
    seed[1][weak.0] = Z::default();
    assert!(!balanced(&seed[1])?);
    Ok(())
}

#[test]
fn stiff_internal_link_allows_only_a_reducing_newton_direction() -> Result<()> {
    // At 1 V, the 10 kohm current is the difference of two numbers
    // near 1000 A. After preconditioning the spacing exceeds 1e-10.
    let g = 1. / 10_000.;
    let apply = |v: &[f64], out: &mut [f64]| {
        out[0] = ((1000. + g) * v[0] - 1000. * v[0]) / g;
    };
    let mut solver = GmresWorkspace::default();
    assert!(solver.solve(&[1.], 1e-14, 1e-10, 32, apply).is_err());
    let x = solver.solve_with_stall_limit(&[1.], 1e-14, 1e-10, 32, 1e-4, apply)?;
    assert!((x[0] - 1.).abs() < 2e-9);
    assert!(solver
        .solve_with_stall_limit(&[1.], 1e-14, 1e-10, 32, 1e-4, |_, out| out[0] = 0.)
        .is_err());
    Ok(())
}

// One accuracy policy for every HB flavour: reported decks and siblings.
mod policy {
    use super::*;

    fn bits(x: &Spectrum) -> Vec<[u64; 2]> {
        x.iter()
            .flatten()
            .map(|z| [z.re.to_bits(), z.im.to_bits()])
            .collect()
    }

    // Solve on 1, 4 and 8 workers and demand identical bits.
    fn on_workers<T>(
        deck: &str,
        solve: impl Fn(&Circuit) -> Result<T>,
        spectrum: impl Fn(&T) -> Vec<[u64; 2]>,
    ) -> Result<(Circuit, T)> {
        let run = |workers| -> Result<_> {
            let c = crate::parse_netlist(deck)?;
            c.set_osdi_workers(workers);
            let orbit = solve(&c)?;
            Ok((c, orbit))
        };
        let serial = run(1)?;
        for workers in [4, 8] {
            assert_eq!(
                spectrum(&serial.1),
                spectrum(&run(workers)?.1),
                "workers={workers}"
            );
        }
        Ok(serial)
    }

    fn driven(deck: &str, f0: f64, k: usize) -> Result<(Circuit, HarmonicBalance)> {
        on_workers(
            deck,
            |c| c.harmonic_balance(f0, k),
            |hb| bits(&hb.harmonics),
        )
    }

    fn two_tone(deck: &str, f: [f64; 2], order: usize) -> Result<(Circuit, QpHarmonicBalance)> {
        on_workers(
            deck,
            |c| c.harmonic_balance_qp(f[0], f[1], QpLattice::Diamond { order }),
            |qp| bits(&qp.harmonics),
        )
    }

    // Peak voltage of one retained band.
    fn peak(c: &Circuit, band: &[Z], node: &str) -> f64 {
        2. * band[c.node(node).unwrap().0].abs()
    }

    #[test]
    fn truncation_limit_follows_reltol_unless_a_readout_overrides_it() -> Result<()> {
        let limit = |card: &str| -> Result<_> {
            let c = crate::parse_netlist(&format!("V1 a 0 1\nR1 a 0 1\n{card}"))?;
            Ok(c.hb_truncation_rtol())
        };
        assert_eq!(limit("")?, 1e-5);
        assert_eq!(limit(".options reltol=1e-9")?, VERIFY_RTOL);
        assert_eq!(limit(".options reltol=0.1")?, HB_MAX_TRUNCATION_RTOL);

        let mut c = crate::parse_netlist("V1 a 0 1\nR1 a 0 1\n.options reltol=1e-9")?;
        assert!(c.hb_truncation_hint().contains("RELTOL"));
        for bad in [0., 1e-7, 1e-3, f64::NAN] {
            assert!(c.set_hb_truncation_rtol(bad).is_err());
        }
        c.set_hb_truncation_rtol(HB_MAX_TRUNCATION_RTOL)?;
        assert_eq!(c.hb_truncation_rtol(), HB_MAX_TRUNCATION_RTOL);
        assert_eq!(c.newton_tolerances()[0], 1e-9);
        // Nothing is left to loosen at the ceiling.
        assert!(!c.hb_truncation_hint().contains("RELTOL"));
        Ok(())
    }

    const COLPITTS: &str = "Vcc vcc 0 5
        Rb1 vcc b 20k
        Rb2 b 0 10k
        Cb b 0 10n
        L1 vcc c 1u
        Rp vcc c 2k
        C1 c e 15p
        C2 e 0 60p
        Re e 0 2k
        Q1 c b e qn
        .model qn npn(is=1e-15 bf=100 vaf=80 cje=1p cjc=0.5p tf=50p rb=50)
        Ikick 0 c PWL(0 0 1n 2m 5n 2m 6n 0)";

    // Issue 2252. The free-running orbit must obey the same limit as a driven one.
    #[test]
    fn autonomous_hb_accepts_an_orbit_within_the_reltol_limit() -> Result<()> {
        let solve = |c: &Circuit| {
            c.harmonic_balance_auto(AutoHb {
                probe: (c.node("c").unwrap(), GROUND),
                frequency_band_hz: (30e6, 70e6),
                harmonics: 31,
                initial_amplitude: 0.1,
            })
        };
        let (c, hb) = on_workers(COLPITTS, solve, |hb| bits(&hb.harmonics))?;
        // Autonomous shooting gives 45.464113 MHz.
        assert!((hb.frequency_hz / 45.464113e6 - 1.).abs() < 1e-4);
        assert!((peak(&c, &hb.harmonics[1], "c") - 1.75573).abs() < 1e-3);
        // The timing adjoint still needs pointwise normalization.
        let adjoint = c.hb_auto_adjoint(&hb)?;
        assert!((0.99..1.).contains(&adjoint.transverse_radius));
        assert!(adjoint.normalization_error <= 1e-6);

        let tight = crate::parse_netlist(&format!("{COLPITTS}\n.options reltol=1e-5"))?;
        let err = solve(&tight).unwrap_err().to_string();
        assert!(
            err.contains("harmonic truncation") && err.contains("RELTOL"),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn changing_the_truncation_limit_rechecks_the_cached_adjoint() -> Result<()> {
        let mut c = crate::parse_netlist(COLPITTS)?;
        let orbit = c.harmonic_balance_auto(AutoHb {
            probe: (c.node("c").unwrap(), GROUND),
            frequency_band_hz: (30e6, 70e6),
            harmonics: 31,
            initial_amplitude: 0.1,
        })?;
        let loose = c.cached_adjoint(&orbit)?;
        assert!(Arc::ptr_eq(&loose, &c.cached_adjoint(&orbit)?));
        c.set_hb_truncation_rtol(1e-6)?;
        let err = c.cached_adjoint(&orbit).unwrap_err();
        assert!(err.to_string().contains("orbit residual"), "{err}");
        Ok(())
    }

    // Issue 2265. The matched port leaves an assembled diagonal of exactly zero.
    #[test]
    fn two_tone_hb_solves_a_line_terminated_in_its_characteristic_resistance() -> Result<()> {
        let ltra = "V1 in m SIN(0.6 0.2 1meg)
            V2 m 0 SIN(0 0.2 1.1meg)
            R1 in a 50
            O1 a 0 out 0 lt
            R2 out 0 50
            .model lt ltra r=1 l=250n c=100p len=1";
        let seventy_five = ltra
            .replace("l=250n c=100p", "l=360n c=64p")
            .replace("R2 out 0 50", "R2 out 0 75");
        // The low-frequency output is the resistive divider of the 1 ohm line.
        for (deck, expected) in [
            (ltra, 0.2 * 50. / 101.),
            (&ltra.replace("R1 in a 50", "R1 in a 10"), 0.2 * 50. / 61.),
            (&ltra.replace("r=1 ", "r=100 "), 0.2 * 50. / 200.),
            (&seventy_five, 0.2 * 75. / 126.),
        ] {
            let (c, qp) = two_tone(deck, [1e6, 1.1e6], 3)?;
            let out = c.node("out").unwrap();
            for key in [(1, 0), (0, 1)] {
                let v = 2. * qp.coefficient(key.0, key.1, out).unwrap().abs();
                assert!((v / expected - 1.).abs() < 1e-3, "{deck}: {v} {expected}");
            }
        }
        // Mixing products of a nonlinear source end reach the matched row.
        let clipped = |load: &str| {
            let deck = ltra
                .replace("0.6 0.2", "0 0.05")
                .replace("0 0.2 1.1", "0 0.05 1.1")
                .replace("R2 out 0 50", load);
            two_tone(
                &format!("{deck}\nD1 a 0 dd\n.model dd d is=1e-14"),
                [1e6, 1.1e6],
                3,
            )
        };
        let (c, matched) = clipped("R2 out 0 50")?;
        let (_, near) = clipped("R2 out 0 50.001")?;
        let out = c.node("out").unwrap();
        for key in [(1, 0), (0, 1)] {
            let v = |qp: &QpHarmonicBalance| qp.coefficient(key.0, key.1, out).unwrap();
            assert!((v(&matched) - v(&near)).abs() < 2e-6);
        }
        Ok(())
    }

    #[test]
    fn disconnected_megavolt_signal_cannot_hide_a_nanovolt_bdf_correction() -> Result<()> {
        let deck = "Ibig 0 big SIN(0 1 1meg)
            Rbig big 0 1meg
            Iweak 0 weak SIN(0 10n 1meg)
            Rweak weak 0 1
            Cweak weak 0 100n";
        let (c, points) = on_workers(
            deck,
            |c| c.hb_envelope(1e6, 3, 2e-6, &[1., 2., 2.]),
            |points| points.iter().flat_map(|p| bits(&p.harmonics)).collect(),
        )?;
        // Independent complex BDF2 recurrence, using positive Fourier bins.
        let y = Z::new(1., TAU * 1e6 * 100e-9);
        let source = Z::new(0., -5e-9);
        let a = 100e-9 / (2. * 2e-6);
        let step =
            |last: Z, older: Z| (source * 2. + (last * 4. - older) * a) / (y + Z::new(3. * a, 0.));
        let v0 = source / y;
        let v1 = step(v0, v0);
        let v2 = step(v1, v0);
        let weak = c.node("weak").unwrap().0;
        assert!((v1 - v2).abs() > 0.037 * v2.abs());
        assert!((points[2].harmonics[1][weak] - v2).abs() < 1e-18);
        assert!((2. * v2.abs() - 17.0614e-9).abs() < 5e-14);
        let (c, qp) = two_tone(&deck.replace("0 1 1meg", "0 1 1.1meg"), [1e6, 1.1e6], 3)?;
        let weak = c.node("weak").unwrap();
        assert!((qp.coefficient(1, 0, weak).unwrap() - v0).abs() < 1e-18);
        let peaks = AcPeaks::new(&qp.harmonics[1..]);
        assert!((peaks.row_norm(c.core.g.row(weak.0)) - v0.abs()).abs() < 1e-18);
        assert!((peaks.row_norm(c.core.q.lin.row(weak.0)) - 100e-9 * v0.abs()).abs() < 1e-25);
        Ok(())
    }

    const DIVIDER: &str = "Vb vdd 0 3
        R1 vdd a 10k
        R2 a 0 10k
        E1 bb 0 a 0 0.3
        R3 bb out 1k
        V1 in 0 SIN(0.1 10m 1meg)
        Rin in out 1k
        C1 out 0 1n
        D1 out 0 dd
        .model dd d is=1e-12";

    #[test]
    fn envelope_turn_off_clamps_the_source_and_preserves_charge() -> Result<()> {
        let deck = "Vin in 0 SIN(1 0.1 1meg)
            R1 in out 1k
            C1 out 0 1n
            M1 out in 0 0 nm w=1u l=1u
            .model nm nmos level=1 vto=2 kp=100u";
        let (c, points) = on_workers(
            deck,
            |c| c.hb_envelope(1e6, 3, 2e-6, &[1., 0., 0.]),
            |points| points.iter().flat_map(|p| bits(&p.harmonics)).collect(),
        )?;
        let input = c.node("in").unwrap().0;
        let output = c.node("out").unwrap().0;
        for point in &points[1..] {
            assert!(point.harmonics[1..]
                .iter()
                .all(|b| b[input] == Z::default()));
            assert!(point.harmonics[1][output].abs() > 0.);
        }
        Ok(())
    }

    // Issue 2266. The divider carries DC only, so its AC is pure rounding.
    #[test]
    fn envelope_and_two_tone_hb_ignore_rounding_on_a_dc_only_divider() -> Result<()> {
        let envelope = |deck: &str, gains: &[f64]| {
            on_workers(
                deck,
                |c| c.hb_envelope(1e6, 9, 2e-6, gains),
                |points| points.iter().flat_map(|p| bits(&p.harmonics)).collect(),
            )
        };
        let (c, stationary) = driven(DIVIDER, 1e6, 9)?;
        let expected = peak(&c, &stationary.harmonics[1], "out");
        assert!((expected - 1.51646e-3).abs() < 1e-7);
        for r in ["7k", "10k", "22k", "1meg"] {
            let (c, points) = envelope(&DIVIDER.replace("10k", r), &[1.; 3])?;
            for p in &points {
                assert!((peak(&c, &p.harmonics[1], "out") - expected).abs() < 1e-12);
            }
        }
        envelope(DIVIDER, &[1., 1.35, 1.5, 1.35, 1.])?;
        let mos = DIVIDER
            .replace("D1 out 0 dd", "M1 out out 0 0 mm w=10u l=1u")
            .replace(
                ".model dd d is=1e-12",
                ".model mm nmos level=1 vto=0.1 kp=100u",
            );
        envelope(&mos, &[1.; 3])?;

        let tones = DIVIDER.replace("V1 in 0", "V2 x 0 SIN(0 10m 1.1meg)\nV1 in x");
        let (c, qp) = two_tone(&tones, [1e6, 1.1e6], 3)?;
        let v = qp.coefficient(1, 0, c.node("out").unwrap()).unwrap();
        assert!((2. * v.abs() / expected - 1.).abs() < 1e-3);
        Ok(())
    }

    const SERVO: &str = ".model nm nmos(level=1 vto=0.45 kp=250u lambda=0.1)
        .model pm pmos(level=1 vto=-0.45 kp=80u lambda=0.1)
        Vdd vdd 0 1.8
        Vin g 0 SIN(0.65 10m 100meg)
        M1 d g 0 0 nm w=20u l=0.18u
        Mp d pg vdd vdd pm w=40u l=0.18u
        Cl d 0 200f
        Rl d 0 100k
        R1 d f1 10k
        C1 f1 0 10u
        R2 f1 pg 10k
        C2 pg 0 10u";

    // Issue 2398. The ripple left on the filtered gate is below its last digit.
    #[test]
    fn filtered_output_bias_may_fall_below_the_bias_ulp() -> Result<()> {
        let solve = |cap: &str| -> Result<_> {
            let (c, hb) = driven(&SERVO.replace("10u\n", &format!("{cap}\n")), 1e8, 9)?;
            Ok(peak(&c, &hb.harmonics[1], "d"))
        };
        // Last-period Fourier component of a settled transient.
        for cap in ["100n", "5u", "10u", "100u"] {
            assert!((solve(cap)? - 0.2397238).abs() < 1e-5, "{cap}");
        }
        let fast = SERVO
            .replace("100meg", "2.4g")
            .replace("10u\n", "1u\n")
            .replace("pg 0 10u", "pg 0 1u");
        let (c, hb) = driven(&fast, 2.4e9, 9)?;
        assert!((peak(&c, &hb.harmonics[1], "d") - 0.020378).abs() < 1e-6);

        let tones = SERVO.replace("Vin g 0", "V2 x 0 SIN(0 5m 110meg)\nVin g x");
        let (c, qp) = two_tone(&tones, [1e8, 1.1e8], 3)?;
        let v = qp.coefficient(1, 0, c.node("d").unwrap()).unwrap();
        assert!((2. * v.abs() - 0.2397).abs() < 1e-2);
        Ok(())
    }

    #[test]
    fn a_prescribed_drive_below_the_bias_ulp_is_still_refused() -> Result<()> {
        // The same servo, but the lost signal is now a source of its own.
        let deck = SERVO.replace("Vdd vdd 0 1.8", "Vdd vdd 0 SIN(1.8 1e-20 100meg)");
        let err = crate::parse_netlist(&deck)?
            .harmonic_balance(1e8, 9)
            .unwrap_err();
        assert!(err.to_string().contains("retained AC rounds"), "{err}");
        Ok(())
    }

    #[test]
    fn independent_current_is_a_prescribed_kcl_drive() -> Result<()> {
        let c = crate::parse_netlist("I1 0 input SIN(1 1e-18 1meg)\nRin input 0 1")?;
        let input = c.node("input").unwrap().0;
        let (driven, _) = c.driven_hb(1e6, 3, None)?;
        let prescribed = |row: usize| driven.system.drive.iter().any(|b| b[row] != Z::default());
        assert!(!c.hb_input_negligible(input, &[], std::iter::empty(), prescribed)?);
        Ok(())
    }

    #[test]
    fn osdi_charge_reference_is_local_to_the_model_rows() -> Result<()> {
        let path = std::path::Path::new("diode");
        let mut cache = crate::DeckModelCache::default();
        cache.register_library(path, &crate::CircuitBuilder::mock_osdi_library("diode")?);
        let mut b = crate::CircuitBuilder::new();
        cache.attach_registered(&mut b, path)?;
        let contact = b.node("contact");
        let other = b.node("other");
        b.add_osdi_instance("diode", &[], &[], &[], &[contact, GROUND], 27.)?;
        b.resistor(other, GROUND, 1.);
        let reference = b.build()?.hb_charge_references();
        assert_eq!(reference[contact.0], 1.);
        assert_eq!(reference[other.0], 0.);
        Ok(())
    }

    // Issue 2295 in its arithmetic form. A grounded contact carries no signal, but
    // its model charge was formed from a potential of about one volt.
    #[test]
    fn charge_floor_counts_the_model_reference_on_a_single_column_row() -> Result<()> {
        let mut g = Matrix::new(2);
        g.add(0, 0, 0.03);
        g.add(0, 1, -0.03);
        g.add(1, 1, 1.);
        let linear = Matrix::new(2);
        let mut c = Matrix::new(2);
        c.add(0, 0, 5e-15);
        let floor = |reference, linear: &Matrix| -> Result<f64> {
            let mut sample = PhaseSamples {
                scale: vec![vec![0.; 2], vec![0.; 2], vec![]],
                reference: vec![reference, 1.],
                roundoff: vec![(0., 0.); 2],
                ..Default::default()
            };
            sample.scale[2] = vec![0.; 2];
            sample.update_scales(&[7e-9, 7e-9], TAU * 1e9, &[0.; 2], linear, &g, &c)?;
            Ok(sample.roundoff[0].1)
        };
        assert!(floor(0., &linear)? < 1e-36);
        let q = floor(1., &linear)?;
        assert!((q / (f64::EPSILON * 5e-15) - 1.).abs() < 1e-12);
        // A linear load keeps its exact scale.
        assert!(floor(1., &c)? < 1e-36);
        Ok(())
    }
}
