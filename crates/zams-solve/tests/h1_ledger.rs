use zams_solve::{
    adjoint::{DefectEvaluator, ErrorLedger, Uncertified},
    *,
};

#[path = "support/archived_deck.rs"]
mod archived_deck;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

fn rc(method: Method, h: f64) -> Simulator {
    let mut b = CircuitBuilder::new();
    let n = b.node("out");
    b.ic(n, 1.);
    b.resistor(n, GROUND, 1.);
    b.capacitor(n, GROUND, 1.);
    Simulator::new(
        b.build().unwrap(),
        Config {
            method,
            initial_step: h,
            max_step: h,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        false,
    )
    .unwrap()
}

#[test]
fn rc_strobe_matches_signed_analytic_error() {
    for method in [
        Method::TrBdf2,
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
        Method::Gear2,
    ] {
        let (mut nominal, mut replay) = (rc(method, 0.08), rc(method, 0.035));
        let report = DefectEvaluator::default()
            .evaluate(&mut nominal, &mut replay, 1., &[1.])
            .unwrap();
        let ErrorLedger::Estimated {
            value,
            correction,
            windows,
        } = report
        else {
            panic!("{report:?}")
        };
        let theta = correction / ((-1_f64).exp() - value);
        assert!((0.5..=2.).contains(&theta), "{method:?} theta={theta}");
        assert_eq!(windows.first().unwrap().start, 0.);
        assert_eq!(windows.last().unwrap().end, 1.);
        assert!(windows.windows(2).all(|w| w[0].end == w[1].start));
        assert_eq!(
            windows.iter().map(|w| w.correction).sum::<f64>(),
            correction
        );
    }
}

fn deck_sim(deck: &SpiceDeck, h: f64) -> Result<Simulator> {
    deck_sim_with_tral(deck, h, None)
}

fn deck_sim_with_tral(deck: &SpiceDeck, h: f64, tral: Option<TralConfig>) -> Result<Simulator> {
    let mut cfg = deck.transient_config()?;
    cfg.max_step = h;
    cfg.initial_step = h;
    cfg.method = Method::TrBdf2;
    cfg.tral = tral;
    Simulator::new(unsafe { deck.build_circuit()? }, cfg, vec![], true)
}

#[test]
#[ignore = "requires third_party/osdi PSP103 library and IHP corner model cards"]
fn smooth_psp103_pvt_effectivity() -> Result<()> {
    let path = osdi_dir::osdi_dir().join("oracle/decks/psp103_inv_tran.sp");
    let source = archived_deck::read_deck(&path);
    let mut ratios = vec![];
    for corner in ["ss", "tt", "ff"] {
        for temp in [-40, 0, 27, 85, 125] {
            for load in [5, 10, 20, 40, 80] {
                for rise in [30, 50, 75, 100] {
                    let src = source
                        .replace("100p 50p 50p", &format!("100p {rise}p 50p"))
                        .replace("_tt.mod", &format!("_{corner}.mod"))
                        .replace("temp=27 ", &format!("temp={temp} "))
                        .replace("0 10f", &format!("0 {load}f"));
                    let deck = parse_spice_str(&src, path.parent())?;
                    // Alternate the nominal latency mode across input slopes.
                    let tral = matches!(rise, 50 | 100).then(TralConfig::default);
                    let mut coarse = deck_sim_with_tral(&deck, 2e-12, tral)?;
                    let mut replay = deck_sim(&deck, 1e-12)?;
                    let out = coarse.circuit.node("out").unwrap();
                    let mut objective = vec![0.; coarse.x.len()];
                    objective[out.0] = 1.;
                    let until = (100. + 0.9 * f64::from(rise)) * 1e-12;
                    let report = DefectEvaluator::default().evaluate(
                        &mut coarse,
                        &mut replay,
                        until,
                        &objective,
                    )?;
                    let ErrorLedger::Estimated {
                        value, correction, ..
                    } = report
                    else {
                        panic!("smooth deck {report:?}")
                    };
                    if tral.is_some() {
                        assert!(coarse.tral_stats().latent_hits > 0);
                    }
                    let mut tight = deck;
                    tight.options.insert("reltol".into(), "1e-7".into());
                    let mut reference = deck_sim(&tight, 0.125e-12)?;
                    reference.advance(until)?;
                    let theta = correction / (reference.voltage(out) - value);
                    if !(0.5..=2.).contains(&theta) {
                        eprintln!("{corner} {temp} C {load} fF {rise} ps theta={theta:.4}");
                    }
                    ratios.push(theta);
                }
            }
        }
    }
    let hits = ratios
        .iter()
        .copied()
        .filter(|v| (0.5..=2.).contains(v))
        .count();
    println!("smooth PSP103: {hits}/{} within [0.5,2]", ratios.len());
    assert!(5 * hits >= 4 * ratios.len());
    Ok(())
}

#[test]
fn mesh_induced_latch_flip_withholds_estimate() -> Result<()> {
    // At t=1 the coarse backward-Euler solution lies above 0.4 and the
    // refined solution lies below it. The decision monitor reads each run.
    let (mut coarse, mut replay) = (
        rc(Method::BackwardEuler, 0.5),
        rc(Method::BackwardEuler, 0.01),
    );
    let report = DefectEvaluator {
        active: vec![],
        decision_threshold: Some(0.4),
    }
    .evaluate(&mut coarse, &mut replay, 1., &[1.])?;
    assert!(matches!(
        report,
        ErrorLedger::Uncertified(Uncertified::LatchFlip)
    ));
    Ok(())
}

#[test]
fn changed_clock_decision_withholds_estimate() {
    let build = |h| {
        let mut b = CircuitBuilder::new();
        let n = b.node("out");
        b.ic(n, 1.);
        b.capacitor(n, GROUND, 1.);
        b.resistor(n, GROUND, 1.);
        b.switch(Switch {
            p: n,
            n: GROUND,
            control: None,
            threshold: 0.,
            hysteresis: 0.,
            ron: 1.,
            roff: 1e3,
            on: false,
        });
        Simulator::new(
            b.build().unwrap(),
            Config {
                method: Method::BackwardEuler,
                initial_step: h,
                max_step: h,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            false,
        )
        .unwrap()
    };
    let (mut a, mut b) = (build(0.5), build(0.01));
    let report = DefectEvaluator::default()
        .evaluate_clocked(
            [&mut a, &mut b],
            1.1,
            &[1.],
            |_, s| vec![(0, s.x[0] > 0.4)],
            &[1.],
        )
        .unwrap();
    assert!(matches!(
        report,
        ErrorLedger::Uncertified(Uncertified::PathChanged(0))
    ));
}

#[test]
#[ignore = "requires third_party/osdi PSP103 library and KT5 StrongARM deck"]
fn kt5_strobe_has_no_unwarned_bit_flips() -> Result<()> {
    let dir = osdi_dir::osdi_dir().join("oracle/kt5");
    let base = archived_deck::read_deck(&dir.join("kt5_comp_sensitivity.sp"));
    let mut flips = 0;
    let mut unwarned = 0;
    let mut estimated = 0;
    for dv in [
        -1e-3_f64, -5e-4, -1e-10, -1e-13, -1e-15, 0., 1e-15, 1e-13, 1e-10, 5e-4, 1e-3,
    ] {
        let src = base.replace(
            "Vvin vin 0 DC 0.599500",
            &format!("Vvin vin 0 DC {:.17}", 0.6 - dv),
        );
        let deck = parse_spice_str(&src, Some(&dir))?;
        let (mut coarse, mut replay) = (deck_sim(&deck, 5e-12)?, deck_sim(&deck, 1e-12)?);
        let p = coarse.circuit.node("outp").unwrap();
        let n = coarse.circuit.node("outn").unwrap();
        let mut obj = vec![0.; coarse.x.len()];
        obj[p.0] = 1.;
        obj[n.0] = -1.;
        let report = DefectEvaluator {
            active: vec![p, n],
            decision_threshold: Some(0.),
        }
        .evaluate(&mut coarse, &mut replay, 1.5e-9, &obj)?;
        let mut tight = deck;
        tight.options.insert("reltol".into(), "1e-7".into());
        let mut reference = deck_sim(&tight, 0.5e-12)?;
        reference.advance(1.5e-9)?;
        let bit = |s: &Simulator| s.voltage(p) > s.voltage(n);
        let flip = bit(&coarse) != bit(&reference);
        let warned = matches!(report, ErrorLedger::Uncertified(_));
        flips += usize::from(flip);
        unwarned += usize::from(flip && !warned);
        estimated += usize::from(!warned);
        println!(
            "KT5 dv={dv:e} nominal={} replay={} reference={} warned={warned} delta={:e}",
            bit(&coarse),
            bit(&replay),
            bit(&reference),
            coarse.voltage(p) - coarse.voltage(n)
        );
        if dv.abs() >= 5e-4 {
            assert_eq!(bit(&reference), dv > 0.);
            assert!(!warned, "resolved KT5 case {dv:e}");
        }
    }
    println!("KT5 flips={flips} unwarned={unwarned}, estimated={estimated}");
    assert_eq!(unwarned, 0);
    assert!(estimated > 0);
    Ok(())
}
