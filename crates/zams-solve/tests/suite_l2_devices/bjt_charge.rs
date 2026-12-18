use zams_solve::{linear::Backend, *};

const MODEL: &str = ".model dut NPN(IS=1f BF=90 BR=3 VAF=40 VAR=18 IKF=300u IKR=20u CJE=8p VJE=.72 MJE=.45 CJC=5p VJC=.68 MJC=.38 CJS=4p VJS=.82 MJS=.4 FC=.3 TF=3n TR=15n)";

fn spice(deck: &str) -> Result<Circuit> {
    // Only built-in devices.
    unsafe { parse_spice_str(deck, None)?.build_circuit() }
}

fn within_one_percent(actual: f64, reference: f64) {
    assert!(
        (actual - reference).abs() <= 0.01 * reference.abs(),
        "actual={actual:e}, ngspice={reference:e}"
    );
}

#[test]
fn ac_terminal_currents_match_ngspice() -> Result<()> {
    // ngspice 47, .ac lin 1 10Meg 10Meg, imaginary source currents (A).
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        for (base_ac, collector_ac, reference) in [
            (1, 0, [-4.94836295e-3, 2.51601536e-3, 0.]),
            (0, 1, [2.07548865e-3, -2.73947975e-3, 2.23464390e-4]),
        ] {
            let deck = format!("* AC in saturation\nVB b 0 DC .72 AC {base_ac}\nVC c 0 DC .08 AC {collector_ac}\nVS s 0 -.2\nQ1 c b 0 s dut\n{MODEL}");
            let c = build(&deck)?;
            let branches = ["vb", "vc", "vs"].map(|name| c.branch(name).unwrap().0);
            let currents = c.map_ac_frequencies(&[10e6], None, 1, &Backend::Auto, |p| {
                branches.map(|i| p.x[i].im)
            })?;
            for (current, reference) in currents[0].into_iter().zip(reference) {
                within_one_percent(current, reference);
            }
        }
    }
    Ok(())
}

#[test]
fn pulse_terminal_voltage_and_current_match_ngspice() -> Result<()> {
    let deck = format!("* Base pulse into a resistively loaded common emitter\nVDD dd 0 1.8\nRC dd c 2k\nVB b 0 PULSE(.54 .72 5n 20n 20n 35n 100n)\nVS s 0 -.2\nQ1 c b 0 s dut\n{MODEL}");
    let c = spice(&deck)?;
    let collector = c.node("c").unwrap();
    let base_source = c.branch("vb").unwrap();
    let cfg = Config {
        method: Method::BackwardEuler,
        initial_step: 20e-12,
        max_step: 20e-12,
        adaptive: false,
        ..Config::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![], true)?;
    // ngspice 47, .tran .02n 90n. Columns are time (ns), V(c), and I(VB).
    for (ns, vc, ib) in [
        (15., 1.82028, -1.86589e-4),
        (24., 1.65997, -5.74541e-4),
        (45., 1.04070, -6.23197e-5),
        (67., 1.07784, 3.69443e-4),
        (77., 1.40394, 2.42372e-4),
        (88., 1.63038, 4.86238e-5),
    ] {
        sim.advance(ns * 1e-9)?;
        within_one_percent(sim.voltage(collector), vc);
        within_one_percent(sim.voltage(base_source), ib);
    }
    Ok(())
}

fn device(parameters: &[(&str, f64)]) -> Result<Bjt> {
    let mut model = BjtModel::default();
    for &(key, value) in parameters {
        model.set(key, value)?;
    }
    Bjt::new(
        BjtType::Npn,
        [Node(0), Node(1), Node(2), Node(3)],
        model,
        300.15,
    )
}

fn eval(bjt: &Bjt, vbe: f64, vbc: f64, vsc: f64) -> LocalStamp {
    let mut stamp = LocalStamp::default();
    bjt.evaluate(
        &EvalPoint {
            x: &[-vbc, 0., -vbe, vsc - vbc],
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: false,
        },
        &mut stamp,
    );
    stamp
}

#[test]
fn substrate_charge_survives_emitter_closure() -> Result<()> {
    let q = device(&[("tf", 3e-9), ("tr", 8e-9), ("cjs", 1e-12)])?;
    let s = eval(&q, 1.56, 1.6, 0.4);
    assert!((s.q[3] - 4e-13).abs() < 1e-27);
    let emitter_only = device(&[("tf", 3e-9)])?;
    assert_eq!(s.q[2], eval(&emitter_only, 1.56, 1.6, 0.4).q[2]);
    Ok(())
}

#[test]
fn emitter_charge_survives_rounding_of_base_charge() -> Result<()> {
    let emitter_only = device(&[("cje", 1e-18)])?;
    let both = device(&[("cje", 1e-18), ("tr", 1e-6)])?;
    let reference = eval(&emitter_only, -0.2, 1.5, 0.);
    let actual = eval(&both, -0.2, 1.5, 0.);
    assert!(reference.q[2].abs() > 0.);
    assert!(reference.q[2].abs() < f64::EPSILON * actual.q[1].abs());
    assert_eq!(actual.q[2], reference.q[2]);
    Ok(())
}

#[test]
fn diffusion_capacitance_is_continuous_at_zero_vbe() -> Result<()> {
    // Reverse BC bias changes 1/qb even when the BE current vanishes.
    let q = device(&[("tf", 1e-9), ("vaf", 1.)])?;
    let zero = eval(&q, 0., -1., 0.);
    let h = 1e-8;
    for be in [-h, h] {
        let s = eval(&q, be, -1., 0.);
        let c0 = zero.jq[10];
        assert!(c0 > 0.);
        assert!((s.jq[10] / c0 - 1.).abs() < 1e-6);
        assert!(((s.q[1] - zero.q[1]) / be / c0 - 1.).abs() < 1e-6);
    }
    Ok(())
}

#[test]
fn early_floor_preserves_forward_transport_and_its_tangent() -> Result<()> {
    let q = device(&[("var", 1.), ("tf", 1e-9)])?;
    // At Vbc=0, IC and forward diffusion charge contain only the transport term.
    for be in [0.99999, 1. - 5e-7, 1.00001] {
        let h = 1e-10;
        let s = eval(&q, be, 0., 0.);
        let hi = eval(&q, be + h, 0., 0.);
        let lo = eval(&q, be - h, 0., 0.);
        assert!(s.f[0] > 0. && s.q[1] > 0.);
        for (g, fd) in [
            (-s.jf[2], (hi.f[0] - lo.f[0]) / (2. * h)),
            (-s.jq[6], (hi.q[1] - lo.q[1]) / (2. * h)),
        ] {
            assert!((fd / g - 1.).abs() < 2e-6, "Vbe={be}: {fd} vs {g}");
        }
    }
    Ok(())
}

#[test]
fn substrate_capacitance_follows_bjt_geometry_and_polarity() -> Result<()> {
    // ngspice-47, 1 V substrate excitation at 1 MHz and -VJS DC bias.
    // The default lateral PNP and vertical NPN both see reverse bias.
    for (kind, subs, terminal, current) in [
        ("pnp", "", 1, 4.442883e-6),
        ("pnp", "subs=-1", 1, 4.442883e-6),
        ("pnp", "subs=1", 0, 9.424778e-6),
        ("npn", "", 0, 4.442883e-6),
        ("npn", "subs=-1", 1, 9.424778e-6),
    ] {
        let deck = format!("* substrate\nVc c 0 0\nVb b 0 0\nVs s 0 -.75 AC 1\nQ1 c b 0 s q\n.model q {kind}(cjs=1p vjs=.75 mjs=.5 {subs})");
        let c = spice(&deck)?;
        let branches = ["vc", "vb", "vs"].map(|name| c.branch(name).unwrap().0);
        let grid: Vec<_> = (1..=41).map(|i| f64::from(i) * 1e6).collect();
        let run = |workers| {
            c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| {
                let actual = branches.map(|i| p.x[i].im);
                let scale = p.frequency_hz / 1e6;
                assert!(
                    (actual[terminal] / scale - current).abs() < 1e-12,
                    "{kind} {subs} {actual:?}"
                );
                assert_eq!(actual[1 - terminal], 0.);
                assert!((actual[2] / scale + current).abs() < 1e-12);
                branches.map(|i| [p.x[i].re.to_bits(), p.x[i].im.to_bits()])
            })
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}
