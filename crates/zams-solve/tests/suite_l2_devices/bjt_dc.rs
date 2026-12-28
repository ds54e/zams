use zams_solve::{linear::Backend, *};

const KELVIN: f64 = 300.15;
const VT: f64 = KELVIN * (1.380649e-23 / 1.602176634e-19);

fn stamp(device: &Bjt, x: &[f64]) -> LocalStamp {
    let mut out = LocalStamp::default();
    device.evaluate(
        &EvalPoint {
            x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: false,
        },
        &mut out,
    );
    out
}

fn bjt(kind: BjtType, model: BjtModel) -> Bjt {
    Bjt::new(kind, [Node(0), Node(1), Node(2), Node(3)], model, KELVIN).unwrap()
}

fn close(actual: f64, expected: f64, tol: f64) {
    assert!(
        (actual - expected).abs() <= tol,
        "actual {actual:e}, expected {expected:e}, tolerance {tol:e}"
    );
}

#[test]
fn jacobian_matches_terminal_finite_differences() -> Result<()> {
    let mut model = BjtModel::default();
    for (name, value) in [
        ("IS", 3e-15),
        ("BF", 70.),
        ("BR", 2.5),
        ("NF", 1.04),
        ("NR", 1.13),
        ("VAF", 54.),
        ("VAR", 22.),
        ("IKF", 1e-3),
        ("IKR", 8e-4),
        ("ISE", 5e-13),
        ("NE", 1.7),
        ("ISC", 7e-13),
        ("NC", 1.9),
    ] {
        model.set(name, value)?;
    }
    for (kind, sign) in [(BjtType::Npn, 1.), (BjtType::Pnp, -1.)] {
        let device = bjt(kind, model);
        for (vbe, vbc) in [
            (0., 0.),
            (-0.15, -0.09),
            (0.62, -0.4),
            (-0.35, 0.68),
            (0.73, 0.68),
            (0.84, 0.75),
            (0.71, 0.86),
        ] {
            let x = [0.13 - sign * vbc, 0.13, 0.13 - sign * vbe, -0.24];
            let op = stamp(&device, &x);
            close(op.f.iter().sum(), 0., 1e-15);
            assert_eq!(op.f[3], 0.);
            assert!(op.q.iter().chain(&op.jq).all(|&v| v == 0.));
            for col in 0..4 {
                let h = 1e-6;
                let mut hi = x;
                let mut lo = x;
                hi[col] += h;
                lo[col] -= h;
                let hi = stamp(&device, &hi);
                let lo = stamp(&device, &lo);
                for row in 0..4 {
                    let fd = (hi.f[row] - lo.f[row]) / (2. * h);
                    let g = op.jf[4 * row + col];
                    // Check every entry against the row scale, then against its own
                    // scale down to the precision of subtracting two DC currents.
                    let scale = op.jf[4 * row..4 * row + 4]
                        .iter()
                        .map(|g| g.abs())
                        .fold(0., f64::max);
                    close(g, fd, 1e-7 * scale.min(1.));
                    let roundoff = 4. * f64::EPSILON * (hi.f[row].abs() + lo.f[row].abs()) / h;
                    close(g, fd, 1e-7 * g.abs() + roundoff);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn each_junction_limits_independently_and_uses_the_80_vt_tangent() -> Result<()> {
    for (kind, sign) in [(BjtType::Npn, 1.), (BjtType::Pnp, -1.)] {
        let mut model = BjtModel::default();
        model.set("nr", 1.25)?;
        let device = bjt(kind, model);
        let old = [0.; 4];
        let be_only = [0., 0., -2. * sign, 0.];
        let bc_only = [-3. * sign, 0., 0., 0.];
        let be = device.damping(&old, &be_only);
        let bc = device.damping(&old, &bc_only);
        close(be, VT * (2. / VT).ln() / 2., 1e-15);
        close(bc, 1.25 * VT * (3. / (1.25 * VT)).ln() / 3., 1e-15);
        assert_eq!(
            device.damping(&old, &[bc_only[0], 0., be_only[2], 0.]),
            be.min(bc)
        );
        assert_eq!(device.damping(&old, &old), 1.);
        for (pin, scale) in [(2, VT), (0, 1.25 * VT)] {
            for z in [79.99_f64, 80., 80.01, 1e3] {
                let mut x = old;
                x[pin] = -sign * z * scale;
                let op = stamp(&device, &x);
                let i = 1e-16 * z.exp_m1();
                let g = 1e-16 * z.exp() / scale;
                // For BE excitation IC is the transport current. For BC excitation IE
                // is its opposite. Both have unit gain in the default transport model.
                let row = if pin == 2 { 0 } else { 2 };
                // At 1000 VT even the scaled exponential overflows f64.
                if z == 1e3 {
                    assert!(!op.f[row].is_finite());
                    assert!(!op.jf[4 * row + pin].is_finite());
                    continue;
                }
                close(op.f[row], sign * i, 1e-13 * i);
                close(op.jf[4 * row + pin], -g, 1e-13 * g);
            }
        }
    }
    Ok(())
}

fn spice(s: &str) -> Result<Circuit> {
    unsafe { parse_spice_str(s, None)?.build_circuit() }
}

#[test]
fn q_cards_match_gummel_poon_terminal_currents() -> Result<()> {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        for (kind, sign) in [("NPN", 1.), ("PNP", -1.)] {
            for (be, bc) in [(0.72, -0.2), (0.74, 0.66), (-0.2, 0.74)] {
                let c = build(&format!(
                    "* intrinsic Q\nVB b 0 {}\nVC c 0 {}\nVE e 0 0\nVS s 0 -0.4\nQ1 c b e s model\n.model model {kind}(IS=2f BF=64 BR=3 NF=1.02 NR=1.06 VAF=70 VAR=25 IKF=2m IKR=3m ISE=4p NE=1.4 ISC=3p NC=1.8)",
                    sign*be, sign*(be-bc)
                ))?;
                let x = c.dc(0., &Backend::Auto)?;
                let f = 2e-15 * (be / (1.02 * VT)).exp_m1();
                let r = 2e-15 * (bc / (1.06 * VT)).exp_m1();
                let qb = (1. + (1. + 4. * (f / 2e-3 + r / 3e-3)).sqrt())
                    / (2. * (1. - bc / 70. - be / 25.));
                let gmin = 1e-12;
                let ibe = f / 64. + 4e-12 * (be / (1.4 * VT)).exp_m1() + gmin * be;
                let ibc = r / 3. + 3e-12 * (bc / (1.8 * VT)).exp_m1() + gmin * bc;
                // In polarity-normalized voltages the substrate is at -sign * 0.4 V.
                let (ics, ibs) = if kind == "NPN" {
                    (gmin * (be - bc + sign * 0.4), 0.)
                } else {
                    (0., gmin * (be + sign * 0.4))
                };
                let transport = (f - r) / qb;
                for (name, i) in [
                    ("vc", transport - ibc + ics),
                    ("vb", ibe + ibc + ibs),
                    ("ve", -transport - ibe),
                    ("vs", -ics - ibs),
                ] {
                    close(
                        x[c.branch(name).unwrap().0],
                        -sign * i,
                        1e-12 + 1e-7 * i.abs(),
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn strict_q_model_cards_and_scoped_models() -> Result<()> {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        build("* supported\n.model q PNP(KF=1p AF=1.2 XCJC=.5 ITF=1m VTF=3 XTF=2 PTF=0)\nQ1 c b e 0 q")?;
        build("* supported\n.model q PNP(TF=20p PTF=30)\nQ1 c b e 0 q")?;
        for (key, value) in [("RCO", 0), ("VO", 0), ("CBEP", 1), ("TYPO", 0)] {
            let e = build(&format!(
                "* bad\n.model bad PNP({key}={value})\nQ1 c b e 0 bad"
            ))
            .err()
            .unwrap();
            let msg = e.to_string().to_ascii_lowercase();
            assert!(
                msg.contains("unsupported") && msg.contains(&key.to_ascii_lowercase()),
                "{msg}"
            );
        }
        for params in [
            "XCJC=1.1",
            "TNOM=-273.15",
            "LEVEL=2",
            "RC=-1",
            "RBM=-1",
            "EG=-1",
            "NF=0",
            "IS=-1",
            "ISC=-1",
            "BF=20 bf=30",
            "CJE=-1p",
            "VJC=0",
            "MJS=-.1",
            "FC=1",
            "TF=-2n",
            "PTF=-1",
            "TR=-1n",
        ] {
            assert!(build(&format!("* bad\n.model bad NPN({params})\nQ1 c b e 0 bad")).is_err());
        }
        assert!(build("* bad\n.model sw1 SW\nQ1 c b e 0 sw1").is_err());
    }
    let c = spice("* scoped Q\n.subckt cell c b\nQ1 c b 0 local\n.model local NPN(IS=3f)\n.ends\nX1 a b cell\nX2 d b cell\nVC a 0 1\nVD d 0 1\nVB b 0 0.6")?;
    let x = c.dc(0., &Backend::Auto)?;
    let current = x[c.branch("vc").unwrap().0];
    assert!(current < -1e-6);
    close(current, x[c.branch("vd").unwrap().0], 1e-14);
    Ok(())
}

#[test]
fn cold_dc_solves_a_diode_connected_q_at_deck_temperature() -> Result<()> {
    let kelvin = 75. + 273.15;
    let vt = VT * kelvin / KELVIN;
    let isat = 1e-15 * (kelvin / KELVIN).powi(3) * (1.11 * (VT.recip() - vt.recip())).exp();
    let vbe = vt * (2e-3 / (isat * (1. + 1. / 79.))).ln_1p();
    for (kind, sign) in [("NPN", 1.), ("PNP", -1.)] {
        let c = spice(&format!(
            "* tied collector and base\n.temp 75\nI1 0 b {}\nQ1 b b 0 dm\n.model dm {kind}(IS=1f BF=79)",
            sign * 2e-3
        ))?;
        let x = c.dc(0., &Backend::Auto)?;
        close(x[c.node("b").unwrap().0], sign * vbe, 1e-7);
    }
    Ok(())
}

#[test]
fn temperature_sweep_matches_ngspice_47() -> Result<()> {
    // ngspice-47 .op (reltol=1e-10): VBE at 2 mA and IC at VBE=.62 V, VCE=1 V.
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        for (kind, sign) in [("NPN", 1.), ("PNP", -1.)] {
            for (options, params, vbe, ic) in [
                (".options temp=27", "", 0.73227691, 2.5724086e-5),
                (".temp 75", "", 0.65851928, 5.4697369e-4),
                (
                    ".options temp=20 tnom=15",
                    "EG=.98 XTI=2.1",
                    0.69728133,
                    9.2674635e-5,
                ),
                (
                    ".options temp=80 tnom=15",
                    "EG=.98 XTI=2.1",
                    0.62751625,
                    1.5427773e-3,
                ),
                (
                    ".options temp=80 tnom=15",
                    "EG=.98 XTI=2.1 TNOM=35",
                    0.70975808,
                    1.0342738e-4,
                ),
            ] {
                let c = build(&format!("* temperature sweep\n{options}\nI1 0 b {}\nQ1 b b 0 dm\nVC c 0 {sign}\nVB vb 0 {}\nQ2 c vb 0 dm\n.model dm {kind}(IS=1f BF=79 {params})", sign*2e-3, sign*0.62))?;
                let x = c.dc(0., &Backend::Auto)?;
                close(x[c.node("b").unwrap().0], sign * vbe, 2e-6);
                close(x[c.branch("vc").unwrap().0], -sign * ic, ic * 5e-5);
            }
        }
    }
    Ok(())
}

#[test]
fn q_area_scales_currents_and_charges_in_both_readers() -> Result<()> {
    let model = ".model dut npn (IS=1f BF=50 IKF=.3m CJE=1p CJC=2p CJS=3p TF=1n)";
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let measure = |instance: &str| -> Result<(f64, Complex64)> {
            // A node named 'dut' also exercises the 4-terminal interpretation.
            let c = build(&format!("* area\n.param scale=2.5\nVC c 0 1 AC 1\nVB b 0 .69\nVS sub 0 0\nVother dut 0 0\nQ1 c b 0 {instance}\n{model}"))?;
            let vc = c.branch("vc").unwrap().0;
            let dc = c.dc(0., &Backend::Auto)?[vc];
            let ac = c.map_ac_frequencies(&[1e6], None, 1, &Backend::Auto, |p| p.x[vc])?;
            Ok((dc, ac[0]))
        };
        let (unit_dc, unit_ac) = measure("dut dut")?;
        for instance in [
            "dut 2.5",
            "dut AREA = scale",
            "sub dut area={scale}",
            "dut scale",
            "dut {scale}",
            "dut { (scale + 2.5) / 2 }",
            "sub dut 2.5",
            "sub dut {scale}",
        ] {
            let (dc, ac) = measure(instance)?;
            // The BC and collector-substrate shunts are independent of AREA.
            let leakage = -1e-12 * (1. - 0.69 + 1.);
            close(dc - leakage, 2.5 * (unit_dc - leakage), 1e-12);
            close(ac.im, 2.5 * unit_ac.im, 1e-14);
        }
        for area in ["0", "-1", "missing"] {
            assert!(build(&format!("* bad area\nQ1 c b 0 dut {area}\n{model}")).is_err());
        }
    }
    let c = spice("* scoped area\nVC c 0 1\nVD d 0 1\nVB b 0 .65\n.subckt cell c b scale=1\nQ1 c b 0 local {scale}\n.model local NPN(IS=1f)\n.ends\nX1 c b cell\nX2 d b cell scale=3")?;
    let x = c.dc(0., &Backend::Auto)?;
    let leakage = -1e-12 * (1. - 0.65 + 1.);
    close(
        x[c.branch("vd").unwrap().0] - leakage,
        3. * (x[c.branch("vc").unwrap().0] - leakage),
        1e-12,
    );
    // An override can make a lexically valid model name numeric in one instance.
    let deck = parse_spice_str("* ambiguous substrate\n.model sa npn\n.model nscale npn\n.subckt cell c b sa\nQ1 c b 0 sa nscale\n.ends\nX1 c b s cell\nX2 c b s cell nscale=2", None)?;
    let pins = deck.elements();
    assert_eq!(
        (pins[0].nodes[3].as_str(), pins[1].nodes[3].as_str()),
        ("s", "0")
    );
    Ok(())
}

#[test]
fn shot_noise_at_clamped_junctions_matches_terminal_currents() -> Result<()> {
    const Q: f64 = 1.602176634e-19;
    const H: f64 = 1e-9;
    for (kind, sign) in [("npn", 1.), ("pnp", -1.)] {
        let circuit = spice(&format!("* isolated shot noise\n.options gmin=0\nVC c 0 {sign}\nVB b 0 {}\nVD d 0 .62\nIC 0 c 0\nIB 0 b 0\nID 0 d 0\nQ1 c b 0 m\nD1 d 0 dm\n.model m {kind}(IS=1f BF=80)\n.model dm D(IS=2f)", sign*0.62))?;
        let rows = ["vc", "vb", "vd"].map(|name| circuit.branch(name).unwrap());
        let bias = circuit.dc(0., &Backend::Auto)?;
        let expected = rows.map(|n| 2. * Q * bias[n.0].abs());
        for ((row, input), psd) in rows.into_iter().zip(["ic", "ib", "id"]).zip(expected) {
            let noise = circuit.noise_sweep(&[1e3], (row, GROUND), input, &Backend::Auto)?;
            close(noise[0].output_psd, psd, 1e-10 * psd);
        }

        let mut sim = Simulator::new(
            circuit,
            Config {
                method: Method::SpiceTrap,
                initial_step: H,
                max_step: H,
                adaptive: false,
                white_noise_seed: Some(7345),
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.step(H)?;
        let mut squares = [0.; 3];
        let mut cross = 0.;
        const N: usize = 2048;
        for i in 1..=N {
            let left = rows.map(|n| sim.voltage(n));
            sim.step((i + 1) as f64 * H)?;
            let sample: [f64; 3] = std::array::from_fn(|k| {
                let average = 0.5 * (left[k] + sim.voltage(rows[k])) - bias[rows[k].0];
                average * (2. * H / expected[k]).sqrt()
            });
            for (sq, z) in squares.iter_mut().zip(sample) {
                *sq += z * z;
            }
            cross += sample[0] * sample[1];
        }
        for sq in squares {
            close(sq / N as f64, 1., 0.12);
        }
        close(cross / N as f64, 0., 0.1);
    }
    Ok(())
}

#[test]
fn sensitivity_reports_unsupported_bjt_in_a_mixed_deck() -> Result<()> {
    let circuit = spice("* sensitivity\nV1 v 0 1 AC 1\nR1 v b 1k\nQ1 b b 0 m\n.model m NPN")?;
    let output = (circuit.node("b").unwrap(), GROUND);
    let dc = circuit.dc_sensitivity(output, &Backend::Auto)?;
    let derivative = |key| {
        let i = dc
            .parameters
            .iter()
            .position(|(name, _)| name == key)
            .unwrap();
        dc.points[0].derivatives[i].re
    };
    assert!(derivative("q1.is") < 0.);
    assert!(derivative("q1.bf") > 0.);
    assert!(!dc
        .parameters
        .iter()
        .any(|(name, _)| matches!(name.as_str(), "q1.vaf" | "q1.rb" | "q1.rc" | "q1.re")));
    // A full AC table also needs the mixed parameter/bias derivatives.
    let message = circuit
        .ac_sensitivity(&[1e3], output, &Backend::Auto)
        .unwrap_err()
        .to_string();
    assert!(
        message.contains("BJT") && message.contains("unsupported"),
        "{message}"
    );
    Ok(())
}

#[test]
fn periodic_shot_noise_uses_junction_sources_at_orbit_bias() -> Result<()> {
    use floquet::{ForcedOrbit, NoiseReadout, NoiseSource, NoiseSpectrum, Shooting};
    let mut builder = CircuitBuilder::new();
    let [c, b, d] = ["c", "b", "d"].map(|s| builder.node(s));
    let vc = builder.voltage(c, GROUND, Source::Dc(1.));
    let vb = builder.voltage(b, GROUND, Source::Dc(0.62));
    let vd = builder.voltage(d, GROUND, Source::Dc(0.60));
    let q = Bjt::new(
        BjtType::Npn,
        [c, b, GROUND, GROUND],
        BjtModel::default(),
        KELVIN,
    )?;
    let index = builder.bjt(q);
    builder.diode_model(d, GROUND, DiodeModel::default())?;
    let sim = Simulator::new(
        builder.build()?,
        Config {
            method: Method::BackwardEuler,
            initial_step: 1e-9,
            max_step: 1e-9,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let orbit = ForcedOrbit::shoot(
        &sim,
        Shooting {
            period: 32e-9,
            atol: 1e-9,
            rtol: 1e-7,
            max_newton: 3,
        },
    )?;
    for sense in [vc, vb, vd] {
        let psd = orbit.pnoise(0., sense, NoiseReadout::TimeAverage, |_, x| {
            Ok(sim
                .circuit
                .bjt_white_noise(index, x)
                .chain(sim.circuit.diode_white_noise(0, x))
                .map(|(p, n, s)| NoiseSource::between(p, n, NoiseSpectrum::White(s)))
                .collect())
        })?;
        let expected = 2. * 1.602176634e-19 * sim.voltage(sense).abs();
        close(psd, expected, 1e-10 * expected);
    }
    Ok(())
}

#[test]
fn explicit_substrate_wins_when_model_is_also_an_area_parameter() -> Result<()> {
    let deck = "* grouped pins\n.param pm=3\n.model sub npn\n.model pm pnp\nVb b 0 -0.6\nVc c 0 -1\nQ1 (c b 0 sub) pm\nRs sub 0 1";
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let c = build(deck)?;
        let x = c.dc(0., &Backend::Auto)?;
        assert!(x[c.branch("vc").unwrap().0] > 1e-7);
        let three = build(&deck.replace("(c b 0 sub) pm", "(c b 0) pm 2"))?;
        let y = three.dc(0., &Backend::Auto)?;
        // The lateral PNP substrate connects to base. Only the BC shunt
        // contributes to collector current, once for either area.
        let leakage = 1e-12 * (1. - 0.6);
        let unit = x[c.branch("vc").unwrap().0] - leakage;
        let double = y[three.branch("vc").unwrap().0] - leakage;
        assert!((double / unit - 2.).abs() < 1e-8);
    }
    Ok(())
}

#[test]
fn base_resistance_tangent_matches_terminal_differences() -> Result<()> {
    let terminals = [Node(0), Node(1), Node(2), Node(3)];
    for (kind, sign) in [(BjtType::Npn, 1.), (BjtType::Pnp, -1.)] {
        for irb in [0., 1e-5] {
            let mut model = BjtModel::default();
            for (k, v) in [
                ("rc", 10.),
                ("re", 5.),
                ("rb", 500.),
                ("rbm", 20.),
                ("irb", irb),
                ("vaf", 15.),
                ("var", 8.),
                ("ikf", 2e-4),
                ("ikr", 5e-5),
            ] {
                model.set(k, v)?;
            }
            let mut primes = (4..7).map(Node);
            let device = Bjt::with_prime_nodes(kind, terminals, model, KELVIN, 2., || {
                primes.next().unwrap()
            })?;
            assert_eq!(
                device.nodes(),
                &[
                    Node(4),
                    Node(5),
                    Node(6),
                    Node(3),
                    Node(0),
                    Node(1),
                    Node(2)
                ]
            );
            for (be, bc) in [(-0.1, -0.2), (0.24, -0.1), (0.7, 0.6), (0.86, -0.1)] {
                let x = [-bc, 0., -be, 0., -bc + 0.023, 0.09, -be - 0.013].map(|v| sign * v);
                let op = stamp(&device, &x);
                assert!(op.f.iter().sum::<f64>().abs() <= 1e-13);
                for col in 0..7 {
                    let mut hi = x;
                    let mut lo = x;
                    let h = 5e-7;
                    hi[col] += h;
                    lo[col] -= h;
                    let hi = stamp(&device, &hi);
                    let lo = stamp(&device, &lo);
                    for row in 0..7 {
                        let fd = (hi.f[row] - lo.f[row]) / (2. * h);
                        let g = op.jf[row * 7 + col];
                        assert!(g == 0. || device.resist_entry(row, col));
                        close(
                            fd,
                            g,
                            2e-7 * g.abs()
                                + 4. * f64::EPSILON * (hi.f[row].abs() + lo.f[row].abs()) / h,
                        );
                    }
                }
                // Intrinsic shot noise uses junction currents even off the circuit solution.
                let noise = device.white_noise_sources(&x)?;
                for (source, ext) in [(0, 4), (1, 5)] {
                    assert_eq!(
                        (noise[source].0, noise[source].1),
                        (device.nodes()[source], Node(6))
                    );
                    let expected = 2. * 1.602176634e-19 * (op.f[source] + op.f[ext]).abs();
                    close(noise[source].2, expected, 1e-33 + expected * 1e-12);
                }
                for (pin, &(p, n, psd)) in noise[2..].iter().enumerate() {
                    assert_eq!((p, n), (terminals[pin], device.nodes()[pin]));
                    let ext = 4 + pin;
                    let r = (x[ext] - x[pin]) / op.f[ext];
                    close(psd, 4. * 1.380649e-23 * KELVIN / r, psd * 1e-14);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn collapsed_series_nodes_and_quadratic_temperature_coefficients() -> Result<()> {
    let terminals = [Node(0), Node(1), Node(2), Node(3)];
    let kelvin = KELVIN + 50.;
    for mask in 0u32..8 {
        let mut model = BjtModel::default();
        for (pin, key) in ["rc", "rb", "re"].into_iter().enumerate() {
            if mask & (1 << pin) != 0 {
                model.set(key, 100.)?;
                if key == "rb" {
                    model.set("rbm", 60.)?;
                }
            }
        }
        for (key, value) in [
            ("trc1", -0.01),
            ("trc2", 2e-4),
            ("trm1", 0.01),
            ("trm2", -1e-4),
            ("tre1", 0.02),
            ("tre2", 3e-4),
            ("irb", 1e-9),
        ] {
            model.set(key, value)?;
        }
        let mut next = (4..).map(Node);
        let device = Bjt::with_prime_nodes(BjtType::Npn, terminals, model, kelvin, 2., || {
            next.next().unwrap()
        })?;
        assert_eq!(device.nodes().len(), 4 + mask.count_ones() as usize);
        let x = vec![0.; device.nodes().len()];
        let noise = device.white_noise_sources(&x)?;
        assert_eq!(noise.len(), 2 + mask.count_ones() as usize);
        // At zero current the distributed base term is at its low-current
        // limit (RB). Exercise TRM at high injection separately below.
        for (pin, r) in [50., 50., 137.5].into_iter().enumerate() {
            if mask & (1 << pin) == 0 {
                assert_eq!(device.nodes()[pin], terminals[pin]);
            } else {
                let &(_, _, psd) = noise[2..]
                    .iter()
                    .find(|&&(p, _, _)| p == terminals[pin])
                    .unwrap();
                close(psd, 4. * 1.380649e-23 * kelvin / r, psd * 1e-8);
            }
        }
        if mask & 2 != 0 {
            let mut on = x;
            on[1] = 0.8;
            let psd = device
                .white_noise_sources(&on)?
                .into_iter()
                .find(|&(p, _, _)| p == terminals[1])
                .unwrap()
                .2;
            let rbm = 30. * (1. + 0.01 * 50. - 1e-4 * 50. * 50.);
            close(psd, 4. * 1.380649e-23 * kelvin / rbm, psd * 1e-4);
        }
    }
    Ok(())
}

#[test]
fn in_circuit_extrinsic_noise_uses_prime_nodes_and_bc_transport_area_squared() -> Result<()> {
    // The charged diode occupies the first generic device slot. The BJT
    // accessor follows BJT assembly order even in a mixed deck.
    let circuit = spice("* extrinsic noise\nD1 b 0 dmod\n.model dmod D(cjo=1p)\nQ1 c b 0 qmod 3\n.model qmod NPN(rb=90 rc=30 re=12 br=2 is=1e-16)\nVc c 0 0\nVb b 0 0")?;
    let nodes = circuit.bjt_nodes(0);
    assert_eq!(nodes.len(), 7);
    let (cp, bp, ep) = (nodes[0], nodes[1], nodes[2]);
    assert_eq!(
        &nodes[3..],
        &[
            GROUND,
            circuit.node("c").unwrap(),
            circuit.node("b").unwrap(),
            GROUND
        ]
    );
    let mut x = circuit.dc(0., &Backend::Auto)?;
    x[cp.0] = -0.49;
    x[bp.0] = 0.03;
    x[ep.0] = 0.03;
    let sources: Vec<_> = circuit.bjt_white_noise(0, &x).collect();
    assert_eq!(circuit.device_white_noise(1, &x)?, sources);
    let irev = 3. * 3. * 1e-16 * (0.52 / VT).exp_m1();
    let shot = 2. * 1.602176634e-19;
    let thermal = 4. * 1.380649e-23 * KELVIN;
    let expected = [
        (cp, ep, shot * irev * 1.5),
        (bp, ep, shot * irev * 0.5),
        (nodes[4], cp, thermal / 10.),
        (nodes[5], bp, thermal / 30.),
        (GROUND, ep, thermal / 4.),
    ];
    assert_eq!(sources.len(), expected.len());
    for ((p, n, density), (a, b, want)) in sources.into_iter().zip(expected) {
        assert_eq!((p, n), (a, b));
        close(density, want, want * 1e-13);
    }
    Ok(())
}

#[test]
fn ngspice47_base_conductance_follows_trb_when_rbm_is_omitted() -> Result<()> {
    // ngspice-47 @q1[gx], Q1 c b 0 qm, Vc=1, Vb=.55, TNOM=27.
    for (temp, gx) in [
        (27., 0.01),
        (67., 1.0775862068965516e-2),
        (125., 1.1736813689819488e-2),
    ] {
        for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
            let c = build(&format!(
                "* base conductance\n.temp {temp}\nVc c 0 1\nVb b 0 .55\nQ1 c b 0 qm\n.model qm npn(is=1e-16 rb=100 trb1=-.002 trb2=5e-6 bf=100)"
            ))?;
            let x = c.dc(0., &Backend::Auto)?;
            let b = c.node("b").unwrap().0;
            close(c.jacobians(0., &x)?.0.get(b, b), gx, 1e-15);
        }
    }
    // At high injection the distributed base approaches RBM = 100 / AREA.
    // Ib = 95.70672629 mA and IRB = 2 pA give a crowding weight of 3.590316e-6.
    let c = spice("* omitted rbm\n.temp 77\nQ1 c b 0 q 2\n.model q npn(rb=100 trb1=.01 irb=1p)")?;
    let mut x = c.initial();
    x[c.bjt_nodes(0)[1].0] = 0.8;
    let b = c.node("b").unwrap().0;
    let rb = 50. + (75. - 50.) * 3.59031565427923e-6;
    close(c.jacobians(0., &x)?.0.get(b, b), 1. / rb, 1e-15);

    // With unit base charge and no IRB, only RB contributes. At 77 C
    // ngspice-47 reports GX = 1 / (100 * (1 + .002*50 + 5e-6*50^2)).
    let c = spice(
        "* hot base\n.temp 77\nQ1 c b 0 q\n.model q npn(rb=100 trb1=.002 trb2=5e-6 trm1=.01)",
    )?;
    let b = c.node("b").unwrap().0;
    close(
        c.jacobians(0., &c.initial())?.0.get(b, b),
        8.988764044943821e-3,
        1e-15,
    );
    Ok(())
}

#[test]
fn parameterized_base_resistance_tracks_temperature_in_both_readers() -> Result<()> {
    let deck = "* temperature-dependent RB, no RBM
.param slope=2m curvature=5u
.temp 77
Vc c 0 1
Vb b 0 .55
Q1 c b 0 qm 2
.model qm npn(RB=100 TRB1={-slope} TRB2={curvature} TRM1=.01)";
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let c = build(deck)?;
        let x = c.dc(0., &Backend::Sparse)?;
        let b = c.node("b").unwrap().0;
        // With unit base charge and no IRB, GX = AREA / RB(T).
        let rb = 100. * (1. - 0.002 * 50. + 5e-6 * 50. * 50.);
        close(c.jacobians(0., &x)?.0.get(b, b), 2. / rb, 1e-15);
    }
    Ok(())
}

#[test]
fn base_resistance_bounds_are_checked_after_card_assignment_and_scaling() -> Result<()> {
    let build = |card: &str| spice(&format!("* rb bounds\nQ1 c b 0 q\n.model q npn({card})"));
    for card in ["rbm=11 rb=10", "rb=10 rbm=11", "rbm=1"] {
        assert!(build(card).unwrap_err().to_string().contains("rbm"));
    }
    build("rbm=10 rb=10")?;
    // The ordering constraint applies at TNOM. The two temperature
    // polynomials can cross, but each resistance must stay nonnegative.
    spice("* scaled rbm\n.temp 77\nQ1 c b 0 q\n.model q npn(rb=10 rbm=9 trm1=0.01)")?;
    for tc in ["trm1", "trb1"] {
        let hot = spice(&format!(
            "* invalid scaling\n.temp 77\nQ1 c b 0 q\n.model q npn(rb=10 rbm=9 {tc}=-0.03)"
        ));
        assert!(hot.unwrap_err().to_string().contains("resistance"));
    }
    Ok(())
}

#[test]
fn pnp_hot_emitter_tracks_rbm_across_nominal_rb() -> Result<()> {
    // IHP pnpMPA base parameters. RBM(T) crosses 700 ohms at 138.1 C.
    // ngspice-47 emitter voltages from the -40 to 150 C sweep.
    for (temp, reference) in [(130, 0.6746885), (140, 0.6602656), (150, 0.6457816)] {
        let c = spice(&format!(
            "* hot PNP
.temp {temp}
.model qp pnp(is=1.66e-19 nf=1.015 bf=1.1 ikf=0.3m vaf=100
+ rb=700 rbm=630 irb=1e-15 trm1=1m xtb=2.44 xti=2.54 eg=1.17)
Ie 0 e 10u
Q1 0 0 e qp"
        ))?;
        let x = c.dc(0., &Backend::Sparse)?;
        close(x[c.node("e").unwrap().0], reference, 1e-6);
    }
    Ok(())
}

#[test]
fn omitted_rbm_matches_nominal_rb_before_temperature_scaling() -> Result<()> {
    // ngspice-47 collector currents at 125 C, rounded to 0.1 uA.
    for (params, hot_ma) in [
        ("irb=0.5m trb1=2m", 13.7389),
        ("irb=0.5m trb1=2m trm1=-1m", 14.1593),
        ("ikf=5m trb1=2m", 6.2480),
        ("ikf=5m trm1=-2m", 6.9475),
        ("irb=0.5m trm1=-2m", 16.1478),
    ] {
        for temp in [-40, 27, 125] {
            let current = |rbm: &str| -> Result<f64> {
                let c = spice(&format!(
                    "* default minimum base resistance
.model q npn(is=1e-15 bf=50 rb=500 {params} {rbm})
.temp {temp}
.options tnom=27 reltol=1e-7 abstol=1e-15 vntol=1e-9
Vc c 0 2
Vb b 0 0.8
Q1 c b 0 0 q"
                ))?;
                Ok(-c.dc(0., &Backend::Auto)?[c.branch("vc").unwrap().0])
            };
            let omitted = current("")?;
            assert_eq!(omitted, current("rbm=500")?, "{temp} C, {params}");
            if temp == 125 {
                close(omitted, hot_ma * 1e-3, 1e-7);
            }
        }
    }
    Ok(())
}

#[test]
fn cryogenic_junctions_retain_exponential_dc_and_ac_gain() -> Result<()> {
    let kelvin = 77.;
    let vt = VT * kelvin / KELVIN;
    let isat = 1e-15 * (kelvin / KELVIN).powi(3) * (1.11 * (VT.recip() - vt.recip())).exp();
    let v = vt * (1e-3 / isat).ln_1p();
    assert!(v / vt > 80.);
    for build in [spice, parse_netlist as fn(&str) -> Result<Circuit>] {
        let c = build(&format!(
            "* cryogenic junctions
.temp -196.15
.options gmin=0
Vb b 0 {v} AC 1
Vc c 0 1.5
Q1 c b 0 qm
Vd d 0 {v} AC 1
D1 d 0 dm
I1 0 x 1m
D2 x 0 dm
.model qm NPN(IS=1f BF=100)
.model dm D(IS=1f TT=1n)"
        ))?;
        let dc = c.dc(0., &Backend::Auto)?;
        close(dc[c.node("x").unwrap().0], v, 1e-7);
        for name in ["vc", "vd"] {
            let branch = c.branch(name).unwrap();
            close(dc[branch.0], -1e-3, 1e-10);
            let y = c.map_ac_frequencies(&[1e6], None, 1, &Backend::Auto, |p| p.x[branch.0])?[0];
            close(y.re, -1e-3 / vt, 1e-9);
            if name == "vd" {
                close(y.im, std::f64::consts::TAU * 1e-3 * y.re, 1e-12);
            }
        }
    }
    Ok(())
}

#[test]
fn implicit_rbm_is_continuous_at_zero_trm() -> Result<()> {
    let conductance = |trm: f64, workers| -> Result<f64> {
        let c = spice(&format!(
            "* hot base\n.temp 77\nQ1 c b 0 q 2\n.model q npn(rb=100 trb1=.01 irb=1p trm1={trm})"
        ))?;
        c.set_osdi_workers(workers);
        let mut x = c.initial();
        x[c.bjt_nodes(0)[1].0] = 0.8;
        let b = c.node("b").unwrap().0;
        Ok(c.jacobians(0., &x)?.0.get(b, b))
    };
    let zero = conductance(0., 1)?;
    close(zero, 1. / (50. + 25. * 3.59031565427923e-6), 1e-15);
    for trm in [0., 1e-20, -1e-20] {
        let gx = conductance(trm, 1)?;
        close(gx, zero, 1e-15);
        assert_eq!(gx.to_bits(), conductance(trm, 20)?.to_bits());
    }
    Ok(())
}

#[test]
fn irb_scales_implicit_minimum_base_resistance_with_trm() -> Result<()> {
    // ngspice-47 @q1[gx], 100 uA base current at TNOM + 50 C.
    for (trm, gx) in [(0.01, 6.666818e-3), (-0.01, 1.999864e-2)] {
        let deck = format!("* hot base\n.temp 77\nVc c 0 1\nIb 0 b 100u\nQ1 c b 0 q\n.model q npn(rb=100 irb=1p trm1={trm})");
        for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
            let c = build(&deck)?;
            let b = c.node("b").unwrap().0;
            let run = |workers| -> Result<f64> {
                c.set_osdi_workers(workers);
                let x = c.dc(0., &Backend::Auto)?;
                Ok(c.jacobians(0., &x)?.0.get(b, b))
            };
            let actual = run(1)?;
            close(actual, gx, gx * 2e-5);
            assert_eq!(actual.to_bits(), run(20)?.to_bits());
        }
    }
    Ok(())
}

#[test]
fn bjt_junction_gmin_scales_only_with_parallel_copies() -> Result<()> {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        for (area, copies) in [(1., 1.), (10., 1.), (1., 10.), (10., 10.), (0.5, 0.5)] {
            let c = build(&format!(
                "* reverse bias
Vc c 0 1
Q1 c 0 0 qm {area} m={copies}
.model qm npn(is=1e-22)
.options gmin=1u"
            ))?;
            let bias = c.dc(0., &Backend::Auto)?;
            // ngspice-47 has two grounded collector junctions at 1 V.
            close(bias[c.branch("vc").unwrap().0], -2e-6 * copies, 1e-15);
        }
    }
    Ok(())
}

#[test]
fn bjt_dtemp_matches_absolute_temperature_in_all_analyses_zero_ulp() -> Result<()> {
    fn measure(c: Circuit, workers: usize) -> Result<[Vec<u64>; 4]> {
        let vc = c.branch("vc").unwrap();
        let backend = &Backend::Sparse;
        let freqs: Vec<_> = (1..=32).map(|k| k as f64 * 1e6).collect();
        let ac = c.map_ac_frequencies(&freqs, None, workers, backend, |p| {
            let i = p.x[vc.0];
            [i.re, i.im]
        })?;
        let noise = c.noise_sweep_with_workers(&freqs, (vc, GROUND), "vb", workers, backend)?;
        // Run independent DC and transient solves on every lane, including
        // eight distinct points when using the largest worker count.
        let biases: Vec<_> = (0..8).map(|k| [1. + 0.1 * k as f64]).collect();
        let traces = c.map_source_sweep(["vc"], &biases, workers, |c, _| {
            let mut c = c.clone();
            let op = c.operating_point(None, None, backend)?;
            let mut sim = Simulator::new(
                c,
                Config {
                    method: Method::BackwardEuler,
                    initial_step: 1e-10,
                    max_step: 1e-10,
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let mut trace = Vec::new();
            for k in 1..=20 {
                sim.advance(k as f64 * 1e-10)?;
                trace.push(sim.voltage(vc));
            }
            assert_ne!(trace[0], trace[15]);
            Ok((op, trace))
        })?;
        let values = [
            traces
                .iter()
                .flat_map(|(op, _)| op.iter().copied())
                .collect::<Vec<_>>(),
            ac.into_iter().flatten().collect(),
            noise
                .into_iter()
                .flat_map(|p| [p.output_psd, p.input_psd])
                .collect(),
            traces.into_iter().flat_map(|(_, trace)| trace).collect(),
        ];
        Ok(values.map(|v| {
            assert!(v.iter().all(|x| x.is_finite()) && v.iter().any(|&x| x != 0.));
            v.into_iter().map(f64::to_bits).collect()
        }))
    }

    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let run = |ambient, local, workers| {
            measure(
                build(&format!(
                    "* heated transistor
.temp {ambient}
.options tnom=20
VC c 0 1
VB b 0 PULSE(.59 .63 .5n .5n .5n 2n 5n) AC 1
Q1 c b 0 qm 2 {local} m=3
.model qm npn(is=1f bf=90 rb=75 rc=8 re=2 trb1=1m vaf=60 cje=1p cjc=2p tf=.5n)"
                ))?,
                workers,
            )
        };
        let hot = run(52, "", 1)?;
        for (heated, cold) in hot.iter().zip(run(27, "", 1)?) {
            assert_ne!(*heated, cold);
        }
        assert_eq!(hot, run(27, "temp=52", 1)?);
        for workers in [1, 4, 8] {
            assert_eq!(hot, run(27, "dtemp=+25", workers)?);
        }
    }
    Ok(())
}

#[test]
fn bjt_temperature_precedence_validation_and_local_scope() -> Result<()> {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let current = |local: &str| -> Result<_> {
            let mut c = build(&format!(
                "* PNP
.param rise=25
.temp 27
Vc c 0 -1
Vb b 0 -.61
Q1 (c b 0 0) qm m=2 {local} area=3
.model qm pnp(is=1f)"
            ))?;
            Ok(
                c.operating_point(None, None, &Backend::Sparse)?[c.branch("vc").unwrap().0]
                    .to_bits(),
            )
        };
        let hot = current("temp=52")?;
        assert_ne!(hot, current("")?);
        for local in ["DTEMP={rise}", "temp=52 dtemp=10", "dtemp=-25 TEMP=52"] {
            assert_eq!(hot, current(local)?, "{local}");
        }
        for bad in [
            "dtemp=-300.15",
            "dtemp=-301",
            "temp=-273.15",
            "temp=inf",
            "dtemp=NaN",
            "dtemp=1e999",
            "dtemp=1 DTEMP=2",
            "temp=25 TEMP=52",
            "dtemp=1 bogus=2",
        ] {
            assert!(current(bad).is_err(), "{bad}");
        }
    }
    let mut c = spice(
        "* scoped temperature
.model qm npn
.subckt cell c b rise=0
Q1 c b 0 qm dtemp={rise}
.ends
X1 c1 b cell rise=25
X2 c2 b cell
Q3 c3 b 0 qm temp=52
Q4 c4 b 0 qm
Vb b 0 .63
V1 c1 0 1
V2 c2 0 1
V3 c3 0 1
V4 c4 0 1",
    )?;
    let op = c.operating_point(None, None, &Backend::Sparse)?;
    let [hot, cold, absolute, ambient] =
        ["v1", "v2", "v3", "v4"].map(|v| op[c.branch(v).unwrap().0].to_bits());
    assert_eq!(hot, absolute);
    assert_eq!(cold, ambient);
    assert_ne!(hot, cold);

    let mut scs = spice(
        "simulator lang=spectre
hot (c1 b 0) qm dtemp=20 + 5
reference (c2 b 0) qm temp=52
simulator lang=spice
.model qm npn
Vb b 0 .63
V1 c1 0 1
V2 c2 0 1",
    )?;
    let op = scs.operating_point(None, None, &Backend::Sparse)?;
    for v in ["v1", "v2"] {
        assert_eq!(hot, op[scs.branch(v).unwrap().0].to_bits());
    }
    Ok(())
}
