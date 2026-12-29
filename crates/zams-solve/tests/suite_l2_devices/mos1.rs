//! ngspice-47 OP and 1 MHz AC references. Unless overridden, the card is
//! M1 d g s b mn W=10u L=1u, .model mn NMOS(level=1 VTO=.45 KP=100u
//! LAMBDA=.02 TOX=10n), GMIN=1e-30. Mirror voltages and VTO for PMOS.
use zams_solve::*;

#[test]
fn model_card_identifies_builtin_mos1_stamps() -> Result<()> {
    let deck = parse_spice_str(
        "* MOS1 classification
         .model mn NMOS(LEVEL=1)
         .model mp PMOS(level=1)
         .model native nmos(level=14)
         .model unspecified pmos
         .model diode d(level=1)
         .model sn __cli_nmos1
         .model sp __cli_pmos1",
        None,
    )?;
    for name in ["mn", "mp", "sn", "sp", "unspecified"] {
        assert!(deck.models[name].is_mos1(), "{name}");
    }
    for name in ["native", "diode"] {
        assert!(!deck.models[name].is_mos1(), "{name}");
    }
    let mut card = deck.models["mn"].clone();
    card.numeric.push(("level".into(), 14.));
    assert!(!card.is_mos1());
    card.numeric.push(("level".into(), 1.));
    assert!(card.is_mos1());
    Ok(())
}

fn model(kind: MosType) -> Mos1 {
    let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
    m.gmin = 1e-30;
    m.cgdo = 0.;
    m.cgso = 0.;
    m.cgbo = 0.;
    m.cj = 0.;
    m.cox = 3.45314379969e-3;
    m
}

fn stamp(m: &Mos1, x: [f64; 4]) -> LocalStamp {
    let mut out = LocalStamp::default();
    m.evaluate(
        &EvalPoint {
            x: &x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran: false,
        },
        &mut out,
    );
    for k in 0..16 {
        assert!(out.jf[k] == 0. || m.resist_entry(k / 4, k % 4));
        assert!(out.jq[k] == 0. || m.charge_entry(k / 4, k % 4));
    }
    out
}

fn close(got: f64, expected: f64) {
    assert!(
        (got - expected).abs() <= 2e-12 * expected.abs(),
        "{got:e} vs {expected:e}"
    );
}

#[test]
fn hot_small_surface_potential_keeps_dc_and_transient_stamps_finite() {
    for gamma in [0., 0.4] {
        let mut m = model(MosType::Nmos);
        m.phi = 0.2;
        m.tnom = Some(27.);
        m.gamma = gamma;
        let m = m.at_temperature(125.);
        assert!(m.phi > 0. && m.vth.is_finite());
        for tran in [false, true] {
            for gate in [m.vth - 0.01, m.vth, 1.2] {
                let mut out = LocalStamp::default();
                m.evaluate(
                    &EvalPoint {
                        x: &[1., gate, 0., 0.],
                        time: 0.,
                        init_lim: false,
                        enable_lim: false,
                        tran,
                    },
                    &mut out,
                );
                assert!(out
                    .f
                    .iter()
                    .chain(&out.q)
                    .chain(&out.jf)
                    .chain(&out.jq)
                    .all(|v| v.is_finite()));
            }
        }
    }
}

#[test]
fn ngspice47_hot_id_gm_and_body_effect() {
    // @m1[id] includes the reverse drain junction current.
    for (kind, sign, vto, id, gm) in [
        (
            MosType::Nmos,
            1.,
            0.3513698346229937,
            2.4040652687862366e-4,
            5.665732660375006e-4,
        ),
        (
            MosType::Pmos,
            -1.,
            0.3223960633934256,
            2.571025230378408e-4,
            5.859171037476144e-4,
        ),
    ] {
        let m = model(kind).at_temperature(125.);
        close(m.vth, vto);
        let op = stamp(&m, [sign, sign * 1.2, 0., 0.]);
        close(op.f[0], sign * id);
        close(op.jf[1], gm);
    }
    let mut m = model(MosType::Nmos);
    m.tnom = Some(37.);
    m.phi = 0.7;
    m.gamma = 0.4;
    let op = stamp(&m.at_temperature(125.), [1., 1.2, 0., -0.2]);
    close(op.f[0], 2.323448970495455e-4);
    close(op.jf[1], 5.708542692400849e-4);
    close(op.jf[3], 1.3353412190519298e-4);
}

#[test]
fn ngspice47_bulk_diodes_follow_physical_terminals_in_both_modes() {
    for (kind, sign) in [(MosType::Nmos, 1.), (MosType::Pmos, -1.)] {
        for (temp, current, g) in [
            (27., 2.48562403921619e-6, 9.61002136031736e-5),
            (125., 2.0149653571534774e-3, 5.872842119867557e-2),
        ] {
            let m = model(kind).at_temperature(temp);
            for i in [0, 2] {
                let mut bias = [0., -sign, 0., 0.];
                bias[i] = -0.5 * sign;
                let op = stamp(&m, bias);
                close(op.f[i], -sign * current);
                close(op.f[3], sign * current);
                close(op.jf[4 * i + i], g);
                close(op.jf[4 * i + 3], -g);
                close(op.jf[12 + i], -g);
                assert_eq!(op.f[2 - i], 0.);
            }
            // JS=.01 A/m², AD=2p, AS=3p.
            let mut m = model(kind);
            m.js = 0.01;
            m.ad = 2e-12;
            m.asrc = 3e-12;
            let op = stamp(
                &m.at_temperature(temp),
                [-0.5 * sign, -sign, -0.5 * sign, 0.],
            );
            close(op.f[0], -sign * 2. * current);
            close(op.f[2], -sign * 3. * current);
        }
    }
}

#[test]
fn hot_reverse_junctions_follow_shockley_through_three_thermal_voltages() {
    let vt = 398.15 * 8.617330337217213e-5;
    for (kind, sign) in [(MosType::Nmos, 1.), (MosType::Pmos, -1.)] {
        let m = model(kind).at_temperature(125.);
        for i in [0, 2] {
            for z in [-3.000001_f64, -3., -2.999999] {
                let mut bias = [0., -sign, 0., 0.];
                bias[i] = -sign * z * vt;
                let op = stamp(&m, bias);
                let g = m.isat * z.exp() / vt;
                close(op.f[i], -sign * m.isat * z.exp_m1());
                close(op.f[3], -op.f[i]);
                close(op.jf[4 * i + i], g);
                let mut partial = LocalStamp::default();
                assert!(m.ac_jacobian_partial(&bias, i, &mut partial));
                close(partial.jf[4 * i + i], -sign * g / vt);
            }
        }
    }
}

#[test]
fn ngspice47_hard_cutoff_and_submillivolt_channel_modulation() {
    let m = model(MosType::Nmos);
    for gate in [0., 0.44, 0.45] {
        let op = stamp(&m, [1., gate, 0., 0.]);
        close(op.f[0], 1e-14);
        assert_eq!(op.jf[1], 0.);
    }
    for (d, s) in [(0, 2), (2, 0)] {
        let mut x = [0., 0.8, 0., 0.];
        x[d] = 0.0005;
        let op = stamp(&m, x);
        close(op.f[d], 1.7487674894143633e-7);
        close(op.jf[4 * d + 1], 5.00005e-7);
        // Terminal conductance includes both @m1[gds] and @m1[gbd].
        close(op.jf[4 * d + d], 3.495069925e-4 + 3.7922195720281694e-13);
        close(op.jf[4 * s + 1], -5.00005e-7);
    }
    let zero = stamp(&m, [0., 0.8, 0., 0.]);
    assert_eq!(zero.f[0], 0.);
    close(zero.jf[0], 3.5e-4 + 1e-14 / (300.15 * 8.617330337217213e-5));
}

#[test]
fn ten_megohm_pullup_only_sees_junction_leakage_below_threshold() -> Result<()> {
    use zams_solve::linear::Backend;

    let deck = parse_spice_str(
        "MOS1 cutoff\nVdd supply 0 1\nVg gate 0 0.44\nRpull supply drain 10meg",
        None,
    )?;
    // Only built-in devices are used.
    let mut b = unsafe { deck.circuit_builder()? };
    let drain = b.node("drain");
    let gate = b.node("gate");
    let m = Mos1::new(MosType::Nmos, drain, gate, GROUND, GROUND);
    // At Vgs = Vto - 10 mV the reverse drain junction draws Is + gmin * Vd.
    let expected = (1. - 1e7 * m.isat) / (1. + 1e7 * m.gmin);
    b.mos1(m);
    let mut c = b.build()?;
    let mut solve = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let op = c.operating_point(None, None, &Backend::Sparse)?;
        close(op[drain.0], expected);
        Ok(op.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(solve(1)?, solve(20)?);
    Ok(())
}

#[test]
fn ngspice47_meyer_ac_from_accumulation_through_saturation() {
    // Imaginary terminal supply currents / (2*pi*1 MHz), unit AC gate drive.
    for (vg, vd, gd, gs, gb) in [
        (-1., 0., 0., 0., 3.45314379969e-14),
        (0., 0., 0., 0., 2.5898578497674993e-14),
        (
            0.3,
            0.01,
            7.014198343120308e-15,
            9.89181817619531e-15,
            8.632859499224996e-15,
        ),
        (0.3, 1., 0., 1.1510479332299997e-14, 8.632859499224996e-15),
        (1.2, 0.3, 1.402839668624062e-14, 1.978363635239062e-14, 0.),
        (1.2, 1., 0., 2.3020958664599993e-14, 0.),
    ] {
        for (kind, sign) in [(MosType::Nmos, 1.), (MosType::Pmos, -1.)] {
            let mut m = model(kind);
            m.xqc = 1.; // Request the reciprocal ngspice-47 Meyer AC stamp.
            for (d, s) in [(0, 2), (2, 0)] {
                let mut x = [0., sign * vg, 0., 0.];
                x[d] = sign * vd;
                let op = stamp(&m, x);
                close(op.jq[5], gd + gs + gb);
                for (i, cap) in [(d, gd), (s, gs), (3, gb)] {
                    close(op.jq[4 * i + 1], -cap);
                    close(op.jq[4 + i], -cap);
                }
            }
        }
    }
}

#[test]
fn deck_temperature_and_forward_bulk_current_reach_the_mna_branches() -> Result<()> {
    use zams_solve::linear::Backend;

    let solve = |workers, temp, vd, vg| -> Result<_> {
        let deck = parse_spice_str(
            &format!(
                "MOS1 bias\n.options temp={temp} tnom=27 gmin=1e-30\nVd d 0 {vd}\nVg g 0 {vg} AC 1"
            ),
            None,
        )?;
        // Only built-in devices are used.
        let mut b = unsafe { deck.circuit_builder()? };
        let mut m = model(MosType::Nmos);
        m.terminals = [b.node("d"), b.node("g"), GROUND, GROUND];
        m.cj = 1e-15;
        b.mos1(m);
        let mut c = b.build()?;
        c.set_osdi_workers(workers);
        let drain = c.branch("vd").unwrap().0;
        let id = -c.operating_point(None, None, &Backend::Sparse)?[drain];
        let gm =
            c.map_ac_frequencies(&[1e6], None, workers, &Backend::Sparse, |p| -p.x[drain].re)?[0];
        Ok([id, gm])
    };
    for (temp, vd, vg, id, gm) in [
        (27, 1., 1.2, 2.8687500001e-4, 7.65e-4),
        (125, 1., 1.2, 2.4040652687862366e-4, 5.665732660375006e-4),
        (27, -0.7, -1., -5.6703467714222635e-3, 0.),
    ] {
        let one = solve(1, temp, vd, vg)?;
        close(one[0], id);
        close(one[1], gm);
        assert_eq!(
            one.map(f64::to_bits),
            solve(20, temp, vd, vg)?.map(f64::to_bits)
        );
    }
    Ok(())
}

#[test]
fn body_biased_transient_gate_charge_and_terminal_jacobian() -> Result<()> {
    for (kind, sign) in [("n", 1.), ("p", -1.)] {
        let c = parse_netlist(&format!(
            "simulator lang=spectre
             model dut mos1 type={kind} vth=0.45 gamma=0.5 phi=0.6 cox=3m cgso=0 cgdo=0 cgbo=0 cj=0
             M1 (d g s b) dut w=100u l=1u"
        ))?;
        let pins = ["d", "g", "s", "b"].map(|name| c.node(name).unwrap().0);
        let gate = pins[1];
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let mut bits = Vec::new();
            for (vd, vg) in [(1., 0.), (0.15, 1.2), (1., 0.6), (0., 0.), (0., 1.2)] {
                for reversed in [false, true] {
                    let mut x = c.initial();
                    for (i, v) in pins.into_iter().zip([vd, vg, 0., -1.]) {
                        x[i] = sign * v;
                    }
                    if reversed {
                        x.swap(pins[0], pins[2]);
                    }
                    let (_, cap) = c.transient_jacobians(0., &x)?;
                    if vg == 0. {
                        // With Vbs = -1 V, Von exceeds phi and Cgg = Cox W L.
                        close(c.ac_jacobians(0., &x)?.1.get(gate, gate), 300e-15);
                        close(cap.get(gate, gate), 300e-15);
                    }
                    bits.extend(c.charges(&x)?.into_iter().map(f64::to_bits));
                    for j in pins {
                        let at = |step: f64| {
                            let mut y = x.clone();
                            y[j] += step;
                            c.charges(&y)
                        };
                        // Cancel the linear truncation error when the source
                        // changes sides across a centered difference at Vds=0.
                        let h = 1e-6;
                        let (hi, lo) = (at(h)?, at(-h)?);
                        let (half_hi, half_lo) = (at(h / 2.)?, at(-h / 2.)?);
                        for i in pins {
                            let fd = (2. * (half_hi[i] - half_lo[i]) - 0.5 * (hi[i] - lo[i])) / h;
                            let got = cap.get(i, j);
                            assert!((got - fd).abs() < 2e-21, "({i},{j}) {got:e} vs {fd:e}");
                            bits.push(got.to_bits());
                        }
                    }
                }
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn saturation_gate_current_and_charge_slope_are_two_thirds_cox_wl() -> Result<()> {
    use zams_solve::linear::Backend;
    let omega = std::f64::consts::TAU * 1e6;
    for (kind, sign) in [(MosType::Nmos, 1.), (MosType::Pmos, -1.)] {
        for reversed in [false, true] {
            let mut b = CircuitBuilder::new();
            let g = b.node("g");
            let d = b.node("d");
            b.named_voltage(
                "vg",
                g,
                GROUND,
                Source::Dc(sign * 1.2),
                Complex64::new(1., 0.),
            )?;
            b.voltage(d, GROUND, Source::Dc(sign * 0.8));
            let mut m = model(kind);
            m.w = 100e-6;
            m.l = 10e-6;
            m.terminals = [d, g, GROUND, GROUND];
            if reversed {
                m.terminals.swap(0, 2);
            }
            let expected = 2. * m.cox * m.w * m.l / 3.;
            close(expected, 2.30209586646e-12);
            b.mos1(m);
            let c = b.build()?;
            let branch = c.branch("vg").unwrap().0;
            let run = |workers| {
                c.map_ac_frequencies(&[1e6; 20], None, workers, &Backend::Sparse, |p| {
                    p.x[branch].im.to_bits()
                })
            };
            let serial = run(1)?;
            assert_eq!(serial, run(20)?);
            close(-f64::from_bits(serial[0]) / omega, expected);
            let mut x = c.dc(0., &Backend::Sparse)?;
            let (_, cap) = c.transient_jacobians(0., &x)?;
            close(cap.get(g.0, g.0), expected);
            let h = 1e-5;
            x[g.0] += h;
            let plus = c.charges(&x)?[g.0];
            x[g.0] -= 2. * h;
            let minus = c.charges(&x)?[g.0];
            assert!(((plus - minus) / (2. * h * expected) - 1.).abs() < 1e-9);
        }
    }
    Ok(())
}

#[test]
fn spectre_switch_third_harmonic_at_quarter_millivolt() -> Result<()> {
    use std::f64::consts::TAU;
    let c = parse_netlist(
        "simulator lang=spectre
model sw mos1 type=n vto=0.5 kp=1m lambda=1 is=0 gmin=0 cox=0 cgso=0 cgdo=0 cgbo=0 cj=0
simulator lang=spice
Vd d 0 SIN(0 250u 1meg)
Vg g 0 1
M1 d g 0 0 sw W=1u L=1u
.end",
    )?;
    let drain = c.branch("vd").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let h = 1e-6 / 256.;
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                initial_step: h,
                max_step: h,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut third = 0.;
        for k in 1..=256 {
            sim.advance(f64::from(k) * h)?;
            third -= sim.x[drain.0] * (3. * TAU * f64::from(k) / 256.).sin() / 128.;
        }
        // Id = beta Vds (Vgt - Vds/2)(1 + lambda |Vds|) in both directions.
        // The third sine coefficient of sin(x)|sin(x)| is -8/(15 pi).
        let expected = -1e-3 * 0.5 * 250e-6_f64.powi(2) * 16. / (15. * TAU);
        assert!((third / expected - 1.).abs() < 1e-5, "{third:e}");
        Ok((third.to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn tr1um_level_one_scaled_diffusions_and_local_temperature() -> Result<()> {
    // Synthetic 1 um channel. ngspice-47 references use explicit SI geometry
    // and probe @m1[cbd] and @m1[cbs] separately from the gate capacitances.
    for (temp, id, cbd, cbs) in [
        (27, 5.737500000200003e-4, 3.2939088120131594e-15, 7e-15),
        (
            125,
            4.808130537572473e-4,
            3.4444144558442077e-15,
            7.793_210_408_543_42e-15,
        ),
    ] {
        let run = |workers, local: &str| -> Result<_> {
            let c = parse_netlist(&format!(
                "* 1um
                .options gmin=1e-30 scale=1u temp=27
                .model trn.1 nmos (level=1 tnom=27 vto=.45 kp=100u lambda=.02 tox=10n ld=.1u
                + cj=.001 cjsw=1e-10 mj=.5 mjsw=.3 pb=.8 lmin=1.2u lmax=2u wmin=1u wmax=10u)
                Vd d 0 1
                Vg g 0 1.2 AC 1
                Vs s 0 0
                Vb b 0 0
                M1 d g s b trn w=10 l=1.2 ad=2 as=3 pd=4 ps=5 m=2 {local}"
            ))?;
            c.set_osdi_workers(workers);
            let x = c.dc(0., &linear::Backend::Auto)?;
            close(-x[c.branch("vd").unwrap().0], id);
            let q = c.charges(&x)?;
            let cap = c.ac_jacobians(0., &x)?.1;
            let node = |name| c.node(name).unwrap().0;
            let bulk = node("b");
            for (pin, expected) in [("d", cbd), ("s", cbs)] {
                let got = -cap.get(node(pin), bulk);
                assert!(
                    (got / expected - 1.).abs() < 1e-6,
                    "{pin} {temp} {got:e} vs {expected:e}"
                );
            }
            assert!(q[bulk] < 0. && q.iter().sum::<f64>().abs() < 1e-28);
            let grid: Vec<_> = (1..=41).map(|n| f64::from(n) * 1e6).collect();
            let ac =
                c.map_ac_frequencies(&grid, None, workers, &linear::Backend::Auto, |point| {
                    point
                        .x
                        .iter()
                        .flat_map(|v| [v.re, v.im])
                        .collect::<Vec<_>>()
                })?;
            Ok(x.into_iter()
                .chain(q)
                .chain(ac.into_iter().flatten())
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        let reference = run(1, &format!("temp={temp} dtemp=5"))?;
        assert_eq!(run(20, &format!("dtemp={}", temp - 27))?, reference);
    }
    Ok(())
}

#[test]
fn level_one_charge_stays_on_physical_pins_in_reverse_mode() -> Result<()> {
    for (kind, sign) in [("nmos", 1.), ("pmos", -1.)] {
        let c = parse_netlist(&format!(
            "* reverse bias
            .options scale=1u
            .model dut {kind}(level=1 cj=.001 cjsw=1e-10 mj=0 mjsw=0 cbd=2f)
            M1 d g s b dut l=1 w=2 ad=10 as=3 pd=4 ps=5 m=2"
        ))?;
        let mut x = c.initial();
        let d = c.node("d").unwrap().0;
        let s = c.node("s").unwrap().0;
        let b = c.node("b").unwrap().0;
        x[d] = sign * 0.25;
        x[s] = sign * 0.75;
        let q = c.charges(&x)?;
        close(q[d], sign * 0.25 * 4.8e-15);
        close(q[s], sign * 0.75 * 7e-15);
        close(q[b], -q[d] - q[s]);
    }
    Ok(())
}
