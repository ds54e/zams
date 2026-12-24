//! #439 — conservative MOS1 charge, with the issue's W, L and oxide thickness.
use std::f64::consts::TAU;
use zams_solve::{linear::Backend, *};

const C: f64 = 3.9 * 8.854214871e-12 / 10e-9 * 4e-6 * 1e-6;

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance * C,
        "got {actual:e}, expected {expected:e} (error = {} C)",
        (actual - expected) / C
    );
}

fn stamp(m: &Mos1, x: [f64; 4], tran: bool) -> LocalStamp {
    let mut out = LocalStamp::default();
    m.evaluate(
        &EvalPoint {
            x: &x,
            time: 0.,
            init_lim: false,
            enable_lim: false,
            tran,
        },
        &mut out,
    );
    out
}

#[test]
fn mos1_conserves_charge_and_matches_all_terminal_derivatives() {
    for (kind, sign) in [(MosType::Nmos, 1.), (MosType::Pmos, -1.)] {
        let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
        m.w = 4e-6;
        m.cox = C / (m.w * m.l);
        m.cgso = 0.;
        m.cgdo = 0.;
        m.cgbo = 0.;
        m.cj = 0.;
        assert_eq!(m.xqc, 0.4);
        assert!(m.ac_charge_integrable());
        for (vd, vg) in [
            (0.1, -1.),
            (0.1, 0.3),
            (0.001, 0.452),   // both endpoints in the threshold rounding
            (0.0305, 0.4805), // low overdrive at pinch-off (#370)
            (0.15, 0.55),
            (0., 1.8),
            (0.45, 1.8),
            (1.35, 1.8),
            (1.6, 1.8),
        ] {
            let mut x = [vd, vg, 0., 0.].map(|v| sign * v);
            for (d, s) in [(0, 2), (2, 0)] {
                let t = stamp(&m, x, true);
                let ac = stamp(&m, x, false);
                assert_eq!(t.q.iter().sum::<f64>(), 0.);
                assert_eq!(ac.q, t.q);
                assert_eq!(ac.jq, t.jq);
                if vd == 0. {
                    assert_eq!(t.q[d], t.q[s]);
                    close(t.jq[4 * d + d], C / 3., 1e-14);
                    close(t.jq[4 * s + d], C / 6., 1e-14);
                } else if vd == 0.45 && vg == 1.8 {
                    // In the linear region, integrate the sheet
                    // sqrt(1.35² - (1.35² - 0.9²) z) against z and 1-z.
                    close(t.q[d], -sign * C * 0.5328, 1e-14);
                    close(t.q[s], -sign * C * 0.6072, 1e-14);
                } else if vg > m.vth && vd >= vg - m.vth {
                    close(t.q[1], sign * C * (vg - m.vth) * 2. / 3., 1e-14);
                    close(t.jq[4 * d + d], 0., 1e-14);
                    close(t.jq[4 * s + d], 0., 1e-14);
                    close(t.q[d], -0.4 * t.q[1], 1e-14);
                    close(t.q[s], -0.6 * t.q[1], 1e-14);
                    close(t.jq[4 * d + 1], -4. * C / 15., 1e-14);
                    close(t.jq[4 * s + 1], -6. * C / 15., 1e-14);
                }
                for j in 0..4 {
                    let h = 1e-6 * (vg - m.vth).abs().min(1.);
                    let [lo, hi] = [-h, h].map(|step| {
                        let mut y = x;
                        y[j] += step;
                        stamp(&m, y, true).q
                    });
                    for i in 0..4 {
                        // At pinch-off the second derivative jumps. Check
                        // both one-sided slopes against the shared tangent.
                        let cap = ac.jq[4 * i + j];
                        close((t.q[i] - lo[i]) / h, cap, 2e-6);
                        close((hi[i] - t.q[i]) / h, cap, 2e-6);
                    }
                    // Charge conservation and common-mode invariance.
                    close((0..4).map(|i| t.jq[4 * i + j]).sum(), 0., 1e-14);
                    close((0..4).map(|i| t.jq[4 * j + i]).sum(), 0., 1e-14);
                }
                x.swap(0, 2);
            }
        }
    }
}

fn circuit(drain: &str, gate: &str) -> Result<Circuit> {
    parse_netlist(&format!(
        "simulator lang=spectre
         model mn mos1 type=n vto=0.45 kp=200u lambda=0.02 gamma=0 phi=0.6 tnom=27 is=1e-14 tox=10n cgso=0 cgdo=0 cgbo=0 cj=0
         simulator lang=spice
         Vd d 0 {drain}
         Vg g 0 {gate}
         Vs s 0 0
         Mn d g s 0 mn w=4u l=1u
         .end"
    ))
}

fn branches(c: &Circuit) -> [usize; 3] {
    ["vd", "vg", "vs"].map(|name| c.branch(name).unwrap().0)
}

// Equal and opposite slopes at the same voltage cancel the DC channel
// current. Supply currents have the opposite sign to device currents.
fn ramp(c: Circuit, swing: f64) -> Result<[f64; 3]> {
    let pins = branches(&c);
    let h = 0.2e-12;
    let mut sim = Simulator::new(
        c,
        Config {
            adaptive: false,
            initial_step: h,
            max_step: h,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(150e-12)?;
    let up = pins.map(|i| sim.x[i]);
    sim.advance(350e-12)?;
    Ok(std::array::from_fn(|i| {
        (sim.x[pins[i]] - up[i]) * 100e-12 / (2. * swing)
    }))
}

#[test]
fn mos1_issue_439_strong_inversion_drain_ramp() -> Result<()> {
    let c = circuit("PULSE(0 1m 100p 100p 100p 100p 600p) AC 1", "1.8")?;
    let mut x = c.initial();
    x[c.node("g").unwrap().0] = 1.8;
    let d = c.node("d").unwrap().0;
    x[d] = 0.5e-3;
    let ac = c.ac_jacobians(0., &x)?.1;
    let expected = ["d", "g", "s"].map(|name| ac.get(c.node(name).unwrap().0, d));
    let measured = ramp(c, 1e-3)?;
    eprintln!(
        "#439 ramp: drain {:.6} fF, source coupling {:.6} fF",
        measured[0] * 1e15,
        -measured[2] * 1e15
    );
    for (got, cap) in measured.into_iter().zip(expected) {
        close(got, cap, 1e-6);
    }
    // The issue reports (Ivs_up - Ivs_down)/(2*slope), which has
    // the opposite sign to dQs/dVd. The old split gave +C/6 there.
    close(measured[0], C / 3., 3e-4);
    close(measured[1], -C / 2., 3e-4);
    close(-measured[2], -C / 6., 3e-4);
    Ok(())
}

#[test]
fn mos1_ac_pac_and_small_transient_currents_agree() -> Result<()> {
    // A tiny gate tone keeps the HB orbit in one region. Excite the drain
    // at zero Vds and the gate in saturation to probe the 40/60 partition.
    for (vd, drive, expected) in [
        ("0", 0, [C / 3., -C / 2., C / 6.]),
        ("1.6", 1, [-4. * C / 15., 2. * C / 3., -6. * C / 15.]),
    ] {
        let (drain, gate) = if drive == 0 {
            ("0 AC 1", "SIN(1.8 1u 100meg)")
        } else {
            (vd, "SIN(1.8 1u 100meg) AC 1")
        };
        let c = circuit(drain, gate)?;
        let hz = 1e9;
        let pins = branches(&c);
        let ac =
            c.map_ac_frequencies(&[hz], None, 1, &Backend::Sparse, |p| pins.map(|i| p.x[i]))?[0];
        let orbit = c.harmonic_balance(1e8, 2)?;
        let mut rhs = vec![Complex64::default(); c.initial().len()];
        rhs[pins[drive]] = Complex64::new(1., 0.);
        let pac = c.hb_pac(&orbit, hz, &rhs)?;
        let pulse = if drive == 0 {
            circuit("PULSE(-10u 10u 100p 100p 100p 100p 600p)", "1.8")?
        } else {
            circuit(vd, "PULSE(1.79999 1.80001 100p 100p 100p 100p 600p)")?
        };
        let tran = ramp(pulse, 20e-6)?;
        for i in 0..3 {
            close(-ac[i].im / (TAU * hz), expected[i], 1e-12);
            close(-pac[2][pins[i]].im / (TAU * hz), expected[i], 1e-12);
            close(tran[i], expected[i], 2e-6);
        }
    }
    Ok(())
}

#[test]
fn mos1_legacy_meyer_is_an_ac_only_opt_in() -> Result<()> {
    let mut m = Mos1::new(MosType::Nmos, Node(0), Node(1), Node(2), Node(3));
    m.cox = C / (m.w * m.l);
    m.cgdo = 0.;
    m.cj = 0.;
    let x = [0., 1.8, 0., 0.];
    let default = stamp(&m, x, true);
    close(default.jq[0], C / 3., 1e-14);
    for xqc in [0.6, 1.] {
        m.xqc = xqc;
        m.validate_parameters()?;
        assert!(!m.ac_charge_integrable());
        close(stamp(&m, x, false).jq[0], C / 2., 1e-14);
        let tran = stamp(&m, x, true);
        assert_eq!(tran.q, default.q);
        assert_eq!(tran.jq, default.jq);
    }
    for xqc in [0., 0.5, 1.1, f64::NAN] {
        m.xqc = xqc;
        assert!(m.validate_parameters().is_err());
    }
    Ok(())
}

#[test]
fn mos1_netlist_xqc_selects_only_the_ac_partition() -> Result<()> {
    for (model, instance) in [
        (
            "* Level one\n.model mn nmos level=1 vto=0.45 tox=10n",
            "Mn d g s 0 mn",
        ),
        (
            "simulator lang=spectre\nmodel mn mos1 tox=10n cgdo=0 cj=0",
            "Mn (d g s 0) mn",
        ),
    ] {
        // Both readers use Mos1::new's default. The optional Meyer stamp
        // is selected on the Rust model before it is added to a circuit.
        let c = parse_netlist(&format!("{model}\n{instance} w=4u l=1u"))?;
        let mut x = c.initial();
        x[c.node("g").unwrap().0] = 1.8;
        let d = c.node("d").unwrap().0;
        close(c.ac_jacobians(0., &x)?.1.get(d, d), C / 3., 1e-14);
        close(c.transient_jacobians(0., &x)?.1.get(d, d), C / 3., 1e-14);
    }
    for (xqc, expected) in [(0.4, C / 3.), (1., C / 2.)] {
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let g = b.node("g");
        let mut m = Mos1::new(MosType::Nmos, d, g, GROUND, GROUND);
        m.cox = C / (m.w * m.l);
        m.cgdo = 0.;
        m.cj = 0.;
        m.xqc = xqc;
        b.mos1(m);
        let c = b.build()?;
        let mut x = c.initial();
        x[g.0] = 1.8;
        close(c.ac_jacobians(0., &x)?.1.get(d.0, d.0), expected, 1e-14);
        close(
            c.transient_jacobians(0., &x)?.1.get(d.0, d.0),
            C / 3.,
            1e-14,
        );
    }
    Ok(())
}

#[test]
fn mos1_ac_drain_bias_sensitivity_tracks_partition() -> Result<()> {
    // At Vov = 0.6 V, Vds = 0.3 V, r = Vov/(2 Vov - Vds) = 2/3.
    // The drain supply sees -dQd/dVg = 2C/15 (3 + 2r + r² - 4r³)
    // for Ward–Dutton and 2C/3 (1 - r²) for Meyer. Differentiate
    // each expression with dr/dVds = 20/27 per volt.
    for (xqc, slope) in [(0.4, -16. / 81.), (1., -160. / 243.)] {
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let g = b.node("g");
        let vd = b.named_voltage("vd", d, GROUND, Source::Dc(0.3), Complex64::default())?;
        b.record_sens_source("vd", None)?;
        b.named_voltage("vg", g, GROUND, Source::Dc(1.05), Complex64::new(1., 0.))?;
        let mut m = Mos1::new(MosType::Nmos, d, g, GROUND, GROUND);
        m.xqc = xqc;
        let oxide = m.cox * m.w * m.l;
        b.mos1(m);
        let hz = 1e8;
        let table = b
            .build()?
            .ac_sensitivity(&[hz], (vd, GROUND), &Backend::Auto)?;
        let j = table
            .parameters
            .iter()
            .position(|(n, _)| n == "vd.dc")
            .unwrap();
        let got = table.points[0].derivatives[j].im / (TAU * hz * oxide);
        assert!(
            (got - slope).abs() < 1e-8,
            "xqc={xqc}, got {got} vs {slope}"
        );
    }
    Ok(())
}
