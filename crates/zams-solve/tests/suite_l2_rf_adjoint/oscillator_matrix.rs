//! Autonomous HB vs independently closed TR-BDF2 sections. Normalized
//! components give angular frequencies near one radian per second.
use std::f64::consts::TAU;
use zams_solve::{
    floquet::{AutonomousOrbit, AutonomousShooting, Shooting},
    *,
};

enum Law {
    Cubic(f64),
    Rlc,
    Hopf,
    Varactor(f64),
}
struct Element(Vec<Node>, Law);
impl DeviceEval for Element {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        !self.has_nonlinear_charge()
    }
    fn has_nonlinear_charge(&self) -> bool {
        matches!(self.1, Law::Varactor(_))
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn noise_capability(&self) -> NoiseCapability {
        NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(vec![])
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let n = self.0.len();
        s.clear(n);
        let x = p.x[0];
        match self.1 {
            Law::Cubic(k) => {
                let u = p.x[n - 1];
                s.f[0] = k * u * u * u;
                s.jf[n - 1] = 3. * k * u * u;
            }
            Law::Rlc => {
                let i = p.x[1];
                let a = 0.1 * (x * x + i * i - 1.);
                s.f.copy_from_slice(&[a * x, -a * i]);
                s.jf.copy_from_slice(&[
                    a + 0.2 * x * x,
                    0.2 * x * i,
                    -0.2 * x * i,
                    -a - 0.2 * i * i,
                ]);
            }
            Law::Hopf => {
                let y = p.x[1];
                let a = 0.1 * (x * x + y * y - 1.);
                s.f.copy_from_slice(&[a * x + y, a * y - x]);
                s.jf.copy_from_slice(&[
                    a + 0.2 * x * x,
                    1. + 0.2 * x * y,
                    0.2 * x * y - 1.,
                    a + 0.2 * y * y,
                ]);
            }
            Law::Varactor(k) => {
                s.q[0] = x * (p.x[1] + k * x * x);
                s.jq[0] = p.x[1] + 3. * k * x * x;
                s.jq[1] = x;
            }
        }
        EvalFlags::default()
    }
}
fn cubic(b: &mut CircuitBuilder, out: Node, input: Node, g: f64) {
    let pins = if out == input {
        vec![out]
    } else {
        vec![out, input]
    };
    b.device(Box::new(Element(pins, Law::Cubic(g))));
}

pub(super) fn oscillator(name: &str) -> Result<(Circuit, AutoHb)> {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let mut reference = GROUND;
    let mut omega = 1.;
    let mut k = 15;
    match name {
        "Hopf" => {
            let y = b.node("y");
            for v in [x, y] {
                b.capacitor(v, GROUND, 1.);
                b.resistor(v, GROUND, 100.);
            }
            b.device(Box::new(Element(vec![x, y], Law::Hopf)));
        }
        "diode tank" => {
            b.capacitor(x, GROUND, 1.);
            b.inductor(x, GROUND, 1.);
            b.vccs(x, GROUND, x, GROUND, -1e-3);
            b.diode(x, GROUND, 1e-8, 0.025);
            b.diode(GROUND, x, 1e-8, 0.025);
            k = 31;
        }
        "MOS diff-LC" => {
            let y = b.node("y");
            reference = y;
            let rail = b.node("rail");
            let tail = b.node("tail");
            b.voltage(rail, GROUND, Source::Dc(1.5));
            b.current(tail, GROUND, Source::Dc(1e-4));
            b.resistor(x, y, 1. / 1.25e-4);
            for (d, g) in [(x, y), (y, x)] {
                b.capacitor(d, GROUND, 1e-11);
                b.inductor(d, rail, 1e-7);
                // Finite tank loss damps the otherwise independent common mode.
                b.resistor(d, rail, 2e4);
                let mut m = Mos1::new(MosType::Nmos, d, g, tail, GROUND);
                m.lambda = 0.;
                b.mos1(m);
            }
            k = 31;
            omega = 1e9;
        }
        "Wien" => {
            // Unit RC bridge. y is the series capacitor voltage.
            // i = A(x)-x-y, y'=i, x'=i-x, A=3.05x-x^3/15.
            let y = b.node("series");
            b.resistor(x, GROUND, 1.);
            for v in [x, y] {
                b.capacitor(v, GROUND, 1.);
                b.vccs(v, GROUND, x, GROUND, -2.05);
                b.vccs(v, GROUND, y, GROUND, 1.);
                cubic(&mut b, v, x, 1. / 15.);
            }
        }
        "Colpitts" => {
            let y = b.node("tap");
            b.inductor(x, GROUND, 1.);
            b.capacitor(x, y, 2.);
            b.capacitor(y, GROUND, 2.);
            b.resistor(y, GROUND, 50.);
            b.resistor(x, GROUND, 20.);
            b.vccs(x, GROUND, y, GROUND, -0.21);
            cubic(&mut b, x, y, 0.53);
        }
        "5-stage ring" | "4-stage diff ring" => {
            let differential = name.starts_with('4');
            let stages = if differential { 4 } else { 5 };
            let angle = TAU / (2. * stages as f64);
            omega = angle.tan();
            let gain = 1.04 / angle.cos();
            let nodes: Vec<_> = (0..stages)
                .map(|i| {
                    let p = if i == 0 { x } else { b.node(&format!("p{i}")) };
                    let n = if differential {
                        b.node(&format!("n{i}"))
                    } else {
                        GROUND
                    };
                    (p, n)
                })
                .collect();
            reference = nodes[0].1;
            for (i, &(p, n)) in nodes.iter().enumerate() {
                let (u, v) = nodes[(i + stages - 1) % stages];
                let g = if differential {
                    if i == 0 {
                        -0.5 * gain
                    } else {
                        0.5 * gain
                    }
                } else {
                    gain
                };
                for (out, sign) in [(p, 1.), (n, -1.)] {
                    if out == GROUND {
                        continue;
                    }
                    b.resistor(out, GROUND, 1.);
                    b.capacitor(out, GROUND, 1.);
                    b.vccs(out, GROUND, u, v, sign * g);
                    cubic(&mut b, out, out, 0.05);
                }
            }
        }
        "analytic RLC" => {
            // Unit energy circle with radial restoration. With omega=C=1
            // the thermal voltage PPV is a unit sinusoid.
            let i = b.inductor(x, GROUND, 1.);
            b.capacitor(x, GROUND, 1.);
            b.resistor(x, GROUND, 10.);
            b.vccs(x, GROUND, x, GROUND, -0.1);
            b.device(Box::new(Element(vec![x, i], Law::Rlc)));
        }
        "negative-gm LC" | "VCO A" | "VCO B" | "loaded LC" => {
            let loss = 0.1;
            b.inductor(x, GROUND, 1.);
            b.resistor(x, GROUND, 1. / loss);
            b.vccs(x, GROUND, x, GROUND, -2. * loss);
            cubic(&mut b, x, x, 4. * loss / 3.);
            if name.starts_with("VCO") {
                let tune = b.node("tune");
                let (dc, curvature) = if name == "VCO A" {
                    (0.5, 0.04)
                } else {
                    (0.6, -0.02)
                };
                b.voltage(tune, GROUND, Source::Dc(dc));
                b.capacitor(x, GROUND, 0.5);
                b.device(Box::new(Element(vec![x, tune], Law::Varactor(curvature))));
            } else {
                b.capacitor(x, GROUND, 1.);
            }
            if name == "loaded LC" {
                // A buffered RC fanout with 65 distinct nonzero responses.
                for i in 0..65 {
                    let v = b.node(&format!("load{i}"));
                    b.capacitor(v, GROUND, 1.);
                    b.resistor(v, GROUND, 1. + i as f64 * 0.01);
                    b.vccs(v, GROUND, x, GROUND, -1.);
                }
                k = 31;
            }
        }
        _ => unreachable!(),
    }
    Ok((
        b.build()?,
        AutoHb {
            probe: (x, reference),
            frequency_band_hz: (0.8 * omega / TAU, 1.2 * omega / TAU),
            initial_amplitude: 0.05,
            harmonics: k,
        },
    ))
}

pub(super) fn seed(hb: &HarmonicBalance) -> Vec<f64> {
    let mut x: Vec<_> = hb.harmonics[0].iter().map(|z| z.re).collect();
    for (h, band) in hb.harmonics.iter().enumerate().skip(1) {
        for (v, z) in x.iter_mut().zip(band) {
            *v += 2. * [z.re, z.im, -z.re, -z.im][h % 4];
        }
    }
    x
}
fn verify(name: &str) -> Result<()> {
    let (c, opt) = oscillator(name)?;
    let hb = c.harmonic_balance_auto(opt)?;
    let ppv = c.hb_auto_adjoint(&hb)?;
    assert!(ppv.normalization_error <= 1e-6);
    if name == "analytic RLC" {
        let expected = 1.380649e-23 * 300.15 / 10.;
        assert!((c.hb_auto_pnoise(&hb)?.c / expected - 1.).abs() < 1e-6);
    }
    let mut sim = Simulator::new(c.worker_clone()?, Config::default(), vec![], true)?;
    sim.x = seed(&hb).into();
    let probe = opt.probe.0;
    let cfg = AutonomousShooting {
        shooting: Shooting {
            period: 1. / hb.frequency_hz,
            max_newton: 15,
            atol: 1e-11,
            rtol: 1e-9,
        },
        intervals: 1024,
        probe,
        v_cross: hb.harmonics[0][probe.0].re,
        min_swing: 0.02,
        mesh_rtol: 1e-3,
    };
    let shot = AutonomousOrbit::shoot(&sim, cfg)?;
    assert!((shot.period * hb.frequency_hz - 1.).abs() < 1e-3);
    for frac in [1e-5, 1e-4, 1e-3, 1e-2] {
        let f = hb.frequency_hz * frac;
        let a = c.hb_auto_pnoise_at(&hb, f)?;
        let b = shot.phase_noise_at(f)?;
        let db = a.l_dbc_per_hz - b.l_dbc_per_hz;
        assert!(db.abs() <= 1., "{name} offset {f}: {db} dB");
    }
    assert!(shot.phase_normalization_error()? <= 1e-6);
    eprintln!(
        "{name} normalization {:e} shooting {:e}",
        ppv.normalization_error,
        shot.phase_normalization_error()?
    );
    Ok(())
}
#[test]
fn oscillator_matrix() {
    let mut executed = 0;
    for name in [
        "Hopf",
        "analytic RLC",
        "diode tank",
        "MOS diff-LC",
        "VCO A",
        "VCO B",
        "negative-gm LC",
        "Wien",
        "Colpitts",
        "5-stage ring",
        "4-stage diff ring",
        "loaded LC",
    ] {
        match verify(name) {
            Ok(()) => executed += 1,
            Err(e) => eprintln!("{name}: {e}"),
        }
    }
    assert!(executed >= 12, "{executed} executed");
}

#[test]
fn rejects_unresolved_mesh_and_truncated_cached_orbit() -> Result<()> {
    let (c, opt) = oscillator("negative-gm LC")?;
    let mut hb = c.harmonic_balance_auto(opt)?;
    c.hb_auto_adjoint(&hb)?;
    let mut sim = Simulator::new(c.worker_clone()?, Config::default(), vec![], true)?;
    sim.x = seed(&hb).into();
    let cfg = AutonomousShooting {
        shooting: Shooting {
            period: 1. / hb.frequency_hz,
            max_newton: 15,
            atol: 1e-11,
            rtol: 1e-9,
        },
        intervals: 8,
        probe: opt.probe.0,
        v_cross: 0.,
        min_swing: 0.1,
        mesh_rtol: 1e-6,
    };
    assert!(AutonomousOrbit::shoot(&sim, cfg).is_err());
    hb.harmonics.truncate(2);
    assert!(c.hb_auto_adjoint(&hb).is_err());
    Ok(())
}

#[test]
fn rejects_repelling_and_second_neutral_modes_above_64_rows() -> Result<()> {
    for conductance in [-0.1, 0.] {
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        let y = b.node("y");
        for v in [x, y] {
            b.capacitor(v, GROUND, 1.);
        }
        b.device(Box::new(Element(vec![x, y], Law::Hopf)));
        // A silent bank of decaying perturbations. Only the last one
        // changes stability, with no effect on the nominal waveform.
        for j in 0..65 {
            let z = b.node(&format!("z{j}"));
            b.capacitor(z, GROUND, 1.);
            b.vccs(z, GROUND, z, GROUND, if j == 64 { conductance } else { 1. });
        }
        let c = b.build()?;
        let mut harmonics = vec![vec![Complex64::default(); 67]; 2];
        harmonics[1][x.0].re = 0.5;
        harmonics[1][y.0].im = -0.5;
        let hb = HarmonicBalance {
            harmonics,
            frequency_hz: 1. / TAU,
            fft_size: 16,
        };
        let err = c.hb_auto_adjoint(&hb).unwrap_err();
        assert!(err.to_string().contains("transverse Floquet"), "{err}");
    }
    Ok(())
}
