//! Independent AC, shooting PAC, and two-tone transient oracles.
use std::{f64::consts::TAU, sync::Arc};
use zams_solve::{
    floquet::{ForcedOrbit, Shooting},
    linear::Backend,
    passive::{PassiveModel, RlgcLine},
    *,
};

const F0: f64 = 16_777_216.;
const T: f64 = 1. / F0;
const F2: f64 = 1.25 * F0;
const A2: f64 = 1e-5;
const K: usize = 31;
type Z = Complex64;

fn tone(dc: f64, amplitude: f64, hz: f64, degrees: f64) -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[dc, amplitude, hz, 0., 0., degrees],
        T / 1024.,
        T,
    )?))
}

fn simulator(c: Circuit, samples: usize, method: Method) -> Result<Simulator> {
    let dt = T / samples as f64;
    Simulator::new(
        c,
        Config {
            initial_step: dt,
            max_step: dt,
            adaptive: false,
            method,
            ..Default::default()
        },
        vec![],
        true,
    )
}

#[derive(Debug, Clone, Copy)]
enum Link {
    Tline,
    Touchstone,
    Rlgc,
}

impl Link {
    fn stamp(self, b: &mut CircuitBuilder, p: Node, out: Node) -> Result<()> {
        let ports = [(p, GROUND), (out, GROUND)];
        match self {
            Self::Tline => {
                b.tline(Tline {
                    p1: p,
                    n1: GROUND,
                    p2: out,
                    n2: GROUND,
                    z0: 50.,
                    td: T / 8.,
                })?;
            }
            Self::Touchstone => {
                let mut hz = Vec::new();
                let mut data = Vec::new();
                let mut lines = include_str!("../support/hb-pac.s2p")
                    .lines()
                    .filter(|line| !line.starts_with('!'));
                assert_eq!(lines.next(), Some("# Hz S RI R 50"));
                for line in lines {
                    let values: Vec<f64> = line
                        .split_whitespace()
                        .map(|v| v.parse().unwrap())
                        .collect();
                    let &[f, r11, i11, r21, i21, r12, i12, r22, i22] = values.as_slice() else {
                        panic!("invalid two-port fixture record: {line}");
                    };
                    hz.push(f);
                    data.extend([
                        Z::new(r11, i11),
                        Z::new(r12, i12),
                        Z::new(r21, i21),
                        Z::new(r22, i22),
                    ]);
                }
                let model = PassiveModel::fit(2, &hz, &data, 1, Some(&[T / 16.; 2]))?;
                b.passive_nport(&[(p, GROUND, 50.), (out, GROUND, 50.)], Arc::new(model))?;
            }
            Self::Rlgc => {
                let mut line = RlgcLine::single(0.4, 12., 250e-9, 0.003, 105e-12);
                line.rs = Some(vec![2e-5]);
                line.gd = Some(vec![2e-14]);
                let hz: Vec<_> = (0..=100)
                    .map(|i| (f64::from(i) / 100.).powi(2) * 300e6)
                    .collect();
                PassiveModel::from_rlgc(&line, 50., &hz, 10)?.stamp(b, &ports)?;
            }
        }
        Ok(())
    }
}

fn network(link: Link, mixer: bool, probe: bool) -> Result<(Circuit, Node, Node)> {
    let mut b = CircuitBuilder::new();
    b.set_newton_tolerances(1e-10, 1e-15, 1e-11)?;
    let p = b.node("mixer");
    let out = b.node("out");
    b.named_current(
        "pump",
        GROUND,
        p,
        tone(0.008, 0.006, F0, 27.)?,
        Z::default(),
    )?;
    if probe {
        // The real transient contains both conjugate probe coefficients.
        b.current(GROUND, p, tone(0., A2, F2, 90.)?);
    }
    b.resistor(p, GROUND, 65.);
    b.capacitor(p, GROUND, 25e-12);
    if mixer {
        b.diode(p, GROUND, 1e-9, 0.035);
    }
    link.stamp(&mut b, p, out)?;
    b.resistor(out, GROUND, 80.);
    Ok((b.build()?, p, out))
}

fn reproducible(c: &Circuit, orbit: &HarmonicBalance, hz: f64, rhs: &[Z]) -> Result<Vec<Vec<Z>>> {
    c.set_osdi_workers(1);
    let one = c.hb_pac(orbit, hz, rhs)?;
    c.set_osdi_workers(20);
    let twenty = c.hb_pac(orbit, hz, rhs)?;
    assert_eq!(one.len(), 2 * orbit.harmonics.len() - 1);
    assert_eq!(one.len(), twenty.len());
    for (a, b) in one.iter().zip(twenty) {
        assert_eq!(a.len(), rhs.len());
        assert_eq!(a.len(), b.len());
        for (a, b) in a.iter().zip(b) {
            assert_eq!(
                [a.re.to_bits(), a.im.to_bits()],
                [b.re.to_bits(), b.im.to_bits()]
            );
        }
    }
    Ok(one)
}

#[test]
fn lti_vs_ac_on_signed_frequencies() -> Result<()> {
    for link in [Link::Tline, Link::Touchstone, Link::Rlgc] {
        let (c, p, _) = network(link, false, false)?;
        let k = 4;
        let orbit = c.harmonic_balance(F0, k)?;
        let ac = c
            .map_ac_frequencies(&[F2], Some("pump"), 1, &Backend::Sparse, |pt| pt.x)?
            .pop()
            .unwrap();
        let mut rhs = vec![Z::default(); ac.len()];
        rhs[p.0] = Z::new(0.6, -0.8);
        let mut worst = 0_f64;
        for f in [F2, -F2] {
            let pac = reproducible(&c, &orbit, f, &rhs)?;
            for (i, block) in pac.iter().enumerate() {
                for (&v, &a) in block.iter().zip(&ac) {
                    let expected = if f > 0. { a } else { a.conj() } * rhs[p.0];
                    if i == k {
                        if expected.abs() > 0. {
                            worst = worst.max((v - expected).abs() / expected.abs());
                        }
                        assert!(
                            (v - expected).abs() <= 1e-10 * expected.abs(),
                            "{link:?} {f}: {v:?} vs {expected:?}"
                        );
                    } else {
                        assert!(v.abs() <= 1e-10, "{link:?} h={}", i as i32 - k as i32);
                    }
                }
            }
        }
        eprintln!("{link:?} LTI max relative error {worst:e}");
    }
    Ok(())
}

#[test]
fn rejects_overlapping_grids_including_endpoints() -> Result<()> {
    let (c, p, _) = network(Link::Tline, false, false)?;
    let k = 3;
    let orbit = c.harmonic_balance(F0, k)?;
    let mut rhs = vec![Z::default(); c.initial().len()];
    rhs[p.0] = Z::new(0., 1.);
    for m in -6..=6 {
        let hz = f64::from(m) * F0 / 2.;
        for err in [
            c.hb_pac(&orbit, hz, &rhs).unwrap_err(),
            c.hb_pxf(&orbit, hz, (p, GROUND)).unwrap_err(),
        ] {
            assert!(err.to_string().contains("alias"), "{err}");
        }
    }
    for f in [-3.5 * F0, 3.5 * F0, (0.5 + 1e-13) * F0] {
        c.hb_pac(&orbit, f, &rhs)?;
        c.hb_pxf(&orbit, f, (p, GROUND))?;
    }
    assert!(c.hb_pac(&orbit, F2, &[]).is_err());
    assert!(c.hb_pac(&orbit, f64::NAN, &rhs).is_err());
    assert!(c.hb_pxf(&orbit, f64::NAN, (p, GROUND)).is_err());
    assert!(c.hb_pxf(&orbit, F2, (Node(rhs.len()), p)).is_err());
    Ok(())
}

#[test]
fn rejects_unresolved_jacobian_harmonics_on_a_resolved_orbit() -> Result<()> {
    // With p = cos(wt) and u = 0 the flow (or charge) T_d(p)*u is
    // identically zero. Its u derivative is cos(dwt), invisible to HB.
    struct Mixer {
        nodes: [Node; 2],
        degree: usize,
        charge: bool,
    }
    impl DeviceEval for Mixer {
        fn nodes(&self) -> &[Node] {
            &self.nodes
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            !self.charge
        }
        fn has_nonlinear_charge(&self) -> bool {
            self.charge
        }
        fn charge_conserving_terminals(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let (pump, u) = (p.x[0], p.x[1]);
            let (mut prev, mut t) = (1., pump);
            let (mut dprev, mut dt) = (0., 1.);
            for _ in 2..=self.degree {
                (dprev, dt) = (dt, 2. * t + 2. * pump * dt - dprev);
                (prev, t) = (t, 2. * pump * t - prev);
            }
            let (value, jac, scale) = if self.charge {
                (&mut s.q, &mut s.jq, 1e-15)
            } else {
                (&mut s.f, &mut s.jf, 1.)
            };
            value[1] = scale * t * u;
            jac[2] = scale * dt * u;
            jac[3] = scale * t;
            EvalFlags::default()
        }
    }
    // On 16 samples T_16 folds into DC and T_14 folds into the 2K bin.
    let half_offset_degrees = 180. * std::f64::consts::FRAC_1_SQRT_2 / 16.;
    for (degree, charge, phase) in [
        (16, false, 90.),
        (14, true, 90.),
        (32, false, 90.),
        // The 16- and 32-point estimates agree at this phase, both falsely
        // reporting cos(16 * offset) as the DC Jacobian.
        (32, false, 90. - half_offset_degrees),
        (64, false, 90. - half_offset_degrees),
    ] {
        let mut b = CircuitBuilder::new();
        let p = b.node("pump");
        let u = b.node("probe");
        b.voltage(p, GROUND, tone(0., 1., F0, phase)?);
        b.rf_port(u, GROUND, 0.5, 0.)?;
        if charge {
            // Keep incremental storage positive. The constant shunt
            // changes only DC, leaving the omitted harmonic unchanged.
            b.capacitor(u, GROUND, 2e-15);
        }
        b.device(Box::new(Mixer {
            nodes: [p, u],
            degree,
            charge,
        }));
        let c = b.build()?;
        let orbit = c.harmonic_balance(F0, 1)?;
        let mut rhs = vec![Z::default(); c.initial().len()];
        rhs[u.0].re = 1.;
        let harmonic = if degree == 14 { 2 } else { 0 };
        let reference = orbit.harmonics[1][p.0];
        let hot_error = c.hb_hot_ports(&orbit, 1, reference).unwrap_err();
        let kind = if charge { "charge" } else { "flow" };
        assert!(
            hot_error.to_string().contains(&format!(
                "unresolved HB tangent {kind} Jacobian harmonic {harmonic}"
            )),
            "{hot_error}"
        );
        for err in [
            c.hb_pac(&orbit, F2, &rhs).unwrap_err(),
            c.hb_pxf(&orbit, F2, (u, GROUND)).unwrap_err(),
        ] {
            assert!(
                err.to_string()
                    .contains(&format!("unresolved HB PAC Jacobian harmonic {harmonic}")),
                "{err}"
            );
        }

        // Increase the grid until the high-order coefficient no longer aliases.
        let k = (degree / 4).max(4);
        let orbit = c.harmonic_balance(F0, k)?;
        let bands = c.hb_pac(&orbit, F2, &rhs)?;
        // Resolving G's coefficients does not close the tangent sidebands.
        // For flow mixing, V = I/(2+cos(dθ)), so S = 4/√3 - 1.
        match c.hb_hot_ports(&orbit, 1, reference) {
            Err(err) => assert!(
                err.to_string().contains("tangent harmonic truncation"),
                "{err}"
            ),
            Ok(hot) if !charge => {
                let exact = 4. / 3_f64.sqrt() - 1.;
                assert!((hot[0].s[0][0] - Z::new(exact, 0.)).abs() < 1e-8);
                assert!(hot[0].t[0][0].abs() < 1e-8);
            }
            Ok(_) => panic!("unresolved charge sidebands accepted"),
        }
        if degree == 16 && !charge {
            match c.hb_sp(&orbit, F0 / 4.) {
                Err(err) => assert!(
                    err.to_string().contains("tangent harmonic truncation"),
                    "{err}"
                ),
                Ok(point) => {
                    let exact = Z::new(4. / 3_f64.sqrt() - 1., 0.);
                    for side in 0..2 {
                        assert!((point.s[side][side] - exact).abs() < 1e-8);
                        assert!(point.s[side][1 - side].abs() < 1e-8);
                    }
                }
            }
        }
        for (index, band) in bands.iter().enumerate() {
            let expected = if index == k {
                let susceptance = if charge { TAU * F2 * 2e-15 } else { 0. };
                Z::new(1., 0.) / Z::new(2., susceptance)
            } else {
                Z::default()
            };
            assert!((band[u.0] - expected).abs() < 1e-12);
        }
    }
    Ok(())
}

#[test]
fn nonlinear_flow_and_charge_vs_shooting_pac() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("out");
    b.current(GROUND, p, tone(3e-4, 2e-4, F0, -19.)?);
    b.resistor(p, GROUND, 1000.);
    b.diode(p, GROUND, 1e-9, 0.035);
    b.nonlinear_capacitor(NonlinearCapacitor::new(p, GROUND, 2e-12, 15e-12));
    let c = b.build()?;
    let rhs = [Z::new(0.0001, -0.0002)];
    let hb = c.harmonic_balance(F0, K)?;
    let pac = reproducible(&c, &hb, F2, &rhs)?;
    let s = simulator(c, 4096, Method::TrBdf2)?;
    let orbit = ForcedOrbit::shoot(
        &s,
        Shooting {
            period: T,
            max_newton: 8,
            atol: 1e-12,
            rtol: 1e-10,
        },
    )?;
    let mut worst = 0_f64;
    for h in -3..=3 {
        let reference = orbit.pac(F2, &rhs, p, h)?.sideband;
        let actual = pac[(K as i32 + h) as usize][p.0];
        let rel = (actual - reference).abs() / reference.abs();
        assert!(
            rel <= 1e-4,
            "h={h}: {actual:?} vs {reference:?}, rel={rel:e}"
        );
        worst = worst.max(rel);
    }
    eprintln!("shooting PAC max relative error {worst:e}");
    Ok(())
}

fn dispersive_im3(link: Link) -> Result<()> {
    let (c, p, out) = network(link, true, false)?;
    let mut rhs = vec![Z::default(); c.initial().len()];
    rhs[p.0].re = A2 / 2.;
    let orbit = c.harmonic_balance(F0, K)?;
    let pac = reproducible(&c, &orbit, F2, &rhs)?;
    let (two_tone, _, _) = network(link, true, true)?;
    let samples = 1024;
    let mut sim = simulator(two_tone, samples, Method::SpiceTrap)?;
    // Four pump periods contain integer cycles of both tones and every
    // detected frequency. Integrate after the startup response has decayed.
    let harmonics = [-2, -1, 0, 1, 2];
    let mut detected = [Z::default(); 5];
    for i in 0..4 * samples {
        let t = (24. + i as f64 / samples as f64) * T;
        sim.advance(t)?;
        for (&h, sum) in harmonics.iter().zip(&mut detected) {
            let hz = (F2 + f64::from(h) * F0).abs();
            let (s, c) = (-TAU * hz * t).sin_cos();
            *sum += Z::new(c, s) * (sim.x[out.0] / (4 * samples) as f64);
        }
    }
    for (h, reference) in harmonics.into_iter().zip(detected) {
        let band = pac[(K as i32 + h) as usize][out.0];
        let physical = if F2 + f64::from(h) * F0 < 0. {
            band.conj()
        } else {
            band
        };
        let ratio = physical / reference;
        let db = 20. * ratio.abs().log10();
        let degrees = ratio.im.atan2(ratio.re).to_degrees();
        eprintln!("{link:?} h={h}: {db:.5} dB, {degrees:.5} deg");
        assert!(
            db.abs() <= 0.1 && degrees.abs() <= 1.,
            "{physical:?} vs {reference:?}"
        );
    }
    Ok(())
}

#[test]
fn tline_mixer_vs_transient() -> Result<()> {
    dispersive_im3(Link::Tline)
}
#[test]
fn touchstone_mixer_vs_transient() -> Result<()> {
    dispersive_im3(Link::Touchstone)
}
#[test]
fn rlgc_mixer_vs_transient() -> Result<()> {
    dispersive_im3(Link::Rlgc)
}

#[test]
fn opaque_conduction_window_between_phase_samples_rejects_pac_and_pxf() -> Result<()> {
    struct Window {
        nodes: [Node; 2],
        charge: bool,
        slope: f64,
    }
    impl DeviceEval for Window {
        fn nodes(&self) -> &[Node] {
            &self.nodes
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            !self.charge
        }
        fn has_nonlinear_charge(&self) -> bool {
            self.charge
        }
        fn charge_conserving_terminals(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            // The probe is zero along the entire orbit. Only the small-signal
            // response sees the window between adjacent 1024-point samples.
            let (pump, probe) = (p.x[0], p.x[1]);
            let window = if pump > 0.001 && pump < 0.002 { 1. } else { 0. };
            let (value, jac, scale) = if self.charge {
                (&mut s.q, &mut s.jq, 1e-12)
            } else {
                (&mut s.f, &mut s.jf, 1.)
            };
            jac[3] = scale * (self.slope * pump + window);
            jac[2] = scale * self.slope * probe;
            value[1] = jac[3] * probe;
            EvalFlags::default()
        }
    }
    for (charge, slope) in [(false, 0.), (true, 0.), (false, 0.25)] {
        let mut b = CircuitBuilder::new();
        let p = b.node("pump");
        let u = b.node("probe");
        b.named_voltage("pump", p, GROUND, tone(0., 1., F0, 90.)?, Z::default())?;
        b.resistor(u, GROUND, 1.);
        b.device(Box::new(Window {
            nodes: [p, u],
            charge,
            slope,
        }));
        let c = b.build()?;
        let mut rhs = vec![Z::default(); c.initial().len()];
        rhs[u.0].re = 1.;
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let orbit = c.harmonic_balance(F0, 1)?;
            for err in [
                c.hb_pac(&orbit, F2, &rhs).unwrap_err(),
                c.hb_pxf(&orbit, F2, (u, GROUND)).unwrap_err(),
            ] {
                assert!(err.to_string().contains("unresolved HB tangent"), "{err}");
            }
        }
    }
    Ok(())
}

#[test]
fn small_lo_shooting_mixer() -> Result<()> {
    struct Mixer([Node; 3]);
    impl DeviceEval for Mixer {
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
            s.f[0] = -p.x[1] * p.x[2];
            s.jf[1] = -p.x[2];
            s.jf[2] = -p.x[1];
            EvalFlags::default()
        }
    }
    // Downconvert a unit input to 1 Hz. With RC = 0.1 s the filter
    // responds by only about 5e-11 V per LO cycle at the smaller amplitude.
    let hz = 100e6;
    for amplitude in [1e-3, 0.1] {
        let mut b = CircuitBuilder::new();
        let [lo, input, mix, out] = ["lo", "in", "mix", "out"].map(|s| b.node(s));
        b.voltage(lo, GROUND, tone(0., amplitude, hz, 0.)?);
        let src = b.voltage(input, GROUND, Source::Dc(0.));
        let branch = b.dependent_voltage("Bmix", mix, GROUND)?;
        b.device(Box::new(Mixer([branch, lo, input])));
        b.resistor(mix, out, 1e3);
        b.capacitor(out, GROUND, 100e-6);
        let c = b.build()?;
        let mut rhs = vec![Z::default(); c.initial().len()];
        rhs[src.0].re = 1.;
        let run = |osdi_workers| -> Result<_> {
            let step = 1. / hz / 200.;
            let sim = Simulator::new(
                c.worker_clone()?,
                Config {
                    initial_step: step,
                    max_step: step,
                    adaptive: false,
                    osdi_workers,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1. / hz,
                    max_newton: 10,
                    atol: 1e-9,
                    rtol: 1e-7,
                },
            )?;
            let actual = orbit.pac(hz + 1., &rhs, out, -1)?.sideband;
            let expected = Z::new(0., 0.5 * amplitude) / Z::new(1., TAU * 0.1);
            assert!(
                (actual - expected).abs() < 1e-5 * expected.abs(),
                "{actual:?} vs {expected:?}"
            );
            Ok((actual.re.to_bits(), actual.im.to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}
