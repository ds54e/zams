//! Independent free-running oscillator oracles.
use std::f64::consts::TAU;
use zams_solve::*;

struct Cubic {
    node: Node,
    linear: f64,
    cubic: f64,
}
impl DeviceEval for Cubic {
    fn noise_capability(&self) -> zams_solve::NoiseCapability {
        zams_solve::NoiseCapability::WhiteOnly
    }
    fn nodes(&self) -> &[Node] {
        std::slice::from_ref(&self.node)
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
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(vec![])
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let x = p.x[0];
        s.f[0] = x * (self.linear + self.cubic * x * x);
        s.jf[0] = self.linear + 3. * self.cubic * x * x;
        EvalFlags::default()
    }
}

fn options(p: Node, omega: f64, k: usize) -> AutoHb {
    AutoHb {
        probe: (p, GROUND),
        frequency_band_hz: (0.8 * omega / TAU, 1.2 * omega / TAU),
        harmonics: k,
        initial_amplitude: 0.05,
    }
}

fn voltage_at(hb: &HarmonicBalance, node: Node, theta: f64) -> f64 {
    series_at(&hb.harmonics, node, theta)
}

fn series_at(harmonics: &[Vec<Complex64>], node: Node, theta: f64) -> f64 {
    harmonics[0][node.0].re
        + harmonics
            .iter()
            .enumerate()
            .skip(1)
            .map(|(h, x)| {
                let (s, c) = (h as f64 * theta).sin_cos();
                2. * (c * x[node.0].re - s * x[node.0].im)
            })
            .sum::<f64>()
}

#[test]
fn van_der_pol_weakly_nonlinear() -> Result<()> {
    // v'' + μ(v² - 1)v' + v = 0. Lindstedt expansion for the peak
    // voltage and angular frequency, with remainders of order μ^4.
    let mu = 0.01;
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.capacitor(v, GROUND, 1.);
    let branch = b.inductor(v, GROUND, 1.);
    b.device(Box::new(Cubic {
        node: v,
        linear: -mu,
        cubic: mu / 3.,
    }));
    let circuit = b.build()?;
    let cfg = options(v, 1., 7);
    circuit.set_osdi_workers(1);
    let hb = circuit.harmonic_balance_auto(cfg)?;
    // At weak damping v = 2 cos(theta), i_L = 2 sin(theta) + O(mu).
    // grad(theta) = (-sin, cos)/2. The inductor residual has C_ii = -1.
    let ppv = circuit.hb_auto_adjoint(&hb)?;
    assert!(ppv.mu.abs() <= 1e-9 && ppv.normalization_error <= 1e-6);
    for i in 0..128 {
        let theta = TAU * i as f64 / 128.;
        let (s, c) = theta.sin_cos();
        for (row, expected) in [(v, -0.5 * s), (branch, -0.5 * c)] {
            let actual = series_at(&ppv.harmonics, row, theta);
            assert!((actual - expected).abs() < mu, "{actual} vs {expected}");
        }
    }
    // The physical phase gradient z_i obeys z_i'' + z_i =
    // -mu sin(3 theta)/2 + O(mu^2), and z_v = omega z_i'.
    // Thus the third harmonic distinguishes the PPV from the orbit tangent.
    assert!((ppv.harmonics[3][v.0].re - 3. * mu / 32.).abs() < mu.powi(3));
    assert!((ppv.harmonics[3][branch.0].im - mu / 32.).abs() < mu.powi(3));
    circuit.set_osdi_workers(20);
    compare_bits(&hb, &circuit.harmonic_balance_auto(cfg)?);
    let peak = (0..65536)
        .map(|i| voltage_at(&hb, v, TAU * i as f64 / 65536.))
        .fold(0_f64, f64::max);
    assert!((hb.frequency_hz * TAU - (1. - mu * mu / 16.)).abs() < 1e-8);
    assert!((peak - (2. + mu * mu / 96.)).abs() < 1e-7, "{peak}");
    let err = circuit
        .harmonic_balance_auto(AutoHb {
            harmonics: 1,
            ..cfg
        })
        .unwrap_err();
    assert!(err.to_string().contains("truncation"), "{err}");
    Ok(())
}

// Stuart-Landau with frequency pulling. The unit circle has exactly constant
// angular velocity 1.15, whereas infinitesimal rotation has velocity 1.
struct StuartLandau([Node; 2]);
impl DeviceEval for StuartLandau {
    fn noise_capability(&self) -> zams_solve::NoiseCapability {
        zams_solve::NoiseCapability::WhiteOnly
    }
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
        let (x, y) = (p.x[0], p.x[1]);
        let r2 = x * x + y * y;
        let a = 0.2 * (r2 - 1.);
        let w = 1. + 0.15 * r2;
        s.f.copy_from_slice(&[a * x + w * y, a * y - w * x]);
        s.jf.copy_from_slice(&[
            a + 0.4 * x * x + 0.3 * x * y,
            w + 0.4 * x * y + 0.3 * y * y,
            -w + 0.4 * x * y - 0.3 * x * x,
            a + 0.4 * y * y - 0.3 * x * y,
        ]);
        EvalFlags::default()
    }
}

fn compare_bits(a: &HarmonicBalance, b: &HarmonicBalance) {
    assert_eq!(a.frequency_hz.to_bits(), b.frequency_hz.to_bits());
    for (u, v) in a
        .harmonics
        .iter()
        .flatten()
        .zip(b.harmonics.iter().flatten())
    {
        assert_eq!(
            [u.re.to_bits(), u.im.to_bits()],
            [v.re.to_bits(), v.im.to_bits()]
        );
    }
}

#[test]
fn stuart_landau_radius_frequency_and_parallel_replay() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let nodes = ["x", "y"].map(|name| b.node(name));
    for node in nodes {
        b.capacitor(node, GROUND, 1.);
    }
    b.device(Box::new(StuartLandau(nodes)));
    let c = b.build()?;
    let cfg = options(nodes[0], 1., 3);
    c.set_osdi_workers(1);
    let hb = c.harmonic_balance_auto(cfg)?;
    assert!((TAU * hb.frequency_hz - 1.15).abs() < 1e-8);
    for i in 0..128 {
        let [x, y] = nodes.map(|n| voltage_at(&hb, n, TAU * i as f64 / 128.));
        assert!((x.hypot(y) - 1.).abs() < 1e-7);
    }
    // In polar coordinates theta + 0.75 ln(r) has constant speed 1.15,
    // including off the cycle. Its gradient gives both exact PPV components.
    let ppv = c.hb_auto_adjoint(&hb)?;
    for i in 0..128 {
        let theta = TAU * i as f64 / 128.;
        let (s, co) = theta.sin_cos();
        for (row, expected) in nodes.into_iter().zip([0.75 * co - s, co + 0.75 * s]) {
            assert!((series_at(&ppv.harmonics, row, theta) - expected / 1.15).abs() <= 1e-9);
        }
    }
    assert_eq!(hb.harmonics[1][nodes[0].0].im, 0.);
    assert!(hb.harmonics[1][nodes[0].0].re > 0.);
    c.set_osdi_workers(20);
    compare_bits(&hb, &c.harmonic_balance_auto(cfg)?);
    Ok(())
}

#[test]
fn transverse_growth_blocks_adjoint_and_phase_noise() -> Result<()> {
    // The probe sees the stable Stuart-Landau radius. The decoupled z
    // equation has the same zero waveform for both signs of its exponent.
    for lambda in [-0.1, 0.1] {
        let mut b = CircuitBuilder::new();
        let [x, y, z] = ["x", "y", "z"].map(|name| b.node(name));
        for node in [x, y, z] {
            b.capacitor(node, GROUND, 1.);
        }
        b.device(Box::new(StuartLandau([x, y])));
        b.vccs(z, GROUND, z, GROUND, -lambda);
        let c = b.build()?;
        let orbit = c.harmonic_balance_auto(options(x, 1., 3))?;
        if lambda < 0. {
            c.hb_auto_adjoint(&orbit)?;
        } else {
            for err in [
                c.hb_auto_adjoint(&orbit).unwrap_err(),
                c.hb_auto_pnoise(&orbit).unwrap_err(),
            ] {
                assert!(err.to_string().contains("transverse Floquet"), "{err}");
            }
        }
    }
    Ok(())
}

#[test]
fn second_neutral_mode_is_not_a_phase_certificate() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [x, y, z] = ["x", "y", "z"].map(|name| b.node(name));
    for node in [x, y, z] {
        b.capacitor(node, GROUND, 1.);
    }
    b.device(Box::new(StuartLandau([x, y])));
    let c = b.build()?;
    // An isolated capacitor permits arbitrary constant z. This is an exact
    // unforced orbit but phase is only one of its two unit multipliers.
    let orbit = HarmonicBalance {
        harmonics: vec![
            vec![Complex64::default(); 3],
            vec![
                Complex64::new(0.5, 0.),
                Complex64::new(0., -0.5),
                Complex64::default(),
            ],
        ],
        frequency_hz: 1.15 / TAU,
        fft_size: 16,
    };
    let err = c.hb_auto_adjoint(&orbit).unwrap_err();
    assert!(err.to_string().contains("transverse Floquet"), "{err}");
    Ok(())
}

#[test]
fn quartz_motional_branch_q_100000() -> Result<()> {
    // Butterworth-Van Dyke crystal: motional series RLC in parallel with C0.
    let ws = TAU * 10e6;
    let cm = 20e-15;
    let c0 = 2e-12;
    let l = 1. / (ws * ws * cm);
    let r = ws * l / 1e5;
    let wp = ws * (1_f64 + cm / c0).sqrt();
    let reactance = wp * l - 1. / (wp * cm);
    let loss = r / (r * r + reactance * reactance);
    let mut b = CircuitBuilder::new();
    let [p, i, j] = ["probe", "i", "j"].map(|s| b.node(s));
    b.inductor(p, i, l);
    b.resistor(i, j, r);
    b.capacitor(j, GROUND, cm);
    b.capacitor(p, GROUND, c0);
    // Net small-signal conductance -loss. The cubic delivers the
    // compensating +loss fundamental at unit peak voltage.
    b.device(Box::new(Cubic {
        node: p,
        linear: -2. * loss,
        cubic: 4. * loss / 3.,
    }));
    let c = b.build()?;
    let cfg = AutoHb {
        frequency_band_hz: (0.99 * ws / TAU, 1.02 * ws / TAU),
        ..options(p, wp, 7)
    };
    c.set_osdi_workers(1);
    let hb = c.harmonic_balance_auto(cfg)?;
    c.set_osdi_workers(20);
    compare_bits(&hb, &c.harmonic_balance_auto(cfg)?);
    assert!((TAU * hb.frequency_hz / wp - 1.).abs() < 2e-8);
    assert!((2. * hb.harmonics[1][p.0].re - 1.).abs() < 1e-5);
    Ok(())
}

#[test]
fn rejects_passive_tank() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.inductor(p, GROUND, 1.);
    b.capacitor(p, GROUND, 1.);
    b.resistor(p, GROUND, 20.);
    let cfg = options(p, 1., 3);
    let c = b.build()?;
    assert!(c
        .harmonic_balance_auto(cfg)
        .unwrap_err()
        .to_string()
        .contains("negative-conductance"));
    Ok(())
}

#[test]
fn rejects_subharmonic_seed_degenerate_probe_and_forcing() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    b.inductor(p, GROUND, 1.);
    b.capacitor(p, GROUND, 1.);
    b.device(Box::new(Cubic {
        node: p,
        linear: -0.1,
        cubic: 0.1,
    }));
    let c = b.build()?;
    let cfg = options(p, 0.5, 7);
    assert!(c
        .harmonic_balance_auto(cfg)
        .unwrap_err()
        .to_string()
        .contains("susceptance zero"));
    for probe in [(p, p), (GROUND, p), (p, Node(999))] {
        assert!(c
            .harmonic_balance_auto(AutoHb { probe, ..cfg })
            .unwrap_err()
            .to_string()
            .contains("probe"));
    }
    let mut b = CircuitBuilder::new();
    let p = b.node("driven");
    b.current(p, GROUND, Source::Pwl(vec![(0., 0.), (1., 1.)]));
    b.resistor(p, GROUND, 1.);
    assert!(b
        .build()?
        .harmonic_balance_auto(options(p, 1., 3))
        .unwrap_err()
        .to_string()
        .contains("DC sources"));
    Ok(())
}

// On the phase-referenced unit circle this current is sin(16θ), invisible
// at every site of the K=1 Newton grid. The odd grid must see it at h=16.
struct AliasedCurrent([Node; 3]);
impl DeviceEval for AliasedCurrent {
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
        let z = Complex64::new(p.x[0], p.x[1]);
        let z15 = (0..15).fold(Complex64::new(1., 0.), |power, _| power * z);
        s.f[2] = (z15 * z).im;
        s.jf[6] = 16. * z15.im;
        s.jf[7] = 16. * z15.re;
        EvalFlags::default()
    }
}

#[test]
fn coprime_verification_detects_hidden_harmonic() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [x, y, out] = ["x", "y", "out"].map(|s| b.node(s));
    for node in [x, y] {
        b.capacitor(node, GROUND, 1.);
    }
    b.device(Box::new(StuartLandau([x, y])));
    b.device(Box::new(AliasedCurrent([x, y, out])));
    b.resistor(out, GROUND, 1.);
    let c = b.build()?;
    let e = c.harmonic_balance_auto(options(x, 1., 1)).unwrap_err();
    let supplied = HarmonicBalance {
        frequency_hz: 1.15 / TAU,
        fft_size: 16,
        harmonics: vec![
            vec![Complex64::default(); 3],
            vec![
                Complex64::new(0.5, 0.),
                Complex64::new(0., -0.5),
                Complex64::default(),
            ],
        ],
    };
    let err = c.hb_auto_adjoint(&supplied).unwrap_err();
    assert!(err.to_string().contains("coprime"), "{err}");
    assert!(e.to_string().contains("truncation"), "{e}");
    Ok(())
}

#[test]
fn high_q_parallel_lc() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("tank");
    let omega = TAU * 1e9;
    let cap = 1e-12;
    let loss = omega * cap / 1e5;
    b.capacitor(p, GROUND, cap);
    b.inductor(p, GROUND, 1. / (omega * omega * cap));
    b.resistor(p, GROUND, 1. / loss);
    b.device(Box::new(Cubic {
        node: p,
        linear: -2. * loss,
        cubic: 4. * loss / 3.,
    }));
    let c = b.build()?;
    let cfg = options(p, omega, 7);
    c.set_osdi_workers(1);
    let hb = c.harmonic_balance_auto(cfg)?;
    assert!((TAU * hb.frequency_hz / omega - 1.).abs() <= 1e-8);
    assert!((2. * hb.harmonics[1][p.0].re - 1.).abs() <= 1e-7);
    let noise = c.hb_auto_pnoise(&hb)?;
    // The tank resistor is the only noise source. Unit peak swing gives
    // Leeson's far-from-linewidth SSB level kT G / (C * 2pi df)^2.
    for df in [1e4, 1e5, 1e6] {
        let expected = 10. * (1.380649e-23 * 300.15 * loss / (TAU * df * cap).powi(2)).log10();
        let actual = noise.l_dbc_per_hz(df)?;
        let linear = c.hb_auto_pnoise_at(&hb, df)?;
        assert_eq!(linear.flicker_phase_psd, 0.);
        let reference = 2. * noise.c * (hb.frequency_hz / df).powi(2);
        assert!((linear.phase_psd / reference - 1.).abs() < 1e-12);
        assert!((actual - expected).abs() <= 0.2, "{actual} vs {expected}");
    }
    c.set_osdi_workers(20);
    assert_eq!(noise.c.to_bits(), c.hb_auto_pnoise(&hb)?.c.to_bits());
    compare_bits(&hb, &c.harmonic_balance_auto(cfg)?);
    Ok(())
}

#[test]
fn rejects_distributed_resonator() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, z] = ["a", "z"].map(|s| b.node(s));
    b.tline(Tline {
        p1: a,
        n1: GROUND,
        p2: z,
        n2: GROUND,
        z0: 50.,
        td: 1e-9,
    })?;
    b.resistor(z, GROUND, 50.);
    let err = b
        .build()?
        .harmonic_balance_auto(options(a, 1e9, 7))
        .unwrap_err();
    assert!(err.to_string().contains("lumped"), "{err}");
    Ok(())
}

#[test]
fn mid_q_tank_diffusion_matches_time_domain_pnoise() -> Result<()> {
    use floquet::{AutonomousOrbit, AutonomousShooting, Shooting};
    let mut b = CircuitBuilder::new();
    let p = b.node("tank");
    let cap = 200e-12;
    let l = 50e-9;
    let omega = 1. / f64::sqrt(l * cap);
    let loss = omega * cap / 5.;
    let i = b.inductor(p, GROUND, l);
    b.capacitor(p, GROUND, cap);
    b.resistor(p, GROUND, 1. / loss);
    b.device(Box::new(Cubic {
        node: p,
        linear: -2. * loss,
        cubic: 4. * loss / 3.,
    }));
    b.ic(i, -omega * cap);
    let c = b.build()?;
    let hb = c.harmonic_balance_auto(options(p, omega, 15))?;
    let noise = c.hb_auto_pnoise(&hb)?;
    let sim = Simulator::new(c, Config::default(), vec![], false)?;
    let orbit = AutonomousOrbit::shoot(
        &sim,
        AutonomousShooting {
            shooting: Shooting {
                period: TAU / omega,
                max_newton: 12,
                atol: 1e-10,
                rtol: 1e-8,
            },
            intervals: 128,
            probe: p,
            v_cross: 0.,
            min_swing: 0.5,
            mesh_rtol: 0.001,
        },
    )?;
    let reference = orbit.phase_diffusion()?;
    for df in [0., 1e4, 1e5, 1e6] {
        let db = noise.l_dbc_per_hz(df)?;
        let expected = reference.l_dbc_per_hz(df)?;
        assert!((db - expected).abs() <= 0.2, "{db} vs {expected}");
    }
    Ok(())
}

// A voltage-tuned tank charge Q = v * (Vctrl + 0.2 Vdd + v^2/20).
// Its nonconstant C exercises the charge derivative and algebraic rail rows.
struct TunedCharge([Node; 3]);
impl DeviceEval for TunedCharge {
    // The tank charge returns to the implicit ground terminal.
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let (v, ctrl, dd) = (p.x[0], p.x[1], p.x[2]);
        let cap = ctrl + 0.2 * dd;
        s.q[0] = v * (cap + 0.05 * v * v);
        s.jq[0] = cap + 0.15 * v * v;
        s.jq[1] = v;
        s.jq[2] = 0.2 * v;
        EvalFlags::default()
    }
}

#[test]
fn one_adjoint_for_vco_gain_and_supply_pushing() -> Result<()> {
    let solve = |ctrl, dd, workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [v, tune, rail] = ["tank", "tune", "rail"].map(|name| b.node(name));
        let branch = b.named_voltage(
            "Vctrl",
            tune,
            GROUND,
            Source::Dc(ctrl),
            Complex64::default(),
        )?;
        b.named_voltage("Vdd", rail, GROUND, Source::Dc(dd), Complex64::default())?;
        b.inductor(v, GROUND, 1.);
        b.capacitor(v, GROUND, 0.5);
        b.device(Box::new(Cubic {
            node: v,
            linear: -0.05,
            cubic: 0.05 * 4. / 3.,
        }));
        b.device(Box::new(TunedCharge([v, tune, rail])));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance_auto(options(v, 1., 15))?;
        Ok((c, hb, branch))
    };
    let (c, hb, branch) = solve(0.3, 1., 1)?;
    let a = c.hb_auto_adjoint(&hb)?;
    let step = 1e-4;
    for (name, dx, dy) in [("vctrl", step, 0.), ("vdd", 0., step)] {
        let hi = solve(0.3 + dx, 1. + dy, 1)?.1.frequency_hz;
        let lo = solve(0.3 - dx, 1. - dy, 1)?.1.frequency_hz;
        let gain = a.source_sensitivities[name];
        assert!(
            (gain / ((hi - lo) / (2. * step)) - 1.).abs() <= 1e-6,
            "{name} {gain} vs central difference"
        );
    }
    let mut partial: Vec<_> = hb
        .harmonics
        .iter()
        .map(|v| vec![Complex64::default(); v.len()])
        .collect();
    partial[0][branch.0].re = -1.;
    assert_eq!(
        a.frequency_sensitivity(&partial)?,
        a.source_sensitivities["vctrl"]
    );
    let (c, hb, _) = solve(0.3, 1., 20)?;
    let parallel = c.hb_auto_adjoint(&hb)?;
    for (u, v) in a
        .harmonics
        .iter()
        .flatten()
        .zip(parallel.harmonics.iter().flatten())
    {
        assert_eq!(
            [u.re.to_bits(), u.im.to_bits()],
            [v.re.to_bits(), v.im.to_bits()]
        );
    }
    for key in ["vctrl", "vdd"] {
        assert_eq!(
            a.source_sensitivities[key].to_bits(),
            parallel.source_sensitivities[key].to_bits()
        );
    }
    Ok(())
}

#[test]
fn high_q_amplitude_margin_and_silent_charge_modes() -> Result<()> {
    let omega = TAU * 1e9;
    let cap = 1e-12;
    let q = 1e7;
    let loss = omega * cap / q;
    let build = |pole: Option<f64>| {
        let mut b = CircuitBuilder::new();
        let p = b.node("tank");
        b.capacitor(p, GROUND, cap);
        b.inductor(p, GROUND, 1. / (omega * omega * cap));
        b.resistor(p, GROUND, 1. / loss);
        b.device(Box::new(Cubic {
            node: p,
            linear: -2. * loss,
            cubic: 4. * loss / 3.,
        }));
        if let Some(rate) = pole {
            let z = b.node("silent");
            b.capacitor(z, GROUND, cap);
            if rate != 0. {
                b.vccs(z, GROUND, z, GROUND, -rate * cap);
            }
        }
        Ok::<_, zams_api::AmsError>((b.build()?, p))
    };
    let (c, p) = build(None)?;
    let mut orbit = c.harmonic_balance_auto(options(p, omega, 7))?;
    let adjoint = c.hb_auto_adjoint(&orbit)?;
    let expected = -(-TAU / q).exp_m1();
    assert!((adjoint.transverse_margin / expected - 1.).abs() < 0.001);
    // Supply the exact zero waveform to bypass any singular DC bias solve.
    for row in &mut orbit.harmonics {
        row.push(Complex64::default());
    }
    for pole in [0., 1e-8 * orbit.frequency_hz, 0.1 * orbit.frequency_hz] {
        let (unstable, _) = build(Some(pole))?;
        let err = unstable.hb_auto_adjoint(&orbit).unwrap_err();
        assert!(err.to_string().contains("transverse Floquet"), "{err}");
    }
    Ok(())
}
