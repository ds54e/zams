use std::f64::consts::TAU;
use zams_solve::{linear::Backend, Complex64 as C, *};

#[allow(dead_code)]
#[allow(unused_imports)]
use crate::mock_mos as mock;
#[allow(unused_imports)]
use crate::native;

#[allow(unused_imports)]
use crate::osdi_dir;

const KT: f64 = 1.380649e-23 * 300.15;
const ONE: C = C::new(1., 0.);
fn conj(v: C) -> C {
    C::new(v.re, -v.im)
}
fn close(a: C, b: C, tolerance: f64) {
    assert!(
        (a - b).abs() < tolerance,
        "{a:?} vs {b:?}, tolerance {tolerance:e}"
    );
}
fn bit_exact(a: &PortPoint, b: &PortPoint) {
    assert_eq!(a.frequency_hz.to_bits(), b.frequency_hz.to_bits());
    let matrices = |p: &PortPoint| {
        [
            Some(&p.s),
            p.y.as_ref(),
            p.z.as_ref(),
            Some(&p.c_b),
            p.c_y.as_ref(),
        ]
        .map(|m| {
            m.map(|m| {
                m.iter()
                    .flatten()
                    .map(|v| [v.re.to_bits(), v.im.to_bits()])
                    .collect::<Vec<_>>()
            })
        })
    };
    assert_eq!(matrices(a), matrices(b));
}

#[test]
fn rf_port_thermal_noise_is_differential_and_bit_exact_across_workers() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, n] = ["p", "n"].map(|s| b.node(s));
    b.voltage(n, GROUND, Source::Dc(0.7));
    b.named_current("drive", n, p, Source::Dc(0.), ONE)?;
    for bad in [-1., f64::NAN, f64::INFINITY] {
        assert!(b.rf_port_at(p, n, 50., 0., bad).is_err());
    }
    b.rf_port(p, n, 50., 0.)?;
    b.rf_port_at(p, n, 50., 0., 0.)?;
    b.capacitor(p, n, 1e-10);
    let c = b.build()?;
    let grid: Vec<_> = (1..=83).map(|i| f64::from(i) * 1e7).collect();
    let sweep = |workers| -> Result<_> {
        let points = c.ranked_noise_sweep(&grid, (p, n), "drive", 2, workers, &Backend::Auto)?;
        let mut bits = Vec::new();
        for (pt, &hz) in points.iter().zip(&grid) {
            let current = 4. * 1.380649e-23 * 290. / 50.;
            let expected = current / (0.04_f64.powi(2) + (TAU * hz * 1e-10).powi(2));
            assert!((pt.point.output_psd / expected - 1.).abs() < 1e-13);
            assert!((pt.point.input_psd / current - 1.).abs() < 1e-13);
            assert_eq!(pt.contributors.len(), 1);
            assert_eq!(pt.contributors[0].0.as_ref(), "port[0]");
            assert_eq!(pt.contributors[0].1, pt.point.output_psd);
            bits.extend(
                [
                    pt.point.frequency_hz,
                    pt.point.output_psd,
                    pt.point.input_psd,
                ]
                .map(f64::to_bits),
            );
        }
        assert_eq!(points.len(), grid.len());
        Ok(bits)
    };
    let serial = sweep(1)?;
    assert_eq!(serial, sweep(4)?);
    assert_eq!(serial, sweep(8)?);
    Ok(())
}

#[test]
fn differential_thevenin_bias_charge_and_ac_load() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let n = b.node("n");
    let cap = 1e-9;
    b.voltage(n, GROUND, Source::Dc(0.4));
    b.rf_port(p, n, 50., 2.)?;
    b.resistor(p, n, 150.);
    b.capacitor(p, n, cap);
    b.named_current("test", n, p, Source::Dc(0.), ONE)?;
    let c = b.build()?;
    let dc = c.dc(0., &Backend::Auto)?;
    assert!((dc[p.0] - dc[n.0] - 1.5).abs() < 1e-12);
    let hz = 1e7;
    let ac = c.map_ac_frequencies(&[hz], None, 1, &Backend::Auto, |pt| pt.x[p.0] - pt.x[n.0])?;
    close(ac[0], ONE / C::new(1. / 37.5, TAU * hz * cap), 1e-12);
    let tau = 37.5 * cap;
    let mut sim = Simulator::new(
        c,
        Config {
            initial_step: tau / 256.,
            max_step: tau / 256.,
            adaptive: false,
            method: Method::SpiceTrap,
            ..Default::default()
        },
        vec![],
        false,
    )?;
    sim.advance(tau)?;
    let v = sim.voltage(p) - sim.voltage(n);
    assert!((v - 1.5 * (1. - (-1f64).exp())).abs() < 1e-5, "{v}");
    Ok(())
}

#[test]
fn three_port_reciprocity_and_bosma_at_unequal_references() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let r = b.node("return");
    let hub = b.node("hub");
    b.resistor(r, GROUND, 10.);
    b.resistor(hub, r, 61.);
    for (i, z0) in [25., 50., 93.].into_iter().enumerate() {
        let p = b.node(&format!("p{i}"));
        let k = (i + 1) as f64;
        let (pos, neg) = if i == 1 { (r, p) } else { (p, r) };
        assert_eq!(b.rf_port(pos, neg, z0, 0.)?, i);
        b.resistor(p, hub, 19. * k);
        b.capacitor(p, hub, k * k * 1e-10);
        b.resistor(p, r, 120. / k);
    }
    let c = b.build()?;
    let grid: Vec<_> = (0..57).map(|i| 1e4 * (1.19_f64).powi(i)).collect();
    let serial = c.port_sweep_with_workers(&grid, 1, &Backend::Auto)?;
    let par = c.port_sweep(&grid, &Backend::Auto)?;
    assert_eq!(par.len(), grid.len());
    assert_eq!(serial.len(), par.len());
    for ((point, replay), &hz) in serial.iter().zip(&par).zip(&grid) {
        bit_exact(point, replay);
        assert_eq!(point.frequency_hz, hz);
        let y = point.y.as_ref().unwrap();
        let z = point.z.as_ref().unwrap();
        let cy = point.c_y.as_ref().unwrap();
        for i in 0..3 {
            for j in 0..3 {
                close(point.s[i][j], point.s[j][i], 1e-12);
                let delta = C::new(f64::from(i == j), 0.);
                let ss_h =
                    (0..3).fold(C::default(), |s, k| s + point.s[i][k] * conj(point.s[j][k]));
                let expected = delta - ss_h;
                close(
                    point.c_b[i][j] * KT.recip(),
                    expected,
                    1e-9 * expected.abs(),
                );
                let dissipative = C::new(y[i][j].re, 0.);
                close(
                    cy[i][j] * (4. * KT).recip(),
                    dissipative,
                    1e-9 * dissipative.abs(),
                );
                let yz = (0..3).fold(C::default(), |s, k| s + y[i][k] * z[k][j]);
                close(yz, delta, 1e-12);
            }
        }
    }
    Ok(())
}

#[test]
fn transient_white_noise_rejects_passive_scattering_channels_upfront() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("port");
    b.rf_port(p, GROUND, 50., 0.)?;
    let matched = passive::PassiveModel::from_modes(vec![0.], vec![0.], vec![])?;
    b.passive_nport(&[(p, GROUND, 50.)], matched.into())?;
    let config = Config {
        method: Method::SpiceTrap,
        white_noise_seed: Some(1),
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    let err = sim.advance(1e-9).unwrap_err().to_string();
    assert!(
        err.contains("NPORT_UNSUPPORTED") && err.contains("analysis=trannoise"),
        "{err}"
    );
    assert_eq!(sim.time, 0.);
    assert_eq!(sim.stats.rejected, 0);
    Ok(())
}

#[test]
fn four_port_scattering_channel_has_correlated_thermal_noise() -> Result<()> {
    use std::sync::Arc;
    use zams_solve::passive::PassiveModel;

    let model = Arc::new(PassiveModel::from_modes(
        vec![0., 1e-9, 7e-9, 3e-9],
        vec![
            0.12, 0.33, 0.17, -0.28, 0.25, -0.18, 0.31, 0.10, 0.44, 0.16, -0.23, 0.12, -0.08, 0.38,
            0.27, -0.25,
        ],
        vec![],
    )?);
    let mut b = CircuitBuilder::new();
    let ret = b.node("return");
    b.voltage(ret, GROUND, Source::Dc(0.3));
    let mut ports = Vec::new();
    for (i, z0) in [25., 50., 75., 100.].into_iter().enumerate() {
        let p = b.node(&format!("port{i}"));
        // The scalar probe below is compared to DUT-only covariance.
        b.rf_port_at(p, ret, z0, 0., 0.)?;
        ports.push((p, ret, z0));
    }
    b.passive_nport(&ports, model.clone())?;
    b.named_current("drive", ret, ports[0].0, Source::Dc(0.), ONE)?;
    let c = b.build()?;
    let grid: Vec<_> = (1..=47).map(|i| i as f64 * 1e6).collect();
    let serial = c.port_sweep_with_workers(&grid, 1, &Backend::Auto)?;
    let parallel = c.port_sweep_with_workers(&grid, 20, &Backend::Auto)?;
    let noise = c.noise_sweep(&grid, (ports[0].0, ports[1].0), "drive", &Backend::Auto)?;
    for ((pt, replay), probe) in serial.iter().zip(parallel).zip(noise) {
        bit_exact(pt, &replay);
        let s = model.scattering(pt.frequency_hz);
        let y = pt.y.as_ref().unwrap();
        let cy = pt.c_y.as_ref().unwrap();
        for i in 0..4 {
            for j in 0..4 {
                let ss_h = (0..4).fold(C::default(), |sum, k| {
                    sum + s[4 * i + k] * conj(s[4 * j + k])
                });
                close(
                    pt.c_b[i][j] * KT.recip(),
                    ONE * f64::from(i == j) - ss_h,
                    1e-9,
                );
                close(cy[i][j] * (2. * KT).recip(), y[i][j] + conj(y[j][i]), 1e-11);
            }
        }
        let (r0, r1) = (ports[0].2, ports[1].2);
        let expected =
            r0 * pt.c_b[0][0].re + r1 * pt.c_b[1][1].re - 2. * (r0 * r1).sqrt() * pt.c_b[0][1].re;
        assert!((probe.output_psd / expected - 1.).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn active_two_port_preserves_phase_of_shared_internal_source() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("p");
    let q = b.node("q");
    let h = b.node("hidden");
    let (g1, g2, gm, g21) = (0.02, 0.017, 0.04, -0.06);
    let refs: [f64; 2] = [30., 85.];
    b.rf_port(p, GROUND, refs[0], 0.)?;
    b.rf_port(q, GROUND, refs[1], 0.)?;
    b.vccs(p, GROUND, p, GROUND, g1);
    b.vccs(q, GROUND, q, GROUND, g2);
    b.vccs(p, GROUND, h, GROUND, gm);
    b.vccs(q, GROUND, p, GROUND, g21);
    // h is the sole noisy node. It drives p resistively and q capacitively.
    b.resistor(h, GROUND, 100.);
    b.capacitor(h, q, 1e-9);
    let c = b.build()?;
    let grid: Vec<_> = (1..43).map(|i| i as f64 * 1e5).collect();
    let serial = c.port_sweep_with_workers(&grid, 1, &Backend::Auto)?;
    for (pt, replay) in c.port_sweep(&grid, &Backend::Auto)?.iter().zip(&serial) {
        bit_exact(pt, replay);
        let yc = C::new(0., TAU * pt.frequency_hz * 1e-9);
        let d = C::new(0.01, 0.) + yc;
        let (a, b, c, d2) = (ONE * g1, yc / d * gm, ONE * g21, ONE * g2 + yc / d * 0.01);
        let det = a * d2 - b * c;
        let y = [[a, b], [c, d2]];
        let z = [[d2 / det, b * (-1.) / det], [c * (-1.) / det, a / det]];
        let isc = [ONE * (-gm) / d, yc / d];
        // Independent forward solution with both loads attached.
        let a = a + ONE * refs[0].recip();
        let d2 = d2 + ONE * refs[1].recip();
        let det = a * d2 - b * c;
        let wave = [
            (d2 * isc[0] - b * isc[1]) / det * refs[0].sqrt().recip(),
            (a * isc[1] - c * isc[0]) / det * refs[1].sqrt().recip(),
        ];
        let loaded = [[d2 / det, b * (-1.) / det], [c * (-1.) / det, a / det]];
        let psd = 4. * KT / 100.;
        for i in 0..2 {
            for j in 0..2 {
                let s = loaded[i][j] * (2. / (refs[i] * refs[j]).sqrt()) - ONE * f64::from(i == j);
                close(pt.s[i][j], s, 1e-12);
                close(pt.y.as_ref().unwrap()[i][j], y[i][j], 1e-12);
                close(pt.z.as_ref().unwrap()[i][j], z[i][j], 1e-11);
                let cb = wave[i] * conj(wave[j]);
                let cy = isc[i] * conj(isc[j]);
                close(pt.c_b[i][j] * psd.recip(), cb, cb.abs() * 1e-10);
                close(
                    pt.c_y.as_ref().unwrap()[i][j] * psd.recip(),
                    cy,
                    cy.abs() * 1e-10,
                );
            }
        }
    }
    Ok(())
}

#[test]
fn ideal_open_and_short_keep_defined_parameters_and_generate_no_noise() -> Result<()> {
    for short in [false, true] {
        let mut b = CircuitBuilder::new();
        let p = b.node("port");
        for z0 in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(b.rf_port(p, GROUND, z0, 0.).is_err());
        }
        assert!(b.rf_port(p, GROUND, 50., f64::NAN).is_err());
        assert!(b.rf_port(p, p, 50., 0.).is_err());
        assert_eq!(b.rf_port(p, GROUND, 6., 0.)?, 0);
        if short {
            b.voltage(p, GROUND, Source::Dc(0.));
        }
        let c = b.build()?;
        let pt = c.port_sweep(&[1e6], &Backend::Auto)?.remove(0);
        close(pt.s[0][0], ONE * if short { -1. } else { 1. }, 1e-14);
        assert_eq!(pt.c_b[0][0], C::default());
        if short {
            assert!(pt.y.is_none() && pt.c_y.is_none());
            close(pt.z.unwrap()[0][0], C::default(), 1e-14);
        } else {
            assert!(pt.z.is_none());
            close(pt.y.unwrap()[0][0], C::default(), 1e-14);
            assert_eq!(pt.c_y.unwrap()[0][0], C::default());
        }
    }
    Ok(())
}

fn noii_builder() -> Result<(CircuitBuilder, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let g = b.node("g");
    unsafe { b.load_osdi_library(mock::compile_mock("noii"))? };
    Ok((b, d, g))
}

#[test]
fn noii_flow_injects_one_coherent_noise_source() -> Result<()> {
    let (mut b, d, g) = noii_builder()?;
    b.add_osdi_instance("PSP103_mock", &[], &[], &[], &[d, g], 27.)?;
    b.rf_port(d, GROUND, 4., 0.)?;
    b.rf_port(g, GROUND, 9., 0.)?;
    b.capacitor(g, GROUND, 1. / (TAU * 9.));
    let point = b.build()?.port_sweep(&[1.], &Backend::Auto)?.remove(0);
    // Unit PSD at flow(NOII) produces equal and opposite port currents.
    // At 1 Hz the gate load is 9/(1+j) ohms. C_dg = b_d conj(b_g).
    let waves = [C::new(2., 0.), C::new(-1.5, 1.5)];
    for (i, a) in waves.iter().enumerate() {
        for (j, b) in waves.iter().enumerate() {
            close(point.c_b[i][j], *a * conj(*b), 1e-12);
        }
    }
    Ok(())
}

// Independent instances have separate internal unknowns and noise processes.
// Check the complex cross spectrum as well as both diagonal powers.
fn check_parallel_noise(
    grid: &[f64],
    build: impl Fn(usize, &[(String, f64)]) -> Result<Circuit>,
) -> Result<()> {
    for copies in [1, 4, 10, 20] {
        let many = build(copies, &[])?.port_sweep(grid, &Backend::Auto)?;
        let single =
            build(1, &[("$mfactor".into(), copies as f64)])?.port_sweep(grid, &Backend::Auto)?;
        for (scaled, reference) in single.iter().zip(&many) {
            if copies == 1 {
                bit_exact(scaled, reference);
            }
            assert_ne!(reference.c_b[0][1].im, 0.);
            for i in 0..2 {
                for j in 0..2 {
                    let expected = reference.c_b[i][j];
                    close(scaled.c_b[i][j], expected, 1e-9 * expected.abs());
                }
            }
        }
    }
    Ok(())
}

#[test]
fn noii_noise_matches_independent_parallel_instances() -> Result<()> {
    check_parallel_noise(&[1., 10.], |count, params| {
        let (mut b, d, g) = noii_builder()?;
        for _ in 0..count {
            // The mock's second descriptor has the same flow equation under
            // a non-PSP name. Its gate noise is independent of the shared
            // drain/gate drive, which picks up a phase shift from the capacitor.
            b.add_osdi_instance("resistor_2", &[], &[], params, &[g, GROUND], 27.)?;
            b.add_osdi_instance("PSP103_mock", &[], &[], params, &[d, g], 27.)?;
        }
        b.rf_port(d, GROUND, 4., 0.)?;
        b.rf_port(g, GROUND, 9., 0.)?;
        b.capacitor(g, GROUND, 1. / (TAU * 9.));
        b.build()
    })
}

fn psp103_ports(count: usize, params: &[(String, f64)]) -> Result<(Circuit, Node, Node)> {
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let g = b.node("g");
    unsafe {
        b.load_osdi_library(osdi_dir::osdi_dir().join("osdi/psp103.osdi"))?;
    }
    let mut device = vec![("w".into(), 1e-6), ("l".into(), 0.13e-6)];
    device.extend_from_slice(params);
    for _ in 0..count {
        b.add_osdi_instance(
            "PSP103VA",
            &[("swign".into(), 1.)],
            &[],
            &device,
            &[d, g, GROUND, GROUND],
            27.,
        )?;
    }
    b.rf_port_at(d, GROUND, 50., 1., 0.)?;
    b.rf_port_at(g, GROUND, 75., 1., 0.)?;
    b.named_current("test", GROUND, g, Source::Dc(0.), ONE)?;
    Ok((b.build()?, d, g))
}

#[test]
#[ignore = "requires third_party/osdi PSP103 descriptor"]
fn psp103_noise_matches_independent_parallel_instances() -> Result<()> {
    check_parallel_noise(&[3.16227766e7, 3.16227766e9], |count, params| {
        Ok(psp103_ports(count, params)?.0)
    })
}

#[test]
#[ignore = "requires third_party/osdi PSP103 descriptor"]
fn psp103_noii_matches_scalar_noise_probes() -> Result<()> {
    let (c, d, g) = psp103_ports(1, &[])?;
    let grid: Vec<_> = (1..=43).map(|i| 1e8 * i as f64).collect();
    let sweep = c.port_sweep(&grid, &Backend::Auto)?;
    let serial = c.port_sweep_with_workers(&grid, 1, &Backend::Auto)?;
    let noise = |p, n| c.ranked_noise_sweep(&grid, (p, n), "test", 32, 1, &Backend::Auto);
    let drain = noise(d, GROUND)?;
    let gate = noise(g, GROUND)?;
    let diff = noise(d, g)?;
    for (i, pt) in sweep.iter().enumerate() {
        bit_exact(pt, &serial[i]);
        let [dd, gg, dg] = [
            pt.c_b[0][0].re * 50.,
            pt.c_b[1][1].re * 75.,
            pt.c_b[0][1].re * (50_f64 * 75.).sqrt(),
        ];
        for (power, reference) in [
            (dd, &drain[i]),
            (gg, &gate[i]),
            (dd + gg - 2. * dg, &diff[i]),
        ] {
            assert!(reference
                .contributors
                .iter()
                .any(|(s, v)| s.contains(".igig[") && *v > 0.));
            assert!((power / reference.point.output_psd - 1.).abs() < 1e-9);
        }
        assert!(pt.c_b[0][1].im.abs() > 0.);
    }
    Ok(())
}

#[test]
fn passive_two_port_current_covariance() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, q, h] = ["p", "q", "h"].map(|name| b.node(name));
    for (n, r) in [(p, 30.), (q, 90.)] {
        b.rf_port(n, GROUND, 50., 0.)?;
        b.resistor(n, h, r);
    }
    b.capacitor(h, GROUND, 1e-12);
    for pt in b.build()?.port_sweep(&[1e8, 1e10], &Backend::Sparse)? {
        let y = pt.y.unwrap();
        let cy = pt.c_y.unwrap();
        for i in 0..2 {
            for j in 0..2 {
                close(cy[i][j] * (4. * KT).recip(), ONE * y[i][j].re, 1e-14);
            }
        }
    }
    Ok(())
}

#[test]
fn series_rc_link_scattering_and_noise_at_unequal_references() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [p, q] = ["p", "q"].map(|name| b.node(name));
    let (left, right) = (25., 100.);
    b.rf_port(p, GROUND, left, 0.)?;
    b.rf_port(q, GROUND, right, 0.)?;
    // A parallel RC forms the series impedance between the two ports.
    let (r, cap) = (75., 2e-12);
    b.resistor(p, q, r);
    b.capacitor(p, q, cap);
    let c = b.build()?;
    let pole = 1. / (TAU * r * cap);
    let grid: Vec<_> = (-20..=20).map(|i| pole * 2f64.powi(i)).collect();
    let sweep = |workers| c.port_sweep_with_workers(&grid, workers, &Backend::Auto);
    let serial = sweep(1)?;
    let parallel = sweep(20)?;
    assert_eq!(serial.len(), grid.len());
    assert_eq!(parallel.len(), grid.len());
    for ((pt, replay), hz) in serial.iter().zip(&parallel).zip(grid) {
        bit_exact(pt, replay);
        assert_eq!(pt.frequency_hz.to_bits(), hz.to_bits());
        let z = ONE / C::new(1. / r, TAU * hz * cap);
        let denom = z + ONE * (left + right);
        let transmission = ONE * (2. * (left * right).sqrt()) / denom;
        let expected = [
            [(z + ONE * (right - left)) / denom, transmission],
            [transmission, (z + ONE * (left - right)) / denom],
        ];
        // The same series noise voltage drives opposite outgoing currents.
        let weights = [left.sqrt(), -right.sqrt()];
        let density = 4. * KT * z.re / denom.abs().powi(2);
        for i in 0..2 {
            for j in 0..2 {
                // The capacitive stamp grows relative to the port conductances.
                let rounding = f64::EPSILON * TAU * hz * cap * (left + right);
                close(pt.s[i][j], expected[i][j], 2e-13 + rounding);
                let covariance = density * weights[i] * weights[j];
                close(pt.c_b[i][j], ONE * covariance, 2e-12 * covariance.abs());
            }
        }
    }
    Ok(())
}
