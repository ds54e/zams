use super::*;
use crate::{
    floquet::{ForcedOrbit, NoiseReadout, NoiseSpectrum, Shooting},
    osdi_dir, parse_spice_str, AnalyticWaveform, CircuitBuilder, Config, DeviceEval, EvalFlags,
    EvalPoint, LocalStamp, Method, Simulator, Source,
};
use std::f64::consts::{PI, TAU};

const F0: f64 = 16_777_216.;
const T: f64 = 1. / F0;
const KB: f64 = 1.380649e-23;
const TEMP: f64 = 300.15;

fn tone(dc: f64, peak: f64, degrees: f64) -> Result<Source> {
    Ok(Source::Analytic(AnalyticWaveform::parse(
        "sin",
        &[dc, peak, F0, 0., 0., degrees],
        T / 1024.,
        T,
    )?))
}

// These rejection tests must reach PNoise's independent stability gate,
// even when the ordinary driven solve already refuses the orbit.
fn noise_orbit(c: &Circuit, frequency_hz: f64, k: usize) -> Result<HarmonicBalance> {
    let (driven, seed) = c.driven_hb(frequency_hz, k, None)?;
    let (harmonics, _) = driven.stationary_counted(seed)?;
    Ok(HarmonicBalance {
        frequency_hz,
        harmonics,
        fft_size: driven.system.n,
    })
}

fn close(actual: f64, expected: f64, rel: f64) {
    assert!(
        (actual / expected - 1.).abs() <= rel,
        "{actual:e} vs {expected:e}"
    );
}

fn shoot_fixed(
    c: Circuit,
    workers: usize,
    period: f64,
    step: f64,
    max_newton: usize,
) -> Result<ForcedOrbit> {
    let sim = Simulator::new(
        c,
        Config {
            osdi_workers: workers,
            initial_step: step,
            max_step: step,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let orbit = ForcedOrbit::shoot(
        &sim,
        Shooting {
            period,
            max_newton,
            atol: 1e-9,
            rtol: 1e-7,
        },
    )?;
    orbit.require_stable()?;
    Ok(orbit)
}

#[test]
fn floating_junctions_behind_a_large_coupling_capacitor_decay() -> Result<()> {
    let run = |workers, diode| -> Result<_> {
        let (source, stage, node, peak) = if diode {
            (
                "10m",
                "Rb vcc b 20k
                 D1 b o dm
                 R2 o 0 5k
                 .model dm d(is=1e-14 cjo=1p)",
                "o",
                0.00940703,
            )
        } else {
            (
                "1m",
                "Rb1 vcc b 20k
                 Rb2 b 0 8k
                 Q1 c b e qn
                 Re e 0 100
                 Rc vcc c 500
                 .model qn npn(is=1e-16 bf=100 cje=1p cjc=0.3p tf=10p)",
                "c",
                0.0034175,
            )
        };
        let c = crate::parse_netlist(&format!(
            "V1 s 0 SIN(0 {source} 100meg)
             Rs s a 50
             Cs a b 10n
             Vcc vcc 0 3
             {stage}"
        ))?;
        c.set_osdi_workers(workers);
        let out = c.node(node).unwrap();
        let rhs = c.ac_rhs(Some("v1"))?;
        let hb = c.harmonic_balance(1e8, 9)?;
        close(2. * hb.harmonics[1][out.0].abs(), peak, 1e-4);
        let pac = c.hb_pac(&hb, 1e5, &rhs)?[9][out.0];
        let orbit = shoot_fixed(c, workers, 1e-8, 5e-11, 10)?;
        let radius = orbit.leading_floquet()?[0].abs();
        assert!(radius < 1.);
        if diode {
            // Independent two-state RK4 integration of the junction and
            // coupling charges gives a 42 us recharge mode at T = 10 ns.
            close(radius, 0.999763, 1e-6);
        }
        let response = orbit.pac(1e5, &rhs, out, 0)?.sideband;
        assert!((response - pac).abs() < 1e-6, "{response:?} vs {pac:?}");
        Ok(periodic_bits(
            &hb,
            &orbit,
            &[radius, pac.re, pac.im, response.re, response.im],
        ))
    };
    for diode in [true, false] {
        assert_eq!(run(1, diode)?, run(4, diode)?);
    }
    Ok(())
}

fn periodic_bits(hb: &HarmonicBalance, orbit: &ForcedOrbit, values: &[f64]) -> Vec<u64> {
    let mut bits: Vec<_> = hb
        .harmonics
        .iter()
        .flatten()
        .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
        .collect();
    for (t, x) in orbit.samples() {
        bits.push(t.to_bits());
        bits.extend(x.iter().map(|v| v.to_bits()));
    }
    bits.extend(values.iter().map(|v| v.to_bits()));
    bits
}

#[test]
fn winding_delta_keeps_ac_flux_and_constrains_only_dc_circulation() -> Result<()> {
    let delta = |chord: &str, load: &str| {
        crate::parse_netlist(&format!(
            "V1 in 0 SIN(0.5 1 1meg)
             R1 in a 50
             L1 a out 10u
             L2 out b 10u
             L3 {chord} 10u
             R2 out 0 100
             R3 b 0 100
             {load}"
        ))
    };
    let run = |workers, chord| -> Result<_> {
        let c = delta(chord, "")?;
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap();
        let l3 = c.branch("l3").unwrap();
        let rhs = c.ac_rhs(Some("v1"))?;
        let hb = c.harmonic_balance(1e6, 3)?;
        assert_eq!(hb.harmonics[0][l3.0], Z::default());
        close(hb.harmonics[0][out.0].re, 0.25, 1e-13);
        let (pac, noise) = linear_conversion(&c, &hb, out, 0.47701410818923257, workers)?;
        let orbit = shoot_fixed(c, workers, 1e-6, 1e-8, 10)?;
        let response = orbit.pac(1e5, &rhs, out, 0)?.sideband;
        assert!((pac - response).abs() < 1e-10);
        // The chord carries real AC current. Check the entire shooting
        // waveform against the DC and complex fundamental of both probes.
        for (t, state) in orbit.samples() {
            let (s, a) = (TAU * 1e6 * t).sin_cos();
            for (i, tol) in [(out.0, 1e-4), (l3.0, 1e-6)] {
                let expected = hb.harmonics[0][i].re + 2. * (hb.harmonics[1][i] * Z::new(a, s)).re;
                assert!(
                    (state[i] - expected).abs() < tol,
                    "{t} {} vs {expected}",
                    state[i]
                );
            }
        }
        Ok(periodic_bits(
            &hb,
            &orbit,
            &[pac.re, pac.im, response.re, response.im, noise],
        ))
    };
    for chord in ["a b", "b a"] {
        assert_eq!(run(1, chord)?, run(4, chord)?);
    }
    // Eliminating circulation must leave genuine growth detectable.
    let c = delta("a b", "Gneg out 0 out 0 -0.02")?;
    for err in [
        c.harmonic_balance(1e6, 3).err().unwrap(),
        shoot_fixed(c, 1, 1e-6, 1e-8, 10).err().unwrap(),
    ] {
        assert!(err.to_string().contains("unstable orbit"), "{err}");
    }
    Ok(())
}

fn linear_conversion(
    c: &Circuit,
    hb: &HarmonicBalance,
    out: Node,
    expected: f64,
    workers: usize,
) -> Result<(Z, f64)> {
    use crate::linear::Backend;
    let ac = c.map_ac_frequencies(&[1e6, 1e5], Some("v1"), workers, &Backend::Sparse, |p| p.x)?;
    close(ac[0][out.0].abs(), expected, 1e-10);
    let k = hb.harmonics.len() - 1;
    let pac = c.hb_pac(hb, 1e5, &c.ac_rhs(Some("v1"))?)?;
    for (i, &v) in hb.harmonics[1].iter().enumerate() {
        assert!((v * Z::new(0., 2.) - ac[0][i]).abs() < 1e-11);
        assert!((pac[k][i] - ac[1][i]).abs() < 1e-11);
    }
    let xf = c.hb_pxf(hb, 1e5, (out, GROUND))?.points[k].gains[0];
    assert!((xf - ac[1][out.0]).abs() < 1e-11);
    let noise = c.hb_pnoise_devices(hb, 1e5, [(out, GROUND); 2])?.output_psd[0][0].re;
    let reference = c.noise_sweep(&[1e5], (out, GROUND), "v1", &Backend::Sparse)?;
    close(noise, reference[0].output_psd, 1e-10);
    Ok((pac[k][out.0], noise))
}

#[test]
fn coupled_filter_uses_constant_poles_even_with_weak_damping() -> Result<()> {
    let run = |workers, (r1, r2, chord, reference)| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [input, a, mid, out] = ["in", "a", "b", "c"].map(|s| b.node(s));
        let wave = AnalyticWaveform::parse("sin", &[0., 1., 1e6], 5e-9, 1e-6)?;
        b.named_voltage("v1", input, GROUND, Source::Analytic(wave), Z::default())?;
        b.resistor(input, a, r1);
        let l1 = b.inductor(a, mid, 7e-6);
        b.capacitor(mid, GROUND, 4e-10);
        if chord {
            // Make the second coupled winding close a loop.
            b.inductor(a, out, 10e-6);
        }
        let l2 = b.inductor(mid, out, 9e-6);
        b.capacitor(out, GROUND, 1.75e-9);
        b.resistor(out, GROUND, r2);
        b.mutual_inductance("k1", (l1, l2), (7e-6, 9e-6), -0.8);
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(1e6, 9)?;
        let (pac, noise) = linear_conversion(&c, &hb, out, reference, workers)?;
        let rhs = c.ac_rhs(Some("v1"))?;
        let orbit = shoot_fixed(c, workers, 1e-6, 5e-9, 10)?;
        let response = orbit.pac(1e5, &rhs, out, 0)?.sideband;
        let tol = if chord { 1e-10 } else { 1e-6 * pac.abs() };
        assert!((pac - response).abs() < tol, "{response:?} vs {pac:?}");
        Ok(periodic_bits(
            &hb,
            &orbit,
            &[pac.re, pac.im, response.re, response.im, noise],
        ))
    };
    for case in [
        (2600., 4300., false, 0.02894169653215244),
        (1e9, 1e9, false, 7.531541782043033e-8),
        (2600., 4300., true, 0.02865525672395696),
    ] {
        assert_eq!(run(1, case)?, run(4, case)?);
    }
    Ok(())
}

fn esd_driver(r: f64, nh: usize, mhz: usize) -> Result<Circuit> {
    crate::parse_netlist(&format!(
        "V1 in 0 SIN(-1 0.1 {mhz}meg)
         R1 in a {r}
         L1 a out {nh}n
         D1 out 0 esd
         .model esd d(is=1e-14 cjo=5p vj=0.7 m=0.5 tnom=27)"
    ))
}

#[test]
fn package_inductance_and_reverse_biased_diode_decay() -> Result<()> {
    let run = |workers, r, nh, mhz| -> Result<_> {
        let c = esd_driver(r, nh, mhz)?;
        let out = c.node("out").unwrap();
        c.set_osdi_workers(workers);
        let hz = mhz as f64 * 1e6;
        let hb = c.harmonic_balance(hz, 9)?;
        let amplitudes = [1, 2].map(|h| 2. * hb.harmonics[h][out.0].abs());
        let noise = c
            .hb_model_noise(&hb, 1e5, [(out, GROUND); 2], false)?
            .output_psd[0][0]
            .re;
        close(noise, 4. * KB * TEMP * r, 1e-5);
        let rhs = c.ac_rhs(Some("v1"))?;
        let pac = c.hb_pac(&hb, 1e5, &rhs)?[9][out.0];
        let xf = c.hb_pxf(&hb, 1e5, (out, GROUND))?.points[9].gains[0];
        assert!((pac - xf).abs() < 1e-10);
        close(pac.abs(), 1., 1e-6);
        let orbit = shoot_fixed(c, workers, 1. / hz, 1e-3 / hz, 10)?;
        let response = orbit.pac(1e5, &rhs, out, 0)?;
        let psd = orbit.model_noise(1e5, (out, GROUND), NoiseReadout::TimeAverage, false)?;
        assert!((response.sideband - pac).abs() < 1e-7);
        close(psd, noise, 1e-6);
        let mut bits = periodic_bits(&hb, &orbit, &[noise, psd]);
        for z in [pac, xf, response.sideband, response.strobe] {
            bits.extend([z.re.to_bits(), z.im.to_bits()]);
        }
        if mhz == 20 {
            close(amplitudes[0], 0.1000499, 1e-5);
            close(amplitudes[1], 6.14e-6, 0.002);
            // The underdamped pair has log radius -RT/(2L) = -25. Allow
            // the accumulated integration error of the 50 ps shooting mesh.
            let radius = orbit.leading_floquet()?[0].abs();
            assert!((radius.ln() + 25.).abs() < 0.5, "{radius}");
            bits.push(radius.to_bits());
        }
        bits.extend(amplitudes.map(f64::to_bits));
        Ok(bits)
    };
    for (r, nh, mhz) in [
        (10., 10, 20),
        (5., 20, 1),
        (1., 20, 1),
        (2., 20, 1),
        // Still exp(-25), but about 1,250 rotations per drive period.
        (0.25, 5, 1),
    ] {
        assert_eq!(run(1, r, nh, mhz)?, run(4, r, nh, mhz)?);
    }
    Ok(())
}

#[test]
fn package_inductance_cannot_hide_negative_damping() -> Result<()> {
    use crate::circuit::HbInputDiagnostic;

    // At 20 MHz, -RT/(2L) gives log radii +0.25 and +2.5e-6.
    // At 1 MHz, numerical damping can hide growth even on the last grid.
    for (r, nh, mhz) in [(-0.1, 10, 20), (-1e-6, 10, 20), (-1e-6, 5, 1)] {
        let run = |workers| -> Result<_> {
            let c = esd_driver(r, nh, mhz)?;
            c.set_osdi_workers(workers);
            let hz = mhz as f64 * 1e6;
            let errors = [
                c.harmonic_balance(hz, 9).unwrap_err(),
                shoot_fixed(c, workers, 1. / hz, 1e-3 / hz, 10)
                    .err()
                    .unwrap(),
            ];
            for err in &errors {
                assert!(
                    err.to_string().contains("unstable orbit")
                        || r == -1e-6
                            && HbInputDiagnostic::from_error(err)
                                == Some(HbInputDiagnostic::StabilityUndecidable),
                    "{err}"
                );
            }
            Ok(errors)
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn clipper_shooting_pac_agrees_with_hb_across_the_baseband() -> Result<()> {
    let run = |workers| -> Result<_> {
        let c = crate::parse_netlist(
            "V1 in 0 SIN(1.2 0.2 10k)
             R1 in out 1k
             D1 out 0 dm
             .model dm d(is=1e-14 rs=1 cjo=2p tnom=27)",
        )?;
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap();
        let rhs = c.ac_rhs(Some("v1"))?;
        let orbit = shoot_fixed(c.clone(), workers, 100. * 1e-6, 1e-6, 10)?;
        let hb = c.harmonic_balance(1e4, 15)?;
        let plan = c.hb_pac_plan(&hb)?;
        let mut bits = Vec::new();
        for i in 1..=49 {
            let hz = f64::from(i * 100);
            let p = orbit.pac(hz, &rhs, out, 0)?;
            let reference = plan.pac(hz, &rhs)?[15][out.0];
            // Average incremental divider gain over the pump cycle.
            close(p.sideband.re, 0.04758588, 1e-6);
            assert!((p.sideband - reference).abs() < 1e-9, "{hz} Hz");
            bits.extend([p.sideband.re, p.sideband.im, p.strobe.re, p.strobe.im].map(f64::to_bits));
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

fn conversion_bits(bands: &[Vec<Z>], xf: &crate::XfTable, noise: f64) -> Vec<u64> {
    bands
        .iter()
        .flatten()
        .chain(xf.points.iter().flat_map(|p| &p.gains))
        .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
        .chain([noise.to_bits()])
        .collect()
}

#[test]
fn base_crowding_conversion_and_device_noise_match_shooting() -> Result<()> {
    let run = |workers, bias, irb, drive, k| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "Vb in 0 SIN({bias} {drive} 10meg)
             Rb in b 100
             Q1 o b e qn
             Re e 0 50
             Rc vcc o 500
             Vcc vcc 0 3
             .model qn npn(is=1e-16 bf=100 rb=200 rbm=20 irb={irb})"
        ))?;
        c.set_osdi_workers(workers);
        let out = c.node("o").unwrap();
        let rhs = c.ac_rhs(Some("vb"))?;
        let hz = 1.234e6;
        let hb = c.harmonic_balance(1e7, k)?;
        let bands = c.hb_pac(&hb, hz, &rhs)?;
        let pac = bands[k][out.0];
        let xf = c.hb_pxf(&hb, hz, (out, GROUND))?;
        let noise = c
            .hb_model_noise(&hb, hz, [(out, GROUND); 2], false)?
            .output_psd[0][0]
            .re;
        let orbit = shoot_fixed(c, workers, 1e-7, 5e-10, 10)?;
        assert!((xf.points[k].gains[0] - pac).abs() < 1e-9);
        let reference = orbit.pac(hz, &rhs, out, 0)?.sideband;
        assert!((pac - reference).abs() < (1e-7 * reference.abs()).min(1e-6));
        close(
            noise,
            orbit.model_noise(hz, (out, GROUND), NoiseReadout::TimeAverage, false)?,
            1e-6,
        );
        if bias == 0.8 && irb == 1e-4 && drive == "1m" {
            close(noise, 1.891616193e-16, 1e-8);
        }
        Ok(conversion_bits(&bands, &xf, noise))
    };
    for (bias, irb, drive, k) in [
        (0.8, 1e-6, "1m", 9),
        (0.8, 1e-4, "1m", 9),
        (0.8, 1e-2, "1m", 15),
        (0.8, 5e-3, "1u", 9),
        (0.8, 1e-2, "10u", 9),
        (0.8, 1e-4, "1u", 3),
        (0.8, 1e-4, "10u", 31),
        (0.8, 1e-4, "30m", 15),
        // Small drops across the base resistance and cancellation in the
        // crowding slope can exhaust the initial grids' roundoff budget.
        (0.8, 1e-6, "1u", 3),
        (0.8, 1e-2, "1u", 3),
        (0.75, 1e-6, "1m", 9),
        (0.6, 1e-4, "1m", 9),
        (0.8, 5e-2, "1m", 9),
    ] {
        let reference = run(1, bias, irb, drive, k)?;
        for workers in [4, 8] {
            assert_eq!(reference, run(workers, bias, irb, drive, k)?);
        }
    }
    Ok(())
}

#[test]
fn bsim4_source_degeneration_preserves_conversion_and_load_noise() -> Result<()> {
    let run = |workers, drive| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "Vg g 0 SIN(0.6 {drive} 10meg)
             M1 o g s 0 n w=10u l=1u
             Rs s 0 50
             Rc vcc o 500
             Vcc vcc 0 1.8
             .model n nmos level=54",
        ))?;
        c.set_osdi_workers(workers);
        let out = c.node("o").unwrap();
        let hz = 1.234e6;
        let hb = c.harmonic_balance(1e7, 9)?;
        let bands = c.hb_pac(&hb, hz, &c.ac_rhs(Some("vg"))?)?;
        let pac = bands[9][out.0];
        let xf = c.hb_pxf(&hb, hz, (out, GROUND))?;
        let gate = xf.points[9].gains[1];
        assert!((gate - pac).abs() < 1e-9);
        if drive == "1m" {
            assert!((pac - Z::new(-0.78713134, 0.000208881)).abs() < 1e-7);
        } else {
            // At 1 nV the modulation of dQs/dVd is barely resolved.
            // The center gain should agree with the DC linearization.
            let ac = c.map_ac_frequencies(
                &[hz],
                Some("vg"),
                workers,
                &crate::linear::Backend::Sparse,
                |p| p.x[out.0],
            )?;
            assert!((pac - ac[0]).abs() < 1e-10);
            // The first conversion sideband scales with pump amplitude.
            // Compare to the resolved 1 uV drive divided by 1000.
            let upper = Z::new(4.03747356e-13, 4.75545044e-10);
            assert!((bands[10][out.0] - upper).abs() < 1e-5 * upper.abs());
        }
        // The built-in BSIM4 has no intrinsic noise hook. Project only
        // the load's Norton noise and compare to a series voltage
        // source in the supply lead, summed over all PXF input bands.
        let noise = c
            .forced_noise(&hb, hz, [(out, GROUND); 2], false, |_, _| {
                Ok(vec![NoiseSource::between(
                    out,
                    GROUND,
                    NoiseSpectrum::White(4. * KB * TEMP / 500.),
                )])
            })?
            .output_psd[0][0]
            .re;
        let power = xf.points.iter().map(|p| p.gains[0].norm2()).sum::<f64>();
        close(noise, 4. * KB * TEMP * 500. * power, 1e-8);
        Ok(conversion_bits(&bands, &xf, noise))
    };
    for drive in ["1m", "1n"] {
        let reference = run(1, drive)?;
        for workers in [4, 8] {
            assert_eq!(reference, run(workers, drive)?);
        }
    }
    Ok(())
}

#[test]
fn phase_noise_preserves_representable_extremes_and_exact_silence() -> Result<()> {
    let scale = HbPhaseNoisePoint::scale_power;
    close(scale(1e-300, 1e200), 1e100, 1e-14);
    close(scale(1e300, 1e-200), 1e-100, 1e-14);
    assert_eq!(scale(-0., f64::INFINITY).to_bits(), (-0_f64).to_bits());
    let tiny = HbPhaseNoisePoint::from_psd(f64::from_bits(1), 0.)?;
    close(
        tiny.l_dbc_per_hz,
        -10750. * std::f64::consts::LOG10_2,
        1e-14,
    );
    let silent = HbPhaseNoisePoint::from_psd(0., 0.)?;
    assert_eq!(silent.l_dbc_per_hz, f64::NEG_INFINITY);
    assert!(HbPhaseNoisePoint::from_psd(scale(1., 1e200), 0.).is_err());
    Ok(())
}

#[test]
fn malformed_orbits_fail_before_noise_sampling() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let mut orbit = c.harmonic_balance(F0, 1)?;
        orbit.harmonics[0][out.0].im = -0.;
        let good = c.hb_pnoise(&orbit, 0., out, |_, _| Ok(vec![]))?;
        for (h, z) in [(0, Z::new(0., 1.)), (1, Z::new(f64::MAX, 0.))] {
            orbit.harmonics[0][out.0].im = -0.;
            orbit.harmonics[h][out.0] = z;
            let err = c
                .hb_pnoise(&orbit, 0., out, |_, _| {
                    panic!("invalid bias reached callback")
                })
                .unwrap_err();
            assert!(err.to_string().contains("HB conversion"), "{err}");
        }
        Ok([good.output_psd.to_bits(), good.half_band_psd.to_bits()])
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn rf_port_noise_reaches_hb_and_shooting_once() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.rf_port_at(out, GROUND, 50., 0., 155.)?;
    b.rf_port_at(out, GROUND, 50., 0., 0.)?;
    b.current(GROUND, out, tone(0., 1e-3, 0.)?);
    let c = b.build()?;
    let hz = F0 / 4.;
    let expected = KB * 155. * 50.; // The silent matched load halves the noise voltage.
    let hb = c.harmonic_balance(F0, 3)?;
    let point = c.hb_pnoise_devices(&hb, hz, [(out, GROUND); 2])?;
    close(point.output_psd[0][0].re, expected, 1e-12);
    let orbit = shoot_noise(c, 1, 64.)?;
    let psd = orbit.pnoise_devices(hz, out, NoiseReadout::TimeAverage)?;
    close(psd, expected, 1e-12);
    Ok(())
}

#[test]
fn rc_thermal_noise() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let r = 1e3;
    let cap = 2e-11;
    b.resistor(out, GROUND, r);
    b.capacitor(out, GROUND, cap);
    b.current(GROUND, out, tone(0., 1e-3, 0.)?);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 4)?;
    for hz in [0., 0.2 * F0, F0, 2.5 * F0, 17. * F0] {
        let pt = c.hb_pnoise(&orbit, hz, out, |_, _| {
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(4. * KB * TEMP / r),
            )])
        })?;
        let reference = 4. * KB * TEMP * r / (1. + (TAU * hz * r * cap).powi(2));
        close(pt.output_psd, reference, 1e-7);
        assert_eq!(pt.output_psd.to_bits(), pt.half_band_psd.to_bits());
    }
    Ok(())
}

#[test]
fn off_resonance_noise_keeps_the_direct_solve_rounding() -> Result<()> {
    let deck = parse_spice_str(
        "Series RLC
Vdrive in 0 SIN(0 1 1)
R1 in r 0.01
L1 r out 0.15915494309189535
C1 out 0 0.15915494309189535
.tran 0.001953125 1
.end",
        None,
    )?;
    // The deck contains only built-in elements.
    let mut b = unsafe { deck.circuit_builder()? };
    let [input, r, out] = ["in", "r", "out"].map(|name| b.node(name));
    // Measure through a unit-gain readout row as in a ranked HB sweep.
    let probe = b.aux_unknown();
    b.vccs(probe, GROUND, probe, GROUND, 1.);
    b.vccs(probe, GROUND, out, GROUND, -1.);
    b.named_current("probe", r, input, Source::Dc(0.), Z::default())?;
    let c = b.build()?;
    let density = crate::device::thermal_noise(TEMP, 0.01);
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(1., 2)?;
        let point = c.hb_pnoise(&orbit, 0.1, probe, |_, _| {
            Ok(vec![NoiseSource::between(
                input,
                r,
                NoiseSpectrum::White(density),
            )])
        })?;
        let table = c.hb_noise_transfers(&orbit, 0.1, (probe, GROUND))?;
        let gain = table.points[2].gains[0];
        let direct = c.hb_pxf(&orbit, 0.1, (probe, GROUND))?.points[2].gains[0];
        assert_eq!(gain, direct);
        assert_eq!(point.output_psd, 1.6912616040591738e-22);
        assert_eq!(point.half_band_psd, point.output_psd);
        assert_eq!(
            (gain * density.sqrt()).abs().powi(2),
            1.6912616040591733e-22
        );
    }
    Ok(())
}

#[test]
fn stiff_reactive_noise_preserves_cross_spectrum_quadratures() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, d] = ["a", "d"].map(|name| b.node(name));
    b.resistor(a, GROUND, 1.);
    b.resistor(d, GROUND, 1.);
    b.capacitor(d, GROUND, T);
    b.capacitor(a, d, 1e8 * T);
    b.named_current("drive", d, a, Source::Dc(0.), Z::default())?;
    b.current(GROUND, d, tone(0., 1., 0.)?);
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(F0, 2)?;
        let mut bits = Vec::new();
        for hz in [F0 / TAU, 0.37 * F0] {
            let point = c.hb_pnoise_cross(&orbit, hz, (a, GROUND), (d, GROUND), |_, _| {
                Ok(vec![NoiseSource::between(a, d, NoiseSpectrum::White(1.))])
            })?;
            // Unit differential current splits between the bridge and the shunts.
            let w = TAU * hz * T;
            let one = Z::new(1., 0.);
            let z = one / Z::new(1., w);
            let current = one / (one + (one + z) * Z::new(0., w * 1e8));
            let cross = current * (z * current * -1.).conj();
            let transfers = c.hb_noise_transfers(&orbit, hz, (a, GROUND))?;
            for (i, band) in transfers.points.iter().enumerate() {
                let gain = band.gains[0];
                if i == 2 {
                    close(gain.re, current.re, 1e-11);
                    close(gain.im, current.im, 1e-11);
                } else {
                    assert_eq!(gain, Z::default());
                }
                bits.extend([gain.re.to_bits(), gain.im.to_bits()]);
            }
            for s in [point.output_psd, point.half_band_psd] {
                close(s[0][0].re, current.norm2(), 1e-11);
                close(s[1][1].re, (z * current).norm2(), 1e-11);
                close(s[0][1].re, cross.re, 1e-11);
                close(s[0][1].im, cross.im, 1e-11);
                assert_eq!(s[1][0], s[0][1].conj());
                for value in s.into_iter().flatten() {
                    bits.extend([value.re.to_bits(), value.im.to_bits()]);
                }
            }
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn opposing_source_correlations_preserve_a_weak_complex_cross_spectrum() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, d] = ["a", "d"].map(|name| b.node(name));
    b.resistor(a, GROUND, 1.);
    b.resistor(d, GROUND, 1.);
    b.capacitor(d, GROUND, 1e5 * T);
    b.current(GROUND, a, tone(0., 1., 0.)?);
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(F0, 2)?;
        let hz = 0.37 * F0;
        let point = c.hb_pnoise_cross(&orbit, hz, (a, GROUND), (d, GROUND), |_, _| {
            let mode = |sign, power| NoiseSource {
                rows: vec![(a, 1.), (d, sign)],
                spectrum: NoiseSpectrum::White(power),
            };
            Ok(vec![mode(1., 1.), mode(1., 1e-18), mode(-1., 1.)])
        })?;
        let expected = Z::new(1e-18, 0.) / Z::new(1., -TAU * hz * 1e5 * T);
        let cross = point.output_psd[0][1];
        close(cross.re, expected.re, 1e-11);
        close(cross.im, expected.im, 1e-11);
        assert_eq!(cross.conj(), point.output_psd[1][0]);
        Ok([cross.re.to_bits(), cross.im.to_bits()])
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn eight_k_product_does_not_alias_to_dc() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    for k in [4, 16] {
        let orbit = c.harmonic_balance(F0, k)?;
        let mut samples = 0;
        let pt = c.hb_pnoise(&orbit, F0 / 3., out, |t, _| {
            samples += 1;
            let angle = 2. * k as f64 * TAU * F0 * t;
            Ok(vec![NoiseSource {
                rows: vec![(out, angle.cos())],
                spectrum: NoiseSpectrum::White(1. + (2. * angle).cos()),
            }])
        })?;
        assert!(samples >= 8 * k + 2);
        // (1+cos(2x)) cos²(x) has mean 3/4 and a nonzero 8K harmonic.
        close(pt.output_psd, 0.75, 1e-12);
        close(pt.half_band_psd, 0.75, 1e-12);
    }
    Ok(())
}

#[test]
fn voltage_driven_diode_branch_shot_noise_matches_bessel_i0() -> Result<()> {
    // The voltage source clamps the junction, so its branch current sees all
    // the diode shot noise. E[exp(x cos θ)] = I_0(x).
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let vt = 0.03;
    let isat = 1e-11;
    let branch = b.voltage(d, GROUND, tone(5. * vt, 2. * vt, 32.)?);
    b.diode(d, GROUND, isat, vt);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 16)?;
    let point = c.hb_pnoise(&orbit, F0 / 4., branch, |_, x| {
        Ok(c.diode_white_noise(0, x)
            .map(|(p, n, psd)| NoiseSource::between(p, n, NoiseSpectrum::White(psd)))
            .collect())
    })?;
    let i0_at_two = 2.279_585_302_336_067;
    let expected = 2. * 1.602176634e-19 * isat * (5_f64.exp() * i0_at_two - 1.);
    close(point.output_psd, expected, 1e-6);
    Ok(())
}

#[test]
fn zero_bias_diode_branch_shot_noise() -> Result<()> {
    // #479: V1 d 0 SIN(0 0.05 1G), D1 d 0 dmod, .model dmod D(IS=1e-12).
    // Pair opposite half cycles: mean |exp(a sin θ) - 1| is
    // (2/π) ∫₀^{π/2} sinh(a sin θ) dθ. Integrate its Taylor series.
    let q = 1.602176634e-19;
    let vt = KB * TEMP / q;
    let a = 0.05 / vt;
    let mut term = a;
    let mut sum = term;
    for j in 1..=12 {
        term *= (a / f64::from(2 * j + 1)).powi(2);
        sum += term;
    }
    let expected = 2. * q * 1e-12 * (2. / PI) * sum;
    close(expected, 5.845_208_168_700_735e-31, 5e-6); // shooting
    for degrees in [0., 37.] {
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let drive = AnalyticWaveform::parse("sin", &[0., 0.05, 1e9, 0., 0., degrees], 2e-12, 5e-9)?;
        let branch = b.voltage(d, GROUND, Source::Analytic(drive));
        b.diode(d, GROUND, 1e-12, vt);
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let orbit = c.harmonic_balance(1e9, 31)?;
            let point = c.hb_pnoise(&orbit, 1e7, branch, |_, x| {
                Ok(c.diode_white_noise(0, x)
                    .map(|(p, n, psd)| NoiseSource::between(p, n, NoiseSpectrum::White(psd)))
                    .collect())
            })?;
            close(point.output_psd, expected, 1e-10);
            close(point.half_band_psd, expected, 1e-10);
            Ok([point.output_psd.to_bits(), point.half_band_psd.to_bits()])
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn resistor_flicker_at_current_reversals_matches_signed_sine_series() -> Result<()> {
    let run = |workers, af: f64, dc, k| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "V1 a 0 SIN({dc} 1 1meg 0 0 37)
             R1 a b rm 1k
             R2 b 0 1k
             .model rm r(kf=1e-12 af={af})"
        ))?;
        c.set_osdi_workers(workers);
        let out = c.node("b").unwrap();
        let probes = [(out, GROUND), (GROUND, out)];
        let hb = c.harmonic_balance(1e6, k)?;
        let single = c.hb_pnoise_devices(&hb, 1e3, probes)?;
        let sweep = c.hb_pnoise_sweep(&hb, &[1e3, 2e3, 1e3], probes)?;
        let mut bits = vec![];
        for (pt, f) in sweep.iter().zip([1e3, 2e3, 1e3]) {
            let expected = if dc == 0. {
                // Fourier coefficients of |sin|^p. The mean is
                // Gamma((p+1)/2) / (sqrt(pi) Gamma(1+p/2)).
                let p = af / 2.;
                let mut a = match af {
                    2. => 2. / PI,
                    1. => 0.7627597635018133,
                    0.5 => 0.8594073430298809,
                    _ => unreachable!(),
                };
                let mut sum = a * a / f;
                for h in (2..hb.pnoise_sample_count() / 2).step_by(2) {
                    let h = h as f64;
                    a *= (h - 2. - p) / (h + p);
                    sum += a * a * (1. / (h * 1e6 - f) + 1. / (h * 1e6 + f));
                }
                4. * KB * TEMP * 500. + 1e-12 * 0.0005_f64.powf(af) * 500_f64.powi(2) * sum
            } else {
                // Direct midpoint integration on the two half-waves after
                // a sine substitution, 4096 points per arc at K=15.
                let reference = if dc == 0.5 {
                    [7.76058124613677e-14, 3.88120091669874e-14]
                } else {
                    [9.9855956331513e-14, 4.99438078639752e-14]
                };
                reference[usize::from(f == 2e3)]
            };
            for m in [pt.output_psd, pt.half_band_psd] {
                close(m[0][0].re, expected, 1e-10);
                close(m[0][1].re, -expected, 1e-10);
                bits.extend(
                    m.into_iter()
                        .flatten()
                        .flat_map(|z| [z.re.to_bits(), z.im.to_bits()]),
                );
            }
        }
        assert_eq!(single.output_psd, sweep[0].output_psd);
        assert_eq!(single.half_band_psd, sweep[2].half_band_psd);
        Ok(bits)
    };
    for (af, dc, k) in [
        (2., 0., 1),
        (2., 0., 31),
        (1., 0., 3),
        (0.5, 0., 15),
        (1., 0.5, 15),
        (1., 0.99, 15),
    ] {
        assert_eq!(run(1, af, dc, k)?, run(4, af, dc, k)?);
    }
    Ok(())
}

#[test]
fn crossing_flicker_convolves_with_the_signed_mixer_bands() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [lo, input, out] = ["lo", "in", "out"].map(|s| b.node(s));
    // Cancel the nominal input while the resistor carries sin(theta).
    b.voltage(lo, GROUND, tone(0., 1., 0.)?);
    b.vccs(input, GROUND, lo, GROUND, 1.);
    b.resistor(lo, input, 1.);
    b.set_last_resistor_noise(crate::ResistorNoise {
        enabled: true,
        kf: 1.,
        af: 2.,
        ef: 1.,
        copies: 1.,
    });
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(Mixer([lo, input, out])));
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 1)?;
    let hz = 0.3 * F0;
    let point = c.hb_pnoise_devices(&hb, hz, [(out, GROUND); 2])?;
    // Full conversion multiplies |sin| by 1+B sin. The two adjacent
    // even harmonics interfere with opposite signs in every odd bin.
    let a = |r: i32| 2. / (PI * (1. - f64::from(r * r)));
    let mut even = 0.;
    let mut odd = 0.;
    for r in -15..=15 {
        let f = (hz + f64::from(r) * F0).abs();
        if r % 2 == 0 {
            even += a(r).powi(2) / f;
        } else {
            odd += (0.5 * B * (a(r - 1) - a(r + 1))).powi(2) / f;
        }
    }
    let white = 4. * KB * TEMP;
    close(
        point.output_psd[0][0].re,
        even + odd + white * (2. + B * B / 2.),
        1e-10,
    );
    close(point.half_band_psd[0][0].re, even + 2. * white, 1e-10);
    Ok(())
}

#[test]
fn diode_flicker_and_shot_noise_share_zero_crossings() -> Result<()> {
    let c = crate::parse_netlist(
        "V1 a 0 SIN(0 0.05 1meg)
         D1 a 0 dm
         .model dm d(is=1e-12 kf=1e-14 af=1)
         .temp 27",
    )?;
    let probe = [(c.branch("v1").unwrap(), GROUND); 2];
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(1e6, 31)?;
        let white = c.hb_model_noise(&hb, 1e3, probe, false)?;
        close(white.output_psd[0][0].re, 5.845184490302837e-31, 1e-10);
        let point = c.hb_pnoise_devices(&hb, 1e3, probe)?;
        // Midpoint integration as above, using Is * expm1(V / Vt)
        // and folding both signs of each harmonic through order 127.
        close(point.output_psd[0][0].re, 1.475849320824603e-29, 1e-10);
        assert!(c
            .hb_pnoise_devices(&hb, 1e6, probe)
            .unwrap_err()
            .to_string()
            .contains("singular"));
        Ok([point.output_psd, point.half_band_psd].map(|m| m[0][0].re.to_bits()))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn crossing_diodes_do_not_mask_aliased_white_noise_on_the_same_rows() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let branch = b.voltage(d, GROUND, tone(0., 0.05, 0.)?);
    for _ in 0..2 {
        b.diode(d, GROUND, 1e-12, KB * TEMP / 1.602176634e-19);
    }
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 15)?;
    let m = orbit.pnoise_sample_count() as f64;
    let run = |modulation: f64| {
        c.hb_pnoise(&orbit, F0 / 4., branch, |t, x| {
            let mut sources = c.periodic_device_noise(t, x)?;
            let density = 1e-30 * (1. + modulation * (TAU * m * F0 * t).cos());
            sources.push(NoiseSource::between(
                d,
                GROUND,
                NoiseSpectrum::White(density),
            ));
            Ok(sources)
        })
    };
    close(
        run(0.)?.output_psd,
        2. * 5.845_184_490_302_837e-31 + 1e-30,
        1e-10,
    );
    let err = run(0.5).unwrap_err();
    assert!(err.to_string().contains("unresolved HB PNoise"), "{err}");
    Ok(())
}

// A noiseless unilateral mixer. At unit output conductance a current at
// the unit-terminated input has instantaneous gain 1 + B*cos(ωt + phase).
const B: f64 = 0.6;
struct Mixer([Node; 3]);
impl DeviceEval for Mixer {
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(Vec::new())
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
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        row == 2 && col < 2
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let gain = 1. + B * p.x[0];
        s.f[2] = -gain * p.x[1];
        s.jf[6] = -B * p.x[1];
        s.jf[7] = -gain;
        EvalFlags::default()
    }
}

#[test]
fn biased_transformer_at_rest_preserves_shooting_conversion() -> Result<()> {
    let run = |workers, mixer, coupling: f64, drive: f64, r, h| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [s, a, x] = ["s", "a", "x"].map(|name| b.node(name));
        let sine = |dc, peak| {
            AnalyticWaveform::parse("sin", &[dc, peak, 10e6], 1e-10, 1e-7).map(Source::Analytic)
        };
        let source = b.voltage(
            s,
            GROUND,
            if drive == 0. {
                Source::Dc(0.3)
            } else {
                sine(0.3, drive)?
            },
        );
        b.resistor(s, a, r);
        let primary = b.inductor(a, GROUND, 2e-6);
        let secondary = b.inductor(x, GROUND, 8e-6);
        b.mutual_inductance("k1", (primary, secondary), (2e-6, 8e-6), coupling);
        b.resistor(x, GROUND, 2e3);
        let out = if mixer {
            let [lo, out] = ["lo", "out"].map(|name| b.node(name));
            b.voltage(lo, GROUND, sine(0., 0.8 / B)?);
            b.device(Box::new(Mixer([lo, x, out])));
            // Normalize the mixer and load by 1 mS, retaining the 20 ns pole.
            b.resistor(out, GROUND, 1.);
            b.capacitor(out, GROUND, 20e-9);
            out
        } else {
            x
        };
        let orbit = shoot_fixed(b.build()?, workers, 1e-7, h, 0)?;
        assert_eq!(orbit.newton_iterations(), 0);
        let mut bits = vec![orbit.closure_error().to_bits()];
        for (_, state) in orbit.samples() {
            assert!((state[primary.0] - 0.3 / r).abs() < 1e-15);
            let tol = if r == 10. { 1e-12 } else { 1e-13 };
            assert!(state[x.0].abs() < tol && state[out.0].abs() < tol);
            bits.extend(state.iter().map(|v| v.to_bits()));
        }
        if mixer {
            let mut rhs = vec![Z::default(); orbit.samples().next().unwrap().1.len()];
            rhs[source.0].re = 1.;
            let gain = orbit.pac(3e6, &rhs, out, 0)?.sideband;
            // Coupled winding impedances at 3 MHz followed by the RC pole.
            let reference = Z::new(0.7685546023, 0.4275808198) * coupling.signum();
            assert!((gain - reference).abs() < 2e-7, "{gain:?}");
            let noise = orbit.pnoise(3e6, out, NoiseReadout::TimeAverage, |_, _| {
                Ok(vec![NoiseSource::between(
                    x,
                    GROUND,
                    NoiseSpectrum::White(4. * KB * TEMP / 2e3),
                )])
            })?;
            assert!(noise.is_finite() && noise > 0.);
            bits.extend([gain.re, gain.im, noise].map(f64::to_bits));
        }
        Ok(bits)
    };
    for (mixer, k, r, h) in [
        (false, 0.8, 50., 5e-10),
        // L/R = 200 ns and 50 ps steps put the companion voltage
        // well above the state scale, even at a stationary DC bias.
        (false, 0.8, 10., 5e-11),
        (true, 0.8, 50., 1e-10),
        (true, -0.8, 50., 1e-10),
    ] {
        assert_eq!(run(1, mixer, k, 0., r, h)?, run(4, mixer, k, 0., r, h)?);
    }
    // A real RF drive requires a correction even with the same DC bias.
    assert!(run(1, false, 0.8, 0.1, 50., 5e-10)
        .unwrap_err()
        .to_string()
        .contains("did not close"));
    Ok(())
}

#[test]
fn driven_hundred_charge_rows_accept_decay_and_reject_one_growing_mode() -> Result<()> {
    let hz = 0.3 * F0;
    for unstable in [false, true] {
        let mut stable_psds = Vec::new();
        for workers in [1, 20] {
            // Build afresh so both worker counts must compute the certificate.
            let mut b = CircuitBuilder::new();
            let pump = b.node("pump");
            b.voltage(pump, GROUND, tone(0., 1., 90.)?);
            let rc: Vec<_> = (0..100)
                .map(|i| {
                    let node = b.node(&format!("rc{i}"));
                    b.resistor(node, GROUND, 1.);
                    b.capacitor(node, GROUND, T);
                    node
                })
                .collect();
            // Periodic feedforward leaves the RC exponents at -1 per period.
            // A negative shunt on the last row changes just its exponent to +1.
            b.device(Box::new(Mixer([pump, rc[0], rc[99]])));
            if unstable {
                b.vccs(rc[99], GROUND, rc[99], GROUND, -2.);
            }
            let c = b.build()?;
            c.set_osdi_workers(workers);
            let orbit = noise_orbit(&c, F0, 1)?;
            let result = c.hb_pnoise(&orbit, hz, rc[0], |_, _| {
                assert!(!unstable, "integrated noise on an unstable orbit");
                Ok(vec![NoiseSource::between(
                    rc[0],
                    GROUND,
                    NoiseSpectrum::White(1.),
                )])
            });
            if unstable {
                assert_eq!(result.unwrap_err().to_string(), crate::error(
                    "HB PNoise requires a stable orbit with all Floquet multipliers inside the unit circle"
                ).to_string());
            } else {
                let pt = result?;
                close(pt.output_psd, 1. / (1. + (TAU * hz * T).powi(2)), 1e-7);
                stable_psds.push([pt.output_psd.to_bits(), pt.half_band_psd.to_bits()]);
            }
        }
        if !unstable {
            assert_eq!(stable_psds[0], stable_psds[1]);
        }
    }
    Ok(())
}

#[test]
fn noise_attribution_keeps_both_signed_mixer_bands_at_dc_and_half_pump() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [pump, input, out] = ["pump", "in", "out"].map(|s| b.node(s));
    b.voltage(pump, GROUND, tone(0., 1., 90.)?);
    b.named_current("noise", GROUND, input, Source::Dc(0.), Z::default())?;
    b.resistor(input, GROUND, 1.);
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(Mixer([pump, input, out])));
    let c = b.build()?;
    let solve = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(F0, 1)?;
        let mut bits = Vec::new();
        for hz in [0., F0 / 2.] {
            let probe = (out, GROUND);
            assert!(c.hb_pxf(&orbit, hz, probe).is_err());
            let xf = c.hb_noise_transfers(&orbit, hz, probe)?;
            let psd = c.hb_pnoise(&orbit, hz, out, |_, _| {
                Ok(vec![NoiseSource::between(
                    input,
                    GROUND,
                    NoiseSpectrum::White(1.),
                )])
            })?;
            assert_eq!(xf.points.len(), 3);
            let mut total = 0.;
            for (point, h) in xf.points.iter().zip(-1..=1) {
                assert_eq!(point.frequency_hz, hz + f64::from(h) * F0);
                let gain = point.gains[0];
                close(gain.abs(), if h == 0 { 1. } else { B / 2. }, 1e-12);
                total += gain.norm2();
                bits.extend([gain.re.to_bits(), gain.im.to_bits()]);
            }
            close(total, psd.output_psd, 1e-12);
            close(psd.half_band_psd, 1., 1e-12);
            bits.extend([psd.output_psd.to_bits(), psd.half_band_psd.to_bits()]);
        }
        Ok(bits)
    };
    assert_eq!(solve(1)?, solve(20)?);
    Ok(())
}

#[test]
fn phase_sensitive_correlation_and_inner_band_diagnostic() -> Result<()> {
    let a = 0.8;
    let s0 = 1e-18;
    let mut b = CircuitBuilder::new();
    let [pump, input, out] = ["pump", "in", "out"].map(|s| b.node(s));
    // Shift the common origin so reversing the adjoint FFT sign breaks the test.
    let angle = 0.73_f64;
    b.voltage(pump, GROUND, tone(0., 1., 90. + angle.to_degrees())?);
    b.resistor(input, GROUND, 1.);
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(Mixer([pump, input, out])));
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 1)?;
    for phi in [0., PI] {
        let mut points = Vec::new();
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let mut phases = 0;
            let pt = c.hb_pnoise(&orbit, 0.3 * F0, out, |t, x| {
                let phase = TAU * F0 * t + angle;
                assert!((x[pump.0] - phase.cos()).abs() < 1e-14);
                let (i, n) = if phases < 32 {
                    (phases as f64, 32)
                } else {
                    ((phases - 32) as f64 + std::f64::consts::FRAC_1_SQRT_2, 33)
                };
                assert_eq!(t, i / n as f64 * T);
                phases += 1;
                Ok(vec![NoiseSource::between(
                    input,
                    GROUND,
                    NoiseSpectrum::White(s0 * (1. + a * (phase + phi).cos())),
                )])
            })?;
            assert_eq!(phases, 65);
            close(
                pt.output_psd,
                s0 * (1. + B * B / 2. + a * B * phi.cos()),
                1e-12,
            );
            close(pt.half_band_psd, s0, 1e-12);
            points.push([pt.output_psd.to_bits(), pt.half_band_psd.to_bits()]);
        }
        assert_eq!(points[0], points[1]);
    }
    // Inject one source coherently into the input and output. The constant
    // gain cancels, leaving only the two mixing bands.
    let coherent = c.hb_pnoise(&orbit, F0 / 3., out, |_, _| {
        Ok(vec![NoiseSource::between(
            input,
            out,
            NoiseSpectrum::White(s0),
        )])
    })?;
    close(coherent.output_psd, s0 * B * B / 2., 1e-12);
    assert!(coherent.half_band_psd < 1e-28 * s0);
    Ok(())
}

#[test]
fn rejects_invalid_and_colored_sources_even_at_zero_gain() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.voltage(out, GROUND, tone(1., 0.1, 0.)?);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 4)?;
    let check = |spectrum, node, weight| {
        // The colored law or invalid injection first appears away from t=0.
        let mut s = Some(NoiseSource {
            rows: vec![(node, weight)],
            spectrum,
        });
        c.hb_pnoise(&orbit, F0 / 3., out, |t, _| {
            Ok(if t > T / 4. {
                s.take().into_iter().collect()
            } else {
                vec![]
            })
        })
        .unwrap_err()
        .to_string()
    };
    assert!(check(
        NoiseSpectrum::Flicker(PowerLaw { pwr: -1., exp: 1. }),
        GROUND,
        0.
    )
    .contains("1/f"));
    for psd in [-1., f64::INFINITY, f64::NAN] {
        assert!(check(NoiseSpectrum::White(psd), out, 1.).contains("density"));
    }
    for (n, w) in [(Node(999), 1.), (GROUND, f64::NAN)] {
        assert!(check(NoiseSpectrum::White(0.), n, w).contains("injection"));
    }
    Ok(())
}

#[test]
fn sg13g2_psp103_mixer_vs_shooting_time_average(
) -> std::result::Result<(), Box<dyn std::error::Error>> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("PSP103 PNoise test skipped because the model bundle is unavailable");
        return Ok(());
    }
    let deck_text =
        include_str!("../../tests/support/hb-pxf/psp103.sp").replace("16meg", &F0.to_string());
    let mut deck = parse_spice_str(&deck_text, Some(&root))?;
    deck.libraries.push(root.join("osdi/psp103.osdi"));
    let stock = unsafe { deck.build_circuit()? };
    let out = stock.node("out").unwrap();
    let hz = 1.25 * F0;
    let orbit = stock.harmonic_balance(F0, 31)?;
    let err = stock
        .hb_pnoise(&orbit, hz, out, |_, _| Ok(vec![]))
        .unwrap_err();
    assert!(err.to_string().contains("1/f"), "{err}");

    let native = stock.hb_pnoise_devices(&orbit, hz, [(out, GROUND); 2])?;
    let shooting = |workers| {
        shoot_noise(stock.clone(), workers, 512.)?.pnoise_devices(
            hz,
            out,
            NoiseReadout::TimeAverage,
        )
    };
    let psd = shooting(1)?;
    close(psd, native.output_psd[0][0].re, 1e-3);
    assert_eq!(psd.to_bits(), shooting(20)?.to_bits());
    // Disable only the number/mobility fluctuation noise on the TT card.
    // These descriptor-specific coefficients remain text until assembly.
    let model = deck.models.get_mut("sg13g2_lv_nmos_psp").unwrap();
    for key in [
        "nfalw",
        "nfblw",
        "nfclw",
        "nfaedgelw",
        "nfbedgelw",
        "nfcedgelw",
    ] {
        let (_, value) = model.strings.iter_mut().find(|(k, _)| k == key).unwrap();
        *value = "0".into();
    }
    let c = unsafe { deck.build_circuit()? };
    let out = c.node("out").unwrap();
    let dt = T / 512.;
    let sim = Simulator::new(
        c,
        Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: dt,
            max_step: dt,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let c = &sim.circuit;
    let noise = |t: f64, x: &[f64]| {
        let mut sources = Vec::new();
        c.visit_native_white_noise(t, x, "PSP103 oracle", |source| {
            sources.push(NoiseSource {
                rows: source
                    .rows
                    .into_iter()
                    .map(|(n, w)| (Node(n as usize), w))
                    .collect(),
                spectrum: NoiseSpectrum::White(source.density),
            });
        })?;
        assert!(sources
            .iter()
            .any(|s| matches!(s.spectrum, NoiseSpectrum::White(v) if v > 0.)));
        sources.push(NoiseSource::between(
            out,
            c.node("rail").unwrap(),
            NoiseSpectrum::White(4. * KB * TEMP / 3000.),
        ));
        Ok(sources)
    };
    let solve = |workers| {
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(F0, 31)?;
        c.hb_pnoise(&hb, hz, out, noise)
    };
    let one = solve(1)?;
    let twenty = solve(20)?;
    assert!(native.output_psd[0][0].re > one.output_psd);
    assert_eq!(one.output_psd.to_bits(), twenty.output_psd.to_bits());
    assert_eq!(one.half_band_psd.to_bits(), twenty.half_band_psd.to_bits());
    c.set_osdi_workers(1);
    let reference = ForcedOrbit::shoot(
        &sim,
        Shooting {
            period: T,
            max_newton: 8,
            atol: 1e-12,
            rtol: 1e-10,
        },
    )?
    .pnoise(hz, out, NoiseReadout::TimeAverage, noise)?;
    let db = 10. * (one.output_psd / reference).log10();
    eprintln!(
        "SG13G2 PSP103 output PSD: HB {:e}, shooting {reference:e}, Δ {db:.6} dB",
        one.output_psd
    );
    assert!(db.abs() <= 0.1);
    Ok(())
}

#[test]
fn standalone_matched_nport_pnoise_includes_thermal_emission() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let r = 50.;
    b.resistor(out, GROUND, r);
    b.current(GROUND, out, tone(0., 1e-3, 0.)?);
    let matched = crate::passive::PassiveModel::from_modes(vec![0.], vec![0.], vec![])?;
    b.passive_nport(&[(out, GROUND, r)], matched.into())?;
    let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
    let config = Shooting {
        period: T,
        max_newton: 3,
        atol: 1e-9,
        rtol: 1e-7,
    };
    let run = |workers| -> Result<_> {
        sim.circuit.set_osdi_workers(workers);
        let orbit = ForcedOrbit::shoot(&sim, config)?;
        let samples: Vec<_> = orbit.samples().collect();
        assert_eq!(samples[0].1, samples.last().unwrap().1);
        assert_eq!(samples.last().unwrap().0, T);
        let hz = F0 / 4.;
        let pt = orbit.pnoise(hz, out, NoiseReadout::TimeAverage, |_, _| Ok(vec![]))?;
        assert!(orbit
            .pnoise(hz, out, NoiseReadout::Sampled, |_, _| Ok(vec![]))
            .is_err());
        // The load is noiseless in this callback. The matched port alone
        // contributes kT of available noise power into it.
        close(pt, KB * TEMP * r, 1e-10);
        let total = orbit.pnoise_devices(hz, out, NoiseReadout::TimeAverage)?;
        close(total, 2. * KB * TEMP * r, 1e-10);
        Ok([pt.to_bits(), total.to_bits()])
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn matched_nport_and_rlgc_fold_signed_bosma_covariance() -> Result<()> {
    use crate::passive::{PassiveModel, RlgcLine};
    use std::sync::Arc;

    let z0 = 50.;
    let phases = [0., PI / 2.];
    let nport =
        PassiveModel::from_modes(vec![T / 24., T / 3.], vec![0.35, 0.2, 0.45, -0.1], vec![])?;
    let line = RlgcLine::single(0.4, 12., 250e-9, 0.003, 105e-12);
    let rlgc = PassiveModel::from_rlgc_frequency(&line, z0, None)?;
    for model in [nport, rlgc] {
        let model = Arc::new(model);
        let mut b = CircuitBuilder::new();
        let [v1, v2, out] = ["v1", "v2", "out"].map(|s| b.node(s));
        b.resistor(out, GROUND, 1.);
        for (name, port, phase) in [("lo1", v1, phases[0]), ("lo2", v2, phases[1])] {
            let lo = b.node(name);
            b.voltage(lo, GROUND, tone(0., 1., 90. + phase.to_degrees())?);
            b.resistor(port, GROUND, z0);
            b.device(Box::new(Mixer([lo, port, out])));
        }
        b.passive_nport(&[(v1, GROUND, z0), (v2, GROUND, z0)], model.clone())?;
        let c = b.build()?;
        let orbit = c.harmonic_balance(F0, 1)?;
        let hz = 0.25 * F0;
        let pt = c.hb_pnoise(&orbit, hz, out, |_, _| Ok(vec![]))?;

        // With matched loads the channel incident waves vanish. The two
        // voltages are sqrt(Z0) times the emitted waves. Contract the full
        // covariance directly as kT Z0 (||H||² - ||H S||²), independent of
        // both the solver adjoint and the Bosma square root.
        let mut expected = 0.;
        for h in [-1, 0, 1] {
            let fh = hz + f64::from(h) * F0;
            let mut s = model.frequency_scattering(fh.abs())?;
            if fh < 0. {
                for v in &mut s {
                    *v = v.conj();
                }
            }
            let gains = phases.map(|phase| {
                if h == 0 {
                    Z::new(1., 0.)
                } else {
                    super::super::phase(-f64::from(h) * phase) * (B / 2.)
                }
            });
            let loss = gains[0].norm2() + gains[1].norm2()
                - (gains[0] * s[0] + gains[1] * s[2]).norm2()
                - (gains[0] * s[1] + gains[1] * s[3]).norm2();
            let contribution = KB * TEMP * z0 * loss;
            if h == 0 {
                close(pt.half_band_psd, contribution, 1e-10);
            }
            expected += contribution;
        }
        close(pt.output_psd, expected, 1e-10);
    }
    Ok(())
}

#[test]
fn rejects_aliased_white_density_on_a_cosine_pump() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let pump = b.node("pump");
    let out = b.node("out");
    b.voltage(pump, GROUND, tone(0., 1., 90.)?);
    b.resistor(out, GROUND, 1.);
    let c = b.build()?;
    let coarse = c.harmonic_balance(F0, 1)?;
    let resolved = c.harmonic_balance(F0, 16)?;
    for doublings in [5, 6] {
        let sources = |_: f64, x: &[f64]| {
            let modulation = (0..doublings).fold(x[pump.0], |t, _| 2. * t * t - 1.);
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(1e-18 * (1. + 0.9 * modulation)),
            )])
        };
        let error = c.hb_pnoise(&coarse, F0 / 3., out, sources).unwrap_err();
        assert!(
            error.to_string().contains("unresolved HB PNoise"),
            "{error}"
        );
        let point = c.hb_pnoise(&resolved, F0 / 3., out, sources)?;
        close(point.output_psd, 1e-18, 1e-12);
        close(point.half_band_psd, 1e-18, 1e-12);
    }
    Ok(())
}

#[test]
fn weakly_modulated_conductance_has_stationary_noise() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let pump = b.node("pump");
    let out = b.node("out");
    b.voltage(pump, GROUND, tone(0., 1e-5, 90.)?);
    b.resistor(out, GROUND, 0.5);
    b.device(Box::new(Mixer([pump, out, out])));
    b.capacitor(out, GROUND, T);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 4)?;
    let hz = F0 / 4.;
    let point = c.hb_pnoise(&orbit, hz, out, |_, _| {
        Ok(vec![NoiseSource::between(
            out,
            GROUND,
            NoiseSpectrum::White(1.),
        )])
    })?;
    // Net conductance is 1 - B * V(pump). The PSD correction to the
    // unmodulated RC response is second order in the zero-mean pump.
    close(point.output_psd, 1. / (1. + (TAU * hz * T).powi(2)), 1e-9);
    Ok(())
}

#[test]
fn nonlinear_conductance_pocket_between_floquet_samples() -> Result<()> {
    conductance_pocket(PocketLoad::None, 0., 1)
}

#[test]
fn decoupled_algebraic_variation_cannot_certify_the_pocket() -> Result<()> {
    conductance_pocket(PocketLoad::Algebraic, 0., 1)
}

#[test]
fn unilateral_cascade_cannot_certify_an_upstream_pocket() -> Result<()> {
    conductance_pocket(PocketLoad::Buffered, 0., 1)
}

#[test]
fn tiny_sampled_modulation_cannot_certify_a_negative_pocket() -> Result<()> {
    for workers in [1, 20] {
        for modulation in [1e-7, 1e-3] {
            conductance_pocket(PocketLoad::None, modulation, workers)?;
        }
    }
    Ok(())
}

#[test]
fn dc_diode_bias_rail_has_stationary_noise_beside_a_pumped_load() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [supply, bias, pump, load] = ["supply", "bias", "pump", "load"].map(|name| b.node(name));
    b.voltage(supply, GROUND, Source::Dc(0.5));
    b.resistor(supply, bias, 1000.);
    b.diode(bias, GROUND, 1e-12, 0.025);
    b.capacitor(bias, GROUND, 1e-10);
    b.voltage(pump, GROUND, tone(0., 1., 90.)?);
    b.device(Box::new(Mixer([pump, load, load])));
    b.resistor(load, GROUND, 0.25);
    b.capacitor(load, GROUND, T);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 1)?;
    assert!(orbit.harmonics[1..]
        .iter()
        .all(|h| h[bias.0] == Z::default()));
    let hz = F0 / 4.;
    let point = c.hb_pnoise(&orbit, hz, bias, |_, _| {
        Ok(vec![NoiseSource::between(
            bias,
            GROUND,
            NoiseSpectrum::White(1.),
        )])
    })?;
    let g = 1e-3 + 1e-12 / 0.025 * (orbit.harmonics[0][bias.0].re / 0.025).exp();
    close(
        point.output_psd,
        1. / (g * g + (TAU * hz * 1e-10).powi(2)),
        1e-7,
    );
    Ok(())
}

enum PocketLoad {
    None,
    Algebraic,
    Buffered,
}

fn conductance_pocket(load: PocketLoad, modulation: f64, workers: usize) -> Result<()> {
    // Along the exact orbit u=0, the probe obeys T du/dt = -g(p) u,
    // p = cos(2πt/T). Center the pocket halfway between 130-point samples:
    // both starting grids and the first refinement see only the positive shunt.
    struct Pocket([Node; 2], f64);
    impl DeviceEval for Pocket {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn noise_capability(&self) -> crate::NoiseCapability {
            crate::NoiseCapability::WhiteOnly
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
            let width = 1e-4;
            let z = (p.x[0] + (PI / 130.).cos()) / width;
            s.f[1] = self.1 * p.x[0] * p.x[1];
            s.jf[2] = self.1 * p.x[1];
            s.jf[3] = self.1 * p.x[0];
            if z.abs() < 1. {
                let bump = 1. - z * z;
                let g = -0.2 * bump.powi(3);
                s.f[1] += g * p.x[1];
                s.jf[2] += 1.2 * z * bump.powi(2) * p.x[1] / width;
                s.jf[3] += g;
            }
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let p = b.node("pump");
    let u = b.node("probe");
    b.voltage(p, GROUND, tone(0., 1., 90.)?);
    b.capacitor(u, GROUND, T);
    // On |z| < 1/2 the negative shunt exceeds 0.08 S in magnitude
    // for more than 0.001 of a period, outweighing this 1e-5 S shunt.
    b.resistor(u, GROUND, 1e5);
    b.device(Box::new(Pocket([p, u], modulation)));
    if !matches!(load, PocketLoad::None) {
        // Both loads share the pump. The buffer also senses u, but neither
        // load feeds back into the probe equation or changes its exponent.
        let v = b.node("downstream");
        if matches!(load, PocketLoad::Buffered) {
            b.vccs(v, GROUND, u, GROUND, 1.);
            b.capacitor(v, GROUND, T);
        }
        b.resistor(v, GROUND, 0.25);
        b.device(Box::new(Mixer([p, v, v])));
    }
    let c = b.build()?;
    let orbit = noise_orbit(&c, F0, 1)?;
    c.set_osdi_workers(workers);
    let err = c
        .hb_pnoise(&orbit, F0 / 4., u, |_, _| {
            panic!("certified decay despite a negative period-average conductance")
        })
        .unwrap_err();
    let msg = err.to_string();
    assert!(
        msg.contains("Floquet") && (msg.contains("stable orbit") || msg.contains("undecidable")),
        "{msg}"
    );
    Ok(())
}

#[test]
fn unstable_negative_conductance_has_no_stationary_psd() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, 1.);
    // B1 out 0 I=-2*v(out). The homogeneous equation is dv/dt = v.
    b.vccs(out, GROUND, out, GROUND, -2.);
    b.current(
        GROUND,
        out,
        Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0., 1., 1.],
            1. / 1024.,
            1.,
        )?),
    );
    let c = b.build()?;
    let orbit = noise_orbit(&c, 1., 1)?;
    // A caller can pass a spectrum constructed outside the public solver.
    for err in [
        c.hb_pac(&orbit, 0.1, &[Z::new(1., 0.)]).unwrap_err(),
        c.hb_pxf(&orbit, 0.1, (out, GROUND)).unwrap_err(),
    ] {
        assert!(err.to_string().contains("unstable orbit"), "{err}");
    }
    let err = c
        .hb_pnoise(&orbit, 0.1, out, |_, _| {
            panic!("unstable orbit reached noise integration")
        })
        .unwrap_err();
    assert!(err.to_string().contains("stable orbit"), "{err}");
    Ok(())
}

#[test]
fn flicker_descriptor_with_zero_sampled_power_rejected_before_integration() -> Result<()> {
    struct NarrowFlicker([Node; 1], crate::NoiseCapability);
    impl DeviceEval for NarrowFlicker {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn evaluate(&self, _: &EvalPoint<'_>, _: &mut LocalStamp) -> EvalFlags {
            EvalFlags::default()
        }
        fn noise_capability(&self) -> crate::NoiseCapability {
            self.1
        }
        fn flicker_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, crate::PowerLaw)>> {
            panic!("evaluated power despite a static declaration")
        }
    }
    for (capability, message) in [
        (crate::NoiseCapability::Colored, "declared 1/f"),
        (
            crate::NoiseCapability::Unknown,
            "unknown device noise capability",
        ),
    ] {
        let mut b = CircuitBuilder::new();
        let p = b.node("pump");
        b.voltage(p, GROUND, tone(0., 1., 90.)?);
        b.device(Box::new(NarrowFlicker([p], capability)));
        let c = b.build()?;
        let orbit = c.harmonic_balance(F0, 1)?;
        let err = c
            .hb_pnoise(&orbit, F0 / 3., p, |_, _| panic!("evaluated white noise"))
            .unwrap_err();
        assert!(err.to_string().contains(message), "{err}");
        let err = c.hb_auto_pnoise(&orbit).unwrap_err();
        assert!(err.to_string().contains(message), "{err}");
    }
    Ok(())
}

#[test]
fn unresolved_lossless_oscillation_has_no_stationary_psd() -> Result<()> {
    // Backward Euler alone numerically damps these unit-modulus multipliers.
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.capacitor(out, GROUND, 1.);
    b.inductor(out, GROUND, 1. / (5.25 * TAU).powi(2));
    b.current(
        GROUND,
        out,
        Source::Analytic(AnalyticWaveform::parse(
            "sin",
            &[0., 1., 1.],
            1. / 1024.,
            1.,
        )?),
    );
    let c = b.build()?;
    assert!(c.harmonic_balance(1., 1).is_err());
    let orbit = noise_orbit(&c, 1., 1)?;
    let err = c
        .hb_pnoise(&orbit, 0.1, out, |_, _| Ok(vec![]))
        .unwrap_err();
    assert!(err.to_string().contains("Floquet"), "{err}");
    Ok(())
}

#[test]
fn cascade_of_matched_lines_has_stationary_thermal_noise() -> Result<()> {
    use crate::{
        passive::{PassiveModel, RlgcLine},
        Tline,
    };
    let mut b = CircuitBuilder::new();
    let [input, mid, out] = ["in", "mid", "out"].map(|name| b.node(name));
    let z0 = 50.;
    let line = RlgcLine::single(1., 10., 250e-9, 0.004, 100e-12);
    let model = PassiveModel::from_rlgc_frequency(&line, z0, None)?;
    b.passive_nport(&[(input, GROUND, z0), (mid, GROUND, z0)], model.into())?;
    b.tline(Tline {
        p1: mid,
        n1: GROUND,
        p2: out,
        n2: GROUND,
        z0,
        td: 1e-9,
    })?;
    b.resistor(input, GROUND, z0);
    b.resistor(out, GROUND, z0);
    b.current(GROUND, input, tone(0., 1e-3, 0.)?);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 2)?;
    let psd = c.hb_pnoise(&orbit, F0 / 3., out, |_, _| Ok(vec![]))?;
    // Only the lossy line contributes. The matched delay preserves its power.
    close(
        psd.output_psd,
        KB * TEMP * z0 * (1. - (-0.4_f64).exp()),
        1e-10,
    );
    Ok(())
}

#[test]
fn growing_delayed_reflections_have_no_stationary_noise() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let z = b.node("z");
    let z0 = 50.;
    b.tline(crate::Tline {
        p1: a,
        n1: GROUND,
        p2: z,
        n2: GROUND,
        z0,
        td: T / 8.,
    })?;
    // The negative conductance gives reflection +3. The passive load
    // reflects +1/2, so the wave grows by 3/2 on each round trip.
    b.vccs(a, GROUND, a, GROUND, -0.5 / z0);
    b.resistor(z, GROUND, 3. * z0);
    b.current(GROUND, a, tone(0., 1e-3, 0.)?);
    let c = b.build()?;
    assert!(c.harmonic_balance(F0, 2).is_err());
    let orbit = noise_orbit(&c, F0, 2)?;
    let err = c
        .hb_pnoise(&orbit, F0 / 3., z, |_, _| {
            panic!("integrated unstable noise")
        })
        .unwrap_err();
    assert!(err.to_string().contains("wave feedback"), "{err}");
    Ok(())
}

#[test]
fn white_noise_common_grid_multiple_is_unresolved() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    let orbit = c.harmonic_balance(F0, 1)?;
    let err = c
        .hb_pnoise(&orbit, F0 / 3., out, |t, _| {
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(1. + 0.9 * (TAU * 1056. * t / T).cos()),
            )])
        })
        .unwrap_err();
    assert!(err.to_string().contains("unresolved HB PNoise"), "{err}");
    Ok(())
}

#[test]
fn lightly_growing_lc_poles_have_no_stationary_psd() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.capacitor(out, GROUND, 1.);
    b.inductor(out, GROUND, 1. / (3.5_f64.powi(2) + 0.0005_f64.powi(2)));
    b.vccs(out, GROUND, out, GROUND, -0.001);
    let drive = AnalyticWaveform::parse("sin", &[0., 1., 1.], 1. / 1024., 1.)?;
    b.current(GROUND, out, Source::Analytic(drive));
    let c = b.build()?;
    let orbit = noise_orbit(&c, 1., 8)?;
    for hz in [0.1, 0.2] {
        let err = c
            .hb_pnoise(&orbit, hz, out, |_, _| panic!("integrated unstable noise"))
            .unwrap_err();
        assert!(err.to_string().contains("continuous-time poles"), "{err}");
    }
    Ok(())
}

#[test]
fn pumped_shunt_with_linear_rc_filter_or_lc_tank_has_stationary_noise() -> Result<()> {
    for tank in [false, true] {
        let mut b = CircuitBuilder::new();
        let pump = b.node("pump");
        let out = b.node("out");
        b.voltage(pump, GROUND, tone(0., 1., 90.)?);
        b.device(Box::new(Mixer([pump, out, out])));
        b.resistor(out, GROUND, 0.25);
        // A weakly modulated transfer into the adjacent linear charge/flux
        // row shrinks quadratically with the Floquet mesh spacing.
        b.capacitor(out, GROUND, 16. * T);
        if tank {
            b.inductor(out, GROUND, 4. * T);
        } else {
            let filter = b.node("filter");
            b.resistor(out, filter, 5e4);
            b.resistor(filter, GROUND, 1.);
            b.capacitor(filter, GROUND, T);
        }
        let c = b.build()?;
        let orbit = c.harmonic_balance(F0, 1)?;
        let point = c.hb_pnoise(&orbit, F0 / 4., out, |_, _| {
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(1.),
            )])
        })?;
        assert!(point.output_psd.is_finite() && point.output_psd > 0.);
    }
    Ok(())
}

#[test]
fn tank_noise_depends_on_decay_over_the_whole_period() -> Result<()> {
    use crate::circuit::HbInputDiagnostic;
    let run = |workers, k, loss| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [p, a] = ["p", "a"].map(|s| b.node(s));
        // Cancel the mixer's constant term, leaving a 2 mS sinusoidal
        // shunt in parallel with the 1 mS loss. The pair has |mu|=exp(-0.5).
        let pump = AnalyticWaveform::parse("sin", &[0., 2e-3 / B, 1e6], 5e-9, 1e-6)?;
        b.voltage(p, GROUND, Source::Analytic(pump));
        b.device(Box::new(Mixer([p, a, a])));
        b.vccs(a, GROUND, a, GROUND, 1. + loss - 1e-3);
        b.resistor(a, GROUND, 1e3);
        b.capacitor(a, GROUND, 1e-9);
        b.inductor(a, GROUND, 5e-6);
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let orbit = noise_orbit(&c, 1e6, k)?;
        let point = c.hb_pnoise(&orbit, 1e5, a, |_, _| {
            assert!(loss > 0.);
            Ok(vec![NoiseSource::between(
                a,
                GROUND,
                NoiseSpectrum::White(4. * KB * TEMP / 1e3),
            )])
        })?;
        // Independent admittance solve with 4kT/R on bands -1..1 and -20..20.
        let reference = if k == 1 {
            1.6475699884e-22
        } else {
            1.6482548465e-22
        };
        close(point.output_psd, reference, 1e-8);
        Ok([point.output_psd, point.half_band_psd].map(f64::to_bits))
    };
    for k in [1, 9, 31] {
        assert_eq!(run(1, k, 1e-3)?, run(4, k, 1e-3)?);
    }
    for loss in [0., -1e-3] {
        let err = run(1, 9, loss).unwrap_err();
        assert_eq!(err, run(4, 9, loss).unwrap_err());
        assert!(err.to_string().contains("Floquet"), "{err}");
        assert_eq!(
            HbInputDiagnostic::from_error(&err),
            (loss == 0.).then_some(HbInputDiagnostic::StabilityUndecidable),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn modulated_power_law_mixer_cross_spectrum() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [pump, input, out] = ["pump", "in", "out"].map(|s| b.node(s));
    b.voltage(pump, GROUND, tone(0., 1., 90.)?);
    b.resistor(input, GROUND, 1.);
    b.resistor(out, GROUND, 1.);
    b.device(Box::new(Mixer([pump, input, out])));
    let c = b.build()?;
    let hz = 0.3 * F0;
    let a = 0.8;
    let noise = |t: f64, _: &[f64]| {
        let amplitude = 1. - a * (TAU * F0 * t).sin();
        Ok(vec![NoiseSource::between(
            input,
            GROUND,
            NoiseSpectrum::PowerLaw(PowerLaw {
                pwr: amplitude * amplitude,
                exp: 1.,
            }),
        )])
    };
    // Input envelope 1-a sin(theta). Output multiplies that by 1+B cos(theta),
    // so +/-2 also contribute even though the mixer only needs K=1.
    let density = |r: f64| (hz + r * F0).abs().recip();
    let sum = density(-1.) + density(1.);
    let s_in = density(0.) + (a / 2_f64).powi(2) * sum;
    let s_out = s_in + (B / 2.).powi(2) * sum + (a * B / 4.).powi(2) * (density(-2.) + density(2.));
    let im = a * B / 4. * (density(1.) - density(-1.));
    let solve = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(F0, 1)?;
        let point = c.hb_pnoise_cross(&orbit, hz, (out, GROUND), (input, GROUND), noise)?;
        let s = point.output_psd;
        close(s[0][0].re, s_out, 1e-12);
        close(s[1][1].re, s_in, 1e-12);
        close(s[0][1].re, s_in, 1e-12);
        close(s[0][1].im, im, 1e-12);
        assert_eq!(s[1][0], s[0][1].conj());
        close(point.half_band_psd[0][0].re, s_in, 1e-12);
        let diff = c.hb_pnoise(&orbit, hz, (out, input), noise)?;
        close(diff.output_psd, s_out - s_in, 1e-12);
        Ok([s, point.half_band_psd]
            .map(|m| m.map(|row| row.map(|z| [z.re.to_bits(), z.im.to_bits()]))))
    };
    assert_eq!(solve(1)?, solve(20)?);

    // Drain transfer 1+B cos, quadrature gate envelope 1-a sin.
    // At r=±1 the gate terms interfere with B/2 with opposite Fourier signs.
    let pair = |t: f64, _: &[f64]| {
        Ok(vec![NoiseSource {
            rows: vec![],
            spectrum: NoiseSpectrum::DrainGate(zams_osdi::DrainGate {
                drain: input.0 as u32,
                gate: out.0 as u32,
                source: zams_osdi::abi::GROUND,
                drain_amplitude: 1.,
                gate_amplitude: 1. - a * (TAU * F0 * t).sin(),
                tau: T / TAU,
            }),
        }])
    };
    let pole = |x: f64| x / (1. + x * x).sqrt();
    let expected =
        1. + pole(0.3).powi(2) + ((B + a * pole(1.3)).powi(2) + (B - a * pole(-0.7)).powi(2)) / 4.;
    let hb = c.hb_pnoise(&c.harmonic_balance(F0, 1)?, hz, out, pair)?;
    close(hb.output_psd, expected, 1e-12);
    let shot = shoot_noise(c, 1, 128.)?;
    close(
        shot.pnoise(hz, out, NoiseReadout::TimeAverage, pair)?,
        expected,
        1e-3,
    );
    Ok(())
}

#[test]
fn signed_power_law_rejects_equal_power_aliases() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    let hz = 0.3 * F0;
    let solve = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(F0, 1)?;
        assert_eq!(orbit.pnoise_sample_count(), 32);
        let modulated = |orbit: &HarmonicBalance, h: f64| {
            c.hb_pnoise(orbit, hz, out, |t, _| {
                Ok(vec![NoiseSource {
                    rows: vec![(out, (h * TAU * F0 * t).cos())],
                    spectrum: NoiseSpectrum::PowerLaw(PowerLaw { pwr: 1., exp: 1. }),
                }])
            })
        };
        // 65 = 2*32 + 1 = 2*33 - 1. Both grids put 1/4 power in each
        // of the ±1 bins, just like the resolved fundamental.
        let err = modulated(&orbit, 65.).unwrap_err();
        assert!(err.to_string().contains("unresolved HB PNoise"), "{err}");

        // Resolve the same signed modulation on a larger grid. Folding it
        // at ±1 instead of ±65 would overstate the PSD by about 71.43x.
        let fine = c.harmonic_balance(F0, 16)?;
        let mut bits = Vec::new();
        for (grid, h) in [(&orbit, 1.), (&fine, 65.)] {
            let pt = modulated(grid, h)?;
            let expected = 0.25 * ((h * F0 - hz).recip() + (h * F0 + hz).recip());
            close(pt.output_psd, expected, 1e-12);
            close(pt.half_band_psd, expected, 1e-12);
            bits.push([pt.output_psd.to_bits(), pt.half_band_psd.to_bits()]);
        }
        Ok(bits)
    };
    assert_eq!(solve(1)?, solve(20)?);
    Ok(())
}

#[test]
fn power_law_rejects_dc_inconsistent_and_aliased_modulation() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 1)?;
    let check = |hz, law: &dyn Fn(f64) -> PowerLaw| {
        c.hb_pnoise(&hb, hz, out, |t, _| {
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::PowerLaw(law(t)),
            )])
        })
        .unwrap_err()
        .to_string()
    };
    for hz in [0., F0] {
        assert!(check(hz, &|_| PowerLaw { pwr: 0., exp: 1. }).contains("singular"));
    }
    assert!(check(F0 / 3., &|t| PowerLaw {
        pwr: 1.,
        exp: 1. + t / T
    })
    .contains("inconsistent"));
    let m = hb.pnoise_sample_count() as f64;
    assert!(check(F0 / 3., &|t| PowerLaw {
        pwr: 1. + 0.9 * (TAU * m * t / T).cos(),
        exp: 1.
    })
    .contains("unresolved"));
    Ok(())
}

fn shoot_noise(c: Circuit, workers: usize, steps: f64) -> Result<ForcedOrbit> {
    let sim = Simulator::new(
        c,
        Config {
            osdi_workers: workers,
            initial_step: T / steps,
            max_step: T / steps,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    ForcedOrbit::shoot(
        &sim,
        Shooting {
            period: T,
            max_newton: 8,
            atol: 1e-12,
            rtol: 1e-10,
        },
    )
}

#[test]
fn negative_source_psd_cannot_hide_under_a_positive_pnoise_floor() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 1)?;
    let mesh = shoot_noise(c.clone(), 1, 32.)?;
    for flicker in [false, true] {
        let sources = |t: f64, _: &[f64]| {
            let pwr = if t > T / 2. { -1e-20 } else { 1e-20 };
            let spectrum = if flicker {
                NoiseSpectrum::PowerLaw(PowerLaw { pwr, exp: 1. })
            } else {
                NoiseSpectrum::White(pwr)
            };
            Ok(vec![
                NoiseSource::between(out, GROUND, NoiseSpectrum::White(1e-12)),
                NoiseSource::between(out, GROUND, spectrum),
            ])
        };
        let hz = F0 / 4.;
        let reason = if flicker {
            "1/f power-law density"
        } else {
            "white noise density"
        };
        for err in [
            c.hb_pnoise(&hb, hz, out, sources).unwrap_err(),
            mesh.pnoise(hz, out, NoiseReadout::TimeAverage, sources)
                .unwrap_err(),
        ] {
            assert!(err.to_string().contains(reason), "{err}");
        }
    }
    Ok(())
}

#[test]
fn sampled_white_noise_detects_singular_signed_capacitance() -> Result<()> {
    for caps in ["Ca a 0 1p\nCn a 0 -1p", "Cab a b -1p\nCa a 0 2p\nCb b 0 2p"] {
        let circuit = crate::parse_netlist(&format!("Ra a 0 1k\nRb b 0 1k\n{caps}"))?;
        let a = circuit.node("a").unwrap();
        let orbit = shoot_noise(circuit, 1, 32.)?;
        // A current at a excites the zero-capacitance mode in both circuits.
        let err = orbit
            .pnoise(0.25 * F0, a, NoiseReadout::Sampled, |_, _| {
                Ok(vec![NoiseSource::between(
                    a,
                    GROUND,
                    NoiseSpectrum::White(1.),
                )])
            })
            .unwrap_err();
        assert!(
            err.to_string().contains("nonzero high-frequency transfer"),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn sampled_drain_gate_checks_each_white_quadrature() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    let filtered = b.node("filtered");
    b.resistor(out, GROUND, 1.);
    b.resistor(filtered, GROUND, 1.);
    b.capacitor(filtered, GROUND, T);
    let orbit = shoot_noise(b.build()?, 1, 32.)?;
    let sample = |probe, drain_amplitude, gate_amplitude, tau| {
        orbit.pnoise(0.25 * F0, probe, NoiseReadout::Sampled, |_, _| {
            Ok(vec![NoiseSource {
                rows: vec![],
                spectrum: NoiseSpectrum::DrainGate(zams_osdi::DrainGate {
                    drain: out.0 as u32,
                    gate: out.0 as u32,
                    source: zams_osdi::abi::GROUND,
                    drain_amplitude,
                    gate_amplitude,
                    tau,
                }),
            }])
        })
    };
    for (drain, gate) in [(1., 0.), (0., 1.), (1., 1.)] {
        let err = sample(out, drain, gate, T).unwrap_err();
        assert!(err.to_string().contains("unbounded"), "{err}");
    }
    assert_eq!(sample(out, 0., 1., 0.)?, 0.);
    assert_eq!(sample(filtered, 1., 1., T)?, 0.);
    Ok(())
}

#[test]
fn reactive_shooting_white_noise_weights_a_clipped_mesh_above_64_rows() -> Result<()> {
    // A bank of independent RC filters should give the same answer as a
    // single one, even above the dimension limit used for periodic stability.
    let mut b = CircuitBuilder::new();
    let mut out = GROUND;
    for i in 0..65 {
        out = b.node(&format!("out{i}"));
        b.resistor(out, GROUND, 1.);
        b.capacitor(out, GROUND, 100. * T);
    }
    let circuit = b.build()?;
    let hz = 0.375 * F0;
    let run = |workers| {
        let orbit = shoot_noise(circuit.clone(), workers, 16.125)?;
        orbit.pnoise(hz, out, NoiseReadout::TimeAverage, |t, _| {
            // TR-BDF2 integrates a linear density exactly on each interval.
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(1. + t / T),
            )])
        })
    };
    let psd = run(1)?;
    close(psd, 1.5 / (1. + (TAU * hz * 100. * T).powi(2)), 1e-11);
    assert_eq!(psd.to_bits(), run(20)?.to_bits());
    Ok(())
}

#[test]
fn reactive_shooting_flicker_separates_stationary_and_modulated_power() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, 100. * T);
    let circuit = b.build()?;
    let run = |workers, steps, hz, modulation| {
        let orbit = shoot_noise(circuit.clone(), workers, steps)?;
        orbit.pnoise(hz, out, NoiseReadout::TimeAverage, |t, _| {
            let amplitude = 1. + modulation * (TAU * F0 * t).cos();
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::Flicker(PowerLaw {
                    pwr: amplitude * amplitude,
                    exp: 1.,
                }),
            )])
        })
    };
    // A clipped interval must not leak the constant term into the nearly
    // singular lower sideband. A real modulation gives two sidebands.
    for (steps, hz, m) in [(32.125, 0.999999 * F0, 0.), (32., 0.75 * F0, 0.5)] {
        let input = 1. / hz + 0.25 * m * m * (1. / (F0 - hz) + 1. / (F0 + hz));
        let expected = input / (1. + (TAU * hz * 100. * T).powi(2));
        let psd = run(1, steps, hz, m)?;
        close(psd, expected, 1e-11);
        assert_eq!(psd.to_bits(), run(20, steps, hz, m)?.to_bits());
    }
    assert!(run(1, 32.125, F0, 0.)
        .unwrap_err()
        .to_string()
        .contains("singular"));
    Ok(())
}

#[test]
fn shooting_flicker_mixer_matches_hb_on_short_last_step() -> Result<()> {
    let solve = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [pump, input, out] = ["pump", "in", "out"].map(|s| b.node(s));
        b.voltage(pump, GROUND, tone(0., 1., 90.)?);
        b.resistor(input, GROUND, 1.);
        b.capacitor(input, GROUND, T / 3.);
        b.resistor(out, GROUND, 1.);
        b.device(Box::new(Mixer([pump, input, out])));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(F0, 4)?;
        let orbit = shoot_noise(c.clone(), workers, 256.375)?;
        let noise = |t: f64, x: &[f64]| {
            let pwr = (1. - 0.8 * (TAU * F0 * t).sin()).powi(2);
            Ok(vec![
                NoiseSource {
                    rows: vec![(input, 1.), (out, -0.25 * x[pump.0])],
                    spectrum: NoiseSpectrum::Flicker(PowerLaw { pwr, exp: 1.2 }),
                },
                NoiseSource::between(out, GROUND, NoiseSpectrum::White(1e-11)),
            ])
        };
        let mut bits = Vec::new();
        for hz in [0.3 * F0, 1.03 * F0] {
            let reference = c.hb_pnoise(&hb, hz, out, noise)?.output_psd;
            let actual = orbit.pnoise(hz, out, NoiseReadout::TimeAverage, noise)?;
            close(actual, reference, 1e-3);
            bits.push(actual.to_bits());
        }
        Ok(bits)
    };
    assert_eq!(solve(1)?, solve(20)?);
    Ok(())
}

#[test]
fn sampled_flicker_matches_signed_rc_alias_sum() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, T / 2.);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 2)?;
    let noise = |_: f64, _: &[f64]| {
        Ok(vec![NoiseSource::between(
            out,
            GROUND,
            NoiseSpectrum::Flicker(PowerLaw { pwr: 1., exp: 1. }),
        )])
    };
    for hz in [0.25 * F0, 0.5 * F0] {
        let mut reference = 0.;
        for k in -20..20 {
            let f = (hz + f64::from(k) * F0).abs();
            reference += c.hb_pnoise(&hb, f, out, noise)?.output_psd;
        }
        let solve = |workers| {
            shoot_noise(c.clone(), workers, 256.375)?.pnoise(hz, out, NoiseReadout::Sampled, noise)
        };
        let actual = solve(1)?;
        close(actual, reference, 1e-3);
        assert_eq!(actual.to_bits(), solve(20)?.to_bits());
    }
    Ok(())
}

#[test]
fn shooting_flicker_exact_tr_bdf2_on_unequal_intervals() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    let orbit = shoot_noise(b.build()?, 1, 5.25)?;
    let mesh: Vec<_> = orbit.samples().map(|(t, _)| t / T).collect();
    assert_eq!(mesh.len(), 7);
    let amplitude = |u: f64| 1. + 0.8 * (TAU * u).sin();
    // Pure algebraic transfer is one. Directly integrate each signed tone
    // with h times [1/(2√2), 1/(2√2), 1-1/√2], including the short tail.
    let mut reference = 0.;
    let w = 0.5 / 2_f64.sqrt();
    for k in -2..=2 {
        let mut gain = Z::default();
        let mut mean = 0.;
        let mut constant = Z::default();
        for pair in mesh.windows(2) {
            let h = pair[1] - pair[0];
            for (u, weight) in [(0., w), (crate::GAMMA, w), (1., 1. - 2. * w)] {
                let time = pair[0] + h * u;
                let basis = super::super::phase(TAU * f64::from(k) * time) * (h * weight);
                gain += basis * amplitude(time);
                mean += h * weight * amplitude(time);
                constant += basis;
            }
        }
        // The period mean contributes only to k=0. The clipped quadrature
        // of a constant by itself is nonzero even for the other bands.
        if k != 0 {
            gain -= constant * mean;
        }
        reference += gain.norm2() / ((0.25 + f64::from(k)) * F0).abs();
    }
    let solve = |hz, exp: &dyn Fn(f64) -> f64| {
        orbit.pnoise(hz, out, NoiseReadout::TimeAverage, |t, _| {
            Ok(vec![NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::Flicker(PowerLaw {
                    pwr: amplitude(t / T).powi(2),
                    exp: exp(t),
                }),
            )])
        })
    };
    close(solve(F0 / 4., &|_| 1.)?, reference, 1e-12);
    for hz in [0., F0] {
        assert!(solve(hz, &|_| 1.)
            .unwrap_err()
            .to_string()
            .contains("singular"));
    }
    assert!(solve(F0 / 4., &|t| t / T).is_err());
    assert!(solve(F0 / 4., &|_| f64::NAN).is_err());
    Ok(())
}

// The voltage multiplier only reads the two controls. Also exercise the
// conservative dense terminal stencil used by less specific adapters.
struct Product<const DENSE: bool>([Node; 4]);
impl<const DENSE: bool> DeviceEval for Product<DENSE> {
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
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
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        DENSE || row < 2 && col >= 2
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.f[0] = p.x[2] * p.x[3];
        s.f[1] = -s.f[0];
        s.jf[2] = p.x[3];
        s.jf[3] = p.x[2];
        s.jf[6] = -p.x[3];
        s.jf[7] = -p.x[2];
        EvalFlags::default()
    }
}

#[test]
fn ideal_voltage_multiplier_only_senses_upstream_rc() -> Result<()> {
    let run = |workers, unstable| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [lo, input, out] = ["lo", "in", "out"].map(|name| b.node(name));
        let r = 1000.;
        let cap = 2e-11;
        b.voltage(lo, GROUND, tone(0., 1., 90.)?);
        b.resistor(input, GROUND, r);
        b.capacitor(input, GROUND, cap);
        if unstable {
            b.vccs(input, GROUND, input, GROUND, -2. / r);
        }
        let branch = b.dependent_voltage("bmix", out, GROUND)?;
        b.device(Box::new(Product::<true>([GROUND, branch, input, lo])));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let orbit = noise_orbit(&c, F0, 2)?;
        let hz = 0.1 * F0;
        let point = c.hb_pnoise(&orbit, hz, out, |_, _| {
            assert!(!unstable);
            Ok(vec![NoiseSource::between(
                input,
                GROUND,
                NoiseSpectrum::White(4. * KB * TEMP / r),
            )])
        })?;
        let psd = |f: f64| 4. * KB * TEMP * r / (1. + (TAU * f * r * cap).powi(2));
        close(point.output_psd, 0.25 * (psd(hz - F0) + psd(hz + F0)), 1e-8);
        Ok(point.output_psd.to_bits())
    };
    assert_eq!(run(1, false)?, run(20, false)?);
    let err = run(1, true).unwrap_err();
    assert!(err.to_string().contains("stable orbit"), "{err}");
    Ok(())
}

// For s = jωRC the unloaded ladder has transfer 1 / D_n, where
// D_n = sum_{m=0}^n binomial(n+m, 2m) s^m. Form successive terms
// by their ratio so no circuit solve or large binomials enter the reference.
fn ladder_gain(n: usize, hz: f64) -> Z {
    let s = Z::new(0., TAU * hz * 10. * 10e-12);
    let one = Z::new(1., 0.);
    let (mut term, mut denominator) = (one, one);
    for m in 1..=n {
        let ratio = ((n + m) * (n + 1 - m)) as f64 / (2 * m * (2 * m - 1)) as f64;
        term = term * s * ratio;
        denominator += term;
    }
    one / denominator
}

fn check_driven_ladder(n: usize, mixer: bool) -> Result<()> {
    use super::super::pac::parity::bits;
    const FUND: f64 = 1e6;
    const OFFSET: f64 = 1e5;
    const K: usize = 9;
    let run = |workers| -> Result<_> {
        // Rebuild so every thread count must compute its own certificates.
        let mut b = CircuitBuilder::new();
        let wave = |dc, peak| AnalyticWaveform::parse("sin", &[dc, peak, FUND], 1e-9, 1e-6);
        let x0 = b.node("x0");
        let unit = Z::new(1., 0.);
        if mixer {
            let [lo, rf] = ["lo", "rf"].map(|name| b.node(name));
            b.voltage(lo, GROUND, Source::Analytic(wave(0., 1.)?));
            b.named_voltage("vin", rf, GROUND, Source::Dc(0.1), unit)?;
            let branch = b.dependent_voltage("bmix", x0, GROUND)?;
            b.device(Box::new(Product::<false>([GROUND, branch, rf, lo])));
        } else {
            b.named_voltage("vin", x0, GROUND, Source::Analytic(wave(0.5, 0.1)?), unit)?;
        }
        let mut out = x0;
        for i in 1..=n {
            let node = b.node(&format!("x{i}"));
            b.resistor(out, node, 10.);
            b.capacitor(node, GROUND, 10e-12);
            out = node;
        }
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let hb = c.harmonic_balance(FUND, K)?;
        let check = |actual: Z, expected: Z| {
            assert!(
                (actual - expected).abs() < 1e-12,
                "{n} sections, {workers} threads: {actual:?} vs {expected:?}"
            );
        };
        check(
            hb.harmonics[1][out.0] * 2.,
            Z::new(0., -0.1) * ladder_gain(n, FUND),
        );

        // Compare the same conversion in both directions. The positive
        // Fourier coefficient of the unit sine LO is -j/2.
        let band = usize::from(mixer);
        let hz = OFFSET + band as f64 * FUND;
        let gain = ladder_gain(n, hz) * if mixer { Z::new(0., -0.5) } else { unit };
        let pac = c.hb_pac(&hb, OFFSET, &c.ac_rhs(Some("vin"))?)?;
        let xf = c.hb_pxf(&hb, hz, (out, GROUND))?;
        check(pac[K + band][out.0], gain);
        check(xf.points[K - band].gains[0], gain);

        // A white current of density 1/R² at the first capacitor is
        // equivalent to unit voltage noise at the start of the ladder.
        let first = c.node("x1").unwrap();
        let noise = c.hb_pnoise(&hb, OFFSET, out, |_, _| {
            Ok(vec![NoiseSource::between(
                first,
                GROUND,
                NoiseSpectrum::White(0.01),
            )])
        })?;
        let mut words = Vec::new();
        words.extend(hb.harmonics.into_iter().flatten().flat_map(bits));
        words.extend(pac.into_iter().flatten().flat_map(bits));
        for point in xf.points {
            words.push(point.frequency_hz.to_bits());
            words.extend(point.gains.into_iter().flat_map(bits));
        }
        for psd in [noise.output_psd, noise.half_band_psd] {
            close(psd, ladder_gain(n, OFFSET).norm2(), 1e-11);
            words.push(psd.to_bits());
        }
        Ok(words)
    };
    let serial = run(1)?;
    for workers in [4, 8] {
        let parallel = run(workers)?;
        assert_eq!(serial.len(), parallel.len());
        for (i, (a, b)) in serial.iter().zip(&parallel).enumerate() {
            assert_eq!(a, b, "{n} sections, {workers} threads, word {i}");
        }
    }
    Ok(())
}

#[test]
fn driven_rc_ladders_replay_across_floquet_order_limits() -> Result<()> {
    for n in [64, 65, 100, 128, 256, 257] {
        check_driven_ladder(n, false)?;
    }
    Ok(())
}

#[test]
fn driven_mixer_ladder_replays_all_sidebands_and_noise() -> Result<()> {
    check_driven_ladder(100, true)
}

// Scalar row from the original adjoint synthesis. The two signed bands
// are independent, including on the shifted verification grid.
fn scalar_envelope_row(
    lambda: &[Z],
    dim: usize,
    row: usize,
    m: usize,
    limit: usize,
    offset: f64,
) -> Vec<Z> {
    let k = (lambda.len() / dim) / 2;
    let mut bins = vec![Z::default(); m];
    for j in k - limit..=k + limit {
        bins[(j + m - k) % m] =
            lambda[j * dim + row] * super::super::phase((j as f64 - k as f64) * offset);
    }
    fft(&mut bins, true);
    bins
}

#[test]
fn blocked_noise_envelopes_four_way_zero_ulp() -> Result<()> {
    use super::super::pac::parity::{bits, four_way};
    let dim = 263;
    let k = 3;
    let lambda: Vec<_> = (0..(2 * k + 1) * dim)
        .map(|i| {
            if i % dim % 3 == 1 {
                Z::new(-0., 0.)
            } else {
                Z::new(i as f64 / 13., (7. - i as f64) / 19.)
            }
        })
        .collect();
    four_way(|workers, baseline| {
        let mut grid = GridTransform::new(workers);
        let mut words = Vec::new();
        for (m, shift) in [(32, 0.), (33, FRAC_1_SQRT_2)] {
            let offset = TAU * shift / m as f64;
            for limit in [k, k / 2] {
                let samples = if baseline {
                    (0..dim)
                        .flat_map(|row| scalar_envelope_row(&lambda, dim, row, m, limit, offset))
                        .collect()
                } else {
                    envelope(&mut grid, &lambda, dim, m, limit, offset)?
                };
                words.extend(samples.into_iter().flat_map(bits));
            }
        }
        Ok(words)
    })
}

#[test]
fn noise_transfers_and_cross_psd_four_way_zero_ulp() -> Result<()> {
    use super::super::pac::parity::{bits, four_way, reference};
    four_way(|workers, baseline| {
        let mut b = CircuitBuilder::new();
        let [pump, input, out] = ["pump", "in", "out"].map(|s| b.node(s));
        b.voltage(pump, GROUND, tone(0., 1., 113.)?);
        b.named_current("noise", GROUND, input, Source::Dc(0.), Z::default())?;
        b.resistor(input, GROUND, 1.);
        b.resistor(out, GROUND, 1.);
        b.device(Box::new(Mixer([pump, input, out])));
        let circuit = b.build()?;
        circuit.set_osdi_workers(workers);
        let orbit = circuit.harmonic_balance(F0, 1)?;
        let hz = 0.3 * F0;
        let probes = [(out, GROUND), (input, GROUND)];
        let m = orbit.pnoise_sample_count();
        let power = |t: f64| (1. - 0.8 * (TAU * F0 * t).sin()).powi(2);
        let mut words = vec![];
        let (points, matrices) = if baseline {
            let system = reference(&circuit, &orbit, hz)?;
            let selectors = probes
                .map(|p| circuit.output_selector(p))
                .into_iter()
                .collect::<Result<Vec<_>>>()?;
            let (_, drives) = circuit.xf_drives();
            let points = system.pxf(&selectors[0], &drives)?;
            let dim = selectors[0].len();
            let mut psds = Vec::new();
            // Scalar envelopes for the single injected input row. Keep both
            // signed sidebands independent and fold the two limits separately.
            for limit in [1, 0] {
                let mut bins = [Vec::new(), Vec::new()];
                for (trace, selector) in bins.iter_mut().zip(&selectors) {
                    let lambda = system.readout_adjoint(selector, &mut Default::default())?;
                    *trace = scalar_envelope_row(&lambda, dim, input.0, m, limit, 0.);
                    for (i, value) in trace.iter_mut().enumerate() {
                        let t = (i as f64 / m as f64) / F0;
                        *value = *value * power(t).sqrt();
                    }
                    fft(trace, false);
                }
                let mut band = Band::default();
                band.fold_modes(&bins, 1., hz, F0, 0., false)?;
                psds.push(band.total());
            }
            for (n, shift) in [(m, 0.), (m + 1, FRAC_1_SQRT_2)] {
                let shifted =
                    super::super::shifted_harmonics(&orbit.harmonics, TAU * shift / n as f64);
                for (i, bias) in super::super::synthesize(&shifted, n)
                    .into_iter()
                    .enumerate()
                {
                    words.push((((i as f64 + shift) / n as f64) / F0).to_bits());
                    words.extend(bias.into_iter().map(f64::to_bits));
                }
            }
            (points, [psds[0], psds[1]])
        } else {
            let xf = circuit.hb_noise_transfers(&orbit, hz, probes[0])?;
            let point = circuit.hb_pnoise_cross(&orbit, hz, probes[0], probes[1], |t, x| {
                words.push(t.to_bits());
                words.extend(x.iter().copied().map(f64::to_bits));
                Ok(vec![NoiseSource::between(
                    input,
                    GROUND,
                    NoiseSpectrum::PowerLaw(PowerLaw {
                        pwr: power(t),
                        exp: 1.,
                    }),
                )])
            })?;
            (xf.points, [point.output_psd, point.half_band_psd])
        };
        assert_ne!(matrices[0][0][1].im, 0.);
        for point in points {
            words.push(point.frequency_hz.to_bits());
            words.extend(point.gains.into_iter().flat_map(bits));
        }
        words.extend(matrices.into_iter().flatten().flatten().flat_map(bits));
        Ok(words)
    })
}

#[test]
fn capacitive_loop_meter_leaves_driven_noise_unchanged() -> Result<()> {
    let run = |workers, meter| -> Result<_> {
        let c = crate::parse_netlist(&format!(
            "Vin in 0 SIN(0 0.05 1G)
Rin in out 50
C1 out 0 5p
{meter}
D1 out 0 dmod
Vbias db 0 -2
Rd db out 1k
.model dmod D(IS=1e-16 CJO=2p)"
        ))?;
        c.set_osdi_workers(workers);
        let out = c.node("out").unwrap();
        let orbit = c.harmonic_balance(1e9, 9)?;
        Ok(c.hb_pnoise_devices(&orbit, 1e7, [(out, GROUND); 2])?
            .output_psd[0][0]
            .re)
    };
    let reference = run(1, "C2 out 0 5p")?;
    let meter = "Vmeter out cm 0\nC2 cm 0 5p";
    let psd = run(1, meter)?;
    close(psd, reference, 1e-10);
    assert_eq!(psd.to_bits(), run(20, meter)?.to_bits());
    Ok(())
}

#[test]
fn filtered_mixer_white_noise_cross_spectrum_includes_outer_band_correlation() -> Result<()> {
    let run = |workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let [pump, input, out] = ["pump", "in", "out"].map(|name| b.node(name));
        b.voltage(pump, GROUND, tone(0., 1., 127.)?);
        b.resistor(input, GROUND, 1.);
        b.resistor(out, GROUND, 1.);
        b.capacitor(out, GROUND, T / TAU);
        b.device(Box::new(Mixer([pump, input, out])));
        let c = b.build()?;
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(F0, 1)?;
        let mut bits = Vec::new();
        let s0 = 4. * KB * TEMP;
        for (a, d) in [(0., 0.), (0.4, -0.5), (-0.4, 0.5)] {
            for hz in [-0., F0 / 2., 2. * F0] {
                let pt =
                    c.hb_pnoise_cross(&orbit, hz, (out, GROUND), (input, GROUND), |_, x| {
                        let u = x[pump.0];
                        let density = s0 * (1. + a * u + d * (2. * u * u - 1.));
                        Ok(vec![NoiseSource::between(
                            input,
                            GROUND,
                            NoiseSpectrum::White(density),
                        )])
                    })?;
                // Average the density times g or g² for g = 1 + B cos(theta).
                // Only the +/-1 pair sees the second harmonic of the density.
                // The half band retains just the unit DC gain before filtering.
                let filter = Z::new(1., 0.) / Z::new(1., hz / F0);
                let mean = 1. + a * B / 2.;
                let square = 1. + a * B + B * B * (0.5 + d / 4.);
                for (matrix, gain, power) in
                    [(pt.output_psd, mean, square), (pt.half_band_psd, 1., 1.)]
                {
                    close(matrix[0][0].re, s0 * filter.norm2() * power, 1e-12);
                    close(matrix[1][1].re, s0, 1e-12);
                    assert!((matrix[0][1] - filter * (s0 * gain)).abs() < 1e-12 * s0);
                    assert_eq!(matrix[1][0].im.to_bits(), (-matrix[0][1].im).to_bits());
                    assert_eq!(matrix[1][0].re.to_bits(), matrix[0][1].re.to_bits());
                    for z in matrix.into_iter().flatten() {
                        bits.extend([z.re.to_bits(), z.im.to_bits()]);
                    }
                }
            }
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn mixer_cross_spectrum_obeys_coherence_bound_and_probe_reversal() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [lo, input, out] = ["lo", "input", "out"].map(|name| b.node(name));
    b.voltage(lo, GROUND, tone(0., 1., 123.)?);
    b.resistor(input, GROUND, 1.);
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, T / TAU);
    b.device(Box::new(Mixer([lo, input, out])));
    let c = b.build()?;
    let run = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let orbit = c.harmonic_balance(F0, 1)?;
        let mut bits = Vec::new();
        for ratio in [0.125, 0.75] {
            let read = |a, b| {
                c.hb_pnoise_cross(&orbit, ratio * F0, (a, GROUND), (b, GROUND), |_, _| {
                    Ok(vec![NoiseSource::between(
                        input,
                        GROUND,
                        NoiseSpectrum::White(1.),
                    )])
                })
            };
            let ab = read(input, out)?;
            let ba = read(out, input)?;
            // Only the center band is shared. Each converted sideband
            // contributes B²/4 extra input power at the output filter.
            let h = Z::new(1., 0.) / Z::new(1., ratio);
            for (s, rev, extra) in [
                (ab.output_psd, ba.output_psd, 0.5 * B * B),
                (ab.half_band_psd, ba.half_band_psd, 0.),
            ] {
                let [[a, cross], [lower, d]] = s;
                assert_eq!((a.im, d.im), (0., 0.));
                close(a.re, 1., 1e-12);
                close(d.re, h.norm2() * (1. + extra), 1e-12);
                assert!((cross - h.conj()).abs() < 1e-12);
                assert_eq!(lower, cross.conj());
                assert!((rev[0][1] - lower).abs() < 1e-12);
                assert!(cross.norm2() <= a.re * d.re * (1. + 32. * f64::EPSILON));
                for z in s.into_iter().flatten() {
                    bits.extend([z.re.to_bits(), z.im.to_bits()]);
                }
            }
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn coherent_weak_modes_preserve_the_rank_one_psd_bound() {
    // A quarter-cycle shift relates both probes for every independent
    // mode. Each weak power is below half an ulp of the strong mode.
    let mut covariance = Covariance::default();
    let mut add = |gain| covariance.add_mode([Z::new(gain, 0.), Z::new(0., gain)]);
    add(1.);
    for _ in 0..1024 {
        add(2_f64.powi(-27));
    }
    let [[a, cross], [lower, b]] = covariance.matrix();
    assert_eq!(lower, cross.conj());
    assert!(cross.norm2() <= a.re * b.re, "{a:?} {cross:?} {b:?}");
    let power = 1. + 2_f64.powi(-44);
    assert_eq!((a.re, b.re, cross.im), (power, power, -power));
}

#[test]
fn hb_and_shooting_preserve_scaled_flicker_at_tiny_offsets() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, T / TAU);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 1)?;
    let mesh = shoot_noise(c.clone(), 1, 32.)?;
    // At f=1e-155 the unit amplitude factor f^-2 overflows.
    // With a 1e-160 injection amplitude the PSD is still 1e300.
    let noise = |_: f64, _: &[f64]| {
        Ok(vec![NoiseSource {
            rows: vec![(out, 1e-160)],
            spectrum: NoiseSpectrum::PowerLaw(PowerLaw { pwr: 1., exp: 4. }),
        }])
    };
    let hz = 1e-155;
    close(c.hb_pnoise(&hb, hz, out, noise)?.output_psd, 1e300, 1e-12);
    close(
        mesh.pnoise(hz, out, NoiseReadout::TimeAverage, noise)?,
        1e300,
        1e-12,
    );
    for dc in [0., F0] {
        assert!(mesh
            .pnoise(dc, out, NoiseReadout::TimeAverage, noise)
            .is_err());
        assert!(c.hb_pnoise(&hb, dc, out, noise).is_err());
    }
    Ok(())
}

#[test]
fn shooting_and_hb_match_one_sided_white_and_signed_flicker_power() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let out = b.node("out");
    b.resistor(out, GROUND, 1.);
    b.capacitor(out, GROUND, T / TAU);
    b.current(GROUND, out, tone(0., 1., 0.)?);
    let c = b.build()?;
    let hb = c.harmonic_balance(F0, 2)?;
    let mesh = shoot_noise(c.clone(), 1, 32.)?;
    let current = 0.01;
    let pwr = 1e-13;
    let noise = |t: f64, _: &[f64]| {
        let m = (TAU * F0 * t).cos();
        Ok(vec![
            NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(crate::device::thermal_noise(TEMP, 1.)),
            ),
            NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::White(shot_noise(current * (1. + m))),
            ),
            NoiseSource {
                rows: vec![(out, 2. * m)],
                spectrum: NoiseSpectrum::Flicker(PowerLaw { pwr, exp: 1. }),
            },
        ])
    };
    // Mean junction current is I. The zero-mean 2 cos modulation puts
    // one unit of flicker amplitude in each of the two adjacent bands.
    for hz in [0.25 * F0, 1.25 * F0] {
        let white = 4. * KB * TEMP + 2. * 1.602176634e-19 * current;
        let folded = pwr / (hz - F0).abs() + pwr / (hz + F0);
        let expected = (white + folded) / (1. + (hz / F0).powi(2));
        close(
            c.hb_pnoise(&hb, hz, out, noise)?.output_psd,
            expected,
            1e-12,
        );
        close(
            mesh.pnoise(hz, out, NoiseReadout::TimeAverage, noise)?,
            expected,
            1e-12,
        );
    }
    Ok(())
}
