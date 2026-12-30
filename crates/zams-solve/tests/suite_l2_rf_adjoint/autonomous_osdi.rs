//! Free-running PSP103 oscillators with independent ngspice long-transient references.
#[allow(unused_imports)]
use crate::osdi_dir;

use std::{fmt::Write, fs, path::Path, process::Command};
use zams_solve::{
    floquet::{AutonomousOrbit, AutonomousShooting, Shooting},
    parse_spice_str, Config, Simulator,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

fn oscillator(root: &Path, lc: bool) -> String {
    let mut deck = format!(
        "PSP103 autonomous oscillator\n.include \"{}\"\n.option temp=27 reltol=1e-7 vntol=1e-9 abstol=1e-14\nVdd rail 0 1.2\nIk 0 x PWL(0 0 2p 0 3p 100u 15p 100u 16p 0)\n",
        root.join("oracle/models/ihp_sg13g2_lv_flat_tt.mod").display()
    );
    let gates: &[(&str, &str)] = if lc {
        // Differential tank with a cross-coupled CMOS pair and reverse-biased
        // junction varactors. Their common tuning rail sets the tank capacitance.
        deck.push_str("L1 x y 2n\nC1 x y 200f\nR1 x y 12k\nVtune tune 0 1.8\nDx x tune var\nDy y tune var\n.model var D(IS=1e-15 CJO=80f VJ=0.7 M=0.5)\n");
        &[("x", "y"), ("y", "x")]
    } else {
        &[("x", "z"), ("y", "x"), ("z", "y")]
    };
    let (wp, wn) = if lc { (8., 4.) } else { (1., 0.5) };
    for &(out, gate) in gates {
        writeln!(deck, "Np{out} {out} {gate} rail rail sg13g2_lv_pmos_psp w={wp}u l=0.13u nf=1 mult=1 as=3.4e-13 ad=3.4e-13 ps=2.68u pd=2.68u ngcon=2").unwrap();
        writeln!(deck, "Nn{out} {out} {gate} 0 0 sg13g2_lv_nmos_psp w={wn}u l=0.13u nf=1 mult=1 as=1.7e-13 ad=1.7e-13 ps=1.68u pd=1.68u ngcon=2\nC{out} {out} 0 10f").unwrap();
    }
    writeln!(
        deck,
        ".control\npre_osdi {}",
        root.join("osdi/psp103.osdi").display()
    )
    .unwrap();
    deck
}

fn seeded(spice: &zams_solve::SpiceDeck, lc: bool) -> Result<(Simulator, AutonomousShooting)> {
    seeded_after(spice, lc, 3e-9)
}

fn seeded_after(
    spice: &zams_solve::SpiceDeck,
    lc: bool,
    settle: f64,
) -> Result<(Simulator, AutonomousShooting)> {
    let circuit = unsafe { spice.build_circuit()? };
    let probe = circuit.node("x").unwrap();
    let mut sim = Simulator::new(
        circuit,
        Config {
            initial_step: 2e-12,
            max_step: 2e-12,
            adaptive: false,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let cross = 0.6;
    let mut hits = Vec::new();

    while hits.len() < 6 {
        assert!(
            sim.time < settle + 5e-9,
            "oscillator startup failed: {hits:?}"
        );
        let (s, _) = sim.step(settle + 5e-9)?;
        if (!lc || s.start > settle) && s.first[probe.0] < cross && s.last[probe.0] >= cross {
            hits.push(s.end);
        }
    }
    let cfg = AutonomousShooting {
        shooting: Shooting {
            period: 1.02 * (hits[5] - hits[4]),
            max_newton: 12,
            atol: 1e-9,
            rtol: 2e-7,
        },
        probe,
        v_cross: cross,
        min_swing: 0.25,
        intervals: 128,
        mesh_rtol: 1e-3,
    };
    Ok((sim, cfg))
}

fn gate(lc: bool) -> Result<()> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("OSDI oscillator gate skipped because the model bundle is unavailable");
        return Ok(());
    }
    let root = zams_api::clean_canonicalize(&root)?;
    let deck = oscillator(&root, lc);
    let spice = parse_spice_str(&format!("{deck}.endc\n.end\n"), None)?;
    let (mut sim, cfg) = seeded(&spice, lc)?;
    let probe = cfg.probe;
    let cross = cfg.v_cross;
    let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
    assert!(orbit.newton_iterations > 0 && orbit.closure_error <= 1.);
    sim.config.osdi_workers = 20;
    sim.circuit.set_osdi_workers(20);
    let parallel = AutonomousOrbit::shoot(&sim, cfg)?;
    assert_eq!(orbit.newton_iterations, parallel.newton_iterations);
    assert_eq!(orbit.period.to_bits(), parallel.period.to_bits());
    for ((_, a), (_, b)) in orbit.samples().zip(parallel.samples()) {
        assert!(a.iter().zip(b).all(|(x, y)| x.to_bits() == y.to_bits()));
    }
    assert_eq!(orbit.samples().count(), 2 * cfg.intervals + 1);
    assert_eq!(orbit.samples().next().unwrap().1[probe.0], cross);

    if lc {
        let err = orbit.phase_diffusion().unwrap_err();
        assert!(err.to_string().contains("1/f"), "{err}");
    }

    // Measure 16 periods after at least 32 cycles of autonomous settling,
    // with a separate integrator, sparse solver and much finer time mesh.
    let estimate = cfg.shooting.period / 1.02;
    let h = estimate / 1024.;
    let stop = 60. * estimate;
    let reference_deck = format!("{deck}set numdgt=16\nset measdgt=16\ntran {h:e} {stop:e} 0 {h:e}\nmeas tran span trig v(x) val=0.6 rise=33 targ v(x) val=0.6 rise=49\nprint span\nquit\n.endc\n.end\n");
    let name = if lc { "lc_vco" } else { "ring" };
    let path = Path::new(env!("CARGO_TARGET_TMPDIR"))
        .join(format!("autonomous-{name}-{}.sp", std::process::id()));
    fs::write(&path, reference_deck)?;
    let ng = Command::new(root.join("bin/ngspice"))
        .current_dir(env!("CARGO_TARGET_TMPDIR"))
        .arg("-b")
        .arg(&path)
        .env("TMPDIR", env!("CARGO_TARGET_TMPDIR"))
        .output()?;
    fs::remove_file(path)?;
    let log = String::from_utf8_lossy(&ng.stdout);
    let span = log
        .lines()
        .rev()
        .find_map(|line| line.strip_prefix("span = ")?.trim().parse::<f64>().ok())
        .ok_or_else(|| {
            format!(
                "missing ngspice measurement: {log}\n{}",
                String::from_utf8_lossy(&ng.stderr)
            )
        })?;
    assert!(ng.status.success());
    let reference = 16. / span;
    let relative_error = (1. / (orbit.period * reference) - 1.).abs();
    eprintln!("{name}: shooting {:.9e} Hz, long transient {reference:.9e} Hz, relative frequency error {relative_error:.3e}",1./orbit.period);
    assert!(relative_error < 0.001);
    Ok(())
}

#[test]
fn psp103_ring() -> Result<()> {
    gate(false)
}

#[test]
fn psp103_lc_vco() -> Result<()> {
    gate(true)
}

#[test]
fn psp103_white_phase_diffusion_mesh_convergence() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("OSDI diffusion gate skipped because the model bundle is unavailable");
        return Ok(());
    }
    let deck = oscillator(&zams_api::clean_canonicalize(&root)?, true);
    let mut spice = parse_spice_str(&format!("{deck}.endc\n.end\n"), None)?;
    // The flattened IHP geometry cards use the LW coefficients of the PSP
    // number/mobility fluctuation model. Leave all thermal noise active.
    for model in spice
        .models
        .values_mut()
        .filter(|m| m.model_type == "psp103va")
    {
        for (key, value) in &mut model.numeric {
            if matches!(
                key.as_str(),
                "nfalw" | "nfblw" | "nfclw" | "nfaedgelw" | "nfbedgelw" | "nfcedgelw"
            ) {
                *value = 0.;
            }
        }
    }
    let (sim, cfg) = seeded(&spice, true)?;
    let level = |intervals| -> Result<f64> {
        let orbit = AutonomousOrbit::shoot(&sim, AutonomousShooting { intervals, ..cfg })?;
        let noise = orbit.phase_diffusion()?;
        assert!(noise.c.is_finite() && noise.c > 0.);
        Ok(noise.l_dbc_per_hz(1e6)?)
    };
    let coarse = level(cfg.intervals)?;
    let fine = level(2 * cfg.intervals)?;
    eprintln!("PSP103 LC phase noise at 1 MHz, N {coarse:.6} dBc/Hz, 2N {fine:.6} dBc/Hz");
    assert!((coarse - fine).abs() <= 0.2, "{coarse} vs {fine}");
    Ok(())
}

#[test]
fn psp103_auto_hb_lc_against_shooting() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        eprintln!("OSDI oscillator gate skipped because the model bundle is unavailable");
        return Ok(());
    }
    // Loading the tank keeps transistor conduction smooth enough for K=31.
    // The shooting reference uses the identical load and a separate startup kick.
    let deck = oscillator(&zams_api::clean_canonicalize(&root)?, true)
        .replace("R1 x y 12k", "R1 x y 1500");
    let dc_deck = deck
        .lines()
        .filter(|line| !line.starts_with("Ik "))
        .collect::<Vec<_>>()
        .join("\n");
    let dc_spice = parse_spice_str(&format!("{dc_deck}\n.endc\n.end\n"), None)?;
    let circuit = unsafe { dc_spice.build_circuit()? };
    let cfg = zams_solve::AutoHb {
        probe: (circuit.node("x").unwrap(), circuit.node("y").unwrap()),
        frequency_band_hz: (2e9, 12e9),
        initial_amplitude: 0.02,
        harmonics: 31,
    };
    circuit.set_osdi_workers(1);
    let (hb, count) = circuit.harmonic_balance_auto_counted(cfg)?;
    let rejection = circuit.hb_auto_pnoise(&hb).unwrap_err();
    assert!(
        rejection.to_string().contains("declared 1/f"),
        "{rejection}"
    );
    // Flicker blocks a noise spectrum, while the deterministic PPV and tuning
    // derivatives remain meaningful for this differential, nonlinear tank.
    let ppv = circuit.hb_auto_adjoint(&hb)?;
    assert!(ppv.mu.abs() <= 1e-9 && ppv.normalization_error <= 1e-6);
    let step = 1e-4;
    for (name, net, bias) in [("vtune", "Vtune tune", 1.8), ("vdd", "Vdd rail", 1.2)] {
        let frequency = |v: f64| -> Result<f64> {
            let deck = dc_deck.replace(&format!("{net} 0 {bias}"), &format!("{net} 0 {v}"));
            let spice = parse_spice_str(&format!("{deck}\n.endc\n.end\n"), None)?;
            let perturbed = unsafe { spice.build_circuit()? };
            Ok(perturbed.harmonic_balance_auto(cfg)?.frequency_hz)
        };
        let reference = (frequency(bias + step)? - frequency(bias - step)?) / (2. * step);
        let gain = ppv.source_sensitivities[name];
        assert!(
            (gain / reference - 1.).abs() <= 1e-6,
            "{name}: {gain} vs {reference} Hz/V"
        );
    }
    circuit.set_osdi_workers(20);
    let (parallel, parallel_count) = circuit.harmonic_balance_auto_counted(cfg)?;
    assert_eq!(count, parallel_count);
    let replay = circuit.hb_auto_adjoint(&parallel)?;
    assert_eq!(replay.mu.to_bits(), ppv.mu.to_bits());
    for (a, b) in ppv
        .harmonics
        .iter()
        .flatten()
        .zip(replay.harmonics.iter().flatten())
    {
        assert_eq!(
            [a.re.to_bits(), a.im.to_bits()],
            [b.re.to_bits(), b.im.to_bits()]
        );
    }
    for name in ["vtune", "vdd"] {
        assert_eq!(
            ppv.source_sensitivities[name].to_bits(),
            replay.source_sensitivities[name].to_bits()
        );
    }
    assert_eq!(hb.frequency_hz.to_bits(), parallel.frequency_hz.to_bits());
    for (a, b) in hb
        .harmonics
        .iter()
        .flatten()
        .zip(parallel.harmonics.iter().flatten())
    {
        assert_eq!(
            [a.re.to_bits(), a.im.to_bits()],
            [b.re.to_bits(), b.im.to_bits()]
        );
    }
    let spice = parse_spice_str(&format!("{deck}.endc\n.end\n"), None)?;
    let (sim, mut shooting) = seeded_after(&spice, true, 18e-9)?;
    shooting.min_swing = 0.05;
    shooting.intervals = 1024;
    shooting.shooting.rtol = 1e-9;
    shooting.shooting.atol = 1e-11;
    let orbit = AutonomousOrbit::shoot(&sim, shooting)?;
    let defect = orbit.phase_normalization_error()?;
    assert!(defect <= 1e-6, "PSP LC normalization {defect:e}");
    for hz in [1e3, 1e4, 1e5, 1e6] {
        let a = circuit.hb_auto_pnoise_at(&hb, hz)?;
        let b = orbit.phase_noise_at(hz)?;
        assert!((a.l_dbc_per_hz - b.l_dbc_per_hz).abs() <= 1.);
    }
    let err = (hb.frequency_hz * orbit.period - 1.).abs();
    eprintln!(
        "PSP103 autonomous HB {} Hz, shooting {} Hz, relative error {err:e}",
        hb.frequency_hz,
        1. / orbit.period
    );
    assert!(err <= 1e-3);
    Ok(())
}

#[test]
fn psp103_ring_hb_flicker() -> Result<()> {
    let root = osdi_dir::osdi_dir();
    if osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        return Ok(());
    }
    // Resistive loading between stages limits the swing for K=31.
    let deck = oscillator(&zams_api::clean_canonicalize(&root)?, false)
        .lines()
        .filter(|line| !line.starts_with("Ik "))
        .collect::<Vec<_>>()
        .join("\n")
        .replace(" 10f", " 100f")
        .replace(
            ".control",
            "R1 x y 33.5k\nR2 y z 33.5k\nR3 z x 33.5k\n.control",
        );
    let spice = parse_spice_str(&format!("{deck}\n.endc\n.end\n"), None)?;
    let c = unsafe { spice.build_circuit()? };
    let cfg = zams_solve::AutoHb {
        probe: (c.node("x").unwrap(), zams_solve::GROUND),
        frequency_band_hz: (1e8, 8e8),
        initial_amplitude: 0.005,
        harmonics: 31,
    };
    let solve = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let (hb, count) = c.harmonic_balance_auto_counted(cfg)?;
        // Test the close-in asymptote where white timing diffusion is negligible.
        let a = c.hb_auto_pnoise_at(&hb, 0.1)?;
        let b = c.hb_auto_pnoise_at(&hb, 1.)?;
        let total = b.l_dbc_per_hz - a.l_dbc_per_hz;
        let flicker = 10. * (b.flicker_phase_psd / a.flicker_phase_psd).log10();
        eprintln!("PSP103 ring {workers}T: total {total:.10}, flicker {flicker:.10} dB/dec");
        assert!((total + 30.).abs() < 1e-6 && (flicker + 30.).abs() < 1e-6);
        // Seed near the rising crossing at -pi/2. Solve a separate
        // time-domain orbit on two meshes and compare the phase spectra.
        let mut sim = Simulator::new(
            c.worker_clone()?,
            Config {
                osdi_workers: workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        for (j, v) in std::sync::Arc::make_mut(&mut sim.x).iter_mut().enumerate() {
            *v = hb.harmonics[0][j].re;
            for (h, row) in hb.harmonics.iter().enumerate().skip(1) {
                let z = row[j];
                *v += 2. * [z.re, z.im, -z.re, -z.im][h % 4];
            }
        }
        let probe = cfg.probe.0;
        let shot = AutonomousOrbit::shoot(
            &sim,
            AutonomousShooting {
                shooting: Shooting {
                    period: 1.01 / hb.frequency_hz,
                    max_newton: 12,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
                probe,
                v_cross: hb.harmonics[0][probe.0].re,
                min_swing: 0.02,
                intervals: 1024,
                mesh_rtol: 1e-3,
            },
        )?;
        let defect = shot.phase_normalization_error()?;
        assert!(defect <= 1e-6, "PSP ring normalization {defect:e}");
        assert!(shot.closure_error <= 1. && (shot.period * hb.frequency_hz - 1.).abs() < 1e-3);
        assert!(c.hb_auto_adjoint(&hb)?.normalization_error <= 1e-6);
        for hz in [1e3, 1e4, 1e5, 1e6] {
            let a = c.hb_auto_pnoise_at(&hb, hz)?;
            let b = shot.phase_noise_at(hz)?;
            assert!((a.l_dbc_per_hz - b.l_dbc_per_hz).abs() <= 1.);
        }
        let pn = shot.phase_noise_at(1.)?;
        eprintln!(
            "ring shooting {} vs HB {} dBc/Hz",
            pn.l_dbc_per_hz, b.l_dbc_per_hz
        );
        assert!((pn.l_dbc_per_hz - b.l_dbc_per_hz).abs() < 0.1);
        let root = hb
            .harmonics
            .iter()
            .flatten()
            .flat_map(|z| [z.re, z.im])
            .chain(
                shot.samples()
                    .flat_map(|(t, x)| std::iter::once(t).chain(x.iter().copied())),
            )
            .map(|x| {
                assert!(x.is_finite());
                x.to_bits()
            })
            .collect::<Vec<_>>();
        Ok((
            count,
            root,
            hb.frequency_hz.to_bits(),
            shot.period.to_bits(),
            shot.closure_error.to_bits(),
            shot.newton_iterations,
            [a, b, pn].map(|p| {
                assert!(
                    p.phase_psd.is_finite()
                        && p.flicker_phase_psd.is_finite()
                        && p.l_dbc_per_hz.is_finite()
                );
                [
                    p.phase_psd.to_bits(),
                    p.flicker_phase_psd.to_bits(),
                    p.l_dbc_per_hz.to_bits(),
                ]
            }),
        ))
    };
    assert_eq!(solve(1)?, solve(20)?);
    Ok(())
}
