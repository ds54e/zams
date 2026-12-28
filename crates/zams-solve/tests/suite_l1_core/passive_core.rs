use std::{f64::consts::TAU, sync::Arc, time::Instant};
use zams_solve::{
    linear::Backend,
    passive::{Mode, PassiveModel, WaveState},
    Complex64 as C, *,
};

#[test]
fn reference_planes_and_common_poles() -> Result<()> {
    let hz: Vec<_> = (0..161).map(|i| 1e9 * i as f64).collect();
    let delays = [2.3e-12, 8.7e-12];
    let direct = vec![0.00014, 0.73, 0.68, -0.00009];
    let truth = PassiveModel::from_modes(delays.to_vec(), direct, vec![])?;
    let data: Vec<_> = hz.iter().flat_map(|&f| truth.scattering(f)).collect();
    let fit = PassiveModel::fit(2, &hz, &data, 0, None)?;
    for (&a, &b) in fit.delays().iter().zip(&delays) {
        assert!((a - b).abs() < 1e-22, "{a} vs {b}");
    }

    // Off-grid resonant pole pair and a real pole, with distinct residues in
    // the two directions. Fitting fixed initial poles cannot pass this check.
    let truth = PassiveModel::from_modes(
        delays.to_vec(),
        vec![0.12, -0.1, 0.1, 0.09],
        vec![
            Mode {
                pole: C::new(-TAU * 13.123e9, 0.),
                residue: vec![C::new(0.27, 0.); 4],
            },
            Mode {
                pole: C::new(-TAU * 0.83e9, TAU * 37.4e9),
                residue: vec![
                    C::new(0.12, -0.19),
                    C::new(0.29, 0.11),
                    C::new(-0.17, 0.03),
                    C::new(0.06, -0.16),
                ],
            },
        ],
    )?;
    let data: Vec<_> = hz.iter().flat_map(|&f| truth.scattering(f)).collect();
    let fit = PassiveModel::fit(2, &hz, &data, 3, Some(&delays))?;
    let mut max: f64 = 0.;
    for f in hz {
        let f = f + 0.33e9;
        for (a, b) in fit.scattering(f).into_iter().zip(truth.scattering(f)) {
            max = max.max((a - b).abs());
        }
    }
    assert!(max < 1e-7, "off-grid fit error {max}");
    Ok(())
}

#[test]
fn narrow_active_band_and_variable_step_energy() -> Result<()> {
    // A rank-two, nonreciprocal gain peak between ordinary sampling points.
    let center = TAU * 31.731e9;
    let model = PassiveModel::from_modes(
        vec![2.65e-12, 6.13e-12],
        vec![0.1, 0.3, -0.2, 0.1],
        vec![Mode {
            pole: C::new(-2e7, center),
            residue: vec![
                C::new(0.8, 0.3),
                C::new(1.4, 0.),
                C::new(-0.2, 0.75),
                C::new(0.1, 0.),
            ],
        }],
    )?;
    assert!(model.passivity_scale() < 0.8 && model.passivity_scale() > 0.3);
    let mut wave = WaveState::new(Arc::new(model));
    let mut energy = 0.;
    for k in 0..4000 {
        let h = [1.31e-12, 0.71e-12, 19.24e-12, 0.22e-12, 0.44e-12][k % 5];
        let t = wave.time() + h;
        let u = if k < 2000 {
            [(center * t).cos(), (center * t + 0.4).sin()]
        } else {
            [0., 0.]
        };
        let v = wave.advance(t, &u)?;
        energy += h * (u[0] * u[0] + u[1] * u[1] - v[0] * v[0] - v[1] * v[1]);
        assert!(energy >= -1e-23, "{t} {energy}");
    }
    Ok(())
}

#[test]
fn flight_front_on_unaligned_steps_and_lossless_energy() -> Result<()> {
    let model = PassiveModel::from_modes(vec![2.2, 3.7], vec![0., 1., 1., 0.], vec![])?;
    let mut s = WaveState::new(Arc::new(model));
    let mut energy = 0.;
    let edges = [1.6, 3.5, 5.85, 6.3, 7.7, 9., 11.6, 13., 15.];
    for end in edges {
        let t = s.time();
        let u = if t < 1.6 { [1., 0.] } else { [0., 0.] };
        let y = s.advance(end, &u)?;
        let overlap = (end.min(7.5) - t.max(5.9)).max(0.);
        assert!(
            (y[1] - overlap / (end - t)).abs() < 1e-12,
            "{t}..{end} {y:?}"
        );
        if end < 5.9 {
            assert!(y[1].abs() <= 1e-6);
        }
        energy += (end - t) * (u[0] * u[0] - y[1] * y[1]);
        assert!(energy >= -1e-13);
    }
    Ok(())
}

#[test]
fn tustin_storage_identity_at_changing_h() -> Result<()> {
    // Lossless scalar allpass H(s)=1-2/(1+s); midpoint storage is 2*x^2.
    let model = Arc::new(PassiveModel::from_modes(
        vec![0.; 2],
        vec![1., 0., 0., 1.],
        vec![Mode {
            pole: C::new(-1., 0.),
            residue: vec![C::new(-2., 0.), C::default(), C::default(), C::new(-2., 0.)],
        }],
    )?);
    let scale = model.passivity_scale();
    assert!(scale > 0.9999);
    let mut s = WaveState::new(model);
    let mut energy = 0.;
    let mut x = 0.;
    for k in 0..500 {
        let h = if k % 3 == 0 { 4. } else { 0.017 };
        let u = (k as f64 * 1.34).cos();
        let end = s.time() + h;
        let dt = end - s.time();
        let y = s.advance(end, &[u, 0.])?[0] / scale;
        let mid = (x + dt * 0.5 * u) / (1. + dt * 0.5);
        x = 2. * mid - x;
        assert!((y - u + 2. * mid).abs() < 1e-12);
        energy += dt * (u * u - y * y);
        assert!((energy - 2. * x * x).abs() < 1e-11);
    }
    Ok(())
}

#[test]
fn snapshot_replays_both_branches_and_ac_uses_flight_time() -> Result<()> {
    let model = Arc::new(PassiveModel::from_modes(
        vec![1.2e-12, 2.8e-12],
        vec![0., 0.3, 0.3, 0.],
        vec![Mode {
            pole: C::new(-3e11, 0.),
            residue: vec![C::default(), C::new(0.6, 0.), C::new(0.6, 0.), C::default()],
        }],
    )?);
    let mut b = CircuitBuilder::new();
    let src = b.node("src");
    let tx = b.node("tx");
    let rx = b.node("rx");
    b.named_voltage(
        "vin",
        src,
        GROUND,
        Source::Pwl(vec![(0., 0.), (2e-12, 0.), (3e-12, 1.)]),
        C::new(1., 0.),
    )?;
    b.resistor(src, tx, 50.);
    b.resistor(rx, GROUND, 50.);
    b.passive_channel(&[tx, rx], 50., model.clone())?;
    let circuit = b.build()?;
    let sweep = AcSweep {
        scale: AcScale::Lin,
        points: 12,
        start: 0.,
        stop: 70e9,
    };
    for p in circuit.ac_sweep(&sweep, &Backend::Auto)? {
        let expected = model.scattering(p.frequency_hz)[2] * 0.5;
        assert!((p.x[rx.0] - expected).abs() < 1e-12);
    }
    let mut sim = Simulator::new(
        circuit,
        Config {
            initial_step: 0.33e-12,
            max_step: 0.33e-12,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    sim.advance(4e-12)?;
    let first = sim.snapshot()?;
    sim.advance(9e-12)?;
    let later = sim.snapshot()?;
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;
    sim.advance(18e-12)?;
    let original = (sim.x.clone(), sim.trajectory_hash);
    sim.restore(&first)?;
    sim.advance(7.77e-12)?;
    sim.advance(18e-12)?;
    assert_ne!(sim.trajectory_hash, original.1);
    sim.restart_analog(disk.as_slice())?;
    sim.advance(18e-12)?;
    assert_eq!((&sim.x, sim.trajectory_hash), (&original.0, original.1));
    sim.restore(&later)?;
    sim.advance(18e-12)?;
    assert_eq!((&sim.x, sim.trajectory_hash), (&original.0, original.1));
    sim.restore(&first)?;
    sim.advance(9e-12)?;
    sim.advance(18e-12)?;
    assert_eq!((&sim.x, sim.trajectory_hash), (&original.0, original.1));
    Ok(())
}

#[test]
fn sixteen_ports_forty_eight_poles() -> Result<()> {
    let n = 16;
    let delays: Vec<_> = (0..n).map(|i| (1. + 0.23 * i as f64) * 1e-12).collect();
    let mut modes = vec![];
    for k in 0..24 {
        let freq = (k as f64 + 1.3) * 3.9e9 * TAU;
        let r = (0..n * n)
            .map(|i| {
                let phase = ((i / n + 1) * (k + 1)) as f64;
                let shift = ((i % n + 3) * (k + 7)) as f64;
                C::new(
                    phase.sin() * shift.cos() * 0.018,
                    shift.sin() * phase.cos() * 0.009,
                )
            })
            .collect();
        modes.push(Mode {
            pole: C::new(-0.018 * freq, freq),
            residue: r,
        });
    }
    let truth = PassiveModel::from_modes(delays.clone(), vec![0.003; n * n], modes)?;
    let hz: Vec<_> = (0..257).map(|i| i as f64 * 0.4e9).collect();
    let data: Vec<_> = hz.iter().flat_map(|&f| truth.scattering(f)).collect();
    let start = Instant::now();
    let fit = PassiveModel::fit(n, &hz, &data, 48, Some(&delays))?;
    let elapsed = start.elapsed();
    assert_eq!(fit.pole_count(), 48);
    let mut error: f64 = 0.;
    for i in 0..128 {
        let f = (i as f64 + 0.27) * 0.8e9;
        for (a, b) in fit.scattering(f).into_iter().zip(truth.scattering(f)) {
            error = error.max((a - b).abs());
        }
    }
    eprintln!("16-port / 48-pole fit {elapsed:?}, off-grid max error {error:.3e}");
    assert!(error < 1e-6, "fit failed to recover the resonances");
    if std::env::var_os("CI").is_none() {
        eprintln!("[TIMING_ENFORCED] sixteen_ports_forty_eight_poles");
        assert!(elapsed.as_secs_f64() <= 30.);
    } else {
        eprintln!("[TIMING_CI_REPORT] sixteen_ports_forty_eight_poles");
    }
    Ok(())
}

#[test]
fn all_sixteen_port_flight_fronts_are_causal() -> Result<()> {
    let n = 16;
    let delays: Vec<_> = (0..n).map(|i| 1e-12 * (1.7 + i as f64 * 0.43)).collect();
    let model = Arc::new(PassiveModel::from_modes(
        delays.clone(),
        vec![0.03; n * n],
        vec![Mode {
            pole: C::new(-2e11, 7e11),
            residue: vec![C::new(0.005, 0.004); n * n],
        }],
    )?);
    for launch in 0..n {
        let mut state = WaveState::new(model.clone());
        let mut incident = vec![0.; n];
        incident[launch] = 1.;
        let mut seen = vec![false; n];
        for k in 0..50 {
            let t = state.time() + [0.22e-12, 0.89e-12, 1.23e-12][k % 3];
            let wave = state.advance(t, &incident)?;
            for (port, &v) in wave.iter().enumerate() {
                if t <= delays[launch] + delays[port] {
                    assert!(v.abs() <= 1e-6, "premature ({port},{launch})={v} at {t}");
                } else {
                    seen[port] |= v.abs() > 0.02;
                }
            }
            assert!(state.supplied_energy() >= -1e-23);
        }
        assert!(seen.iter().all(|v| *v));
    }
    Ok(())
}

#[test]
fn automatic_delays_allow_prompt_mismatched_reflections() -> Result<()> {
    // A 75 ohm line measured at 50 ohms reflects immediately at both ports.
    let line = passive::RlgcLine::single(0.2, 0., 375e-9, 0., 1e-9 / 15.);
    let hz: Vec<_> = (0..=100).map(|i| i as f64 * 1e7).collect();
    let mut data = Vec::new();
    for &f in &hz {
        data.extend(line.scattering(f, 50.)?);
    }
    let model = PassiveModel::fit(2, &hz, &data, 8, None)?;
    let mut worst = 0f64;
    for i in 0..100 {
        let f = (i as f64 + 0.5) * 1e7;
        for (fit, exact) in model
            .scattering(f)
            .into_iter()
            .zip(line.scattering(f, 50.)?)
        {
            worst = worst.max((fit - exact).abs());
        }
    }
    assert!(worst < 1e-3, "off-grid error {worst}");
    Ok(())
}

#[test]
fn small_scattering_amplitudes_retain_the_measured_pole() -> Result<()> {
    let hz: Vec<_> = (0..=100).map(|i| i as f64 * 1e7).collect();
    let response = |f| C::new(1e-15, 0.) / C::new(1., f / 2.3e8);
    let samples: Vec<_> = hz.iter().copied().map(response).collect();
    for delays in [Some(&[0.][..]), None] {
        let fit = PassiveModel::fit(1, &hz, &samples, 1, delays)?;
        for f in [1.3e7, 2.31e8, 9.89e8] {
            let error = (fit.scattering(f)[0] - response(f)).abs();
            assert!(error < 1e-24, "{f}: {error}");
        }
    }

    // The phase increments of a weak, pure delay must also survive scaling.
    let delay = 0.3e-9;
    let samples: Vec<_> = hz
        .iter()
        .map(|&f| {
            let (sin, cos) = (-TAU * f * 2. * delay).sin_cos();
            C::new(cos, sin) * 1e-15
        })
        .collect();
    let model = PassiveModel::fit(1, &hz, &samples, 0, None)?;
    assert!((model.delays()[0] - delay).abs() < 1e-21);
    Ok(())
}
