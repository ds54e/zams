use zams_solve::{
    passive::{Mode, PassiveModel, MAX_PORTS},
    Complex64 as C, Result,
};
#[test]
fn delayed_holdout_total_and_worst_entry() -> Result<()> {
    for n in [1, 2, 4, 8, 16, 32, MAX_PORTS] {
        let delays: Vec<_> = (0..n).map(|i| (i + 1) as f64 * 1e-12).collect();
        let modes = [1e9, 4e10, 1e11]
            .into_iter()
            .enumerate()
            .map(|(i, f)| Mode {
                pole: C::new(-f, 0.),
                residue: (0..n * n)
                    .map(|k| C::new((0.07 + 0.03 * ((k + i) as f64).cos()) / n as f64, 0.))
                    .collect(),
            })
            .collect();
        let truth = PassiveModel::from_modes(delays.clone(), vec![0.01 / n as f64; n * n], modes)?;
        let hz: Vec<_> = (0..=96).map(|k| k as f64 * 3e8).collect();
        let data: Vec<_> = hz.iter().flat_map(|&f| truth.scattering(f)).collect();
        let fit = PassiveModel::fit(n, &hz, &data, 3, Some(&delays))?;
        assert_eq!(fit.fit_band_hz(), hz.last().copied());
        let mut sums = vec![[0., 0.]; n * n];
        for i in 0..96 {
            let f = (i as f64 + 0.45) * 3e8;
            for ((x, y), s) in truth
                .scattering(f)
                .into_iter()
                .zip(fit.scattering(f))
                .zip(&mut sums)
            {
                s[0] += (x - y).abs().powi(2);
                s[1] += x.abs().powi(2);
            }
        }
        let mut total = [0., 0.];
        for [e, p] in sums {
            assert!(e <= 1e-5 * p, "{n}: {e}/{p}");
            total[0] += e;
            total[1] += p;
        }
        assert!(total[0] <= 1e-5 * total[1]);
    }
    Ok(())
}

#[test]
fn mild_and_broad_projection() -> Result<()> {
    use zams_solve::passive::{clip_scattering, scattering_sigma_max};
    for gain in [1.0008, 1.05] {
        let mut matrix = [
            C::new(0.25, 0.),
            C::default(),
            C::default(),
            C::new(gain, 0.),
        ];
        clip_scattering(&mut matrix, 2)?;
        assert_eq!(matrix[0].re, 0.25);
        assert!(scattering_sigma_max(2, &matrix)? <= 1. + 1e-14);
        let hz = [0., 1e8, 2e8, 4e8];
        let fit = PassiveModel::fit(2, &hz, &matrix.repeat(4), 0, None)?;
        for (&want, got) in matrix.iter().zip(fit.scattering(3e8)) {
            assert!((want - got).abs() <= 1e-12);
        }
    }
    Ok(())
}

#[test]
fn measured_band_rejects_fast_drive() -> Result<()> {
    use zams_solve::{CircuitBuilder, Config, Simulator, Source, GROUND};
    let model = PassiveModel::fit(1, &[0., 1e9], &[C::new(0.2, 0.); 2], 0, None)?;
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    b.voltage(x, GROUND, Source::Pwl(vec![(0., 0.), (1e-12, 1.)]));
    b.passive_channel(&[x], 50., model.into())?;
    let result = Simulator::new(b.build()?, Config::default(), vec![], true);
    assert!(result.err().is_some_and(|e| e.to_string().contains("fmax")));
    Ok(())
}

#[test]
fn delayed_pulse_survives_coarse_transient_steps() -> Result<()> {
    use zams_solve::{CircuitBuilder, PulseWaveform, Simulator, Source, GROUND};
    let p = std::f64::consts::TAU * 200e6;
    let mode = Mode {
        pole: C::new(-p, 0.),
        residue: [0., 0.8, 0.8, 0.].map(|v| C::new(v, 0.)).to_vec(),
    };
    let exact = PassiveModel::from_modes(vec![9e-9, 11e-9], vec![0.; 4], vec![mode])?;
    // Same Touchstone grid and holdout split as the CLI import regression.
    let hz: Vec<_> = (0..=2000)
        .filter(|k| k % 5 != 3)
        .map(|k| k as f64 * 5e6)
        .collect();
    let data: Vec<_> = hz.iter().flat_map(|&f| exact.scattering(f)).collect();
    let fit = PassiveModel::fit(2, &hz, &data, 1, None)?;
    let reflected = PassiveModel::from_modes(vec![9e-9, 11e-9], vec![0.2, 0.8, 0.8, -0.2], vec![])?;
    for (model, step) in [(&fit, 5), (&exact, 4), (&exact, 10), (&reflected, 10)] {
        let mut b = CircuitBuilder::new();
        let [src, tx, rx] = ["src", "tx", "rx"].map(|s| b.node(s));
        b.voltage(
            src,
            GROUND,
            Source::Pulse(PulseWaveform {
                lo: 0.,
                hi: 1.,
                delay: 1e-9,
                rise: 50e-12,
                fall: 50e-12,
                width: 1e-9,
                period: 100e-9,
            }),
        );
        b.resistor(src, tx, 50.);
        b.resistor(rx, GROUND, 50.);
        let id = b.passive_nport(
            &[(tx, GROUND, 50.), (rx, GROUND, 50.)],
            model.clone().into(),
        )?;
        let cfg = zams_solve::parse_spice_str(
            &format!("coarse pulse\nR1 x 0 1\n.tran {step}n 60n\n.end"),
            None,
        )?
        .transient_config()?;
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let mut area = 0.;
        let mut incident = 0.;
        let mut supplied = 0.;
        let arrival = 1e-9 + model.delays().iter().sum::<f64>();
        let mut landed = false;
        while sim.time < 60e-9 {
            let (s, _) = sim.step(60e-9)?;
            let h = s.end - s.start;
            area += h * 0.5 * (s.first[rx.0] + s.last[rx.0]);
            landed |= s.end == arrival;
            // Independent terminal work at the two matched resistors.
            let cell = |p: zams_solve::Node| (s.first[p.0] + 2. * s.last[p.0]) / 3.;
            incident += h * (0.5 * cell(src)).powi(2) / 50.;
            supplied += h * (cell(tx) * (cell(src) - cell(tx)) - cell(rx).powi(2)) / 50.;
            assert!(sim.passive_channel_energy(id) >= -1e-12 * incident);
            assert!(supplied >= -1e-12 * incident);
            if s.start < 15e-9 && s.end >= 15e-9 {
                let mut disk = Vec::new();
                sim.save_analog(&mut disk)?;
                sim.restart_analog(disk.as_slice())?;
            }
        }
        assert!(landed, "missing arrival at {arrival:e}");
        assert!((sim.passive_channel_energy(id) - supplied).abs() < 1e-12 * incident);
        eprintln!("{step} ns, area {area:e} V s, supplied {supplied:e} J");
        assert!((area / 4.2e-10 - 1.).abs() < 0.01, "{step} ns: {area:e}");
    }
    Ok(())
}
