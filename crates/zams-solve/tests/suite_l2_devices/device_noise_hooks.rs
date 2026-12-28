use zams_solve::{
    floquet::{ForcedOrbit, NoiseReadout, Shooting},
    linear::Backend,
    *,
};

// The power at 1 Hz is proportional to the supplied terminal voltage.
// Ground comes first to distinguish a local bias from the full MNA vector.
struct NoiseDevice {
    nodes: [Node; 2],
    law: PowerLaw,
}

impl DeviceEval for NoiseDevice {
    fn nodes(&self) -> &[Node] {
        &self.nodes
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
    fn evaluate(&self, _: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
        stamp.clear(2);
        EvalFlags::default()
    }
    fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        Ok(vec![(self.nodes[1], GROUND, 2e-18)])
    }
    fn flicker_noise_sources(&self, bias: &[f64]) -> Result<Vec<(Node, Node, PowerLaw)>> {
        let law = PowerLaw {
            pwr: self.law.pwr * (bias[1] - bias[0]).abs(),
            ..self.law
        };
        Ok(vec![(self.nodes[1], GROUND, law)])
    }
}

fn fixture(law: PowerLaw) -> Result<(Circuit, Node, usize)> {
    let mut b = CircuitBuilder::new();
    let p = b.node("out");
    // Isolate the device's white and power-law densities.
    b.rf_port_at(p, GROUND, 50., 2., 0.)?;
    b.named_current("test", GROUND, p, Source::Dc(0.), Complex64::new(1., 0.))?;
    let index = b.device(Box::new(NoiseDevice {
        nodes: [GROUND, p],
        law,
    }));
    Ok((b.build()?, p, index))
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual / expected - 1.).abs() < 1e-10,
        "{actual:e} vs {expected:e}"
    );
}

#[test]
fn legacy_power_law_without_a_declaration_is_unknown_to_hb() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let p = b.node("out");
    let pump = AnalyticWaveform::parse("sin", &[0., 1., 1e6], 1e-9, 1.)?;
    b.voltage(p, GROUND, Source::Analytic(pump));
    b.device(Box::new(NoiseDevice {
        nodes: [GROUND, p],
        law: PowerLaw { pwr: 0., exp: 1. },
    }));
    let c = b.build()?;
    let orbit = c.harmonic_balance(1e6, 1)?;
    for err in [
        c.hb_pnoise(&orbit, 1e5, p, |_, _| {
            panic!("sampled an undeclared device")
        })
        .unwrap_err(),
        c.hb_auto_pnoise(&orbit).unwrap_err(),
    ] {
        assert!(
            err.to_string().contains("unknown device noise capability"),
            "{err}"
        );
    }
    Ok(())
}

#[test]
fn stationary_sweeps_transfer_and_rank_the_frozen_power_law() -> Result<()> {
    let (c, p, _) = fixture(PowerLaw {
        pwr: 8e-18,
        exp: 1.5,
    })?;
    let grid = [1., 16.];
    let ranked = c.ranked_noise_sweep(&grid, (p, GROUND), "test", 1, 2, &Backend::Auto)?;
    let ports = c.port_sweep(&grid, &Backend::Auto)?;
    for ((point, port), hz) in ranked.iter().zip(ports).zip(grid) {
        let white = 2e-18;
        let flicker = 16e-18 / hz.powf(1.5);
        let scalar = c.noise_sweep(&[hz], (p, GROUND), "test", &Backend::Auto)?;
        close(point.point.output_psd, (white + flicker) * 50_f64.powi(2));
        assert_eq!(point.point.output_psd, scalar[0].output_psd);
        close(point.point.input_psd, white + flicker);
        close(port.c_b[0][0].re, (white + flicker) * 50.);
        close(port.c_y.unwrap()[0][0].re, white + flicker);
        let [(label, power)] = &point.contributors[..] else {
            panic!("expected one contributor")
        };
        assert_eq!(
            label.as_ref(),
            if hz == 1. {
                "device[0].flicker[0]"
            } else {
                "device[0].source[0]"
            }
        );
        close(*power, white.max(flicker) * 50_f64.powi(2));
    }
    Ok(())
}

#[test]
fn white_only_analyses_check_device_power_even_without_shot_noise() -> Result<()> {
    // Even a subnormal coefficient with a zero exponent belongs to the
    // stationary hook. Check its power before projection or frequency scaling.
    for pwr in [0., f64::from_bits(1)] {
        let (c, p, index) = fixture(PowerLaw { pwr, exp: 0. })?;
        let bias = c.dc(0., &Backend::Auto)?;
        let config = Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 1e-9,
            max_step: 1e-9,
            ..Default::default()
        };
        let device = c.device_white_noise(index, &bias);
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let orbit = ForcedOrbit::shoot(
            &sim,
            Shooting {
                period: 8e-9,
                atol: 1e-10,
                rtol: 1e-8,
                max_newton: 2,
            },
        )?;
        // The caller can select a subset of white sources for attribution.
        let forced = orbit.pnoise(0., p, NoiseReadout::TimeAverage, |_, _| Ok(vec![]));
        sim.config.white_noise_seed = Some(1);
        sim.config.method = Method::SpiceTrap;
        let err = sim.advance(1e-9).unwrap_err();
        assert!(
            err.to_string().contains("unknown device noise capability"),
            "{err}"
        );
        assert_eq!(sim.time, 0.);
        if pwr > 0. {
            for err in [device.unwrap_err(), forced.unwrap_err()] {
                assert!(err.to_string().contains("flicker"), "{err}");
            }
            assert_eq!(sim.time, 0.);
        } else {
            assert_eq!(device?, vec![(p, GROUND, 2e-18)]);
            assert_eq!(forced?, 0.);
        }
    }
    Ok(())
}

#[test]
fn transient_white_noise_rejects_mos1_before_retrying() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    b.resistor(d, GROUND, 1000.);
    let mut mos = Mos1::new(MosType::Nmos, d, GROUND, GROUND, GROUND);
    mos.kf = 1e-25;
    b.mos1(mos);
    let config = Config {
        method: Method::SpiceTrap,
        white_noise_seed: Some(7),
        ..Default::default()
    };
    let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
    let err = sim.advance(1e-9).unwrap_err();
    assert_eq!((sim.time, sim.stats.rejected), (0., 0));
    assert!(err.to_string().contains("flicker"), "{err}");
    Ok(())
}

#[test]
fn invalid_power_laws_fail_at_the_device_boundary() -> Result<()> {
    for law in [
        PowerLaw { pwr: -1., exp: 1. },
        PowerLaw {
            pwr: f64::NAN,
            exp: 1.,
        },
        PowerLaw {
            pwr: 0.,
            exp: f64::INFINITY,
        },
    ] {
        let (c, p, _) = fixture(law)?;
        let err = c
            .noise_sweep(&[1.], (p, GROUND), "test", &Backend::Auto)
            .unwrap_err();
        assert!(err.to_string().contains("invalid device flicker"), "{err}");
    }
    Ok(())
}
