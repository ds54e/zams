use zams_solve::{linear::Backend, *};

const MODEL: &str = include_str!("../support/pnpmpa.lib");

fn circuit(temp: i32, supply: f64, drive: &str) -> Result<Circuit> {
    let deck = format!("* IHP SG13G2 hbt_typ\n{MODEL}\n.temp {temp}\nVdd dd 0 {supply}\nRload dd c 1.2k\nXq c b 0 pnpMPA\nVb b 0 {drive}\n.end");
    // The library excerpt contains only the native Q model.
    unsafe { parse_spice_str(&deck, None)?.build_circuit() }
}

fn check(vc: f64, ib: f64, reference: (f64, f64)) {
    assert!(
        (vc - reference.0).abs() <= 2e-3,
        "V(c)={vc}, ngspice={}",
        reference.0
    );
    assert!(
        (ib / reference.1 - 1.).abs() <= 0.005,
        "I(Vb)={ib:e}, ngspice={:e}",
        reference.1
    );
}

#[test]
fn ihp_pnpmpa_periodic_noise_matches_stationary_device_contributions() -> Result<()> {
    use floquet::{ForcedOrbit, NoiseReadout, NoiseSource, NoiseSpectrum, Shooting};
    let c = circuit(27, -1.5, "-.86")?;
    let probe = c.node("c").unwrap();
    let ranked = c.ranked_noise_sweep(&[1.], (probe, GROUND), "vb", 10, 1, &Backend::Auto)?;
    let stationary: Vec<_> = ranked[0]
        .contributors
        .iter()
        .filter(|(label, _)| label.starts_with("device[0]."))
        .collect();
    assert_eq!(stationary.len(), 5);
    let expected: f64 = stationary.iter().map(|(_, psd)| psd).sum();
    let sim = Simulator::new(
        c,
        Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: 1e-9,
            max_step: 1e-9,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let orbit = ForcedOrbit::shoot(
        &sim,
        Shooting {
            period: 16e-9,
            atol: 1e-10,
            rtol: 1e-7,
            max_newton: 3,
        },
    )?;
    let periodic = orbit.pnoise(0., probe, NoiseReadout::TimeAverage, |_, x| {
        Ok(sim
            .circuit
            .bjt_white_noise(0, x)
            .map(|(p, n, s)| NoiseSource::between(p, n, NoiseSpectrum::White(s)))
            .collect())
    })?;
    assert!(
        (periodic / expected - 1.).abs() < 1e-6,
        "{periodic:e} vs {expected:e}"
    );
    Ok(())
}

#[test]
fn ihp_pnpmpa_dc_matches_ngspice_47() -> Result<()> {
    // ngspice-47, .dc Vb -.70 -.94 -.08, reltol=1e-9 abstol=1e-16 vntol=1e-10.
    for (temp, sweep) in [
        (
            -40,
            [
                (-1.499999614199, 5.39388668e-10),
                (-1.499980579408, 2.72277807e-8),
                (-1.499040372440, 1.34907323e-6),
                (-1.473462894335, 3.86891483e-5),
            ],
        ),
        (
            27,
            [
                (-1.499848312690, 1.14670120e-7),
                (-1.496912478516, 2.34682530e-6),
                (-1.458483656006, 3.32869273e-5),
                (-1.335943582399, 1.53060300e-4),
            ],
        ),
        (
            125,
            [
                (-1.473994862591, 1.02199705e-5),
                (-1.367289938800, 5.97416693e-5),
                (-1.181716608249, 1.75016789e-4),
                (-0.9909100573523, 3.32538674e-4),
            ],
        ),
    ] {
        for (drive, reference) in ["-.70", "-.78", "-.86", "-.94"].into_iter().zip(sweep) {
            let c = circuit(temp, -1.5, drive)?;
            let x = c.dc(0., &Backend::Auto)?;
            check(
                x[c.node("c").unwrap().0],
                x[c.branch("vb").unwrap().0],
                reference,
            );
        }
    }
    // Hold the base at -.94 V and move the collector into saturation.
    for (supply, vc, ib) in [
        (-0.70, -0.5372467590831, 1.5308420544177e-4),
        (-0.40, -0.3024592135555, 1.6755498876698e-4),
        (-0.20, -0.2499874011744, 2.0658680759220e-4),
        (-0.03, -0.2139591713501, 2.5269624747472e-4),
    ] {
        let c = circuit(27, supply, "-.94")?;
        let x = c.dc(0., &Backend::Auto)?;
        check(
            x[c.node("c").unwrap().0],
            x[c.branch("vb").unwrap().0],
            (vc, ib),
        );
    }
    Ok(())
}

#[test]
fn ihp_pnpmpa_transient_matches_ngspice_47() -> Result<()> {
    // ngspice-47, .tran .1p 800p 0 .1p with the DC tolerances above.
    for (temp, samples) in [
        (
            -40,
            [
                (-1.50000, 5.39389e-10),
                (-1.51606, 1.95934e-5),
                (-1.51678, 2.23392e-5),
                (-1.49516, 4.92442e-5),
                (-1.47346, 3.86898e-5),
                (-1.47818, -1.90526e-5),
                (-1.48250, -2.08531e-5),
                (-1.49727, -2.46409e-6),
                (-1.49997, -2.81197e-8),
            ],
        ),
        (
            27,
            [
                (-1.49985, 1.14670e-7),
                (-1.51576, 2.25584e-5),
                (-1.49047, 5.83256e-5),
                (-1.38507, 1.64086e-4),
                (-1.33596, 1.53064e-4),
                (-1.39230, 2.39197e-5),
                (-1.47594, -2.42327e-5),
                (-1.49667, -2.79325e-6),
                (-1.49981, 7.61330e-8),
            ],
        ),
        (
            125,
            [
                (-1.47399, 1.02200e-5),
                (-1.44773, 7.33624e-5),
                (-1.26804, 2.04061e-4),
                (-1.07418, 3.44032e-4),
                (-0.991055, 3.32558e-4),
                (-1.06465, 1.82169e-4),
                (-1.31365, 4.42208e-6),
                (-1.46249, 2.14998e-6),
                (-1.47371, 1.00202e-5),
            ],
        ),
    ] {
        let c = circuit(temp, -1.5, "PULSE(-.70 -.94 80p 160p 160p 250p 1n)")?;
        let collector = c.node("c").unwrap();
        let base_current = c.branch("vb").unwrap();
        let mut sim = Simulator::new(
            c,
            Config {
                method: Method::SpiceTrap,
                initial_step: 0.1e-12,
                max_step: 0.1e-12,
                adaptive: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        for (ps, reference) in [40., 125., 190., 245., 420., 535., 610., 680., 750.]
            .into_iter()
            .zip(samples)
        {
            sim.advance(ps * 1e-12)?;
            check(sim.voltage(collector), sim.voltage(base_current), reference);
        }
    }
    Ok(())
}
