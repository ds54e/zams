use std::f64::consts::TAU;
use zams_solve::{linear::Backend, *};

fn spice(deck: &str) -> Result<Circuit> {
    // The tests use only built-in devices.
    unsafe { parse_spice_str(deck, None)?.build_circuit() }
}

fn close(actual: f64, expected: f64, tolerance: f64) -> f64 {
    let relative = ((actual - expected) / expected).abs();
    assert!(
        relative <= tolerance,
        "actual={actual:e}, expected={expected:e}, relative={relative:e}"
    );
    relative
}

#[test]
fn ac_admittance_matches_differentiated_terminal_charge() -> Result<()> {
    let hz = 2.5e6;
    let mut worst = 0.0_f64;
    for (build, vt) in [
        (parse_netlist as fn(&str) -> Result<Circuit>, 0.02585),
        (spice, (1.380649e-23 / 1.602176634e-19) * 300.15),
    ] {
        for (cjo, m, tt) in [(3e-12, 0.5, 0.), (3e-12, 1., 2e-7), (0., 0., 2e-7)] {
            let (vj, fc) = (0.8, 0.25);
            let knee = fc * vj;
            for v in [-0.15, 0., knee - 1e-6, knee, knee + 1e-6, 0.53] {
                let circ = build(&format!(
                    "* biased junction\nV1 a k DC {v} AC 1\nV2 k 0 0.125\nD1 a k dm\n.model dm D(IS=1p CJO={cjo} VJ={vj} M={m} FC={fc} TT={tt})"
                ))?;
                let a = circ.node("a").unwrap().0;
                let k = circ.node("k").unwrap().0;
                let branch = circ.branch("v1").unwrap().0;
                let q = |bias| -> Result<f64> {
                    let mut x = circ.initial();
                    x[k] = 0.125;
                    x[a] = bias + x[k];
                    let charges = circ.charges(&x)?;
                    assert_eq!(charges[a], -charges[k]);
                    Ok(charges[a])
                };
                let step = 1e-7;
                let fd = (q(v + step)? - q(v - step)?) / (2. * step);
                let source_current =
                    circ.map_ac_frequencies(&[hz], None, 1, &Backend::Auto, |p| p.x[branch])?[0];
                let g = 1e-12 / vt * (v / vt).exp();
                close(-source_current.re, g, 1e-8);
                let c = -source_current.im / (TAU * hz);
                worst = worst.max(close(c, fd, 1e-5));
                // Independent piecewise SPICE expression for C above FC*VJ.
                let depletion = if v < knee {
                    cjo / (1. - v / vj).powf(m)
                } else {
                    cjo * (1. - fc * (1. + m) + m * v / vj) / (1. - fc).powf(1. + m)
                };
                close(c, depletion + tt * g, 1e-10);
            }
        }
    }
    println!("Maximum relative error in Im(Y)/ω vs dQ/dV = {worst:e}");
    Ok(())
}

#[test]
fn ramp_current_integrates_to_stored_charge_across_fc() -> Result<()> {
    let circ = parse_netlist("* ramp\nV1 a 0 PWL(0 -0.2 100n 0.5 101n 0.5)\nD1 a 0 dm\n.model dm D(IS=1p CJO=3p VJ=0.8 M=1 FC=0.25 TT=100n)")?;
    let a = circ.node("a").unwrap();
    let source = circ.branch("v1").unwrap();
    let h = 1e-9;
    let config = Config {
        method: Method::BackwardEuler,
        initial_step: h,
        max_step: h,
        adaptive: false,
        ..Config::default()
    };
    let mut sim = Simulator::new(circ, config, vec![], true)?;
    let mut integrated = 0.;
    let q0 = sim.accepted_charge()[a.0];
    for i in 1..=100 {
        let t0 = sim.time;
        sim.advance(f64::from(i) * h)?;
        let current = 1e-12 * (sim.voltage(a) / 0.02585).exp_m1();
        integrated += (-sim.voltage(source) - current) * (sim.time - t0);
    }
    close(sim.voltage(a), 0.5, 1e-10);
    // M=1 gives a logarithmic reverse-bias integral and a quadratic above 0.2 V.
    let q_dep =
        3e-12 * 0.8 * (1.25_f64 / 0.75).ln() + (3e-12 / 0.75) * 0.3 * (1. + 0.3 / (2. * 0.6));
    let q_diff = 1e-7 * 1e-12 * ((0.5_f64 / 0.02585).exp() - (-0.2_f64 / 0.02585).exp());
    close(sim.accepted_charge()[a.0] - q0, q_dep + q_diff, 1e-10);
    let error = close(integrated, q_dep + q_diff, 1e-3);
    println!("Ramp charge = {integrated:e} C, relative error = {error:e}");
    Ok(())
}

#[test]
fn zero_capacitance_preserves_legacy_diode_and_sensitivity_bits() -> Result<()> {
    let build = |d1: &str| {
        parse_netlist(&format!(
            "* legacy diodes\nV1 in 0 0.7 AC 1\nR1 in out 1k\nD1 out 0 {d1}\n\
             D2 0 out 3e-14 0.03\nC1 out 0 2p\n.model dm D(IS=1p CJO=0 TT=0 M=1 FC=0.3)"
        ))
    };
    let legacy = build("1p 0.02585")?;
    let zero = build("dm")?;
    assert!(!zero.traits().nl_charge);
    let output = (zero.node("out").unwrap(), GROUND);
    for (a, b) in legacy
        .dc(0., &Backend::Auto)?
        .iter()
        .zip(zero.dc(0., &Backend::Auto)?)
    {
        assert_eq!(a.to_bits(), b.to_bits());
    }
    for ac in [false, true] {
        let sensitivity = |c: &Circuit| {
            if ac {
                c.ac_sensitivity(&[1e6], output, &Backend::Auto)
            } else {
                c.dc_sensitivity(output, &Backend::Auto)
            }
        };
        let old = sensitivity(&legacy)?;
        let new = sensitivity(&zero)?;
        assert_eq!(old.parameters, new.parameters);
        let diode_names: Vec<_> = new
            .parameters
            .iter()
            .map(|(n, _)| n.as_str())
            .filter(|n| n.starts_with('d'))
            .collect();
        assert_eq!(diode_names, ["d1.is", "d1.vt", "d2.is", "d2.vt"]);
        let bits = |z: &Complex64| (z.re.to_bits(), z.im.to_bits());
        let point = &new.points[0];
        let reference = &old.points[0];
        assert_eq!(bits(&point.output), bits(&reference.output));
        assert!(point
            .derivatives
            .iter()
            .map(bits)
            .eq(reference.derivatives.iter().map(bits)));
    }
    Ok(())
}

#[test]
fn diffusion_tracks_temperature_scaled_current_and_its_sensitivities() -> Result<()> {
    let tt = 2e-7;
    let hz = 3e6;
    // Both below and above the conduction law's linear continuation at 80 VT.
    for bias in [0.48, 2.6] {
        let c = spice(&format!(
            "* diffusion\n.temp 65\nV1 a 0 DC {bias} AC 1\nD1 a 0 dm\n.model dm D(IS=1e-38 TT={tt})"
        ))?;
        let a = c.node("a").unwrap();
        let branch = c.branch("v1").unwrap();
        let mut x = c.initial();
        x[a.0] = bias;
        // At zero source branch current the node residual is the diode's DC current.
        close(c.charges(&x)?[a.0], tt * c.dc_residual(0., &x)?[a.0], 1e-12);
        let table = c.ac_sensitivity(&[hz], (branch, GROUND), &Backend::Auto)?;
        for name in ["d1.is", "d1.vt"] {
            let i = table.parameters.iter().position(|p| p.0 == name).unwrap();
            let dy = table.points[0].derivatives[i];
            close(dy.im, TAU * hz * tt * dy.re, 1e-10);
        }
    }
    Ok(())
}

#[test]
fn depletion_ac_partials_against_central_fd_across_knee() -> Result<()> {
    let hz = 2.5e6;
    let (vj, fc) = (0.8, 0.25);
    let knee = vj * fc;
    let mut worst = 0.0_f64;
    for m in [0.45, 1. - 1e-8, 1., 1. + 1e-8] {
        let nominal = [3e-12, vj, m];
        for bias in [-0.65, 0., knee - 1e-5, knee, knee + 1e-5, 0.43] {
            let make = |[cjo, vj, m]: [f64; 3]| {
                parse_netlist(&format!(
                    "* biased varactor\nV1 a k DC {bias} AC 0.8 31\nV2 k 0 0.125\n\
                     D1 a k dm\n.model dm D(IS=1e-15 CJO={cjo} VJ={vj} M={m} FC={fc} TT=3n)"
                ))
            };
            let c = make(nominal)?;
            let branch = c.branch("v1").unwrap();
            let table = c.ac_sensitivity(&[hz], (branch, GROUND), &Backend::Auto)?;
            for (i, name) in ["d1.cjo", "d1.vj", "d1.m"].iter().enumerate() {
                let column = table.parameters.iter().position(|p| p.0 == *name).unwrap();
                assert_eq!(table.parameters[column].1, nominal[i]);
                let adj = table.points[0].derivatives[column];
                let step = nominal[i] * 4e-7;
                let mut hi = nominal;
                let mut lo = nominal;
                hi[i] += step;
                lo[i] -= step;
                let current = |p| -> Result<Complex64> {
                    Ok(make(p)?
                        .map_ac_frequencies(&[hz], None, 1, &Backend::Auto, |p| p.x[branch.0])?[0])
                };
                let fd = (current(hi)? - current(lo)?) * (1. / (hi[i] - lo[i]));
                if bias == 0. && i != 0 {
                    assert_eq!(adj, Complex64::default());
                    assert_eq!(fd, Complex64::default());
                } else {
                    let rel = (adj - fd).abs() / fd.abs();
                    assert!(
                        rel < 1e-6,
                        "{name} bias={bias} m={m} adj={adj:?} fd={fd:?} rel={rel:e}"
                    );
                    worst = worst.max(rel);
                }
            }
        }
    }
    println!("Maximum relative error of varactor AC partials = {worst:e}");
    Ok(())
}

#[test]
fn diode_model_aliases_and_extreme_depletion_parameters() -> Result<()> {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let charge = |model: &str, v: f64| -> Result<f64> {
            let c = build(&format!("* diode\nD1 a 0 dm\n.model dm D({model})"))?;
            let a = c.node("a").unwrap().0;
            let mut x = c.initial();
            x[a] = v;
            Ok(c.charges(&x)?[a])
        };
        assert_eq!(
            charge("CJO=2p VJ=.7 M=.4", -0.2)?,
            charge("CJ0=2p PB=.7 MJ=.4", -0.2)?
        );
        assert!(charge("CJOO=1p", 0.)
            .unwrap_err()
            .to_string()
            .contains("cjoo"));
        close(charge("CJO=2 VJ=1e308 M=1", -1.)?, -2., 1e-13);
        close(
            charge("CJO=1e-300 VJ=1 M=1100", 0.5)?,
            (1099. * 2_f64.ln() - 300. * 10_f64.ln() - 1099_f64.ln()).exp(),
            1e-12,
        );
    }
    Ok(())
}
