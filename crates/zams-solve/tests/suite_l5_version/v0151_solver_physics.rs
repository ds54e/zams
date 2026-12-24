//! Analytical device laws and ngspice-47 bias oracles.
use std::f64::consts::TAU;
use zams_solve::{
    linear::Backend, parse_netlist, parse_spice_str, Circuit, Complex64, Node, Result, GROUND,
};

const K: f64 = 1.380649e-23;
const Q: f64 = 1.602176634e-19;
const T: f64 = 300.15;
const VT: f64 = (K / Q) * T;
const HZ: f64 = 1e6;

fn deck(cards: &str) -> Result<Circuit> {
    let d = parse_spice_str(cards, None)?;
    assert!(d.libraries.is_empty());
    // SAFETY: all fixtures below contain only built-in devices.
    unsafe { d.build_circuit() }
}

fn near(actual: f64, expected: f64, rel: f64) {
    assert!(
        (actual - expected).abs() <= rel * expected.abs(),
        "{actual:e} vs {expected:e}"
    );
}

fn one_ulp(a: f64, b: f64) {
    assert!(
        a.is_finite() && b.is_finite() && (a == b || a.to_bits().abs_diff(b.to_bits()) <= 1),
        "{a:e} vs {b:e}"
    );
}

fn ac(c: &Circuit, row: Node) -> Result<Complex64> {
    let run = |workers| {
        c.map_ac_frequencies(
            &[HZ, HZ * 2., HZ * 3.],
            None,
            workers,
            &Backend::Auto,
            |p| p.x[row.0],
        )
    };
    let serial = run(1)?;
    for workers in [2, 4, 20] {
        for (x, y) in serial.iter().zip(run(workers)?) {
            assert_eq!(
                [x.re, x.im].map(f64::to_bits),
                [y.re, y.im].map(f64::to_bits)
            );
        }
    }
    Ok(serial[0])
}

#[test]
fn forward_diode_parallel_current_charge_noise_and_sensitivities() -> Result<()> {
    let tt = 1e-9;
    for isat in [1e-35, 2e-35, 1e-30, 1e-20, 1e-14] {
        let bias = VT * (1_f64 + 87. / isat).ln();
        let bias = if isat == 1e-35 { 2.2 } else { bias };
        let current = 2. * isat * (bias / VT).exp_m1();
        let g = 2. * isat / VT * (bias / VT).exp();
        let run = |instances: &str| -> Result<_> {
            let c = parse_netlist(&format!("* diode\n.temp 27\n.options gmin=0\nV1 a 0 {bias} ac 1\n.model dm d(is={isat} tt={tt})\n{instances}"))?;
            let (a, branch) = (c.node("a").unwrap(), c.branch("v1").unwrap());
            let x = c.dc(0., &Backend::Auto)?;
            let y = ac(&c, branch)?;
            let noise = c.noise_sweep(&[HZ], (branch, GROUND), "v1", &Backend::Auto)?[0];
            let dc = c.dc_sensitivity((branch, GROUND), &Backend::Auto)?;
            let small = c.ac_sensitivity(&[HZ], (branch, GROUND), &Backend::Auto)?;
            let derivative = |suffix: &str, table: &zams_solve::SensitivityTable| {
                table
                    .parameters
                    .iter()
                    .zip(&table.points[0].derivatives)
                    .filter(|((key, _), _)| key.ends_with(suffix))
                    .fold(Complex64::default(), |sum, (_, &v)| sum + v)
            };
            let di = derivative(".is", &dc);
            let dg = derivative(".is", &small);
            let dvt = derivative(".vt", &dc);
            let dgvt = derivative(".vt", &small);
            Ok([
                -x[branch.0],
                c.charges(&x)?[a.0],
                -y.re,
                -y.im,
                noise.output_psd,
                noise.input_psd,
                -di.re,
                -dg.re,
                -dg.im,
                dvt.re,
                dgvt.re,
            ])
        };
        let multiple = run("D1 a 0 dm m=2")?;
        let parallel = run("D1 a 0 dm\nD2 a 0 dm")?;
        let wt = TAU * HZ * tt;
        let shot = 2. * Q * current;
        for ((a, b), expected) in multiple.into_iter().zip(parallel).zip([
            current,
            tt * current,
            g,
            wt * g,
            shot,
            shot / (g * g * (1. + wt * wt)),
            current / isat,
            g / isat,
            wt * g / isat,
            g * bias / VT,
            g * (1. + bias / VT) / VT,
        ]) {
            one_ulp(a, b);
            near(a, expected, 2e-12);
        }
    }
    Ok(())
}

#[test]
fn finite_shockley_current_above_eighty_thermal_voltages_and_series_load() -> Result<()> {
    for build in [deck, parse_netlist] {
        for (voltage, resistance) in [(2.2, 0.), (2.5, 0.05)] {
            let c = build(&format!("* forward\n.temp 27\n.options gmin=0 reltol=1e-11 vntol=1e-13\nV1 a 0 {voltage}\nD1 a 0 dm\n.model dm d(is=2e-35 rs={resistance})"))?;
            let x = c.dc(0., &Backend::Auto)?;
            let current = -x[c.branch("v1").unwrap().0];
            near(
                current,
                if resistance == 0. {
                    174.15397963924417
                } else {
                    7.6187935328221865
                },
                1e-12,
            );
            near(
                current,
                2e-35 * ((voltage - resistance * current) / VT).exp_m1(),
                1e-11,
            );
        }
    }
    Ok(())
}

#[test]
fn bjt_and_mos1_bulk_junctions_scale_after_evaluation() -> Result<()> {
    for isat in [1e-35, 2e-35, 1e-20, 1e-14] {
        for (model, device, voltage, vt, sign) in [
            ("npn", "c b 0 c qm", "Vc c 0 2.2 ac 1", VT, -1.),
            (
                "nmos level=1",
                "c 0 b b qm",
                "Vc c 0 0",
                T * (1.38064852e-23 / 1.6021766208e-19),
                1.,
            ),
        ] {
            let kind = if model == "npn" { "Q" } else { "M" };
            let run = |copies| -> Result<_> {
                let second = if copies == 2 {
                    " m=2".into()
                } else {
                    format!("\n{kind}2 {device}")
                };
                let c = parse_netlist(&format!("* junctions\n.options gmin=0\n{voltage}\nVb b 0 2.2 ac 1\n.model qm {model} is={isat}\n{kind}1 {device}{second}"))?;
                let row = c.branch("vc").unwrap();
                let x = c.dc(0., &Backend::Auto)?;
                Ok([sign * x[row.0], sign * ac(&c, row)?.re])
            };
            let scaled = run(2)?;
            let pair = run(1)?;
            for ((a, b), expected) in scaled.into_iter().zip(pair).zip([
                2. * isat * (2.2 / vt).exp_m1(),
                2. * isat / vt * (2.2 / vt).exp(),
            ]) {
                one_ulp(a, b);
                near(a, expected, 1e-12);
            }
        }
    }
    Ok(())
}

#[test]
fn local_johnson_temperature_is_independent_of_resistance_scaling() -> Result<()> {
    for build in [parse_netlist, deck] {
        for (args, resistance) in [
            ("1k dtemp=300", 1e3),
            ("rm dtemp=300", 1e3),
            ("film l=20u w=2u dtemp=300", 1e3),
            ("1k m=4 dtemp=300", 250.),
            ("rm dtemp=300 m=4", 250.),
            ("1k temp=327", 1e3),
            ("1k dtemp=300 tc1=0.001", 1300.),
            ("1k rm temp=127 dtemp=200", 1e3),
        ] {
            let c = build(&format!(
                "* thermal\n.temp 27\n.model rm r(res=1k)\n.model film r(rsh=100)\nR1 a 0 {args}\nI1 0 a ac 1"
            ))?;
            let out = c.node("a").unwrap();
            near(ac(&c, out)?.re, resistance, 1e-14);
            let p = c.noise_sweep(&[HZ], (out, GROUND), "i1", &Backend::Auto)?[0];
            near(p.input_psd, 4. * K * (T + 300.) / resistance, 1e-14);
            near(p.output_psd, 4. * K * (T + 300.) * resistance, 1e-14);
        }
    }
    Ok(())
}

#[test]
fn ngspice_47_collector_pullup_includes_substrate_gmin() -> Result<()> {
    for build in [parse_netlist, deck] {
        for (sub, expected, ac_gain) in [("0", 0.6666, 1. / 3.), ("c", 0.9999, 0.5)] {
            for (options, dc, gain) in [
                ("", expected, ac_gain),
                (".options gmin=1e-12", expected, ac_gain),
                (".options gmin=0", 1.9998, 1.),
            ] {
                let c = build(&format!("* ngspice-47 bjtload.c 485-502\n{options}\nV1 a 0 2 ac 1\nR1 a c 1t\nQ1 c 0 0 {sub} qm\n.model qm npn(is=1e-16)"))?;
                let out = c.node("c").unwrap();
                near(c.dc(0., &Backend::Auto)?[out.0], dc, 1e-10);
                near(ac(&c, out)?.re, gain, 1e-10);
            }
        }
    }
    Ok(())
}

#[test]
fn both_readers_share_solver_defaults_and_overrides() -> Result<()> {
    for build in [parse_netlist, deck] {
        for (opts, expected) in [
            ("", [1e-4, 1e-12, 1e-6]),
            (
                ".param eps=1e-8\n.option reltol={eps * 2} vntol=eps",
                [2e-8, 1e-12, 1e-8],
            ),
            (
                ".options reltol=3e-7 abstol=4e-15 vntol=5e-9",
                [3e-7, 4e-15, 5e-9],
            ),
        ] {
            let c = build(&format!("* options\n{opts}\nR1 a 0 1k"))?;
            assert_eq!(c.newton_tolerances(), expected);
        }
        for key in ["reltol", "abstol", "vntol"] {
            assert!(build(&format!("* invalid\n.options {key}=0\nR1 a 0 1k")).is_err());
        }
    }
    Ok(())
}

#[test]
fn noise_power_and_input_referral_survive_extreme_gains() -> Result<()> {
    for (r, gm) in [(1e-200, 1e200), (1e200, 1e-200)] {
        let c = parse_netlist(&format!(
            "Vin a 0 ac 1\nG1 0 out a 0 {gm:e}\nR1 out 0 {r:e}\nItest 0 out 0"
        ))?;
        let out = c.node("out").unwrap();
        near(ac(&c, out)?.re, 1., 1e-14);
        for (source, input_psd) in [("vin", 4. * K * T * r), ("itest", 4. * K * T / r)] {
            let expected = 4. * K * T * r;
            let p = c.noise_sweep(&[HZ], (out, GROUND), source, &Backend::Auto)?[0];
            near(p.output_psd, expected, 1e-13);
            near(p.input_psd, input_psd, 1e-13);
            for workers in 1..=20 {
                for point in c.ranked_noise_sweep(
                    &[HZ; 24],
                    (out, GROUND),
                    source,
                    1,
                    workers,
                    &Backend::Auto,
                )? {
                    assert_eq!(point.point.output_psd.to_bits(), p.output_psd.to_bits());
                    assert_eq!(point.point.input_psd.to_bits(), p.input_psd.to_bits());
                    assert_eq!(point.contributors[0].1.to_bits(), p.output_psd.to_bits());
                }
            }
        }
    }
    Ok(())
}

#[test]
fn lateral_pnp_substrate_shunts_the_intrinsic_base() -> Result<()> {
    for (sub, count) in [("0", 4.), ("b", 3.)] {
        let c = parse_netlist(&format!(
            "V1 a 0 2 ac 1\nR1 a b 1t\nQ1 0 b 0 {sub} qm\n.model qm pnp(is=1e-16 bf=100 br=1)"
        ))?;
        let base = c.node("b").unwrap();
        // The pull-up and the two intrinsic junctions each contribute 1 pS.
        // Grounding the lateral substrate contributes one additional pS.
        let expected = (2. - 1e-4 * (1. + 1. / 100.)) / count;
        near(c.dc(0., &Backend::Auto)?[base.0], expected, 2e-10);
        near(ac(&c, base)?.re, 1. / count, 2e-10);
    }
    Ok(())
}

#[test]
fn scaled_exponential_survives_overflow_of_the_unweighted_exponential() -> Result<()> {
    let mut b = zams_solve::CircuitBuilder::new();
    let a = b.node("a");
    let isat = 1e-315;
    let vt = 0.03125;
    b.diode(a, GROUND, isat, vt);
    let c = b.build()?;
    let mut x = c.initial();
    x[a.0] = 720. * vt;
    let expected = (isat * 360_f64.exp()) * 360_f64.exp();
    near(c.dc_residual(0., &x)?[a.0], expected, 1e-13);
    Ok(())
}

#[test]
fn local_temperature_survives_hierarchy_and_stays_local() -> Result<()> {
    let c = parse_netlist(
        ".subckt cell a\n.model film r(res=4k)\nRhot a 0 film m=2 dtemp=300\n.ends
         X1 a cell m=2\nRcold a 0 1k\nI1 0 a ac 1",
    )?;
    let out = (c.node("a").unwrap(), GROUND);
    let ranked = c.ranked_noise_sweep(&[HZ], out, "i1", 2, 1, &Backend::Auto)?;
    let p = &ranked[0];
    for ((_, psd), temp) in p.contributors.iter().zip([T + 300., T]) {
        near(*psd, 4. * K * temp / 1e3 * 500_f64.powi(2), 1e-14);
    }
    near(p.point.input_psd, 4. * K * (2. * T + 300.) / 1e3, 1e-14);
    Ok(())
}

#[test]
fn multiplied_bjt_includes_shunts_diffusion_and_shot_noise() -> Result<()> {
    let run = |instances: &str| -> Result<_> {
        let c = parse_netlist(&format!(
            "Vc c 0 1\nVb b 0 0.62 ac 1\n.model qm npn(is=1f bf=80 tf=1n)\n{instances}"
        ))?;
        let row = c.branch("vc").unwrap();
        let base = c.node("b").unwrap();
        let x = c.dc(0., &Backend::Auto)?;
        let noise = c.noise_sweep(&[HZ], (row, GROUND), "vb", &Backend::Auto)?[0];
        let y = ac(&c, row)?;
        Ok([-x[row.0], c.charges(&x)?[base.0], -y.re, noise.output_psd])
    };
    let scaled = run("Q1 c b 0 qm m=2")?;
    let pair = run("Q1 c b 0 qm\nQ2 c b 0 qm")?;
    let forward = 1e-15 * (0.62 / VT).exp_m1();
    let reverse = 1e-15 * (-0.38 / VT).exp_m1();
    let collector = forward - 2. * reverse;
    for ((a, b), expected) in scaled.into_iter().zip(pair).zip([
        2. * (collector + 1.38e-12),
        2. * 1e-9 * forward,
        2. * (1e-15 / VT * ((0.62 / VT).exp() - 2. * (-0.38 / VT).exp()) - 1e-12),
        2. * 2. * Q * collector,
    ]) {
        one_ulp(a, b);
        near(a, expected, 1e-12);
    }
    Ok(())
}

#[test]
fn zero_start_rc_ladders_propagate_through_subnormal_tails() -> Result<()> {
    use zams_solve::{CircuitBuilder, Config, Method, Simulator, Source};

    let h = 2_f64.powi(-30);
    for (r, k) in [(1e3, 1.), (0.01, 1e6)] {
        for stages in [2000, 4000] {
            let mut builder = CircuitBuilder::new();
            let mut previous = builder.private_node();
            builder.voltage(previous, GROUND, Source::Pwl(vec![(0., 0.), (h, 1.)]));
            let mut nodes = Vec::with_capacity(stages);
            for _ in 0..stages {
                let node = builder.private_node();
                builder.resistor(previous, node, r);
                builder.capacitor(node, GROUND, k * h / r);
                nodes.push(node);
                previous = node;
            }
            let config = Config {
                method: Method::BackwardEuler,
                adaptive: false,
                initial_step: h,
                max_step: h,
                ..Config::default()
            };
            let mut sim = Simulator::new(builder.build()?, config, vec![], false)?;
            assert!(sim.x.iter().all(|&v| v == 0.));
            // k = RC/h. Each step solves d*v_i - v_(i-1) - v_(i+1) = k*v_i(old).
            // The decaying root times a polynomial solves the recurrence up to
            // the open-end reflection, below binary64 range at these taps.
            let d = 2. + k;
            let root = (d * d - 4_f64).sqrt();
            let ratio = 2. / (d + root);
            let alpha = k / root;
            let beta = alpha * alpha / 2.;
            for step in 1..=3 {
                let end = f64::from(step) * h;
                sim.step(end)?;
                assert_eq!(sim.time, end);
                assert!(sim.x.iter().all(|v| v.is_finite()));
                assert!(nodes.iter().any(|&n| sim.voltage(n).is_subnormal()));
                assert_eq!(sim.voltage(previous), 0.);
                for tap in [1, 2, 10, 50] {
                    let i = f64::from(tap);
                    let expected = ratio.powi(tap)
                        * match step {
                            1 => 1.,
                            2 => 1. + alpha * i,
                            _ => 1. + (alpha + d * beta / root) * i + beta * i * i,
                        };
                    let actual = sim.voltage(nodes[tap as usize - 1]);
                    assert!(
                        (actual / expected - 1.).abs() < 1e-11,
                        "{stages} stages, step {step}, tap {tap}: {actual:e} vs {expected:e}"
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn singular_block_is_rejected_even_below_the_backward_error_floor() {
    use zams_solve::linear::{solve, Matrix};

    for scale in [1., 1e-300] {
        // An independent driven row cannot hide the floating two-node block,
        // even with a consistent load on that block.
        let mut a = Matrix::new(3);
        a.add(0, 0, 1.);
        a.add(1, 1, scale);
        a.add(1, 2, -scale);
        a.add(2, 1, -scale);
        a.add(2, 2, scale);
        for backend in [Backend::Auto, Backend::Sparse] {
            let err = solve(&a, &[1., scale, -scale], &backend).unwrap_err();
            assert!(err.to_string().contains("singular"), "{scale:e}: {err}");
        }
    }
}

#[path = "../../../zams-osdi/tests/support/native.rs"]
mod native;

#[test]
fn bipolar_osdi_uses_native_tnom_unless_the_card_sets_it() -> Result<()> {
    let source = std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/support/mock_tnom.c");
    for model in ["vbic13", "hicumL2", "mextram504", "mos_probe"] {
        let lib = native::build_dir().join("tnom.osdi");
        native::compile(&source, &lib, &[&format!("-DMODEL_NAME=\"{model}\"")]);
        let mut cache = zams_solve::DeckModelCache::default();
        let (default, given) = if model == "mos_probe" {
            (50., 1.)
        } else {
            (27., 0.)
        };
        for (card, nominal, given) in [
            ("", default, given),
            ("tnom=35", 35., 1.),
            ("tref=36", 36., 1.),
            ("tr=37", 37., 1.),
        ] {
            let mut deck = parse_spice_str(
                &format!("temperature probe\n.options temp=27 tnom=50\nV1 p 0 1\nN1 p 0 dut\n.model dut {model}({card})"),
                None,
            )?;
            deck.libraries.push(lib.clone());
            // SAFETY: the only library is the local temperature fixture.
            let c = unsafe { deck.circuit_builder_cached(&mut cache)? }.build()?;
            for circuit in [c.worker_clone()?, c] {
                let x = circuit.dc(0., &Backend::Auto)?;
                assert_eq!(
                    circuit.dc_opvars(0, &x, ["given"])?,
                    [Some(given)],
                    "{model} {card}"
                );
                near(
                    -x[circuit.branch("v1").unwrap().0],
                    1e-3 / (1. + 0.004 * (27. - nominal)),
                    1e-12,
                );
            }
        }
    }
    Ok(())
}
