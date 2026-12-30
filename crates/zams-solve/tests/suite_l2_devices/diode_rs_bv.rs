use zams_solve::{linear::Backend, *};

fn spice(deck: &str) -> Result<Circuit> {
    // These decks contain only built-in devices.
    unsafe { parse_spice_str(deck, None)?.build_circuit() }
}

fn close(actual: f64, expected: f64, relative: f64) {
    assert!(
        (actual - expected).abs() <= relative * expected.abs(),
        "actual {actual:e}, expected {expected:e}, relative tolerance {relative:e}"
    );
}

#[test]
fn first_model_and_first_parameter_determine_diode_bias() -> Result<()> {
    let circuit = "* first model\nV1 in 0 1\nR1 in a 1k\nD1 a 0 dd";
    let duplicate = format!("{circuit}\n.model dd d(is=1e-14)\n.MODEL DD D(IS=1e-12)");
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let err = build(&duplicate).unwrap_err().to_string();
        assert!(err.contains("<input>:6: duplicate .model dd"), "{err}");
        assert!(err.contains("first defined at <input>:5"), "{err}");

        let repeated = format!("{circuit}\n.model dd d(is=1e-14 IS=1e-12)");
        let err = build(&repeated).unwrap_err().to_string();
        assert_eq!(err, "<input>:5: .model dd: duplicate model parameter is");

        let mut reference = None;
        for card in ["d(is=1e-14)", "D IS=1e-14"] {
            let c = build(&format!("{circuit}\n.model dd {card}"))?;
            for workers in [1, 4, 20] {
                c.set_osdi_workers(workers);
                let a = c.dc(0., &Backend::Auto)?[c.node("a").unwrap().0];
                assert!((a - 0.629).abs() < 0.001, "{a}");
                assert_eq!(*reference.get_or_insert(a.to_bits()), a.to_bits());
            }
        }
    }
    Ok(())
}

#[test]
fn first_local_model_shadows_parent_in_each_instance() -> Result<()> {
    let deck = "* scoped models
        .model dd d(is=1e-12)
        .subckt cell a
        D1 a 0 dd
        .model DD d(is=1e-14)
        .ends
        V1 in 0 1
        R1 in a 1k
        R2 in b 1k
        R3 in c 1k
        X1 a cell
        X2 b cell
        Dtop c 0 dd";
    let duplicate = deck.replace(".ends", ".model dd d(is=1e-12)\n.ends");
    let err = parse_spice_str(&duplicate, None).unwrap_err().to_string();
    assert!(err.contains("<input>:6: duplicate .model dd"), "{err}");
    assert!(err.contains("first defined at <input>:5"), "{err}");

    let c = spice(deck)?;
    let solve = |workers| -> Result<_> {
        c.set_osdi_workers(workers);
        let x = c.dc(0., &Backend::Auto)?;
        let [a, b, top] = ["a", "b", "c"].map(|name| x[c.node(name).unwrap().0]);
        assert!(
            (a - 0.629).abs() < 0.001 && (top - 0.517).abs() < 0.001,
            "{x:?}"
        );
        assert_eq!(a.to_bits(), b.to_bits());
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(solve(1)?, solve(20)?);
    Ok(())
}

#[test]
fn breakdown_current_and_slope_at_the_intrinsic_junction() -> Result<()> {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        for (bv, params, ibv) in [
            (5.6, "IS=1p IBV=100u", 1e-4),
            (75., "IS=1f", 1e-3), // default IBV, BV/VT exceeds exp's range
            (0.03, "IS=80u IBV=100u", 1e-4), // substantial leakage at -BV
        ] {
            let c = build(&format!(
                "* breakdown\nV1 a k -{bv} AC 1\nV2 k 0 0.25\nD1 a k z\n.model z D(BV={bv} {params})"
            ))?;
            let a = c.node("a").unwrap().0;
            let k = c.node("k").unwrap().0;
            let branch = c.branch("v1").unwrap().0;
            close(c.dc(0., &Backend::Auto)?[branch], ibv, 0.01);
            let current = |v| -> Result<f64> {
                let mut x = c.initial();
                x[k] = 0.25;
                x[a] = x[k] + v;
                Ok(c.dc_residual(0., &x)?[a])
            };
            assert_eq!(current(0.)?, 0.);
            let h = 1e-6;
            let g = (current(-bv + h)? - current(-bv - h)?) / (2. * h);
            assert!(g > 0.);
            let ac = c.map_ac_frequencies(&[1e3], None, 1, &Backend::Auto, |p| p.x[branch])?;
            close(-ac[0].re, g, 2e-8);
            assert!(current(-bv - 100.)?.is_finite());
        }
    }
    Ok(())
}

#[test]
fn low_bv_is_continuous_and_solves_a_microamp_reverse_bias() -> Result<()> {
    let vt = 1.380649e-23 / 1.602176634e-19 * 300.15;
    for level in ["", "level=1"] {
        let deck = format!(
            "* low BV\nI1 0 k 1u\nD1 0 k dz\n.model dz D(IS=1e-14 N=1 BV=0.2 IBV=1m {level})"
        );
        for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
            let c = build(&deck)?;
            let k = c.node("k").unwrap().0;
            let current = |bias| -> Result<_> {
                let mut x = c.initial();
                x[k] = bias;
                Ok(c.dc_residual(0., &x)?[k] + 1e-6)
            };
            let left = current(3. * vt - 1e-9)?;
            let right = current(3. * vt + 1e-9)?;
            assert!(
                left > 8e-6 && (right - left).abs() < 1e-12,
                "{left} {right}"
            );
            close(current(0.2)?, 1e-3, 1e-8);
            // Invert the calibrated exponential. IS and GMIN together
            // contribute less than 0.1 pA at this bias.
            let expected = vt * (1e-3 * (0.2_f64 / vt).exp_m1()).ln_1p();
            close(c.dc(0., &Backend::Auto)?[k], expected, 1e-6);
        }
    }
    Ok(())
}

#[test]
fn zero_rs_preserves_legacy_topology_and_results_bit_for_bit() -> Result<()> {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let run = |rs| -> Result<_> {
            let c = build(&format!(
                "* zero RS\nV1 in 0 0.8 AC 1\nR1 in a 33\nD1 a 0 dm\n.model dm D(IS=1p CJO=2p TT=1n {rs})"
            ))?;
            assert_eq!(c.initial().len(), 3);
            let a = c.node("a").unwrap();
            let dc = c.dc(0., &Backend::Auto)?;
            let mut bits: Vec<_> = dc
                .iter()
                .chain(&c.charges(&dc)?)
                .map(|v| v.to_bits())
                .collect();
            let ac = c.map_ac_frequencies(&[3e6], None, 1, &Backend::Auto, |p| p.x[a.0])?;
            bits.extend([ac[0].re.to_bits(), ac[0].im.to_bits()]);
            let noise = c.ranked_noise_sweep(&[3e6], (a, GROUND), "v1", 10, 1, &Backend::Auto)?;
            assert_eq!(noise[0].contributors.len(), 2);
            bits.push(noise[0].point.output_psd.to_bits());
            Ok(bits)
        };
        assert_eq!(run("RS=0")?, run("")?);
    }
    Ok(())
}

#[test]
fn series_resistance_matches_explicit_resistor_in_dc_ac_and_noise() -> Result<()> {
    let rs = 47.;
    for (v, expected) in [(0.9, None), (-5.6 - 1e-3 * rs, Some(1e-3))] {
        let run = |topology, rs_param| -> Result<_> {
            let c = spice(&format!(
                "* series diode\n.temp 65\nV1 a k {v} AC 1\nV2 k 0 0.125\n{topology}\n.model z D(IS=1p CJO=2p TT=5n BV=5.6 IBV=1m {rs_param})"
            ))?;
            assert_eq!(c.initial().len(), 5);
            let branch = c.branch("v1").unwrap();
            let current = c.dc(0., &Backend::Auto)?[branch.0];
            let ac =
                c.map_ac_frequencies(&[0., 5e8], None, 1, &Backend::Auto, |p| p.x[branch.0])?;
            let noise =
                c.ranked_noise_sweep(&[5e8], (branch, GROUND), "v1", 10, 1, &Backend::Auto)?;
            let series_noise = noise[0]
                .contributors
                .iter()
                .find(|(name, _)| matches!(name.as_ref(), "d1.rs" | "r1"))
                .unwrap()
                .1;
            assert_eq!(noise[0].contributors.len(), 2);
            // A series voltage source with PSD 4kTR drives the terminal admittance.
            close(
                series_noise,
                4. * 1.380649e-23 * 338.15 * rs * (ac[1].re.powi(2) + ac[1].im.powi(2)),
                1e-8,
            );
            Ok((current, ac, noise[0].point.output_psd))
        };
        let (current, ac, psd) = run("D1 a k z", "RS=47")?;
        if let Some(i) = expected {
            close(current, i, 0.01);
        }
        let (reference, y, noise) = run("R1 a j 47\nD1 j k z", "")?;
        close(current, reference, 1e-9);
        for (a, b) in ac.iter().zip(y) {
            close(a.re, b.re, 1e-8);
            close(a.im, b.im, 1e-8);
        }
        close(psd, noise, 1e-8);
    }
    Ok(())
}

#[test]
fn invalid_parasitics_are_rejected() {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        for bad in ["RS=-1", "BV=0", "BV=-5", "BV=5 IBV=-1p", "IBV=-1u"] {
            assert!(
                build(&format!("* bad model\nD1 a 0 z\n.model z D({bad})")).is_err(),
                "{bad}"
            );
        }
    }
}

#[test]
fn reverse_bias_sensitivities_follow_the_calibrated_current() -> Result<()> {
    // Use a low BV so both reverse leakage and avalanche affect the derivatives.
    check_breakdown_partials([8e-6, 0.03, 47.], -0.038, 0.035, 1e-4)
}

#[test]
fn level_one_avalanche_onset_partials_match_finite_differences() -> Result<()> {
    check_breakdown_partials([1e-7, 0.027, 47.], -40., 40., 5e-4)?;
    let vt = 1.380649e-23 / 1.602176634e-19 * 300.15;
    // Inside the handover and the gain-limited N=2 iteration, respectively.
    let ibv = 1e-5 * (2.5_f64.exp_m1() + 3.5);
    check_breakdown_partials([1e-5, vt, 47.], -0.15, 6. * vt, ibv)?;
    check_breakdown_partials([1e-5, 2. * vt, 47.], -0.45, 0.5, 1e-5 * (0.5 / vt + 0.5))
}

fn check_breakdown_partials(params: [f64; 3], bias: f64, bv: f64, ibv: f64) -> Result<()> {
    let build = |[isat, vt, rs]: [f64; 3]| {
        parse_netlist(&format!(
            "* reverse bias\nV1 a 0 {bias} AC 1\nD1 a 0 z\n.model z D(IS={isat} N={} RS={rs} BV={bv} IBV={ibv})",
            vt / (1.380649e-23 / 1.602176634e-19 * 300.15)
        ))
    };
    let c = build(params)?;
    let branch = c.branch("v1").unwrap();
    let out = (branch, GROUND);
    let backend = Backend::Auto;
    let dc = c.dc_sensitivity(out, &backend)?;
    let ac = c.ac_sensitivity(&[1e3], out, &backend)?;
    let sample = |params| -> Result<_> {
        let c = build(params)?;
        Ok((
            c.dc(0., &backend)?[branch.0],
            c.map_ac_frequencies(&[1e3], None, 1, &backend, |p| p.x[branch.0].re)?[0],
        ))
    };
    for (j, label) in ["d1.is", "d1.vt", "d1.rs"].into_iter().enumerate() {
        let h = params[j] * 1e-5;
        let mut perturbed = params;
        perturbed[j] += h;
        let hi = sample(perturbed)?;
        perturbed[j] = params[j] - h;
        let lo = sample(perturbed)?;
        for (table, derivative) in [(&dc, hi.0 - lo.0), (&ac, hi.1 - lo.1)] {
            let i = table
                .parameters
                .iter()
                .position(|(name, _)| name == label)
                .unwrap();
            close(
                table.points[0].derivatives[i].re,
                derivative / (2. * h),
                1e-5,
            );
        }
    }
    Ok(())
}

#[test]
fn series_resistor_drives_the_seeded_transient_noise_stream() -> Result<()> {
    let run = |topology, rs_param, seed| -> Result<_> {
        let c = parse_netlist(&format!(
            "* noisy junction\nV1 a 0 0.45\n{topology}\n.model z D(IS=1p CJO=100p {rs_param})"
        ))?;
        let branch = c.branch("v1").unwrap();
        let step = 1e-9;
        let config = Config {
            method: Method::SpiceTrap,
            white_noise_seed: seed,
            initial_step: step,
            max_step: step,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let mut samples = Vec::new();
        for n in 1..=16 {
            sim.advance(f64::from(n) * step)?;
            samples.push(sim.voltage(branch).to_bits());
        }
        Ok(samples)
    };
    let noisy = run("D1 a 0 z", "RS=50", Some(42))?;
    assert_eq!(noisy, run("R1 a j 50\nD1 j 0 z", "", Some(42))?);
    assert_ne!(noisy, run("D1 a 0 z", "RS=50", None)?);
    Ok(())
}

#[test]
fn diode_flicker_uses_bias_current_and_frequency() -> Result<()> {
    for build in [parse_netlist as fn(&str) -> Result<Circuit>, spice] {
        let c = build("* flicker\nV1 a 0 .45 AC 1\nD1 a 0 z\n.model z D(IS=1p KF=1e-12 AF=1.5)")?;
        let branch = c.branch("v1").unwrap();
        let current = c.dc(0., &Backend::Auto)?[branch.0].abs();
        let points =
            c.ranked_noise_sweep(&[10., 100.], (branch, GROUND), "v1", 1, 1, &Backend::Auto)?;
        for p in points {
            let expected =
                2. * 1.602176634e-19 * current + 1e-12 * current.powf(1.5) / p.point.frequency_hz;
            close(p.point.output_psd, expected, 1e-7);
            assert_eq!(p.contributors[0].0.as_ref(), "d1");
        }
        let config = Config {
            method: Method::SpiceTrap,
            white_noise_seed: Some(1),
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        assert!(sim.advance(1e-9).unwrap_err().to_string().contains("KF"));
        for aliases in ["CJO=1p CJ0=2p", "PB=1 VJ=2", "MJ=.4 M=.5"] {
            let result = build(&format!("* duplicate\nD1 a 0 z\n.model z D({aliases})"));
            assert!(
                result.err().unwrap().to_string().contains("duplicate"),
                "{aliases}"
            );
        }
    }
    Ok(())
}

#[test]
fn white_noise_uses_separate_resistor_and_intrinsic_junction_rows() -> Result<()> {
    let c = parse_netlist("* series\nD1 a k z\n.model z D(IS=1p RS=47)")?;
    let a = c.node("a").unwrap();
    let k = c.node("k").unwrap();
    let j = c.diode_anode(0);
    assert!(j != a && j != k);
    let mut bias = c.initial();
    // A transient stage need not balance the resistor and conduction currents.
    // At zero junction voltage the shot density vanishes even with a drop across RS.
    bias[a.0] = 0.6;
    let sample = |x: &[f64]| c.diode_white_noise(0, x).collect::<Vec<_>>();
    let zero = sample(&bias);
    assert_eq!((zero[0].0, zero[0].1), (a, j));
    assert_eq!((zero[1].0, zero[1].1, zero[1].2), (j, k, 0.));
    close(zero[0].2, 4. * 1.380649e-23 * 300.15 / 47., 1e-12);
    bias[j.0] = 0.2;
    let biased = sample(&bias);
    close(
        biased[1].2,
        2. * 1.602176634e-19 * 1e-12 * (0.2_f64 / 0.02585).exp_m1(),
        1e-12,
    );
    Ok(())
}

#[test]
fn compact_and_hierarchical_diodes_scale_from_nominal_temperature() -> Result<()> {
    for args in ["dm", "2e-14 .03", ""] {
        let current = |build: fn(&str) -> Result<Circuit>, temp| -> Result<f64> {
            let deck = format!("* hot diode\nV1 a 0 .4\nD1 a 0 {args}\n.temp {temp}\n.options tnom=20\n.model dm D(IS=2e-14 N=1.3 TNOM=35 EG=1.05 XTI=2)");
            let c = build(&deck)?;
            Ok(c.dc(0., &Backend::Auto)?[c.branch("v1").unwrap().0])
        };
        let cold = current(parse_netlist, 20)?;
        let hot = current(parse_netlist, 80)?;
        assert!(hot.abs() > 2. * cold.abs());
        close(hot, current(spice, 80)?, 1e-12);
        close(cold, current(spice, 20)?, 1e-12);
    }
    Ok(())
}
