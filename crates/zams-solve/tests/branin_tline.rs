use zams_solve::{
    linear::Backend, parse_netlist, parse_spice_str, CircuitBuilder, Complex64, Config, Method,
    Result, Simulator, Source, Tline, GROUND,
};

#[test]
fn differential_dc_short_and_ideal_source_loop() -> Result<()> {
    let c = parse_netlist(
        "V1 in 0 4\nVref1 n 0 1\nVref2 m 0 -2\nT1 in n out m Z0=50 TD=1n\nR1 out m 300",
    )?;
    let x = c.dc(0., &Backend::Auto)?;
    assert!((x[c.node("out").unwrap().0] - 1.).abs() < 1e-12);
    assert!((x[c.branch("t1").unwrap().0] - 0.01).abs() < 1e-12);
    for drive in [0, 1] {
        let c = parse_netlist(&format!(
            "Vshort a b {drive}\nT1 a 0 b 0 Z0=50 TD=1n\nR1 a 0 1k"
        ))?;
        let msg = c.dc(0., &Backend::Auto).unwrap_err().to_string();
        assert!(
            msg.contains("Tline DC short") && msg.contains("vshort"),
            "{msg}"
        );
    }
    Ok(())
}

#[test]
fn exact_ac_and_dissipationless_noise() -> Result<()> {
    let deck = parse_spice_str("matched differential line\n.param freq=125meg\n.subckt cable a b c d\nT1 a b c d F={freq} NL=0.25 Z0=50\n.ends\nXline in n out m cable\nVbias n 0 1\nVbias2 m 0 -2\nVdrive src n AC 1\nRs src in 50\nRl out m 50", None)?;
    let c = unsafe { deck.build_circuit() }?;
    let frequencies = [0., 1., 12.345e6, 125e6, 250e6, 1.375e9, 2.54321e10];
    let out = c.node("out").unwrap();
    let ret = c.node("m").unwrap();
    for p in c.map_ac_frequencies(&frequencies, None, 2, &Backend::Auto, |p| p)? {
        let (sin, cos) = (-std::f64::consts::TAU * p.frequency_hz * 2e-9).sin_cos();
        assert!(((p.x[out.0] - p.x[ret.0]) * 2. - Complex64::new(cos, sin)).abs() < 1e-9);
    }

    let mut b = CircuitBuilder::new();
    let [p1, n1, p2, n2] = ["p1", "n1", "p2", "n2"].map(|name| b.node(name));
    b.voltage(n1, GROUND, Source::Dc(0.7));
    b.voltage(n2, GROUND, Source::Dc(-0.3));
    b.named_current("itest", n1, p1, Source::Dc(0.), Complex64::default())?;
    b.tline(Tline {
        p1,
        n1,
        p2,
        n2,
        z0: 50.,
        td: 2e-9,
    })?;
    // Unequal reference impedances exercise both reflection and cross covariance.
    b.rf_port(p1, n1, 37., 0.)?;
    b.rf_port(p2, n2, 81., 0.)?;
    let c = b.build()?;
    for n in c.noise_sweep(&frequencies[1..], (p2, n2), "itest", &Backend::Auto)? {
        assert_eq!((n.input_psd, n.output_psd), (0., 0.));
    }
    for p in c.port_sweep(&frequencies[1..], &Backend::Auto)? {
        for i in 0..2 {
            for j in 0..2 {
                let mut deficit = Complex64::new(f64::from(i == j), 0.);
                for k in 0..2 {
                    let s = p.s[j][k];
                    deficit -= p.s[i][k] * Complex64::new(s.re, -s.im);
                }
                assert!(deficit.abs() < 1e-12);
                assert_eq!(p.c_b[i][j], Complex64::default());
            }
        }
    }
    Ok(())
}

#[test]
fn reflection_lattice_and_replay() -> Result<()> {
    // Zs=25, Z0=50, Zl=150: transmitted launch 2/3, reflection
    // coefficients -1/3 and +1/2. Each round trip multiplies a wave by -1/6.
    let c = parse_netlist(
        "Vdrive src 0 PWL(0 0 0.25 0 0.375 1)\nRs src a 25\nT1 a 0 b 0 Z0=50 TD=1\nRl b 0 150",
    )?;
    let (a, b) = (c.node("a").unwrap(), c.node("b").unwrap());
    let mut sim = Simulator::new(
        c,
        Config {
            initial_step: 2.5,
            max_step: 2.5,
            adaptive: false,
            tral: Some(Default::default()),
            ..Default::default()
        },
        vec![],
        true,
    )?;
    assert!(sim.circuit.has_delay_history() && sim.config.tral.is_none());
    assert!(sim.checkpoint(&[]).is_err());
    let mut ends = Vec::new();
    let mut saved = None;
    while sim.time < 8. {
        let (s, _) = sim.step(8.)?;
        assert!(s.end - s.start <= 1.);
        let ramp = |delay: f64| ((s.end - delay - 0.25) / 0.125).clamp(0., 1.);
        let mut near = 2. / 3. * ramp(0.);
        let mut far = 0.;
        for k in 0..4 {
            let round = (-1_f64 / 6.).powi(k);
            far += round * ramp(f64::from(2 * k + 1));
            near += 2. / 9. * round * ramp(f64::from(2 * k + 2));
        }
        assert!(
            (sim.x[a.0] - near).abs() < 1e-10,
            "near t={}: {} vs {near}",
            s.end,
            sim.x[a.0]
        );
        assert!(
            (sim.x[b.0] - far).abs() < 1e-10,
            "far t={}: {} vs {far}",
            s.end,
            sim.x[b.0]
        );
        ends.push(s.end);
        if saved.is_none() && s.end >= 1.25 {
            saved = Some(sim.snapshot()?);
        }
    }
    for n in 1..8 {
        for edge in [0.25, 0.375] {
            assert!(
                ends.contains(&(f64::from(n) + edge)),
                "missing corner {n}+{edge}: {ends:?}"
            );
        }
    }
    let hash = sim.trajectory_hash;
    sim.restore(&saved.unwrap())?;
    sim.advance(8.)?;
    assert_eq!(sim.trajectory_hash, hash);
    Ok(())
}

#[test]
fn ngspice47_loaded_transient() -> Result<()> {
    // Regenerate the reference with ngspice-47 -b reflection.sp.
    let text = include_str!("support/tline/reflection.sp");
    let deck = parse_spice_str(text, None)?;
    let c = unsafe { deck.build_circuit() }?;
    let [p1, n1, p2, n2] = ["p1", "n1", "p2", "n2"].map(|name| c.node(name).unwrap());
    let mut sim = Simulator::new(
        c,
        Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: 1.7e-12,
            max_step: 1.7e-12,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut worst = 0_f64;
    for row in include_str!("support/tline/ngspice47.tsv").lines().skip(1) {
        let vals: Vec<f64> = row.split_whitespace().map(|s| s.parse().unwrap()).collect();
        if vals[0] > sim.time {
            sim.advance(vals[0])?;
        }
        worst = worst
            .max((sim.x[p1.0] - sim.x[n1.0] - vals[1]).abs())
            .max((sim.x[p2.0] - sim.x[n2.0] - vals[2]).abs());
    }
    eprintln!("ngspice-47 maximum differential voltage error {worst:e} V");
    assert!(worst < 2e-4);
    Ok(())
}

#[test]
fn initially_empty_line_preserves_discontinuous_reflections() -> Result<()> {
    let c = parse_netlist("V1 src 0 1\nRs src a 25\nT1 a 0 b 0 Z0=50 F=0.25\nRl b 0 150")?;
    let (a, b) = (c.node("a").unwrap(), c.node("b").unwrap());
    let mut sim = Simulator::new(
        c,
        Config {
            adaptive: false,
            initial_step: 0.375,
            max_step: 0.375,
            ..Default::default()
        },
        vec![],
        false,
    )?;
    for (t, near, far) in [
        (0.9, 2. / 3., 0.),
        (1., 2. / 3., 1.),
        (1.99, 2. / 3., 1.),
        (2., 8. / 9., 1.),
        (2.99, 8. / 9., 1.),
        (3., 8. / 9., 5. / 6.),
    ] {
        sim.advance(t)?;
        assert!(
            (sim.x[a.0] - near).abs() < 1e-12 && (sim.x[b.0] - far).abs() < 1e-12,
            "{t}: {:?} vs {near},{far}",
            sim.x
        );
    }
    Ok(())
}

fn open_line(td: f64, z0: f64) -> Result<Simulator> {
    let c = parse_netlist(&format!("V1 src 0 1\nT1 src 0 far 0 Z0={z0} TD={td}"))?;
    Simulator::new(
        c,
        Config {
            initial_step: 0.375,
            max_step: 0.375,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        false,
    )
}

#[test]
fn disk_restart_is_bit_exact_for_100_open_end_reflections() -> Result<()> {
    // A stiff source and an open load reflect with coefficients -1 and +1.
    // The initially empty line keeps bouncing at full amplitude.
    let mut reference = open_line(1., 64.)?;
    reference.advance(5.)?;
    let mut image = Vec::new();
    let context = b"\0TLINHST1\xff";
    reference.save_analog_with_context(&mut image, context)?;
    let mut resumed = open_line(1., 64.)?;
    assert_eq!(
        resumed.restart_analog_with_context(image.as_slice())?,
        context
    );
    let far = reference.circuit.node("far").unwrap();
    let mut reflections = 0;
    while reference.time < 205. {
        let a = reference.step(205.)?.0;
        let b = resumed.step(205.)?.0;
        assert_eq!(a.start.to_bits(), b.start.to_bits());
        assert_eq!(a.middle.to_bits(), b.middle.to_bits());
        assert_eq!(a.end.to_bits(), b.end.to_bits());
        for (x, y) in [
            (&*a.first, &*b.first),
            (a.stage.as_slice(), b.stage.as_slice()),
            (&*a.last, &*b.last),
            (&*reference.x, &*resumed.x),
        ] {
            assert!(
                x.iter()
                    .map(|v| v.to_bits())
                    .eq(y.iter().map(|v| v.to_bits())),
                "t={}",
                a.end
            );
        }
        assert_eq!(reference.trajectory_hash, resumed.trajectory_hash);
        if a.end % 2. == 1. {
            reflections += 1;
            assert_eq!(
                reference.x[far.0],
                if reflections % 2 == 0 { 2. } else { 0. }
            );
        }
    }
    assert_eq!(reflections, 100);
    Ok(())
}

#[test]
fn two_line_restart_around_delayed_corners() -> Result<()> {
    let build = || {
        let c = parse_netlist(
            "V1 src 0 PWL(0 0 0.25 1 0.75 0)\nRs src a 25\nT1 a 0 b 0 Z0=64 TD=1\nT2 b 0 c 0 Z0=32 TD=0.5\nRl c 0 48",
        )?;
        Simulator::new(
            c,
            Config {
                initial_step: 0.1875,
                max_step: 0.1875,
                adaptive: false,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let mut reference = build()?;
    // Startup, then immediately before, at, and after the first delayed peak.
    for stop in [1.234375, 1.25, 1.265625, 9.] {
        let mut image = Vec::new();
        reference.save_analog(&mut image)?;
        let mut resumed = build()?;
        resumed.restart_analog(image.as_slice())?;
        reference.advance(stop)?;
        resumed.advance(stop)?;
        assert_eq!(reference.trajectory_hash, resumed.trajectory_hash);
    }
    Ok(())
}

#[test]
fn invalid_line_sections_are_rejected_before_install() -> Result<()> {
    let mut source = open_line(1., 64.)?;
    source.advance(1.)?;
    let mut image = Vec::new();
    source.save_analog_with_context(&mut image, b"context")?;
    for mut incompatible in [open_line(2., 64.)?, open_line(1., 50.)?] {
        assert!(incompatible.restart_analog(image.as_slice()).is_err());
    }
    let mut destination = open_line(1., 64.)?;
    let mut original = Vec::new();
    destination.save_analog(&mut original)?;
    let tag = image.windows(8).position(|b| b == b"TLINHST1").unwrap();
    let word = |i| u64::from_le_bytes(image[i..i + 8].try_into().unwrap()) as usize;
    let len = word(tag + 8);
    assert_eq!(
        &image[tag + 16 + len..image.len() - 8],
        b"\x07\0\0\0\0\0\0\0context"
    );
    let endpoints = word(tag + 32);
    let first = tag + 40;
    let last = first + (endpoints - 1) * 40;
    let breaks = last + 40;
    assert!(endpoints >= 3 && word(breaks) >= 2);
    for (offset, value) in [
        (tag, 0),
        (tag + 8, u64::MAX),
        (tag + 8, len as u64 + 1),
        (tag + 16, 0),               // line count
        (tag + 24, 2_f64.to_bits()), // TD
        (tag + 32, 0),
        (tag + 32, u64::MAX),
        (first, (-1_f64).to_bits()),
        (first + 40, 0), // duplicate timestamp
        (first + 8, f64::INFINITY.to_bits()),
        (first + 24, f64::NAN.to_bits()),
        (last, 0.99_f64.to_bits()), // latest endpoint differs from checkpoint time
        (breaks, u64::MAX),
        (breaks + 8, 0),
        (breaks + 16, 1_f64.to_bits()),     // duplicate arrival
        (breaks + 16, 1.125_f64.to_bits()), // no launch at t - TD
        (breaks + 16, 3_f64.to_bits()),     // beyond time + TD
    ] {
        let mut bad = image.clone();
        bad[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
        let (body, checksum) = bad.split_last_chunk_mut::<8>().unwrap();
        *checksum = zams_solve::fnv1a(zams_solve::FNV_OFFSET, body).to_le_bytes();
        assert!(
            destination.restart_analog(bad.as_slice()).is_err(),
            "word at {offset}"
        );
        let mut after = Vec::new();
        destination.save_analog(&mut after)?;
        assert_eq!(after, original);
    }
    Ok(())
}

#[test]
fn reject_invalid_line_cards_in_both_readers() {
    for args in [
        "TD=1n",
        "Z0=50",
        "Z0=-1 TD=1n",
        "Z0=50 TD=0",
        "Z0=50 F=0",
        "Z0=50 NL=0.5",
        "Z0=50 TD=1n F=1",
        "Z0=50 TD=1 TD=2",
        "Z0=50 TD=1n LOSS=1",
    ] {
        let card = format!("Tbad a 0 b 0 {args}");
        assert!(parse_netlist(&card).is_err(), "{card}");
        let deck = parse_spice_str(&format!("invalid line\n{card}"), None).unwrap();
        assert!(unsafe { deck.build_circuit() }.is_err(), "{card}");
    }
}

#[test]
fn line_rejects_dc_and_ac_sensitivity_in_a_mixed_deck() -> Result<()> {
    let deck = parse_spice_str(
        "line sensitivity\nV1 in 0 1 AC 1\nT1 in 0 out 0 Z0=50 TD=1n\nR1 out 0 50",
        None,
    )?;
    let circuit = unsafe { deck.build_circuit() }?;
    let output = (circuit.node("out").unwrap(), GROUND);
    for result in [
        circuit.dc_sensitivity(output, &Backend::Auto),
        circuit.ac_sensitivity(&[1e6], output, &Backend::Auto),
    ] {
        let message = result.unwrap_err().to_string();
        assert!(
            message.contains("Tline") && message.contains("unsupported"),
            "{message}"
        );
    }
    Ok(())
}
