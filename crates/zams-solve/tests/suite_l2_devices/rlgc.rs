use std::f64::consts::TAU;
use zams_solve::{
    linear::Backend,
    parse_netlist, parse_spice_str,
    passive::{PassiveModel, RlgcLine, RlgcModel},
    Complex64 as C, Config, Result, Simulator,
};

const DECK: &str = include_str!("../support/rlgc/ltra.sp");

fn simulator(text: &str, workers: usize) -> Result<Simulator> {
    let deck = parse_spice_str(text, None)?;
    Simulator::new(
        unsafe { deck.build_circuit() }?,
        Config {
            osdi_workers: workers,
            adaptive: false,
            initial_step: 25e-12,
            max_step: 25e-12,
            ..Default::default()
        },
        vec![],
        true,
    )
}

// Independent scalar solution using propagation constant and characteristic
// impedance at positive frequencies. DC with zero G is a series resistor.
fn scalar(f: f64, zref: f64, line: &RlgcLine) -> (C, C) {
    let skin = line.rs.as_ref().map_or(0., |s| s[0] * f.sqrt());
    let z = C::new(line.r[0] + skin, TAU * f * line.l[0] + skin);
    let gd = line.gd.as_ref().map_or(0., |g| g[0]);
    let w = TAU * f;
    let dc = gd / std::f64::consts::PI.powi(2);
    let y = C::new(
        line.g[0] + w * dc * ((f / 1e3).atan() - (f / 1e12).atan()),
        w * (line.c[0] + dc * (1e12_f64.hypot(f) / 1e3_f64.hypot(f)).ln()),
    );
    let one = C::new(1., 0.);
    if y.abs() == 0. {
        let r = z.re * line.length / (2. * zref);
        return (one * (r / (1. + r)), one * (1. / (1. + r)));
    }
    let sqrt = |v: C| {
        let im = ((v.abs() - v.re) * 0.5).max(0.).sqrt().copysign(v.im);
        if im.abs() > v.re.abs().sqrt() * 0.1 && im != 0. {
            C::new(v.im / (2. * im), im)
        } else {
            let re = ((v.abs() + v.re) * 0.5).sqrt();
            C::new(re, v.im / (2. * re))
        }
    };
    let gamma = sqrt(z * y) * line.length;
    let zc = sqrt(z / y);
    let e = C::new(gamma.im.cos(), -gamma.im.sin()) * (-gamma.re).exp();
    let rho = (zc - one * zref) / (zc + one * zref);
    let den = one - rho * rho * e * e;
    (rho * (one - e * e) / den, e * (one - rho * rho) / den)
}

#[test]
fn coupled_dispersive_scattering_on_unused_frequencies() -> Result<()> {
    let matrix = |diag, off| vec![diag, off, off, diag];
    let line = RlgcLine {
        length: 0.4,
        r: matrix(12., 2.),
        l: matrix(250e-9, 40e-9),
        g: matrix(0.003, -0.0002),
        c: matrix(105e-12, -12e-12),
        rs: Some(matrix(2e-5, 1e-6)),
        gd: Some(matrix(2e-14, -1e-15)),
    };
    let hz: Vec<_> = (0..=100)
        .map(|i| (f64::from(i) / 100.).powi(2) * 300e6)
        .collect();
    let RlgcModel::Modal(modal_line) = PassiveModel::from_rlgc(&line, 50., &hz, 10)? else {
        panic!()
    };
    let modes: Vec<_> = modal_line
        .modes()
        .iter()
        .map(|(turns, mode)| {
            let RlgcModel::Fitted { model, z0 } = mode else {
                panic!("expected dispersive scalar fit")
            };
            assert_eq!(model.passivity_scale(), 1.);
            assert_eq!(*z0, 50.);
            (turns, model)
        })
        .collect();
    let mut worst = 0_f64;
    for i in 0..151 {
        let f = 300e6 * (f64::from(i) + 0.313) / 151.;
        let modal = |sign: f64| {
            let val = |a: &[f64]| a[0] + sign * a[1];
            let mut mode = RlgcLine::single(
                line.length,
                val(&line.r),
                val(&line.l),
                val(&line.g),
                val(&line.c),
            );
            mode.rs = Some(vec![val(line.rs.as_ref().unwrap())]);
            mode.gd = Some(vec![val(line.gd.as_ref().unwrap())]);
            scalar(f, 50., &mode)
        };
        let (rp, tp) = modal(1.);
        let (rm, tm) = modal(-1.);
        // This balanced pair has orthogonal, normalized even/odd turns.
        let fit: Vec<_> = modes
            .iter()
            .map(|(turns, model)| (turns, model.scattering(f)))
            .collect();
        let distributed = line.scattering(f, 50.)?;
        for i in 0..4 {
            for j in 0..4 {
                let (p, m) = if i / 2 == j / 2 { (rp, rm) } else { (tp, tm) };
                let expected = (p + m * if i % 2 == j % 2 { 1. } else { -1. }) * 0.5;
                assert!((distributed[4 * i + j] - expected).abs() < 3e-12);
                let actual = fit.iter().fold(C::default(), |s, (b, h)| {
                    s + h[(i / 2) * 2 + j / 2] * (b[i % 2] * b[j % 2])
                });
                worst = worst.max((actual - expected).abs());
            }
        }
    }
    eprintln!("four-port off-grid maximum |dS| = {worst:e}");
    assert!(worst <= 2e-3);
    Ok(())
}

#[test]
fn dc_resistance_and_scoped_card() -> Result<()> {
    let compact="Vsrc s n 1\nVn n 0 0.4\nVm m 0 -0.7\nRs s a 32\nOlink (a n b m) wire\nRl b m 90\n.model wire ltra(len=1 r={2 * resistance} l=250n c=100p)\n.param resistance=5";
    let scoped="local forward model\n.model wire d\n.subckt cable a n b m params: resistance=5\nOlink (a n b m) wire\n.model wire LTRA (len=1 r={2*resistance} l=250n c=100p)\n.ends\nVsrc s n 1\nVn n 0 0.4\nVm m 0 -0.7\nRs s a 32\nX1 a n b m cable\nRl b m 90";
    for c in [parse_netlist(compact)?, unsafe {
        parse_spice_str(scoped, None)?.build_circuit()
    }?] {
        let x = c.dc(0., &Backend::Auto)?;
        let v = |s| x[c.node(s).unwrap().0];
        let current = (v("b") - v("m")) / 90.;
        let resistance = (v("a") - v("n") - v("b") + v("m")) / current;
        eprintln!(
            "DC resistance relative error = {:e}",
            (resistance / 10. - 1.).abs()
        );
        assert!((resistance / 10. - 1.).abs() <= 1e-9, "{resistance}");
    }
    Ok(())
}

// Symmetric pi cells (half shunts on the ends), integrated by explicit RK4.
// The physical state is N+1 capacitor voltages followed by N inductor currents.
fn ladder(n: usize, times: &[f64], [r, l, g, c]: [f64; 4]) -> Vec<[f64; 2]> {
    let dx = 1. / n as f64;
    let rhs = |t: f64, x: &[f64]| {
        let drive = 0.5 - 0.5 * (TAU * 25e6 * (t - 5e-9).max(0.)).cos();
        let (v, i) = x.split_at(n + 1);
        let mut d = vec![0.; 2 * n + 1];
        for k in 0..=n {
            let left = if k == 0 {
                (drive - v[0]) / 32.
            } else {
                i[k - 1]
            };
            let right = if k == n { v[n] / 90. } else { i[k] };
            let shunt = dx * if k == 0 || k == n { 0.5 } else { 1. };
            let cap = c * shunt + if k == n { 8e-12 } else { 0. };
            d[k] = (left - right - shunt * g * v[k]) / cap;
            if k < n {
                d[n + 1 + k] = (v[k] - v[k + 1] - r * dx * i[k]) / (l * dx);
            }
        }
        d
    };
    let mut x = vec![0.; 2 * n + 1];
    let mut t = 0.;
    let mut samples = vec![];
    for &end in times {
        let count = ((end - t) / 10e-12_f64).ceil() as usize;
        if count > 0 {
            let h = (end - t) / count as f64;
            for k in 0..count {
                let now = t + k as f64 * h;
                let stage =
                    |d: &[f64], dt| x.iter().zip(d).map(|(v, a)| v + dt * a).collect::<Vec<_>>();
                let a = rhs(now, &x);
                let b = rhs(now + 0.5 * h, &stage(&a, 0.5 * h));
                let c = rhs(now + 0.5 * h, &stage(&b, 0.5 * h));
                let d = rhs(now + h, &stage(&c, h));
                for j in 0..x.len() {
                    x[j] += h / 6. * (a[j] + 2. * b[j] + 2. * c[j] + d[j]);
                }
            }
        }
        t = end;
        samples.push([x[0], x[n]]);
    }
    samples
}

#[test]
fn transient_against_ladder_and_ngspice47() -> Result<()> {
    // Regenerate in tests/support/rlgc with ngspice-47 -b ltra.sp.
    let rows: Vec<[f64; 3]> = include_str!("../support/rlgc/ltra-ngspice47.tsv")
        .lines()
        .skip(1)
        .map(|line| {
            line.split_whitespace()
                .map(|s| s.parse().unwrap())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap()
        })
        .collect();
    assert_eq!(rows.len(), 121);
    let times: Vec<_> = rows.iter().map(|r| r[0]).collect();
    let coarse = ladder(24, &times, [10., 250e-9, 0., 100e-12]);
    let fine = ladder(48, &times, [10., 250e-9, 0., 100e-12]);
    let mut sim = simulator(DECK, 1)?;
    let nodes = ["a", "b"].map(|s| sim.circuit.node(s).unwrap().0);
    let (mut ng, mut richardson, mut amplitude) = (0_f64, 0_f64, 0_f64);
    for (k, row) in rows.iter().enumerate() {
        sim.advance(row[0])?;
        for j in 0..2 {
            let reference = fine[k][j] + (fine[k][j] - coarse[k][j]) / 3.;
            amplitude = amplitude.max(reference.abs());
            let v = sim.x[nodes[j]];
            richardson = richardson.max((v - reference).abs());
            ng = ng.max((v - row[j + 1]).abs());
        }
    }
    eprintln!(
        "near/far maximum errors: ngspice {ng:e} V, Richardson {:e} of amplitude",
        richardson / amplitude
    );
    assert!(ng <= 2e-3 && richardson <= 1e-3 * amplitude);
    Ok(())
}

#[test]
fn lossless_branin_and_lossy_disk_worker_replay() -> Result<()> {
    let body = "test\nV1 s 0 PWL(0 0 1n 0 3n 1)\nRs s a 32\nLINE\nRl b 0 90";
    // Binary L,C and length give exactly representable Z0 and TD.
    let td = 2_f64.powi(-28);
    let lossless = body.replace(
        "LINE",
        &format!(
            "O1 a 0 b 0 wire\n.model wire ltra(l={} c={} len=1)",
            td * 64.,
            td / 64.
        ),
    );
    let mut o = simulator(&lossless, 20)?;
    let mut t = simulator(
        &body.replace("LINE", &format!("T1 a 0 b 0 z0=64 td={td}")),
        1,
    )?;
    let mut one = simulator(DECK, 1)?;
    let mut twenty = simulator(DECK, 20)?;
    one.advance(8e-9)?;
    twenty.advance(8e-9)?;
    assert_eq!(one.trajectory_hash, twenty.trajectory_hash);
    let mut disk = vec![];
    one.save_analog(&mut disk)?;
    assert!(disk.starts_with(b"ZAMSCKP\0"));
    let mut resumed = simulator(DECK, 1)?;
    resumed.restart_analog(disk.as_slice())?;
    for k in 1..=30 {
        let end = 8e-9 + f64::from(k) * 0.25e-9;
        for sim in [&mut one, &mut twenty, &mut resumed, &mut t, &mut o] {
            sim.advance(end)?;
        }
        for (a, b) in [(&one, &twenty), (&one, &resumed), (&t, &o)] {
            assert_eq!(a.trajectory_hash, b.trajectory_hash);
            assert!(a
                .x
                .iter()
                .map(|v| v.to_bits())
                .eq(b.x.iter().map(|v| v.to_bits())));
        }
    }
    Ok(())
}

#[test]
fn reject_invalid_parameters_and_unresolved_fits() {
    let base = RlgcLine {
        length: 1.,
        r: vec![2., 0.3, 0.3, 2.],
        l: vec![2., 0., 0., 2.],
        g: vec![0.; 4],
        c: vec![1., 0., 0., 1.],
        rs: None,
        gd: None,
    };
    for line in [
        RlgcLine {
            length: f64::NAN,
            ..base.clone()
        },
        RlgcLine {
            l: vec![2.; 4],
            ..base.clone()
        },
        RlgcLine {
            g: vec![0., 1., 1., 0.],
            ..base.clone()
        },
        RlgcLine {
            rs: Some(vec![-1.; 4]),
            ..base.clone()
        },
        RlgcLine {
            gd: Some(vec![f64::NAN; 4]),
            ..base.clone()
        },
        RlgcLine {
            c: vec![2., 0.5, 0., 2.],
            ..base.clone()
        },
        RlgcLine {
            l: vec![1., 2., 2., 3.],
            ..base.clone()
        },
        RlgcLine {
            r: vec![0.; 9],
            ..base.clone()
        },
        RlgcLine {
            c: vec![1.],
            ..base.clone()
        },
    ] {
        assert!(line.scattering(0., 50.).is_err(), "{line:?}");
    }
    // A rank-one series R is valid. Its zero-resistance odd mode is
    // exactly through at DC, independent of mutual inductance.
    let rank_one = RlgcLine {
        r: vec![2.; 4],
        ..base
    };
    let s = rank_one.scattering(0., 50.).unwrap();
    let rho = 4. / 104.;
    assert!((s[0].re - rho / 2.).abs() < 1e-14 && (s[1].re - rho / 2.).abs() < 1e-14);
    assert!((s[2].re - 1. + rho / 2.).abs() < 1e-14 && (s[3].re + rho / 2.).abs() < 1e-14);
    for grid in [&[0., 8.][..], &[1., 2.], &[0., 0.], &[0., f64::NAN]] {
        assert!(PassiveModel::from_rlgc(&rank_one, 50., grid, 0).is_err());
    }
    let mut line = RlgcLine::single(1., 10., 250e-9, 0.002, 100e-12);
    line.gd = Some(vec![1e-14]); // Dispersive lines still require a resolved fit.
    let grid: Vec<_> = (0..=80).map(|i| f64::from(i) * 4e6).collect();
    assert!(PassiveModel::from_rlgc(&line, 50., &grid, 0).is_err());
    for card in [
        "LTRA(L=1 C=1)",
        "LTRA(len=1 L=1 C=0)",
        "LTRA(len=1 R=-1 L=1 C=1)",
        "LTRA(len=1 L=1 C=1 bogus=1)",
        "LTRA(len=1 L=1 C=1 r=1 r=2)",
        "D",
    ] {
        let text = format!("O1 a 0 b 0 wire\n.model wire {card}");
        assert!(parse_netlist(&text).is_err(), "{card}");
        let result = parse_spice_str(&format!("bad O card\n{text}"), None)
            .and_then(|d| unsafe { d.build_circuit() });
        assert!(result.is_err(), "{card}");
    }
}

#[test]
fn long_lossy_sections_keep_relative_transmission() -> Result<()> {
    for loss in [24_f64, 720.] {
        let line = RlgcLine::single(1., loss, 1., loss, 1.);
        for f in [0., 0.125] {
            let s = line.scattering(f, 1.)?;
            let (sin, cos) = (-TAU * f).sin_cos();
            let expected = C::new(cos, sin) * (-loss).exp();
            // Includes a subnormal transmission for 720 nepers.
            assert!((s[2] / expected - C::new(1., 0.)).abs() < 2e-10, "{s:?}");
            assert_eq!(s[2], s[1]);
            assert!(s[0].abs() < 1e-13 && s[3].abs() < 1e-13);
            assert!((s[0] + s[1]).abs().max((s[0] - s[1]).abs()) <= 1.);
        }
    }
    Ok(())
}

#[test]
fn electrically_long_nearly_lossless_response_stays_contractive() -> Result<()> {
    let line = RlgcLine::single(1., 1e-16, 1., 0., 1.);
    for f in [17.123, 130.87, 1051.11] {
        let s = line.scattering(f, 0.7)?;
        let norm = (s[0] + s[1]).abs().max((s[0] - s[1]).abs());
        assert!(norm <= 1. + 2. * f64::EPSILON, "{f} Hz: norm {norm}");
        let (r, t) = scalar(f, 0.7, &line);
        assert!((s[0] - r).abs().max((s[1] - t).abs()) < 2e-11);
    }
    Ok(())
}

#[test]
fn lossless_delegation_avoids_intermediate_overflow_and_underflow() -> Result<()> {
    for (l, c, len, impedance) in [
        (1e200, 1e200, 1e-200, 1.),
        (1e-200, 1e-200, 1e200, 1.),
        (1e200, 1e-200, 1., 1e200),
        (1e-200, 1e200, 1., 1e-200),
    ] {
        let line = RlgcLine::single(len, 0., l, 0., c);
        let RlgcModel::Branin { z0, td } = PassiveModel::from_rlgc(&line, 50., &[0., 1.], 0)?
        else {
            panic!("expected lossless delegation");
        };
        assert!((z0 / impedance - 1.).abs() <= 2. * f64::EPSILON);
        assert!((td - 1.).abs() <= 2. * f64::EPSILON);
    }
    Ok(())
}

#[test]
fn unbalanced_zero_shunt_pair_has_an_explicit_synthesis_limit() -> Result<()> {
    // R and L have the same eigenvectors, and C is a scalar identity.
    let line = RlgcLine {
        length: 1.,
        r: vec![10., 2., 2., 12.],
        l: vec![250e-9, 50e-9, 50e-9, 300e-9],
        g: vec![0.; 4],
        c: vec![100e-12, 0., 0., 100e-12],
        rs: None,
        gd: None,
    };
    let exact = line.scattering(0., 50.)?;
    assert!(exact[0] != exact[5]);
    assert!(matches!(
        PassiveModel::from_rlgc(&line, 50., &[0., 1e6], 0)?,
        RlgcModel::Modal(_)
    ));
    let mut asymmetric = line;
    asymmetric.r[3] += 1.;
    let fallback = PassiveModel::from_rlgc(&asymmetric, 50., &[0., 1e6], 0)?;
    assert!(matches!(fallback, RlgcModel::Fitted { .. }));
    Ok(())
}

#[test]
fn compact_and_scoped_models_accept_mixed_parameter_groups() -> Result<()> {
    // Both bare key/value pairs and assignments may occur outside a group.
    for card in [
        "ltra(len=1 r={2 * resistance}) l 250n c=100p",
        "ltra len 1 (r {2 * resistance} l=250n) c=(50p + 50p)",
        "ltra(len=1 r=5 +5 l=250n c=100p)",
    ] {
        let body = format!(
            "V1 a 0 1\nO1 a 0 b 0 wire\nR1 b 0 10\n.param resistance=5\n.model wire {card}"
        );
        for c in [parse_netlist(&body)?, unsafe {
            parse_spice_str(&format!("test\n{body}"), None)?.build_circuit()?
        }] {
            let x = c.dc(0., &Backend::Auto)?;
            assert!((x[c.node("b").unwrap().0] - 0.5).abs() < 1e-10);
        }
    }
    Ok(())
}

#[test]
fn five_ns_line_runs_dc_transient_and_exact_ten_ghz_ac() -> Result<()> {
    let body = "5 ns lossy line\nV1 src 0 PWL(0 1 1n 1 2n 2) AC 1\nRs src a 50\nO1 a 0 b 0 cable\nRl b 0 50\n.model cable LTRA(len=1 r=10 l=250n c=100p)";
    let text = format!("{body}\n.ac lin 1 10G 10G");
    let deck = parse_spice_str(&text, None)?;
    let c = unsafe { deck.build_circuit()? };
    let b = c.node("b").unwrap();
    assert!((c.dc(0., &Backend::Auto)?[b.0] - 50. / 110.).abs() < 1e-10);
    let line = RlgcLine::single(1., 10., 250e-9, 0., 100e-12);
    let f = 10e9;
    let gain = scalar(f, 50., &line).1 * 0.5;
    let ac = c.ac_sweep(deck.ac.as_ref().unwrap(), &Backend::Auto)?;
    assert_eq!(ac.len(), 1);
    assert_eq!(ac[0].frequency_hz, f);
    assert!((ac[0].x[b.0] - gain).abs() < 1e-10);
    let xf = c.xf_sweep(&[f], (b, zams_solve::GROUND), &Backend::Auto)?;
    assert!((xf.points[0].gains[0] - gain).abs() < 1e-10);

    let mut sim = simulator(&text, 1)?;
    let mut reference = simulator(body, 1)?;
    for end in [1e-9, 4e-9, 10e-9] {
        sim.advance(end)?;
        reference.advance(end)?;
        assert_eq!(sim.trajectory_hash, reference.trajectory_hash);
    }
    assert!(sim.x[b.0] > 0.85);
    Ok(())
}

#[test]
fn rf_noise_and_loop_gain_use_the_exact_line_beyond_the_fit_band() -> Result<()> {
    let deck = parse_spice_str(
        "lossy two-port\nO1 a 0 b 0 cable\n.model cable LTRA(len=1 r=10 l=250n c=100p)\nI1 0 a 0",
        None,
    )?;
    let line = RlgcLine::single(1., 10., 250e-9, 0., 100e-12);
    let f = 9.975e9; // Non-integral cycles, with both phase and loss.
    let (r, t) = scalar(f, 50., &line);
    let terminated = || -> Result<_> {
        let mut builder = unsafe { deck.circuit_builder()? };
        let [a, b] = ["a", "b"].map(|p| builder.node(p));
        for p in [a, b] {
            // Compare the line alone with the scattering loss.
            builder.rf_port_at(p, zams_solve::GROUND, 50., 0., 0.)?;
        }
        Ok((builder, a, b))
    };
    let kt = 1.380649e-23 * 300.15;
    let loss = 1. - r.abs().powi(2) - t.abs().powi(2);
    let (builder, _, b) = terminated()?;
    let c = builder.build()?;
    let point = &c.port_sweep(&[f], &Backend::Auto)?[0];
    assert!((point.s[0][0] - r).abs() < 1e-10);
    assert!((point.s[1][0] - t).abs() < 1e-10);
    assert!((point.c_b[1][1].re / kt - loss).abs() < 1e-10);
    let noise = c.noise_sweep(&[f], (b, zams_solve::GROUND), "i1", &Backend::Auto)?;
    assert!((noise[0].output_psd / (50. * kt) - loss).abs() < 1e-10);

    // With the port terminations, Y = (2/Z0) (I+S)^-1. The bilateral
    // return ratio of this symmetric network is Y12/Y11 = -t/(1+r).
    let (mut builder, a, b) = terminated()?;
    builder.named_voltage("probe", a, b, zams_solve::Source::Dc(0.), C::default())?;
    let stb = builder.build()?.stb_sweep(&[f], "probe", &Backend::Auto)?;
    assert!((stb[0].return_ratio + t / (C::new(1., 0.) + r)).abs() < 1e-10);
    Ok(())
}

#[test]
fn matched_distortionless_line_keeps_its_flight_time() -> Result<()> {
    // R/L = G/C and Zref = sqrt(L/C). The exact forward wave retains a
    // finite attenuation exp(-length R/Zref) and has no reflected wave.
    let line = RlgcLine::single(1., 10., 250e-9, 0.004, 100e-12);
    let grid = [0., 10e9]; // Fifty cycles between samples.
    let RlgcModel::Fitted { model, .. } = PassiveModel::from_rlgc(&line, 50., &grid, 0)? else {
        panic!()
    };
    assert_eq!(model.passivity_scale(), 1.);
    let td = (250e-9_f64).sqrt() * (100e-12_f64).sqrt();
    assert_eq!(model.delays(), &[td * 0.5; 2]);
    assert_eq!(model.pole_count(), 0);
    for i in 0..97 {
        let f = (f64::from(i) + 0.13) * 39e6;
        let phase = -TAU * f * 5e-9;
        let expected = C::new(phase.cos(), phase.sin()) * (-0.2_f64).exp();
        let s = model.scattering(f);
        assert!(s[0].abs() < 1e-12 && (s[1] - expected).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn coupled_pair_transient_against_even_and_odd_ladders() -> Result<()> {
    let pair = |d, m| vec![d, m, m, d];
    let line = RlgcLine {
        length: 1.,
        r: pair(10., 2.),
        l: pair(250e-9, 60e-9),
        g: pair(0.003, -0.0005),
        c: pair(100e-12, -10e-12),
        rs: None,
        gd: None,
    };
    let hz: Vec<_> = (0..=80).map(|i| f64::from(i) * 2.5e6).collect();
    let model = PassiveModel::from_rlgc(&line, 50., &hz, 12)?;
    let deck = parse_spice_str(
        "coupled cable terminations
Vdrive src 0 SIN(0.5 0.5 25meg 5n 0 -90)
Rsrc src a 32
Rquiet x 0 32
Rload b 0 90
Rvictim y 0 90
Cload b 0 8p
Cvictim y 0 8p",
        None,
    )?;
    let mut builder = unsafe { deck.circuit_builder() }?;
    let nodes = ["a", "x", "b", "y"].map(|s| builder.node(s));
    model.stamp(&mut builder, &nodes.map(|p| (p, zams_solve::GROUND)))?;
    let mut sim = Simulator::new(
        builder.build()?,
        Config {
            initial_step: 25e-12,
            max_step: 25e-12,
            adaptive: false,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let times: Vec<_> = (0..=120).map(|i| f64::from(i) * 0.5e-9).collect();
    let modal = |sign: f64| {
        let params = [&line.r, &line.l, &line.g, &line.c].map(|a| a[0] + sign * a[1]);
        let coarse = ladder(24, &times, params);
        ladder(48, &times, params)
            .iter()
            .zip(coarse)
            .map(|(f, c)| [f[0] + (f[0] - c[0]) / 3., f[1] + (f[1] - c[1]) / 3.])
            .collect::<Vec<_>>()
    };
    let even = modal(1.);
    let odd = modal(-1.);
    let (mut worst, mut peak, mut quiet_peak) = (0_f64, 0_f64, 0_f64);
    for (k, t) in times.into_iter().enumerate() {
        sim.advance(t)?;
        for (i, p) in nodes.iter().enumerate() {
            let sign = if i % 2 == 0 { 1. } else { -1. };
            let expected = 0.5 * (even[k][i / 2] + sign * odd[k][i / 2]);
            peak = peak.max(expected.abs());
            if i % 2 == 1 {
                quiet_peak = quiet_peak.max(expected.abs());
            }
            worst = worst.max((expected - sim.x[p.0]).abs());
        }
    }
    eprintln!(
        "four-port Richardson maximum error {:e} of amplitude, crosstalk {quiet_peak:e} V",
        worst / peak
    );
    assert!(quiet_peak > 0.01 && worst <= 1e-3 * peak);
    Ok(())
}

#[test]
fn lossless_dc_is_through_even_if_normalized_length_overflows() -> Result<()> {
    let line = RlgcLine::single(1e200, 0., 1e-200, 0., 1e-200);
    let s = line.scattering(0., 1e120)?;
    let one = C::new(1., 0.);
    assert_eq!(s, [C::default(), one, one, C::default()]);
    Ok(())
}

#[test]
fn hundred_ps_edge_is_causal_and_matches_refined_ladder_after_restart() -> Result<()> {
    for (shunt, column) in [("0", 1), ("1m", 3)] {
        let body = format!(
            "fast lossy line
V1 src 0 PWL(0 0 100p 1 2n 1 2.1n 0)
Rs src a 50
O1 a 0 b 0 cable
Rl b 0 50
.model cable LTRA(len=1 r=10 l=250n g={shunt} c=100p rs=0 gd=0)"
        );
        let mut one = simulator(&body, 1)?;
        let mut twenty = simulator(&body, 20)?;
        let mut resumed = None;
        let [a, b] = ["a", "b"].map(|p| one.circuit.node(p).unwrap().0);
        let mut peak = 0_f64;
        let mut error = 0_f64;
        let mut precursor = 0_f64;
        // Exercise an unaligned accepted mesh, right up to the last represented
        // instant before flight time. Save with the pulse still inside the line.
        let td = 5e-9_f64;
        let mut samples: Vec<_> = (1..385).map(|k| (k as f64 * 13e-12, None)).collect();
        samples.push((td.next_down(), None));
        for line in include_str!("../support/rlgc/fast_edge_ladder.tsv")
            .lines()
            .skip(1)
        {
            let row: Vec<f64> = line
                .split_whitespace()
                .map(|x| x.parse().unwrap())
                .collect();
            samples.push((row[0] * 1e-12, Some([row[column], row[column + 1]])));
        }
        samples.sort_by(|a, b| a.0.total_cmp(&b.0));
        for (end, reference) in samples {
            one.advance(end)?;
            if resumed.is_none() && end > 2.1e-9 {
                let mut disk = vec![];
                one.save_analog(&mut disk)?;
                assert!(disk.starts_with(b"ZAMSCKP\0"));
                let mut fresh = simulator(&body, 1)?;
                fresh.restart_analog(disk.as_slice())?;
                resumed = Some(fresh);
            }
            for other in std::iter::once(&mut twenty).chain(&mut resumed) {
                other.advance(end)?;
                assert_eq!(one.trajectory_hash, other.trajectory_hash);
                assert!(one
                    .x
                    .iter()
                    .zip(other.x.iter())
                    .all(|(x, y)| x.to_bits() == y.to_bits()));
            }
            if end < td {
                precursor = precursor.max(one.x[b].abs());
            }
            if let Some(v) = reference {
                for (node, want) in [a, b].into_iter().zip(v) {
                    peak = peak.max(want.abs());
                    error = error.max((one.x[node] - want).abs());
                }
            }
        }
        eprintln!(
            "100 ps edge G={shunt}: precursor {precursor:e} V, Richardson error {:e} of amplitude",
            error / peak
        );
        assert!(peak > 0.45 && precursor <= 1e-9 && error <= 1e-3 * peak);
    }
    Ok(())
}

#[test]
fn fast_dispersive_pcb_trace_matches_laplace_inversion() -> Result<()> {
    let deck = "V1 in 0 PULSE(0 1 0 20p 20p 10n 20n)
R1 in a 50
O1 a 0 b 0 m
.model m LTRA(len=0.2 l=350n c=140p r=5 rs=1.5e-3 gd=1.76e-11)
R2 b 0 50";
    let circuit = parse_netlist(deck)?;
    let far = circuit.node("b").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: zams_solve::Method::SpiceTrap,
            max_step: 10e-12,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(circuit.clone(), config.clone(), vec![], true)?;
        sim.advance(700e-12)?;
        if osdi_workers == 4 {
            let mut image = Vec::new();
            sim.save_analog(&mut image)?;
            (sim, _) =
                Simulator::from_analog_checkpoint(circuit.clone(), config, true, &image[..])?;
        }
        // Numerical inversion of the matched distributed S21 times
        // (1 - exp(-s tr)) / (2 tr s²), with tr = 20 ps.
        for (ps, expected) in [
            (1399., 0.),
            (1450., 0.1179),
            (1500., 0.3365),
            (1600., 0.4217),
            (2000., 0.4654),
        ] {
            sim.advance(ps * 1e-12)?;
            let v = sim.voltage(far);
            assert!((v - expected).abs() < 1e-3, "{ps} ps: {v}");
        }
        Ok((sim.trajectory_hash, sim.voltage(far).to_bits()))
    };
    assert_eq!(run(1)?, run(4)?);
    // Without skin loss the first part of the wavefront is particularly
    // sensitive to the fit's out-of-band feedthrough.
    let dielectric = parse_netlist(&deck.replace(" rs=1.5e-3", ""))?;
    let far = dielectric.node("b").unwrap();
    let mut sim = Simulator::new(dielectric, Config::default(), vec![], true)?;
    sim.advance(1440e-12)?;
    assert!((sim.voltage(far) - 0.092256).abs() < 1e-3);
    Ok(())
}

#[test]
fn dispersive_line_delays_a_ramp_launched_after_startup() -> Result<()> {
    let deck = "delayed launch
V1 src 0 PWL(0 0 137p 0 2137p 1)
Rs src a 50
O1 a 0 b 0 cable
Rl b 0 50
.model cable LTRA(len=1 r=10 l=250n g=2m c=100p rs=10u gd=1e-14)";
    let mut one = simulator(deck, 1)?;
    let mut twenty = simulator(deck, 20)?;
    let far = one.circuit.node("b").unwrap();
    let arrival = 137e-12 + 5e-9;
    while one.time < arrival + 1e-9 {
        let (step, _) = one.step(7e-9)?;
        twenty.step(7e-9)?;
        assert_eq!(one.trajectory_hash, twenty.trajectory_hash);
        assert_eq!(one.voltage(far).to_bits(), twenty.voltage(far).to_bits());
        for u in [0.25, 0.5, 0.75, 1.] {
            if step.time_at(u) < arrival {
                assert!(step.node_at(far, u).abs() < 1e-12);
            }
        }
    }
    assert!(one.voltage(far) > 0.1);
    Ok(())
}

#[test]
fn dispersive_transient_reports_source_bandwidth_above_two_over_td() -> Result<()> {
    let deck = |drive| {
        format!("dispersive line\nV1 src 0 {drive}\nRs src a 50\nO1 a 0 b 0 cable\nRl b 0 50\n.model cable LTRA(len=1 r=10 l=250n g=2m c=100p gd=1e-14)")
    };
    for drive in [
        "PWL(0 0 100p 1)",
        "PULSE(0 1 0 2n 100p 1n 5n)",
        "SIN(0 1 500meg)",
    ] {
        let mut sim = simulator(&deck(drive), 1)?;
        sim.advance(1e-9)?;
        assert!(sim.x.iter().all(|v| v.is_finite()));
    }
    // Fine timesteps and short constant plateaus alone do not demand bandwidth.
    simulator(&deck("PWL(0 0 1p 0 2n 1)"), 1)?.advance(1e-9)?;
    Ok(())
}

#[test]
fn dense_steps_land_at_the_delayed_start_of_a_pwl_ramp() -> Result<()> {
    let text = "delayed launch\nV1 s 0 PWL(0 0 137p 0 237p 1)\nRs s a 32\nO1 a 0 b 0 wire\nRl b 0 90\n.model wire ltra(len=1 r=10 l=250n c=100p)";
    let mut sim = simulator(text, 1)?;
    let far = sim.circuit.node("b").unwrap();
    let arrival = 137e-12 + 5e-9;
    while sim.time < arrival + 100e-12 {
        let (step, _) = sim.step(6e-9)?;
        for k in 0..=16 {
            let u = f64::from(k) / 16.;
            if step.time_at(u) < arrival {
                assert!(step.node_at(far, u).abs() <= 1e-9);
            }
        }
    }
    assert!(sim.x[far.0] > 0.5);
    Ok(())
}

#[test]
fn segmented_scattering_preserves_the_requested_port_reference() -> Result<()> {
    let line = RlgcLine::single(1., 10., 250e-9, 0.001, 100e-12);
    let reference = 75.;
    let RlgcModel::Fitted { model, z0 } = PassiveModel::from_rlgc(&line, reference, &[0., 1e8], 0)?
    else {
        panic!()
    };
    assert_eq!(z0, reference);
    for f in [0., 1e7, 7.5e7, 1e8] {
        for (v, want) in model
            .scattering(f)
            .into_iter()
            .zip(line.scattering(f, reference)?)
        {
            assert!((v - want).abs() < 1e-5);
        }
    }
    Ok(())
}

#[test]
fn cascaded_lossy_lines_land_on_the_second_pwl_arrival() -> Result<()> {
    let text = "cascade\nVsrc s 0 PWL(0 0 137p 0 337p 1)\nRs s a 50\nO1 a 0 mid 0 cable\nO2 mid 0 out 0 cable\nRl out 0 50\n.model cable LTRA(len=1 r=10 l=250n c=100p)";
    let deck = parse_spice_str(text, None)?;
    let mut sim = Simulator::new(
        unsafe { deck.build_circuit()? },
        Config {
            adaptive: false,
            initial_step: 0.73e-9,
            max_step: 0.73e-9,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let far = sim.circuit.node("out").unwrap();
    let td = (250e-9_f64).sqrt() * (100e-12_f64).sqrt();
    let arrival = (137e-12 + td) + td;
    let mut landed = false;
    while sim.time < arrival + 200e-12 {
        let step = sim.step(arrival + 200e-12)?.0;
        landed |= step.end == arrival;
        for k in 0..=16 {
            let u = f64::from(k) / 16.;
            if step.time_at(u) <= arrival {
                assert_eq!(step.node_at(far, u), 0., "at {}", step.time_at(u));
            }
        }
    }
    assert!(landed && sim.voltage(far) > 0.35);
    Ok(())
}

#[test]
fn cold_step_keeps_load_charge_at_the_ballistic_arrival() -> Result<()> {
    let text = "cold capacitive load\nVsrc a 0 1\nO1 a 0 out 0 wire\nRl out 0 50\nCload out 0 100p\n.model wire LTRA(len=1 r=10 l=250n c=100p)";
    let c = unsafe { parse_spice_str(text, None)?.build_circuit()? };
    let far = c.node("out").unwrap();
    let mut sim = Simulator::new(
        c,
        Config {
            method: zams_solve::Method::Trapezoidal,
            adaptive: false,
            initial_step: 0.37e-9,
            max_step: 0.37e-9,
            ..Default::default()
        },
        vec![],
        false,
    )?;
    let td = (250e-9_f64).sqrt() * (100e-12_f64).sqrt();
    sim.advance(td)?;
    assert_eq!(sim.voltage(far), 0.);
    // Both trapezoidal flow samples must see the arrived wave during
    // the first post-arrival interval. A stale left flow halves this slope.
    let dt = 1e-12;
    sim.advance(td + dt)?;
    let slope = sim.voltage(far) / dt;
    let expected = 2. * (-0.1_f64).exp() / (50. * 100e-12);
    assert!(
        (slope / expected - 1.).abs() < 0.005,
        "slope {slope:e}, expected {expected:e}"
    );
    Ok(())
}

#[test]
fn segmented_band_checks_the_shorter_transition_ramp() -> Result<()> {
    let deck = parse_spice_str(
        "ramps\nRs s a 50\nO1 a 0 b 0 wire\nRl b 0 50\n.model wire LTRA(len=1 r=10 l=250n c=100p)",
        None,
    )?;
    for (rise, fall, accepted) in [
        (1e-9, 1e-9, true),
        (1e-12, 1e-9, false),
        (1e-9, 1e-12, false),
    ] {
        let mut builder = unsafe { deck.circuit_builder()? };
        let src = builder.node("s");
        builder.transition_voltage(src, zams_solve::GROUND, 0., 0., rise, fall)?;
        let result = Simulator::new(builder.build()?, Config::default(), vec![], true);
        if accepted {
            result?;
        } else {
            assert!(result
                .unwrap_err()
                .to_string()
                .contains("out-of-band RLGC transient"));
        }
    }
    Ok(())
}

#[test]
fn switched_launch_replays_round_trip_and_third_flight_jumps() -> Result<()> {
    let text = "V1 src 0 1\nVctl ctl 0 PWL(0 0 1n 1)\nS1 src a ctl 0 gate\n.model gate sw(ron=5 roff=1meg vt=0.5 vh=0.1)\nO1 a 0 b 0 wire\nRl b 0 150\n.model wire LTRA(len=1 r=10 l=250n c=100p)";
    let c = parse_netlist(text)?;
    let (near, far) = (c.node("a").unwrap(), c.node("b").unwrap());
    let mut sim = Simulator::new(
        c,
        Config {
            adaptive: false,
            initial_step: 0.37e-9,
            max_step: 0.37e-9,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let mut launch = None;
    let td = (250e-9_f64).sqrt() * (100e-12_f64).sqrt();
    let mut arrivals = vec![];
    while sim.time < 16e-9 {
        let step = sim.step(16e-9)?.0;
        if launch.is_none() && (step.last[near.0] - sim.voltage(near)).abs() > 0.5 {
            launch = Some(step.end);
        } else if let Some(t) = launch {
            let roundtrip = (t + td) + td;
            for (target, node) in [(t + td, far), (roundtrip, near), (roundtrip + td, far)] {
                if step.end == target {
                    assert!(
                        (step.last[node.0] - sim.voltage(node)).abs() > 0.01,
                        "missing jump at {target:e}"
                    );
                    arrivals.push(target);
                }
            }
        }
    }
    assert_eq!(arrivals.len(), 3, "{arrivals:?}");
    Ok(())
}

#[test]
fn sinusoid_power_uses_its_highest_harmonic_for_the_bragg_limit() -> Result<()> {
    use zams_solve::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
    struct SinePower(Node, f64, usize);
    impl DeviceEval for SinePower {
        fn nodes(&self) -> &[Node] {
            std::slice::from_ref(&self.0)
        }
        fn forcing_tones(&self) -> (&[f64], bool) {
            (std::slice::from_ref(&self.1), true)
        }
        fn forcing_harmonic_order(&self) -> usize {
            self.2
        }
        fn has_nonlinear_resist(&self) -> bool {
            false
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, stamp: &mut LocalStamp) -> EvalFlags {
            stamp.clear(1);
            stamp.f[0] = (TAU * self.1 * p.time).sin().powi(self.2 as i32);
            EvalFlags::default()
        }
    }
    let deck = parse_spice_str("harmonics\nRs a 0 50\nO1 a 0 b 0 wire\nRl b 0 50\n.model wire LTRA(len=1 r=10 l=250n c=100p)", None)?;
    for order in [2, 4, 16] {
        let mut builder = unsafe { deck.circuit_builder()? };
        let input = builder.node("a");
        builder.device(Box::new(SinePower(input, 2e9, order)));
        let result = Simulator::new(builder.build()?, Config::default(), vec![], true);
        if order <= 4 {
            result?;
        } else {
            assert!(result
                .unwrap_err()
                .to_string()
                .contains("out-of-band RLGC transient"));
        }
    }
    Ok(())
}

#[test]
fn distortionless_line_restarts_from_the_original_constant_gain_model() -> Result<()> {
    use std::sync::Arc;
    use zams_solve::{CircuitBuilder, Source, GROUND};
    let line = RlgcLine::single(1., 10., 250e-9, 0.004, 100e-12);
    let td = line.l[0].sqrt() * line.c[0].sqrt();
    let native = line.l[0].sqrt() / line.c[0].sqrt();
    let gain = (-line.length * (line.r[0] / native)).exp();
    let original = RlgcModel::Fitted {
        z0: 50.,
        model: Arc::new(PassiveModel::from_modes(
            vec![td / 2.; 2],
            vec![0., gain, gain, 0.],
            vec![],
        )?),
    };
    let build = |model: RlgcModel| -> Result<Simulator> {
        let mut b = CircuitBuilder::new();
        let (a, z) = (b.node("a"), b.node("z"));
        b.current(GROUND, a, Source::Pwl(vec![(0., 0.), (1e-9, 0.01)]));
        b.resistor(a, GROUND, 50.);
        b.resistor(z, GROUND, 50.);
        model.stamp(&mut b, &[(a, GROUND), (z, GROUND)])?;
        Simulator::new(
            b.build()?,
            Config {
                adaptive: false,
                initial_step: 0.5e-9,
                max_step: 0.5e-9,
                ..Default::default()
            },
            vec![],
            true,
        )
    };
    let mut old = build(original)?;
    old.advance(2e-9)?;
    let mut image = vec![];
    old.save_analog(&mut image)?;
    let mut fresh = build(PassiveModel::from_rlgc(&line, 50., &[0., 1e8], 0)?)?;
    fresh.restart_analog(image.as_slice())?;
    for end in [5e-9, 6e-9, 10e-9] {
        old.advance(end)?;
        fresh.advance(end)?;
        assert_eq!(fresh.trajectory_hash, old.trajectory_hash);
    }
    Ok(())
}

#[test]
fn diffusive_ltra_card_builds_for_dc_ac_sp_and_hb() -> Result<()> {
    let text = "diffusive wire\nV1 s 0 SIN(1 0.1 1meg) AC 1\nRs s a 50\nO1 a 0 b 0 wire\nRl b 0 50\n.model wire LTRA(len=0.02 r=7905000 l=250n c=100p)\n.ac lin 1 1meg 1meg";
    let deck = parse_spice_str(text, None)?;
    let c = unsafe { deck.build_circuit()? };
    let b = c.node("b").unwrap();
    let expected = 50. / (100. + 3162. * 50.);
    assert!((c.dc(0., &Backend::Auto)?[b.0] / expected - 1.).abs() < 1e-8);
    let physical = RlgcLine::single(0.02, 7_905_000., 250e-9, 0., 100e-12);
    let s21 = physical.scattering(1e6, 50.)?[2];
    let ac = c.ac_sweep(deck.ac.as_ref().unwrap(), &Backend::Auto)?;
    assert!((ac[0].x[b.0] - s21 * 0.5).abs() < 1e-10);
    c.harmonic_balance(1e6, 1)?;
    let ports = parse_spice_str(
        "diffusive ports\nO1 a 0 b 0 wire\n.model wire LTRA(len=0.02 r=7905000 l=250n c=100p)",
        None,
    )?;
    let mut builder = unsafe { ports.circuit_builder()? };
    for name in ["a", "b"] {
        let port = builder.node(name);
        builder.rf_port(port, zams_solve::GROUND, 50., 0.)?;
    }
    let sp = builder.build()?.port_sweep(&[1e6], &Backend::Auto)?;
    assert!((sp[0].s[1][0] - s21).abs() < 1e-10);
    Ok(())
}

#[test]
fn cold_distortionless_step_lands_before_the_far_end_jumps() -> Result<()> {
    let deck = "Vsrc src 0 1\nRs src a 50\nO1 a 0 out 0 wire\nRl out 0 50\n.model wire LTRA(len=1 r=10 l=250n g=4m c=100p)";
    let build = || {
        Simulator::new(
            parse_netlist(deck)?,
            Config {
                method: zams_solve::Method::BackwardEuler,
                adaptive: false,
                initial_step: 10e-9,
                max_step: 10e-9,
                ..Default::default()
            },
            vec![],
            false,
        )
    };
    let mut sim = build()?;
    let far = sim.circuit.node("out").unwrap();
    let td = (250e-9_f64).sqrt() * (100e-12_f64).sqrt();
    let mut image = Vec::new();
    sim.save_analog(&mut image)?;
    let mut restored = build()?;
    restored.restart_analog(image.as_slice())?;
    for s in [&mut sim, &mut restored] {
        let step = s.step(10e-9)?.0;
        assert_eq!(step.end, td);
        for u in [0., 0.25, 0.5, 0.75, 1.] {
            assert_eq!(step.node_at(far, u), 0.);
        }
        assert!((s.voltage(far) - 0.5 * (-0.2_f64).exp()).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn two_unit_segmented_line_resolves_a_hundred_ps_edge() -> Result<()> {
    let text = "fast edge\nV1 a 0 PWL(0 0 100p 1)\nO1 a 0 out 0 wire\nRl out 0 50\n.model wire LTRA(len=2 r=10 l=250n c=100p)";
    let mut sim = simulator(text, 1)?;
    let out = sim.circuit.node("out").unwrap();
    sim.advance(10e-9_f64.next_down())?;
    assert_eq!(sim.voltage(out), 0.);
    sim.advance(10.1e-9)?;
    assert!((sim.voltage(out) - (-0.2_f64).exp()).abs() < 0.005);
    Ok(())
}

// Keep the historical line histories byte-identical. The original, unbound
// images must fail. Exercise each historical operator with the SOLVPOL2
// parameter fingerprint for that realization (without launch queues).
fn line_fixture_with_policy(
    original: &[u8],
    context: &[u8],
    params: u64,
    policy: zams_api::ResolvedSolverPolicy,
) -> Vec<u8> {
    use zams_solve::{fnv1a, FNV_OFFSET};
    let (body, checksum) = original.split_last_chunk::<8>().unwrap();
    assert_eq!(fnv1a(FNV_OFFSET, body).to_le_bytes(), *checksum);
    let at = body.strip_suffix(context).unwrap().len() - 8;
    let record = zams_api::encode_solvpol2(&policy).unwrap();
    let mut image = body[..at].to_vec();
    image[16..24].copy_from_slice(&params.to_le_bytes());
    image.extend_from_slice(&(record.len() as u64).to_le_bytes());
    image.extend_from_slice(&record);
    image.extend_from_slice(&body[at..]);
    image.extend_from_slice(&fnv1a(FNV_OFFSET, &image).to_le_bytes());
    image
}

#[test]
fn reads_ecc83ce_segmented_checkpoint_with_a_cold_launch_in_flight() -> Result<()> {
    // Generated by the legacy writer with this deck, fixed step, cold start and a
    // save_analog_with_context at 2 ns. Its 128-section record has no queues.
    let build = |r, legacy| {
        let deck = parse_spice_str(
            &format!("* cold launch\nVsrc a 0 1\nO1 a 0 out 0 wire\nRl out 0 50\n.model wire LTRA(len=1 r={r} l=250n c=100p)"),
            None,
        )?;
        // The historical writer allocated i(Vsrc) before the line terminals.
        let deck = if legacy {
            deck.for_legacy_checkpoint()
        } else {
            deck
        };
        Simulator::new(
            deck.builtin_builder()?.build()?,
            Config {
                adaptive: false,
                initial_step: 1e-9,
                max_step: 1e-9,
                ..Default::default()
            },
            vec![],
            false,
        )
    };
    // Updated only the ZAMSCKP header and FNV-1a checksum.
    const IMAGE: [u8; 764] = [
        90, 65, 77, 83, 67, 75, 80, 0x00, 173, 254, 221, 127, 153, 32, 92, 204, 225, 242, 204, 109,
        170, 249, 176, 79, 1, 0, 0, 0, 0, 0, 0, 0, 126, 62, 126, 214, 131, 72, 41, 54, 149, 214,
        38, 232, 11, 46, 33, 62, 0, 0, 0, 0, 0, 0, 0, 240, 127, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 240, 63, 79, 248, 83, 7, 24, 176, 147, 191, 0, 0, 0, 0, 0, 0, 0, 128, 229, 143, 16,
        176, 121, 192, 193, 63, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0,
        0, 0, 0, 0, 0, 128, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0,
        128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 97, 60, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0,
        149, 214, 38, 232, 11, 46, 33, 62, 86, 1, 79, 83, 119, 90, 197, 61, 2, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 229, 143, 16, 176, 121, 192, 193, 63,
        0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 41, 201, 180, 123, 168, 103, 102, 63, 0, 0,
        0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 149, 214, 38, 232, 11, 46, 17, 62, 4, 0, 0, 0, 0,
        0, 0, 0, 221, 40, 142, 58, 130, 237, 193, 63, 0, 0, 0, 0, 0, 0, 0, 0, 126, 110, 198, 69,
        73, 24, 194, 63, 0, 0, 0, 0, 0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 56, 81, 8, 140, 242, 63,
        227, 61, 0, 0, 0, 0, 0, 0, 0, 0, 171, 226, 9, 36, 225, 109, 227, 61, 0, 0, 0, 0, 0, 0, 0,
        0, 149, 214, 38, 232, 11, 46, 33, 62, 4, 0, 0, 0, 0, 0, 0, 0, 229, 143, 16, 176, 121, 192,
        193, 63, 0, 0, 0, 0, 0, 0, 0, 0, 221, 40, 142, 58, 130, 237, 193, 63, 0, 0, 0, 0, 0, 0, 0,
        0, 4, 0, 0, 0, 0, 0, 0, 0, 57, 223, 108, 53, 197, 39, 243, 61, 0, 0, 0, 0, 0, 0, 0, 0, 242,
        25, 9, 216, 233, 86, 243, 61, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 149,
        214, 38, 232, 11, 46, 17, 62, 0, 0, 0, 0, 0, 0, 240, 63, 5, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 149, 214, 38, 232, 11, 46, 17, 62, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 7, 0, 0,
        0, 0, 0, 0, 0, 101, 99, 99, 56, 51, 99, 101, 10, 18, 24, 211, 73, 127, 34, 210,
    ];
    let mut sim = build(10, true)?;
    assert!(sim.restart_analog(&IMAGE[..]).is_err());
    let image = line_fixture_with_policy(
        &IMAGE,
        b"ecc83ce",
        12_127_554_484_866_258_129,
        sim.circuit.resolved_policy(&sim.config)?,
    );
    assert!(build(10, false)?.restart_analog(&image[..]).is_err());
    assert!(build(11, true)?.restart_analog(&image[..]).is_err());
    assert_eq!(sim.restart_analog_with_context(&image[..])?, b"ecc83ce");
    assert_eq!(sim.time, 2e-9);
    let mut disk = vec![];
    sim.save_analog(&mut disk)?;
    let mut resumed = build(10, true)?;
    resumed.restart_analog(disk.as_slice())?;
    let far = sim.circuit.node("out").unwrap();
    let td = (250e-9_f64).sqrt() * (100e-12_f64).sqrt();
    for s in [&mut sim, &mut resumed] {
        s.advance(td.next_down())?;
        assert_eq!(s.voltage(far), 0.);
        s.advance(td)?;
        assert!(s.voltage(far) > 0.9);
    }
    assert_eq!(sim.trajectory_hash, resumed.trajectory_hash);
    Ok(())
}

#[test]
fn independent_segmented_sine_lines_have_bounded_breakpoints() -> Result<()> {
    let circuit = parse_netlist("V1 a 0 SIN(0 1 100meg)\nO1 a 0 x 0 short\nRx x 0 50\nV2 b 0 SIN(0 1 80meg)\nO2 b 0 y 0 long\nRy y 0 50\n.model short LTRA(len=1 r=10 l=250n c=100p)\n.model long LTRA(len=1.173 r=10 l=250n c=100p)")?;
    for method in [
        zams_solve::Method::TrBdf2,
        zams_solve::Method::BackwardEuler,
    ] {
        let mut sim = Simulator::new(
            circuit.clone(),
            Config {
                method,
                adaptive: false,
                initial_step: 0.37e-9,
                max_step: 0.37e-9,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let stop = 100e-9;
        let mut arrivals = 0;
        for _ in 0..1000 {
            let next = sim.circuit.next_break(sim.time);
            let step = sim.step(stop)?.0;
            arrivals += usize::from(next == Some(step.end));
            if sim.time == stop {
                break;
            }
        }
        assert_eq!(sim.time, stop, "{method:?}: {arrivals} arrivals");
        assert!(arrivals < 200, "{method:?}: {arrivals} arrivals");
    }
    Ok(())
}

#[test]
fn distortionless_line_interpolates_delayed_launch_endpoints() -> Result<()> {
    let circuit = parse_netlist("Vsrc src 0 PWL(0 0 2n 1)\nRs src a 50\nO1 a 0 out 0 wire\nRl out 0 50\n.model wire LTRA(len=1 r=10 l=250n g=4m c=100p)")?;
    let far = circuit.node("out").unwrap();
    let mut sim = Simulator::new(
        circuit,
        Config {
            adaptive: false,
            initial_step: 10e-9,
            max_step: 10e-9,
            ..Default::default()
        },
        vec![],
        true,
    )?;
    let td = (250e-9_f64).sqrt() * (100e-12_f64).sqrt();
    for fraction in [0., 0.25, 0.75, 1.] {
        sim.advance(td + fraction * 2e-9)?;
        assert!((sim.voltage(far) - 0.5 * (-0.2_f64).exp() * fraction).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn restores_mixed_legacy_channels_on_a_one_ps_ramp() -> Result<()> {
    use zams_solve::{CircuitBuilder, Source, GROUND};
    // Saved by the legacy writer at the end of the ramp, with both waves in flight.
    // The second line used a constant gain with two half-delay histories.
    // Updated only the ZAMSCKP header and FNV-1a checksum.
    const IMAGE: [u8; 1035] = [
        90, 65, 77, 83, 67, 75, 80, 0x00, 169, 108, 116, 246, 84, 250, 212, 173, 47, 32, 101, 85,
        253, 26, 127, 242, 1, 0, 0, 0, 0, 0, 0, 0, 135, 134, 227, 101, 240, 101, 241, 61, 17, 234,
        45, 129, 153, 151, 113, 61, 0, 0, 0, 0, 0, 0, 0, 240, 127, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 240, 63, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 110, 77, 186, 102,
        213, 120, 164, 191, 126, 110, 198, 69, 73, 24, 194, 63, 0, 0, 0, 0, 0, 0, 0, 0, 10, 99,
        255, 81, 24, 26, 194, 63, 0, 0, 0, 0, 0, 0, 0, 0, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0,
        0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0,
        0, 128, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 96, 188, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0,
        0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0,
        0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 0, 0, 0, 0, 0, 128, 0, 0, 17, 234, 45, 129, 153,
        151, 113, 61, 209, 241, 32, 129, 27, 128, 22, 61, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 126, 110, 198, 69, 73, 24, 194, 63, 0, 0, 0, 0, 0, 0,
        0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 28, 195, 72, 143, 195, 240, 12, 63, 0, 0, 0, 0, 0, 0, 0, 0,
        1, 0, 0, 0, 0, 0, 0, 0, 17, 234, 45, 129, 153, 151, 113, 61, 4, 0, 0, 0, 0, 0, 0, 0, 126,
        110, 198, 69, 73, 24, 194, 63, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 25, 189, 249, 167, 64, 229, 67, 61, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 17, 234,
        45, 129, 153, 151, 113, 61, 155, 43, 161, 134, 155, 132, 22, 61, 2, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 10, 99, 255, 81, 24, 26, 194, 63, 0, 0,
        0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        1, 0, 0, 0, 0, 0, 0, 0, 17, 234, 45, 129, 153, 151, 113, 61, 2, 0, 0, 0, 0, 0, 0, 0, 10,
        99, 255, 81, 24, 26, 194, 63, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 214, 25, 84,
        200, 61, 231, 67, 61, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 17, 234, 45, 129,
        153, 151, 113, 61, 2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        2, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 149, 214,
        38, 232, 11, 46, 17, 62, 0, 0, 0, 0, 0, 0, 240, 63, 8, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 1, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        17, 234, 45, 129, 153, 151, 113, 61, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
        0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 5, 0, 0, 0, 0, 0, 0, 0, 109, 105, 120, 101, 100,
        141, 91, 69, 112, 239, 232, 197, 180,
    ];
    let mut b = CircuitBuilder::new();
    let (a, z, q) = (b.node("a"), b.node("z"), b.node("q"));
    b.voltage(a, GROUND, Source::Pwl(vec![(0., 0.), (1e-12, 1.)]));
    b.resistor(z, GROUND, 50.);
    b.resistor(q, GROUND, 50.);
    for (port, g) in [(z, 0.), (q, 0.004)] {
        let line = RlgcLine::single(1., 10., 250e-9, g, 100e-12);
        PassiveModel::from_rlgc(&line, 50., &[0., 1e8], 0)?
            .stamp(&mut b, &[(a, GROUND), (port, GROUND)])?;
    }
    let circuit = b.build()?;
    let config = Config {
        adaptive: false,
        initial_step: 1e-9,
        max_step: 1e-9,
        ..Default::default()
    };
    assert!(
        Simulator::new(circuit.clone(), config.clone(), vec![], false)
            .unwrap_err()
            .to_string()
            .contains("out-of-band RLGC transient")
    );
    let open = |data: &[u8]| {
        Simulator::from_analog_checkpoint(circuit.clone(), config.clone(), false, data)
    };
    assert!(open(&IMAGE).is_err());
    let image = line_fixture_with_policy(
        &IMAGE,
        b"mixed",
        1_991_169_106_971_977_933,
        circuit.resolved_policy(&config)?,
    );
    let (mut sim, context) = open(&image)?;
    assert_eq!(context, b"mixed");
    assert_eq!(sim.time, 1e-12);
    sim.advance(2e-9)?;
    let mut saved = Vec::new();
    sim.save_analog(&mut saved)?;
    let (mut replay, _) = open(&saved)?;
    for t in [4e-9, 6e-9, 8e-9] {
        sim.advance(t)?;
        replay.advance(t)?;
        assert_eq!(replay.trajectory_hash, sim.trajectory_hash);
    }
    assert!((sim.voltage(q) - (-0.2_f64).exp()).abs() < 1e-12);
    assert!(sim.voltage(z) > 0.8);
    Ok(())
}

#[test]
fn rank_one_dc_preserves_unbalanced_null_mode() -> Result<()> {
    let line = RlgcLine {
        length: 1.,
        r: [1., 3., 3., 9.].map(|v| v * 2_f64.powi(60)).to_vec(),
        g: vec![0.; 4],
        l: vec![1., 0., 0., 1.],
        c: vec![1., 0., 0., 1.],
        rs: None,
        gd: None,
    };
    // The common factor cancels in length/Zref, even when powers of
    // length or reference in the determinant would overflow or underflow.
    for scale in [1., 2_f64.powi(-960), 2_f64.powi(960)] {
        let mut line = line.clone();
        line.length *= scale;
        let s = line.scattering(0., 50. * scale)?;
        // Incident wave (3,-1) is in the exact nullspace of R.
        for (row, expected) in s.as_chunks::<4>().0.iter().zip([0., 0., 3., -1.]) {
            assert!((3. * row[0].re - row[1].re - expected).abs() < 2e-14);
        }
    }
    Ok(())
}

#[test]
fn modal_mtl_transient_worker_and_disk_replay() -> Result<()> {
    let body = "coupled cable
Vsrc s 0 SIN(0 1 35meg)
Rsrc s a 40
Rquiet b 0 50
Rload x 0 75
Rvictim y 0 60
Oline a 0 b 0 x 0 y 0 wire
.model wire MTL(len=0.4 l11=250n l12=50n l22=300n c11=100p c22=100p
+ r11=10 r12=2 r22=12 rs11=10u rs12=2u rs22=12u g11=0.006 g22=0.006)";
    let mut one = simulator(body, 1)?;
    let mut twenty = simulator(body, 20)?;
    let mut replay = simulator(body, 1)?;
    one.advance(6e-9)?;
    twenty.advance(6e-9)?;
    let mut disk = Vec::new();
    one.save_analog(&mut disk)?;
    replay.restart_analog(disk.as_slice())?;
    let y = one.circuit.node("y").unwrap();
    let mut peak = 0_f64;
    for k in 1..=20 {
        let time = 6e-9 + f64::from(k) * 0.5e-9;
        for s in [&mut one, &mut twenty, &mut replay] {
            s.advance(time)?;
        }
        peak = peak.max(one.voltage(y).abs());
        for s in [&twenty, &replay] {
            assert_eq!(one.trajectory_hash, s.trajectory_hash);
            assert!(one
                .x
                .iter()
                .map(|x| x.to_bits())
                .eq(s.x.iter().map(|x| x.to_bits())));
        }
    }
    assert!(peak > 1e-3, "victim response {peak}");
    Ok(())
}

#[test]
fn rank_one_modal_line_transmits_the_physical_nullspace() -> Result<()> {
    use zams_solve::{CircuitBuilder, Source, GROUND};
    let loss = [1., 3., 3., 9.].map(|v| v * 2_f64.powi(60)).to_vec();
    let line = RlgcLine {
        length: 1.,
        r: loss.clone(),
        g: loss,
        l: vec![1., 0., 0., 1.],
        c: vec![1., 0., 0., 1.],
        rs: None,
        gd: None,
    };
    let mut b = CircuitBuilder::new();
    let ports = ["a", "b", "c", "d"].map(|name| b.node(name));
    for node in ports {
        b.resistor(node, GROUND, 1.);
    }
    for (port, amplitude) in ports[..2].iter().zip([3., -1.]) {
        b.current(GROUND, *port, Source::Dc(2. * amplitude));
    }
    line.transient_model(None)?
        .stamp(&mut b, &ports.map(|p| (p, GROUND)))?;
    let sim = Simulator::new(b.build()?, Config::default(), vec![], true)?;
    for (port, expected) in ports.into_iter().zip([3., -1., 3., -1.]) {
        assert!((sim.voltage(port) - expected).abs() < 1e-13);
    }
    Ok(())
}

#[test]
fn resonant_ltra_reflections_preserve_sinusoidal_amplitude() -> Result<()> {
    // Quarter-wave resonance. Each round trip adds a positive, attenuated
    // copy of the drive at the far end (short source and high-Z load).
    let c = parse_netlist("V1 a 0 SIN(0 1 50meg)\nO1 a 0 out 0 wire\nRl out 0 5k\n.model wire LTRA(len=1 r=0.1 l=250n g=40u c=100p)")?;
    let out = c.node("out").unwrap();
    let rho = (5000. - 50.) / (5000. + 50.);
    let gain = (-0.1_f64 / 50.).exp();
    let expected =
        -(1. + rho) * gain * (1. - (rho * gain * gain).powi(40)) / (1. - rho * gain * gain);
    let run = |h, osdi_workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                adaptive: false,
                initial_step: h,
                max_step: h,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(400e-9)?;
        let v = sim.voltage(out);
        assert!((v / expected - 1.).abs() < 0.0005, "{h}: {v} vs {expected}");
        Ok(sim.trajectory_hash)
    };
    for h in [0.37e-9, 0.19e-9] {
        assert_eq!(run(h, 1)?, run(h, 20)?);
    }
    Ok(())
}

#[test]
fn segmented_resonance_refinement() -> Result<()> {
    let c = parse_netlist("V1 a 0 SIN(0 1 150meg)\nO1 a 0 out 0 wire\nRl out 0 5k\n.model wire LTRA(len=1 r=0.1 l=250n c=100p)")?;
    let out = c.node("out").unwrap();
    let run = |h| -> Result<_> {
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                adaptive: false,
                initial_step: h,
                max_step: h,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        sim.advance(200e-9)?;
        Ok(sim.voltage(out))
    };
    // Unlike the distortionless case, R without G also produces local echoes.
    let reference = run(0.03e-9)?;
    assert!(reference > 30.);
    let coarse = run(0.19e-9)?;
    assert!(
        (coarse / reference - 1.).abs() < 0.001,
        "{coarse} vs {reference}"
    );
    Ok(())
}

#[test]
fn lossy_line_pulse_energy_on_different_launch_and_arrival_meshes() -> Result<()> {
    use zams_solve::{CircuitBuilder, Source, GROUND};
    // The first flight boundary at 1 ns splits the rising edge on launch.
    // The received ramp need not be split at the same point.
    let hz: Vec<_> = (0..=100).map(|i| i as f64 * 2e7).collect();
    for g in [0.0004, 0.] {
        let line = RlgcLine::single(0.2, 1., 250e-9, g, 100e-12);
        let RlgcModel::Fitted { model, .. } = PassiveModel::from_rlgc(&line, 50., &hz, 8)? else {
            panic!("expected lossy two-port");
        };
        let mut b = CircuitBuilder::new();
        let [src, tx, rx] = ["src", "tx", "rx"].map(|name| b.node(name));
        b.voltage(
            src,
            GROUND,
            Source::Pwl(vec![
                (0., 0.),
                (0.9e-9, 0.),
                (1.1e-9, 1.),
                (1.7e-9, 1.),
                (1.9e-9, 0.),
            ]),
        );
        b.resistor(src, tx, 50.);
        b.resistor(rx, GROUND, 50.);
        let id = b.passive_channel(&[tx, rx], 50., model)?;
        let c = b.build()?;
        let run = |osdi_workers| -> Result<_> {
            let mut sim = Simulator::new(
                c.clone(),
                Config {
                    initial_step: 0.37e-9,
                    max_step: 0.37e-9,
                    adaptive: false,
                    osdi_workers,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            while sim.time < 5e-9 {
                sim.step(5e-9)?;
                assert!(sim.passive_channel_energy(id) >= -1e-24);
            }
            Ok((sim.passive_channel_energy(id), sim.trajectory_hash))
        };
        let (energy, hash) = run(1)?;
        let (parallel, parallel_hash) = run(20)?;
        assert_eq!(
            (energy.to_bits(), hash),
            (parallel.to_bits(), parallel_hash)
        );
        // With R/L = G/C the line is distortionless. Each linear edge
        // contributes a third of its duration at full incident power.
        let incident = (0.6e-9 + 2. * 0.2e-9 / 3.) * 0.5_f64.powi(2) / 50.;
        if g > 0. {
            let expected = incident * (1. - (-2. * line.length * line.r[0] / 50.).exp());
            assert!((energy - expected).abs() < 1e-24, "{energy} vs {expected}");
        } else {
            // With series loss only, the segmented line dissipates about half as much.
            assert!((0.0039..0.0041).contains(&(energy / incident)), "{energy}");
        }
    }
    Ok(())
}

#[test]
fn skin_loss_below_first_uniform_frequency_bin() -> Result<()> {
    use zams_solve::{AnalyticWaveform, CircuitBuilder, Source, GROUND};
    // W uses automatic scalar synthesis. The low-impedance terminations
    // make the skin resistance significant even at 100 kHz.
    let mut line = RlgcLine::single(1., 0.12, 250e-9, 0., 100e-12);
    line.rs = Some(vec![1e-3]);
    let f = 1e5;
    let (r, t) = scalar(f, 1., &line);
    // Refer the waves to the source (1 ohm), with load reflection 1/3.
    let expected = t * 2. / (C::new(3., 0.) - r);
    let mut b = CircuitBuilder::new();
    let [src, tx, rx] = ["src", "tx", "rx"].map(|name| b.node(name));
    let sin = AnalyticWaveform::parse("sin", &[0., 1., f], 5e-9, 1e-4)?;
    b.named_voltage("drive", src, GROUND, Source::Analytic(sin), C::new(1., 0.))?;
    b.resistor(src, tx, 1.);
    b.resistor(rx, GROUND, 2.);
    line.transient_model(None)?
        .stamp(&mut b, &[(tx, GROUND), (rx, GROUND)])?;
    let c = b.build()?;
    c.map_ac_frequencies(&[f], None, 1, &Backend::Auto, |point| {
        assert!((point.x[rx.0] - expected).abs() < 1e-10);
    })?;
    let run = |osdi_workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                initial_step: 1e-9,
                max_step: 1e-9,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut actual = C::default();
        for i in 0..100 {
            sim.advance(f64::from(900 + i) * 1e-7)?;
            let phase = TAU * f64::from(i) / 100.;
            actual += C::new(phase.sin(), phase.cos()) * (sim.voltage(rx) / 50.);
        }
        assert!(
            (actual - expected).abs() < 1e-4,
            "{actual:?} vs {expected:?}"
        );
        Ok((
            actual.re.to_bits(),
            actual.im.to_bits(),
            sim.trajectory_hash,
        ))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn pulse_third_harmonic_avoids_segment_bragg_reflection() -> Result<()> {
    let c = parse_netlist(
        "V1 src 0 PULSE(0 1 0 75p 75p 75p 300p)
Rs src a 50
O1 a 0 b 0 cable
Rl b 0 50
.model cable LTRA(len=1.28 r=40 l=250n c=100p)",
    )?;
    let src = c.node("src").unwrap();
    let a = c.node("a").unwrap();
    let line = RlgcLine::single(1.28, 40., 250e-9, 0., 100e-12);
    let expected = scalar(10e9, 50., &line).0;
    let run = |osdi_workers| -> Result<_> {
        let mut sim = Simulator::new(
            c.clone(),
            Config {
                initial_step: 5e-12,
                max_step: 5e-12,
                adaptive: false,
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )?;
        let mut incident = C::default();
        let mut reflected = C::default();
        for i in 0..60 {
            sim.advance(f64::from(6000 + i) * 5e-12)?;
            let phase = -TAU * f64::from(i) / 20.;
            let z = C::new(phase.cos(), phase.sin());
            let launch = 0.5 * sim.voltage(src);
            incident += z * launch;
            reflected += z * (sim.voltage(a) - launch);
        }
        let s11 = reflected / incident;
        assert!((s11 - expected).abs() < 1e-4, "{s11:?} vs {expected:?}");
        Ok((s11.re.to_bits(), s11.im.to_bits(), sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}
