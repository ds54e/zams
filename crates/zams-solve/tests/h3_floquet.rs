//! Analytic spectra and an independent full-ring nonlinear transient oracle.
#[path = "support/archived_deck.rs"]
mod archived_deck;
#[path = "support/osdi_dir.rs"]
mod osdi_dir;

use std::{f64::consts::TAU, fmt::Write, fs, path::Path, process::Command};
use zams_solve::{floquet::*, *};

fn fixed(h: f64) -> Config {
    Config {
        method: Method::TrBdf2,
        initial_step: h,
        max_step: h,
        adaptive: false,
        ..Config::default()
    }
}

fn warm(period: f64, max_periods: usize) -> WarmStart {
    WarmStart {
        period,
        max_periods,
        atol: 2e-8,
        rtol: 2e-7,
    }
}

#[test]
fn top_eight_of_twelve_rc_modes() {
    let mut b = CircuitBuilder::new();
    for i in 0..12 {
        let p = b.node(&format!("v{i}"));
        b.capacitor(p, GROUND, 1.);
        b.resistor(p, GROUND, 12. / (i + 1) as f64);
    }
    let mut sim = Simulator::new(b.build().unwrap(), fixed(1. / 64.), vec![], true).unwrap();
    let orbit = PeriodicOrbit::settle(&mut sim, warm(1., 1)).unwrap();
    let map = orbit.monodromy(Boundary::Periodic).unwrap();
    let mu = map.top_multipliers(12).unwrap();
    assert_eq!(mu.len(), 8);
    for (i, m) in mu.iter().enumerate() {
        assert!((m.re - (-((i + 1) as f64) / 12.).exp()).abs() < 5e-6 && m.im.abs() < 1e-10);
    }
    assert!(map.apply(&[0.; 1]).is_err());
    assert!(map.top_multipliers(7).is_err());
}

#[test]
fn complex_seam_on_flow_and_charge_matches_across_directed_cells() {
    // C x' + G x + c x_next' + g x_next = 0. An asymmetric
    // controlled source makes conjugating e^{ik} observable in M*v.
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let z = b.node("z");
    for (p, other) in [(a, z), (z, a)] {
        b.capacitor(p, GROUND, 1.);
        b.resistor(p, GROUND, 1.);
        b.vccs(p, GROUND, other, GROUND, 0.35);
    }
    b.capacitor(a, z, 0.1);
    let mut sim = Simulator::new(b.build().unwrap(), fixed(1. / 128.), vec![], true).unwrap();
    let orbit = PeriodicOrbit::settle(&mut sim, warm(1., 1)).unwrap();
    let seam = [BlochEntry {
        row: z,
        column: a,
        offset: 1,
    }];
    let k = 1.13_f64;
    let map = orbit
        .monodromy(Boundary::Bloch { k, entries: &seam })
        .unwrap();
    let root = Complex64::new((k / 2.).cos(), (k / 2.).sin());
    let pole = (Complex64::new(-1., 0.) - root * 0.35) / (Complex64::new(1.1, 0.) - root * 0.1);
    let mu = Complex64::new(pole.im.cos(), pole.im.sin()) * pole.re.exp();
    let dx = map.apply(&[1., root.re, 0., root.im]).unwrap();
    let v = Complex64::new(dx[0], dx[2]);
    assert!((v - mu).abs() < 2e-5, "{v:?} {mu:?}");
    let values = map.top_multipliers(4).unwrap();
    assert_eq!(values.len(), 2);
    assert!(values.iter().any(|&v| (v - mu).abs() < 2e-5));
    let conjugate = Complex64::new(mu.re, -mu.im);
    assert!(values.iter().all(|&v| (v - conjugate).abs() > 1e-3));
    assert!(orbit
        .monodromy(Boundary::Bloch {
            k,
            entries: &[seam[0], seam[0]]
        })
        .is_err());
}

#[test]
fn clock_word_and_charge_projection_preserve_the_switched_rc_tangent() {
    let mut b = CircuitBuilder::new();
    let p = b.node("v");
    b.capacitor(p, GROUND, 1.);
    b.resistor(p, GROUND, 2.);
    b.current(GROUND, p, Source::Dc(1.));
    let sw = b.switch(Switch {
        p,
        n: GROUND,
        control: None,
        ron: 1.,
        roff: 10.,
        threshold: 0.,
        hysteresis: 0.,
        on: false,
    });
    let mut sim = Simulator::new(b.build().unwrap(), fixed(1. / 64.), vec![], true).unwrap();
    assert!(
        PeriodicOrbit::settle_clocked(&mut sim, warm(1., 1), &[0.5, 1.], |i, _| vec![(sw, i == 0)])
            .is_err()
    );
    let orbit = PeriodicOrbit::settle_clocked(&mut sim, warm(1., 32), &[0.5, 1.], |i, _| {
        vec![(sw, i == 0)]
    })
    .unwrap();
    assert!(orbit.periods > 1 && orbit.closure_error <= 1.);
    let mu = orbit
        .monodromy(Boundary::Periodic)
        .unwrap()
        .apply(&[1.])
        .unwrap()[0];
    assert!((mu - (-1.05_f64).exp()).abs() < 1e-5, "{mu}");
}

#[test]
fn moving_switch_landings_match_a_dense_transient_difference() {
    // The gate integrates a sinusoid. An offset changes both switching
    // times, feeding a nonzero off-diagonal entry into the period map.
    let build = |initial: [f64; 2]| {
        let mut b = CircuitBuilder::new();
        let gate = b.node("gate");
        let out = b.node("out");
        for (node, v) in [(gate, initial[0]), (out, initial[1])] {
            b.ic(node, v);
            b.capacitor(node, GROUND, 1.);
        }
        b.smooth_current(GROUND, gate, |t| {
            let (s, c) = (TAU * t).sin_cos();
            (0.25 * TAU * s, 0.25 * TAU * TAU * c)
        });
        b.current(GROUND, out, Source::Dc(1.));
        b.switch(Switch {
            p: out,
            n: GROUND,
            control: Some((gate, GROUND)),
            ron: 0.5,
            roff: 5.,
            threshold: 0.28,
            hysteresis: 0.03,
            on: false,
        });
        Simulator::new(b.build().unwrap(), fixed(1. / 128.), vec![], false).unwrap()
    };
    let mut sim = build([0.1, 0.]);
    let orbit = PeriodicOrbit::settle(&mut sim, warm(1., 40)).unwrap();
    assert_eq!(orbit.path().events.len(), 2);
    let map = orbit.monodromy(Boundary::Periodic).unwrap();
    let mut fd = [[0.; 2]; 2];
    for j in 0..2 {
        let delta = 1e-5;
        let solve = |d| {
            let mut initial = [sim.x[0], sim.x[1]];
            initial[j] += d;
            let mut trial = build(initial);
            trial.advance(1.).unwrap();
            trial.x
        };
        let plus = solve(delta);
        let minus = solve(-delta);
        let mut unit = [0.; 2];
        unit[j] = 1.;
        let column = map.apply(&unit).unwrap();
        for i in 0..2 {
            fd[i][j] = (plus[i] - minus[i]) / (2. * delta);
            assert!(
                (column[i] - fd[i][j]).abs() < 1e-3 * (1. + fd[i][j].abs()),
                "M[{i},{j}] = {}, transient difference {}",
                column[i],
                fd[i][j]
            );
        }
    }
    assert!(fd[1][0].abs() > 0.1);
    let trace = fd[0][0] + fd[1][1];
    let disc = ((fd[0][0] - fd[1][1]).powi(2) + 4. * fd[0][1] * fd[1][0]).sqrt();
    for (mu, wanted) in map
        .top_multipliers(2)
        .unwrap()
        .iter()
        .zip([(trace + disc) / 2., (trace - disc) / 2.])
    {
        assert!((mu.re / wanted - 1.).abs() < 1e-3 && mu.im.abs() < 1e-8);
    }
}

// Four differently clocked PSP103 shunts, loaded capacitors and resistive
// nearest-neighbor coupling per unit cell. The expanded ring repeats this
// physical netlist four times. Binary fractions keep all strobes representable.
const T: f64 = 1. / (1u64 << 36) as f64;
fn ring(tiles: usize, regenerative: bool) -> String {
    let base = archived_deck::read_deck(
        &osdi_dir::osdi_dir().join("oracle/decks/psp103_inv_tran_0p5ps.sp"),
    );
    let include = base.lines().find(|l| l.starts_with(".include")).unwrap();
    let mos = base
        .lines()
        .find_map(|l| l.strip_prefix("Nmn out in "))
        .unwrap();
    let mut text = format!("Four-phase PSP103 ring\n{include}\n.option temp=27 reltol=1e-7 abstol=1e-15 vntol=1e-9\nVdd rail 0 0.3\n");
    for i in 0..4 {
        writeln!(
            text,
            "Vclk{i} clk{i} 0 PULSE(0.38 1.1 {:.17e} {:.17e} {:.17e} {:.17e} {T:.17e})",
            (8 * i + 1) as f64 * T / 32.,
            T / 16.,
            T / 16.,
            T * 0.375
        )
        .unwrap();
    }
    for i in 0..tiles {
        let clock = i % 4;
        let next = (i + 1) % tiles;
        writeln!(
            text,
            "Nm{i} x{i} clk{clock} {mos}\nC{i} x{i} 0 70f\nRb{i} rail x{i} 5k"
        )
        .unwrap();
        if !regenerative || clock != 3 {
            writeln!(text, "Rc{i} x{i} x{next} 800").unwrap();
        }
    }
    text
}

fn native_control() -> String {
    format!(
        ".control\npre_osdi {}\n",
        osdi_dir::osdi_dir().join("osdi/psp103.osdi").display()
    )
}

fn full_ring(dir: &Path, amps: f64, regenerative: bool) -> Vec<Vec<f64>> {
    let mut s = ring(16, regenerative);
    if regenerative {
        for i in [3, 7, 11, 15] {
            let next = (i + 1) % 16;
            writeln!(s, "Gfb{i} x{i} x{next} x{next} x{i} 0.5m").unwrap();
        }
    }
    // A single localized charge pulse excites all four cell wave numbers.
    let kick = 100. * T;
    // Leave time for faster modes to decay before the stroboscopic fit.
    let begin = if regenerative { 150. * T } else { 110. * T };
    let end = begin + 10. * T;
    writeln!(
        s,
        "Ik 0 x0 PWL(0 0 {kick:.17e} 0 {:.17e} {amps:e} {:.17e} 0)",
        kick + T / 16.,
        kick + T / 8.
    )
    .unwrap();
    s.push_str(&native_control());
    let data = dir.join("out.dat");
    write!(
        s,
        "set wr_singlescale\nset numdgt=16\ntran {:.17e} {:.17e} {:.17e} {:.17e}\nwrdata {}",
        T / 32.,
        end + T,
        begin - T,
        T / 32.,
        data.display()
    )
    .unwrap();
    for i in 0..16 {
        write!(s, " v(x{i})").unwrap();
    }
    s.push_str("\nquit\n.endc\n.end\n");
    let net = dir.join("ring.sp");
    fs::write(&net, s).unwrap();
    let run = Command::new(osdi_dir::osdi_dir().join("local/bin/ngspice"))
        .arg("-b")
        .arg(net)
        .current_dir(dir)
        .output()
        .unwrap();
    assert!(
        run.status.success() && data.is_file(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let data_text = fs::read_to_string(&data).unwrap();
    fs::remove_file(data).unwrap();
    let rows: Vec<Vec<f64>> = data_text
        .lines()
        .map(|l| l.split_whitespace().map(|s| s.parse().unwrap()).collect())
        .collect();
    [begin, end]
        .into_iter()
        .map(|t| {
            let i = rows.partition_point(|p| p[0] < t);
            let (a, b) = (&rows[i - 1], &rows[i]);
            let u = (t - a[0]) / (b[0] - a[0]);
            (1..=16).map(|j| a[j] + u * (b[j] - a[j])).collect()
        })
        .collect()
}

#[test]
#[ignore = "requires third_party/osdi with the archived IHP PSP103 deck, model, and ngspice"]
fn four_tile_bloch_rates_predict_sixteen_tile_psp103_transient() {
    for regenerative in [true, false] {
        compare_ring(regenerative);
    }
}

fn compare_ring(regenerative: bool) {
    let deck = parse_spice_str(
        &(ring(4, regenerative) + &native_control() + "tran 1p 1n\n.endc\n.end\n"),
        None,
    )
    .unwrap();
    // Only the locally installed PSP103 descriptor from the archived deck.
    let mut builder = unsafe { deck.circuit_builder() }.unwrap();
    let first = builder.node("x0");
    let last = builder.node("x3");
    if regenerative {
        builder.vccs(last, first, first, last, 0.5e-3);
    }
    let mut sim = Simulator::new(builder.build().unwrap(), fixed(T / 32.), vec![], true).unwrap();
    let orbit = PeriodicOrbit::settle(&mut sim, warm(T, 400)).unwrap();
    let seam = [
        BlochEntry {
            row: last,
            column: first,
            offset: 1,
        },
        BlochEntry {
            row: first,
            column: last,
            offset: -1,
        },
    ];
    let mut predictions = vec![];
    for j in 0..4 {
        let k = TAU * j as f64 / 4.;
        let map = orbit
            .monodromy(Boundary::Bloch { k, entries: &seam })
            .unwrap();
        let mu = map.top_multipliers(32).unwrap();
        predictions.push(mu[0].abs().ln() / T);
    }

    let dir = std::env::temp_dir().join(format!("xezim-h3-psp-{}", std::process::id()));
    fs::create_dir_all(&dir).unwrap();
    let amplitude = if regenerative { 1e-5 } else { 1e-4 };
    let plus = full_ring(&dir, amplitude, regenerative);
    let minus = full_ring(&dir, -amplitude, regenerative);
    fs::remove_dir_all(dir).unwrap();
    for (j, rate) in predictions.iter().enumerate() {
        let k = TAU * j as f64 / 4.;
        let amplitude = |t: usize| {
            (0..4)
                .map(|phase| {
                    let mut mode = Complex64::default();
                    for cell in 0..4 {
                        let theta = -k * cell as f64;
                        let i = 4 * cell + phase;
                        mode +=
                            Complex64::new(theta.cos(), theta.sin()) * (plus[t][i] - minus[t][i]);
                    }
                    mode.abs().powi(2)
                })
                .sum::<f64>()
                .sqrt()
        };
        let measured = (amplitude(1) / amplitude(0)).ln() / (10. * T);
        let relative = ((rate - measured) / measured).abs();
        eprintln!(
            "PSP103 regenerative={regenerative} k={k:.4}, Floquet {rate:.6e}/s, full transient {measured:.6e}/s, error {:.3}%",
            100. * relative
        );
        if regenerative && j == 2 {
            assert!(measured > 0.);
        }
        if !regenerative && j == 0 {
            // Uniform coupling currents cancel. This bounds the PSP103
            // contribution: the passive bias resistor alone decays at 1/RC.
            assert!(-measured > 1.5 / (5000. * 70e-15));
        }
        assert!(relative <= 0.10);
    }
}
