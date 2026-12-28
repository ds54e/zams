#![forbid(unsafe_code)]

use zams_solve::{
    linear::Backend, parse_netlist, Circuit, Complex64, Config, ConstraintAnalysis, Method, Result,
    Simulator,
};

#[test]
fn high_loss_line_resolves_the_launch_with_embedded_lte() -> Result<()> {
    // Loaded ABCD response of three pulses in a 16 ns window, summed
    // through 96,000 harmonics. Include the point just before the front.
    for (loss, tolerance, reference) in [
        (
            "r=50k",
            1e-5,
            [0., 0.000438676, 0.016599306, 0.138658370, 0.430889867],
        ),
        (
            "g=30",
            1e-4,
            [0., 0.001276058, 0.017676180, 0.049319129, 0.061991420],
        ),
    ] {
        let circuit = parse_netlist(&format!(
            "V1 in 0 PULSE(0 1 100p 50p 50p 400p 2n)
Rs in a 50
O1 a 0 b 0 m
.model m LTRA(len=0.01 l=250n c=200p {loss})
Rl b 0 1k"
        ))?;
        let far = circuit.node("b").unwrap();
        let run = |method, osdi_workers, atol| -> Result<_> {
            let config = Config {
                method,
                initial_step: 0.2e-12,
                max_step: 20e-12,
                atol,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
            let mut trace = Vec::new();
            let mut samples = [160., 180., 220., 320., 4620.]
                .into_iter()
                .zip(reference)
                .peekable();
            while sim.time < 6e-9 {
                let s = sim.step(6e-9)?.0;
                assert!(
                    sim.stats.accepted < 15_000,
                    "{method:?} {loss} t={:e}",
                    s.end
                );
                while let Some((ps, expected)) = samples.next_if(|&(ps, _)| ps * 1e-12 <= s.end) {
                    let v = s.node_at(far, (ps * 1e-12 - s.start) / (s.end - s.start));
                    assert!(
                        (v - expected).abs() < tolerance,
                        "{method:?} {loss} {ps} ps: {v}"
                    );
                    trace.push(v.to_bits());
                }
            }
            assert!(samples.next().is_none());
            Ok((sim.stats.accepted, sim.trajectory_hash, trace))
        };
        for method in [
            Method::SpiceTrap,
            Method::Gear2,
            Method::BackwardEuler,
            Method::TrBdf2,
        ] {
            for atol in [circuit.newton_tolerances()[2], Config::default().atol] {
                assert_eq!(run(method, 1, atol)?, run(method, 4, atol)?);
            }
        }
    }
    Ok(())
}

fn check_fixed_steps(
    c: &Circuit,
    method: Method,
    h: f64,
    check: impl Fn(&mut Simulator) -> Result<()>,
) -> Result<()> {
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method,
            adaptive: false,
            initial_step: h,
            max_step: h,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        check(&mut sim)?;
        Ok((sim.stats.accepted, sim.trajectory_hash))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn weak_reflection_changes_the_slope_of_an_ongoing_ramp() -> Result<()> {
    // At 2 TD the source reflects the load's 20% return on top of
    // the ramp. The resulting change of slope must land at 3 TD.
    let c = parse_netlist("V1 a 0 PWL(0 0 8 1)\nT1 a 0 b 0 Z0=50 TD=1\nRl b 0 75")?;
    check_fixed_steps(&c, Method::SpiceTrap, 0.1875, |sim| {
        sim.advance(2.25)?;
        assert_eq!(sim.circuit.next_break(sim.time), Some(3.));
        Ok(())
    })
}

#[test]
fn switch_launch_between_source_corners_lands_at_the_matched_load() -> Result<()> {
    // Negative VH gives a continuous switch. Its entire transition falls
    // in a step 1/8 the preceding length, inside a single control ramp.
    let c = parse_netlist(
        "V1 rail 0 1
Vg g 0 PWL(0 0 1n 1)
S1 rail a g 0 gate
.model gate SW(ron=50 roff=1meg vt=0.504 vh=-0.003)
T1 a 0 b 0 Z0=50 TD=468.75p
Rl b 0 50",
    )?;
    let b = c.node("b").unwrap();
    for method in [Method::SpiceTrap, Method::Gear2] {
        check_fixed_steps(&c, method, 62.5e-12, |sim| {
            sim.advance(507.8125e-12)?;
            let mut landed = [false; 2];
            let low = 50. / (1e6 + 50.);
            while sim.time < 1.2e-9 {
                let s = sim.step(1.2e-9)?.0;
                let u = (s.end - 968.75e-12) / 7.8125e-12;
                let expected = low + (0.5 - low) * u.clamp(0., 1.);
                let v = sim.voltage(b);
                assert!(
                    (v - expected).abs() < 1e-10,
                    "{method:?} t={:e}: {v}",
                    s.end
                );
                landed[0] |= u.abs() < 1e-12;
                landed[1] |= (u - 1.).abs() < 1e-12;
            }
            assert_eq!(landed, [true; 2]);
            Ok(())
        })?;
    }
    Ok(())
}

#[test]
fn lossy_cascade_does_not_undershoot_before_the_fastest_flight() -> Result<()> {
    // Unequal series losses couple the two LC modes across the cascade.
    let c = parse_netlist(
        "V1 s 0 PULSE(0 1 64p 128p 128p 384p 1n)
Rs s a 50
O1 a 0 b 0 x 0 y 0 wire
R1 b 0 50
R2 x 0 50
R3 y 0 50
.model wire MTL(len=0.1 l11=250n l12=25n l22=250n c11=100p c22=100p r11=10 r22=20)",
    )?;
    let x = c.node("x").unwrap();
    let arrival = 64e-12 + 0.1 * (225e-9_f64 * 100e-12).sqrt();
    check_fixed_steps(&c, Method::SpiceTrap, 1e-12, |sim| {
        while sim.time < 750e-12 {
            sim.step(750e-12)?;
            assert!(sim.stats.accepted < 2000, "t={:e}", sim.time);
            if sim.time < arrival {
                let v = sim.voltage(x);
                assert!(v >= -1e-6, "t={:e}: {v}", sim.time);
            }
        }
        assert!(sim.voltage(x) > 0.45);
        Ok(())
    })
}

#[test]
fn adaptive_three_conductor_lossy_cascade_bounds_arrivals() -> Result<()> {
    // Unequal losses mix all three modes at every internal junction.
    let c = parse_netlist(
        "V1 s 0 PULSE(0 1 64p 256p 256p 384p 2n)
Rs s a 50
O1 a 0 b 0 c 0 x 0 y 0 z 0 wire
Rb b 0 50
Rc c 0 50
Rx x 0 50
Ry y 0 50
Rz z 0 50
.model wire MTL(len=0.1 l11=250n l22=250n l33=250n l12=25n l23=20n \
                c11=100p c22=100p c33=100p r11=10 r22=20 r33=30)",
    )?;
    let [x, y, z] = ["x", "y", "z"].map(|name| c.node(name).unwrap());
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::SpiceTrap,
            adaptive: true,
            initial_step: 0.5e-12,
            max_step: 20e-12,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        let mut peaks = [0_f64; 3];
        // The 2 ps ramp limit requires 800 steps. Allow fewer than
        // another 800 for modal arrivals and adaptive restarts.
        while sim.time < 1.6e-9 {
            sim.step(1.6e-9)?;
            assert!(sim.stats.accepted < 1600, "t={:e}", sim.time);
            for (peak, node) in peaks.iter_mut().zip([x, y, z]) {
                *peak = peak.max(sim.voltage(node).abs());
            }
        }
        assert!(
            peaks[0] > 0.45 && peaks[1] > 0.01 && peaks[2] > 0.01,
            "{peaks:?}"
        );
        Ok((sim.stats.accepted, sim.trajectory_digest().unwrap()))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn matched_pulse_return_to_zero_does_not_relay_an_arrival() -> Result<()> {
    // At 49 ohms V + Z0*I retains roundoff on the last nonzero sample.
    let c = parse_netlist(
        "V1 a 0 PULSE(0 1 1 1 1 1 32)
T1 a 0 b 0 Z0=49 TD=5
Rl b 0 49",
    )?;
    let b = c.node("b").unwrap();
    check_fixed_steps(&c, Method::SpiceTrap, 0.125, |sim| {
        sim.advance(4.)?;
        let mut arrivals = Vec::new();
        while sim.time < 15. {
            let next = sim.circuit.next_break(sim.time);
            let end = sim.step(15.)?.0.end;
            if next == Some(end) {
                arrivals.push(end);
            }
            if end == 9. {
                // Restart on the falling edge. The next break should
                // still be the start of the next source pulse.
                let mut image = Vec::new();
                sim.save_analog(&mut image)?;
                let (mut resumed, _) = Simulator::from_analog_checkpoint(
                    c.clone(),
                    sim.config.clone(),
                    true,
                    image.as_slice(),
                )?;
                resumed.step(15.)?;
                assert_eq!(resumed.circuit.next_break(resumed.time), Some(33.));
            }
            let expected = (end - 6.).min(9. - end).clamp(0., 1.);
            assert!((sim.voltage(b) - expected).abs() < 1e-14, "t={end}");
        }
        assert_eq!(arrivals, [6., 7., 8., 9.]);
        Ok(())
    })
}

#[test]
fn matched_sine_fanout_does_not_relay_arrivals() -> Result<()> {
    let c = parse_netlist(
        "V1 a 0 SIN(0 1 100meg)
T1 a 0 b 0 Z0=50 TD=1.017n
T2 a 0 c 0 Z0=50 TD=1.303n
T3 a 0 d 0 Z0=50 TD=1.711n
T4 a 0 e ref Z0=50 TD=2.139n
Vr ref 0 1k
R1 b 0 50
R2 c 0 50
R3 d 0 50
R4 e ref 50",
    )?;
    let nodes = ["b", "c", "d", "e"].map(|name| c.node(name).unwrap());
    for method in [Method::SpiceTrap, Method::Gear2, Method::BackwardEuler] {
        check_fixed_steps(&c, method, 50e-12, |sim| {
            let mut arrivals = 0;
            while sim.time < 50e-9 {
                let next = sim.circuit.next_break(sim.time);
                let s = sim.step(50e-9)?.0;
                arrivals += usize::from(next == Some(s.end));
                assert!(sim.stats.accepted < 1100, "{method:?} t={:e}", sim.time);
                for (p, td) in nodes.into_iter().zip([1.017, 1.303, 1.711, 2.139]) {
                    let phase = std::f64::consts::TAU * 1e8 * (s.end - td * 1e-9).max(0.);
                    let v = sim.voltage(p) - if p == nodes[3] { 1000. } else { 0. };
                    assert!(
                        (v - phase.sin()).abs() < 2e-4,
                        "{method:?} t={:e}: {v}",
                        s.end
                    );
                }
            }
            assert_eq!(arrivals, 4, "{method:?}");
            Ok(())
        })?;
    }
    Ok(())
}

#[test]
fn matched_fanout_does_not_multiply_arrivals() -> Result<()> {
    let c = parse_netlist(
        "V1 a 0 PULSE(0 1 1n 1n 1n 5n 20n)
R1 a b 50
C1 b 0 1p
T1 b 0 t1 0 Z0=50 TD=1n
T2 b 0 t2 0 Z0=50 TD=1.3n
T3 b 0 t3 0 Z0=50 TD=1.7n
T4 b 0 t4 0 Z0=50 TD=2.1n
Rt1 t1 0 50
Rt2 t2 0 50
Rt3 t3 0 50
Rt4 t4 0 50",
    )?;
    let nodes = ["b", "t1", "t2", "t3", "t4"].map(|name| c.node(name).unwrap());
    let run = |method, osdi_workers| -> Result<_> {
        let cfg = Config {
            method,
            initial_step: 1e-12,
            max_step: 1e-10,
            atol: 1e-6,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        // The four matched loads present 12.5 ohms. The divider has
        // gain 1/5 and a 10 ps time constant, giving 98 mV at mid-ramp.
        let mut samples = [0., 20., 40.]
            .into_iter()
            .flat_map(|cycle| {
                nodes
                    .into_iter()
                    .zip([1.5, 2.5, 2.8, 3.2, 3.6])
                    .map(move |(node, ns)| (node, (cycle + ns) * 1e-9))
            })
            .peekable();
        while sim.time < 50e-9 {
            let s = sim.step(50e-9)?.0;
            assert!(sim.stats.accepted < 5000, "t={:e}", sim.time);
            if let Some((node, t)) = samples.next_if(|&(_, t)| t <= s.end) {
                let v = s.node_at(node, (t - s.start) / (s.end - s.start));
                assert!((v - 0.098).abs() < 1e-4, "{t:e}: {v}");
            }
        }
        assert!(samples.next().is_none());
        Ok(sim.trajectory_hash)
    };
    for method in [
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
        Method::TrBdf2,
    ] {
        assert_eq!(run(method, 1)?, run(method, 4)?);
    }
    Ok(())
}

#[test]
fn capacitive_port_preserves_free_oscillation() -> Result<()> {
    // At the fundamental, omega*C*Z0*tan(omega*TD) = 1. After ten
    // source time constants the short loses only 4e-8 per round trip.
    let c = parse_netlist(
        "I1 0 a SIN(0 1m 201.266meg 0 5e7)
C1 a 0 5p
T1 a 0 b 0 Z0=50 TD=1n
R1 b 0 1u",
    )?;
    let a = c.node("a").unwrap();
    let run = |method, osdi_workers| -> Result<_> {
        let cfg = Config {
            method,
            initial_step: 0.5e-12,
            max_step: 1. / (256. * 201.266e6),
            atol: 1e-6,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        let mut early = 0_f64;
        let mut late = 0_f64;
        let mut restarts = 0;
        while sim.time < 2e-6 {
            let s = sim.step(2e-6)?.0;
            restarts += usize::from(s.method == Method::BackwardEuler);
            assert!(restarts < 100, "{method:?} restarts at {:e}", s.end);
            if (200e-9..=220e-9).contains(&s.end) {
                early = early.max(sim.voltage(a));
            } else if s.end >= 1.98e-6 {
                late = late.max(sim.voltage(a));
            }
        }
        assert!((early - 0.745).abs() < 0.005, "{method:?}: {early}");
        assert!(
            (late / early - 1.).abs() < 0.005,
            "{method:?}: {late} vs {early}"
        );
        Ok(sim.trajectory_hash)
    };
    for method in [Method::SpiceTrap, Method::Gear2] {
        assert_eq!(run(method, 1)?, run(method, 4)?);
    }
    Ok(())
}

#[test]
fn unequal_flights_drive_a_charged_mos_gate() -> Result<()> {
    let c = parse_netlist(
        "V1 in 0 PULSE(0 1 1n 80p 80p 1 2)
Rs in a 22
T1 a 0 b 0 z0=50 td=0.5n
C1 b 0 1.5p
T2 b 0 c 0 z0=50 td=0.13n
C2 c 0 1.5p
M1 d c 0 0 n w=10u l=1u
Rd vd d 10k
Vd vd 0 3
.model n nmos level=1 vto=0.5 kp=100u tox=10n",
    )?;
    let gate = c.node("c").unwrap();
    let run = |osdi_workers| -> Result<_> {
        let cfg = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-13,
            max_step: 1e-11,
            atol: 1e-6,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), cfg, vec![], true)?;
        // ngspice-47 with 1 ps maximum step. Sample without forcing stops
        // that would change the order in which the reflections return.
        for (t, expected) in [(2e-9, 1.40239), (3.5e-9, 0.94315), (13e-9, 1.)] {
            loop {
                let s = sim.step(14e-9)?.0;
                assert!(s.end - s.start >= sim.config.min_step, "at {:e}", s.end);
                if s.end >= t {
                    let v = s.node_at(gate, (t - s.start) / (s.end - s.start));
                    assert!((v - expected).abs() < 0.003, "at {t:e}: {v}");
                    break;
                }
            }
        }
        sim.advance(14e-9)?;
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn reverse_drive_with_mismatched_load_at_quarter_wave_intervals() -> Result<()> {
    let circuit =
        parse_netlist("V1 src 0 AC 1\nRs src near 50\nT1 far 0 near 0 Z0=50 TD=1n\nRl far 0 100")?;
    let near = circuit.node("near").unwrap().0;
    let far = circuit.node("far").unwrap().0;
    let frequencies: Vec<_> = (0..=40).map(|k| f64::from(k) * 250e6).collect();
    let sweep = |workers| {
        circuit.map_ac_frequencies(&frequencies, None, workers, &Backend::Auto, |p| {
            (p.frequency_hz, p.x)
        })
    };
    let serial = sweep(1)?;
    let parallel = sweep(20)?;
    assert_eq!(serial.len(), frequencies.len());
    assert_eq!(parallel.len(), serial.len());
    for (k, ((hz, x), (other_hz, y))) in serial.iter().zip(&parallel).enumerate() {
        assert_eq!(*hz, frequencies[k]);
        assert_eq!(hz.to_bits(), other_hz.to_bits());
        let bits = |v: &Complex64| (v.re.to_bits(), v.im.to_bits());
        assert!(x.iter().map(bits).eq(y.iter().map(bits)), "at {hz} Hz");

        // The matched source launches 1/2 V and absorbs the return. The
        // load reflects 1/3 of the incident wave with a round-trip phase of k*pi.
        let (re, im) = [(1., 0.), (0., -1.), (-1., 0.), (0., 1.)][k % 4];
        let load = Complex64::new(re, im) * (2. / 3.);
        let drive = Complex64::new(if k % 2 == 0 { 2. / 3. } else { 1. / 3. }, 0.);
        assert!((x[far] - load).abs() < 1e-12, "at {hz} Hz");
        assert!((x[near] - drive).abs() < 1e-12, "at {hz} Hz");
    }
    Ok(())
}

#[test]
fn branch_line_hybrid_has_a_dc_tree_and_four_quarter_wave_arms() -> Result<()> {
    let c = parse_netlist(
        "V1 s 0 DC 2 AC 2
Rs s p1 50
R2 p2 0 50
R3 p3 0 50
R4 p4 0 50
T1 p1 0 p2 0 Z0=35.35533905932738 TD=250p
T2 p2 0 p3 0 Z0=50 TD=250p
T3 p4 0 p3 0 Z0=35.35533905932738 TD=250p
T4 p1 0 p4 0 Z0=50 TD=250p",
    )?;
    let ports = ["p1", "p2", "p3", "p4"].map(|p| c.node(p).unwrap().0);
    let chord = c.branch("t4").unwrap().0;
    let x = c.dc(0., &Backend::Auto)?;
    assert!(c
        .ideal_constraint_conflict(0., ConstraintAnalysis::Dc)
        .is_none());
    for i in ports {
        assert!((x[i] - 0.5).abs() < 1e-12);
    }
    for (name, amps) in [("t1", 0.03), ("t2", 0.02), ("t3", -0.01), ("t4", 0.)] {
        assert!((x[c.branch(name).unwrap().0] - amps).abs() < 1e-12);
    }

    let grid: Vec<_> = (0..=32).map(|i| f64::from(i) * 1e9 / 32.).collect();
    let sweep = |workers| c.map_ac_frequencies(&grid, None, workers, &Backend::Auto, |p| p.x);
    let serial = sweep(1)?;
    let parallel = sweep(4)?;
    let bits = |z: &Complex64| [z.re.to_bits(), z.im.to_bits()];
    assert!(serial
        .iter()
        .flatten()
        .map(bits)
        .eq(parallel.iter().flatten().map(bits)));
    assert!(serial[0][chord].abs() < 1e-12);
    let k = std::f64::consts::FRAC_1_SQRT_2;
    for (i, (re, im)) in ports
        .into_iter()
        .zip([(1., 0.), (0., -k), (-k, 0.), (0., 0.)])
    {
        assert!((serial[0][i] - Complex64::new(0.5, 0.)).abs() < 1e-12);
        assert!((serial[32][i] - Complex64::new(re, im)).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn parallel_lines_still_reject_conflicting_voltage_sources() -> Result<()> {
    let c = parse_netlist(
        "Va a 0 1
Vb b 0 2
T1 a 0 b 0 Z0=50 TD=1n
T2 a 0 b 0 Z0=75 TD=2n",
    )?;
    let msg = c.dc(0., &Backend::Auto).unwrap_err().to_string();
    assert!(
        msg.contains("Tline DC short") && msg.contains("va") && msg.contains("vb"),
        "{msg}"
    );
    Ok(())
}

#[test]
fn parallel_lines_release_the_dc_current_constraint_in_transient() -> Result<()> {
    let c = parse_netlist(
        "V1 s 0 PWL(0 1 1n 1 2n 2)
Rs s a 25
T1 a 0 b 0 Z0=50 TD=1n
T2 b 0 a 0 Z0=50 TD=1n
Rl b 0 25",
    )?;
    let b = c.node("b").unwrap();
    let i = c.branch("t2").unwrap().0;
    let mut sim = Simulator::new(c, Config::default(), vec![], true)?;
    assert!(sim.x[i].abs() < 1e-12);
    // Two 50 ohm lines in parallel match the 25 ohm terminations.
    sim.advance(2.5e-9)?;
    assert!((sim.voltage(b) - 0.75).abs() < 1e-10);
    assert!((sim.x[i] + 0.005).abs() < 1e-10);
    Ok(())
}

#[test]
fn differential_dc_loops_respect_port_polarity() -> Result<()> {
    // Reversing both ends duplicates the law. Reversing just one end
    // independently constrains both differential voltages to zero.
    for (extra, voltage) in [("", 0.5), ("T3 a n m b Z0=50 TD=1n", 0.)] {
        let c = parse_netlist(&format!(
            "V1 s 0 2
Vn n 0 1
Vm m 0 -2
Rs s a 50
Rl b m 50
T1 a n b m Z0=50 TD=1n
T2 n a m b Z0=75 TD=2n
{extra}"
        ))?;
        let x = c.dc(0., &Backend::Auto)?;
        assert!((x[c.node("a").unwrap().0] - 1. - voltage).abs() < 1e-12);
        assert!((x[c.node("b").unwrap().0] + 2. - voltage).abs() < 1e-12);
        assert!(x[c.branch("t2").unwrap().0].abs() < 1e-12);
    }
    Ok(())
}
