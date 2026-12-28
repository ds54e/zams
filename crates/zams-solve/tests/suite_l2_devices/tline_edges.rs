#![forbid(unsafe_code)]

use zams_solve::{
    linear::Backend, parse_netlist, Complex64, Config, ConstraintAnalysis, Method, Result,
    Simulator,
};

#[test]
fn high_loss_line_resolves_the_launch_with_embedded_lte() -> Result<()> {
    // Invert the loaded line's ABCD response at 180, 220 and 320 ps.
    // Summing 3600 harmonics of an isolated pulse on a 12 ns period
    // leaves less than a microvolt of tail from the preceding pulse.
    for (loss, reference) in [
        ("r=50k", [0.000438835, 0.016600058, 0.138658366]),
        ("g=30", [0.001276988, 0.017680023, 0.049319109]),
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
            for (ps, expected) in [180., 220., 320.].into_iter().zip(reference) {
                sim.advance(ps * 1e-12)?;
                let v = sim.voltage(far);
                assert!(
                    (v - expected).abs() < 1e-4,
                    "{method:?} {loss} {ps} ps: {v}"
                );
                trace.push(v.to_bits());
            }
            Ok((sim.trajectory_hash, trace))
        };
        for method in [Method::BackwardEuler, Method::TrBdf2] {
            for atol in [circuit.newton_tolerances()[2], Config::default().atol] {
                assert_eq!(run(method, 1, atol)?, run(method, 4, atol)?);
            }
        }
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
