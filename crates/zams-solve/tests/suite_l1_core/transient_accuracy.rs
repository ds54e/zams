use zams_solve::{
    adjoint::{DefectEvaluator, ErrorLedger},
    *,
};

#[path = "../../../zams-osdi/tests/support/bsim4_ecl.rs"]
pub(super) mod bsim4;
#[allow(unused_imports)]
use crate::osdi_dir;

fn simulator(deck: &SpiceDeck, workers: usize) -> Result<Simulator> {
    let mut config = deck.transient_config()?;
    config.osdi_workers = workers;
    configured_simulator(deck, config)
}

fn configured_simulator(deck: &SpiceDeck, config: Config) -> Result<Simulator> {
    Simulator::new(unsafe { deck.build_circuit()? }, config, vec![], true)
}

#[test]
fn gear_ac_coupled_varactor_recovers_after_the_edge() -> Result<()> {
    // The behavioral C= law uses z = v and rate = ddt(z). A Q= law
    // would bypass the private rate equation that loses precision here.
    struct Varactor([Node; 3], f64, f64);
    impl DeviceEval for Varactor {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn charge_entry(&self, row: usize, col: usize) -> bool {
            (row, col) == (2, 1)
        }
        fn charge_conserving_terminals(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let (v, z, rate) = (p.x[0], p.x[1], p.x[2]);
            let c = self.1 * (1. + self.2 * v);
            s.f.copy_from_slice(&[c * rate, z - v, rate]);
            s.jf.copy_from_slice(&[self.1 * self.2 * rate, 0., c, -1., 1., 0., 0., 0., 1.]);
            s.q[2] = -z;
            s.jq[7] = -1.;
            EvalFlags::default()
        }
    }

    // Solve Cx*(2-v) = C0*(v + slope*v²/2). Bias decay is under 10 uV.
    for (c0, slope, bias, expected) in [(1e-9, 1., 1e8, 0.828427), (1e-11, 0.3, 1e9, 1.974408)] {
        let run = |osdi_workers, backend| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            let pulse =
                PulseWaveform::from_spice(&[0., 2., 1e-6, 1e-9, 1e-9, 5e-6, 1e-5], 1e-8, 2e-6)?;
            b.voltage(a, GROUND, Source::Pulse(pulse));
            let o = b.node("o");
            b.capacitor(a, o, 1e-9);
            b.resistor(o, GROUND, bias);
            let pins = [o, b.aux_unknown(), b.aux_unknown()];
            b.device(Box::new(Varactor(pins, c0, slope)));
            let cfg = Config {
                method: Method::Gear2,
                backend,
                osdi_workers,
                initial_step: 1e-10,
                max_step: 1e-8,
                atol: 1e-6,
                ..Config::default()
            };
            let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
            while sim.time < 2e-6 {
                sim.step(2e-6)?;
                assert!(sim.stats.accepted < 2000, "stalled at {}", sim.time);
            }
            let v = sim.voltage(o);
            assert!((v - expected).abs() < 1e-3, "{v}");
            assert_eq!(sim.stats.rejection_reasons.newton, 0);
            Ok((v.to_bits(), sim.trajectory_hash))
        };
        for backend in [linear::Backend::Auto, linear::Backend::Sparse] {
            assert_eq!(run(1, backend.clone())?, run(4, backend)?);
        }
    }
    Ok(())
}

#[test]
fn cold_line_resolves_the_returning_capacitor_wave() -> Result<()> {
    // #1358 uic20.sp. The load charges with tau = (50 || 200) * 2 pF.
    // Its exponential returns after reflection at the 25 ohm source.
    check_transient_methods(
        "5 V switched on into 25 ohm, a 10 ns line and 2 pF || 200 ohm
V1 in 0 5
R1 in a 25
T1 a 0 b 0 Z0=50 TD=10n
C2 b 0 2p
R2 b 0 200
.tran 20n 200n uic
.end",
        |sim| {
            let b = sim.circuit.node("b").unwrap();
            let mut peak = 0_f64;
            while sim.time < 200e-9 {
                let step = sim.step(200e-9)?.0;
                let v = sim.voltage(b);
                peak = peak.max(v);
                if (30e-9..31e-9).contains(&step.end) {
                    // First return with reflection coefficient -1/3,
                    // convolved with the same pole. Peak at x = 5/8.
                    let x = (step.end - 30e-9) / 80e-12;
                    let expected = 64. / 15. + (16. / 15. + 128. / 45. * x) * (-x).exp();
                    check_output(sim, v, expected, 0.01, 0.015);
                }
            }
            // 0.5 ps grid: 5.78915 V with Trap and 5.78973 V with ngspice-47.
            check_output(sim, peak, 5.789, 0.005, 0.01);
            Ok(())
        },
    )
}

#[test]
fn matched_line_preserves_both_ramp_current_limits() -> Result<()> {
    // At 50 ns the repeated flight lands just before the PWL corner.
    // At 10 ns it lands just after. Neither should perturb C*dV/dt.
    for td in ["50n", "10n"] {
        check_transient_methods(
            &format!(
                "ramp into matched line
V1 b 0 PWL(0 0 1u 1)
C1 b 0 10p
T1 b 0 t 0 z0=50 td={td}
RT t 0 50
.tran 50n 2u"
            ),
            |sim| {
                let i = sim.circuit.branch("v1").unwrap().0;
                let mut limits = [f64::NAN; 2];
                while sim.time < 2e-6 {
                    let step = sim.step(2e-6)?.0;
                    if step.end == 1e-6 {
                        limits[0] = step.last[i];
                    }
                    if step.start == 1e-6 {
                        limits[1] = step.first[i];
                    }
                }
                assert!((limits[0] + 0.02001).abs() < 1e-12, "{limits:?}");
                assert!((limits[1] + 0.02000).abs() < 1e-12, "{limits:?}");
                assert!((sim.x[i] + 0.02).abs() < 1e-12);
                assert!((sim.voltage(sim.circuit.node("b").unwrap()) - 1.).abs() < 1e-12);
                assert!(sim.stats.min_accepted > 1e-15);
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn returning_line_wave_shares_the_periodic_source_corner() -> Result<()> {
    let gate = "M1 d c 0 0 nm w=10u l=1u
RD d vv 10k
VD vv 0 3
.model nm nmos(vto=0.5 kp=1e-4 tox=2e-8)";
    let isolated = "D9 d9 0 dd\nR9 v9 d9 1k\nV9 v9 0 1\n.model dd d(is=1e-14)";
    for (td, device) in [("10n", gate), ("1n", isolated)] {
        check_transient_methods(
            &format!(
                "AC-coupled pulse
V1 in 0 PULSE(0 1 30n 5n 5n 100n 300n)
R1 in q 1k
C1 q m 300p
R2 m a 700
T1 a 0 c 0 z0=50 td={td}
R4 c 0 50
{device}
.tran 5n 1u"
            ),
            |sim| {
                let a = sim.circuit.node("a").unwrap();
                let mut v = f64::NAN;
                while sim.time < 1e-6 {
                    let step = sim.step(1e-6)?.0;
                    if step.start < 950e-9 && step.end >= 950e-9 {
                        v = step.node_at(a, (950e-9 - step.start) / (step.end - step.start));
                    }
                }
                // A matched line gives a 525 ns high-pass time constant.
                // Allow 20 uV for the gate load and integration error.
                let method = sim.config.method;
                assert!((v - 0.02112657).abs() < 2e-5, "{method:?} {td} {v}");
                assert!(
                    sim.stats.min_accepted > 1e-18,
                    "{method:?} {td} {:e}",
                    sim.stats.min_accepted
                );
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn parallel_behavioral_windings_match_flux_and_incremental_inductance() -> Result<()> {
    // Match the two L-card stamps: V - dPhi/dt and V - L(i) * ddt(i).
    struct Winding(Vec<Node>, f64);
    impl DeviceEval for Winding {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn behavioral_source(&self) -> Option<&str> {
            Some("l1")
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            self.0.len() == 4
        }
        fn has_nonlinear_charge(&self) -> bool {
            true
        }
        fn charge_entry(&self, row: usize, col: usize) -> bool {
            if self.has_nonlinear_resist() {
                (row, col) == (3, 2)
            } else {
                row < 2
            }
        }
        fn charge_conserving_terminals(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let i = p.x[1];
            if self.has_nonlinear_resist() {
                let (z, rate) = (p.x[2], p.x[3]);
                let l = 1e-3 * (1. + 0.1 * i);
                s.f.copy_from_slice(&[l * rate, -l * rate, z - i, rate]);
                s.jf[1] = 1e-4 * rate;
                s.jf[3] = l;
                s.jf[5] = -s.jf[1];
                s.jf[7] = -l;
                s.jf[9] = -1.;
                s.jf[10] = 1.;
                s.jf[15] = 1.;
                s.q[3] = -z;
                s.jq[14] = -1.;
            } else {
                s.q[0] = self.1 * i + 1e-6 * i.powi(3);
                s.q[1] = -s.q[0];
                s.jq[1] = self.1 + 3e-6 * i * i;
                s.jq[3] = -s.jq[1];
            }
            EvalFlags::default()
        }
    }

    for differential in [false, true] {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.named_current(
            "i1",
            GROUND,
            a,
            Source::Pwl(vec![(0., 3.), (100e-6, 0.)]),
            Complex64::new(1., 0.),
        )?;
        let i1 = b.dependent_voltage("l1", a, GROUND)?;
        let mut nodes = vec![GROUND, i1];
        if differential {
            nodes.extend([b.aux_unknown(), b.aux_unknown()]);
        }
        b.device(Box::new(Winding(nodes, 1e-3)));
        let i2 = b.inductor(GROUND, a, 2e-3);
        b.ic(i1, 1.);
        b.ic(i2, -2.);
        let c = b.build()?;
        let flux = |i: f64| {
            if differential {
                1e-3 * (i + 0.05 * i * i)
            } else {
                1e-3 * i + 1e-6 * i.powi(3)
            }
        };
        let run = |osdi_workers| -> Result<_> {
            let c = c.worker_clone()?;
            c.set_osdi_workers(osdi_workers);
            let backend = linear::Backend::Auto;
            let x = c.dc(0., &backend)?;
            let i = x[i1.0];
            assert!((i - x[i2.0] - 3.).abs() < 1e-12);
            assert!((flux(i) + 2e-3 * x[i2.0]).abs() < 1e-14);
            let slope = if differential {
                1e-3 + 1e-4 * i
            } else {
                1e-3 + 3e-6 * i * i
            };
            let ac =
                c.map_ac_frequencies(&[0., 1e3], None, osdi_workers, &backend, |p| p.x[i1.0])?;
            for value in &ac {
                assert!((value.re - 2e-3 / (2e-3 + slope)).abs() < 1e-12);
                assert!(value.im.abs() < 1e-12);
            }
            let config = Config {
                osdi_workers,
                initial_step: 1e-6,
                max_step: 1e-6,
                ..Default::default()
            };
            let mut hashes = Vec::new();
            for uic in [false, true] {
                let trapped = if uic { flux(1.) - 4e-3 } else { 0. };
                let mut sim = Simulator::new(
                    c.worker_clone()?,
                    Config {
                        uic,
                        ..config.clone()
                    },
                    vec![],
                    true,
                )?;
                sim.advance(50e-6)?;
                assert!((sim.voltage(i1) - sim.voltage(i2) - 1.5).abs() < 1e-10);
                assert!((flux(sim.voltage(i1)) + 2e-3 * sim.voltage(i2) - trapped).abs() < 1e-13);
                let mut probes = sim.circuit.waveform_probes();
                probes.branch_power("l1")?;
                let mut power = [0.];
                probes.sample(&sim.x, &mut power)?;
                assert_eq!(power[0], sim.voltage(a) * sim.voltage(i1));
                hashes.push(sim.trajectory_hash);
            }
            Ok((
                i.to_bits(),
                ac.iter()
                    .map(|z| [z.re.to_bits(), z.im.to_bits()])
                    .collect::<Vec<_>>(),
                hashes,
            ))
        };
        assert_eq!(run(1)?, run(4)?);
    }

    // Two co-oriented behavioral windings must compare flux in current
    // units even when the larger zero-bias inductance is only 2 nH.
    let mut b = CircuitBuilder::new();
    let a = b.node("a");
    let tree = b.dependent_voltage("l1", a, GROUND)?;
    let chord = b.dependent_voltage("l2", a, GROUND)?;
    for (row, l) in [(tree, 2e-9), (chord, 1e-9)] {
        b.device(Box::new(Winding(vec![GROUND, row], l)));
    }
    let c = b.build()?;
    let (g, _) = c.jacobians(0., &c.initial())?;
    assert!((g.get(chord.0, tree.0) + 1.).abs() < 1e-15);
    assert!((g.get(chord.0, chord.0) - 0.5).abs() < 1e-15);
    Ok(())
}

#[test]
fn parallel_inductor_cards_cross_saturation_knees() -> std::io::Result<()> {
    use std::{fs, io::Write, process::Command};

    // Drive each pair to i + Phi(i)/L0. At exactly 2 Isat the tanh is
    // symmetric and Simpson gets the integral on its first panel.
    let i = 2.1_f64;
    let knee = i + 0.5 * (i - 0.1 * (((i - 1.) / 0.1).cosh() / 10_f64.cosh()).ln());
    let step = i + 1. + 0.25 * (i - 1.);
    let rational = i + i.atan();
    let path = std::env::temp_dir().join(format!("parallel-inductors-{}.sp", std::process::id()));
    writeln!(
        fs::File::create_new(&path)?,
        "Parallel differential inductors
I1 0 a PWL(0 {knee} 100u -{knee}) AC 1
L1 a 0 L='0.5m*(1-tanh((abs(i(L1))-1)/0.1))'
L2 a 0 1m
I2 0 b PWL(0 {step} 100u -{step}) AC 1
L3 b 0 L='if(abs(i(L3))<1,1m,0.25m)'
L4 b 0 1m
I3 0 c PWL(0 {rational} 100u -{rational}) AC 1
L5 c 0 flux='1p+1n*x'
L6 c 0 L='1n/(1+i(L6)*i(L6))'
L7 d 0 flux='1u+1m*x'
L8 d 0 1m
.op
.ac lin 4 1k 4k
.tran 10u 100u 0 5u
.end"
    )?;
    // Only the CLI elaborates behavioral L cards. Compare round-trip
    // output for the whole sweep and ramp, including the unexcited pair.
    for mode in ["dc", "ac", "sim"] {
        let run = |threads| -> std::io::Result<String> {
            let out = Command::new(env!("CARGO"))
                .current_dir(env!("CARGO_MANIFEST_DIR"))
                .args(["run", "--quiet", "--offline", "--locked"])
                .args(["-p", "zams-cli", "--bin", "zams", "--", mode])
                .arg(&path)
                .args(["--probe", "i(L1),i(L3),i(L6),i(L7)", "--threads", threads])
                .output()?;
            assert!(
                out.status.success(),
                "{mode}: {}",
                String::from_utf8_lossy(&out.stderr)
            );
            Ok(String::from_utf8(out.stdout).unwrap())
        };
        let csv = run("1")?;
        assert_eq!(csv, run("4")?);
        let row: Vec<f64> = csv
            .lines()
            .last()
            .unwrap()
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect();
        if mode == "ac" {
            let slopes = [
                0.5 * (1. - ((i - 1.) / 0.1).tanh()),
                0.25,
                1. / (1. + i * i),
            ];
            for (j, l) in slopes.into_iter().enumerate() {
                assert!((row[1 + 4 * j] - 1. / (1. + l)).abs() < 1e-12, "{row:?}");
                assert!(row[2 + 4 * j].abs() < 1e-12);
            }
        } else {
            let (currents, expected) = if mode == "dc" {
                (&row[..], i)
            } else {
                (&row[1..], -i)
            };
            for &current in &currents[..3] {
                assert!((current - expected).abs() < 1e-10, "{mode}: {row:?}");
            }
            assert_eq!(currents[3], 0.);
        }
    }
    fs::remove_file(path)?;
    Ok(())
}

#[test]
fn rl_pulse_decays_through_subnormal_currents() -> Result<()> {
    let deck = parse_spice_str(
        "RL decay
V1 a 0 PULSE(0 1 0 1n 1n 10n)
R1 a b 1k
L1 b 0 1u
.tran 1n 1u",
        None,
    )?;
    let run = |osdi_workers, backend| -> Result<_> {
        let config = Config {
            osdi_workers,
            backend,
            ..deck.transient_config()?
        };
        let mut sim = configured_simulator(&deck, config)?;
        let i = sim.circuit.branch("l1").unwrap();
        let mut peak = 0_f64;
        let mut subnormal = false;
        while sim.time < 1e-6 {
            sim.step(1e-6)?;
            let current = sim.voltage(i);
            assert!(current.is_finite());
            peak = peak.max(current);
            subnormal |= current.is_subnormal();
        }
        assert!((peak - 1e-3).abs() < 1e-7);
        assert!(subnormal);
        assert_eq!(sim.voltage(i), 0.);
        Ok((sim.trajectory_hash, peak.to_bits()))
    };
    for backend in [linear::Backend::Auto, linear::Backend::Sparse] {
        assert_eq!(run(1, backend.clone())?, run(4, backend)?);
    }
    let schur = |num_workers| linear::Backend::Schur {
        border: vec![2],
        num_workers,
    };
    assert_eq!(run(1, schur(1))?, run(4, schur(4))?);
    Ok(())
}

#[test]
fn rl_decay_uses_voltage_tolerance_for_flux_rate() -> Result<()> {
    // #515. With tau = 1 ms and a 10 us falling ramp, the current
    // after the ramp is expm1(0.01)/0.01 * exp(-t/tau) amperes.
    let amplitude = 0.01_f64.exp_m1() / 0.01;
    let expected = amplitude * (-6_f64).exp();
    let crossing = 1e-3 * (amplitude / 0.01).ln();
    for method in ["trap", "gear"] {
        for abstol in ["1e-6", "1e-9"] {
            let run = |v, r, l, vntol| -> Result<_> {
                let deck = parse_spice_str(
                    &format!(
                        "RL decay
V1 in 0 PWL(0 {v} 10u 0)
R1 in out {r}
L1 out 0 {l}
.options method={method} reltol=1e-7 abstol={abstol} vntol={vntol}
.tran 500u 6m 0 2m
.end"
                    ),
                    None,
                )?;
                let mut sim = simulator(&deck, 1)?;
                let i = sim.circuit.branch("l1").unwrap().0;
                let mut fall = None;
                while sim.time < 6e-3 {
                    let step = sim.step(6e-3)?.0;
                    if step.first[i] > 0.01 && step.last[i] <= 0.01 {
                        let q = Quadratic::through(
                            step.first[i] - 0.01,
                            step.stage[i] - 0.01,
                            step.last[i] - 0.01,
                            step.middle,
                        );
                        fall = Some(step.time_at(q.roots()[0]));
                    }
                }
                let end = sim.x[i];
                let fall = fall.expect("missing falling 10 mA crossing");
                assert!(
                    (end / expected - 1.).abs() < 1e-3 && (fall / crossing - 1.).abs() < 1e-3,
                    "{method} {abstol} {vntol}: {end} A, crossing {fall} s"
                );
                Ok((end, fall))
            };
            let original = run("1m", "1m", "1u", "1e-11")?;
            let scaled = run("1", "1", "1m", "1e-8")?;
            assert!(
                (original.0 - scaled.0).abs() < 1e-10,
                "{original:?} {scaled:?}"
            );
            assert!(
                (original.1 - scaled.1).abs() < 1e-10,
                "{original:?} {scaled:?}"
            );
        }
    }
    Ok(())
}

#[test]
fn nonlinear_divider_resolves_pwl_ramp_without_storage() -> Result<()> {
    // #520. The CLI stamps R1 in out R={100+3k*v(in)} as a device.
    struct DividerResistor([Node; 2]);
    impl DeviceEval for DividerResistor {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let r = 100. + 3000. * p.x[0];
            let i = (p.x[0] - p.x[1]) / r;
            let di = (1. - 3000. * i) / r;
            s.f.copy_from_slice(&[i, -i]);
            s.jf.copy_from_slice(&[di, -1. / r, -di, 1. / r]);
            EvalFlags::default()
        }
    }
    let run = |spare| -> Result<_> {
        let deck = parse_spice_str(
            &format!(
                "Voltage-controlled divider
V1 in 0 PWL(0 0 97n 0 107n 1 500n 1)
R2 out 0 1k
{spare}
.options reltol=1e-7 vntol=1e-10 abstol=1e-13
.tran 100n 500n
.end"
            ),
            None,
        )?;
        // This deck contains only built-in elements and no native libraries.
        let mut b = unsafe { deck.circuit_builder()? };
        let pins = [b.node("in"), b.node("out")];
        b.device(Box::new(DividerResistor(pins)));
        let mut sim = Simulator::new(b.build()?, deck.transient_config()?, vec![], true)?;
        let branch = sim.circuit.branch("v1").unwrap();
        let start = sim.circuit.next_break(0.).unwrap();
        let end = sim.circuit.next_break(start).unwrap();
        let mut interior = 0;
        let mut sample = None;
        while sim.time < 500e-9 {
            // The print time must not become a forced stop.
            let step = sim.step(500e-9)?.0;
            if step.end > start && step.end < end {
                interior += 1;
            }
            if step.start < 100e-9 && step.end >= 100e-9 {
                let u = (100e-9 - step.start) / (step.end - step.start);
                sample = Some([pins[0], pins[1], branch].map(|n| step.node_at(n, u)));
            }
        }
        let values = sample.unwrap();
        assert!(interior > 1, "only {interior} interior ramp samples");
        assert!((values[0] - 0.3).abs() < 1e-6, "{values:?}");
        assert!((values[1] - 0.15).abs() < 1e-6, "{values:?}");
        assert!((values[2] + 150e-6).abs() < 1e-9, "{values:?}");
        Ok(values)
    };
    let bare = run("")?;
    let spare = run("R3 spare 0 1k\nC1 spare 0 1p")?;
    for (i, tol) in [1e-6, 1e-6, 1e-9].into_iter().enumerate() {
        assert!((bare[i] - spare[i]).abs() < tol, "{bare:?} {spare:?}");
    }
    Ok(())
}

#[test]
fn trap_preserves_thermal_noise_in_a_tank_and_a_biased_rc() -> Result<()> {
    const KT: f64 = 1.380649e-23 * 300.15;
    const FMAX: f64 = 2e9;
    let omega = std::f64::consts::TAU * 100e6;
    let cap = 20. / (omega * 1e3); // Parallel Q = omega*R*C
    let tank = format!(
        "R1 n 0 1k\nC1 n 0 {cap}\nL1 n 0 {}",
        1. / (omega * omega * cap)
    );
    let h = 0.5 / FMAX;
    let variance = |text: &str, bias: f64, seed, workers, cells: usize| -> Result<_> {
        let stop = (cells + 2000) as f64 * h;
        let deck = parse_spice_str(
            &format!("Thermal noise\n{text}\n.tran {} {stop}", 2. * h),
            None,
        )?;
        let mut cfg = deck.transient_config()?;
        cfg.osdi_workers = workers;
        cfg.white_noise_seed = Some(seed);
        cfg.noise_fmax = Some(FMAX);
        assert_eq!(cfg.method, Method::SpiceTrap);
        let mut sim = configured_simulator(&deck, cfg)?;
        let node = sim.circuit.node("n").unwrap();
        sim.advance(2000. * h)?;
        let mut sum = 0.;
        let mut square = 0.;
        while sim.time < stop {
            let step = sim.step(stop)?.0;
            // Integrate the dense quadratic and its square exactly. Weight by
            // time so a draw that needs extra steps gets no extra weight.
            let [a, m, b] = [0., 0.5, 1.].map(|u| step.node_at(node, u) - bias);
            let dt = (step.end - step.start) / h;
            sum += dt * (a + 4. * m + b) / 6.;
            square += dt * ((a * a + 4. * m * m + b * b) / 6. - (a + b - 2. * m).powi(2) / 30.);
        }
        let variance = square / cells as f64 - (sum / cells as f64).powi(2);
        Ok((variance, sim.trajectory_digest().unwrap()))
    };
    // At 2 GHz one draw lasts d = 0.25 RC. Averaging the stationary
    // exponential response to held current over one cell gives this factor.
    let d = h / (1e3 * 1e-12);
    let rc_exact = KT / 1e-12 * 2. * (d + (-d).exp_m1()) / (d * d);
    let rc = ["V1 in 0 0", "V1 in 0 1"].map(|v| format!("{v}\nR1 in n 1k\nC1 n 0 1p"));
    let mut power = 0.;
    for seed in 1..=3 {
        let rlc = variance(&tank, 0., seed, 1, 65536)?.0;
        power += rlc;
        let zero = variance(&rc[0], 0., seed, 1, 32768)?.0;
        let biased = variance(&rc[1], 1., seed, 1, 32768)?.0;
        println!(
            "seed={seed} RLC/(kT/C)={} RC at 0 V={zero:e}, 1 V={biased:e}",
            rlc * cap / KT
        );
        for value in [zero, biased] {
            assert!(
                (value / rc_exact - 1.).abs() < 0.05,
                "seed={seed} RC variance={value:e}"
            );
        }
        assert!(
            (biased / zero - 1.).abs() < 1e-3,
            "seed={seed} {zero:e} vs {biased:e}"
        );
    }
    // Adjacent tank cycles are correlated. Pool the three independent runs.
    let ratio = power / 3. / (KT / cap);
    assert!((ratio - 1.).abs() < 0.12, "RLC variance/(kT/C)={ratio}");
    for (deck, bias) in [(&tank, 0.), (&rc[0], 0.), (&rc[1], 1.)] {
        let run = |workers| variance(deck, bias, 1, workers, 512);
        let serial = run(1)?;
        assert_eq!(serial, run(4)?);
        assert_eq!(serial, run(8)?);
    }
    Ok(())
}

#[test]
fn trap_integrates_nonlinear_supply_currents_on_ideal_ramps() -> Result<()> {
    // The CLI implements B sources through DeviceEval. Stamp B1 c 0 I=1m*v(b)^4
    // with the same output pair and read-only control.
    struct Quartic([Node; 3]);
    impl DeviceEval for Quartic {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn behavioral_source(&self) -> Option<&str> {
            Some("b1")
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.f[0] = 1e-3 * p.x[2].powi(4);
            s.f[1] = -s.f[0];
            s.jf[2] = 4e-3 * p.x[2].powi(3);
            s.jf[5] = -s.jf[2];
            EvalFlags::default()
        }
    }

    // Either half of the triangle sweeps V uniformly from 0 to 0.75 V.
    // Integrate each static law over V, including MOS cutoff at 0.25 V.
    let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
    let peak = 0.75_f64;
    let junction = 1e-15 * ((peak / vt).exp_m1() * vt / peak - 1.);
    let mos = "M1 c b 0 0 nm w=10u l=1u\n.model nm nmos(level=1 vto=0.25 kp=200u)";
    let drain = 1e-3 * (peak - 0.25).powi(3) / (3. * peak);
    // Neither charge on the prescribed gate nor a separate RC load at
    // equilibrium on the same rail can detect curvature in the drain current.
    let loaded = format!("{mos}\nCg b 0 1p\nR2 c x 1k\nC2 x 0 1p");
    // The unloaded gate follows b through a parallel RC. Its free voltage
    // has a charge row, but no drain current enters that equation.
    let follower = format!("{}\nRg b g 1k\nCg b g 1p", mos.replace("c b", "c g"));
    for (device, probe, mean) in [
        (
            "Q1 c b 0 np\n.model np npn(is=1e-15 bf=100)",
            "vc",
            junction,
        ),
        (mos, "vc", drain),
        (loaded.as_str(), "vc", drain),
        (follower.as_str(), "vc", drain),
        ("", "vc", 1e-3 * peak.powi(4) / 5.),
        ("D1 b 0 dd\n.model dd d(is=1e-15)", "vb", junction),
    ] {
        let mut previous = f64::INFINITY;
        for option in [
            ".option reltol=1e-3",
            "",
            ".option reltol=1e-5",
            ".option reltol=1e-7",
        ] {
            let deck = parse_spice_str(
                &format!("Ideal triangle\nVc c 0 1\nVb b 0 PWL(0 0 10u 0.75 20u 0)\n{device}\n{option}\n.tran 500n 20u"),
                None,
            )?;
            let run = |workers| -> Result<_> {
                let (mut sim, branch) = if device.is_empty() {
                    let mut b = CircuitBuilder::new();
                    let [out, input] = ["c", "b"].map(|name| b.node(name));
                    let branch = b.voltage(out, GROUND, Source::Dc(1.));
                    b.voltage(
                        input,
                        GROUND,
                        Source::Pwl(vec![(0., 0.), (10e-6, peak), (20e-6, 0.)]),
                    );
                    b.device(Box::new(Quartic([out, GROUND, input])));
                    let mut cfg = deck.transient_config()?;
                    cfg.osdi_workers = workers;
                    (Simulator::new(b.build()?, cfg, vec![], true)?, branch)
                } else {
                    let sim = simulator(&deck, workers)?;
                    let branch = sim.circuit.branch(probe).unwrap();
                    (sim, branch)
                };
                assert_eq!(sim.config.method, Method::SpiceTrap);
                let mut charge = 0.;
                let mut sample = None;
                while sim.time < 20e-6 {
                    let step = sim.step(20e-6)?.0;
                    // .meas INTEG and FIND use the chord between accepted samples.
                    let (a, b) = (step.first[branch.0], step.last[branch.0]);
                    let h = step.end - step.start;
                    charge += h * (a + b) / 2.;
                    if step.start < 9.1e-6 && step.end >= 9.1e-6 {
                        sample = Some(a + (b - a) * ((9.1e-6 - step.start) / h));
                    }
                }
                Ok((
                    charge.to_bits(),
                    sample.unwrap().to_bits(),
                    sim.trajectory_digest().unwrap(),
                ))
            };
            let result = run(1)?;
            assert_eq!(result, run(4)?);
            assert_eq!(result, run(8)?);
            let charge = f64::from_bits(result.0);
            let error = (charge / (-20e-6 * mean) - 1.).abs();
            let rtol = deck.transient_config()?.rtol;
            assert!(
                error < previous && error < rtol,
                "{device} reltol={rtol:e} charge={charge:e} relative error={error:e} previous={previous:e}"
            );
            if option.is_empty() && device.starts_with('Q') {
                let expected = -1e-15 * (0.91 * peak / vt).exp_m1();
                assert!((f64::from_bits(result.1) / expected - 1.).abs() < 1e-3);
            }
            previous = error;
        }
    }
    Ok(())
}

#[test]
fn trap_integrates_bjt_base_charge_with_an_osdi_load() -> Result<()> {
    let model = crate::mock_mos::compile_mock("offmos");
    // Integrate Is/Bf * (exp(Vbe/Vt) - 1) over the plateau and both ramps.
    let vt = 300.15 * (1.380649e-23 / 1.602176634e-19);
    let peak = 0.9_f64;
    let rise = 0.7e-6;
    let expected = -1e-18 * ((peak / vt).exp_m1() * (0.2e-6 + 2. * rise * vt / peak) - 2. * rise);
    // Share the collector rail directly or through a series ammeter.
    for (drain, meter) in [("z", ""), ("vdd", ""), ("x", "Vm vdd x 0")] {
        let mut deck = parse_spice_str(
            &format!(
                "base charge
V1 a 0 PULSE(0 0.9 0.2u 0.7u 0.7u 0.2u 2.4u)
Vdd vdd 0 1.8
{meter}
Q1 vdd a 0 qq
.model qq npn is=1e-16 bf=100
N9 {drain} 0 0 0 nz
V9 z 0 1
.model nz offmos
.tran 0.1u 2.4u
.end"
            ),
            None,
        )?;
        deck.libraries.push(model.clone());
        for rtol in [deck.transient_config()?.rtol, 1e-6] {
            let run = |threads| -> Result<_> {
                let mut config = deck.transient_config()?;
                config.osdi_workers = threads;
                config.rtol = rtol;
                assert_eq!(config.method, Method::SpiceTrap);
                let mut sim = configured_simulator(&deck, config)?;
                let base = sim.circuit.branch("v1").unwrap().0;
                let mut charge = 0.;
                while sim.time < 2.4e-6 {
                    let step = sim.step(2.4e-6)?.0;
                    charge += (step.end - step.start) * (step.first[base] + step.last[base]) / 2.;
                }
                assert!(
                    (charge / expected - 1.).abs() < rtol,
                    "{drain} {rtol} {charge:e}"
                );
                Ok((charge.to_bits(), sim.trajectory_digest().unwrap()))
            };
            assert_eq!(run(1)?, run(4)?);
        }
    }
    Ok(())
}

#[test]
fn trap_settles_cmos_supply_current_after_switching() -> Result<()> {
    for gate in ["", "tox=10n cgdo=0.3n cgso=0.3n"] {
        let deck = parse_spice_str(
            &format!(
                "Inverter with drain junction charge
Vdd dd 0 1.8
Vin in 0 PWL(0 0 1n 0 1.1n 1.8)
Mp out in dd dd pm W=20u L=1u
Mn out in 0 0 nm W=10u L=1u
.model nm nmos(level=1 vto=0.45 kp=200u {gate} cbd=10f cbs=10f)
.model pm pmos(level=1 vto=-0.45 kp=100u {gate} cbd=10f cbs=10f)
Cl out 0 100f
.tran 1n 100n"
            ),
            None,
        )?;
        let run = |workers| -> Result<_> {
            let mut sim = simulator(&deck, workers)?;
            assert_eq!(sim.config.method, Method::SpiceTrap);
            let supply = sim.circuit.branch("vdd").unwrap();
            let out = sim.circuit.node("out").unwrap();
            assert!(sim.voltage(out) > 1.79);
            let mut peak = 0_f64;
            while sim.time < 100e-9 {
                let step = sim.step(100e-9)?.0;
                if step.end >= 50e-9 {
                    assert!(sim.voltage(out).abs() < 1e-6);
                    // Bound the entire dense current, including any interior extremum.
                    let i = supply.0;
                    let q =
                        Quadratic::through(step.first[i], step.stage[i], step.last[i], step.middle);
                    let vertex = -q.b / (2. * q.a);
                    for u in [0., step.middle, 1., vertex] {
                        if !(0. ..=1.).contains(&u) {
                            continue;
                        }
                        let current = step.node_at(supply, u);
                        peak = peak.max(current.abs());
                        assert!(
                            current.abs() < 1e-9,
                            "t={} i(vdd)={current:e}",
                            step.time_at(u)
                        );
                    }
                }
            }
            Ok((peak.to_bits(), sim.trajectory_digest().unwrap()))
        };
        let serial = run(1)?;
        assert_eq!(serial, run(4)?);
        assert_eq!(serial, run(8)?);
    }
    Ok(())
}

#[test]
fn trap_constant_voltage_hold_preserves_leakage_current() -> Result<()> {
    // #521. The Trap history term 2CV/h is 2e7 A against a 10 uA load.
    let options = ".options method=trap reltol=1e-8 abstol=1e-15 vntol=1e-10 trtol=1";
    for (p, n, reference, opts) in [
        ("out", "0", "", options),
        ("out", "0", "", ""),
        ("0", "out", "", options),
        ("out", "ref", "R2 ref 0 1k", options),
    ] {
        let deck = parse_spice_str(
            &format!(
                "Constant-voltage hold
V1 {p} {n} 1
R1 {p} {n} 100k
C1 {p} {n} 100m
{reference}
{opts}
.tran 10n 100u
.end"
            ),
            None,
        )?;
        let mut sim = simulator(&deck, 1)?;
        let [a, b] = [p, n].map(|name| sim.circuit.node(name).unwrap());
        let branch = sim.circuit.branch("v1").unwrap();
        loop {
            let v = sim.voltage(a) - sim.voltage(b);
            let i = sim.x[branch.0];
            assert!(
                (v - 1.).abs() <= 1e-12 && (i + 10e-6).abs() <= 1e-9,
                "V1 {p} {n} {opts} at {} s: {v} V, {i} A",
                sim.time
            );
            if sim.time >= 100e-6 {
                break;
            }
            sim.step(100e-6)?;
        }
    }
    Ok(())
}

#[test]
fn resistive_osdi_supply_converges_without_newton_cutbacks() -> Result<()> {
    let Some(path) = bsim4::library() else {
        return Ok(());
    };
    let src = resistive_osdi_inverters(100, "0.1");
    // An unrelated built-in device disables the branch-order retry.
    for extra in ["", "D1 x 0 dm\nRx x 0 1k\n.model dm D(cjo=1p)"] {
        let mut deck = parse_spice_str(&format!("{src}{extra}\n.tran 10p .3n"), None)?;
        deck.libraries.push(path.clone());
        let run = |threads| -> Result<_> {
            let mut sim = simulator(&deck, threads)?;
            let out = sim.circuit.node("o1").unwrap();
            let mut fall = None;
            while sim.time < 3e-10 {
                let step = sim.step(3e-10)?.0;
                if step.first[out.0] > 0.9 && step.last[out.0] <= 0.9 {
                    let v = Quadratic::through(
                        step.first[out.0] - 0.9,
                        step.stage[out.0] - 0.9,
                        step.last[out.0] - 0.9,
                        step.middle,
                    );
                    fall = Some(step.time_at(v.roots()[0]));
                }
            }
            let tf = fall.unwrap();
            assert!((tf - 95.81e-12).abs() < 0.5e-12, "{tf:e}");
            assert_eq!(sim.stats.rejection_reasons.newton, 0);
            Ok((sim.trajectory_hash, tf.to_bits()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

fn resistive_osdi_inverters(count: usize, resistance: &str) -> String {
    use std::fmt::Write;
    let mut src = String::from(
        "Resistive PMOS feeds
.model mn bsim4_ecl type=1 vth0=.5 k1=.53 k2=-.0186
.model mp bsim4_ecl type=-1 vth0=-.5 k1=.53 k2=-.0186
Vdd dd 0 1.8
Vin in 0 PWL(0 0 50p 0 90p 1.8)
",
    );
    for k in 1..=count {
        writeln!(
            src,
            "R{k} dd d{k} {resistance}
Mp{k} o{k} in d{k} d{k} mp l=160n w=1.1u
Mn{k} o{k} in 0 0 mn l=160n w=1.1u
C{k} o{k} 0 4f"
        )
        .unwrap();
    }
    src
}

#[test]
fn issue_2157_osdi_inverters_keep_the_single_gate_dc_bias() -> Result<()> {
    let Some(path) = bsim4::library() else {
        return Ok(());
    };
    let bias = |count, threads| -> Result<_> {
        let src = resistive_osdi_inverters(count, "1m");
        let mut deck = parse_spice_str(&format!("{src}.tran 10p .3n"), None)?;
        deck.libraries.push(path.clone());
        let sim = simulator(&deck, threads)?;
        Ok((1..=count)
            .map(|k| sim.voltage(sim.circuit.node(&format!("o{k}")).unwrap()))
            .collect::<Vec<_>>())
    };
    let reference = bias(1, 1)?[0];
    assert!((reference - 1.799999998).abs() < 5e-10);
    let outputs = bias(50, 1)?;
    assert!(outputs.iter().all(|v| (v - reference).abs() < 1e-12));
    assert_eq!(outputs, bias(50, 4)?);
    Ok(())
}

#[test]
fn bsim4_modified_newton_after_gate_step() -> Result<()> {
    use std::fmt::Write;
    let Some(path) = bsim4::library() else {
        return Ok(());
    };
    let mut src = String::from(
        "gate steps
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vg g 0 PWL(0 1.58 20p 1.592 40p 1.604)
",
    );
    for bank in 0..20 {
        writeln!(src, "R{bank} d d{bank} 10").unwrap();
        for i in 0..64 {
            writeln!(src, "M{bank}_{i} d{bank} g 0 0 dut w=1u l=0.5u").unwrap();
        }
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            backend: linear::Backend::Sparse,
            method: Method::BackwardEuler,
            osdi_workers,
            adaptive: false,
            initial_step: 20e-12,
            max_step: 20e-12,
            ..Default::default()
        };
        let mut sim = configured_simulator(&deck, config)?;
        // Each 12 mV gate step exceeds the chord seed radius. The
        // second full solve should need just the unlimited endpoint
        // sample and a correction estimate with its existing factors.
        let mark = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            let before = sim.circuit.newton_timing();
            let mut bits = vec![];
            for t in [20e-12, 40e-12] {
                sim.step(t)?;
                assert_eq!(sim.time, t);
                bits.push(sim.trajectory_hash);
                for row in [
                    &sim.x[..],
                    sim.accepted_charge(),
                    sim.accepted_qdot(),
                    sim.accepted_osdi_states(0).unwrap(),
                    sim.accepted_osdi_states(1279).unwrap(),
                ] {
                    bits.extend(row.iter().map(|v| v.to_bits()));
                }
            }
            let after = sim.circuit.newton_timing();
            assert_eq!(after.newton_iters_total() - before.newton_iters_total(), 4);
            assert_eq!(after.osdi_newton_evals - before.osdi_newton_evals, 4);
            assert_eq!(after.osdi_residual_evals - before.osdi_residual_evals, 2);
            assert_eq!(after.chord_solves - before.chord_solves, 2);
            Ok(bits)
        };
        let expected = trace(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(trace(&mut sim)?, expected);
        Ok(expected)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn bsim4_condensed_chords_with_partial_batch_replay_bitwise() -> Result<()> {
    use std::fmt::Write;
    let Some(path) = bsim4::library() else {
        return Ok(());
    };
    let mut src = String::from(
        "shared supply with one switching bank and a partial final batch
.model dut bsim4_ecl type=1 vth0=0.55 k1=0.53 k2=-0.0186
Vd d 0 0.8
Vbias bias 0 0.2
Vg g 0 PWL(0 0.2 20p 0.2005 40p 0.201 60p 0.2005)
",
    );
    // Keep the switching lanes at bit 63 and in the partial final batch
    // after sorting instance names for assembly.
    for i in 0..1281 {
        let gate = if i % 64 == 63 || i == 1280 {
            "g"
        } else {
            "bias"
        };
        writeln!(src, "M{i:04} d {gate} 0 0 dut w=1u l=0.5u").unwrap();
    }
    // Force a Schur solve on the same Newton passes as the limiter probes.
    for i in 0..512 {
        writeln!(src, "R{i} g p{i} 1k\nC{i} p{i} 0 1f").unwrap();
    }
    let mut deck = parse_spice_str(&src, None)?;
    deck.libraries.push(path);
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            backend: linear::Backend::Sparse,
            method: Method::BackwardEuler,
            condense: true,
            osdi_workers,
            adaptive: false,
            initial_step: 20e-12,
            max_step: 20e-12,
            ..Default::default()
        };
        let mut sim = configured_simulator(&deck, config)?;
        let mark = sim.snapshot()?;
        let trace = |sim: &mut Simulator| -> Result<_> {
            let mut bits = Vec::new();
            let before = sim.circuit.newton_timing();
            let initial = sim.circuit.tral_arena_stats();
            for t in [20e-12, 40e-12, 60e-12] {
                sim.advance(t)?;
                bits.push(sim.trajectory_hash);
                bits.extend(
                    sim.x
                        .iter()
                        .chain(sim.accepted_charge())
                        .chain(sim.accepted_qdot())
                        .map(|v| v.to_bits()),
                );
                for i in [0, 63, 64, 1279, 1280] {
                    bits.extend(
                        sim.accepted_osdi_states(i)
                            .unwrap()
                            .iter()
                            .map(|v| v.to_bits()),
                    );
                }
            }
            let after = sim.circuit.newton_timing();
            // A residual-only Newton iteration uses the previous factor.
            // A small update can converge without an extra defect solve.
            let iterations = after.newton_iters_total() - before.newton_iters_total();
            let jacobians = after.osdi_newton_evals - before.osdi_newton_evals;
            assert!(iterations > jacobians, "{before:?} -> {after:?}");
            assert!(after.condensed_rows >= 512);
            assert_eq!(after.condense_fallbacks, before.condense_fallbacks);
            // The switching devices at bit 63 and in the tail need new
            // probes while their fixed-bias neighbors can replay.
            let final_stats = sim.circuit.tral_arena_stats();
            let calls = |i: usize| final_stats[i].active_evals - initial[i].active_evals;
            assert!(calls(0) < calls(63), "{} vs {}", calls(0), calls(63));
            assert_eq!(calls(63), calls(1280));
            Ok(bits)
        };
        let bits = trace(&mut sim)?;
        sim.restore(&mark)?;
        assert_eq!(trace(&mut sim)?, bits);
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn pulse_transition_current() -> Result<()> {
    struct Transition([Node; 2]);
    impl DeviceEval for Transition {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let q = p.x[1];
            s.f[0] = -0.04 * q * (1. - q);
            s.jf[1] = -0.04 * (1. - 2. * q);
            EvalFlags::default()
        }
    }
    let deck = parse_spice_str(
        "pulse
V1 q 0 PULSE(0 1 10n 100p 100p 2n 20n)
C1 out 0 1n
R1 out 0 100
.tran 1n 13n 0 2n",
        None,
    )?;
    for method in [Method::SpiceTrap, Method::Gear2] {
        let run = |workers| -> Result<_> {
            let mut b = unsafe { deck.circuit_builder()? };
            let q = b.node("q");
            let out = b.node("out");
            b.device(Box::new(Transition([out, q])));
            let mut sim = Simulator::new(
                b.build()?,
                Config {
                    method,
                    osdi_workers: workers,
                    ..deck.transient_config()?
                },
                vec![],
                true,
            )?;
            // Exercise both a roundoff-merged rising corner and the
            // ordinary falling corner on the same trajectory.
            sim.advance(10e-9_f64.next_up())?;
            sim.advance(13e-9)?;
            let v = sim.voltage(out);
            // Integral per edge is 40 mA * 100 ps / 6, with a 100 ns decay.
            assert!((1.24e-3..1.32e-3).contains(&v), "{method:?} {v}");
            Ok(sim.trajectory_hash)
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn floating_capacitor_holds_common_mode() -> Result<()> {
    let deck = parse_spice_str(
        "dividers
V1 v 0 5
R1 v a 1g
R2 a 0 999.12meg
R3 v b 1g
R4 b 0 1g
C1 a b 2.2u
.tran 1n 20n",
        None,
    )?;
    let run = |workers| -> Result<_> {
        let mut sim = simulator(&deck, workers)?;
        let initial = sim.x.clone();
        let [a, b] = ["a", "b"].map(|name| sim.circuit.node(name).unwrap());
        assert!((sim.voltage(a) - 2.4989).abs() < 1e-6);
        while sim.time < 20e-9 {
            sim.step(20e-9)?;
            for n in [a, b] {
                assert!(
                    (sim.voltage(n) - initial[n.0]).abs() < 1e-9,
                    "{} {n:?} {} vs {}",
                    sim.time,
                    sim.voltage(n),
                    initial[n.0]
                );
            }
        }
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn capacitor_ramp_ledger() -> Result<()> {
    let deck = parse_spice_str("ramp\nV1 p 0 PWL(0 0 1u 1)\nC1 p 0 1n\n.tran 10n 1u", None)?;
    for adaptive in [true, false] {
        let run = |workers| -> Result<_> {
            let start = |scale| {
                let mut cfg = deck.transient_config()?;
                cfg.adaptive = adaptive;
                cfg.osdi_workers = workers;
                cfg.initial_step = if adaptive {
                    cfg.initial_step * scale
                } else {
                    cfg.max_step * scale
                };
                cfg.max_step *= scale;
                Simulator::new(unsafe { deck.build_circuit()? }, cfg, vec![], true)
            };
            let mut sim = start(1.)?;
            let mut replay = start(0.5)?;
            let mut objective = vec![0.; sim.x.len()];
            objective[sim.circuit.branch("v1").unwrap().0] = 1.;
            let report = DefectEvaluator {
                decision_threshold: Some(-500e-6),
                ..Default::default()
            }
            .evaluate(&mut sim, &mut replay, 500e-9, &objective)?;
            let ErrorLedger::Estimated {
                value,
                correction,
                windows,
            } = report
            else {
                panic!("{report:?}")
            };
            assert!(
                (value + 1e-3).abs() < 1e-13 && correction.abs() < 1e-13,
                "{value} +/- {correction}"
            );
            assert!(windows.len() > 2);
            assert!(windows.iter().all(|w| w.correction.abs() < 1e-13));
            Ok((sim.trajectory_hash, correction.to_bits()))
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

fn check_transient_methods(text: &str, check: impl Fn(&mut Simulator) -> Result<()>) -> Result<()> {
    let deck = parse_spice_str(text, None)?;
    for method in [
        Method::SpiceTrap,
        Method::Gear2,
        Method::BackwardEuler,
        Method::TrBdf2,
    ] {
        let run = |osdi_workers| -> Result<_> {
            let config = Config {
                method,
                osdi_workers,
                ..deck.transient_config()?
            };
            let mut sim = configured_simulator(&deck, config)?;
            check(&mut sim)?;
            sim.advance(deck.tran.unwrap().1)?;
            Ok((
                sim.trajectory_hash,
                sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
            ))
        };
        assert_eq!(run(1)?, run(4)?, "{method:?}");
    }
    Ok(())
}

// Compare to the ngspice-47 reference voltages, allowing for first-order
// integration error during conduction with backward Euler.
fn check_output(sim: &Simulator, v: f64, expected: f64, tol: f64, be_tol: f64) {
    let method = sim.config.method;
    let tol = if method == Method::BackwardEuler {
        be_tol
    } else {
        tol
    };
    assert!((v - expected).abs() < tol, "{method:?} gave {v} V");
}

#[test]
fn isolated_output_preserves_its_only_return() -> Result<()> {
    let pulse = "E1 s g p 0 1\nVp p 0 PULSE(0 12 1u 50n 50n 5u 10u)";
    for (drive, isolation, extra, return_v, expected) in [
        ("V1 s g 12", "100meg", "", 0., 1200. / 100.1),
        (pulse, "1g", "", 0., 0.637442),
        // Exercise delta Newton and a real 1 nA return through 100 Mohm.
        (
            pulse,
            "100meg",
            "D2 y 0 dd\nR9 y 0 10k\n.model dd d(is=1e-14)\nIret 0 s 1n",
            0.1,
            0.637442,
        ),
    ] {
        check_transient_methods(
            &format!(
                "Isolated output
{drive}
Rs s o 0.1
Co o g 10u
Rl o g 100
Riso g 0 {isolation}
{extra}
.tran 10n 30u"
            ),
            |sim| {
                let [o, g] = ["o", "g"].map(|v| sim.circuit.node(v).unwrap());
                while sim.time < 29e-6 {
                    sim.step(29e-6)?;
                    assert!(
                        (sim.voltage(g) - return_v).abs() < 1e-9,
                        "return at {} s",
                        sim.time
                    );
                }
                check_output(sim, sim.voltage(o) - return_v, expected, 1e-4, 0.01);
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn isolated_rectifier_preserves_the_return_with_diffusion_charge() -> Result<()> {
    // The CLI can bind the dependent source after the diode. Exercise
    // both orders of the load and junction terms in the summed KCL.
    let drive = "E1 s g p 0 1";
    let diode = "D1 s o dm";
    for (isolation, first, second) in [
        ("10k", drive, diode),
        ("1meg", drive, diode),
        ("100meg", drive, diode),
        ("10k", diode, drive),
        ("1meg", diode, drive),
        ("100meg", diode, drive),
    ] {
        check_transient_methods(
            &format!(
                "Isolated rectifier
Vp p 0 PULSE(0 12 1u 50n 50n 5u 10u)
{first}
{second}
Co o g 10u
Rl o g 100
Riso g 0 {isolation}
.model dm d(is=1e-12 rs=0.05 cjo=100p tt=5n)
.tran 10n 30u"
            ),
            |sim| {
                let [o, g] = ["o", "g"].map(|v| sim.circuit.node(v).unwrap());
                while sim.time < 29e-6 {
                    sim.step(29e-6)?;
                    // The single connection to ground carries no current.
                    assert!(
                        sim.voltage(g).abs() < 1e-8,
                        "{} at {} s",
                        sim.voltage(g),
                        sim.time
                    );
                }
                check_output(sim, sim.voltage(o) - sim.voltage(g), 11.2965, 1e-4, 0.001);
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn isolated_rectifier_balances_source_and_diode_currents_without_rs() -> Result<()> {
    let source = "Vs s g PULSE(0 12 1u 50n 50n 5u 10u)";
    let isolation = "Riso g 0 1meg";
    for (first, second) in [(isolation, source), (source, isolation)] {
        check_transient_methods(
            &format!(
                "Isolated rectifier, RS = 0
{first}
{second}
D1 s o dm
Co o g 10u
Rl o g 100
.model dm d(is=1e-12 cjo=100p tt=5n)
.tran 10n 30u"
            ),
            |sim| {
                let s = sim.circuit.node("s").unwrap();
                let vs = sim.circuit.branch("vs").unwrap();
                sim.advance(20e-6)?;
                // Only Vs and D1 meet at s. Integrate both conduction
                // currents and add the junction's net displacement charge.
                let start_charge = sim.accepted_charge()[s.0];
                let mut source = 0.;
                let mut diode = 0.;
                while sim.time < 30e-6 {
                    let step = sim.step(30e-6)?.0;
                    let h = step.end - step.start;
                    for x in [&step.first, &step.last] {
                        source += 0.5 * h * x[vs.0];
                        diode += 0.5 * h * sim.circuit.diode_bias(0, x).unwrap().0;
                    }
                }
                diode += sim.accepted_charge()[s.0] - start_charge;
                let (ivs, id) = (source / 10e-6, diode / 10e-6);
                // The load draws about 11.3 V / 100 ohms. Trapezoidal
                // sampling of the narrow charging pulse differs most from
                // backward Euler's endpoint rule (about 0.12 mA).
                assert!((ivs + 0.113).abs() < 1e-3, "{ivs}");
                assert!((ivs + id).abs() < 1.5e-4, "{ivs} vs {id}");
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn floating_dividers_keep_summed_kcl_with_a_separate_diode() -> Result<()> {
    // Separate input rails give the summed row an extra sparse column.
    let deck = parse_spice_str(
        "Isolated storage
V1 in 0 5
V2 rail 0 5
R1 in a 1G
R2 a 0 1G
R3 rail b 1G
R4 b 0 1G
Cf a b 2.2u
D2 y 0 dd
R9 y 0 10k
I2 0 y PULSE(0 10u 100n 1n 1n 2u 5u)
.model dd d(is=1e-14 cjo=10p)
.tran 1n 1u",
        None,
    )?;
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            osdi_workers,
            backend: linear::Backend::Sparse,
            ..deck.transient_config()?
        };
        let mut sim = configured_simulator(&deck, config)?;
        // The separate junction must still charge on its own 100 ns scale.
        sim.advance(180e-9)?;
        assert!((0.05..0.06).contains(&sim.voltage(sim.circuit.node("y").unwrap())));
        sim.advance(1e-6)?;
        for name in ["a", "b"] {
            assert!((sim.voltage(sim.circuit.node(name).unwrap()) - 2.5).abs() < 1e-10);
        }
        Ok((
            sim.trajectory_hash,
            sim.x.iter().map(|x| x.to_bits()).collect::<Vec<_>>(),
        ))
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}

#[test]
fn issue_1192_inductive_cut_spans_series_meters_and_resistors() -> Result<()> {
    for link in ["Vsense a u 0", "Rs a u 1"] {
        for (source, startup) in [("PWL(0 0 10n 0 10n 1m)", ""), ("1m", "uic")] {
            check_transient_methods(
                &format!(
                    "Current-driven winding
I1 0 a {source}
{link}
L1 u b 1u
R1 b 0 10
.tran 1n 60n {startup}"
                ),
                |sim| {
                    if startup.is_empty() {
                        sim.advance(10e-9)?;
                    }
                    let v = |name| sim.voltage(sim.circuit.node(name).unwrap());
                    assert!((v("b") - 0.01).abs() < 1e-12);
                    assert!((v("u") - v("b")).abs() < 1e-12);
                    Ok(())
                },
            )?;
        }
    }
    // A zero-volt probe between windings cannot change the conserved flux.
    check_transient_methods(
        "Series flux
L1 a m 1u ic=3m
Vsense m u 0
L2 u 0 2u
R1 a 0 10
.tran 1n 200n uic",
        |sim| {
            for name in ["l1", "vsense", "l2"] {
                assert!((sim.voltage(sim.circuit.branch(name).unwrap()) - 1e-3).abs() < 1e-14);
            }
            sim.advance(50e-9)?;
            let v = sim.voltage(sim.circuit.node("a").unwrap());
            check_output(sim, v, -0.01 * (-50_f64 / 300.).exp(), 1e-7, 3e-6);
            Ok(())
        },
    )
}

#[test]
fn issue_1192_series_flux_with_a_conducting_diode() -> Result<()> {
    // KCL equates the winding currents. Only the initial total flux
    // fixes their common value, since the load voltage is free to move.
    let deck = parse_spice_str(
        "Series flux with a nonlinear return
L1 a m 1u ic=3m
Vsense m u 0
L2 u 0 2u ic=0.75m
R1 a 0 1k
D1 0 a dm
.model dm d(is=1e-14)
.tran 1n 60n uic",
        None,
    )?;
    let sim = simulator(&deck, 1)?;
    let [i1, i2] = ["l1", "l2"].map(|name| sim.voltage(sim.circuit.branch(name).unwrap()));
    let flux = 1e-6 * 3e-3 + 2e-6 * 0.75e-3;
    assert!((i1 - 1.5e-3).abs() < 1e-14 && (i2 - 1.5e-3).abs() < 1e-14);
    assert!((1e-6 * i1 + 2e-6 * i2 - flux).abs() < 1e-20);
    let v = sim.voltage(sim.circuit.node("a").unwrap());
    assert!(i1 + v / 1e3 > 0.8e-3); // Forward diode current by KCL.
    Ok(())
}

#[test]
fn issue_1192_only_a_cut_permits_a_flux_jump() -> Result<()> {
    // A diode at the load does not touch the cut. A return at the
    // injection node does, so the winding must keep its initial current.
    for (extra, expected) in [("", 1e-3), ("Rsh a 0 10", 0.)] {
        let deck = parse_spice_str(
            &format!(
                "Inductive cut
I1 0 a 1m
L1 a b 1u
R1 b 0 10
D1 b 0 dm
.model dm d(is=1e-14)
{extra}
.tran 1n 60n uic"
            ),
            None,
        )?;
        let sim = simulator(&deck, 1)?;
        let current = sim.voltage(sim.circuit.branch("l1").unwrap());
        assert!((current - expected).abs() < 1e-14);
    }
    Ok(())
}

#[test]
fn inductive_cut_obeys_the_outgoing_current() -> Result<()> {
    for (source, startup, edge) in [("PWL(0 0 10n 0 10n 1m)", "", 10e-9), ("1m", "uic", 0.)] {
        check_transient_methods(
            &format!(
                "Current-driven winding
I1 0 a {source}
L1 a b 1u
R1 b 0 10
.tran 1n 60n {startup}"
            ),
            |sim| {
                let [a, b] = ["a", "b"].map(|v| sim.circuit.node(v).unwrap());
                let i = sim.circuit.branch("l1").unwrap();
                if edge != 0. {
                    sim.advance(9e-9)?;
                    assert_eq!(sim.voltage(i), 0.);
                    sim.advance(edge)?;
                }
                // The voltage impulse is over at the right limit.
                assert!((sim.voltage(i) - 1e-3).abs() < 1e-14);
                assert!((sim.voltage(a) - sim.voltage(b)).abs() < 1e-12);
                sim.advance(20e-9)?;
                assert!((sim.voltage(b) - 0.01).abs() < 1e-12);
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn inductive_package_keeps_winding_balance_with_a_series_clamp() -> Result<()> {
    // Both sampling histories must cross the falling edge.
    for (rs, load, limit, charge) in [
        ("0.1", "Cq q 0 1p", 13e-9, ""),
        ("1", "Cq q 0 1p", 13e-9, ""),
        ("10", "Cq q 0 1p", 13e-9, ""),
        ("10", "Cq q 0 1p", 7e-9, ""),
        ("12", "Cq q 0 1p", 13e-9, ""), // Nodal RS beyond the stiff-link range.
        ("0.1", "", 13e-9, ""),
        ("0.1", "Cq q 0 1p", 13e-9, "cjo=1p"),
        ("1", "Cq q 0 1p", 13e-9, "cjo=1p"),
        ("10", "Cq q 0 1p", 7e-9, "cjo=1p"),
        ("12", "Cq q 0 1p", 13e-9, "cjo=1p"),
        ("10", "Cq q 0 1p", 13e-9, "tt=5n"),
    ] {
        check_transient_methods(
            &format!(
                "Packaged driver with a reverse-biased clamp
Vi in g PULSE(0 1 1.1n 0.2n 0.2n 6n 14n)
Rs in p 5
Cx p g 1p
Lg g 0 3n
Lp p q 4n
Rl q 0 50
{load}
D1 g p dm
.model dm d(is=1e-9 n=1.8 rs={rs} {charge})
.tran 0.1n 13n"
            ),
            |sim| {
                let [g, p, q] = ["g", "p", "q"].map(|v| sim.circuit.node(v).unwrap());
                let [lg, lp] = ["lg", "lp"].map(|l| sim.circuit.branch(l).unwrap());
                sim.advance(1.1e-9 + 0.2e-9)?;
                // At the right limit both the winding currents and their
                // rates must sum to zero. Use V = L di/dt for the latter.
                let check_balance = |step: &DenseStep| {
                    let right = &step.first;
                    assert!((right[lg.0] + right[lp.0]).abs() < 1e-10);
                    let balance = 4. * right[g.0] + 3. * (right[p.0] - right[q.0]);
                    assert!(balance.abs() < 1e-7, "{balance} at {}", step.start);
                };
                let mut step = sim.step(limit)?.0;
                check_balance(&step);
                while step.end < 7e-9 {
                    step = sim.step(limit)?.0;
                }
                let u = (7e-9 - step.start) / (step.end - step.start);
                assert!((step.node_at(q, u) - 50. / 55.).abs() < 1e-6);
                for corner in [7.3e-9, 7.5e-9] {
                    while step.start < corner - 1e-22 {
                        step = sim.step(13e-9)?.0;
                    }
                    assert!((step.start - corner).abs() < 1e-22, "{}", step.start);
                    check_balance(&step);
                }
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn series_inductors_conserve_oriented_flux_at_uic() -> Result<()> {
    for (pins, sign) in [("m 0", 1.), ("0 m", -1.)] {
        check_transient_methods(
            &format!(
                "Series flux
L1 a m 1u ic=3m
L2 {pins} 2u
R1 a 0 10
.tran 1n 200n uic"
            ),
            |sim| {
                let i = |name| sim.voltage(sim.circuit.branch(name).unwrap());
                // (1 uH * 3 mA + 2 uH * 0 A) / 3 uH = 1 mA.
                assert!((i("l1") - 1e-3).abs() < 1e-14);
                assert!((i("l2") - sign * 1e-3).abs() < 1e-14);
                sim.advance(50e-9)?;
                let v = sim.voltage(sim.circuit.node("a").unwrap());
                check_output(sim, v, -0.01 * (-50_f64 / 300.).exp(), 1e-7, 3e-6);
                Ok(())
            },
        )?;
    }
    Ok(())
}

// Bound the work on a regression to sub-femtosecond steps at turn-off.
fn advance_rectifier(sim: &mut Simulator, stop: f64) -> Result<()> {
    while sim.time < stop {
        assert!(sim.stats.accepted < 80_000, "stalled at {} s", sim.time);
        sim.step(stop)?;
    }
    Ok(())
}

fn check_rectifier_peak(sim: &mut Simulator, stop: f64, expected: f64, tol: f64) -> Result<()> {
    let k = sim.circuit.node("k").unwrap();
    let mut peak = sim.voltage(k);
    while sim.time < stop {
        assert!(sim.stats.accepted < 4000, "stalled at {} s", sim.time);
        sim.step(stop)?;
        peak = peak.max(sim.voltage(k));
    }
    assert_eq!(sim.stats.rejection_reasons.newton, 0);
    // The v0.59.0 trap peak shifts by about 4 uV over the lead sweep.
    // Other methods have different integration errors and sample times.
    let method = sim.config.method;
    let tol = if method == Method::SpiceTrap {
        1e-5
    } else {
        tol
    };
    assert!((peak - expected).abs() < tol, "{method:?} gave {peak} V");
    Ok(())
}

#[test]
fn diode_rs_microohm_anode_leads_cross_turnoff() -> Result<()> {
    let check = |source: &str, lead: &str, diode: &str, expected| {
        check_transient_methods(
            &format!(
                "Half-wave rectifier with an anode lead
V1 vin 0 {source}
Rf vin s 1
Rl s d {lead}
{diode}
Rk k 0 1k
Ck k 0 1n
.tran 50n 20u"
            ),
            |sim| check_rectifier_peak(sim, 20e-6, expected, 1e-4),
        )
    };
    let sine = "SIN(0 5 50k)";
    let diode = "D1 d k dm\n.model dm D(is=1e-14 rs=10m)";
    for lead in [
        "1u", "5u", "10u", "20u", "50u", "100u", "200u", "300u", "500u", "1m",
    ] {
        check(sine, lead, diode, 4.302768)?;
    }
    check("PULSE(0 5 1u 1u 1u 5u 15u)", "50u", diode, 4.302792)?;
    // The equivalent explicit RS has the opposite card orientation.
    check(
        sine,
        "50u",
        "Rs j d 10m\nD1 j k dm\n.model dm D(is=1e-14)",
        4.302768,
    )
}

#[test]
fn diode_rs_microohm_leads_through_series_and_parallel_branches() -> Result<()> {
    // Compare with the direct anode lead and the two independent leads.
    // The additional microohm drops change the peak by less than 10 uV.
    for (path, peak) in [
        ("Vm d a 0\nD1 a k dm", 4.302768),
        ("L1 d a 10n\nD1 a k dm", 4.302768),
        ("Ra d a 50u\nRb d b 50u\nD1 a k dm\nD2 b k dm", 4.320593),
    ] {
        check_transient_methods(
            &format!(
                "Rectifier with a shared or remote lead
V1 vin 0 SIN(0 5 50k)
Rf vin s 1
Rl s d 50u
{path}
.model dm D(is=1e-14 rs=10m)
Rk k 0 1k
Ck k 0 1n
.tran 50n 20u"
            ),
            // Adaptive non-Trap step endpoints can straddle the 50 kHz crest by ~120 uV across libm implementations; SpiceTrap stays at 10 uV.
            |sim| check_rectifier_peak(sim, 20e-6, peak, 2e-4),
        )?;
    }
    Ok(())
}

#[test]
fn diode_rs_anode_lead_with_junction_capacitance_keeps_advancing() -> Result<()> {
    check_transient_methods(
        "Rectifier with junction capacitance
V1 vin 0 SIN(0 5 2855)
Rf vin s 0.2573
Rl s d 3.722e-05
D1 d k dm
.model dm D(is=6.01e-13 n=1.5 rs=0.0624 cjo=50p)
Rk k 0 1625
Ck k 0 1.078e-06
.tran 3.502e-06 0.0007005",
        |sim| check_rectifier_peak(sim, 0.0007005, 4.106031, 1e-3),
    )
}

#[test]
fn diode_rs_anode_lead_keeps_mesh_and_other_supply_legs_nodal() -> Result<()> {
    let circuit = parse_netlist(
        ".model dm D(is=1e-14 rs=10m)
D1 d 0 dm
Rl d a 5e-5
R1 d b 5e-5
R2 b c 5e-5
R3 c d 5e-5
Va a 0 1
R4 a x 5e-5
R5 x 0 1",
    )?;
    let [d, a, b, c, x] = ["d", "a", "b", "c", "x"].map(|pin| circuit.node(pin).unwrap());
    assert!(circuit.spice_resistor_probe(d, a, 5e-5).1.is_some());
    for (p, n) in [(d, b), (b, c), (c, d), (a, x)] {
        assert_eq!(circuit.spice_resistor_probe(p, n, 5e-5).1, None);
    }
    Ok(())
}

#[test]
fn issue_1141_isolated_bridge_with_split_source_resistance() -> Result<()> {
    // Same output as a single 0.22 ohm lead, including after turn-off.
    for (line, reference) in [
        ("Rs s x 0.11\nLs x a 100u\nRt t n 0.11", 13.19272),
        ("Rs s x 0.11\nLs x a 1m\nRt t n 0.11", 14.90074),
        ("Rs s x 0.11\nRt x a 0.11\nVsense t n 0", 13.13847),
    ] {
        check_transient_methods(
            &format!(
                "Isolated bridge
Vac s t sin(0 17 50)
{line}
D1 a p dm
D2 n p dm
D3 0 a dm
D4 0 n dm
C1 p 0 470u
R1 p 0 50
.model dm d(is=1e-9)
.tran 20u 60m"
            ),
            |sim| {
                advance_rectifier(sim, 59.9e-3)?;
                let v = sim.voltage(sim.circuit.node("p").unwrap());
                check_output(sim, v, reference, 0.002, 0.03);
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn power_diode_isolated_bridge_crosses_zero_current() -> Result<()> {
    // The inductive references are from ngspice-47. For the resistive
    // bridge, a 2 us maximum step gives 13.15421 V.
    for (line, reference) in [
        ("Rs s x 0.1\nLs x a 100u", 13.2314),
        ("Rs s x 0.1\nLs x a 1m", 15.1112),
        ("Rs s a 0.1", 13.15421),
    ] {
        check_transient_methods(
            &format!(
                "Isolated bridge
Vac s n sin(0 17 50)
{line}
D1 a p dm
D2 n p dm
D3 0 a dm
D4 0 n dm
C1 p 0 470u
R1 p 0 50
.model dm d(is=1e-9)
.tran 20u 60m"
            ),
            |sim| {
                advance_rectifier(sim, 59.9e-3)?;
                check_output(
                    sim,
                    sim.voltage(sim.circuit.node("p").unwrap()),
                    reference,
                    0.002,
                    0.03,
                );
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn power_diode_half_wave_with_only_diffusion_charge() -> Result<()> {
    check_transient_methods(
        "Half-wave rectifier
Vin in 0 SIN(0 17 50)
L1 in a 100u
D1 a out dm
C1 out 0 470u
R1 out 0 50
.model dm d(is=1e-9 rs=1m tt=1n)
.tran 20u 19m",
        |sim| {
            let out = sim.circuit.node("out").unwrap();
            let winding = sim.circuit.branch("l1").unwrap();
            advance_rectifier(sim, 10e-3)?;
            let peak = sim.voltage(out);
            assert!(peak > 13. && sim.voltage(winding).abs() < 2e-9);
            advance_rectifier(sim, 19e-3)?;
            // During blocking only the 50 ohm load discharges the 470 uF capacitor.
            let ratio = sim.voltage(out) / peak;
            assert!((ratio - (-9_f64 / 23.5).exp()).abs() < 2e-4, "{ratio}");
            Ok(())
        },
    )
}

#[test]
fn power_diode_turnoff_preserves_rc_decay() -> Result<()> {
    check_transient_methods(
        "Inductive rectifier
Vin in 0 pulse(0 5 1u 1n 1n 1 2)
L1 in a 10u
D1 a out dm
C1 out 0 1u
R1 out 0 100
.model dm d(is=1e-9 n=1 rs=0.1)
.tran 50n 60u",
        |sim| {
            let out = sim.circuit.node("out").unwrap();
            let current = sim.circuit.branch("l1").unwrap();
            sim.advance(20e-6)?;
            let start = sim.voltage(out);
            assert!(sim.voltage(current).abs() < 2e-9);
            sim.advance(60e-6)?;
            let v = sim.voltage(out);
            check_output(sim, v, 5.2068, 0.0005, 0.05);
            assert!((v / start - (-0.4_f64).exp()).abs() < 1e-4);
            Ok(())
        },
    )
}

#[test]
fn reverse_diode_start_preserves_divider_leakage() -> Result<()> {
    for (diode, model) in [
        ("D1 x in df", "rs=10m"),
        ("D1 x in df", "rs=10m cjo=10p"),
        ("Rs x j 10m\nD1 j in df", ""),
    ] {
        check_transient_methods(
            &format!(
                "Reverse-biased diode on a high-impedance divider
.model df d is=1e-9 {model}
VIN in 0 400
R1 in x 10meg
{diode}
RL x 0 10meg
.tran 1u 10u"
            ),
            |sim| {
                let x = sim.circuit.node("x").unwrap();
                // Divider KCL with reverse current IS + GMIN * (400 - x).
                let expected = (400. / 1e7 + 1e-9 + 400e-12) / (2e-7 + 1e-12);
                for t in [0., 5e-6] {
                    sim.advance(t)?;
                    let v = sim.voltage(x);
                    assert!((v - expected).abs() < 1e-8, "{model} {t}: {v}");
                }
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn pulse_corner_preserves_coupled_rc_state_in_either_card_order() -> Result<()> {
    for cards in [
        "RG1 b 0 50k\nRG2 d 0 10k\nC0 d b 1n\nC1 a d 20p",
        "C1 a d 20p\nC0 d b 1n\nRG2 d 0 10k\nRG1 b 0 50k",
    ] {
        check_transient_methods(
            &format!(
                "Coupled RC
V1 a 0 PULSE(0 1 1u .1u .2u 2u 5u)
{cards}
.tran 50n 10u"
            ),
            |sim| {
                sim.advance(1e-6)?;
                let step = sim.step(10e-6)?.0;
                // Initially both plates follow the ramp with zero resistor current.
                for name in ["b", "d"] {
                    assert!(step.first[sim.circuit.node(name).unwrap().0].abs() < 1e-14);
                }
                assert!(step.first[sim.circuit.branch("v1").unwrap().0].abs() < 1e-14);
                sim.advance(10e-6)?;
                // Integrate the two RC modes (-6.00334 and -0.0166574 per us)
                // over the four ramps and the intervening constant segments.
                let v = sim.voltage(sim.circuit.node("d").unwrap());
                check_output(sim, v, -5.81063755e-5, 2e-6, 7e-6);
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn ccvs_driving_floating_capacitor_preserves_charge_in_either_order() -> Result<()> {
    let cards = [
        "V1 a 0 PULSE(0 1 1u .1u .2u 2u 5u)",
        "RG y 0 50k",
        "C0 y x 1n",
        "C1 0 a 10p",
        "H1 e 0 V1 50",
        "RE e x 1k",
    ];
    let check = |order: &str, stop: &str| {
        check_transient_methods(&format!("CCVS\n{order}\n.tran 50n {stop}"), |sim| {
            let [e, x, y] = ["e", "x", "y"].map(|name| sim.circuit.node(name).unwrap());
            sim.advance(1e-6)?;
            let step = sim.step(1.05e-6)?.0;
            // Both plates jump together. The initial current flows through 51 kohm.
            assert!((step.first[x.0] - step.first[y.0]).abs() < 1e-14);
            assert!((step.first[x.0] + 5e-3 * 50. / 51.).abs() < 1e-14);
            sim.advance(1.05e-6)?;
            assert!((sim.voltage(e) + 5e-3).abs() < 1e-13);
            assert!((sim.voltage(sim.circuit.branch("v1").unwrap()) + 1e-4).abs() < 1e-14);
            Ok(())
        })
    };
    // Enumerate all 6! orders. Each successive digit selects one of the
    // remaining cards. Stop after the first corner for the extra orders.
    let mut reversed = cards;
    reversed.reverse();
    for index in 0..720 {
        let mut order = cards;
        let mut n = index;
        for i in 0..order.len() {
            let remaining = order.len() - i;
            order.swap(i, i + n % remaining);
            n /= remaining;
        }
        let full = order == cards || order == reversed;
        let text = order.join("\n");
        check(&text, if full { "10u" } else { "1.05u" })?;
        // Loading the ideal output leaves the RC solution unchanged,
        // but the first differentiated solve is now a Newton trial.
        if full || index < cards.len() {
            check(&format!("{text}\nD1 e 0 dm\n.model dm D"), "10u")?;
        }
    }
    Ok(())
}

#[test]
fn nonlinear_floating_capacitor_rejects_undetermined_common_mode() -> Result<()> {
    // The driven capacitor needs a differentiated solve. Neither the
    // diode nor the floating capacitor determines the common mode of x,y.
    let c = parse_netlist("V1 a 0 PWL(0 0 1u 1)\nC1 a 0 10p\nC0 x y 1n\nD1 x y dm\n.model dm D")?;
    for threads in [1, 4] {
        c.set_osdi_workers(threads);
        let e = c
            .solve_consistent_ic_at_jump(0., &c.initial(), &linear::Backend::Auto)
            .unwrap_err();
        assert!(e.to_string().contains("underdetermined jump state"), "{e}");
    }
    Ok(())
}

#[test]
fn pulse_corner_preserves_loaded_ccvs_current() -> Result<()> {
    check_transient_methods(
        "Loaded CCVS
V1 d 0 PULSE(0 1 1u .1u .2u 2u 5u)
H1 e 0 V1 50
RE e 0 1k
C1 d b 100p
R1 b 0 1k
.tran 50n 10u",
        |sim| {
            sim.advance(3.2e-6)?;
            // One RC time constant into the 5 V/us falling ramp.
            let v = sim.voltage(sim.circuit.node("e").unwrap());
            check_output(sim, v, 0.025 * (1. - (-1_f64).exp()), 5e-5, 5e-4);
            Ok(())
        },
    )
}

#[test]
fn power_diode_blocking_clamp_releases_to_divider() -> Result<()> {
    for (diode, rs) in [("D1 sw in dm", 0.02), ("R1 sw j 0.02\nD1 j in dm", 0.)] {
        check_transient_methods(
            &format!(
                "Switched divider
Vin in 0 5
Vg g 0 pulse(5 0 1.3n 10n 10n 455n 1u)
Rup in sw 1meg
S1 sw 0 g 0 sm
.model sm sw(ron=0.05 roff=1meg vt=2.23 vh=0)
{diode}
.model dm d(is=1e-14 rs={rs})
.tran 5n 1u"
            ),
            |sim| {
                let sw = sim.circuit.node("sw").unwrap();
                assert!(sim.voltage(sw) < 1e-6);
                sim.advance(300e-9)?;
                let v = sim.voltage(sw);
                // The intrinsic GMIN and reverse leakage raise the midpoint by 1.255 uV.
                assert!((v - 2.500001255).abs() < 1e-8, "{v}");
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn power_diode_switch_with_only_diffusion_charge() -> Result<()> {
    for ron in [1., 0.001] {
        check_transient_methods(
            &format!(
                "Switched reverse-biased diode
V1 in 0 5
Vc c 0 PULSE(0 1 1u 10n 10n 5u 100u)
.model sm SW(VT=0.5 VH=0.1 RON={ron} ROFF=1meg)
S1 in a c 0 sm
R1 a 0 100
D1 0 a dm
.model dm D(TT=1n)
.tran 50n 12u"
            ),
            |sim| {
                let a = sim.circuit.node("a").unwrap();
                sim.advance(3e-6)?;
                let v = sim.voltage(a);
                assert!((v - 500. / (100. + ron)).abs() < 1e-9, "{v}");
                sim.advance(10e-6)?;
                assert!((sim.voltage(a) - 500. / 1_000_100.).abs() < 1e-9);
                Ok(())
            },
        )?;
    }
    Ok(())
}

#[test]
fn power_diode_synchronous_buck_crosses_dead_time() -> Result<()> {
    check_transient_methods(
        "Synchronous buck with body diodes
Vin in 0 12
Vh gh 0 pulse(0 5 20n 5n 5n 400n 1u)
Vl gl 0 pulse(5 0 0 5n 5n 450n 1u)
Sh in sw gh 0 sm
Sl sw 0 gl 0 sm
.model sm sw(ron=0.02 roff=1meg vt=2.5 vh=0.1)
Dh sw in db
Dl 0 sw db
.model db d(is=1e-12 rs=0.02)
L1 sw out 4.7u
C1 out 0 10u
RL out 0 5
.tran 5n 20u",
        |sim| {
            let out = sim.circuit.node("out").unwrap();
            sim.advance(19.9e-6)?;
            check_output(sim, sim.voltage(out), 8.42816, 0.00005, 0.005);
            Ok(())
        },
    )
}

// Integrate each dense quadratic exactly over the measurement window.
fn average_output(sim: &mut Simulator, start: f64, stop: f64) -> Result<f64> {
    let out = sim.circuit.node("out").unwrap();
    sim.advance(start)?;
    let mut area = 0.;
    while sim.time < stop {
        let step = sim.step(stop)?.0;
        let v = |u| step.node_at(out, u);
        area += (step.end - step.start) * (v(0.) + 4. * v(0.5) + v(1.)) / 6.;
    }
    Ok(area / (stop - start))
}

#[test]
fn power_diode_half_wave_rectifier_repeats_turnoff() -> Result<()> {
    check_transient_methods(
        "Half-wave rectifier with source inductance
Vin in 0 SIN(0 12 50k)
L1 in a 1u
D1 a out dm
C1 out 0 10u
R1 out 0 20
.model dm d(is=1e-9 rs=0.05)
.tran 50n 100u",
        |sim| {
            let average = average_output(sim, 80e-6, 100e-6)?;
            check_output(sim, average, 10.5539, 0.002, 0.04);
            Ok(())
        },
    )
}

#[test]
fn power_diode_boost_preserves_charge_at_the_switch_node() -> Result<()> {
    check_transient_methods(
        "Boost converter with switch and junction capacitance
Vin in 0 12
L1 in sw 8.4u
S1 sw 0 g 0 sm
.model sm sw vt=2.5 vh=0.5 ron=0.14 roff=1g
.model dm d is=1e-9 n=1 rs=10m cjo=50p tt=5n
Vg g 0 PULSE(0 5 0 5n 5n 0.889u 1.497u)
D1 sw out dm
Csw sw 0 100p
Co out 0 3u
RL out 0 20
.tran 20n 60u",
        |sim| {
            let average = average_output(sim, 0., 60e-6)?;
            // ngspice-47 with a 2 ns ceiling. Allow for the coarser
            // 20 ns ceiling and backward Euler's first-order error.
            check_output(sim, average, 28.612, 0.03, 0.06);
            Ok(())
        },
    )
}

#[test]
fn power_diode_buck_recovers_diffusion_charge() -> Result<()> {
    check_transient_methods(
        "Buck converter with diffusion charge
Vin in 0 5
Vg g 0 PULSE(0 1 0 10n 10n 0.5u 1u)
.model sw SW(VT=0.5 VH=0.1 RON=0.1 ROFF=1meg)
S1 in sw g 0 sw
D1 0 sw dm
.model dm D(IS=1e-12 RS=20m TT=5n)
L1 sw out 10u
C1 out 0 10u
RL out 0 5
.tran 20n 40u",
        |sim| {
            let average = average_output(sim, 30e-6, 40e-6)?;
            check_output(sim, average, 3.46189, 0.0005, 0.005);
            Ok(())
        },
    )
}

// Sample FIND ... AT on the dense step without forcing the solver to
// land there. Compare every accepted endpoint, including private RS nodes.
fn diode_trap_sample(src: &str, p: &str, n: &str, at: f64) -> Result<f64> {
    let deck = parse_spice_str(src, None)?;
    let stop = deck.tran.unwrap().1;
    let mut serial = simulator(&deck, 1)?;
    let mut parallel = simulator(&deck, 4)?;
    let [p, n] = [p, n].map(|name| serial.circuit.node(name).unwrap());
    let mut value = f64::NAN;
    while serial.time < stop {
        assert!(serial.stats.accepted < 80_000, "stalled at {}", serial.time);
        let a = serial.step(stop)?.0;
        let b = parallel.step(stop)?.0;
        assert_eq!(a.end.to_bits(), b.end.to_bits());
        assert!(
            a.last
                .iter()
                .map(|x| x.to_bits())
                .eq(b.last.iter().map(|x| x.to_bits())),
            "state at {}",
            a.end
        );
        if a.start < at && at <= a.end {
            let sample = |s: &DenseStep| {
                let u = (at - s.start) / (s.end - s.start);
                s.node_at(p, u) - s.node_at(n, u)
            };
            value = sample(&a);
            assert_eq!(value.to_bits(), sample(&b).to_bits());
        }
    }
    assert_eq!(serial.trajectory_hash, parallel.trajectory_hash);
    Ok(value)
}

#[test]
fn diode_trap_reverse_clamp_on_ideal_supply_preserves_output() -> Result<()> {
    let src = "PMOS stage on an ideal supply, with a reverse-biased diode across the supply
vin vin 0 3.3
iload out 0 PULSE(1m 50m 5u 0.1u 0.1u 5u 20u)
rb 0 gp 75
mp out gp vin vin pp w=5400u l=0.35u
cout out esr 1u
resr esr 0 20m
.model pp pmos level=1 cgso=0.3n cgdo=0.3n
d1 0 vin dd
.model dd d tt=2n
.tran 50n 15u
.end";
    let vend = |deck: &str| diode_trap_sample(deck, "out", "0", 15e-6);
    let v = vend(src)?;
    let control = vend(&src.replace("d1 0 vin dd\n", ""))?;
    assert!((v - control).abs() < 1e-7, "{v} vs {control}");
    // TR-BDF2 at a 0.5 ns maximum step.
    assert!((v - 3.29864126).abs() < 1e-6, "{v}");
    Ok(())
}

#[test]
fn diode_trap_half_wave_with_series_resistance() -> Result<()> {
    let src = "half-wave rectifier with two diodes in the current path
V1 s 0 SIN(0 325 50)
Rs s a 10
D1 a p dm
C1 p m 100u
RL p m 470
D4 m 0 dm
.model dm D(IS=1e-9 N=1.8 RS=0.1 CJO=25p TT=3u)
.tran 20u 60m
.end";
    let v = diode_trap_sample(src, "p", "0", 55e-3)?;
    // The identical diodes carry equal currents. Solving for one junction
    // and the load voltage with BDF2 at 31.25 ns gives -36.961392 V.
    // ngspice-47 with a 0.5 us maximum step gives -36.9616 V.
    assert!((v + 36.961392).abs() < 0.001, "{v}");
    Ok(())
}

#[test]
fn diode_trap_bridge_with_foundry_junctions() -> Result<()> {
    let src = "bridge rectifier, 1N4001 data
Vs s 0 SIN(0 9 50)
Rs s a 0.566
D1 a o D1N4001
D2 0 o D1N4001
D3 n a D1N4001
D4 n 0 D1N4001
C1 o n 0.00056
RL o n 150
Rg n 0 1meg
.model D1N4001 D(IS=14.11n N=1.984 RS=33.89m IKF=94.81 XTI=3 EG=1.11 CJO=25.89p M=0.44 VJ=0.3245 FC=0.5 BV=75 IBV=10u TT=5.7u)
.tran 8e-05 0.08
.end";
    let v = diode_trap_sample(src, "o", "n", 0.07992)?;
    // ngspice-47 at both 1 us and 0.5 us maximum steps.
    assert!((v - 6.89626).abs() < 0.0005, "{v}");
    Ok(())
}

#[test]
fn diode_clamp_trap_is_independent_of_the_dc_return() -> Result<()> {
    let run = |rail, workers| -> Result<_> {
        let deck = parse_spice_str(
            &format!(
                "Flyback RCD clamp
.model sw sw vt=2.5 vh=0.1 ron=0.2 roff=10meg
.model df d is=1e-10 n=1.3 rs=30m cjo=50p
VIN in 0 100
VG g 0 PULSE(0 5 0 20n 20n 3u 10u)
L1 in p 500u
S1 p 0 g 0 sw
D1 p cl df
CC cl {rail} 10n
RC cl in 47k
.tran 20n 20u"
            ),
            None,
        )?;
        let mut sim = simulator(&deck, workers)?;
        let cl = sim.circuit.node("cl").unwrap();
        sim.advance(20e-6)?;
        let v = sim.voltage(cl);
        assert!((v - 285.85).abs() < 0.2, "{rail}: {v}");
        Ok((sim.trajectory_hash, v.to_bits()))
    };
    let rail = run("in", 1)?;
    assert_eq!(rail, run("in", 4)?);
    let ground = run("0", 1)?;
    assert_eq!(ground, run("0", 4)?);
    assert!((f64::from_bits(rail.1) - f64::from_bits(ground.1)).abs() < 0.1);
    Ok(())
}

#[test]
fn diode_gear_tracks_the_pulse_with_a_biased_coupling_capacitor() -> Result<()> {
    // TT * GMIN gives the junction a tiny linear diagonal. The rounding
    // of the gate's coupling capacitor still reaches the drive terminal.
    for (bias, tt) in [(0, "0"), (48, "0"), (400, "0"), (48, "1p")] {
        let deck = parse_spice_str(
            &format!(
                "Capacitively coupled gate
.model dq d is=1e-14 cjo=5p tt={tt}
VIN b 0 PULSE(0 10 100n 10n 10n 900n 2u)
D1 b g dq
RPD g 0 10k
CGD g d 0.3n
VBUS bus 0 {bias}
RL bus d1 1
LD d1 d 10n
.options method=gear
.tran 5n 0.3u"
            ),
            None,
        )?;
        let run = |workers| -> Result<_> {
            let mut sim = simulator(&deck, workers)?;
            let g = sim.circuit.node("g").unwrap();
            let mut v = f64::NAN;
            while sim.time < 300e-9 {
                let s = sim.step(300e-9)?.0;
                if s.start < 250e-9 && s.end >= 250e-9 {
                    v = s.node_at(g, (250e-9 - s.start) / (s.end - s.start));
                }
            }
            // TR-BDF2 at a 50 ps maximum step gives 10.053 V.
            assert!((v - 10.053).abs() < 0.02, "{bias} V, TT={tt}: {v}");
            Ok((sim.trajectory_hash, v.to_bits()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn diode_trap_skips_roundoff_steps_at_sine_peaks() -> Result<()> {
    for (load, cap, expected) in [
        ("D1 a 0 dm", "10n", 18.2544e-3),
        ("D1 a 0 dm", "100p", 6.1149e-3),
        ("Rl a 0 1k\nD1 x 0 dm\nR9 x 0 1k", "10n", 18.8683e-3),
    ] {
        let deck = parse_spice_str(
            &format!(
                "AC coupled sine
V1 in 0 SIN(0 0.01 1meg)
R1 in s 50
C1 s a {cap}
Vb vb 0 0.8
Rb vb a 5k
{load}
.model dm d is=1e-14
.tran 1n 10u"
            ),
            None,
        )?;
        let run = |workers| -> Result<_> {
            let mut sim = simulator(&deck, workers)?;
            let a = sim.circuit.node("a").unwrap();
            let (mut lo, mut hi) = (f64::INFINITY, f64::NEG_INFINITY);
            let mut first_peak = false;
            while sim.time < 10e-6 {
                let s = sim.step(10e-6)?.0;
                assert!(s.end - s.start > 1e-15, "tiny step at {}", s.end);
                first_peak |= s.end == 250e-9;
                if s.end >= 8e-6 {
                    lo = lo.min(s.last[a.0]);
                    hi = hi.max(s.last[a.0]);
                }
            }
            assert!(first_peak);
            let pp = hi - lo;
            assert!((pp - expected).abs() < 1e-6, "{pp}");
            Ok((sim.trajectory_hash, pp.to_bits()))
        };
        assert_eq!(run(1)?, run(4)?);
    }
    Ok(())
}

#[test]
fn reverse_recovery_does_not_publish_alternating_peaks() -> Result<()> {
    let deck = parse_spice_str(
        "clipper
V1 in 0 PULSE(1 -1 1u 10n 10n 5u 10u)
D1 in out dmod
R1 out 0 1k
.model dmod D(is=1.7p tt=2u)
.tran 10n 5u",
        None,
    )?;
    let run = |workers| -> Result<_> {
        let mut sim = simulator(&deck, workers)?;
        let n = sim.circuit.node("out").unwrap();
        let mut peak = f64::NEG_INFINITY;
        let mut trough = 0_f64;
        while sim.time < 5e-6 {
            let s = sim.step(5e-6)?.0;
            // Include the interior extremum used by dense MAX measurements.
            let q = Quadratic::through(s.first[n.0], s.stage[n.0], s.last[n.0], s.middle);
            let vertex = -q.b / (2. * q.a);
            for u in [s.middle, 1., vertex] {
                if !(0. ..=1.).contains(&u) {
                    continue;
                }
                let v = s.node_at(n, u);
                peak = peak.max(v);
                trough = trough.min(v);
                if s.time_at(u) > 1.01e-6 {
                    assert!(v < 1e-5, "spurious peak at {} was {v}", s.time_at(u));
                }
                if s.time_at(u) > 2e-6 {
                    assert!(
                        v.abs() < 1e-5,
                        "reverse leakage at {} was {v}",
                        s.time_at(u)
                    );
                }
            }
        }
        // Forward DC drop from the diode equation, followed by a real
        // negative excursion while the stored diffusion charge drains.
        assert!((peak - 0.496).abs() < 1e-3, "peak={peak}");
        assert!(trough < -1.4);
        Ok((sim.trajectory_hash, peak.to_bits()))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn tank_lte_uses_individual_capacitor_voltages() -> Result<()> {
    // With fixed rails both axes obey C=2 nF and omega=gm/C=1 Mrad/s.
    // Changing the DC offset of one plate cannot change the phase.
    let run = |rail, workers| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let x = b.node("x");
        let y = b.node("y");
        let supply = b.node("supply");
        b.voltage(supply, GROUND, Source::Dc(rail));
        b.ic(supply, rail);
        b.ic(x, 0.32);
        for node in [x, y] {
            b.capacitor(node, GROUND, 1e-9);
            b.capacitor(node, supply, 1e-9);
        }
        b.vccs(x, GROUND, y, GROUND, 2e-3);
        b.vccs(GROUND, y, x, GROUND, 2e-3);
        let config = Config {
            method: Method::SpiceTrap,
            initial_step: 1e-10,
            max_step: 1e-6,
            osdi_workers: workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
        sim.advance(101.1e-6)?;
        Ok((
            sim.trajectory_hash,
            sim.voltage(x).to_bits(),
            sim.voltage(y).to_bits(),
        ))
    };
    let grounded = run(0., 1)?;
    let biased = run(3.3, 1)?;
    assert_eq!(grounded, run(0., 20)?);
    assert_eq!(biased, run(3.3, 20)?);
    let x = f64::from_bits(biased.1);
    assert!((0.31..=0.321).contains(&x), "{x}");
    assert!((x - f64::from_bits(grounded.1)).abs() < 1e-8);
    assert!((f64::from_bits(biased.2) - f64::from_bits(grounded.2)).abs() < 1e-8);
    Ok(())
}

#[test]
fn floating_kcl_preserves_lattice_ac_pattern() -> Result<()> {
    let deck = parse_spice_str(
        "lattice
.temp 16.85
R1 in a 10
L1 a out 10n
R2 0 b 10
L2 b ret 10n
R3 in ret 250
C3 in ret 4p
R4 0 out 250
C4 0 out 4p",
        None,
    )?;
    let mut b = unsafe { deck.circuit_builder()? };
    let [input, out, ret] = ["in", "out", "ret"].map(|name| b.node(name));
    b.rf_port(input, GROUND, 50., 0.)?;
    b.rf_port(out, ret, 50., 0.)?;
    let c = b.build()?;
    // The lattice reference uses canonical row order. Extra structural
    // zeros in the KCL row still change these bits.
    for workers in [1, 20] {
        let p = c.port_sweep_with_workers(&[1e6], workers, &linear::Backend::Auto)?;
        assert_eq!(
            p[0].s[0][0],
            Complex64::new(-2.220446049250313e-16, -1.2266347333466993e-19)
        );
        assert_eq!(
            p[0].s[1][0],
            Complex64::new(0.6666648389641521, -0.0017453273380287316)
        );
    }
    Ok(())
}
