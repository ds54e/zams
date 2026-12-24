use super::{clock_noise_load, colored_resistor, native_fixture, H, R};
use std::sync::{Arc, Mutex};
use zams_solve::*;

const METHODS: [Method; 5] = [
    Method::BackwardEuler,
    Method::Trapezoidal,
    Method::TrBdf2,
    Method::Gear2,
    Method::SpiceTrap,
];

fn clock(method: Method, h: f64) -> Config {
    Config {
        method,
        noise_fmax: Some(0.5 / H),
        white_noise_seed: Some(173),
        initial_step: h,
        max_step: h,
        adaptive: false,
        ..Config::default()
    }
}

#[test]
fn monte_carlo_resistor_noise_is_keyed_by_trial() -> Result<()> {
    const N: usize = 4096;
    let mut b = CircuitBuilder::new();
    let v = b.node("out");
    b.resistor(v, GROUND, 1000.);
    let c = b.build()?;
    let base = Config {
        white_noise_seed: Some(0),
        noise_fmax: Some(500e6),
        ..clock(Method::SpiceTrap, 1e-9)
    };
    assert_eq!(base.clone().for_noise_trial(0).white_noise_seed, Some(0));
    assert_eq!(Config::default().for_noise_trial(1).white_noise_seed, None);
    let run = |workers: usize| -> Result<Vec<f64>> {
        let mut samples = vec![0.; N];
        std::thread::scope(|scope| -> Result<()> {
            let mut handles = vec![];
            let size = N.div_ceil(workers);
            for (batch, chunk) in samples.chunks_mut(size).enumerate() {
                let circuit = c.worker_clone()?;
                let config = base.clone();
                handles.push(scope.spawn(move || -> Result<()> {
                    for (i, sample) in chunk.iter_mut().enumerate() {
                        let cfg = config.clone().for_noise_trial((batch * size + i) as u64);
                        let mut sim = Simulator::new(circuit.clone(), cfg, vec![], true)?;
                        sim.advance(1e-9)?;
                        *sample = sim.voltage(v);
                    }
                    Ok(())
                }));
            }
            for handle in handles {
                handle.join().unwrap()?;
            }
            Ok(())
        })?;
        Ok(samples)
    };
    let samples = run(1)?;
    for (a, b) in samples.iter().zip(run(20)?) {
        assert_eq!(a.to_bits(), b.to_bits());
    }
    let mean = samples.iter().sum::<f64>() / N as f64;
    let variance = samples.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / N as f64;
    let expected = 4. * 1.380649e-23 * 300.15 * 1000. * 500e6;
    assert!(
        (variance / expected - 1.).abs() < 0.1,
        "σ = {} V",
        variance.sqrt()
    );
    Ok(())
}

// Capacitor driven only by white noise. sqrt(S) = (1+|v|)/sqrt(fmax).
// Every stage in a cell must follow the same straight line. Recording the
// bias also distinguishes a refreeze at a jump from a redraw at a retry.
struct BiasNoise {
    v: Node,
    samples: Arc<Mutex<Vec<f64>>>,
}
impl DeviceEval for BiasNoise {
    fn noise_capability(&self) -> NoiseCapability {
        NoiseCapability::WhiteOnly
    }
    fn nodes(&self) -> &[Node] {
        std::slice::from_ref(&self.v)
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        Some(u64::from_le_bytes(*b"bias-psd"))
    }
    fn evaluate(&self, _: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.clear(1);
        Default::default()
    }
    fn white_noise_sources(&self, bias: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        self.samples.lock().unwrap().push(bias[0]);
        Ok(vec![(
            self.v,
            GROUND,
            2. * H * (1. + bias[0].abs()).powi(2),
        )])
    }
}

fn cap(config: Config, samples: &Arc<Mutex<Vec<f64>>>) -> Result<(Simulator, Node)> {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.capacitor(v, GROUND, H);
    b.device(Box::new(BiasNoise {
        v,
        samples: samples.clone(),
    }));
    Ok((Simulator::new(b.build()?, config, vec![], false)?, v))
}

fn close(actual: f64, expected: f64) {
    assert!(
        (actual - expected).abs() <= 2e-12 * expected.abs().max(1.),
        "got {actual:e}, expected {expected:e}"
    );
}

#[test]
fn stages_follow_one_frozen_current_and_restart_at_cell_boundaries() -> Result<()> {
    let samples = Arc::new(Mutex::new(vec![]));
    let (mut reference, v) = cap(clock(Method::BackwardEuler, H), &samples)?;
    let mut edges = vec![0.];
    for m in 1..=7 {
        reference.advance(m as f64 * H)?;
        edges.push(reference.voltage(v));
    }
    assert_ne!(edges[1], 0.);
    for method in METHODS {
        samples.lock().unwrap().clear();
        let mut cfg = clock(method, 1.9 * H);
        cfg.adaptive = true;
        let (mut sim, v) = cap(cfg, &samples)?;
        for m in 0..7 {
            let start = m as f64 * H;
            // Unequal substeps exercise the variable Gear coefficient and
            // force an interior endpoint that a fresh PSD sample would change.
            for limit in [start + 0.23 * H, start + 0.51 * H, start + 1.7 * H] {
                while sim.time < limit.min(start + H) {
                    let (s, _) = sim.step(limit)?;
                    assert!(s.end <= limit.min(start + H));
                    for (u, state) in [(s.middle, &s.stage[..]), (1., &s.last[..])] {
                        let fraction = (s.time_at(u) - start) / H;
                        close(state[v.0], edges[m] + fraction * (edges[m + 1] - edges[m]));
                    }
                    if matches!(method, Method::SpiceTrap | Method::Gear2) {
                        assert_eq!(
                            s.method,
                            if s.start == start {
                                Method::BackwardEuler
                            } else {
                                method
                            }
                        );
                    }
                }
            }
        }
        let biases = samples.lock().unwrap();
        assert_eq!(biases.len(), 7);
        for (&bias, &expected) in biases.iter().zip(&edges) {
            close(bias, expected);
        }
    }
    Ok(())
}

#[test]
fn zero_time_jump_refreezes_the_same_cell_innovation() -> Result<()> {
    let samples = Arc::new(Mutex::new(vec![]));
    let (mut sim, v) = cap(clock(Method::Gear2, H), &samples)?;
    sim.advance(H / 4.)?;
    let first = sim.voltage(v);
    // Preserve a new charge at the same physical time.
    let seed = JumpSeed {
        x_minus: vec![2.].into(),
        q_minus: vec![2. * H].into(),
    };
    sim.jump_from(&seed)?;
    assert_eq!(samples.lock().unwrap().as_slice(), &[0., 2.]);
    sim.advance(H / 2.)?;
    close(sim.voltage(v) - 2., 3. * first);
    Ok(())
}

#[test]
fn mid_cell_algebraic_jump_uses_the_held_current_for_the_new_bias() -> Result<()> {
    let samples = Arc::new(Mutex::new(Vec::new()));
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.resistor(v, GROUND, 1.);
    b.device(Box::new(BiasNoise {
        v,
        samples: samples.clone(),
    }));
    let mut sim = Simulator::new(b.build()?, clock(Method::TrBdf2, H), vec![], true)?;
    sim.advance(H / 4.)?;
    let before = sim.voltage(v);
    assert_ne!(before, 0.);
    sim.jump()?;
    assert_eq!(samples.lock().unwrap().as_slice(), &[0., before]);
    let after = sim.voltage(v);
    assert_ne!(before, after);
    let checkpoint = sim.checkpoint(&[])?;
    for _ in 0..2 {
        sim.advance(H / 2.)?;
        close(sim.voltage(v), after);
        sim.resume(&checkpoint)?;
    }
    assert_eq!(samples.lock().unwrap().len(), 2);
    Ok(())
}

#[test]
fn algebraic_rc_current_is_consistent_on_both_sides_of_each_edge() -> Result<()> {
    // The clamped capacitor voltage cannot change. Its ideal supply must
    // carry the full current, including at the left limit of each TR stage.
    let mut reference = Vec::new();
    for method in METHODS {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        b.resistor(v, GROUND, R);
        b.capacitor(v, GROUND, H);
        let source = b.voltage(v, GROUND, Source::Dc(0.));
        let mut cfg = clock(method, H / 2.);
        cfg.adaptive = true;
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        for cell in 0..6 {
            let end = (cell + 1) as f64 * H;
            while sim.time < end {
                let (s, _) = sim.step(end)?;
                if reference.len() == cell {
                    assert_ne!(s.last[source.0], 0.);
                    reference.push(s.last[source.0]);
                }
                let expected = reference[cell];
                for x in [&s.first[..], &s.stage[..], &s.last[..]] {
                    close(x[source.0] / expected, 1.);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn absolute_grid_budget_checked_before_the_first_step() -> Result<()> {
    let samples = Arc::new(Mutex::new(vec![]));
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        let mut cfg = clock(Method::Gear2, H);
        cfg.noise_fmax = Some(bad);
        assert!(cap(cfg, &samples).is_err());
    }
    let (mut sim, _) = cap(clock(Method::Gear2, 2. * H), &samples)?;
    assert!(sim
        .advance((1e7 * H).next_up())
        .unwrap_err()
        .to_string()
        .contains("1e7"));
    assert_eq!(sim.stats.accepted, 0);
    assert!(samples.lock().unwrap().is_empty());
    assert_eq!(sim.step(1e7 * H)?.0.end, H);
    // Multiplication by a non-dyadic cell width can round down, so simply
    // flooring time/delta sometimes repeats or skips a boundary.
    sim.config.noise_fmax = Some(0.5 / (0.73 * H));
    let delta = 0.5 / sim.config.noise_fmax.unwrap();
    for m in 2..100 {
        let target = m as f64 * delta;
        assert_eq!(sim.step(target + delta)?.0.end.to_bits(), target.to_bits());
    }
    Ok(())
}

#[test]
fn colored_osdi_rejected_before_any_cell_trial() -> Result<()> {
    let mut b = colored_resistor()?;
    let v = b.node("v");
    b.add_osdi_instance(
        "resistor",
        &[("resistance".into(), 2.)],
        &[],
        &[],
        &[v, GROUND],
        27.,
    )?;
    let c = b.build()?;
    for method in METHODS {
        let mut config = clock(method, H);
        config.white_noise_seed = None;
        let mut sim = Simulator::new(c.worker_clone()?, config, vec![], true)?;
        sim.config.white_noise_seed = Some(173);
        let e = sim.advance(H).unwrap_err().to_string();
        assert!(e.contains("1/f"), "{e}");
        assert_eq!(
            (sim.time, sim.stats.accepted, sim.stats.rejected),
            (0., 0, 0)
        );
    }
    Ok(())
}

#[test]
fn mid_cell_portable_restart_across_one_and_twenty_workers_is_bit_exact() -> Result<()> {
    let (circuit, v) = clock_noise_load(1.5)?;
    for method in METHODS {
        let cfg = clock(method, H / 4.);
        let mut cold = Simulator::new(circuit.worker_clone()?, cfg.clone(), vec![], false)?;
        cold.advance(0.25 * H)?;
        let cp = cold.checkpoint(&[])?;
        let mut disk = Vec::new();
        cold.save_analog(&mut disk)?;
        let trace = |sim: &mut Simulator| -> Result<Vec<_>> {
            let mut out = Vec::new();
            while sim.time < 3. * H {
                let (s, _) = sim.step(3. * H)?;
                out.push((
                    s.end.to_bits(),
                    s.stage[v.0].to_bits(),
                    s.last[v.0].to_bits(),
                    sim.trajectory_hash,
                ));
            }
            Ok(out)
        };
        let expected = trace(&mut cold)?;
        for workers in [1, 20] {
            let mut sim = Simulator::new(
                circuit.worker_clone()?,
                Config {
                    osdi_workers: workers,
                    ..cfg.clone()
                },
                vec![],
                false,
            )?;
            sim.resume(&cp)?;
            assert_eq!(trace(&mut sim)?, expected, "{method:?} at {workers}T");
            if workers == 1 {
                sim.restart_analog(&disk[..])?;
                assert_eq!(trace(&mut sim)?, expected);
            }
            sim.config.noise_fmax = Some(1. / H);
            assert!(sim.resume(&cp).is_err());
        }
    }
    Ok(())
}

#[test]
fn rc_cell_edge_variance_matches_analytic_kt_over_c() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    let tau = 2. * H;
    let cap = tau / R;
    b.capacitor(v, GROUND, cap);
    b.resistor(v, GROUND, R);
    let circuit = b.build()?;
    // v[m+1] = a*v[m] + R*(1-a)*i[m], a = exp(-delta/tau).
    // The exact stationary variance approaches kT/C for delta << tau.
    let kt_over_c = 1.380649e-23 * 300.15 / cap;
    let exact = 2. * tau / H * (H / (2. * tau)).tanh();
    for method in METHODS {
        let mut sim = Simulator::new(
            circuit.worker_clone()?,
            clock(method, H / 16.),
            vec![],
            true,
        )?;
        let (mut sum, mut square) = (0., 0.);
        const N: usize = 65536;
        for m in 1..=N + 64 {
            sim.advance(m as f64 * H)?;
            if m > 64 {
                let v = sim.voltage(v);
                sum += v;
                square += v * v;
            }
        }
        let variance = square / N as f64 - (sum / N as f64).powi(2);
        let ratio = variance / kt_over_c;
        println!("{method:?} RC variance/(kT/C) {ratio:.6}, analytic cell-edge ratio {exact:.6}");
        assert!((ratio / exact - 1.).abs() < 0.025);
    }
    Ok(())
}

#[test]
fn dyadic_wiener_spice_trap_kt_over_c_and_10x_step_cuts() -> Result<()> {
    // Both meshes land exactly on the same binary64 observation times.
    // A common seed partitions each coarse Wiener increment into ten pieces.
    const DT: f64 = 10. * H;
    const CAP: f64 = 4. * DT / R;
    const N: usize = 131072;
    const WARMUP: usize = 128;
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.resistor(v, GROUND, R);
    b.capacitor(v, GROUND, CAP);
    let circuit = b.build()?;
    let variance = |cuts: usize| -> Result<f64> {
        let step = DT / cuts as f64;
        let cfg = Config {
            method: Method::SpiceTrap,
            white_noise_seed: Some(5461),
            noise_fmax: None,
            initial_step: step,
            max_step: step,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
        let (mut sum, mut squares) = (0., 0.);
        for i in 1..=WARMUP + N {
            sim.advance(i as f64 * DT)?;
            if i > WARMUP {
                let x = sim.voltage(v);
                sum += x;
                squares += x * x;
            }
        }
        assert_eq!(sim.stats.accepted, ((WARMUP + N) * cuts) as u64);
        let power = squares / N as f64 - (sum / N as f64).powi(2);
        let ratio = power / (1.380649e-23 * 300.15 / CAP);
        println!("{cuts} steps per sample, variance/(kT/C) = {ratio:.7}");
        assert!(
            (ratio - 1.).abs() <= 0.02,
            "{cuts} steps, kT/C ratio {ratio}"
        );
        Ok(power)
    };
    let coarse = variance(1)?;
    let fine = variance(10)?;
    let db = 10. * (fine / coarse).log10();
    assert!(
        db.abs() < 0.1,
        "10× step cuts changed RC noise power by {db} dB"
    );
    Ok(())
}

#[test]
fn held_resistor_current_has_sinc_squared_spectrum_and_parseval_power() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.resistor(v, GROUND, R);
    const SUB: usize = 8;
    const N: usize = 64;
    const BLOCKS: usize = 2048;
    let dt = H / SUB as f64;
    let mut sim = Simulator::new(b.build()?, clock(Method::BackwardEuler, dt), vec![], true)?;
    let phases: Vec<Vec<_>> = (0..=N / 2)
        .map(|k| {
            (0..N)
                .map(|j| (std::f64::consts::TAU * (j * k) as f64 / N as f64).sin_cos())
                .collect()
        })
        .collect();
    let mut bins = [0.; N / 2 + 1];
    let mut squares = 0.;
    for _ in 0..BLOCKS {
        let mut block = [0.; N];
        for i in &mut block {
            sim.step(sim.time + dt)?;
            *i = sim.voltage(v) / R;
            squares += i.powi(2);
        }
        for (k, phase) in phases.iter().enumerate() {
            let (mut re, mut im) = (0., 0.);
            for (i, (sin, cos)) in block.iter().zip(phase) {
                re += i * cos;
                im += i * sin;
            }
            bins[k] += re * re + im * im;
        }
    }
    // Parseval weights double only the interior real-FFT bins.
    let integral =
        (bins[0] + bins[N / 2] + 2. * bins[1..N / 2].iter().sum::<f64>()) / (BLOCKS * N * N) as f64;
    let power = squares / (N * BLOCKS) as f64;
    let density = 4. * 1.380649e-23 * 300.15 / R;
    println!(
        "Parseval/time power {:.12}, power/(S*fmax) {:.6}",
        integral / power,
        power / (density * 0.5 / H)
    );
    assert!((integral / power - 1.).abs() < 1e-12);
    assert!((power / (density * 0.5 / H) - 1.).abs() < 0.03);
    let sinc = |x: f64| x.sin() / x;
    for (k, bin) in bins.iter().enumerate().take(N / 2).skip(1) {
        let f = k as f64 / (N as f64 * dt);
        // Each actual substep sample holds for dt. Its rectangular aperture
        // converts the discrete periodogram to the continuous-time spectrum.
        let measured =
            2. * dt * bin / (N * BLOCKS) as f64 * sinc(std::f64::consts::PI * f * dt).powi(2);
        let expected = density * sinc(std::f64::consts::PI * f * H).powi(2);
        if k % (N / SUB) == 0 {
            assert!(
                measured < 1e-25 * density,
                "missing spectral null at bin {k}"
            );
        } else {
            assert!(
                (measured / expected - 1.).abs() < 0.08,
                "bin {k}: {}",
                measured / expected
            );
        }
    }
    Ok(())
}

#[test]
fn disabled_clock_matches_pre_clock_trajectories_bit_for_bit() -> Result<()> {
    // Pre-clock reference (7684ef173ab7), with the same Wiener bridge as the solver.
    let cases = [
        (
            Method::BackwardEuler,
            None,
            0x3a0a74ed6bec7bb4,
            0x3f1a472fadb4b9f1,
        ),
        (
            Method::Trapezoidal,
            None,
            0x9d55c04d4846a4b8,
            0x3eec307d49286035,
        ),
        (Method::TrBdf2, None, 0xddbe3fcc6c39c72f, 0x3eef4096fb387771),
        (Method::Gear2, None, 0x603f7137cabb509d, 0x3ec98f4bac46d7c1),
        (
            Method::SpiceTrap,
            None,
            0xbe5cc467810b3961,
            0x3eef525251494e77,
        ),
        // Replaying the pre-clock solver with the exact i128 dyadic Wiener
        // bridge (2^-96 √s, 8995d5cf) intentionally shifts the float Wiener
        // endpoint (0xbee4c18cee20715e) by 4 ULP. Require 0 ULP against that replay.
        (
            Method::SpiceTrap,
            Some(173),
            0xe93f102d803c3dc1,
            0xbee4c18cee207162,
        ),
    ];
    for (method, seed, hash, voltage) in cases {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        b.resistor(v, GROUND, R);
        b.capacitor(v, GROUND, H / 512.);
        b.ic(v, 0.25);
        let cfg = Config {
            method,
            white_noise_seed: seed,
            noise_fmax: None,
            adaptive: false,
            initial_step: H,
            max_step: H,
            ..Default::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg.clone(), vec![], false)?;
        sim.advance(19.25 * H)?;
        if cfg!(target_os = "linux") || seed.is_none() {
            assert_eq!(
                (sim.trajectory_hash, sim.voltage(v).to_bits()),
                (hash, voltage)
            );
        } else {
            // Host libm (e.g. Windows MSVC ln/cos in Box-Muller) can differ by
            // 1 ULP on seeded Gaussian draws while remaining 0-ULP repeatable.
            assert!(
                sim.voltage(v).to_bits().abs_diff(voltage) <= 2,
                "seeded endpoint drifted beyond libm 2-ULP bound: got {:#x}, ref {:#x}",
                sim.voltage(v).to_bits(),
                voltage
            );
            let mut b2 = CircuitBuilder::new();
            let v2 = b2.node("v");
            b2.resistor(v2, GROUND, R);
            b2.capacitor(v2, GROUND, H / 512.);
            b2.ic(v2, 0.25);
            let mut sim2 = Simulator::new(b2.build()?, cfg, vec![], false)?;
            sim2.advance(19.25 * H)?;
            assert_eq!(
                (sim2.trajectory_hash, sim2.voltage(v2).to_bits()),
                (sim.trajectory_hash, sim.voltage(v).to_bits())
            );
        }
    }
    Ok(())
}

#[test]
fn rejected_trial_keeps_frozen_psd_and_checkpoint_counts_current_storage() -> Result<()> {
    let samples = Arc::new(Mutex::new(Vec::new()));
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.capacitor(v, GROUND, H);
    b.device(Box::new(BiasNoise {
        v,
        samples: samples.clone(),
    }));
    b.device(Box::new(super::StepBound(v)));
    let mut cfg = clock(Method::BackwardEuler, 3. * H);
    cfg.noise_fmax = Some(0.5 / (4. * H));
    cfg.adaptive = true;
    let mut sim = Simulator::new(b.build()?, cfg, vec![], false)?;
    let (s, _) = sim.step(4. * H)?;
    assert_eq!(s.end, H / 2.);
    assert_eq!(sim.stats.rejection_reasons.bound_step, 1);
    sim.advance(4. * H)?;
    assert_eq!(samples.lock().unwrap().as_slice(), &[0.]);

    // With fixed BE and no device-local history, the frozen RHS is the only
    // additional allocation in a mid-cell portable image.
    let (mut sim, _) = cap(clock(Method::BackwardEuler, H / 2.), &samples)?;
    let before = sim.checkpoint(&[])?;
    sim.advance(H / 2.)?;
    let held = sim.checkpoint(&[])?;
    assert!(held.size_bytes() >= before.size_bytes() + size_of_val(&sim.x[..]));
    sim.advance(H)?;
    assert_eq!(sim.checkpoint(&[])?.size_bytes(), held.size_bytes());
    Ok(())
}

#[test]
fn runtime_zero_native_capacitance_is_projected_before_every_stage() -> Result<()> {
    let mut b = native_fixture("tests/support/clock_noise.c", &[])?;
    let v = b.node("v");
    b.add_osdi_instance("clock_resistor", &[], &[], &[], &[v, GROUND], 27.)?;
    let circuit = b.build()?;
    let mut expected = Vec::new();
    for method in [Method::BackwardEuler, Method::Trapezoidal, Method::TrBdf2] {
        let mut cfg = clock(method, H);
        cfg.adaptive = true;
        let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
        for cell in 0..8 {
            let end = (cell + 1) as f64 * H;
            let (s, _) = sim.step(end)?;
            assert_eq!(s.end, end);
            if method == Method::BackwardEuler {
                assert_ne!(s.last[v.0], 0.);
                expected.push(s.last[v.0]);
            }
            for x in [&s.first[..], &s.stage[..], &s.last[..]] {
                close(x[v.0] / expected[cell], 1.);
            }
        }
        assert_eq!(sim.stats.rejected, 0);
    }
    Ok(())
}

#[test]
fn bias_dependent_native_flicker_vanishing_at_cell_edges_rejects_clock() -> Result<()> {
    let mut b = native_fixture(
        "tests/support/clock_noise.c",
        &["-DBIAS_FLICKER", "-DNO_POWER_PARAMS"],
    )?;
    let v = b.node("v");
    b.voltage(
        v,
        GROUND,
        Source::Pwl(vec![(0., 0.), (H / 2., 1.), (H, 0.)]),
    );
    b.add_osdi_instance("clock_resistor", &[], &[], &[], &[v, GROUND], 27.)?;
    let circuit = b.build()?;
    for (method, fmax) in [
        (Method::Trapezoidal, Some(0.5 / H)),
        (Method::SpiceTrap, None),
    ] {
        let mut cfg = clock(method, H);
        cfg.noise_fmax = fmax;
        if fmax.is_some() {
            // The first noise cell needs a finite band for the fitted spectrum.
            let mut missing = Simulator::new(circuit.worker_clone()?, cfg.clone(), vec![], true)?;
            assert!(missing
                .advance(H)
                .unwrap_err()
                .to_string()
                .contains("noise_stop"));
            cfg.noise_stop = Some(64. * H);
            let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
            sim.advance(H)?;
            assert_eq!(sim.time, H);
            continue;
        }
        let check = |e: api::AmsError| assert!(e.to_string().contains("1/f"), "{e}");
        check(Simulator::new(circuit.worker_clone()?, cfg.clone(), vec![], true).unwrap_err());
        let mut sim = Simulator::new(
            circuit.worker_clone()?,
            Config {
                white_noise_seed: None,
                ..cfg
            },
            vec![],
            true,
        )?;
        let mark = sim.snapshot()?;
        let cp = sim.checkpoint(&[])?;
        let mut disk = Vec::new();
        sim.save_analog(&mut disk)?;
        sim.config.white_noise_seed = Some(173);
        check(sim.resume(&cp).unwrap_err());
        check(sim.restart_analog(&disk[..]).unwrap_err());
        check(sim.restore(&mark).unwrap_err());
        check(sim.jump().unwrap_err());
        check(sim.step(H).unwrap_err());
        assert_eq!(
            (sim.time, sim.stats.accepted, sim.stats.rejected),
            (0., 0, 0)
        );
    }
    Ok(())
}

#[test]
fn host_jump_from_at_cell_edge_uses_outgoing_current_after_restart() -> Result<()> {
    let samples = Arc::new(Mutex::new(Vec::new()));
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.resistor(v, GROUND, 1.);
    b.device(Box::new(BiasNoise {
        v,
        samples: samples.clone(),
    }));
    let mut sim = Simulator::new(b.build()?, clock(Method::TrBdf2, H), vec![], true)?;
    sim.advance(H)?;
    let left = sim.voltage(v);
    assert_ne!(left, 0.);
    let seed = sim.jump_seed()?;
    let snapshot = sim.snapshot()?;
    let checkpoint = sim.checkpoint(&[])?;
    let mut disk = Vec::new();
    sim.save_analog(&mut disk)?;

    // With no host change, an explicit boundary jump must produce exactly
    // the same next cell as an ordinary freeze at the left-limit voltage.
    sim.advance(2. * H)?;
    let expected = sim.voltage(v);
    for restart in 0..3 {
        match restart {
            0 => sim.restore(&snapshot)?,
            1 => sim.resume(&checkpoint)?,
            _ => sim.restart_analog(&disk[..])?,
        }
        samples.lock().unwrap().clear();
        sim.jump_from(&seed)?;
        sim.advance(2. * H)?;
        assert_eq!(samples.lock().unwrap().as_slice(), &[left]);
        assert_eq!(sim.voltage(v).to_bits(), expected.to_bits());
    }
    Ok(())
}

#[test]
fn mixed_diode_and_resistor_current_scales_on_the_same_streams() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.diode(v, GROUND, 1e-6, 0.025);
    b.resistor(v, GROUND, R);
    let meter = b.voltage(v, GROUND, Source::Dc(0.025));
    let circuit = b.build()?;
    let trace = |gain| -> Result<Vec<f64>> {
        let mut cfg = clock(Method::Trapezoidal, H);
        cfg.noise_scale = gain;
        let mut sim = Simulator::new(circuit.worker_clone()?, cfg, vec![], true)?;
        let dc = sim.voltage(meter);
        let mut currents = Vec::new();
        for cell in 1..=8 {
            sim.advance(cell as f64 * H)?;
            currents.push(sim.voltage(meter) - dc);
        }
        Ok(currents)
    };
    let unit = trace(Config::default().noise_scale)?;
    for ((one, two), zero) in unit.into_iter().zip(trace(2.)?).zip(trace(0.)?) {
        assert_ne!(one, 0.);
        assert!(zero.abs() < 1e-18);
        close(two / one, 2.);
    }
    Ok(())
}

#[test]
fn changed_gain_refreezes_current_and_binds_checkpoints() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    b.resistor(v, GROUND, R);
    let mut sim = Simulator::new(b.build()?, clock(Method::Trapezoidal, H), vec![], true)?;
    sim.advance(H / 4.)?;
    let unit = sim.voltage(v);
    let cp = sim.checkpoint(&[])?;
    sim.config.noise_scale = 2.;
    assert!(sim.resume(&cp).is_err());
    sim.advance(H / 2.)?;
    assert_eq!(sim.voltage(v), 2. * unit);
    for bad in [-1., f64::NAN, f64::INFINITY] {
        sim.config.noise_scale = bad;
        assert!(sim.step(H).unwrap_err().to_string().contains("noise_scale"));
        assert_eq!(sim.time, H / 2.);
    }
    Ok(())
}

#[test]
fn flicker_replays_at_mid_cell_and_outgoing_edges() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let v = b.node("v");
    let meter = b.voltage(v, GROUND, Source::Dc(0.025));
    b.diode_model(
        v,
        GROUND,
        DiodeModel {
            isat: 1e-6,
            vt: 0.025,
            kf: 1e-7,
            af: 1.5,
            ..Default::default()
        },
    )?;
    let c = b.build()?;
    let mut reference = None;
    for workers in [1, 20] {
        let mut cfg = clock(Method::TrBdf2, H);
        cfg.osdi_workers = workers;
        let fresh = || Simulator::new(c.worker_clone()?, cfg.clone(), vec![], true);
        let mut sim = fresh()?;
        for t in [2.5, 12.] {
            sim.advance(t * H)?;
            let snapshot = sim.snapshot()?;
            let cp = sim.checkpoint(&[])?;
            let mut disk = vec![];
            sim.save_analog(&mut disk)?;
            assert!(disk.starts_with(b"ZAMSCKP\0"));
            let trace = |s: &mut Simulator| -> Result<Vec<_>> {
                let mut values = vec![];
                for k in 1..=8 {
                    s.advance((t + k as f64) * H)?;
                    values.push((s.voltage(meter).to_bits(), s.trajectory_hash));
                }
                Ok(values)
            };
            let expected = trace(&mut sim)?;
            assert!(expected.windows(2).any(|w| w[0].0 != w[1].0));
            sim.restore(&snapshot)?;
            assert_eq!(trace(&mut sim)?, expected);
            let mut other = fresh()?;
            other.restart_analog(&disk[..])?;
            assert_eq!(trace(&mut other)?, expected);
            other.resume(&cp)?;
            other.jump()?;
            other.jump()?;
            for (k, (bits, _)) in expected.iter().enumerate() {
                other.advance((t + 1. + k as f64) * H)?;
                assert_eq!(other.voltage(meter).to_bits(), *bits);
            }
        }
        assert_eq!(
            *reference.get_or_insert(sim.trajectory_hash),
            sim.trajectory_hash
        );
    }
    Ok(())
}

#[test]
fn quiet_clock_restarts_without_sampling_device_noise() -> Result<()> {
    let samples = Arc::new(Mutex::new(vec![]));
    let mut config = clock(Method::Gear2, 3. * H);
    config.noise_scale = 0.;
    config.keep_noise_clock = true;
    let (mut sim, v) = cap(config.clone(), &samples)?;
    sim.advance(0.5 * H)?;
    let mut image = Vec::new();
    sim.save_analog(&mut image)?;
    let (mut restored, _) = cap(config.clone(), &samples)?;
    restored.restart_analog(&image[..])?;
    for s in [&mut sim, &mut restored] {
        for i in 1..=3 {
            assert_eq!(s.step(4. * H)?.0.end, i as f64 * H);
            assert_eq!(s.voltage(v), 0.);
        }
    }
    assert_eq!(restored.trajectory_hash, sim.trajectory_hash);
    config.keep_noise_clock = false;
    assert!(cap(config, &samples)?.0.restart_analog(&image[..]).is_err());
    assert!(samples.lock().unwrap().is_empty());
    Ok(())
}

#[test]
fn zero_scale_bypasses_hooks_and_noise_mesh() -> Result<()> {
    let samples = Arc::new(Mutex::new(vec![]));
    let mut config = clock(Method::Gear2, 3. * H);
    config.noise_scale = 0.;
    config.noise_fmax = Some(1e18);
    let (mut sim, _) = cap(config.clone(), &samples)?;
    config.white_noise_seed = None;
    config.noise_fmax = None;
    let (mut quiet, _) = cap(config, &samples)?;
    for s in [&mut sim, &mut quiet] {
        s.advance(9. * H)?;
    }
    assert!(samples.lock().unwrap().is_empty());
    assert_eq!(sim.trajectory_hash, quiet.trajectory_hash);
    Ok(())
}

#[test]
fn flicker_ignores_rejected_trials() -> Result<()> {
    let run = |bound| -> Result<Vec<_>> {
        let mut b = CircuitBuilder::new();
        let v = b.node("v");
        let meter = b.voltage(v, GROUND, Source::Dc(0.));
        b.diode_model(
            v,
            GROUND,
            DiodeModel {
                kf: 1e-8,
                af: 0.,
                ..Default::default()
            },
        )?;
        if bound {
            b.device(Box::new(super::StepBound(v)));
        }
        let mut cfg = clock(Method::BackwardEuler, H);
        cfg.adaptive = true;
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let mut trace = vec![];
        for i in 1..=24 {
            sim.advance(i as f64 * H)?;
            trace.push(sim.voltage(meter).to_bits());
        }
        assert_eq!(sim.stats.rejection_reasons.bound_step > 0, bound);
        Ok(trace)
    };
    assert_eq!(run(false)?, run(true)?);
    Ok(())
}

#[test]
fn clocked_psp103_flicker() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let root = super::osdi_dir::osdi_dir();
    if super::osdi_dir::configured_dir().is_none() && !root.try_exists()? {
        return Ok(());
    }
    let mut deck = parse_spice_str(include_str!("../support/hb-pxf/psp103.sp"), Some(&root))?;
    deck.libraries.push(root.join("osdi/psp103.osdi"));
    let c = unsafe { deck.build_circuit()? };
    let run = |workers| -> Result<_> {
        let mut cfg = clock(Method::TrBdf2, H / 8.);
        cfg.osdi_workers = workers;
        let mut sim = Simulator::new(c.worker_clone()?, cfg, vec![], true)?;
        sim.advance(5. * H)?;
        Ok(sim.trajectory_hash)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn clamped_capacitor_keeps_charge_across_noise_cells() -> Result<()> {
    let run = |method, seed, workers, ramp| -> Result<_> {
        let mut b = CircuitBuilder::new();
        let v = b.node("clamp");
        let load = b.node("load");
        let drive = if ramp {
            Source::Pwl(vec![(0., 0.), (1e-9, 1.), (2e-9, 0.)])
        } else {
            Source::Dc(0.)
        };
        let branch = b.voltage(v, GROUND, drive.clone());
        let cap = if ramp { 1e-9 } else { 1e-12 };
        b.capacitor(v, GROUND, cap);
        b.resistor(v, load, 1000.);
        b.capacitor(load, GROUND, 1e-12);
        b.resistor(load, GROUND, 1000.);
        let cfg = Config {
            method,
            osdi_workers: workers,
            noise_fmax: Some(1e9),
            white_noise_seed: Some(seed),
            initial_step: 1e-11,
            max_step: 1e-10,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build()?, cfg, vec![], true)?;
        let mut trace = Vec::new();
        for cell in 1..=6 {
            let end = f64::from(cell) * 0.5e-9;
            sim.advance(end)?;
            let expected = drive.value(end);
            assert!((sim.voltage(v) - expected).abs() <= 1e-14 * expected.abs());
            assert!(
                (sim.accepted_charge()[v.0] - cap * expected).abs() <= 1e-14 * cap * expected.abs()
            );
            assert_ne!(sim.voltage(branch), 0.);
            trace.push((
                sim.trajectory_hash,
                sim.voltage(branch).to_bits(),
                sim.voltage(load).to_bits(),
            ));
        }
        Ok(trace)
    };
    for method in METHODS {
        for ramp in [false, true] {
            for seed in 0..32 {
                assert_eq!(
                    run(method, seed, 1, ramp)?,
                    run(method, seed, 20, ramp)?,
                    "{method:?}, seed {seed}"
                );
            }
            assert_ne!(run(method, 0, 1, ramp)?, run(method, 1, 1, ramp)?);
        }
    }
    Ok(())
}

#[test]
fn clamped_capacitor_still_rejects_conflicting_charge() -> Result<()> {
    let c = parse_netlist("V1 v 0 0\nC1 v 0 1p\nR1 v 0 1k")?;
    let mut q = c.charges(&c.initial())?;
    q[c.node("v").unwrap().0] = 1e-18;
    let err = c
        .jump_with_charge(0., &c.initial(), &q, &linear::Backend::Auto)
        .unwrap_err();
    assert!(err.to_string().contains("incompatible charge"), "{err}");
    Ok(())
}

#[test]
fn adaptive_trap_resolves_held_noise_after_each_restart() -> Result<()> {
    for (rtol, atol, trtol, bound) in [(1e-4, 1e-6, None, 0.01), (1e-6, 1e-10, Some(1.), 0.002)] {
        // The same resistor without C gives R times the exact held current.
        let build = |loaded, workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let x = b.node("x");
            b.resistor(x, GROUND, R);
            if loaded {
                b.capacitor(x, GROUND, H / R);
            }
            let cfg = Config {
                adaptive: true,
                rtol,
                atol,
                trtol,
                osdi_workers: workers,
                ..clock(Method::SpiceTrap, H)
            };
            Ok((Simulator::new(b.build()?, cfg, vec![], true)?, x))
        };
        let (mut drive, x) = build(false, 1)?;
        let (mut serial, _) = build(true, 1)?;
        let (mut parallel, _) = build(true, 20)?;
        let decay = (-1_f64).exp();
        let mut expected = 0.;
        let (mut squared_error, mut expected_power) = (0., 0.);
        for cell in 1..=512 {
            let end = cell as f64 * H;
            drive.advance(end)?;
            expected = decay * expected + (1. - decay) * drive.voltage(x);
            serial.advance(end)?;
            parallel.advance(end)?;
            let actual = serial.voltage(x);
            squared_error += (actual - expected).powi(2);
            expected_power += expected * expected;
            assert_eq!(actual.to_bits(), parallel.voltage(x).to_bits());
            assert_eq!(serial.trajectory_hash, parallel.trajectory_hash);
        }
        let relative_rms = (squared_error / expected_power).sqrt();
        assert!(
            relative_rms < bound,
            "rtol={rtol} relative RMS error {relative_rms}"
        );
    }
    Ok(())
}

#[test]
fn decimal_print_times_select_each_resistor_noise_cell_once() -> Result<()> {
    let samples = |workers, step: f64| -> Result<Vec<u64>> {
        let mut b = CircuitBuilder::new();
        let v = b.node("out");
        b.resistor(v, GROUND, 1e3);
        let config = Config {
            white_noise_seed: Some(17),
            noise_fmax: Some(1e7),
            osdi_workers: workers,
            initial_step: 50e-9,
            max_step: 50e-9,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(b.build()?, config, vec![], true)?;
        let mut bits = Vec::new();
        for i in 1..=2000 {
            sim.advance(sim.config.noise_sample_time(i as f64 * step))?;
            bits.push(sim.voltage(v).to_bits());
        }
        Ok(bits)
    };
    let reference = samples(1, 50e-9)?;
    assert!(reference.windows(2).all(|pair| pair[0] != pair[1]));
    assert_eq!(reference, samples(20, 50. * 1e-9)?);
    Ok(())
}
