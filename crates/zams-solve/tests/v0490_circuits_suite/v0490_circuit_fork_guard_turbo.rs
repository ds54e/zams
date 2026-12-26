//! Build this target with --release --no-run on 405dff43 first. Save the
//! reported executable before rebuilding on the candidate. Run the pair with
//! FORK_GUARD_BASELINE=/path/to/saved flock -x /tmp/zams-bench.lock cargo test \
//!   --offline --locked --release -p zams-solve --test v0490_circuits_suite \
//!   -- v0490_circuit_fork_guard_turbo:: --ignored --nocapture
use std::{hint::black_box, process::Command, time::Instant};
use zams_solve::{
    api::{AmsDriverHandle, AmsSignalId},
    linear::Backend,
    window::{run_parareal_windows, WindowConfig},
    Circuit, CircuitBuilder, Config, DeckModelCache, DenseStep, Logic, Method, Node, PulseWaveform,
    Result, Simulator, Source, SpiceLine, SpiceTemplate, SsE2l, Threshold, GROUND,
};

fn receiver(pad: Node, threshold: Threshold) -> SsE2l {
    SsE2l::new(
        pad,
        threshold,
        1,
        2,
        AmsDriverHandle {
            net: AmsSignalId(3),
            ordinal: 4,
        },
    )
}

fn ladder(n: usize, bias: f64) -> Result<Circuit> {
    let mut b = CircuitBuilder::new();
    let mut prev = b.node("rail");
    b.named_voltage("Vbias", prev, GROUND, Source::Dc(bias), Default::default())?;
    for i in 0..n {
        let next = b.node(&format!("n{i}"));
        b.resistor(prev, next, 1024.);
        b.capacitor(next, GROUND, 1e-12);
        prev = next;
    }
    b.resistor(prev, GROUND, 1024.);
    b.build()
}

fn dc_bits(c: &Circuit, bias: f64) -> Result<Vec<u64>> {
    let x = c.dc(0., &Backend::Sparse)?;
    let v = x[c.node("n14").unwrap().0];
    let i = x[c.branch("vbias").unwrap().0];
    assert!((v - bias / 16.).abs() < 1e-14);
    assert!((i + bias / 16384.).abs() < 1e-17);
    Ok(x.into_iter().map(f64::to_bits).collect())
}

fn corners(workers: usize) -> Result<Vec<u64>> {
    let root = ladder(15, 1.)?;
    let nominal = dc_bits(&root, 1.)?;
    let calls = root.sparse_calls();
    let values = [0.5, 1.25, 0.875, -0.75, 0., 1.125, 0.625, 1.5];
    let mut bits = vec![];
    for group in values.chunks(workers) {
        let jobs = std::thread::scope(|scope| {
            let root = &root;
            let jobs: Vec<_> = group
                .iter()
                .map(|&v| {
                    scope.spawn(move || {
                        let point = root.sweep_worker(&[("Vbias", v)], &[])?;
                        let child = point.worker_clone()?;
                        assert_eq!(child.sparse_calls(), (0, 0));
                        let actual = dc_bits(&child, v)?;
                        assert_eq!(point.sparse_calls(), (0, 0));
                        assert_eq!(actual, dc_bits(&point, v)?);
                        assert_eq!(actual, dc_bits(&ladder(15, v)?, v)?);
                        Ok(actual)
                    })
                })
                .collect();
            jobs.into_iter()
                .map(|j| j.join().unwrap())
                .collect::<Result<Vec<_>>>()
        })?;
        bits.extend(jobs.into_iter().flatten());
    }
    assert_eq!(root.sparse_calls(), calls);
    assert!(root
        .sweep_worker(&[("Vbias", 2.), ("Vbias", f64::NAN)], &[])
        .is_err());
    assert!(root.worker_clone_with_recipe(&[(0, "w", 1.)]).is_err());
    assert_eq!(nominal, dc_bits(&root, 1.)?);
    Ok(bits)
}

// Exercise the limiter on a diode clamp. Keep the preceding point alive
// across each complete parameter replacement, including a rejected edit.
fn diode_corners(workers: usize) -> Result<Vec<u64>> {
    let deck = ".param supply=1 load=1k
V1 in 0 {supply}
R1 in pad {load}
D1 pad 0 clamp
.model clamp D(is=1p)
C1 pad 0 1p";
    let template = SpiceTemplate::from_lines(
        deck.lines()
            .map(|line| SpiceLine {
                text: line.into(),
                source: None,
            })
            .collect(),
    )?;
    let cache = DeckModelCache::default();
    let mut point = ladder(15, 1.)?;
    let solve = |c: &Circuit| -> Result<_> {
        Ok(c.dc(0., &Backend::Sparse)?
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    let mut bits = vec![];
    for (temp, v, r) in [(-40., 1.125, 1024.), (27., 1., 2048.), (105., 0.875, 4096.)] {
        let sibling = point.worker_clone()?;
        let before = solve(&sibling)?;
        point.apply_parameters(
            &template,
            0,
            &[("temp", temp), ("supply", v), ("load", r)],
            &cache,
        )?;
        let fresh = solve(&point)?;
        let fork = point.worker_clone()?;
        fork.set_osdi_workers(workers);
        assert_eq!(solve(&fork)?, fresh);
        let pad = f64::from_bits(fresh[point.node("pad").unwrap().0]);
        let current = f64::from_bits(fresh[point.branch("V1").unwrap().0]);
        assert!(pad > 0. && pad < v && ((pad - v) / r - current).abs() < 1e-14);
        assert!(point
            .apply_parameters(&template, 0, &[("temp", -300.)], &cache)
            .is_err());
        assert_eq!(solve(&sibling)?, before);
        assert_eq!(solve(&point)?, fresh);
        bits.extend(fresh);
    }
    Ok(bits)
}

const PERIOD: f64 = 1. / (1 << 20) as f64;

fn clock(workers: usize, guarded: bool) -> Result<Simulator> {
    let mut b = CircuitBuilder::new();
    let [pad, out] = ["pad", "out"].map(|s| b.node(s));
    b.voltage(
        pad,
        GROUND,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: PERIOD / 8.,
            rise: PERIOD / 8.,
            width: PERIOD / 4.,
            fall: PERIOD / 8.,
            period: PERIOD,
        }),
    );
    b.resistor(pad, out, 1024.);
    b.capacitor(out, GROUND, PERIOD / 32768.);
    let guard = receiver(
        pad,
        Threshold::Absolute {
            low: 0.25,
            high: 0.75,
        },
    );
    let cfg = Config {
        osdi_workers: workers,
        adaptive: false,
        initial_step: PERIOD / 64.,
        max_step: PERIOD / 64.,
        ..Default::default()
    };
    Simulator::new(
        b.build()?,
        cfg,
        if guarded { vec![guard] } else { vec![] },
        true,
    )
}

fn trajectory(workers: usize) -> Result<Vec<u64>> {
    let mut sim = clock(workers, true)?;
    let mut reference = clock(1, false)?;
    let run = run_parareal_windows(
        &mut sim,
        WindowConfig {
            period: PERIOD,
            periods: 6,
            workers,
            dither_v: 0.002,
        },
    )?;
    assert_eq!(run.windows.len(), 6);
    assert!(!run.fine_sweeps.is_empty());
    let mut bits = vec![];
    for (i, w) in run.windows.iter().enumerate() {
        for (t, x) in &w.samples {
            let (step, events) = reference.step(w.end)?;
            assert!(events.is_empty());
            assert_eq!(t.to_bits(), step.end.to_bits());
            assert!(x.iter().all(|v| v.is_finite()));
            assert!(x
                .iter()
                .map(|v| v.to_bits())
                .eq(reference.x.iter().map(|v| v.to_bits())));
            bits.push(t.to_bits());
            bits.extend(x.iter().map(|v| v.to_bits()));
        }
        assert_eq!(w.crossings.len(), 2);
        for (edge, (phase, level)) in w
            .crossings
            .iter()
            .zip([(7., Logic::High), (19., Logic::Low)])
        {
            let expected = (i as f64 + phase / 32.) * PERIOD;
            assert!((edge.time - expected).abs() <= 8. * f64::EPSILON * expected);
            assert_eq!(edge.value, level);
            bits.extend([edge.time.to_bits(), edge.value as u64]);
        }
    }
    Ok(bits)
}

fn dense(a: f64, m: f64, b: f64) -> DenseStep {
    DenseStep {
        start: 0.,
        end: 1.,
        middle: 0.5,
        method: Method::Trapezoidal,
        first: vec![a, 1., 0.].into(),
        stage: vec![m, 1., 0.],
        last: vec![b, 1., 0.].into(),
    }
}

fn guards() -> Vec<SsE2l> {
    let mut guards = vec![];
    for i in 0..128 {
        let low = 0.2 + i as f64 / 1024.;
        let high = 1. - low;
        for threshold in [
            Threshold::Absolute { low, high },
            Threshold::Differential {
                reference: Node(2),
                low,
                high,
            },
            Threshold::Ratio {
                vdd: Node(1),
                vss: Node(2),
                low,
                high,
            },
        ] {
            let mut g = receiver(Node(0), threshold);
            g.min_span = 0.25;
            if i % 4 == 0 {
                g.epsilon_g = 0.01;
                g.epsilon_arm = 0.05;
                g.tx = 0.025;
            }
            g.initialize(&[0., 1., 0.]);
            guards.push(g);
        }
    }
    guards
}

fn outputs(workers: usize) -> Result<Vec<u64>> {
    let mut bits = corners(workers)?;
    bits.extend(diode_corners(workers)?);
    bits.extend(trajectory(workers)?);
    let mut batch = guards();
    let steps = [dense(0., 0.9, 0.), dense(0., 0.45, 1.), dense(1., 0.5, 0.)];
    for (k, step) in steps.iter().enumerate() {
        for (i, guard) in batch.iter_mut().enumerate() {
            let edges = guard.observe(step)?;
            if k == 0 {
                // The first step follows 3.6u(1-u) with unit supply.
                let low = 0.2 + (i / 3) as f64 / 1024. - guard.epsilon_g;
                let up = 0.5 * (1. - (1. - (1. - low) / 0.9).sqrt());
                let down = 0.5 * (1. + (1. - low / 0.9).sqrt());
                assert_eq!(edges.len(), 2);
                assert_eq!((edges[0].value, edges[1].value), (Logic::High, Logic::Low));
                assert!((edges[0].time - (up + guard.tx)).abs() < 2e-15);
                assert!((edges[1].time - (down + guard.tx)).abs() < 2e-15);
            }
            bits.push(edges.len() as u64);
            for edge in edges {
                bits.extend([edge.time.to_bits(), edge.value as u64]);
            }
            bits.push(guard.state() as u64);
        }
    }
    Ok(bits)
}

#[test]
fn forks_and_guarded_windows_match_fresh_serial_solves() -> Result<()> {
    let reference = outputs(1)?;
    for workers in [4, 8] {
        assert_eq!(outputs(workers)?, reference, "{workers} workers");
    }
    let mut sim = clock(1, false)?;
    let pad = sim.circuit.node("pad").unwrap();
    assert!(sim.peak_soa_batch(&[], PERIOD)?.is_empty());
    assert_eq!(sim.time.to_bits(), PERIOD.to_bits());
    let peak = sim.peak_soa(pad, GROUND, PERIOD * 2.)?;
    assert!((peak.value - 1.).abs() < 1e-14);
    Ok(())
}

#[test]
fn nonfinite_observations_cannot_publish_or_clear_a_crossing() -> Result<()> {
    let c = ladder(15, 1.)?;
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for node in [c.node("n14").unwrap(), c.branch("vbias").unwrap()] {
            let mut sim = Simulator::new(c.worker_clone()?, Config::default(), vec![], true)?;
            std::sync::Arc::make_mut(&mut sim.x)[node.0] = bad;
            assert!(sim.peak_soa(node, GROUND, 0.).is_err());
        }
        for (threshold, row) in [
            (
                Threshold::Absolute {
                    low: 0.25,
                    high: 0.75,
                },
                0,
            ),
            (
                Threshold::Differential {
                    reference: Node(2),
                    low: 0.25,
                    high: 0.75,
                },
                2,
            ),
            (
                Threshold::Ratio {
                    vdd: Node(1),
                    vss: Node(2),
                    low: 0.25,
                    high: 0.75,
                },
                1,
            ),
            (
                Threshold::Periodic {
                    period: 0.5,
                    offset: 0.,
                },
                0,
            ),
            (
                Threshold::Nonlinear {
                    measure: |v| v(Node(0)).abs().min(1.),
                    low: 0.25,
                    high: 0.75,
                    brackets: 16,
                },
                0,
            ),
        ] {
            let mut g = receiver(Node(0), threshold);
            let mut step = dense(0., 0.5, 1.);
            g.initialize(&step.first);
            let initial = g.state();
            step.stage[row] = bad;
            assert!(g.observe(&step).is_err());
            assert_eq!(g.state(), initial);
            g.initialize(&step.stage);
            assert_eq!(g.state(), Logic::X);
        }
    }
    Ok(())
}

const FORKS: usize = 2048;
const SWEEPS: usize = 1024;
const STEPS: usize = 2048;

fn measure() -> Result<[u128; 3]> {
    let base = ladder(1024, 1.)?;
    let mut guards = guards();
    let steps = [
        dense(0., 0.05, 0.125),
        dense(0.125, 0.4, 1.),
        dense(1., 0.9, 1.),
        dense(1., 0.55, 0.),
    ];
    black_box(base.sweep_worker(&[("Vbias", 1.)], &[])?);
    let start = Instant::now();
    for _ in 0..FORKS {
        black_box(base.worker_clone()?);
    }
    let fork = start.elapsed();
    let start = Instant::now();
    for i in 0..SWEEPS {
        black_box(base.sweep_worker(&[("Vbias", 0.5 + i as f64 / SWEEPS as f64)], &[])?);
    }
    let sweep = start.elapsed();
    let start = Instant::now();
    for step in steps.iter().cycle().take(STEPS) {
        for g in &mut guards {
            black_box(g.observe(black_box(step))?);
        }
    }
    Ok([
        fork.as_nanos(),
        sweep.as_nanos(),
        start.elapsed().as_nanos(),
    ])
}

#[test]
#[ignore = "paired release benchmark, run under flock with FORK_GUARD_BASELINE"]
fn paired_release() -> Result<()> {
    let bits = outputs(1)?;
    let counts = [FORKS, SWEEPS, STEPS * guards().len()];
    let Some(baseline) = std::env::var_os("FORK_GUARD_BASELINE") else {
        let ms = measure()?.map(|n| n as f64 / 1e6);
        println!("local fork, sweep and guard ms {ms:?}. Set FORK_GUARD_BASELINE for a pair.");
        return Ok(());
    };
    if baseline == "--sample" {
        let [a, b, c] = measure()?;
        println!("\ncounts {counts:?}\nns {a} {b} {c}\nbits {bits:x?}");
        return Ok(());
    }

    // Both sides start in a fresh process with the same warmup. Exclude
    // process launch, validation and output formatting from the samples.
    let candidate = std::env::current_exe().unwrap();
    let baseline = std::path::Path::new(&baseline);
    let sample = |binary: &std::path::Path| {
        let child = Command::new(binary)
            .env("FORK_GUARD_BASELINE", "--sample")
            .args(["--ignored", "--exact", "paired_release", "--nocapture"])
            .arg("v0490_circuit_fork_guard_turbo::paired_release")
            .output()
            .unwrap();
        assert!(
            child.status.success(),
            "{}",
            String::from_utf8_lossy(&child.stderr)
        );
        let stdout = String::from_utf8(child.stdout).unwrap();
        let field = |key| stdout.lines().find_map(|s| s.strip_prefix(key)).unwrap();
        assert_eq!(field("counts "), format!("{counts:?}"));
        assert_eq!(field("bits "), format!("{bits:x?}"));
        let mut ns = field("ns ").split_whitespace();
        std::array::from_fn::<_, 3, _>(|_| ns.next().unwrap().parse::<u128>().unwrap())
    };
    let mut pairs = Vec::new();
    for i in 0..8 {
        if i % 2 == 0 {
            pairs.push((sample(baseline), sample(&candidate)));
        } else {
            let new = sample(&candidate);
            pairs.push((sample(baseline), new));
        }
    }
    for (i, label) in ["forks", "source sweeps", "guard observations"]
        .iter()
        .enumerate()
    {
        let median = |mut v: Vec<u128>| {
            v.sort_unstable();
            let mid = v.len() / 2;
            (v[mid - 1] + v[mid]) as f64 / 2e6
        };
        let old = median(pairs.iter().map(|p| p.0[i]).collect());
        let new = median(pairs.iter().map(|p| p.1[i]).collect());
        println!(
            "{} {label} median of {}, 405dff43 {old:.6} ms, candidate {new:.6} ms, {:.3}×",
            counts[i],
            pairs.len(),
            old / new
        );
    }
    Ok(())
}
