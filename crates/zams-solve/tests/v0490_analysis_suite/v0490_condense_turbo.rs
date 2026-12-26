//! Build this target in release mode on 405dff43 and on the candidate. Save
//! both test executables and run the following command.
//! ```sh
//! CONDENSE_BASELINE=/tmp/base flock -x /tmp/zams-gate.lock flock -x /tmp/zams-host.lock \
//!     taskset -c 0-3 /tmp/candidate v0490_condense_turbo:: --ignored --nocapture --test-threads=1
//! ```
//! Each column compares the medians of seven alternating pairs. Every pair
//! checks the entire trace, including signed zeros, before reporting timings.
use std::path::Path;
use std::process::Command;
use std::time::{Duration, Instant};
use zams_solve::linear::{Backend, Matrix};
use zams_solve::{CircuitBuilder, Config, Method, PassiveSchur, Result, Simulator, Source, GROUND};

const H: f64 = 1. / (1_u64 << 36) as f64;
const STEPS: usize = 12;

#[derive(Clone, Copy, Debug)]
struct Net {
    lines: usize,
    depth: usize,
    interleaved: bool,
}

impl Net {
    fn builder(self) -> CircuitBuilder {
        let mut b = CircuitBuilder::new();
        let drive = b.node("drive");
        b.voltage(drive, GROUND, Source::Pwl(vec![(0., 0.), (32. * H, 0.25)]));
        // A clamp selects the nonlinear direct Newton path. Package currents
        // and the driven and sensed terminals must stay on the boundary.
        b.diode(GROUND, drive, 1e-14, 0.026);
        let (mut supply, mut sense) = (drive, [GROUND; 2]);
        if self.depth > 1 {
            supply = b.node("supply");
            sense = [b.node("sense0"), b.node("sense1")];
            b.inductor(drive, supply, 1e-10);
            for (port, current) in sense.into_iter().zip([1e-3, 2e-3]) {
                b.resistor(port, GROUND, 16.);
                b.current(
                    port,
                    GROUND,
                    Source::Pwl(vec![(0., 0.), (16. * H, current)]),
                );
            }
        }
        let nodes: Vec<_> = (0..self.lines * self.depth)
            .map(|_| b.private_node())
            .collect();
        for line in 0..self.lines {
            let mut last = supply;
            for tap in 0..self.depth {
                let v = nodes[if self.interleaved {
                    tap * self.lines + line
                } else {
                    line * self.depth + tap
                }];
                b.resistor(last, v, 256. + 16. * tap as f64);
                b.capacitor(v, GROUND, 1e-13);
                if tap == 3 {
                    b.capacitor(v, drive, 2e-14);
                }
                last = v;
            }
            // Mix repeated geometries with different terminations and
            // different histories on geometrically identical lines.
            b.resistor(
                last,
                sense[(line / 7) % 2],
                1024. + 16. * ((line / 13) % 4) as f64,
            );
            if line % 23 == 0 {
                b.resistor(supply, last, 4096.);
            }
            b.capacitor(last, GROUND, 0.);
        }
        b
    }
}

// Report the cold first step (including plan construction) separately.
// Time only step() on warm calls. Sample collection is outside the timers.
fn run(net: Net, workers: usize, condense: bool, steps: usize) -> Result<(Vec<u64>, [f64; 5])> {
    let mut sim = Simulator::new(
        net.builder().build()?,
        Config {
            backend: Backend::Sparse,
            method: Method::BackwardEuler,
            initial_step: H,
            max_step: H,
            adaptive: false,
            osdi_workers: workers,
            condense,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let drive = sim.circuit.node("drive").unwrap();
    let mut trace = Vec::with_capacity((steps + 1) * (1 + 2 * sim.x.len()));
    let mut cold = Duration::ZERO;
    let mut elapsed = Duration::ZERO;
    let mut initial = sim.circuit.newton_timing();
    for i in 0..=steps {
        // Revisit two integration coefficients, with changing history at both.
        let end = sim.time + if i % 4 == 3 { H / 2. } else { H };
        let start = Instant::now();
        let (step, _) = sim.step(end)?;
        if i == 0 {
            cold = start.elapsed();
            initial = sim.circuit.newton_timing();
        } else {
            elapsed += start.elapsed();
        }
        close(sim.voltage(drive), sim.time / (128. * H));
        trace.push(sim.time.to_bits());
        trace.extend(
            sim.x
                .iter()
                .chain(sim.accepted_charge())
                .map(|x| x.to_bits()),
        );
        sim.recycle_step(step);
    }
    let timing = sim.circuit.newton_timing();
    if condense {
        assert_eq!(timing.condensed_rows, net.lines * net.depth);
        assert_eq!(timing.condense_fallbacks, 0);
    }
    let reduce = timing.condense_reduce_time - initial.condense_reduce_time;
    let expand = timing.condense_expand_time - initial.condense_expand_time;
    let ms = |d: Duration| d.as_secs_f64() * 1e3 / steps as f64;
    Ok((
        trace,
        [
            cold.as_secs_f64() * 1e3,
            ms(reduce),
            ms(expand),
            ms(reduce + expand),
            ms(elapsed),
        ],
    ))
}

fn close(x: f64, expected: f64) {
    assert!((x - expected).abs() < 1e-10, "{x:e} vs {expected:e}");
}

fn branch(a: &mut Matrix, i: usize, j: usize, g: f64) {
    a.add(i, i, g);
    a.add(j, j, g);
    a.add(i, j, -g);
    a.add(j, i, -g);
}

// A two-port bank with a single time constant. Exercise exact Schur
// partitioning and the independent modal projection with the same history.
fn bank(workers: usize) -> Result<(Vec<u64>, [f64; 5])> {
    const N: usize = 2048;
    let mut g = Matrix::new(N + 2);
    let mut c = Matrix::new(N + 2);
    for i in 2..N + 2 {
        branch(&mut g, 0, i, 0.25);
        branch(&mut g, 1, i, 0.125);
        c.add(i, i, 0.25);
    }
    let start = Instant::now();
    let model = PassiveSchur::modal_rc(&g, &c, 2, 1., 1. ..=4., 2)?;
    let modal_build = start.elapsed();
    assert!(model.mode_count() > 0);
    let start = Instant::now();
    let mut exact = PassiveSchur::new(g, c, 2, workers)?;
    let schur_build = start.elapsed();
    let mut prepare = Duration::ZERO;
    let mut apply = Duration::ZERO;
    let mut modal = Duration::ZERO;
    let mut trace = vec![];
    let bi = vec![0.125; N];
    let xb = [0.75, -0.5];
    for k in [1., 2., 4., 1.] {
        let start = Instant::now();
        let step = model.step(k, 1e-8)?;
        let rhs = step.reduce_rhs(&[0.; 2], &bi)?;
        let interior = step.expand(&xb, &bi)?;
        modal += start.elapsed();
        let start = Instant::now();
        let h = exact.h_red(k)?;
        prepare += start.elapsed();
        for i in 0..2 {
            for j in 0..2 {
                let a = h.get(i, j);
                let b = step.admittance.get(i, j);
                close(a, b);
                trace.extend([a, b].map(f64::to_bits));
            }
        }
        let start = Instant::now();
        let reduced = exact.reduce_passive_rhs(k, &[0.; 2], &bi)?;
        let full = exact.expand_passive_endpoint(k, &xb, &bi)?;
        apply += start.elapsed();
        for &v in &full {
            close(v, 0.25 / (0.375 + k * 0.25));
        }
        assert_eq!(interior.len(), N);
        for (x, y) in reduced
            .into_iter()
            .chain(full)
            .zip(rhs.into_iter().chain(interior))
        {
            close(x, y);
            trace.extend([x, y].map(f64::to_bits));
        }
    }
    assert_eq!(exact.cache_len(), 3);
    let ms = |d: Duration| d.as_secs_f64() * 1e3;
    Ok((
        trace,
        [
            ms(modal_build),
            ms(modal) / 4.,
            ms(schur_build),
            ms(prepare) / 4.,
            ms(apply) / 4.,
        ],
    ))
}

#[test]
fn passive_transients_and_modal_histories_are_bit_exact() -> Result<()> {
    for net in NETS {
        let (full, _) = run(net, 1, false, 6)?;
        let (reference, _) = run(net, 1, true, 6)?;
        assert_eq!(reference.len(), full.len());
        for (&x, y) in reference.iter().zip(full) {
            close(f64::from_bits(x), f64::from_bits(y));
        }
        for workers in [4, 8] {
            let (trace, _) = run(net, workers, true, 6)?;
            assert_eq!(reference.len(), trace.len());
            for (i, (&x, y)) in reference.iter().zip(trace).enumerate() {
                assert_eq!(x, y, "{workers}T word {i}");
            }
        }
    }
    let reference = bank(1)?.0;
    for workers in [4, 8] {
        assert!(reference == bank(workers)?.0, "bank mismatch at {workers}T");
    }
    Ok(())
}

#[test]
fn empty_ports_shorts_and_islands() -> Result<()> {
    for (n, b) in [(0, 0), (2, 0), (2, 2)] {
        let a = Matrix::new(n);
        assert!(PassiveSchur::new(a.clone(), a.clone(), b, 1).is_err());
        assert!(PassiveSchur::modal_rc(&a, &a, b, 1., 1. ..=2., 1).is_err());
    }
    let mut b = CircuitBuilder::new();
    let v = b.node("short");
    b.resistor(v, GROUND, 0.);
    assert!(b.build().is_err());

    let mut g = Matrix::new(5);
    branch(&mut g, 0, 1, 1.);
    branch(&mut g, 2, 3, 2.);
    g.add(4, 4, 4.);
    let mut c = Matrix::new(5);
    c.add(1, 1, 1.);
    let model = PassiveSchur::modal_rc(&g, &c, 1, 1., 1. ..=2., 2)?;
    let step = model.step(2., 1e-8)?.with_exact_history()?;
    let x = step.expand(&[1.], &[0., 1., -1., 2.])?;
    close(x[0], 1. / 3.);
    close(x[1] - x[2], 0.5);
    close(x[3], 0.5);
    assert!(step.expand(&[1.], &[0., 1., 0., 2.]).is_err());
    assert!(PassiveSchur::new(g, c, 1, 1)?.h_red(2.).is_err());
    Ok(())
}

const NETS: [Net; 3] = [
    Net {
        lines: 2048,
        depth: 1,
        interleaved: false,
    },
    Net {
        lines: 1024,
        depth: 8,
        interleaved: false,
    },
    Net {
        lines: 1875,
        depth: 8,
        interleaved: true,
    },
];

fn measure(id: usize, workers: usize) -> Result<(Vec<u64>, [f64; 5])> {
    match NETS.get(id) {
        Some(&net) => run(net, workers, true, STEPS),
        None => bank(workers),
    }
}

fn sample(binary: &Path, case: usize, workers: usize) -> ([f64; 5], String) {
    let result = Command::new(binary)
        .args([
            "--ignored",
            "--exact",
            "paired_condense_benchmark",
            "v0490_condense_turbo::paired_condense_benchmark",
            "--nocapture",
        ])
        .env("CONDENSE_CASE", format!("{case} {workers}"))
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let out = String::from_utf8(result.stdout).unwrap();
    let (times, trace) = out
        .split_once("SAMPLE ")
        .unwrap()
        .1
        .split_once('\n')
        .unwrap();
    let mut fields = times.split_whitespace();
    (
        std::array::from_fn(|_| fields.next().unwrap().parse().unwrap()),
        trace.lines().next().unwrap().to_owned(),
    )
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_condense_benchmark() -> Result<()> {
    if let Ok(case) = std::env::var("CONDENSE_CASE") {
        let (id, threads) = case.split_once(' ').unwrap();
        let (trace, times) = measure(id.parse().unwrap(), threads.parse().unwrap())?;
        let [a, b, c, d, e] = times;
        println!("SAMPLE {a} {b} {c} {d} {e}\n{trace:016x?}");
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("CONDENSE_BASELINE").map(std::path::PathBuf::from);
    for id in 0..=NETS.len() {
        let (name, labels) = match NETS.get(id) {
            Some(net) => (
                format!("{net:?}"),
                ["cold", "reduce", "expand", "combined", "step"],
            ),
            None => (
                "2048-node bank".to_string(),
                [
                    "modal setup",
                    "modal step",
                    "Schur setup",
                    "prepare k",
                    "reduce+expand",
                ],
            ),
        };
        let mut serial = None;
        let mut serial_pair = None;
        for workers in [1, 4, 8] {
            let Some(base) = &baseline else {
                let (trace, times) = measure(id, workers)?;
                assert!(&trace == serial.get_or_insert_with(|| trace.clone()));
                println!("{name} {workers}T {labels:?} ms {times:?}");
                continue;
            };
            let mut pairs = Vec::new();
            for i in 0..7 {
                let run = |bin| sample(bin, id, workers);
                let ((before, x), (after, y)) = if i % 2 == 0 {
                    (run(base), run(&current))
                } else {
                    let candidate = run(&current);
                    (run(base), candidate)
                };
                assert!(x == y, "baseline mismatch at {name} {workers}T");
                assert!(
                    &x == serial_pair.get_or_insert(y),
                    "1T mismatch at {name} {workers}T"
                );
                pairs.push((before, after));
            }
            print!("{name} {workers}T");
            for (j, label) in labels.iter().enumerate() {
                let mut a = pairs.iter().map(|p| p.0[j]).collect::<Vec<_>>();
                let mut b = pairs.iter().map(|p| p.1[j]).collect::<Vec<_>>();
                a.sort_by(f64::total_cmp);
                b.sort_by(f64::total_cmp);
                print!(
                    " {label} {:.6} -> {:.6} ms ({:.3}x)",
                    a[3],
                    b[3],
                    a[3] / b[3]
                );
            }
            println!();
        }
    }
    Ok(())
}
