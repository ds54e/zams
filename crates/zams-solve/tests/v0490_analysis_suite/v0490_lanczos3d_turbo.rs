//! Build this target in release mode on 405dff43 and on the candidate. Set
//! LANCZOS_BASELINE to the saved release test executable for paired timings
//! with `v0490_lanczos3d_turbo:: --ignored --nocapture`. Only the solver's
//! Lanczos setup timer is used.
//! The regular test also compares complete traces to that executable if set.
use std::{path::Path, process::Command};
use zams_solve::{
    profiling::StageTimings, CircuitBuilder, Config, Method, ReducedPreset, Result, Simulator,
    Source, GROUND,
};

const DT: f64 = 8e-12;

struct Trace {
    ports: Vec<f64>,
    bits: Vec<u64>,
}

// Resistive planes with vertical coupling and nonuniform ground capacitance.
// Inductors stay on the boundary. The RC interior alone is projected.
fn run(side: usize, count: usize, workers: usize, modal: bool, steps: usize) -> Result<Trace> {
    let mut b = CircuitBuilder::new();
    let mut ports = vec![];
    let mut currents = vec![];
    for j in 0..count {
        let source = b.node(&format!("v{j}"));
        let port = b.node(&format!("p{j}"));
        let peak = 1. / (j + 1) as f64;
        b.voltage(source, GROUND, Source::Pwl(vec![(0., 0.), (8. * DT, peak)]));
        currents.push(b.inductor(source, port, 20e-12));
        ports.push(port);
    }
    let plane = side * side;
    let mesh: Vec<_> = (0..4 * plane).map(|i| b.node(&format!("x{i}"))).collect();
    for (i, &v) in mesh.iter().enumerate() {
        if !i.is_multiple_of(side) {
            b.resistor(v, mesh[i - 1], 40.);
        }
        if i % plane >= side {
            b.resistor(v, mesh[i - side], 60.);
        }
        if i >= plane {
            b.capacitor(v, mesh[i - plane], 1e-15);
        }
        if count == 1 {
            b.capacitor(v, GROUND, 0.25e-15);
            b.resistor(v, ports[0], 50.);
        } else {
            b.capacitor(v, GROUND, (2 + i % 5) as f64 * 1e-15);
            b.resistor(v, GROUND, 200.);
            if i.is_multiple_of(side) || i % side == side - 1 {
                // Identical taps force a rank-deficient starting panel.
                if count == 2 {
                    for &port in &ports {
                        b.resistor(v, port, 50.);
                    }
                } else {
                    b.resistor(v, ports[i / side % count], 50.);
                }
            }
        }
    }
    let mut circuit = b.build()?;
    circuit.set_reduced_preset(Some(if modal {
        ReducedPreset::Mx {
            reference_max_step: 2. * DT,
        }
    } else {
        ReducedPreset::Ax
    }));
    let mut sim = Simulator::new(
        circuit,
        Config {
            method: Method::BackwardEuler,
            initial_step: DT,
            max_step: DT,
            adaptive: false,
            reduced_newton: true,
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    let mut trace = Trace {
        ports: vec![],
        bits: vec![],
    };
    for _ in 0..steps {
        let (step, _) = sim.step(16. * DT)?;
        trace
            .ports
            .extend(ports.iter().chain(&currents).map(|v| sim.x[v.0]));
        trace
            .bits
            .extend([step.start, step.middle, step.end].map(f64::to_bits));
        trace.bits.extend(
            step.stage
                .iter()
                .chain(&*sim.x)
                .chain(sim.accepted_charge())
                .chain(sim.accepted_qdot())
                .map(|x| x.to_bits()),
        );
        trace.bits.push(sim.trajectory_hash);
    }
    assert_eq!(sim.circuit.newton_timing().condense_fallbacks, 0);
    // A reduced interior cannot be observed as a physical voltage.
    assert_eq!(sim.circuit.node("x0").is_none(), modal);
    Ok(trace)
}

#[test]
fn lanczos_3d_accuracy_and_worker_parity() -> Result<()> {
    let mut reference = vec![];
    for (side, count) in [(17, 1), (17, 2), (17, 5), (33, 9)] {
        let exact = run(side, count, 1, false, 8)?;
        let serial = run(side, count, 1, true, 8)?;
        eprintln!(
            "{count} ports, peak absolute error {:e}",
            exact
                .ports
                .iter()
                .zip(&serial.ports)
                .map(|(x, y)| (x - y).abs())
                .fold(0., f64::max)
        );
        assert!(exact.ports.iter().any(|v| v.abs() > 0.1));
        for (x, y) in exact.ports.iter().zip(&serial.ports) {
            assert!((x - y).abs() < 1e-10, "{x:e} vs {y:e}");
        }
        for workers in [4, 8] {
            let other = run(side, count, workers, true, 8)?;
            assert!(serial.bits == other.bits, "{count} ports, {workers}T");
        }
        reference.extend(serial.bits);
    }
    if std::env::var_os("LANCZOS_SAMPLE").is_some() {
        println!("WORDS {reference:?}");
    } else if let Some(base) = std::env::var_os("LANCZOS_BASELINE") {
        let (_, baseline) = sample(Path::new(&base), None);
        assert!(
            baseline == format!("{reference:?}"),
            "release trace differs"
        );
    }
    Ok(())
}

fn sample(path: &Path, workers: Option<usize>) -> (String, String) {
    let mut cmd = Command::new(path);
    cmd.args(["--exact", "--nocapture"]);
    if let Some(n) = workers {
        cmd.args(["--ignored", "paired_lanczos_setup"])
            .arg("v0490_lanczos3d_turbo::paired_lanczos_setup")
            .env("LANCZOS_SAMPLE", n.to_string());
    } else {
        cmd.arg("lanczos_3d_accuracy_and_worker_parity")
            .arg("v0490_lanczos3d_turbo::lanczos_3d_accuracy_and_worker_parity")
            .env("LANCZOS_SAMPLE", "trace");
    }
    let output = cmd.output().unwrap();
    let log = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{log}");
    let text = String::from_utf8(output.stdout).unwrap();
    let words = text
        .split_once("WORDS ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .to_owned();
    (log.into_owned(), words)
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_lanczos_setup() -> Result<()> {
    if let Ok(workers) = std::env::var("LANCZOS_SAMPLE") {
        let trace =
            StageTimings::default().measure(|| run(64, 12, workers.parse().unwrap(), true, 1))?;
        println!("WORDS {:?}", trace.bits);
        return Ok(());
    }
    let exe = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("LANCZOS_BASELINE");
    let mut reference = None;
    for workers in [1, 4, 8] {
        let mut measure = |path: &Path| {
            let (log, words) = sample(path, Some(workers));
            let seconds = log
                .split_whitespace()
                .find_map(|s| s.strip_prefix("lanczos_setup_s="))
                .unwrap_or_else(|| panic!("{log}"));
            assert!(
                *reference.get_or_insert_with(|| words.clone()) == words,
                "{workers}T differs from 1T"
            );
            seconds.parse::<f64>().unwrap() * 1e3
        };
        let Some(base) = &baseline else {
            println!("{workers}T Lanczos setup {:.6} ms", measure(&exe));
            continue;
        };
        let mut pairs = vec![];
        for i in 0..7 {
            let base = Path::new(base);
            let (before, after) = if i % 2 == 0 {
                (measure(base), measure(&exe))
            } else {
                let candidate = measure(&exe);
                (measure(base), candidate)
            };
            pairs.push((before, after, before / after));
        }
        pairs.sort_by(|x, y| x.2.total_cmp(&y.2));
        let (before, after, speedup) = pairs[3];
        println!("{workers}T Lanczos setup (median of 7 pairs) {before:.6} ms -> {after:.6} ms, {speedup:.3}x");
    }
    Ok(())
}
