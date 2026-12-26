//! Build this target in release mode on 405dff43 and on the candidate.
//! Save the first test executable and set V0490_BASELINE to its path when
//! running the suite with `v0490_noise_capacitance_energy_turbo:: --ignored
//! --nocapture`. The child inherits affinity.
//! All bit comparisons are local to the host and use the same Rust toolchain.
use std::{
    f64::consts::TAU,
    fmt::Write,
    hint::black_box,
    time::{Duration, Instant},
};
use zams_solve::{
    floquet::{PeriodicOrbit, WarmStart},
    linear::Backend,
    parse_netlist, CircuitBuilder, Config, Method, Simulator, GROUND,
};

fn close(value: f64, expected: f64) {
    assert!(
        (value / expected - 1.).abs() < 1e-10,
        "{value:e} vs {expected:e}"
    );
}

fn spectrum(workers: usize, large: bool, words: &mut Vec<u64>) -> Duration {
    // Independent parallel sources have equivalent R = 1024 ohms.
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    let r = 1024.;
    let c = 1e-12;
    b.named_current(
        "i",
        GROUND,
        x,
        zams_solve::Source::Dc(0.),
        Default::default(),
    )
    .unwrap();
    for _ in 0..128 {
        b.resistor(x, GROUND, 128. * r);
    }
    b.capacitor(x, GROUND, c);
    let circuit = b.build().unwrap();
    let grid: Vec<_> = (0..if large { 8192 } else { 72 })
        .map(|i| (1 + (i * 43) % 67) as f64 * 1e7)
        .collect();
    let sweep = |grid: &[f64], w| {
        circuit
            .noise_sweep_with_workers(grid, (x, GROUND), "i", w, &Backend::Auto)
            .unwrap()
    };
    let start = Instant::now();
    let points = sweep(&grid, workers);
    let elapsed = start.elapsed();
    assert_eq!(points.len(), grid.len());
    let thermal = 4. * 1.380649e-23 * 300.15 * r;
    for (p, f) in points.iter().zip(grid) {
        assert_eq!(p.frequency_hz, f);
        close(p.output_psd, thermal / (1. + (TAU * f * r * c).powi(2)));
        close(p.input_psd, thermal / (r * r));
        let bits = |q: &zams_solve::NoisePoint| {
            [q.frequency_hz, q.output_psd, q.input_psd].map(f64::to_bits)
        };
        if !large {
            assert_eq!(bits(p), bits(&sweep(&[f], 1)[0]));
        }
        words.extend(bits(p));
    }
    elapsed
}

fn transient(workers: usize, large: bool, words: &mut Vec<u64>) -> Duration {
    // Binary step lengths exercise shared and divergent Wiener subintervals.
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    b.capacitor(x, GROUND, 1e-12);
    for i in 0..32 {
        b.resistor(x, GROUND, 32000. + i as f64);
    }
    let h = 2f64.powi(-40);
    let cfg = Config {
        method: Method::SpiceTrap,
        white_noise_seed: Some(5461),
        osdi_workers: workers,
        initial_step: h,
        max_step: h,
        adaptive: false,
        ..Config::default()
    };
    let mut sim = Simulator::new(b.build().unwrap(), cfg, vec![], true).unwrap();
    let steps = if large { 4096 } else { 64 };
    let start = Instant::now();
    for i in 1..=steps {
        sim.advance(i as f64 * h).unwrap();
        words.push(sim.voltage(x).to_bits());
    }
    let elapsed = start.elapsed();
    assert!(sim.voltage(x).is_finite() && sim.voltage(x) != 0.);
    elapsed
}

const CAP: f64 = 1e-12;

// A floating plate array. The path through each of the other plates
// contributes CAP/2 in parallel with the signed edge from 0 to 1.
fn plates(n: usize, signed: f64) -> CircuitBuilder {
    let mut b = CircuitBuilder::new();
    let nodes: Vec<_> = (0..n).map(|_| b.private_node()).collect();
    for i in 1..n {
        for j in 0..i {
            b.capacitor(nodes[i], nodes[j], if i == 1 { signed } else { CAP });
        }
    }
    b
}

fn capacitance(workers: usize, large: bool, words: &mut Vec<u64>) -> Duration {
    let n = if large { 144 } else { 24 };
    let v: Vec<_> = (0..n).map(|i| i as f64 / n as f64).collect();
    let mut elapsed = Duration::ZERO;
    for _ in 0..if large { 5 } else { 1 } {
        let b = plates(n, -0.5 * CAP);
        let start = Instant::now();
        let c = b.build().unwrap();
        c.set_osdi_workers(workers);
        let diag = c.node_capacitances(0., &v).unwrap();
        let q = c.charges(&v).unwrap();
        elapsed += start.elapsed();
        assert_eq!((diag.len(), q.len()), (n, n));
        assert!(q.iter().sum::<f64>().abs() < 1e-10 * CAP);
        let mut stored = 0.;
        for i in 0..n {
            close(diag[i], (n as f64 - if i < 2 { 2.5 } else { 1. }) * CAP);
            for j in 0..i {
                let weight = if i == 1 { -0.5 * CAP } else { CAP };
                stored += 0.5 * weight * (v[i] - v[j]).powi(2);
            }
        }
        close(
            0.5 * v.iter().zip(&q).map(|(x, y)| x * y).sum::<f64>(),
            stored,
        );
        words.extend(diag.into_iter().chain(q).map(f64::to_bits));
    }
    elapsed
}

fn ports(workers: usize, words: &mut Vec<u64>) {
    let mut b = CircuitBuilder::new();
    let [p, q] = ["p", "q"].map(|s| b.node(s));
    b.rf_port(p, GROUND, 50., 0.).unwrap();
    b.rf_port(q, GROUND, 50., 0.).unwrap();
    b.capacitor(p, q, 2. * CAP);
    b.capacitor(q, p, -CAP);
    let c = b.build().unwrap();
    let grid = [1e8, 1e7, 1e8, 1e9];
    let points = c
        .port_sweep_with_workers(&grid, workers, &Backend::Auto)
        .unwrap();
    assert_eq!(points.len(), grid.len());
    for (point, f) in points.into_iter().zip(grid) {
        assert!(point.z.is_none()); // singular common mode
        for (i, row) in point.y.unwrap().iter().enumerate() {
            for (j, z) in row.iter().enumerate() {
                close(z.im / (TAU * f), if i == j { CAP } else { -CAP });
                words.extend([z.re, z.im].map(f64::to_bits));
            }
        }
    }
}

const PERIOD: f64 = 1. / 1024.;
fn orbit(workers: usize, loads: usize, steps: usize) -> PeriodicOrbit {
    let mut text = String::from("Vrail rail 0 2\n");
    for i in 0..loads {
        writeln!(text, "Ra{i} rail x{i} 1k\nRb{i} x{i} 0 1k\nC{i} x{i} 0 1n").unwrap();
    }
    let h = PERIOD / steps as f64;
    let cfg = Config {
        osdi_workers: workers,
        initial_step: h,
        max_step: h,
        adaptive: false,
        ..Config::default()
    };
    let mut sim = Simulator::new(parse_netlist(&text).unwrap(), cfg, vec![], true).unwrap();
    PeriodicOrbit::settle(
        &mut sim,
        WarmStart {
            period: PERIOD,
            max_periods: 2,
            atol: 1e-10,
            rtol: 1e-10,
        },
    )
    .unwrap()
}

fn energy(workers: usize, large: bool, words: &mut Vec<u64>) -> Duration {
    let (loads, steps, reps) = if large { (96, 256, 4) } else { (8, 32, 1) };
    let orbit = orbit(workers, loads, steps);
    let start = Instant::now();
    for _ in 1..reps {
        black_box(orbit.cycle_energy().unwrap());
    }
    let report = orbit.cycle_energy().unwrap();
    let elapsed = start.elapsed();
    close(report.delivered_j, 0.002 * loads as f64 * PERIOD);
    assert!(report.residual < 1e-10);
    assert_eq!(report.rows.len(), 3 * loads + 2);
    words.extend([report.delivered_j, report.residual].map(f64::to_bits));
    for r in report.rows {
        if r.instance.starts_with('r') {
            close(r.flow_j, PERIOD / 1000.);
        }
        assert!(r.charge_j.abs() < 1e-10 * report.delivered_j);
        assert_eq!(r.avg_w.to_bits(), (r.total_j / PERIOD).to_bits());
        words.extend(r.instance.bytes().map(u64::from));
        words.push(r.source as u64);
        words.extend([r.flow_j, r.charge_j, r.total_j, r.avg_w].map(f64::to_bits));
    }
    elapsed
}

fn driven_energy(workers: usize, words: &mut Vec<u64>) {
    let c = parse_netlist("Vin in 0 sin(0 1 1024)\nRa in x 1k\nRb x 0 1k\nC1 x 0 100p").unwrap();
    let cfg = Config {
        osdi_workers: workers,
        initial_step: PERIOD / 2048.,
        max_step: PERIOD / 2048.,
        adaptive: false,
        ..Config::default()
    };
    let mut sim = Simulator::new(c, cfg, vec![], true).unwrap();
    let orbit = PeriodicOrbit::settle(
        &mut sim,
        WarmStart {
            period: PERIOD,
            max_periods: 4,
            atol: 1e-11,
            rtol: 1e-11,
        },
    )
    .unwrap();
    let report = orbit.cycle_energy().unwrap();
    let load = report.rows.iter().find(|r| r.instance == "rb").unwrap();
    let cap = report.rows.iter().find(|r| r.instance == "c1").unwrap();
    close(
        load.avg_w,
        0.5 / (1000. * (4. + (TAU * 1e-7 / PERIOD).powi(2))),
    );
    assert!(report.residual < 1e-10, "{report:?}");
    assert!(cap.charge_j.abs() < 1e-10 * report.delivered_j);
    for row in report.rows {
        words.extend([row.flow_j, row.charge_j, row.total_j, row.avg_w].map(f64::to_bits));
    }
}

fn run(workers: usize, large: bool) -> (Vec<u64>, [Duration; 4]) {
    let mut words = Vec::new();
    let times = [
        spectrum(workers, large, &mut words),
        transient(workers, large, &mut words),
        capacitance(workers, large, &mut words),
        energy(workers, large, &mut words),
    ];
    ports(workers, &mut words);
    driven_energy(workers, &mut words);
    (words, times)
}

fn compare(a: &[u64], b: &[u64]) {
    assert_eq!(a.len(), b.len());
    for (i, (x, y)) in a.iter().zip(b).enumerate() {
        assert_eq!(x, y, "different bits at word {i}");
    }
}

fn edge_cases() {
    let c = parse_netlist("I1 0 x 0\nR1 x 0 1k").unwrap();
    let x = c.node("x").unwrap();
    assert!(c.port_sweep(&[1.], &Backend::Auto).is_err());
    let noise =
        |grid: &[f64]| c.noise_sweep_with_workers(grid, (x, GROUND), "i1", 1, &Backend::Auto);
    assert!(noise(&[]).is_err());
    let mut bad = orbit(1, 1, 8);
    for value in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(noise(&[1., value]).is_err());
        let cfg = Config {
            white_noise_seed: Some(0),
            noise_fmax: Some(value),
            ..Config::default()
        };
        assert!(Simulator::new(c.clone(), cfg, vec![], true).is_err());
        bad.period = value;
        assert!(bad.cycle_energy().is_err());
    }
    for temp_c in ["-273.15", "-274", "NaN", "inf", "-inf"] {
        assert!(parse_netlist(&format!(".temp {temp_c}\nR1 x 0 1k")).is_err());
    }
    // The deck input is Celsius. Both zero and negative Celsius are valid.
    for temp_c in [-40., 0., 125.] {
        let c = parse_netlist(&format!(".temp {temp_c}\nI1 0 x 0\nR1 x 0 1k")).unwrap();
        let port = (c.node("x").unwrap(), GROUND);
        let point = c
            .noise_sweep_with_workers(&[1.], port, "i1", 1, &Backend::Auto)
            .unwrap()[0];
        close(
            point.output_psd,
            4. * 1.380649e-23 * (temp_c + 273.15) * 1000.,
        );
    }
    for n in [4, 24] {
        let limit = -0.5 * (n - 2) as f64 * CAP;
        assert!(plates(n, limit).build().is_ok());
        assert!(plates(n, limit * (1. + 1e-8)).build().is_err());
    }
    // The sparse 64-section series path also has exactly CAP end to end.
    for (scale, valid) in [(1., true), (1. + 1e-8, false)] {
        let mut b = CircuitBuilder::new();
        let nodes: Vec<_> = (0..=64).map(|_| b.private_node()).collect();
        for pair in nodes.windows(2) {
            b.capacitor(pair[0], pair[1], 64. * CAP);
        }
        b.capacitor(nodes[0], nodes[64], -scale * CAP);
        assert_eq!(b.build().is_ok(), valid);
    }
    // The orbit tape is private. Exercise invalid grids at its public recorder.
    let mut sim = Simulator::new(c, Config::default(), vec![], true).unwrap();
    for (until, times) in [
        (0., &[][..]),
        (1., &[0.5, 0.5]),
        (1., &[0.5, 0.1]),
        (1., &[f64::NAN]),
    ] {
        assert!(
            zams_solve::adjoint::CellTape::record(&mut sim, until, times, |_, _| vec![]).is_err()
        );
    }
}

#[test]
fn physical_balance_and_worker_parity() {
    let (reference, _) = run(1, false);
    for workers in [4, 8] {
        compare(&reference, &run(workers, false).0);
    }
    edge_cases();
}

// The parent compares every word from the actual release executables.
// No saved answers, library-specific tolerances or timing assertions.
fn sample(exe: &std::path::Path, workers: usize) -> (String, [f64; 4]) {
    let out = std::process::Command::new(exe)
        .env_remove("V0490_BASELINE")
        .env("V0490_SAMPLE", workers.to_string())
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "v0490_noise_capacitance_energy_turbo::paired_release_benchmark",
            "--nocapture",
            "--test-threads=1",
        ])
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let stdout = String::from_utf8(out.stdout).unwrap();
    let field = |key| stdout.lines().find_map(|s| s.strip_prefix(key)).unwrap();
    let ns: Vec<_> = field("ns ")
        .split_whitespace()
        .map(|s| s.parse::<f64>().unwrap())
        .collect();
    (
        field("bits ").to_owned(),
        std::array::from_fn(|i| ns[i] / 1e6),
    )
}

#[test]
#[ignore = "paired release measurements on an idle host"]
fn paired_release_benchmark() {
    let Some(base) = std::env::var_os("V0490_BASELINE") else {
        let child = std::env::var("V0490_SAMPLE").ok();
        let workers = child.as_ref().map_or(1, |s| s.parse().unwrap());
        let (bits, times) = run(workers, true);
        let [ac, noise, cap, energy] = times.map(|t| t.as_nanos());
        println!("\nns {ac} {noise} {cap} {energy}");
        if child.is_some() {
            println!("bits {bits:x?}");
        }
        return;
    };
    let exe = [
        std::path::PathBuf::from(base),
        std::env::current_exe().unwrap(),
    ];
    let (reference, _) = sample(&exe[0], 1);
    for workers in [4, 8] {
        for path in &exe {
            assert!(
                sample(path, workers).0 == reference,
                "{path:?} {workers}T differs"
            );
        }
    }
    let mut runs = [[[0.; 7]; 4]; 2];
    for i in 0..7 {
        for k in [i % 2, 1 - i % 2] {
            let (bits, ms) = sample(&exe[k], 1);
            assert!(bits == reference, "1T {:?} differs", exe[k]);
            for (series, value) in runs[k].iter_mut().zip(ms) {
                series[i] = value;
            }
        }
    }
    for (j, label) in ["AC PSD", "Wiener", "capacitance", "cycle energy"]
        .iter()
        .enumerate()
    {
        let [a, b] = runs.map(|mut case| {
            case[j].sort_by(f64::total_cmp);
            case[j][3]
        });
        println!("{label} 1T median of 7 {a:.6} -> {b:.6} ms ({:.3}x)", a / b);
    }
}
