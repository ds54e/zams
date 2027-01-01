//! Build the standalone test with `cargo test --release -p zams-solve --test
//! v0490_profiling_grid_turbo --no-run` against 405dff43 and save the executable.
//! Set PROFILE_GRID_BASELINE to its path and run the candidate with
//! `flock -x /tmp/zams-bench.lock cargo test --offline --locked --release
//! -p zams-solve --test v0490_analysis_suite -- v0490_profiling_grid_turbo:: --ignored --nocapture`.
use std::{hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{
    linear::Backend,
    profiling::{Other, Stage, StageTimings},
    BranchPool, CircuitBuilder, Node, Result, Source, SweepGrid, Switch, GROUND,
};

fn number(s: &str) -> Result<f64> {
    Ok(s.parse().unwrap())
}

fn contact(p: Node, control: Node) -> Switch {
    Switch {
        p,
        n: GROUND,
        control: Some((control, GROUND)),
        ron: 1.,
        roff: 2.,
        threshold: 0.,
        hysteresis: -1.,
        on: false,
    }
}

// Pin tanh(z / (1 - z²)) for the positive half of the 1/8 grid.
// Each binary64 value is within one ULP of the 140-digit reference at
// the rounded argument. Check the derivative independently with sech².
fn reference(z: f64) -> (f64, f64) {
    if z.abs() >= 1. {
        return (if z > 0. { 1. } else { 0. }, 0.);
    }
    let a = 1. - z * z;
    const TANH: [f64; 8] = [
        0.,
        0.12630596245172943,
        0.2605204458355026,
        0.41062573932867275,
        0.5827829453479101,
        0.7721541975666973,
        0.9371712579368597,
        0.9988569911528391,
    ];
    let t = TANH[(8. * z.abs()) as usize].copysign(z);
    let df = 0.5 * (1. - t * t) * (1. + z * z) / (a * a);
    let analytical = 0.5 * (1. + z * z) / (a * (z / a).cosh()).powi(2);
    assert!((df - analytical).abs() < 2e-14);
    (0.5 * (1. + t), df)
}

fn trace(workers: usize, profile: bool) -> Result<Vec<Vec<u64>>> {
    let mut grid = SweepGrid::default();
    for axis in [
        "PARAM R LIST 0.125 1",
        "oct param c 1e-12 4e-12 1",
        "param control -1.25 1.25 0.125",
    ] {
        assert!(grid.take_card(".step", axis, number)?);
    }
    assert_eq!(grid.point_count(), 2 * 3 * 21);
    BranchPool::map_sweep(
        grid.point_count(),
        workers,
        || Ok(StageTimings::default()),
        |timings, index| {
            let point = grid.coordinates(index)?;
            let [r, c, z] = ["r", "c", "control"].map(|k| point[k]);
            assert_eq!(r, [0.125, 1.][index / 63]);
            assert_eq!(c, [1e-12, 2e-12, 4e-12][index / 21 % 3]);
            assert_eq!(z, (index % 21) as f64 / 8. - 1.25);
            // A 2x2 RC supply mesh with a switched load at the far corner.
            let mut b = CircuitBuilder::new();
            let [a, u, v, p, control] = ["a", "u", "v", "p", "ctrl"].map(|s| b.node(s));
            b.voltage(a, GROUND, Source::Dc(1.));
            b.voltage(control, GROUND, Source::Dc(z));
            for (from, to) in [(a, u), (a, v), (u, p), (v, p)] {
                b.resistor(from, to, r);
            }
            for node in [a, u, v, p] {
                b.capacitor(node, GROUND, c);
            }
            let row = if index % 2 == 0 {
                b.switch(contact(p, control));
                p
            } else {
                b.branch_switch(contact(p, control)).1
            };
            let circuit = b.build()?;
            circuit.set_osdi_workers(workers);
            let mut x = circuit.initial();
            for node in [a, u, v, p] {
                x[node.0] = 1.;
            }
            x[control.0] = z;
            let (g, q) = circuit.jacobians(0., &x)?;
            let residual = circuit.dc_residual(0., &x)?;
            let (f, df) = reference(z);
            assert_eq!(residual[row.0].to_bits(), (0.5 + 0.5 * f).to_bits());
            assert_eq!(g.get(row.0, control.0).to_bits(), (0.5 * df).to_bits());
            assert_eq!(q.get(p.0, p.0).to_bits(), c.to_bits());
            let solve = || circuit.dc(0., &Backend::Auto);
            let dc = if profile {
                timings.measure(solve)
            } else {
                solve()
            }?;
            let other = [
                Other::InverseNorm1,
                Other::SnapshotRestore,
                Other::PhysicalFlow,
                Other::EndpointCopy,
                Other::EndpointSample,
                Other::TrajectoryHash,
                Other::IntegrateMisc,
            ];
            assert_eq!(
                timings.elapsed(Stage::Other),
                other.into_iter().map(|s| timings.other_elapsed(s)).sum()
            );
            let mut bits = vec![r.to_bits(), c.to_bits(), z.to_bits()];
            bits.extend(dc.into_iter().chain(residual).map(f64::to_bits));
            for matrix in [g, q] {
                for i in 0..matrix.dim() {
                    for j in 0..matrix.dim() {
                        bits.push(matrix.get(i, j).to_bits());
                    }
                }
            }
            Ok(bits)
        },
    )
}

fn grid_edges() -> Result<()> {
    let mut grid = SweepGrid::default();
    assert!(grid.coordinates(0)?.is_empty());
    assert!(grid.coordinates(1).is_err());
    for axis in [
        "r list",
        "r 1 2 0",
        "oct c 1 2 0",
        "r list 1 NaN",
        "c list inf",
        "r 0 1000000 1",
        "dec c 1 10 1000000",
        "oct c 1 2 1000000",
    ] {
        assert!(grid.take_card(".step", axis, number).is_err(), "{axis}");
        assert!(grid.axes().is_empty());
        assert_eq!(grid.point_count(), 1);
    }
    assert!(grid.take_card(".temp", "27 -273.15", number).is_err());
    grid.take_card(".temp", "27 85", number)?;
    grid.take_card(".STEP", "param R LIST -0 0 0", number)?;
    assert!(grid.take_card(".step", "r list 4", number).is_err());
    assert_eq!(grid.point_count(), 6);
    assert_eq!(grid.coordinates(3)?["r"].to_bits(), (-0.0f64).to_bits());
    assert_eq!(grid.coordinates(4)?["r"].to_bits(), 0);
    assert_eq!(grid.coordinates(5)?["temp"], 85.);
    assert!(grid.coordinates(6).is_err());

    // The full product is never allocated. A rejected axis leaves the
    // previous shape and the last valid coordinate intact.
    let mut grid = SweepGrid::default();
    for i in 0..usize::BITS - 1 {
        grid.take_card(".step", &format!("p{i} list 1,2"), number)?;
    }
    let count = 1usize << (usize::BITS - 1);
    assert!(grid
        .take_card(".step", "overflow list 1 2", number)
        .is_err());
    assert_eq!(grid.point_count(), count);
    let last = grid.coordinates(count - 1)?;
    assert_eq!(last.len(), usize::BITS as usize - 1);
    assert!(last.values().all(|&x| x == 2.));
    Ok(())
}

#[test]
fn profiled_switch_grid_zero_ulp() -> Result<()> {
    grid_edges()?;
    let expected = trace(1, false)?;
    for workers in [1, 4, 8] {
        let actual = trace(workers, true)?;
        assert_eq!(actual.len(), expected.len());
        for (i, row) in actual.iter().enumerate() {
            assert_eq!(row, &expected[i], "{workers}T point {i}");
        }
    }
    Ok(())
}

fn sample() -> Result<()> {
    let mut timings = StageTimings::default();
    let start = Instant::now();
    for _ in 0..200_000 {
        timings.measure(|| black_box(()));
    }
    let sessions = start.elapsed().as_nanos();
    black_box(timings);

    let mut b = CircuitBuilder::new();
    let p = b.node("load");
    let ctrl = b.node("ctrl");
    for _ in 0..128 {
        b.switch(contact(p, ctrl));
    }
    let circuit = b.build()?;
    let mut x = circuit.initial();
    x[p.0] = 1.;
    let start = Instant::now();
    for i in 0..8192 {
        x[ctrl.0] = (i % 256) as f64 / 64. - 2.;
        black_box(circuit.dc_residual(0., &x)?);
    }
    let switches = start.elapsed().as_nanos();

    let list = format!("param r list {}", "0.125 1 4.5 10 ".repeat(512));
    let start = Instant::now();
    for _ in 0..1024 {
        let mut grid = SweepGrid::default();
        grid.take_card(".step", black_box(&list), number)?;
        black_box(grid);
    }
    let lists = start.elapsed().as_nanos();
    println!("SAMPLE {sessions} {switches} {lists}");
    if std::env::var_os("PROFILE_GRID_WORDS").is_some() {
        println!("WORDS {:x?}", trace(1, false)?);
    } else {
        println!("Standalone sample in ns (sessions, switches, lists). Set PROFILE_GRID_BASELINE to compare builds.");
    }
    Ok(())
}

fn run(binary: &Path) -> ([u128; 3], String) {
    let output = Command::new(binary)
        .env_remove("PROFILE_GRID_BASELINE")
        .env("PROFILE_GRID_WORDS", "1")
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "v0490_profiling_grid_turbo::paired_release_benchmark",
            "--nocapture",
        ])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8(output.stdout).unwrap();
    let mut times = stdout.split_once("SAMPLE ").unwrap().1.split_whitespace();
    let words = stdout
        .split_once("WORDS ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap();
    (
        std::array::from_fn(|_| times.next().unwrap().parse().unwrap()),
        words.to_owned(),
    )
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_release_benchmark() -> Result<()> {
    let Some(base) = std::env::var_os("PROFILE_GRID_BASELINE") else {
        return sample();
    };
    let base = Path::new(&base);
    let current = std::env::current_exe().unwrap();
    let mut samples = [Vec::new(), Vec::new(), Vec::new()];
    for n in 0..8 {
        let (before, after) = if n % 2 == 0 {
            (run(base), run(&current))
        } else {
            let new = run(&current);
            (run(base), new)
        };
        assert!(before.1 == after.1, "release and candidate words differ");
        if n != 0 {
            for (i, pairs) in samples.iter_mut().enumerate() {
                let (a, b) = (before.0[i], after.0[i]);
                assert!(a > 0 && b > 0, "timer did not advance");
                pairs.push((a, b, a as f64 / b as f64));
            }
        }
    }
    for (name, mut pairs) in ["sessions", "switches", "lists"].into_iter().zip(samples) {
        pairs.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (a, b, speedup) = pairs[pairs.len() / 2];
        println!(
            "{name} median of 7 pairs, baseline {:.6} ms, optimized {:.6} ms, {speedup:.3}×",
            a as f64 / 1e6,
            b as f64 / 1e6
        );
    }
    Ok(())
}
