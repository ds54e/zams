//! Build this target in release mode against 106c1645 and save its test binary.
//! Set ADJOINT_SENS_BASELINE to that executable when running the candidate with
//! `v0490_adjoint_sens_turbo:: --ignored --nocapture`. Alternate both executables
//! under the same locks and CPU affinity. Without a baseline the ignored test
//! prints standalone timings.
use std::{fmt::Write, path::Path, process::Command, time::Instant};
use zams_solve::{
    adjoint::{AdjointTape, TransientObjective as Objective, TransientParameter as Param},
    fnv1a,
    linear::Backend,
    parse_netlist, Circuit, Complex64 as Z, Config, Method, Result, SensitivityTable, Simulator,
    FNV_OFFSET, GROUND,
};

const H: f64 = 1. / 34_359_738_368.;
const STOP: f64 = 64. * H;
const NOMINAL: [f64; 4] = [1000., 1800., 1.25e-12, 1.2];
const AXES: [&str; 4] = ["r1", "r2", "c1", "v1.dc"];

fn simulator(c: Circuit, workers: usize, method: Method) -> Result<Simulator> {
    Simulator::new(
        c,
        Config {
            method,
            adaptive: false,
            initial_step: H,
            max_step: H,
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        true,
    )
}

fn network([r1, r2, cap, dc]: [f64; 4], tran: bool, workers: usize) -> Result<Circuit> {
    let ic = if tran { ".ic v(a)=0 v(out)=0" } else { "" };
    let c = parse_netlist(&format!(
        "V1 in 0 DC {dc:e} AC 0.75
R1 in a {r1:e}
R2 a 0 {r2:e}
C1 a 0 {cap:e}
R3 a out 560
C2 out 0 0.6p
R4 out 0 4k
Rquiet q 0 5k
Cquiet q 0 1p
{ic}"
    ))?;
    c.set_osdi_workers(workers);
    Ok(c)
}

fn forward(values: [f64; 4], workers: usize) -> Result<[Z; 3]> {
    let c = network(values, false, workers)?;
    let out = c.node("out").unwrap().0;
    let dc = c.dc(0., &Backend::Sparse)?[out];
    let ac = c.map_ac_frequencies_ref(&[1e8], None, workers, &Backend::Sparse, |p| p.x[out])?[0];
    let mut sim = simulator(network(values, true, workers)?, workers, Method::TrBdf2)?;
    sim.advance(STOP)?;
    Ok([Z::new(dc, 0.), ac, Z::new(sim.x[out], 0.)])
}

fn table_bits(bits: &mut Vec<u64>, table: &SensitivityTable) {
    for (name, value) in &table.parameters {
        bits.extend([fnv1a(FNV_OFFSET, name.as_bytes()), value.to_bits()]);
    }
    for p in &table.points {
        bits.push(p.frequency_hz.unwrap_or(-1.).to_bits());
        for v in std::iter::once(&p.output).chain(&p.derivatives) {
            bits.extend([v.re.to_bits(), v.im.to_bits()]);
        }
    }
}

fn digest(bits: &[u64]) -> u64 {
    bits.iter()
        .fold(FNV_OFFSET, |h, b| fnv1a(h, &b.to_le_bytes()))
}

fn regression(workers: usize) -> Result<Vec<u64>> {
    let mut bits = Vec::new();
    let c = network(NOMINAL, false, workers)?;
    let out = c.node("out").unwrap();
    let port = (out, GROUND);
    let outputs = [port, (out, out), (out, c.node("a").unwrap()), port];
    let backend = &Backend::Sparse;
    let dc = c.dc_design(&outputs, backend)?;
    // Include repeated, nonmonotone frequencies across chunk boundaries.
    let grid: Vec<_> = (0..47).map(|i| (1 + i * 7 % 13) as f64 * 1e8).collect();
    let ac = c.ac_sensitivity(&grid, port, backend)?;
    let design = c.ac_design(grid[0], &outputs, backend)?;
    for table in [&dc, &ac, &design] {
        table_bits(&mut bits, table);
        let quiet = table
            .parameters
            .iter()
            .position(|p| p.0 == "rquiet")
            .unwrap();
        for p in &table.points {
            assert_eq!(p.derivatives[quiet], Z::default());
        }
    }
    for table in [&dc, &design] {
        let zero = &table.points[1];
        assert_eq!(zero.output, Z::default());
        assert!(zero.derivatives.iter().all(|&d| d == Z::default()));
        assert_eq!(table.points[0].derivatives, table.points[3].derivatives);
    }
    assert!(c.dc_design(&[], backend).is_err());
    assert!(c.ac_design(grid[0], &[], backend).is_err());
    assert!(c.ac_sensitivity(&[], port, backend).is_err());
    let extreme = parse_netlist("V1 a 0 DC 1 AC 1\nR1 a 0 1e-200")?;
    extreme.set_osdi_workers(workers);
    let current = (extreme.branch("v1").unwrap(), GROUND);
    for result in [
        extreme.dc_sensitivity(current, backend),
        extreme.ac_sensitivity(&grid, current, backend),
    ] {
        assert!(result.unwrap_err().to_string().contains("non-finite"));
    }
    // Large enough to split a single factorization's readouts across workers.
    let wide = ladder(workers)?;
    let ports: Vec<_> = (1..=N)
        .map(|i| (wide.node(&format!("n{i}")).unwrap(), GROUND))
        .collect();
    table_bits(&mut bits, &wide.dc_design(&ports, backend)?);
    let nonlinear =
        parse_netlist("V1 in 0 DC 0.4 AC 1\nR1 in y 1k\nD1 y 0 1e-12 0.026\nC1 y 0 1p")?;
    nonlinear.set_osdi_workers(workers);
    table_bits(
        &mut bits,
        &nonlinear.ac_sensitivity(&grid, (nonlinear.node("y").unwrap(), GROUND), backend)?,
    );

    let params = [
        "r1", "r2", "c1", "v1.dc", "r3", "c2", "r4", "Rquiet", "cquiet", "R1",
    ]
    .map(|s| Param::Primitive(s.into()));
    let mut sim = simulator(network(NOMINAL, true, workers)?, workers, Method::TrBdf2)?;
    let tape = AdjointTape::record(&mut sim, STOP)?;
    let terminal = Objective::Terminal(out);
    let (value, g) = tape.objective_gradient(terminal, &params, workers)?;
    assert_eq!(g[0].derivative.to_bits(), g[9].derivative.to_bits());
    assert_eq!(g[7].derivative, 0.);
    assert_eq!(g[8].derivative, 0.);
    let mut weights = vec![vec![0.; sim.x.len()]; tape.samples().len()];
    weights.last_mut().unwrap()[out.0] = 1.;
    let by_stage = tape.stage_gradient(&weights, &params, workers)?;
    for (a, b) in g.iter().zip(by_stage) {
        assert_eq!(a.derivative.to_bits(), b.derivative.to_bits());
        bits.extend([a.nominal.to_bits(), a.derivative.to_bits()]);
    }
    let heat = tape.backward(weights.last().unwrap())?;
    for s in heat.samples {
        bits.push(s.time.to_bits());
        bits.extend(s.state.iter().chain(&s.lambda).map(|x| x.to_bits()));
    }
    let (empty_value, empty) = tape.objective_gradient(terminal, &[], workers)?;
    assert!(empty.is_empty());
    assert_eq!(empty_value.to_bits(), value.to_bits());
    assert!(tape.objective_gradient(terminal, &[], 0).is_err());
    assert!(tape
        .objective_gradient(
            Objective::Average {
                node: out,
                t1: H,
                t2: H
            },
            &[],
            workers
        )
        .is_err());
    let (v, zero) =
        tape.objective_gradient(Objective::Differential { p: out, n: out }, &params, workers)?;
    assert_eq!(v, 0.);
    assert!(zero.iter().all(|p| p.derivative == 0.));
    assert!(tape
        .objective_gradient(
            Objective::Differential { p: out, n: out },
            &[Param::Primitive("unknown".into())],
            workers,
        )
        .is_err());
    weights[1][out.0] = f64::NAN;
    assert!(tape.stage_gradient(&weights, &[], workers).is_err());
    weights[1][out.0] = f64::MAX;
    assert!(tape.stage_gradient(&weights, &params, workers).is_err());

    // The final fractional step must not use a full-step numeric factor.
    for method in [
        Method::Gear2,
        Method::Trapezoidal,
        Method::BackwardEuler,
        Method::SpiceTrap,
    ] {
        let mut sim = simulator(network(NOMINAL, true, workers)?, workers, method)?;
        let tape = AdjointTape::record(&mut sim, STOP - 0.25 * H)?;
        let window = Objective::Average {
            node: out,
            t1: 0.5 * H,
            t2: STOP - 0.5 * H,
        };
        let (mean, gradient) = tape.objective_gradient(window, &params, workers)?;
        bits.push(mean.to_bits());
        bits.extend(gradient.iter().map(|p| p.derivative.to_bits()));
    }

    let nominal = forward(NOMINAL, workers)?;
    for (k, name) in AXES.iter().enumerate() {
        let (mut hi, mut lo) = (NOMINAL, NOMINAL);
        hi[k] *= 1. + 1e-4;
        lo[k] *= 1. - 1e-4;
        let (a, b) = (forward(hi, workers)?, forward(lo, workers)?);
        for (i, y) in [dc.points[0].output, ac.points[0].output, Z::new(value, 0.)]
            .into_iter()
            .enumerate()
        {
            assert!((y - nominal[i]).abs() < 1e-12);
            let d = if i == 2 {
                Z::new(g[k].derivative, 0.)
            } else {
                let t = [&dc, &ac][i];
                t.points[0].derivatives[t.parameters.iter().position(|p| p.0 == *name).unwrap()]
            };
            let fd = (a[i] - b[i]) * (1. / (hi[k] - lo[k]));
            assert!(
                (d - fd).abs() <= 1e-6 * fd.abs(),
                "{name} analysis {i}, {d:?} vs {fd:?}"
            );
            bits.extend([a[i].re, a[i].im, b[i].re, b[i].im].map(f64::to_bits));
        }
    }
    Ok(bits)
}

#[test]
fn adjoint_and_forward_zero_ulp() -> Result<()> {
    let reference = regression(1)?;
    for workers in [4, 8] {
        let actual = regression(workers)?;
        assert_eq!(actual.len(), reference.len());
        for (i, (a, b)) in actual.iter().zip(&reference).enumerate() {
            assert_eq!(a, b, "{workers}T word {i}");
        }
    }
    // Canonical MNA order. The nonlinear AC response can depend on libm.
    #[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
    assert_eq!(digest(&reference), 0xf683_1412_cb9d_5210);
    Ok(())
}

const N: usize = 192;

fn ladder(workers: usize) -> Result<Circuit> {
    let mut deck = String::from("V1 n0 0 DC 1 AC 1\n");
    for i in 1..=N {
        writeln!(
            deck,
            "R{i} n{} n{i} {}\nC{i} n{i} 0 {}f",
            i - 1,
            10 + i % 7,
            25 + i % 5
        )
        .unwrap();
    }
    writeln!(deck, "RL n{N} 0 8k\n.ic v(n{N})=0").unwrap();
    let c = parse_netlist(&deck)?;
    c.set_osdi_workers(workers);
    Ok(c)
}

// Exclude parsing, hashing and process startup from the solver times.
// Reuse the tape for four different objectives and all 384 ladder axes.
fn measure(workers: usize) -> Result<([u128; 5], u64)> {
    let c = ladder(workers)?;
    let params: Vec<_> = (1..=N)
        .flat_map(|i| {
            [
                Param::Primitive(format!("r{i}")),
                Param::Primitive(format!("c{i}")),
            ]
        })
        .collect();
    let ports: Vec<_> = (1..=N)
        .map(|i| (c.node(&format!("n{i}")).unwrap(), GROUND))
        .collect();
    let grid: Vec<_> = (1..=257).map(|i| i as f64 * 1e6).collect();
    let port = ports[N - 1];
    let mut bits = Vec::new();
    let start = Instant::now();
    let dc = c.dc_design(&ports, &Backend::Sparse)?;
    let dc_ns = start.elapsed().as_nanos();
    table_bits(&mut bits, &dc);
    let start = Instant::now();
    let ac = c.ac_sensitivity(&grid, port, &Backend::Sparse)?;
    let design = c.ac_design(1e8, &ports, &Backend::Sparse)?;
    let ac_ns = start.elapsed().as_nanos();
    table_bits(&mut bits, &ac);
    table_bits(&mut bits, &design);
    let mut sim = simulator(c, workers, Method::TrBdf2)?;
    let start = Instant::now();
    let tape = AdjointTape::record(&mut sim, 256. * H)?;
    let record_ns = start.elapsed().as_nanos();
    for (t, x) in tape.samples() {
        bits.push(t.to_bits());
        bits.extend(x.iter().map(|v| v.to_bits()));
    }
    let mut reverse_ns = 0;
    for (node, _) in ports.iter().rev().step_by(48) {
        let start = Instant::now();
        let (v, result) = tape.objective_gradient(Objective::Terminal(*node), &params, workers)?;
        reverse_ns += start.elapsed().as_nanos();
        bits.push(v.to_bits());
        for p in result {
            bits.extend([p.nominal.to_bits(), p.derivative.to_bits()]);
        }
    }
    let total = dc_ns + ac_ns + record_ns + reverse_ns;
    Ok(([dc_ns, ac_ns, record_ns, reverse_ns, total], digest(&bits)))
}

fn sample(binary: &Path, workers: usize) -> ([u128; 5], u64) {
    let result = Command::new(binary)
        .args([
            "--ignored",
            "--exact",
            "paired_release_benchmark",
            "v0490_adjoint_sens_turbo::paired_release_benchmark",
            "--nocapture",
        ])
        .env("ADJOINT_SENS_WORKERS", workers.to_string())
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let text = String::from_utf8(result.stdout).unwrap();
    let mut fields = text
        .split_once("SENS_SAMPLE ")
        .unwrap()
        .1
        .split_whitespace();
    (
        std::array::from_fn(|_| fields.next().unwrap().parse().unwrap()),
        fields.next().unwrap().parse().unwrap(),
    )
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_release_benchmark() -> Result<()> {
    if let Ok(count) = std::env::var("ADJOINT_SENS_WORKERS") {
        let workers = count.parse().unwrap();
        let (_, warmup) = measure(workers)?;
        let ([dc, ac, record, reverse, total], hash) = measure(workers)?;
        assert_eq!(hash, warmup);
        println!("SENS_SAMPLE {dc} {ac} {record} {reverse} {total} {hash}");
        return Ok(());
    }
    let current = std::env::current_exe().unwrap();
    let baseline = std::env::var_os("ADJOINT_SENS_BASELINE");
    for workers in [1, 4] {
        let Some(base) = &baseline else {
            println!(
                "{workers}T [DC, AC, record, reverse, total] ns and digest {:?}",
                measure(workers)?
            );
            continue;
        };
        let mut pairs = Vec::new();
        for i in 0..7 {
            let run = |bin| sample(bin, workers);
            let ((before, a), (after, b)) = if i % 2 == 0 {
                (run(Path::new(base)), run(&current))
            } else {
                let candidate = run(&current);
                (run(Path::new(base)), candidate)
            };
            assert_eq!(a, b, "{workers}T pair {i}");
            pairs.push((before, after));
        }
        for (j, label) in ["DC", "AC", "record", "reverse", "total"]
            .iter()
            .enumerate()
        {
            let ratio = |(a, b): &([u128; 5], [u128; 5])| a[j] as f64 / b[j] as f64;
            pairs.sort_by(|x, y| ratio(x).total_cmp(&ratio(y)));
            let median = &pairs[pairs.len() / 2];
            println!(
                "{workers}T {label} median of 7 pairs {} ns -> {} ns, {:.3}x",
                median.0[j],
                median.1[j],
                ratio(median)
            );
        }
    }
    Ok(())
}
