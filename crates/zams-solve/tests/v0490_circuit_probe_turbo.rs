//! Compare ordered waveform columns against the scalar APIs from 405dff43.
//! Run timings with
//! `flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve --test v0490_circuit_probe_turbo -- --ignored --nocapture`.
#![forbid(unsafe_code)]

use std::{hint::black_box, time::Instant};
use zams_solve::{
    hash_state, linear::Backend, voltage, Circuit, CircuitBuilder, Config, Method, Mos1, MosType,
    Node, PulseWaveform, Result, Simulator, Source, FNV_OFFSET, GROUND,
};

const H: f64 = 1. / (1_u64 << 32) as f64;
const WIDTH: usize = 12;

struct Cell {
    pins: [Node; 4],
    rail: Node,
    branch: Node,
    load: Node,
    r: f64,
}

fn bank(count: usize) -> Result<(Circuit, Vec<Cell>)> {
    let mut b = CircuitBuilder::new();
    let bias = b.node("bias");
    let g = b.node("gate");
    b.named_voltage("vbias", bias, GROUND, Source::Dc(0.), Default::default())?;
    b.voltage(
        g,
        bias,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.2,
            delay: 4. * H,
            rise: 24. * H,
            width: 40. * H,
            fall: 24. * H,
            period: 128. * H,
        }),
    );
    let mut cells = Vec::new();
    for i in 0..count {
        let d = b.node(&format!("d{i}"));
        let rail = b.node(&format!("v{i}"));
        let branch = b.named_voltage(
            &format!("vs{i}"),
            rail,
            GROUND,
            Source::Dc(1.1 + (i % 7) as f64 * 0.02),
            Default::default(),
        )?;
        let (kind, s, load) = if i % 2 == 0 {
            (MosType::Nmos, GROUND, rail)
        } else {
            (MosType::Pmos, rail, GROUND)
        };
        let r = 430. + 13. * i as f64;
        b.resistor(load, d, r);
        b.capacitor(d, GROUND, 2e-12);
        let mut m = Mos1::new(kind, d, g, s, s);
        m.multiplier = 1. + (i % 3) as f64;
        m.gamma = 0.25;
        m.w = (5 + i % 11) as f64 * 1e-6;
        b.mos1(m);
        cells.push(Cell {
            pins: [d, g, s, s],
            rail,
            branch,
            load,
            r,
        });
    }
    Ok((b.build()?, cells))
}

type State = (f64, Vec<f64>);

fn sweep(c: &Circuit, bias: &[f64]) -> Result<Vec<State>> {
    Ok(c.dc_sweep_values("vbias", bias, &Backend::Auto)?
        .into_iter()
        .map(|p| (p.value, p.x))
        .collect())
}

fn transient(c: &Circuit, workers: usize, steps: usize) -> Result<Vec<State>> {
    let mut rows = Vec::with_capacity(steps + 1);
    let mut sim = Simulator::new(
        c.clone(),
        Config {
            method: Method::BackwardEuler,
            adaptive: false,
            initial_step: H,
            max_step: H,
            osdi_workers: workers,
            ..Config::default()
        },
        vec![],
        true,
    )?;
    for i in 0..=steps {
        sim.advance(i as f64 * H)?;
        rows.push((sim.time, sim.x.to_vec()));
    }
    Ok(rows)
}

// Include repeated DC points and direction changes as well as both pulse edges.
fn trace(c: &Circuit, workers: usize) -> Result<Vec<State>> {
    c.set_osdi_workers(workers);
    let mut rows = sweep(c, &[0., 0.45, 0.75, 0.75, 1.2, 0.5, 0.])?;
    rows.extend(transient(c, workers, 256)?);
    Ok(rows)
}

// Both paths have pre-bound row handles and reuse output storage. Even the
// reference evaluates the MOS bank just once per state, not once per pin.
fn scalar(c: &Circuit, cells: &[Cell], x: &[f64], out: &mut [f64]) {
    let flows = c.mos_terminal_flows(x);
    assert_eq!(flows.len(), cells.len());
    for ((cell, f), row) in cells.iter().zip(&flows).zip(out.as_chunks_mut::<WIDTH>().0) {
        let v = cell.pins.map(|p| voltage(x, p));
        let drop = voltage(x, cell.load) - v[0];
        let current = voltage(x, cell.branch);
        let power = v.iter().zip(f).fold(0., |p, (v, i)| p + v * i);
        row.copy_from_slice(&[
            v[0],
            v[1] - v[2],
            current,
            voltage(x, cell.rail) * current,
            f[0],
            drop / cell.r,
            f[1],
            f[2],
            drop * drop / cell.r,
            f[3],
            power,
            f[0],
        ]);
    }
}

fn bind<'a>(
    c: &'a Circuit,
    cells: &[Cell],
) -> Result<impl FnMut(&[f64], &mut [f64]) -> Result<()> + 'a> {
    let mut probes = c.waveform_probes();
    for (i, cell) in cells.iter().enumerate() {
        let [d, g, s, _] = cell.pins;
        let name = format!("VS{i}");
        probes.voltage(d, GROUND)?;
        probes.voltage(g, s)?;
        probes.branch_current(&name)?;
        probes.branch_power(&name)?;
        probes.mos1_current(i, 0)?;
        probes.resistor_current(i)?;
        probes.mos1_current(i, 1)?;
        probes.mos1_current(i, 2)?;
        probes.resistor_power(i)?;
        probes.mos1_current(i, 3)?;
        probes.mos1_power(i)?;
        probes.mos1_current(i, 0)?;
    }
    assert_eq!(probes.width(), cells.len() * WIDTH);
    Ok(move |x: &[f64], out: &mut [f64]| probes.sample(x, out))
}

fn same_bits(reference: &[f64], actual: &[f64], row: usize) {
    assert_eq!(actual.len(), reference.len());
    for (col, (&a, &b)) in reference.iter().zip(actual).enumerate() {
        assert!(a.is_finite());
        assert_eq!(
            a.to_bits(),
            b.to_bits(),
            "sample {row}, column {col}: {a} vs {b}"
        );
    }
}

fn edges() -> Result<()> {
    let mut b = CircuitBuilder::new();
    let [a, z, wire_end, floating] = ["a", "z", "wire_end", "floating"].map(|s| b.node(s));
    b.spice_resistor(a, z, 0.);
    b.spice_resistor(a, a, 17.);
    b.spice_resistor(z, wire_end, 0.3e-6);
    let l1 = b.named_inductor("L1", a, GROUND, 4e-6)?;
    let l2 = b.named_inductor("L2", GROUND, a, 3e-6)?;
    b.mos1(Mos1::new(MosType::Nmos, z, a, z, GROUND));
    b.mos1(Mos1::new(MosType::Pmos, GROUND, a, z, z));
    let c = b.build()?;
    let mut x = c.initial();
    let mut p = c.waveform_probes();
    p.sample(&x, &mut [])?;
    assert!(p.voltage(Node(x.len()), GROUND).is_err());
    assert!(p.branch_current("missing").is_err());
    assert!(p.branch_power("missing").is_err());
    assert!(p.mos1_current(0, 4).is_err());
    assert!(p.mos1_current(2, 0).is_err());
    assert!(p.resistor_current(3).is_err());
    assert!(p.osdi_opvar(0, "id").is_err());
    assert_eq!(p.width(), 0);
    p.voltage(GROUND, GROUND)?;
    p.voltage(a, a)?;
    p.voltage(a, GROUND)?;
    p.voltage(GROUND, z)?;
    p.voltage(z, floating)?;
    p.branch_power("l2")?;
    p.branch_current("L1")?;
    p.branch_power("L1")?;
    p.branch_current("l2")?;
    for i in [2, 0, 1, 0] {
        p.resistor_current(i)?;
        p.resistor_power(i)?;
    }
    for i in [1, 0] {
        for j in [3, 0, 2, 1, 0] {
            p.mos1_current(i, j)?;
        }
    }
    let jumper = c.spice_resistor_probe(a, z, 0.).1.unwrap();
    let wire = c.spice_resistor_probe(z, wire_end, 0.3e-6).1.unwrap();
    let mut out = vec![f64::NAN; p.width()];
    assert!(p.sample(&x[1..], &mut out).is_err());
    assert!(p.sample(&x, &mut out[1..]).is_err());
    for (row, value) in [-0., 0., 0.625, -0.125].into_iter().enumerate() {
        x[a.0] = value;
        x[z.0] = value;
        x[floating.0] = 0.25;
        x[wire_end.0] = value;
        x[jumper.0] = -0.25;
        x[wire.0] = 0.3;
        x[l1.0] = -0.125;
        x[l2.0] = 0.75;
        let f = c.mos_terminal_flows(&x);
        let mut reference = vec![
            0.,
            0.,
            value,
            0. - value,
            value - 0.25,
            (0. - value) * 0.75,
            -0.125,
            value * -0.125,
            0.75,
            0.3,
            0.3 * 0.3 / 0.3e-6_f64.recip(),
            -0.25,
            0.,
            0.,
            0.,
            -0.25,
            0.,
        ];
        for i in [1, 0] {
            reference.extend([3, 0, 2, 1, 0].map(|j| f[i][j]));
        }
        p.sample(&x, &mut out)?;
        same_bits(&reference, &out, row);
    }
    x[floating.0] = f64::NAN;
    assert!(p.sample(&x, &mut out).is_err());
    Ok(())
}

#[test]
fn multi_probe_zero_ulp() -> Result<()> {
    edges()?;
    let (c, cells) = bank(12)?;
    let width = cells.len() * WIDTH;
    let reference = trace(&c, 1)?;
    let mut baseline = vec![0.; reference.len() * width];
    let mut digest = FNV_OFFSET;
    for ((t, x), row) in reference.iter().zip(baseline.chunks_exact_mut(width)) {
        scalar(&c, &cells, x, row);
        digest = hash_state(digest, *t, row);
    }
    // Captured from the scalar release build of 405dff43. All platforms
    // also compare every time and column bit against the live reference.
    if cfg!(all(
        target_arch = "x86_64",
        target_os = "linux",
        target_env = "gnu",
        not(debug_assertions)
    )) {
        assert_eq!(digest, 0x8226_8ef6_d95d_e005);
    }
    for workers in [1, 4, 8] {
        let rows = trace(&c, workers)?;
        assert_eq!(rows.len(), reference.len());
        // Also exercise independently bound readers on disjoint time ranges,
        // even on problems where the linear solve stays below a parallel cutoff.
        let chunk = rows.len().div_ceil(workers);
        let mut results = vec![f64::NAN; baseline.len()];
        std::thread::scope(|scope| -> Result<()> {
            let jobs: Vec<_> = rows
                .chunks(chunk)
                .zip(results.chunks_mut(chunk * width))
                .map(|(range, dst)| {
                    let c = &c;
                    let cells = &cells;
                    scope.spawn(move || -> Result<()> {
                        let mut sample = bind(c, cells)?;
                        for ((_, x), out) in range.iter().zip(dst.chunks_exact_mut(width)) {
                            sample(x, out)?;
                        }
                        Ok(())
                    })
                })
                .collect();
            for job in jobs {
                job.join().unwrap()?;
            }
            Ok(())
        })?;
        for (i, ((a, _), (b, _))) in reference.iter().zip(&rows).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "time or bias at {i}");
            let range = i * width..(i + 1) * width;
            same_bits(&baseline[range.clone()], &results[range], i);
        }
    }
    Ok(())
}

fn paired(label: &str, c: &Circuit, cells: &[Cell], rows: &[State]) -> Result<()> {
    let mut sample = bind(c, cells)?;
    let mut first = vec![0.; cells.len() * WIDTH];
    let mut second = first.clone();
    for (i, (_, x)) in rows.iter().enumerate() {
        scalar(c, cells, x, &mut first);
        sample(x, &mut second)?;
        same_bits(&first, &second, i);
    }
    let mut times = [[0.; 2]; 7];
    for (trial, pair) in times.iter_mut().enumerate() {
        for side in [trial % 2, 1 - trial % 2] {
            let start = Instant::now();
            if side == 0 {
                for (_, x) in rows {
                    scalar(c, cells, black_box(x), &mut first);
                    black_box(&first);
                }
            } else {
                for (_, x) in rows {
                    sample(black_box(x), &mut second)?;
                    black_box(&second);
                }
            }
            pair[side] = start.elapsed().as_secs_f64() * 1e3;
        }
    }
    let [base, fast] = [0, 1].map(|i| {
        let mut runs = times.map(|pair| pair[i]);
        runs.sort_by(f64::total_cmp);
        runs[3]
    });
    eprintln!(
        "{label}, {} states × {} probes, median of 7 pairs, baseline {base:.6} ms, optimized {fast:.6} ms, {:.3}× speedup",
        rows.len(), first.len(), base / fast
    );
    Ok(())
}

#[test]
#[ignore = "paired release benchmark, run under flock -x /tmp/zams-bench.lock"]
fn paired_probe_sampling() -> Result<()> {
    let (c, cells) = bank(96)?;
    c.set_osdi_workers(1);
    // Generate each trace before timing either reader.
    paired("Transient", &c, &cells, &transient(&c, 1, 4096)?)?;
    let bias: Vec<_> = (0..=2048).map(|i| i as f64 * 1.2 / 2048.).collect();
    paired("DC sweep", &c, &cells, &sweep(&c, &bias)?)
}
