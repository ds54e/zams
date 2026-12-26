//! Build this test at 405dff43 with --release --no-run and save the executable.
//! Set DEVTAB_BASELINE to its path when running the candidate with
//! flock -x /tmp/zams-bench.lock cargo test --offline --locked --release -p zams-solve \
//! --test v0490_circuits_suite -- v0490_device_tabulated_components_turbo:: --ignored --nocapture

use std::{hint::black_box, path::Path, process::Command, time::Instant};
use zams_solve::{
    BoundaryVetoReason, Circuit, CircuitBuilder, CircuitComponents, DcBoundary, DeviceEval,
    EvalPoint, LocalStamp, Node, Result, Source, TabulatedPassive, GROUND,
};

const BANKS: usize = 1024;
const WIDTH: usize = 24;
const PINS: [Node; 2] = [Node(0), GROUND];

// Two interleaved ladders per rail. Only an unobserved, fixed rail separates
// the two legs. The final three rows have no connection to any supply.
fn network() -> Result<(Circuit, Vec<Node>, CircuitComponents)> {
    let mut b = CircuitBuilder::new();
    let mut probes = vec![GROUND];
    let mut components = Vec::new();
    let mut dc_boundaries = Vec::new();
    for bank in 0..BANKS {
        let rail = b.private_node();
        let source = if bank % 4 == 0 {
            Source::Pwl(vec![(0., -1.), (1., -1.5)])
        } else {
            Source::Dc(-1.25)
        };
        let branch = b.voltage(GROUND, rail, source);
        let mut legs = [vec![], vec![]];
        let mut rows = vec![rail, branch];
        for i in 0..WIDTH {
            let p = b.private_node();
            let leg = &mut legs[i % 2];
            b.resistor(p, leg.last().copied().unwrap_or(rail), 512.);
            b.device(Box::new(TabulatedPassive::capacitor(
                [p, GROUND],
                300.,
                &[-1., 0., 1.],
                &[300.],
                &[-1., -0., 3.],
            )?));
            leg.push(p);
            rows.push(p);
        }
        probes.extend([legs[0][0], legs[1][0]]);
        if bank % 4 == 1 {
            probes.extend([branch, rail, rail]);
        }
        if bank % 4 < 2 {
            components.push(rows);
        } else {
            dc_boundaries.push(DcBoundary {
                rail,
                branch,
                voltage: 1.25,
            });
            components.extend(legs);
        }
    }
    let a = b.private_node();
    let isolated = b.private_node();
    let z = b.private_node();
    b.resistor(z, a, 128.);
    components.extend([vec![a, z], vec![isolated]]);
    Ok((
        b.build()?,
        probes,
        CircuitComponents {
            components,
            dc_boundaries,
        },
    ))
}

fn evaluate(d: &TabulatedPassive, v: f64, out: &mut LocalStamp) {
    d.evaluate(
        &EvalPoint {
            x: &[v, 0.],
            time: 0.,
            tran: true,
            init_lim: false,
            enable_lim: false,
        },
        out,
    );
}

fn words(out: &LocalStamp) -> [u64; 12] {
    assert!(out.dq_dt.is_empty());
    let mut bits = [0; 12];
    for (dst, src) in [(0, &out.f), (2, &out.q), (4, &out.jf), (8, &out.jq)] {
        assert_eq!(src.len(), if dst < 4 { 2 } else { 4 });
        for (i, x) in src.iter().enumerate() {
            bits[dst + i] = x.to_bits();
        }
    }
    bits
}

// Independent linear scan, retaining the release's operation order and FMA.
// Test the knot and its immediate neighbors, including both signed zeros.
fn check_table(axis: &[f64], values: &[f64], charge: bool) -> Result<()> {
    let make = if charge {
        TabulatedPassive::capacitor
    } else {
        TabulatedPassive::resistor
    };
    let d = make(PINS, 300., axis, &[300.], values)?;
    let mut knots = Vec::new();
    assert_eq!(d.hb_voltage_regions(&mut knots), Some(PINS));
    assert_eq!(knots, axis);
    let mut stamp = LocalStamp::default();
    stamp.clear(5);
    stamp.dq_dt.push(1.);
    let last = axis.len() - 1;
    let slope = |i: usize| (values[i + 1] - values[i]) / (axis[i + 1] - axis[i]);
    let mut corners = Vec::new();
    d.charge_corners(&mut corners);
    let expected: Vec<_> = (1..last)
        .filter(|&i| slope(i - 1) != slope(i))
        .map(|i| (PINS[0], PINS[1], axis[i]))
        .collect();
    assert_eq!(corners, expected);
    let biases = axis.iter().flat_map(|&x| [x.next_down(), x, x.next_up()]);
    for v in biases
        .chain([-12., -0., 0., 0.13, 1.25, 12.])
        .filter(|v| v.is_finite())
    {
        let i = axis.iter().rposition(|&x| x <= v).unwrap_or(0);
        let held = !charge && (v < axis[0] || v > axis[last]);
        let dy = if held { 0. } else { slope(i.min(last - 1)) };
        let y = if held || v == axis[i] {
            values[i]
        } else {
            dy.mul_add(v - axis[i], values[i])
        };
        let (f, g, q, c) = if charge {
            (0., 0., y, dy)
        } else {
            let current = v / y;
            (current, (1. - current * dy) / y, 0., 0.)
        };
        evaluate(&d, v, &mut stamp);
        let expected = [f, -f, q, -q, g, -g, -g, g, c, -c, -c, c];
        assert_eq!(words(&stamp), expected.map(f64::to_bits), "bias {v}");
        for rising in [false, true] {
            let tangent = (charge && i > 0 && i < last && v == axis[i])
                .then(|| slope(if rising { i } else { i - 1 }).to_bits());
            assert_eq!(d.outgoing_capacitance(v, rising).map(f64::to_bits), tangent);
        }
    }
    stamp.clear(2);
    assert_eq!(words(&stamp), [0; 12]);
    Ok(())
}

fn edges() -> Result<()> {
    let make = |x: &[f64], t: &[f64], y: &[f64]| TabulatedPassive::capacitor(PINS, 300., x, t, y);
    let x = &[0., 1.];
    for axis in [
        &[][..],
        &[1.],
        &[1., 1.],
        &[2., 1.],
        &[0., f64::NAN],
        &[0., f64::INFINITY],
    ] {
        assert!(make(axis, &[300.], axis).is_err());
    }
    for t in [
        &[][..],
        &[300., 200.],
        &[300., 300.],
        &[300., f64::INFINITY],
    ] {
        assert!(make(x, t, &[0., 1., 0., 1.]).is_err());
    }
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let y = &[1., 2., 1., bad];
        assert!(make(x, &[300., 310.], y).is_err());
        assert!(TabulatedPassive::resistor(PINS, 300., x, &[300., 310.], y).is_err());
    }
    assert!(make(x, &[300.], &[1., 0.]).is_err());
    assert!(make(x, &[300.], &[-f64::MAX, f64::MAX]).is_err());
    assert!(TabulatedPassive::resistor(PINS, 300., x, &[300.], &[1., 0.]).is_err());
    check_table(x, &[-0., 2.], true)?;
    check_table(&[-1., 0., 1.], &[1., 5., 2.], false)?;
    check_table(&[-1., 0., 0.1, 1.], &[-1., -0., 2., 4.], true)?;
    let axis = &[-3., -1.3, -0.02, 0., 0.001, 2.8, 3.];
    check_table(axis, &[-5., -4., -1., -0., 1., 1., 2.], true)?;
    check_table(axis, &[70., 36., 31., 52., 51., 100., 110.], false)?;
    // The full span can overflow, or its reciprocal can overflow, even
    // though all the individual segments and slopes are representable.
    check_table(
        &[-f64::MAX, -1., 0., 1., f64::MAX],
        &[-2., -1., -0., 1., 2.],
        true,
    )?;
    let tiny = [0., 1., 2., 3., 4.].map(|i| i * f64::from_bits(1));
    check_table(&tiny, &tiny, true)?;
    let empty = CircuitBuilder::new().build()?;
    assert!(empty.connected_components(&[GROUND])?.components.is_empty());
    assert!(empty.connected_components(&[Node(0)]).is_err());
    Ok(())
}

fn devices() -> Result<Vec<TabulatedPassive>> {
    let mut templates = Vec::new();
    // Include a clustered axis and a decimal grid alongside binary grids.
    for n in [8, 32, 100, 128] {
        let axis: Vec<_> = (0..=n)
            .map(|i| i as f64 / n as f64)
            .map(|x| if n == 32 { x * x } else { x })
            .collect();
        let data: Vec<_> = axis.iter().map(|x| 5. + x + x * x).collect();
        let temperatures = [290., 320.];
        let table: Vec<_> = data
            .iter()
            .copied()
            .chain(data.iter().map(|x| x * 2.))
            .collect();
        for make in [TabulatedPassive::capacitor, TabulatedPassive::resistor] {
            templates.push(make(PINS, 300., &axis, &temperatures, &table)?);
        }
    }
    Ok(templates
        .iter()
        .cycle()
        .take(BANKS * WIDTH)
        .cloned()
        .collect())
}

fn bias(i: usize, step: usize) -> f64 {
    ((i * 73 + step * 17) % 1152) as f64 / 1024. - 0.0625
}

// On [a, b] the secant of x² is (a+b)x-ab. Interpolating the
// temperature rows at 300 K scales the entire polynomial by 4/3.
fn check_accuracy(devices: &[TabulatedPassive], stamps: &[[u64; 12]]) {
    let mut axis = Vec::new();
    for (i, (d, stamp)) in devices.iter().zip(stamps).enumerate() {
        axis.clear();
        assert_eq!(d.hb_voltage_regions(&mut axis), Some(PINS));
        let v = bias(i, 0);
        let j = axis
            .iter()
            .rposition(|&x| x <= v)
            .unwrap_or(0)
            .min(axis.len() - 2);
        let (a, b) = (axis[j], axis[j + 1]);
        let x = if d.has_nonlinear_charge() {
            v
        } else {
            v.clamp(0., 1.)
        };
        let y = (5. + (1. + a + b) * x - a * b) * (4. / 3.);
        let slope = if x == v { (1. + a + b) * (4. / 3.) } else { 0. };
        let (row, value, jac, tangent) = if d.has_nonlinear_charge() {
            (2, y, 8, slope)
        } else {
            (0, v / y, 4, (y - v * slope) / (y * y))
        };
        assert!(
            (f64::from_bits(stamp[row]) - value).abs() < 1e-11,
            "value {i}"
        );
        assert!(
            (f64::from_bits(stamp[jac]) - tangent).abs() < 1e-11,
            "tangent {i}"
        );
    }
}

fn snapshot(
    c: &Circuit,
    probes: &[Node],
    expected: &CircuitComponents,
    devices: &[TabulatedPassive],
    workers: usize,
) -> Result<Vec<u64>> {
    c.set_osdi_workers(workers);
    let mut stamps = vec![[0; 12]; devices.len()];
    let width = devices.len() / workers;
    std::thread::scope(|scope| {
        for (lane, chunk) in stamps.chunks_mut(width).enumerate() {
            scope.spawn(move || {
                let mut stamp = LocalStamp::default();
                for (offset, dst) in chunk.iter_mut().enumerate() {
                    let i = lane * width + offset;
                    evaluate(&devices[i], bias(i, 0), &mut stamp);
                    *dst = words(&stamp);
                }
                let actual = c.connected_components(probes).unwrap();
                assert_eq!(&actual, expected);
                for b in actual.dc_boundaries {
                    assert_eq!(b.voltage.to_bits(), 1.25f64.to_bits());
                }
            });
        }
    });
    check_accuracy(devices, &stamps);
    let mut x = c.initial();
    for (i, v) in x.iter_mut().enumerate() {
        *v = bias(i, 1);
    }
    let q = c.charges(&x)?;
    let flow = c.flow(0.25, &x)?;
    for bank in 0..BANKS {
        let rail = bank * (WIDTH + 2);
        let supply = if bank % 4 == 0 { 1.125 } else { 1.25 };
        assert!((flow[rail + 1] - (supply - x[rail])).abs() < 1e-11);
        for i in rail + 2..rail + 2 + WIDTH {
            let expected = if x[i] < 0. { x[i] } else { 3. * x[i] };
            assert!((q[i] - expected).abs() < 1e-11);
        }
    }
    let mut bits = stamps.into_iter().flatten().collect::<Vec<_>>();
    bits.extend(q.into_iter().chain(flow).map(f64::to_bits));
    for d in &devices[..8] {
        bits.push(d.checkpoint_fingerprint().unwrap());
        bits.push(u64::from(d.allows_dc_prediction()));
    }
    Ok(bits)
}

#[test]
fn stamps_and_components_zero_ulp() -> Result<()> {
    edges()?;
    let (c, probes, expected) = network()?;
    let report = c.island_report(&probes)?;
    assert_eq!(report.topology, expected);
    assert_eq!(report.vetoes.len(), BANKS / 2);
    for [moving, probed] in report.vetoes.as_chunks::<2>().0 {
        use BoundaryVetoReason::{Probed, TimeDependentSource};
        assert_eq!(moving.reasons, [TimeDependentSource]);
        assert_eq!(
            probed.reasons,
            [Probed(probed.negative), Probed(probed.branch)]
        );
    }
    assert!(c.connected_components(&[Node(c.initial().len())]).is_err());
    let devices = devices()?;
    let serial = snapshot(&c, &probes, &expected, &devices, 1)?;
    for workers in [4, 8] {
        let parallel = snapshot(&c, &probes, &expected, &devices, workers)?;
        assert_eq!(serial.len(), parallel.len());
        for (i, (a, b)) in serial.iter().zip(parallel).enumerate() {
            assert_eq!(*a, b, "{workers}T word {i}");
        }
    }
    Ok(())
}

// Measure the public APIs with construction, warmup and verification excluded.
// Reuse a two-terminal stamp just as the circuit's evaluator does.
fn batch() -> Result<()> {
    let devices = devices()?;
    let (c, probes, expected) = network()?;
    let bits = snapshot(&c, &probes, &expected, &devices, 1)?;
    let mut stamp = LocalStamp::default();
    let start = Instant::now();
    for step in 0..64 {
        for (i, device) in devices.iter().enumerate() {
            stamp.clear(2);
            evaluate(device, bias(i, step), &mut stamp);
            black_box(&stamp);
        }
    }
    let tab = start.elapsed().as_nanos();
    let start = Instant::now();
    for _ in 0..64 {
        black_box(c.connected_components(&probes)?);
    }
    let graph = start.elapsed().as_nanos();
    if std::env::var_os("DEVTAB_SAMPLE").is_some() {
        println!("DEVTAB {tab} {graph} {bits:x?}");
    } else {
        println!(
            "Standalone tabulated {:.3} ms, components {:.3} ms. Set DEVTAB_BASELINE for pairs.",
            tab as f64 / 1e6,
            graph as f64 / 1e6
        );
    }
    Ok(())
}

fn sample(exe: &Path) -> ([u128; 2], String) {
    let output = Command::new(exe)
        .args(["--ignored", "--exact", "paired_release", "--nocapture"])
        .arg("v0490_device_tabulated_components_turbo::paired_release")
        .env_remove("DEVTAB_BASELINE")
        .env("DEVTAB_SAMPLE", "1")
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let text = String::from_utf8(output.stdout).unwrap();
    let mut fields = text
        .split_once("DEVTAB ")
        .unwrap()
        .1
        .lines()
        .next()
        .unwrap()
        .splitn(3, ' ');
    let times = std::array::from_fn(|_| fields.next().unwrap().parse().unwrap());
    (times, fields.next().unwrap().to_owned())
}

#[test]
#[ignore = "paired release benchmark"]
fn paired_release() -> Result<()> {
    let Some(base) = std::env::var_os("DEVTAB_BASELINE") else {
        return batch();
    };
    let current = std::env::current_exe().unwrap();
    let mut pairs = [Vec::new(), Vec::new()];
    for round in 0..7 {
        let ((before, a), (after, b)) = if round % 2 == 0 {
            (sample(Path::new(&base)), sample(&current))
        } else {
            let candidate = sample(&current);
            (sample(Path::new(&base)), candidate)
        };
        assert!(
            a == b,
            "baseline and candidate words differ in round {round}"
        );
        for i in 0..2 {
            pairs[i].push((before[i], after[i], before[i] as f64 / after[i] as f64));
        }
    }
    for (name, mut results) in ["tabulated", "components"].into_iter().zip(pairs) {
        results.sort_by(|a, b| a.2.total_cmp(&b.2));
        let (before, after, speedup) = results[results.len() / 2];
        println!("{name}, 64 sweeps, median of 7 pairs: baseline {:.6} ms, optimized {:.6} ms, {speedup:.3}×",
            before as f64 / 1e6, after as f64 / 1e6);
    }
    Ok(())
}
