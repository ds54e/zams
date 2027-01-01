//! Round-trip gates use the released CLI and parse the serialized models.
//! Audit arrays use Rust's round-tripping decimal representation.
#[path = "../../src/characterize/cells.rs"]
mod cells;
#[path = "../../src/characterize/oracle.rs"]
mod oracle;
#[path = "../support/test_dir.rs"]
mod test_dir;

use std::{fs, path::PathBuf, process::Command};
use zams_solve::{linear::Backend, voltage, CircuitBuilder, Config, Simulator, Source, GROUND};

struct Dir(PathBuf);
impl Drop for Dir {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}
impl Dir {
    fn new() -> Self {
        Self(test_dir::create("m30"))
    }
    fn command(&self, ibis: bool, spec: &str) -> Command {
        fs::write(self.0.join("spec.toml"), spec).unwrap();
        let mut c = Command::new(env!("CARGO_BIN_EXE_zams"));
        c.current_dir(&self.0).args([
            "char",
            if ibis { "--ibis" } else { "--liberty" },
            "spec.toml",
            "--out",
            if ibis { "pad.ibs" } else { "cell.lib" },
            "--json",
        ]);
        c
    }
    fn run(&self, ibis: bool, spec: &str, threads: usize, cold: bool) -> (String, String) {
        let mut c = self.command(ibis, spec);
        c.args(["--threads", &threads.to_string(), "--audit"]);
        if cold {
            c.arg("--cold");
        }
        let result = c.output().unwrap();
        assert!(
            result.status.success(),
            "{} {}",
            String::from_utf8_lossy(&result.stderr),
            String::from_utf8_lossy(&result.stdout)
        );
        let json = String::from_utf8(result.stdout).unwrap();
        assert!(json.contains(r#""schema":"zams.result/3""#));
        assert!(json.contains(r#""status":"COMPLETED""#));
        let text =
            fs::read_to_string(self.0.join(if ibis { "pad.ibs" } else { "cell.lib" })).unwrap();
        (text, json)
    }
}
#[path = "../support/mutations.rs"]
mod mutations;

fn parse_values(s: &str) -> Option<Vec<f64>> {
    s.split([',', '[', ']', '"', '\\', ' ', '\n'])
        .filter(|v| !v.is_empty())
        .map(|x| x.parse::<f64>().ok().filter(|v| v.is_finite()))
        .collect()
}
fn values(s: &str) -> Vec<f64> {
    parse_values(s).expect("invalid numeric field")
}
fn array(s: &str, key: &str) -> Vec<f64> {
    values(s.split_once(key).unwrap().1.split_once(']').unwrap().0)
}
// Read exactly the requested array. Result/3 orders summary keys independently
// of the order in which the characterization code emits measurements.
fn audit_array<'a>(json: &'a str, key: &str) -> &'a str {
    let tail = json.split_once(&format!(r#""{key}":"#)).unwrap().1;
    let mut reader = zams_cli::cosim_config::reader::Json::new(tail, "characterization audit");
    reader.skip_value(64).unwrap();
    &tail[..tail.len() - reader.rest().len()]
}
fn records(json: &str) -> impl Iterator<Item = &str> {
    audit_array(json, "measurements").split("},{")
}
fn bits(json: &str) -> Vec<u64> {
    ["pin_charges", "measurements"]
        .into_iter()
        .flat_map(|key| audit_array(json, key).split([',', '[', ']', ':', '}', '{']))
        .filter_map(|s| s.trim().parse::<f64>().ok())
        .map(f64::to_bits)
        .collect()
}

#[path = "../support/json.rs"]
mod audit;

#[test]
fn pristine_restamps_and_reordered_workers_match_every_cold_bit() {
    let dir = Dir::new();
    for ibis in [false, true] {
        let spec = |order: usize| {
            if ibis {
                let points: Vec<_> = (0..100)
                    .map(|i| {
                        let index = match order {
                            0 => i,
                            1 => 99 - i,
                            _ => (37 * i + 11) % 100,
                        };
                        (index - 33) as f64 / 30.
                    })
                    .collect();
                format!("bias_v={points:?}")
            } else {
                format!(
                    "slews_ps = [{}]\nloads_ff = [{}]",
                    ["20,30,40", "40,30,20", "30,40,20"][order],
                    ["5,10,15", "15,10,5", "10,5,15"][order]
                )
            }
        };
        let (expected, raw) = dir.run(ibis, &spec(0), 1, true);
        let reference = bits(&raw);
        assert!(reference.len() > 1000);
        for (threads, order) in [(1, 0), (8, 1), (20, 2)] {
            let (got, json) = dir.run(ibis, &spec(order), threads, false);
            assert!(json.contains("\"fallback_builds\":0"));
            assert!(got == expected, "byte mismatch for {threads} threads");
            assert!(
                bits(&json) == reference,
                "raw bit mismatch for {threads} threads"
            );
        }
    }
}

#[test]
fn first_pushout_failure_and_decided_glitch_free_latch() {
    let edge = oracle::boundary(100, 10, |t| Ok::<_, ()>(!(11..=49).contains(&t))).unwrap();
    assert_eq!(edge, Some(50));
    for w in [
        vec![(0., 0.), (1., 0.55)],
        vec![(0., 0.), (1., 1.), (2., 0.), (3., 1.)],
        vec![(0., 0.), (4., 1.)],
    ] {
        assert!(!oracle::capture(&w, 1., true, 0., 1.));
    }
    let dir = Dir::new();
    let spec = "cell=\"LATCH\"\nslews_ps=[24]\nloads_ff=[10]\nsettle_ps=320";
    let (model, raw) = dir.run(false, spec, 1, false);
    for threads in [4, 8] {
        let (parallel, audit) = dir.run(false, spec, threads, false);
        assert_eq!(model, parallel);
        assert_eq!(bits(&raw), bits(&audit));
    }
    let data_arc = model.split_once("timing_type : combinational").unwrap().1;
    for kind in ["setup_falling", "hold_falling"] {
        let block = model.split_once(kind).unwrap().1;
        for name in ["rise_constraint", "fall_constraint"] {
            let tick = (table(block, name)[0] * 1e6).round() as i64;
            // Each production search independently re-probes the returned
            // tick and its predecessor. Rebuild the latch here with an independently stamped meter.
            let rise = name.starts_with("rise");
            let d2q = table(data_arc, if rise { "cell_rise" } else { "cell_fall" })[0] * 1e-9;
            let pass = |t| latch_probe(kind.starts_with("hold"), rise, t, d2q);
            assert!(pass(tick), "{kind} {name} {tick}");
            assert!(!pass(tick - 1), "{kind} {name} {}", tick - 1);
        }
    }
}

fn latch_probe(hold: bool, data_rise: bool, tick: i64, d2q: f64) -> bool {
    let rise = data_rise != hold;
    let ramp: f64 = 24e-12 / (0.8 - 0.2);
    let p = (4. * ramp).max(320e-12 * 0.5);
    let clk = 4. * p;
    let edge = |mid: f64, up: bool| {
        let mut f = [0., 0.2, 0.5, 0.8, 1.];
        if !up {
            f.reverse();
        }
        f.map(|v| (mid + if up { v - 0.5 } else { 0.5 - v } * ramp, v))
    };
    let run = |probe: bool| {
        let mut b = CircuitBuilder::new();
        cells::stamp(&mut b, cells::cell("LATCH").unwrap());
        let mut d = edge(3. * p, rise).to_vec();
        let mut c = edge(p, true).to_vec();
        c.extend(edge(2. * p, false));
        if probe {
            c.extend(edge(2.5 * p, true));
            if hold {
                d.extend(edge(clk + tick as f64 * 1e-15, !rise));
            } else {
                d = edge(clk - tick as f64 * 1e-15, rise).to_vec();
            }
        }
        c.extend(edge(clk, !probe));
        for (pin, w) in [
            ("vdd", Source::Dc(1.)),
            ("d", Source::Pwl(d)),
            ("clk", Source::Pwl(c)),
        ] {
            let n = b.node(pin);
            b.voltage(n, GROUND, w);
        }
        let q = b.node("q");
        let cap = b.private_node();
        b.voltage(q, cap, Source::Dc(0.));
        b.capacitor(cap, GROUND, 10e-15);
        let mut sim = Simulator::new(
            b.build().unwrap(),
            Config {
                backend: Backend::Sparse,
                reduced_newton: true,
                max_step: 1e-12,
                initial_step: 1e-12 / 8.,
                ..Default::default()
            },
            vec![],
            true,
        )
        .unwrap();
        let mut w = vec![];
        let stop = clk + p + 320e-12;
        while sim.time < stop {
            sim.step(stop).unwrap();
            if sim.time >= 2.25 * p {
                w.push((sim.time, sim.voltage(q)));
            }
        }
        w
    };
    if hold {
        let reference = oracle::crossing(&run(false), 0.5, rise).unwrap() - clk;
        oracle::capture(&run(true), 1., rise, clk, reference)
    } else {
        // Check the published transparent delay from the actual D edge.
        let data = clk - tick as f64 * 1e-15;
        oracle::capture(&run(true), 1., rise, data, d2q)
    }
}

#[test]
fn supply_energy_and_physical_ramp_at_three_loads() {
    let dir = Dir::new();
    let mut wave = vec![];
    for (lo, hi, slew, derate) in [(0.2, 0.8, 30., 1.), (0.1, 0.9, 50., 0.8)] {
        let spec =
            format!("lo={lo}\nhi={hi}\nderate={derate}\nslews_ps=[{slew}]\nloads_ff=[5,10,20]");
        let (_, json) = dir.run(false, &spec, 4, false);
        let data: Vec<_> = records(&json).map(|p| array(p, "\"raw\":[")).collect();
        for (rise, fall) in data[..3].iter().zip(&data[3..]) {
            assert!((rise[2] - 50e-12).abs() < 1e-24);
            let sum = rise[5] + fall[5] + rise[1] + rise[7] + fall[7];
            let supply = rise[6] + fall[6];
            assert!((sum - supply).abs() < supply.abs() * 1e-5);
            assert!((rise[9] - rise[10]).abs() > 1e-18);
        }
        wave.push(data);
    }
    for (a, b) in wave[0].iter().zip(&wave[1]) {
        assert!((a[3] - b[3]).abs() < 0.1e-12);
    }
}
fn scalar(s: &str, key: &str) -> f64 {
    s.split_once(key)
        .unwrap()
        .1
        .split_once(';')
        .unwrap()
        .0
        .parse()
        .unwrap()
}

fn liberty_table(s: &str, name: &str) -> Option<Vec<f64>> {
    let body = s.split_once(&format!("{name} ("))?.1;
    let numbers = parse_values(body.split_once("values (")?.1.split_once(");")?.0)?;
    (!numbers.is_empty()).then_some(numbers)
}
fn table(s: &str, name: &str) -> Vec<f64> {
    liberty_table(s, name).expect("missing or malformed Liberty table")
}
fn series(w: &[f64]) -> Vec<(f64, f64)> {
    w.as_chunks::<2>().0.iter().map(|p| (p[0], p[1])).collect()
}
fn at(w: &[(f64, f64)], t: f64) -> f64 {
    let i = w.partition_point(|p| p.0 < t);
    if i == 0 {
        return w[0].1;
    }
    if i == w.len() {
        return w[i - 1].1;
    }
    let ((x, a), (y, b)) = (w[i - 1], w[i]);
    a + (b - a) * ((t - x) / (y - x))
}

#[test]
fn emitted_ccs_matches_flat_transients_and_held_out_nldm() {
    let dir = Dir::new();
    let cells="cells=[\"INV\",\"BUF\",\"NAND2\",\"NOR2\",\"AOI21\",\"OAI21\",\"MUX2\",\"XOR2\",\"DFF\",\"LATCH\",\"PAD\"]";
    let (model, json) = dir.run(
        false,
        &format!("{cells}\nslews_ps=[18,22]\nloads_ff=[9,11]\nsettle_ps=320"),
        8,
        false,
    );
    let (_, held) = dir.run(
        false,
        &format!("{cells}\nslews_ps=[20]\nloads_ff=[10]\nsettle_ps=320"),
        8,
        true,
    );
    let report = audit::parse(&json);
    let summary = &report["summary"];
    let mut flat = records(&json);
    let mut midpoint = records(&held);
    assert_eq!(model.matches("  cell (").count(), 11);
    assert_eq!(model.matches("nom_temperature : 27;").count(), 1);
    for block in model.split("  cell (").skip(1) {
        let name = block.split_once(')').unwrap().0;
        let cell = cells::cell(name).unwrap();
        assert!(block.contains(cell.function));
        assert_eq!(
            block.matches("leakage_power ()").count(),
            match name {
                "DFF" => 8,
                "LATCH" => 6,
                _ => 1 << cell.pins.len(),
            }
        );
        assert_eq!(block.matches("direction : input;").count(), cell.pins.len());
        for pin in cell.pins {
            let input = block
                .split_once(&format!("pin ({pin}) {{ direction : input;"))
                .unwrap()
                .1
                .split_once("    }")
                .unwrap()
                .0;
            let cap = scalar(input, "capacitance : ") * 1e-12;
            assert!(cap.is_finite() && cap > 0., "{name} {pin} {cap}");
            let matches_pin = |entry: &&audit::Json| {
                entry["cell"].string() == name && entry["pin"].string() == *pin
            };
            let charge = summary["pin_charges"]
                .array()
                .iter()
                .find(matches_pin)
                .unwrap()["charge"]
                .number();
            assert!((cap * scalar(&model, "nom_voltage : ") - charge).abs() < 1e-27);
            let samples: Vec<_> = summary["measurements"]
                .array()
                .iter()
                .filter(matches_pin)
                .map(|entry| entry["raw"].at(11).abs())
                .collect();
            if samples.is_empty() {
                assert!(matches!(
                    (name, *pin),
                    ("PAD", "en") | ("DFF" | "LATCH", "d")
                ));
            } else {
                let mean = samples.iter().sum::<f64>() / samples.len() as f64;
                assert!(
                    (charge - mean).abs() < 1e-21,
                    "{name} {pin} {charge} {mean}"
                );
            }
        }
        let mut arcs = 0;
        for arc in block
            .split("      timing ()")
            .skip(1)
            .filter(|s| s.contains("output_current_rise"))
        {
            arcs += 1;
            for (edge, rise) in [("rise", true), ("fall", false)] {
                let delays = table(arc, &format!("cell_{edge}"));
                let transitions = table(arc, &format!("{edge}_transition"));
                let sampled = midpoint.next().unwrap();
                let raw = array(sampled, "\"raw\":[");
                for (values, actual) in [(&delays, raw[3]), (&transitions, raw[4])] {
                    let estimate = values.iter().sum::<f64>() * 1e-9 / 4.;
                    assert!(
                        (estimate - actual).abs() < 5e-12f64.max(actual.abs() * 0.02),
                        "{name} held-out {estimate} {actual}"
                    );
                }
                let group = arc
                    .split_once(&format!("output_current_{edge} ()"))
                    .unwrap()
                    .1;
                let mut corners = vec![];
                for (i, vector) in group.split("vector (ccs)").skip(1).take(4).enumerate() {
                    let measurement = flat.next().unwrap();
                    let raw = array(measurement, "\"raw\":[");
                    let output = series(&array(measurement, "\"output\":["));
                    let reference = vector
                        .split_once("reference_time : ")
                        .unwrap()
                        .1
                        .split_once(';')
                        .unwrap()
                        .0
                        .parse::<f64>()
                        .unwrap()
                        * 1e-9;
                    let nums = |key: &str| {
                        values(
                            vector
                                .split_once(key)
                                .unwrap()
                                .1
                                .split_once(");")
                                .unwrap()
                                .0,
                        )
                    };
                    let times = nums("index_3 (");
                    let current = nums("values (");
                    let load = nums("index_2 (")[0] * 1e-12;
                    assert_eq!(times.len(), current.len());
                    assert!((load - raw[1]).abs() < 1e-26 && (reference - raw[2]).abs() < 1e-23);
                    let mut voltage = vec![(times[0] * 1e-9, output[0].1)];
                    let mut q = 0.;
                    for j in 1..times.len() {
                        let dt = (times[j] - times[j - 1]) * 1e-9;
                        assert!(dt > 0.);
                        q += 0.5 * dt * (current[j] + current[j - 1]) * 1e-3;
                        voltage.push((times[j] * 1e-9, output[0].1 + q / load));
                    }
                    assert!((q / load - raw[8]).abs() < 0.01, "{name} charge");
                    let delay = oracle::crossing(&voltage, 0.5, rise).unwrap() - reference;
                    let nldm = delays[i] * 1e-9;
                    assert!(
                        (delay - nldm).abs() <= 0.01 * nldm.abs(),
                        "{name} {edge} {delay:e} vs {nldm:e}"
                    );
                    let mse = output
                        .iter()
                        .map(|&(t, v)| (at(&voltage, t) - v).powi(2))
                        .sum::<f64>()
                        / output.len() as f64;
                    assert!(mse.sqrt() <= 0.02, "{name} waveform RMS {}", mse.sqrt());
                    corners.push((reference, voltage));
                    if !cell.sequential() {
                        let positive = arc.contains("positive_unate");
                        let input = if positive == rise { "rise" } else { "fall" };
                        let c1 = table(arc, &format!("receiver_capacitance1_{input}"))[i];
                        let c2 = table(arc, &format!("receiver_capacitance2_{input}"))[i];
                        let total = (c1 + c2) * if positive == rise { 0.5e-12 } else { -0.5e-12 };
                        assert!((total - raw[11]).abs() < 1e-21, "{name} input charge");
                    }
                }
                assert_eq!(corners.len(), 4);
                // Bilinear reconstruction at the withheld center of this
                // rectangle. Align each vector to its own input crossing.
                let held_wave = series(&array(sampled, "\"output\":["));
                let error = held_wave
                    .iter()
                    .map(|&(t, v)| {
                        let predicted = corners
                            .iter()
                            .map(|(origin, w)| at(w, t - raw[2] + origin))
                            .sum::<f64>()
                            / 4.;
                        (v - predicted).powi(2)
                    })
                    .sum::<f64>();
                let rms = (error / held_wave.len() as f64).sqrt();
                assert!(rms <= 0.02, "{name} {edge} held-out waveform RMS {rms}");
            }
        }
        assert!(arcs > 0);
    }
    assert!(flat.next().is_none() && midpoint.next().is_none());
}

fn pad(v: f64, mask: usize) -> CircuitBuilder {
    let mut b = CircuitBuilder::new();
    let cell = cells::cell("PAD").unwrap();
    cells::stamp(&mut b, cell);
    assert_eq!((cell.logic)(mask), mask & 1 != 0);
    for (name, value) in [
        ("vdd", v),
        ("a", v * ((mask & 1) as f64)),
        ("en", v * ((mask >> 1) as f64)),
    ] {
        let n = b.node(name);
        b.voltage(n, GROUND, Source::Dc(value));
    }
    let y = b.node("y");
    b.capacitor(y, GROUND, 1e-12);
    b
}
fn flat_dc(v: f64, mask: usize, y: f64) -> f64 {
    let mut b = pad(v, mask);
    let n = b.node("y");
    let row = b.voltage(n, GROUND, Source::Dc(y));
    let state = b
        .build()
        .unwrap()
        .operating_point(None, None, &Backend::Sparse)
        .unwrap();
    -voltage(&state, row)
}

// A second, independently built fixture with two ramp knots, a finer
// integration grid and ordinary (unreduced) Newton.
fn flat_vt(v: f64, rise: bool, rail: f64) -> Vec<(f64, f64)> {
    let mut b = CircuitBuilder::new();
    cells::stamp(&mut b, cells::cell("PAD").unwrap());
    let t = 40e-12 / 0.6;
    let (a, z) = if rise { (0., v) } else { (v, 0.) };
    for (p, s) in [
        ("a", Source::Pwl(vec![(0.5 * t, a), (1.5 * t, z)])),
        ("vdd", Source::Dc(v)),
        ("en", Source::Dc(v)),
        ("fixture", Source::Dc(rail)),
    ] {
        let n = b.node(p);
        b.voltage(n, GROUND, s);
    }
    let y = b.node("y");
    let fixture = b.node("fixture");
    b.resistor(y, fixture, 50.);
    b.capacitor(y, GROUND, 1e-12);
    let mut sim = Simulator::new(
        b.build().unwrap(),
        Config {
            max_step: 0.5e-12,
            initial_step: 0.05e-12,
            ..Default::default()
        },
        vec![],
        true,
    )
    .unwrap();
    let mut w = vec![(0., sim.voltage(y))];
    while sim.time < 700e-12 {
        sim.step(700e-12).unwrap();
        w.push((sim.time, sim.voltage(y)));
    }
    w
}

#[test]
fn ibis_ramp_is_independent_of_the_settling_window() {
    let dir = Dir::new();
    let ramp = |settle| {
        let spec = format!("cell=\"PAD\"\nmax_step_ps=5\nsettle_ps={settle}");
        let (model, _) = dir.run(true, &spec, 4, false);
        let lines: Vec<_> = model
            .lines()
            .filter(|line| line.starts_with("dV/dt_"))
            .map(str::to_owned)
            .collect();
        assert_eq!(lines.len(), 2);
        lines
    };
    // At 50 ns the exported 1000-row grid barely resolves the edge.
    assert_eq!(ramp(3000), ramp(50000));
}

#[test]
fn ibis_corners_resum_once_and_reproduce_both_fixtures() {
    let dir = Dir::new();
    let (model, json) = dir.run(true, "cell=\"PAD\"", 8, false);
    assert!(model.contains("[IBIS Ver] 5.0") && model.contains("C_comp 1.000000e-12"));
    assert!(model.contains("[Temperature Range] 2.700000e1  2.700000e1  2.700000e1\n"));
    let tables = iv_tables(&model);
    let mut traces = records(&json).skip(tables[0].len());
    for (k, v) in [(1, 1.), (2, 0.9), (3, 1.1)] {
        let columns = tables
            .each_ref()
            .map(|t| t.iter().map(|r| (r[0], r[k])).collect::<Vec<_>>());
        for (i, w) in columns.iter().enumerate() {
            assert!(w.len() <= 100 && w[0].0 <= -v && w.last().unwrap().0 >= 2. * v);
            assert!(w.windows(2).all(|p| p[0].0 < p[1].0
                && if i % 2 == 0 {
                    p[0].1 <= p[1].1
                } else {
                    p[0].1 >= p[1].1
                }));
        }
        let current = |x: f64, mask: usize| {
            let clamps = at(&columns[2], x) + at(&columns[3], v - x);
            clamps
                + match mask {
                    2 => at(&columns[0], x),
                    3 => at(&columns[1], v - x),
                    _ => 0.,
                }
        };
        for mask in [0, 2, 3] {
            let mut err = 0.;
            let mut norm = 0.;
            for &(x, _) in &columns[0] {
                if x < -v || x > 2. * v {
                    continue;
                }
                let reference = flat_dc(v, mask, x);
                let d = reference - current(x, mask);
                assert!(d.abs() < 5e-8, "corner {v} bias {x} mode {mask}: {d}");
                err += d * d;
                norm += reference * reference;
            }
            assert!((err / norm).sqrt() <= 0.02);
        }
    }
    for (i, w) in model.split(" Waveform]\n").skip(1).enumerate() {
        let rise = i < 2;
        let table = ibis_rows(w);
        assert!(table.len() <= 1000);
        for (k, v) in [(1, 1.), (2, 0.9), (3, 1.1)] {
            let rail = if i % 2 == 1 { v } else { 0. };
            let trace = series(&array(traces.next().unwrap(), "\"wave\":["));
            let emitted: Vec<_> = table.iter().map(|r| (r[0], r[k])).collect();
            assert_eq!(emitted[0].0, 0.);
            assert!(emitted.windows(2).all(|p| p[0].0 < p[1].0
                && if rise {
                    p[0].1 <= p[1].1
                } else {
                    p[0].1 >= p[1].1
                }));
            let mse = trace
                .iter()
                .map(|&(t, y)| (at(&emitted, t) - y).powi(2))
                .sum::<f64>()
                / trace.len() as f64;
            let a = emitted[0].1;
            let z = emitted.last().unwrap().1;
            assert!(mse.sqrt() <= 0.02 * (z - a).abs());
            let cold = flat_vt(v, rise, rail);
            let error = emitted
                .iter()
                .map(|&(t, x)| (at(&cold, t) - x).powi(2))
                .sum::<f64>();
            assert!((error / emitted.len() as f64).sqrt() <= 0.02 * (z - a).abs());
            for (high, y) in [(!rise, a), (rise, z)] {
                let residual = flat_dc(v, if high { 3 } else { 2 }, y) + (y - rail) / 50.;
                assert!(residual.abs() * 50. <= 0.02 * (z - a).abs());
            }
        }
    }
    assert!(traces.next().is_none());
}

#[test]
#[cfg(unix)]
fn inaccessible_validator_path_is_optional_for_both_formats() {
    use std::os::unix::fs::PermissionsExt;

    let dir = Dir::new();
    let locked = dir.0.join("locked");
    fs::create_dir(&locked).unwrap();
    // Even a privileged test process that can search the directory gets
    // EACCES trying to execute a file without any execute bits.
    for name in ["sta", "opensta", "ibischk5"] {
        fs::write(locked.join(name), "").unwrap();
    }
    fs::set_permissions(&locked, fs::Permissions::from_mode(0o000)).unwrap();
    for (ibis, name) in [(false, "cell.lib"), (true, "pad.ibs")] {
        let run = |threads: &str, strict: bool| {
            let mut cmd = dir.command(ibis, "");
            cmd.env("PATH", &locked).args(["--threads", threads]);
            if strict {
                cmd.arg("--strict-external-check");
            }
            cmd.output().unwrap()
        };
        let path = dir.0.join(name);
        assert_eq!(run("1", true).status.code(), Some(5));
        assert!(!path.exists());
        let artifacts = ["1", "4"].map(|threads| {
            let out = run(threads, false);
            assert!(out.status.success(), "{out:?}");
            assert!(String::from_utf8_lossy(&out.stderr).contains("NOT_CHECKED"));
            let text = fs::read_to_string(&path).unwrap();
            fs::remove_file(&path).unwrap();
            assert!(!text.is_empty());
            text
        });
        assert_eq!(artifacts[0], artifacts[1]);
    }
    fs::set_permissions(locked, fs::Permissions::from_mode(0o700)).unwrap();
}

#[test]
fn strict_external_failure_preserves_previous_output_and_zero_load_rebuilds() {
    let dir = Dir::new();
    let spec = "slews_ps=[20]\nloads_ff=[0,5]";
    let (_, report) = dir.run(false, spec, 1, false);
    assert!(report.contains("\"fallback_builds\":2"));
    for ibis in [false, true] {
        let name = if ibis { "pad.ibs" } else { "cell.lib" };
        fs::write(dir.0.join(name), "prior output").unwrap();
        let result = dir
            .command(ibis, "")
            .arg("--strict-external-check")
            .env("PATH", &dir.0)
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(String::from_utf8_lossy(&result.stderr).contains("required validator"));
        assert_eq!(
            fs::read_to_string(dir.0.join(name)).unwrap(),
            "prior output"
        );
    }
}

#[test]
fn deck_switch_fallback_pin_leakage_and_negative_resistance_are_visible() {
    let dir = Dir::new();
    let wrapper = dir.0.join("wrapper.sp");
    fs::write(
        &wrapper,
        "* CMOS inverter with rail and input leakage
.model n nmos level=1 vto=0.32 kp=200u
.model p pmos level=1 vto=-0.32 kp=200u
mn y a 0 0 n w=1u l=0.1u
mp y a vdd vdd p w=1u l=0.1u
.model contact sw(ron=10 roff=1e12 vt=0.5 vh=0.1)
S1 sense 0 vdd 0 contact
R1 vdd sense 1e9
R2 a 0 1e9
.end\n",
    )
    .unwrap();
    let spec = "netlist=\"wrapper.sp\"\nslews_ps=[20]\nloads_ff=[5,10]";
    let (model, json) = dir.run(false, spec, 2, false);
    assert!(json.contains("\"fallback_builds\":6"));
    let powers: Vec<f64> = model
        .lines()
        .filter_map(|line| line.split_once("; value : "))
        .map(|(_, value)| value.split_once(';').unwrap().0.parse().unwrap())
        .collect();
    assert_eq!(powers.len(), 2);
    assert!((powers[1] - powers[0] - 1.).abs() < 1e-8);
    let deck = fs::read_to_string(&wrapper).unwrap();
    fs::write(&wrapper, deck.replace("R2 a 0 1e9", "R2 a 0 1e6")).unwrap();
    let (_, loaded) = dir.run(false, spec, 2, false);
    for (a, b) in records(&json).zip(records(&loaded)) {
        let a = array(a, "\"raw\":[");
        let b = array(b, "\"raw\":[");
        assert!((a[7] - b[7]).abs() < 1e-24, "input power leaked into VDD");
        assert!((a[5] - b[5]).abs() < 1e-19);
    }
    fs::write(&wrapper, deck).unwrap();
    assert_eq!(model, dir.run(false, spec, 1, true).0);
    fs::write(
        wrapper,
        "* Active clamp with negative differential resistance
Gneg y 0 y 0 -0.01
Ra a 0 1e9
Re en 0 1e9
Rv vdd 0 1e9
.end\n",
    )
    .unwrap();
    let output = dir
        .command(true, "netlist=\"wrapper.sp\"")
        .output()
        .unwrap();
    assert!(!output.status.success());
    assert!(String::from_utf8_lossy(&output.stderr).contains("NDR"));
    assert!(!dir.0.join("pad.ibs").exists());
    fs::write(
        dir.0.join("active.sp"),
        "* NDR only while enabled
Gneg neg 0 y 0 -0.01
.model contact sw(ron=1 roff=1e12 vt=0.5 vh=0.1)
S1 neg y en 0 contact
Rb neg 0 1e6
Ry y 0 1e6
Ra a 0 1e9
Re en 0 1e9
Rv vdd 0 1e9
.end
",
    )
    .unwrap();
    for (spec, diagnostic) in [
        ("netlist=\"active.sp\"", "drive + clamp: possible NDR"),
        ("settle_ps=5", "misses I-V load line"),
    ] {
        let output = dir.command(true, spec).output().unwrap();
        assert!(!output.status.success());
        assert!(String::from_utf8_lossy(&output.stderr).contains(diagnostic));
        assert!(!dir.0.join("pad.ibs").exists());
    }
    for bad in ["loads_ff=[1,1]", "loads_ff=[10000]\nsettle_ps=2", "lo=0.7"] {
        let output = dir.command(false, bad).output().unwrap();
        assert!(!output.status.success());
        assert_eq!(fs::read_to_string(dir.0.join("cell.lib")).unwrap(), model);
    }
}

fn parse_ibis_rows(s: &str) -> Option<Vec<Vec<f64>>> {
    let rows: Vec<_> = s
        .lines()
        .take_while(|line| !line.starts_with('['))
        .filter(|line| !line.contains('='))
        .map(parse_values)
        .collect::<Option<_>>()?;
    (!rows.is_empty() && rows.iter().all(|row| row.len() == 4)).then_some(rows)
}
fn ibis_rows(s: &str) -> Vec<Vec<f64>> {
    parse_ibis_rows(s).expect("missing or malformed IBIS rows")
}

#[test]
fn m35_1_structural_reset_model_tables() {
    // Exercise the same numeric readers as the generated-file comparisons.
    // These are table probes, not full OpenSTA or ibischk5 validators.
    let mut rng = mutations::Rng(0x35_01_cc);
    let lib = r#"library (inv) { cell_rise (delay) { values ("1e-12, 2e-12", "3e-12, 4e-12"); } }"#;
    let pad = "[IBIS Ver] 5.0\n[Pulldown]\n-1 -1e-3 -2e-3 -3e-3\n1 1e-3 2e-3 3e-3\n[End]";
    let liberty = |s: &str| liberty_table(s, "cell_rise");
    let ibis = |s: &str| parse_ibis_rows(s.split_once("[Pulldown]\n")?.1);
    assert_eq!(liberty(lib).unwrap().len(), 4);
    assert_eq!(ibis(pad).unwrap().len(), 2);
    for i in 0..10_000 {
        let _ = liberty(&rng.perturb(lib));
        let _ = ibis(&rng.perturb(pad));
        let invalid = format!("{}e999", 1 + rng.index(1_000_000));
        let bad_lib = lib.replace("1e-12", &invalid);
        let bad_pad = pad.replace("1e-3", &invalid);
        mutations::reject(i, &bad_lib, || liberty(&bad_lib).ok_or("bad Liberty table"));
        mutations::reject(i, &bad_pad, || ibis(&bad_pad).ok_or("bad IBIS table"));
    }
}

fn iv_tables(model: &str) -> [Vec<Vec<f64>>; 4] {
    ["Pulldown", "Pullup", "GND Clamp", "POWER Clamp"]
        .map(|name| ibis_rows(model.split_once(&format!("[{name}]\n")).unwrap().1))
}

// At DC the pad predriver sets the output gates to logic levels.
// Include the two diffusion resistors and intrinsic body diodes.
fn body_dc(v: f64, mask: usize, bias: f64) -> f64 {
    use zams_solve::{Mos1, MosType};
    let mut b = CircuitBuilder::new();
    let y = b.node("y");
    let vdd = b.node("vdd");
    b.voltage(vdd, GROUND, Source::Dc(v));
    let meter = b.voltage(y, GROUND, Source::Dc(bias));
    b.resistor(y, GROUND, 1e12);
    for (kind, gate, rail) in [
        (MosType::Nmos, if mask == 2 { vdd } else { GROUND }, GROUND),
        (MosType::Pmos, if mask == 3 { GROUND } else { vdd }, vdd),
    ] {
        let d = b.private_node();
        let mut m = Mos1::new(kind, d, gate, rail, rail);
        m.vth = 0.32;
        m.kp = 200e-6;
        m.lambda = 0.;
        m.w = 16e-6;
        m.l = 0.1e-6;
        b.mos1(m);
        b.resistor(d, y, 12.);
    }
    let x = b
        .build()
        .unwrap()
        .operating_point(None, None, &Backend::Sparse)
        .unwrap();
    -voltage(&x, meter)
}

const PAD_BODY: &str = "* CMOS pad with intrinsic body diodes
.model n nmos level=1 vto=0.32 kp=200u cgdo=0
.model p pmos level=1 vto=-0.32 kp=200u cgdo=0
Mn0 bar en 0 0 n w=1u l=0.1u
Mp0 bar en vdd vdd p w=1u l=0.1u
Mn1 up a x 0 n w=2u l=0.1u
Mn2 x en 0 0 n w=2u l=0.1u
Mp1 up a vdd vdd p w=1u l=0.1u
Mp2 up en vdd vdd p w=1u l=0.1u
Mp3 dn a z vdd p w=2u l=0.1u
Mp4 z bar vdd vdd p w=2u l=0.1u
Mn3 dn a 0 0 n w=1u l=0.1u
Mn4 dn bar 0 0 n w=1u l=0.1u
Mn5 nout dn 0 0 n w=16u l=0.1u
Mp5 pout up vdd vdd p w=16u l=0.1u
Rn nout y 12
Rp pout y 12
Rpad y 0 1e12";
const PREDRIVER_CAPS: &str = "Cu up 0 6f\nCd dn 0 6f\nCx x 0 1f\nCz z 0 1f";

#[test]
fn ibis_pad_with_miller_and_predriver_caps_matches_every_cold_bit() {
    let dir = Dir::new();
    let body = PAD_BODY.replace("cgdo=0", "cgdo=0.3n");
    fs::write(
        dir.0.join("pad.sp"),
        format!("{body}\n{PREDRIVER_CAPS}\n.end\n"),
    )
    .unwrap();
    for vdd in [0.9, 1.0, 1.2] {
        let spec =
            format!("cell=\"PAD\"\nnetlist=\"pad.sp\"\nvdd={vdd}\nslews_ps=[40]\nmax_step_ps=1");
        let (warm, json) = dir.run(true, &spec, 4, false);
        assert!(json.contains("\"fallback_builds\":0"));
        assert_eq!(json.matches("\"wave\":[").count(), 12);
        let (cold, raw) = dir.run(true, &spec, 1, true);
        assert!(warm == cold, "IBIS mismatch at {vdd} V");
        assert!(bits(&json) == bits(&raw), "raw bit mismatch at {vdd} V");
    }
}

#[test]
fn ibis_drive_plus_clamps_and_miller_kicks_keep_raw_samples_and_endpoints() {
    let dir = Dir::new();
    let body = PAD_BODY;
    let caps = PREDRIVER_CAPS;
    for (nominal, deck, kick) in [
        (1.8, String::new(), false),
        (2.5, String::new(), false),
        (3.3, String::new(), false),
        (5., String::new(), false),
        (1., format!("{body}\n{caps}"), false),
        (1., format!("{body}\n{caps}\nCkick dn y 5f"), true),
        (1., body.replace("cgdo=0", "cgdo=0.3n"), true),
    ] {
        let mut spec = format!("vdd={nominal}");
        let dc = if deck.is_empty() {
            flat_dc
        } else {
            fs::write(dir.0.join("body.sp"), format!("{deck}\n.end\n")).unwrap();
            spec.push_str("\nnetlist=\"body.sp\"");
            body_dc
        };
        let (model, json) = dir.run(true, &spec, 4, false);
        assert!(json.contains("after clamp subtraction"));
        let tables = iv_tables(&model);
        let mut reversal = false;
        for (k, v) in [(1, nominal), (2, 0.9 * nominal), (3, 1.1 * nominal)] {
            let columns = tables
                .each_ref()
                .map(|t| t.iter().map(|r| (r[0], r[k])).collect::<Vec<_>>());
            let total = |x: f64, mask| {
                at(&columns[2], x)
                    + at(&columns[3], v - x)
                    + match mask {
                        2 => at(&columns[0], x),
                        3 => at(&columns[1], v - x),
                        _ => 0.,
                    }
            };
            for &(x, _) in &columns[0] {
                if x < -v || x > 2. * v {
                    continue;
                }
                for mask in [0, 2, 3] {
                    let err = total(x, mask) - dc(v, mask, x);
                    assert!(err.abs() < 1e-6, "{v} V {x} mask {mask} error {err}");
                }
            }
            for (i, w) in model.split(" Waveform]\n").skip(1).enumerate() {
                let rows = ibis_rows(w);
                let rise = i < 2;
                let fixture = if i % 2 == 1 { v } else { 0. };
                let a = rows[0][k];
                let z = rows.last().unwrap()[k];
                reversal |= rows.windows(2).any(|p| {
                    if rise {
                        p[1][k] < p[0][k]
                    } else {
                        p[1][k] > p[0][k]
                    }
                });
                for (high, y) in [(!rise, a), (rise, z)] {
                    let residual = |x| total(x, if high { 3 } else { 2 }) + (x - fixture) / 50.;
                    let tol = 0.02 * (z - a).abs();
                    assert!(residual(y - tol) <= 0. && residual(y + tol) >= 0.);
                }
            }
        }
        if kick {
            assert!(reversal && json.contains("Miller kick"));
        }
    }
}

// Independent flat transient, two knots per edge, unreduced Newton,
// and a trapezoid integral of the VDD branch at accepted steps.
fn flat_sequential(name: &str, rise: bool, block: &str) -> f64 {
    let mut b = CircuitBuilder::new();
    cells::stamp(&mut b, cells::cell(name).unwrap());
    let vdd = b.node("vdd");
    let supply = b.voltage(vdd, GROUND, Source::Dc(1.));
    let p = 160e-12;
    let edge = |n: f64, high: bool| {
        let half = 10e-12 / 0.6;
        let to = f64::from(high);
        [(n * p - half, 1. - to), (n * p + half, to)]
    };
    let mut clk = edge(1., true).to_vec();
    clk.extend(edge(2., false));
    clk.extend(edge(4., true));
    let mut d = edge(3., rise).to_vec();
    d.extend(edge(8., !rise));
    for (pin, w) in [("clk", clk), ("d", d)] {
        let n = b.node(pin);
        b.voltage(n, GROUND, Source::Pwl(w));
    }
    let q = b.node("q");
    b.capacitor(q, GROUND, 10e-15);
    let mut sim = Simulator::new(
        b.build().unwrap(),
        Config {
            max_step: 0.4e-12,
            initial_step: 0.05e-12,
            ..Default::default()
        },
        vec![],
        true,
    )
    .unwrap();
    let mut energy = 0.;
    let mut load_charge = 0.;
    let mut leak = 0.;
    for (end, data, clock, bit, periods) in [
        (2.25, !rise, false, !rise, 0.),
        (3.5, rise, false, !rise, 0.5),
        (7., rise, true, rise, 3.),
        (9., !rise, true, rise, 0.),
    ] {
        if end == 9. && name == "LATCH" {
            break;
        }
        while sim.time < end * p {
            let time = sim.time;
            let current = -sim.voltage(supply);
            let output = sim.voltage(q);
            sim.step(end * p).unwrap();
            if time >= 3.5 * p && time < 7. * p {
                load_charge += 10e-15 * (sim.voltage(q) - output);
                energy += (sim.time - time) * 0.5 * (current - sim.voltage(supply));
            }
        }
        let mut dc = sim.circuit.clone();
        let x = dc
            .operating_point_at(sim.time, Some(&sim.x), None, &Backend::Sparse)
            .unwrap();
        assert!((voltage(&x, q) - f64::from(bit)).abs() < 0.01);
        let power = -voltage(&x, supply);
        let inv = |high| if high { "" } else { "!" };
        let key = format!(
            r#"when : "{}d & {}clk & {}iq"; value : "#,
            inv(data),
            inv(clock),
            inv(bit)
        );
        let emitted = scalar(block, &key) * 1e-9;
        assert!((0.0..1e-11).contains(&emitted));
        assert!(
            (power - emitted).abs() < 2e-15,
            "{name} {key} {power} vs {emitted}"
        );
        leak += periods * p * power;
    }
    energy - leak - if rise { load_charge } else { 0. }
}

#[test]
fn settled_sequential_leakage_and_internal_energy_match_flat_spice() {
    let dir = Dir::new();
    let spec = "cells=[\"DFF\",\"LATCH\"]\nslews_ps=[20]\nloads_ff=[10]\nsettle_ps=320";
    let (model, json) = dir.run(false, spec, 4, false);
    for block in model.split("  cell (").skip(1) {
        let name = block.split_once(')').unwrap().0;
        let avg = scalar(block, "cell_leakage_power : ");
        assert!((0.0..0.01).contains(&avg));
        for (rise, edge) in [(true, "rise_power"), (false, "fall_power")] {
            let expected = flat_sequential(name, rise, block);
            let actual = table(block.split_once("pin (q)").unwrap().1, edge)[0] * 1e-12;
            assert!(
                actual > 0. && (expected - actual).abs() < 0.02 * expected.abs(),
                "{name} {edge}: {expected} vs {actual}"
            );
        }
    }
    let (cold, raw) = dir.run(false, spec, 1, true);
    assert!(cold == model && bits(&raw) == bits(&json));
}

#[test]
fn dff_short_slew_capture_and_constraints() {
    std::thread::scope(|scope| {
        for slew in [5, 10, 11, 12, 16, 17] {
            scope.spawn(move || {
                let spec = format!("cell=\"DFF\"\nslews_ps=[{slew}]\nloads_ff=[10]\nsettle_ps=140");
                let (model, json) = Dir::new().run(false, &spec, 1, false);
                assert!(model.contains("setup_rising") && model.contains("hold_rising"));
                assert_eq!(records(&json).count(), 2);
            });
        }
    });
}

const BUFFER_MACRO: &str = r#"[macro]
name="Buf"
supplies=["vdd:1"]
pins=["a:input:vdd","y:output:vdd"]
states=["0","1"]
arcs=["a:y:0"]"#;

#[test]
fn macro_nom_temperature_matches_deck_for_leakage_and_delay() {
    let dir = Dir::new();
    let path = dir.0.join("cell.sp");
    let deck = include_str!("../fixtures/issues/1155/thermal.sp");
    let spec = format!("netlist=\"cell.sp\"\nslews_ps=[20]\nloads_ff=[10]\n{BUFFER_MACRO}");
    for (temp, original) in [(125., ""), (27., ".temp 125"), (125., ".options temp=27")] {
        fs::write(&path, format!("* reference\n.temp {temp}\n{deck}")).unwrap();
        let (reference, _) = dir.run(false, &spec, 1, true);
        fs::write(&path, format!("* override\n{original}\n{deck}")).unwrap();
        let (lib, _) = dir.run(false, &format!("{spec}\nnom_temperature={temp}"), 2, false);
        let dt = temp - 27.;
        let watts = 1e-5 / (1. + 0.01 * dt)
            + 1e-5 / (1. + 0.0001 * dt * dt)
            + 1. / (temp * 1000.)
            + 1e-6 * temp;
        assert_eq!(scalar(&lib, "nom_temperature : "), temp);
        assert!((scalar(&lib, "cell_leakage_power : ") * 1e-9 - watts).abs() < 1e-16);
        // The output resistor also changes both delays in the worker transients.
        assert_eq!(lib, reference);
    }
}

#[test]
fn dff_clock_receiver_excludes_data_edge_and_its_leakage() {
    let dir = Dir::new();
    let dff = include_str!("../fixtures/issues/1276/dff.sp");
    // Add 4 fF to both clock half-swings. The resistor makes the clock
    // leakage depend on D, so its baseline must start after D settles too.
    fs::write(
        dir.0.join("dff.sp"),
        format!("{dff}cc d clk 4f\nrcd d clk 200k\n.end\n"),
    )
    .unwrap();
    let (lib, json) = dir.run(
        false,
        "cell=\"DFF\"\nnetlist=\"dff.sp\"\nslews_ps=[24]\nloads_ff=[7]",
        4,
        false,
    );
    // Independent 0.5 ps Gear integrals of -I(vclk) on the original cell,
    // from 1.05 to 1.2 ns and 1.2 to 2.1 ns, divided by 0.5 V.
    let check = |ff: f64, original: f64| {
        assert!((ff - (original + 4.)).abs() < 0.02, "{ff} fF");
    };
    check(table(&lib, "receiver_capacitance1_rise")[0] * 1e3, 8.769);
    check(table(&lib, "receiver_capacitance2_rise")[0] * 1e3, 7.456);
    let mut measurements = records(&json);
    for (c1, c2) in [(8.769, 7.456), (8.566, 12.890)] {
        let raw = array(measurements.next().unwrap(), "\"raw\":[");
        check(raw[9] * 1e15, c1);
        check(raw[10] * 1e15, c2);
    }
}

#[test]
fn liberty_rejects_node_ic_before_publishing_cell_or_macro() {
    let dir = Dir::new();
    let deck = include_str!("../fixtures/issues/1277/buf.sp");
    let input = dir.0.join("buf.sp");
    let output = dir.0.join("cell.lib");
    let grid = "netlist=\"buf.sp\"\nslews_ps=[20]\nloads_ff=[5]";
    let cell = format!("{grid}\ncell=\"BUF\"\nvdd=1");
    let mac = format!("{grid}\n{BUFFER_MACRO}");
    fs::write(&input, deck.replace(".ic ", ".nodeset ")).unwrap();
    let (prior, _) = dir.run(false, &cell, 1, false);
    assert!((table(&prior, "fall_power")[0] - 0.007495).abs() < 1e-5);
    fs::write(&input, deck).unwrap();
    for (spec, power) in [(&cell, false), (&cell, true), (&mac, false)] {
        let mut cmd = dir.command(false, spec);
        if power {
            cmd.arg("--power");
        }
        let result = cmd.output().unwrap();
        assert_eq!(result.status.code(), Some(3), "{result:?}");
        assert!(String::from_utf8_lossy(&result.stdout).contains(".ic"));
        assert_eq!(fs::read_to_string(&output).unwrap(), prior);
    }
}

#[test]
fn ibis_rejects_node_ic_before_replacing_a_valid_model() {
    let dir = Dir::new();
    let pad = include_str!("../fixtures/issues/1975/pad.sp");
    let input = dir.0.join("pad.sp");
    let spec = "netlist=\"pad.sp\"\nslews_ps=[40]\nvdd=1\nsettle_ps=1000\n\
                bias_v=[-1.1,-0.5,0,0.25,0.5,0.75,1,1.5,2.2]";
    fs::write(&input, pad.replace(".ic ", ".nodeset ")).unwrap();
    let (prior, _) = dir.run(true, spec, 1, false);
    // A DC-start transient into 50 ohms and 1 pF rises in 62.8 ps.
    let ramp = prior.split_once("dV/dt_r ").unwrap().1;
    let (_, times) = ramp.split_once('/').unwrap();
    let rise = times.split_whitespace().next().unwrap();
    assert!((rise.parse::<f64>().unwrap() * 1e12 - 62.8).abs() < 0.2);
    fs::write(&input, pad).unwrap();
    let result = dir.command(true, spec).output().unwrap();
    assert_eq!(result.status.code(), Some(3));
    let message = String::from_utf8_lossy(&result.stdout);
    assert!(
        message.contains("IBIS characterization") && message.contains(".ic"),
        "{message}"
    );
    assert_eq!(fs::read_to_string(dir.0.join("pad.ibs")).unwrap(), prior);
}

#[test]
fn liberty_and_ibis_state_the_simulated_temperature() {
    let dir = Dir::new();
    let inv = include_str!("../../../../tests/fixtures/issues/1171/inv.sp");
    let pad = include_str!("../../../../tests/fixtures/issues/1310/pad.sp");
    for (directive, temp) in [(".temp 125", 125.), (".options temp=-40", -40.), ("", 27.)] {
        fs::write(dir.0.join("inv.sp"), inv.replace(".temp 125", directive)).unwrap();
        let (lib, _) = dir.run(
            false,
            "cell=\"INV\"\nnetlist=\"inv.sp\"\nslews_ps=[40]\nloads_ff=[5]",
            2,
            false,
        );
        assert_eq!(lib.matches("nom_temperature").count(), 1);
        assert_eq!(scalar(&lib, "nom_temperature : "), temp);

        fs::write(dir.0.join("pad.sp"), pad.replace(".temp -40", directive)).unwrap();
        let (ibs, _) = dir.run(true, "netlist=\"pad.sp\"\nslews_ps=[50]\nvdd=1.2", 2, false);
        let header = ibs.split_once("[Pulldown]").unwrap().0;
        assert_eq!(ibs.matches("[Temperature Range]").count(), 1);
        assert!(header.ends_with(&format!(
            "[Temperature Range] {temp:.6e}  {temp:.6e}  {temp:.6e}\n"
        )));
    }
}

#[test]
fn tristate_dff_characterizes_with_weak_inversion_tail() {
    let dir = Dir::new();
    fs::write(
        dir.0.join("dff.sp"),
        include_str!("../../../../tests/fixtures/issues/1309/dff.sp"),
    )
    .unwrap();
    let (lib, audit) = dir.run(
        false,
        include_str!("../../../../tests/fixtures/issues/1309/dff.toml"),
        2,
        false,
    );
    assert!(lib.contains("setup_rising") && lib.contains("hold_rising"));
    let q = lib.split_once("pin (q)").unwrap().1;
    for edge in ["rise", "fall"] {
        assert!(table(q, &format!("cell_{edge}"))[0] > 0.);
        assert!(table(q, &format!("{edge}_power"))[0] > 0.);
    }
    // Supply energy for the rising capture including the 10 fF load.
    let rise = records(&audit)
        .find(|r| r.contains("\"rise\":true"))
        .unwrap();
    let raw = array(rise, "\"raw\":[");
    assert!((raw[6] / 139e-15 - 1.).abs() < 0.02, "{raw:?}");
}

#[test]
fn tristate_dff_rejects_significant_data_energy_at_capture() {
    let dir = Dir::new();
    // The 5 ns RC on D still draws substantial rail power at the split.
    let deck = include_str!("../../../../tests/fixtures/issues/1309/dff.sp")
        .replace("\n.end\n", "\nRtail vdd tail 5k\nCtail tail d 1p\n.end\n");
    fs::write(dir.0.join("dff.sp"), deck).unwrap();
    let result = dir
        .command(
            false,
            include_str!("../../../../tests/fixtures/issues/1309/dff.toml"),
        )
        .args(["--threads", "2"])
        .output()
        .unwrap();
    assert_eq!(result.status.code(), Some(5));
    assert!(String::from_utf8_lossy(&result.stderr)
        .contains("unsettled data edge at clock energy boundary"));
    assert!(!dir.0.join("cell.lib").exists());
}
