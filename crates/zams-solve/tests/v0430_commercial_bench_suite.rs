//! Offline commercial transient gates. Run the scaled cases with
//! `--release --test v0430_commercial_bench_suite -- --ignored --nocapture --test-threads=1`.
//! Wall times include construction, initialization and accepted mesh capture.
//! The 1T and 4T runs overlap, so their times include contention.
//! The three logged errors are AX vs tight AX, MX vs tight AX and MX vs AX.
//! Each sweep checks all three. The larger default SRAM targets MX replay
//! alone. Replays compare every state bit. CI has no wall-time assertion.

use std::{sync::Arc, time::Instant};
use zams_solve::{
    api::{AdapterMode, Coupling},
    benchmarks::PllConfig,
    cross, CircuitBuilder, Config, ErrPreset, Logic, Method, Mos1, MosType, Node, ReducedPreset,
    Result, Simulator, Source, SsE2l, SsL2e, Threshold, TralConfig, GROUND,
};

const PS: f64 = 1e-12;
const FF: f64 = 1e-15;
const VDD: f64 = 1.2;
const HALF: f64 = VDD / 2.;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Preset {
    TightAx,
    Ax,
    Mx,
}

impl Preset {
    // Match the solver settings of sim --preset on built-in devices. Keep the
    // physical topology identical across runs, including the extracted RC.
    fn simulator(
        self,
        mut b: CircuitBuilder,
        workers: usize,
        step: f64,
        guards: Vec<SsE2l>,
        dc: bool,
    ) -> Result<Simulator> {
        let mut cfg = Config {
            method: Method::SpiceTrap,
            reduced_newton: true,
            reduced_step_control: true,
            step_ladder: true,
            osdi_workers: workers,
            max_step: step,
            initial_step: step / 100.,
            rtol: 1e-4,
            atol: 1e-6,
            ..Config::default()
        };
        let (mode, policy) = match self {
            Self::TightAx | Self::Ax => {
                cfg.chord_depth = 3;
                if self == Self::TightAx {
                    cfg.max_step /= 4.;
                    cfg.rtol = 1e-6;
                    cfg.atol = 1e-8;
                }
                (AdapterMode::Ax, ReducedPreset::Ax)
            }
            Self::Mx => {
                cfg.errpreset = ErrPreset::Liberal;
                cfg.rtol = 2.5e-4;
                cfg.max_step *= 6.;
                cfg.tral = Some(TralConfig {
                    rho_v: 2.5e-4,
                    ..Default::default()
                });
                (
                    AdapterMode::Mx,
                    ReducedPreset::Mx {
                        reference_max_step: 4. * step,
                    },
                )
            }
        };
        b.set_newton_tolerances(cfg.rtol, 1e-12, cfg.atol)?;
        let mut c = b.build()?;
        c.set_adapter_mode(mode)?;
        c.set_reduced_preset(Some(policy));
        if self == Self::Mx {
            c.tighten_initial_dc();
        }
        Simulator::new(c, cfg, guards, dc)
    }
}

#[derive(Default)]
struct Trace {
    time: Vec<f64>,
    state: Vec<Arc<[f64]>>,
    digest: u64,
    mos: usize,
    vco_edges: Vec<f64>,
}

impl Trace {
    fn new(sim: &Simulator) -> Self {
        let traits = sim.circuit.traits();
        assert!(traits.nl_static && traits.nl_charge);
        let mut trace = Self::default();
        for m in sim.circuit.mos_models() {
            assert!(m.cox > 0. && m.cgso > 0. && m.cgdo > 0. && m.cj > 0.);
            trace.mos += 1;
        }
        assert!(trace.mos > 0);
        trace.push(sim);
        trace
    }

    fn push(&mut self, sim: &Simulator) {
        assert!(sim.time.is_finite() && sim.x.iter().all(|v| v.is_finite()));
        assert!(self.time.last().is_none_or(|&prev| prev <= sim.time));
        self.time.push(sim.time);
        self.state.push(sim.x.clone());
    }

    fn capture(mut sim: Simulator, stop: f64) -> Result<Self> {
        let mut trace = Self::new(&sim);
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            assert!(step.end > step.start);
            trace.push(&sim);
            sim.recycle_step(step);
        }
        sim.finish_transient()?;
        trace.digest = sim.trajectory_digest().unwrap();
        Ok(trace)
    }

    fn check_replay(&self, other: &Self) {
        assert_eq!(self.mos, other.mos);
        assert_eq!(self.time.len(), other.time.len(), "1T vs 4T mesh length");
        for (i, (&a, &b)) in self.time.iter().zip(&other.time).enumerate() {
            assert_eq!(a.to_bits(), b.to_bits(), "time at sample {i}");
            assert_eq!(self.state[i].len(), other.state[i].len());
            for (j, (x, y)) in self.state[i].iter().zip(other.state[i].iter()).enumerate() {
                assert_eq!(x.to_bits(), y.to_bits(), "1T vs 4T at {a:e} s, row {j}");
            }
        }
        assert_eq!(self.vco_edges, other.vco_edges, "1T vs 4T VCO edge times");
        assert_eq!(self.digest, other.digest, "1T vs 4T trajectory");
    }

    fn at(&self, node: Node, t: f64) -> f64 {
        assert!(
            (self.time[0]..=*self.time.last().unwrap()).contains(&t),
            "outside trace at {t:e} s"
        );
        let i = self.time.partition_point(|&s| s < t);
        if self.time[i] == t {
            return self.state[i][node.0];
        }
        let u = (t - self.time[i - 1]) / (self.time[i] - self.time[i - 1]);
        let a = self.state[i - 1][node.0];
        a + u * (self.state[i][node.0] - a)
    }

    // Directional threshold crossing with linear interpolation on accepted
    // steps. A missing edge is a functional failure, never a zero delay.
    fn crossings(&self, node: Node) -> impl Iterator<Item = (f64, bool)> + '_ {
        (1..self.time.len()).filter_map(move |i| {
            let a = self.state[i - 1][node.0];
            let b = self.state[i][node.0];
            if (a < HALF) == (b < HALF) {
                return None;
            }
            let t = self.time[i - 1] + (self.time[i] - self.time[i - 1]) * (HALF - a) / (b - a);
            Some((t, b > a))
        })
    }

    fn edge(&self, node: Node, rising: bool, start: f64, end: f64) -> f64 {
        self.crossings(node)
            .find(|&(t, up)| up == rising && (start..=end).contains(&t))
            .unwrap_or_else(|| {
                panic!("missing edge on {node:?}, rising={rising}, {start:e}..{end:e} s")
            })
            .0
    }

    fn bit(&self, node: Node, t: f64, high: bool) {
        let v = self.at(node, t);
        assert!(
            (v - if high { VDD } else { 0. }).abs() <= 0.2 * VDD,
            "logic error on {node:?} at {t:e} s, expected high={high}, got {v} V"
        );
    }
}

fn replay<P>(
    name: &str,
    preset: Preset,
    run: impl Fn(Preset, usize) -> Result<(Trace, P)> + Sync,
) -> Result<(Trace, P)> {
    let timed = |workers| {
        let start = Instant::now();
        let (trace, probes) = run(preset, workers)?;
        let wall = start.elapsed().as_secs_f64();
        eprintln!(
            "{name} {preset:?} {workers}T wall_s={wall:.9} mos={} samples={} digest={:016x}",
            trace.mos,
            trace.time.len(),
            trace.digest
        );
        Ok((trace, probes))
    };
    // Independent simulations can overlap. Worker budgets still apply
    // inside each solver, and only the single-worker trace is measured.
    std::thread::scope(|scope| {
        let other = scope.spawn(|| timed(4).map(|(trace, _)| trace));
        let (trace, probes) = timed(1)?;
        trace.check_replay(&other.join().unwrap()?);
        eprintln!("{name} {preset:?} 1T vs 4T = 0 ULP");
        Ok((trace, probes))
    })
}

fn sweep<P, T>(
    name: &str,
    run: impl Fn(Preset, usize) -> Result<(Trace, P)> + Sync,
    measure: impl Fn(&Trace, &P) -> T,
) -> Result<[T; 3]> {
    let profile = |preset| -> Result<_> {
        let (trace, probes) = replay(name, preset, &run)?;
        Ok(measure(&trace, &probes))
    };
    Ok([
        profile(Preset::TightAx)?,
        profile(Preset::Ax)?,
        profile(Preset::Mx)?,
    ])
}

fn relative(label: &str, [reference, ax, mx]: [f64; 3], limit: f64) {
    assert!([reference, ax, mx].iter().all(|x| x.is_finite() && *x > 0.));
    let err = |a: f64, b: f64| 100. * (a / b - 1.).abs();
    let errors = [err(ax, reference), err(mx, reference), err(mx, ax)];
    eprintln!("{label} tight_ax={reference:.9} ax={ax:.9} mx={mx:.9} errors_pct={errors:.6?}");
    assert!(errors.iter().all(|&e| e <= limit), "{label} > {limit}%");
}

fn absolute(label: &str, [reference, ax, mx]: [f64; 3], limit: f64) {
    let errors = [
        (ax - reference).abs(),
        (mx - reference).abs(),
        (mx - ax).abs(),
    ];
    eprintln!("{label} tight_ax={reference:.9} ax={ax:.9} mx={mx:.9} abs_errors={errors:.9?}");
    assert!(errors.iter().all(|&e| e <= limit), "{label} > {limit}");
}

// Include startup and compare by edge number. Bound both the accumulated
// phase error and its first difference (period error on a rising-edge train).
fn check_edges(label: &str, [tight, ax, mx]: [&[f64]; 3]) {
    assert!(tight.len() >= 2);
    let worst = |a: &[f64], b: &[f64]| {
        assert_eq!(a.len(), b.len(), "{label} edge count");
        let mut edge = 0_f64;
        let mut interval = 0_f64;
        let mut prev = 0.;
        for (i, (x, y)) in a.iter().zip(b).enumerate() {
            let error = (x - y) / PS;
            assert!(error.is_finite());
            edge = edge.max(error.abs());
            if i > 0 {
                interval = interval.max((error - prev).abs());
            }
            prev = error;
        }
        (edge, interval)
    };
    let errors = [worst(ax, tight), worst(mx, tight), worst(mx, ax)];
    eprintln!(
        "{label} edges={} max_edge_error_ps={:.6?} max_interval_error_ps={:.6?}",
        tight.len(),
        errors.map(|e| e.0),
        errors.map(|e| e.1)
    );
    for (edge, interval) in errors {
        assert!(
            edge <= 5. && interval <= 5.,
            "{label}: edge {edge} ps, interval {interval} ps"
        );
    }
}

fn drive(b: &mut CircuitBuilder, name: &str, source: Source) -> Node {
    let pad = b.node(name);
    b.voltage(pad, GROUND, source);
    pad
}

// PWL breakpoints in ps.
fn wave(b: &mut CircuitBuilder, name: &str, points: &[(f64, f64)]) -> Node {
    drive(
        b,
        name,
        Source::Pwl(points.iter().map(|&(t, v)| (t * PS, v)).collect()),
    )
}

fn mos(b: &mut CircuitBuilder, kind: MosType, pins: [Node; 4], width_um: f64) {
    // 0.18 um MOS1 with Ward-Dutton charge (5 fF/um²), gate overlaps
    // (0.15 fF/um) and depletion capacitance (0.4 fF/um per junction).
    // Level one has no weak inversion, so scale reverse leakage by width.
    b.mos1(Mos1 {
        w: width_um * 1e-6,
        l: 0.18e-6,
        vth: 0.34,
        kp: if kind == MosType::Nmos { 180e-6 } else { 90e-6 },
        lambda: 0.04,
        isat: width_um * 50e-12,
        cox: 5e-3,
        cgso: 1.5e-10,
        cgdo: 1.5e-10,
        cj: width_um * 0.4 * FF,
        ..Mos1::level1(kind, pins)
    });
}

fn nmos(b: &mut CircuitBuilder, d: Node, g: Node, s: Node, w: f64) {
    mos(b, MosType::Nmos, [d, g, s, GROUND], w);
}

fn pmos(b: &mut CircuitBuilder, d: Node, g: Node, vdd: Node, w: f64) {
    mos(b, MosType::Pmos, [d, g, vdd, vdd], w);
}

fn inverter(b: &mut CircuitBuilder, input: Node, out: Node, vdd: Node, w: f64) {
    nmos(b, out, input, GROUND, w);
    pmos(b, out, input, vdd, 2. * w);
}

// Eleven-transistor StrongARM. During reset precharge both internal nodes
// and both outputs. A higher input discharges its own side first.
fn strong_arm(b: &mut CircuitBuilder, vdd: Node, clk: Node, input: [Node; 2]) -> [Node; 2] {
    let tail = b.private_node();
    let mid = [b.private_node(), b.private_node()];
    let out = [b.private_node(), b.private_node()];
    nmos(b, tail, clk, GROUND, 4.);
    b.capacitor(tail, GROUND, 2. * FF);
    for i in 0..2 {
        nmos(b, mid[i], input[i], tail, 2.);
        nmos(b, out[i], out[1 - i], mid[i], 2.);
        pmos(b, out[i], out[1 - i], vdd, 1.5);
        for node in [mid[i], out[i]] {
            pmos(b, node, clk, vdd, 1.5);
            b.capacitor(node, GROUND, 5. * FF);
        }
    }
    out
}

struct Column {
    lines: [Node; 2],
    sense: [Node; 2],
    cells: Vec<[Node; 2]>,
}

struct Sram {
    supply: Node,
    select_n: Node,
    sense_clk: Node,
    columns: Vec<Column>,
}

fn sram(rows: usize) -> (CircuitBuilder, Sram) {
    let mut b = CircuitBuilder::new();
    let vdd = b.node("vdd");
    let supply = b.voltage(vdd, GROUND, Source::Dc(VDD));
    b.ic(vdd, VDD);
    let select_n = wave(
        &mut b,
        "select_n",
        &[
            (0., VDD),
            (360., VDD),
            (420., 0.),
            (700., 0.),
            (760., VDD),
            (1500., VDD),
            (1560., 0.),
            (1940., 0.),
            (2000., VDD),
        ],
    );
    let pre_n = wave(
        &mut b,
        "precharge_n",
        &[
            (0., 0.),
            (100., 0.),
            (160., VDD),
            (840., VDD),
            (900., 0.),
            (1320., 0.),
            (1380., VDD),
            (2060., VDD),
            (2120., 0.),
        ],
    );
    let write = wave(
        &mut b,
        "write",
        &[(0., 0.), (190., 0.), (250., VDD), (780., VDD), (840., 0.)],
    );
    let sense_clk = wave(
        &mut b,
        "sense",
        &[
            (0., 0.),
            (1600., 0.),
            (1660., VDD),
            (2000., VDD),
            (2060., 0.),
        ],
    );
    let mut words = vec![];
    for row in 0..rows {
        let wl = b.node(&format!("wl{row}"));
        let sel = if row + 1 == rows { select_n } else { vdd };
        inverter(&mut b, sel, wl, vdd, 4.);
        b.capacitor(wl, GROUND, 18. * FF);
        words.push(wl);
    }

    let mut columns = vec![];
    for col in 0..8 {
        let lines = [b.node(&format!("bl{col}")), b.node(&format!("blb{col}"))];
        for &line in &lines {
            pmos(&mut b, line, pre_n, vdd, 6.);
            b.capacitor(line, GROUND, (10. + 0.75 * rows as f64) * FF);
            b.ic(line, VDD);
        }
        mos(&mut b, MosType::Pmos, [lines[0], pre_n, lines[1], vdd], 2.);
        // Write the complement of the last row's initial checkerboard.
        let low = (rows + col) % 2;
        nmos(&mut b, lines[low], write, GROUND, 6.);
        nmos(&mut b, lines[1 - low], GROUND, GROUND, 6.);
        let sense = strong_arm(&mut b, vdd, sense_clk, lines);
        let mut cells = vec![];
        for (row, &wl) in words.iter().enumerate() {
            let q = [
                b.node(&format!("q{row}_{col}")),
                b.node(&format!("qb{row}_{col}")),
            ];
            for i in 0..2 {
                pmos(&mut b, q[i], q[1 - i], vdd, 0.8);
                nmos(&mut b, q[i], q[1 - i], GROUND, 2.);
                nmos(&mut b, q[i], wl, lines[i], 1.2);
                b.capacitor(q[i], GROUND, 5. * FF);
                b.ic(q[i], if (row + col) % 2 != i { VDD } else { 0. });
            }
            cells.push(q);
        }
        columns.push(Column {
            lines,
            sense,
            cells,
        });
    }
    (
        b,
        Sram {
            supply,
            select_n,
            sense_clk,
            columns,
        },
    )
}

fn run_sram(rows: usize, preset: Preset, workers: usize) -> Result<(Trace, Sram)> {
    let (b, probes) = sram(rows);
    let sim = preset.simulator(b, workers, 12. * PS, vec![], true)?;
    Ok((Trace::capture(sim, 2200. * PS)?, probes))
}

fn sram_metrics(trace: &Trace, p: &Sram) -> [f64; 4] {
    let rows = p.columns[0].cells.len();
    let w = trace.edge(p.select_n, false, 300. * PS, 500. * PS);
    let r = trace.edge(p.select_n, false, 1450. * PS, 1600. * PS);
    let strobe = trace.edge(p.sense_clk, true, r, 1700. * PS);
    let mut delta = VDD;
    let mut write = 0_f64;
    let mut read = 0_f64;
    for (col, c) in p.columns.iter().enumerate() {
        for (row, q) in c.cells.iter().enumerate() {
            let initial = (row + col) % 2 == 1;
            let final_bit = initial ^ (row + 1 == rows);
            for (i, &node) in q.iter().enumerate() {
                trace.bit(node, 80. * PS, initial ^ (i == 1));
                trace.bit(node, 1200. * PS, final_bit ^ (i == 1));
                trace.bit(node, 2180. * PS, final_bit ^ (i == 1));
            }
        }
        let low = (rows + col) % 2;
        let q = c.cells[rows - 1];
        for i in 0..2 {
            write = write.max(trace.edge(q[i], i != low, w, 700. * PS) - w);
            trace.bit(c.lines[i], 1300. * PS, true);
            trace.bit(c.sense[i], 1900. * PS, i == low);
        }
        let dv = trace.at(c.lines[1 - low], strobe) - trace.at(c.lines[low], strobe);
        assert!(dv > 0.1, "column {col} at sense strobe: {dv} V");
        delta = delta.min(dv);
        read = read.max(trace.edge(c.sense[1 - low], false, strobe, 1900. * PS) - r);
    }
    // Sample the VDD branch at uniform intervals in precharged
    // standby, after DC initialization and before any edge.
    let leakage = [20., 40., 60., 80.]
        .map(|t| -trace.at(p.supply, t * PS))
        .iter()
        .sum::<f64>()
        / 4.;
    assert!((1e-11..1e-8).contains(&(leakage / (rows * 8) as f64)));
    [write / PS, read / PS, leakage * 1e9, delta * 1e3]
}

fn check_sram(rows: usize) -> Result<()> {
    let [tight, ax, mx] = sweep(
        &format!("sram {rows}x8"),
        |preset, workers| run_sram(rows, preset, workers),
        sram_metrics,
    )?;
    for (i, label, limit) in [
        (0, "write_ps", 1.),
        (1, "read_ps", 1.),
        (2, "standby_nA", 3.),
    ] {
        relative(label, [tight[i], ax[i], mx[i]], limit);
    }
    absolute("sense_delta_mV", [tight[3], ax[3], mx[3]], 5.);
    eprintln!("sram bits={} wrong=0", rows * 8);
    Ok(())
}

#[test]
fn sram_4x8() -> Result<()> {
    check_sram(4)
}

#[test]
fn sram_parallel_mos() -> Result<()> {
    // The full write/read cycle, sized for four 256-channel grains in
    // evaluate_devices. Count assembled channels, excluding passive loads.
    let (trace, probes) = replay("sram 18x8", Preset::Mx, |preset, workers| {
        run_sram(18, preset, workers)
    })?;
    assert!(trace.mos >= 4 * 256);
    let [_, _, _, delta] = sram_metrics(&trace, &probes);
    eprintln!("sram 18x8 min_sense_delta_mV={delta:.6}");
    Ok(())
}

#[test]
#[ignore = "64-word macro"]
fn sram_64x8() -> Result<()> {
    check_sram(64)
}

struct Island {
    rails: Vec<[Node; 2]>,
    path: Vec<Node>,
}

fn soc(b: &mut CircuitBuilder, count: usize, depth: usize, a: Node, en: Node) -> Vec<Island> {
    let vdd = drive(b, "vdd", Source::Dc(VDD));
    let mut islands: Vec<Island> = vec![];
    for k in 0..count {
        let mut rails = vec![];
        let mut path = vec![];
        let mut prev = [vdd, GROUND];
        let mut input = a;
        for j in 0..depth {
            // Resistive straps along the local rails and transverse ties
            // between neighboring islands. Each tap carries real gate current.
            let vp = b.node(&format!("vdd_{k}_{j}"));
            let vn = b.node(&format!("vss_{k}_{j}"));
            let tap = [vp, vn];
            for i in 0..2 {
                b.resistor(prev[i], tap[i], if j == 0 { 14. } else { 4. });
                if k > 0 {
                    b.resistor(islands[k - 1].rails[j][i], tap[i], 32.);
                }
            }
            b.capacitor(vp, vn, 30. * FF);
            rails.push(tap);
            prev = tap;

            // Sensitized NAND2 followed by repeaters, all four terminals
            // referenced to the local supplies. Enable is a second launch arc.
            let y = b.private_node();
            if j == 0 {
                let stack = b.private_node();
                pmos(b, y, input, vp, 2.);
                pmos(b, y, en, vp, 2.);
                mos(b, MosType::Nmos, [y, input, stack, vn], 2.);
                mos(b, MosType::Nmos, [stack, en, vn, vn], 2.);
                b.capacitor(stack, vn, 2. * FF);
            } else {
                pmos(b, y, input, vp, 2.);
                mos(b, MosType::Nmos, [y, input, vn, vn], 1.);
            }

            // Synthetic extracted pi sections with distinct routes and
            // inter-island coupling. Observe the far end of every wire.
            let wire = b.private_node();
            let far = b.node(&format!("rx_{k}_{j}"));
            let length = 1. + 0.1 * ((3 * k + j) % 7) as f64;
            b.resistor(y, wire, 105. * length);
            b.resistor(wire, far, 135. * length);
            b.capacitor(y, vn, 3. * FF);
            b.capacitor(wire, vn, 4. * length * FF);
            b.capacitor(far, vn, 6. * length * FF);
            if k > 0 {
                b.capacitor(far, islands[k - 1].path[j], 1.2 * FF);
            }
            path.push(far);
            input = far;
        }
        islands.push(Island { rails, path });
    }
    islands
}

fn check_soc(count: usize, depth: usize) -> Result<()> {
    let slot = (160. + 100. * depth as f64) * PS;
    let [tight, ax, mx] = sweep(
        &format!("pex {count}x{depth}"),
        |preset, workers| {
            let mut b = CircuitBuilder::new();
            let launch = 120. * PS;
            let signal = |start, lo, hi| {
                Source::Pwl(vec![
                    (0., lo),
                    (start, lo),
                    (start + 60. * PS, hi),
                    (start + 2. * slot, hi),
                    (start + 2. * slot + 60. * PS, lo),
                ])
            };
            let a = drive(&mut b, "a", signal(launch, 0., VDD));
            let en = drive(&mut b, "en", signal(launch + slot, VDD, 0.));
            let islands = soc(&mut b, count, depth, a, en);
            let sim = preset.simulator(b, workers, 8. * PS, vec![], true)?;
            Ok((Trace::capture(sim, launch + 4. * slot)?, (a, en, islands)))
        },
        |trace, (a, en, islands)| {
            let start = trace.edge(*a, true, 0., slot);
            let disable = trace.edge(*en, false, slot, 2. * slot);
            let mut critical = 0_f64;
            let mut drop = 0_f64;
            let mut bounce = 0_f64;
            for island in islands {
                for (j, &rx) in island.path.iter().enumerate() {
                    let inverted = j % 2 == 0;
                    for (i, active) in [false, true, false, false, false].into_iter().enumerate() {
                        trace.bit(rx, (100. * PS) + i as f64 * slot, active ^ inverted);
                    }
                    let changes = trace
                        .state
                        .windows(2)
                        .filter(|pair| (pair[0][rx.0] >= HALF) != (pair[1][rx.0] >= HALF))
                        .count();
                    assert_eq!(changes, 2, "glitch or dropped transition on {rx:?}");
                }
                let out = *island.path.last().unwrap();
                let rising = depth.is_multiple_of(2);
                critical = critical.max(trace.edge(out, rising, start, start + slot) - start);
                critical =
                    critical.max(trace.edge(out, !rising, disable, disable + slot) - disable);
                for &[vp, vn] in &island.rails {
                    for x in &trace.state {
                        drop = drop.max(VDD - x[vp.0]);
                        bounce = bounce.max(x[vn.0]);
                    }
                }
            }
            assert!((1e-3..0.2 * VDD).contains(&drop) && (1e-3..0.2 * VDD).contains(&bounce));
            [critical / PS, drop * 1e3]
        },
    )?;
    relative("critical_ps", [tight[0], ax[0], mx[0]], 2.);
    relative("peak_drop_mV", [tight[1], ax[1], mx[1]], 5.);
    eprintln!("pex receivers={} logic_errors=0", count * depth);
    Ok(())
}

#[test]
fn pex_logic_and_power_grid() -> Result<()> {
    check_soc(3, 4)
}

#[test]
#[ignore = "32 logic islands with distributed interconnect and supply grids"]
fn pex_large_grid() -> Result<()> {
    check_soc(32, 12)
}

// Current-starved three-stage ring. The control drives all three footers
// and a replica that biases the PMOS headers. Release the alternating ICs
// into the odd loop, with no externally supplied clock or phase ramp.
fn ring(b: &mut CircuitBuilder, vdd: Node, ctrl: Node) -> Node {
    let bias = b.node("header_bias");
    nmos(b, bias, ctrl, GROUND, 2.);
    pmos(b, bias, bias, vdd, 4.);
    b.ic(bias, HALF);
    let stages = ["ro0", "ro1", "ro2"].map(|s| b.node(s));
    for (i, &out) in stages.iter().enumerate() {
        let input = stages[(i + 2) % 3];
        let head = b.private_node();
        let foot = b.private_node();
        pmos(b, head, bias, vdd, 4.);
        mos(b, MosType::Pmos, [out, input, head, vdd], 3.);
        nmos(b, out, input, foot, 1.5);
        nmos(b, foot, ctrl, GROUND, 2.);
        b.capacitor(out, GROUND, 12. * FF);
        b.ic(head, VDD);
        b.ic(out, if i == 1 { VDD } else { 0. });
    }
    stages[2]
}

#[test]
fn fastspice_free_running_ring() -> Result<()> {
    let [tight, ax, mx] = sweep(
        "ring",
        |preset, workers| {
            let mut b = CircuitBuilder::new();
            let vdd = drive(&mut b, "vdd", Source::Dc(VDD));
            let ctrl = drive(&mut b, "ctrl", Source::Dc(HALF));
            b.ic(vdd, VDD);
            b.ic(ctrl, HALF);
            let out = ring(&mut b, vdd, ctrl);
            let sim = preset.simulator(b, workers, 1.5 * PS, vec![], false)?;
            Ok((Trace::capture(sim, 10e-9)?, out))
        },
        |trace, &out| {
            let edges: Vec<_> = trace.crossings(out).map(|(t, _)| t).collect();
            assert_eq!(edges.len(), 18, "expected nine full swings");
            for (i, pair) in edges.windows(2).enumerate() {
                trace.bit(out, 0.5 * (pair[0] + pair[1]), i % 2 == 0);
            }
            // Seven complete periods from the second to ninth rising edge.
            let freq = 7. / (edges[16] - edges[2]);
            assert!((850e6..1e9).contains(&freq));
            (freq, edges)
        },
    )?;
    relative("ring_MHz", [tight.0, ax.0, mx.0].map(|f| f * 1e-6), 0.25);
    check_edges("ring", [&tight.1, &ax.1, &mx.1]);
    Ok(())
}

// Diode-connected PMOS and NMOS establish the reference current through
// the resistor. Mirror it into two switched branches sharing a high-Z load.
fn charge_pump(b: &mut CircuitBuilder, vdd: Node, up_n: Node, dn: Node, ctrl: Node) -> [Node; 2] {
    let [bp, bn, src, sink] = ["bp", "bn", "src", "sink"].map(|s| b.node(s));
    pmos(b, bp, bp, vdd, 1.6);
    b.resistor(bp, bn, 7500.);
    nmos(b, bn, bn, GROUND, 0.8);
    pmos(b, src, bp, vdd, 1.6);
    mos(b, MosType::Pmos, [ctrl, up_n, src, vdd], 1.2);
    nmos(b, ctrl, dn, sink, 0.6);
    nmos(b, sink, bn, GROUND, 0.8);
    // Balance the larger switched PMOS diffusion on the sourcing side.
    b.capacitor(sink, GROUND, 0.5 * FF);
    b.ic(bp, 0.66);
    b.ic(bn, 0.54);
    b.ic(src, VDD);
    [bp, bn]
}

#[test]
fn fastspice_mirror_kickback_and_leakage() -> Result<()> {
    const LOAD: f64 = 80. * FF;
    let [tight, ax, mx] = sweep(
        "pump",
        |preset, workers| {
            let mut b = CircuitBuilder::new();
            let vdd = drive(&mut b, "vdd", Source::Dc(VDD));
            let up_n = wave(
                &mut b,
                "up_n",
                &[(0., VDD), (300., VDD), (320., 0.), (820., 0.), (840., VDD)],
            );
            let dn = wave(
                &mut b,
                "dn",
                &[
                    (0., 0.),
                    (1400., 0.),
                    (1420., VDD),
                    (1920., VDD),
                    (1940., 0.),
                ],
            );
            let ctrl = b.node("ctrl");
            let bias = charge_pump(&mut b, vdd, up_n, dn, ctrl);
            b.capacitor(ctrl, GROUND, LOAD);
            b.ic(vdd, VDD);
            b.ic(up_n, VDD);
            b.ic(ctrl, HALF);
            let sim = preset.simulator(b, workers, 1e-9, vec![], false)?;
            Ok((Trace::capture(sim, 410e-9)?, (ctrl, bias)))
        },
        |trace, &(ctrl, [bp, bn])| {
            // Measure switch feedthrough back into the reference gates
            // over the first 200 ps of each pulse on the accepted mesh.
            let kick = |node, start, sign: f64| {
                let before = trace.at(node, start * PS);
                trace
                    .time
                    .iter()
                    .zip(&trace.state)
                    .filter(|&(&t, _)| (start * PS..=(start + 200.) * PS).contains(&t))
                    .map(|(_, x)| sign * (x[node.0] - before) * 1e3)
                    .fold(0., f64::max)
            };
            let up = trace.at(ctrl, 1200. * PS) - trace.at(ctrl, 300. * PS);
            let down = trace.at(ctrl, 1400. * PS) - trace.at(ctrl, 2500. * PS);
            let kicks = [kick(bp, 300., -1.), kick(bn, 1400., 1.)];
            assert!([up, down].iter().all(|v| (0.08..0.14).contains(v)));
            assert!(kicks.iter().all(|mv| (10.0..50.0).contains(mv)));
            // Once both switches have been off for 8 ns, C*dV/dt measures
            // net leakage. The 0.6 um width imbalance predicts +30 pA.
            let leak = LOAD * (trace.at(ctrl, 410e-9) - trace.at(ctrl, 10e-9)) / 400e-9;
            assert!((25e-12..35e-12).contains(&leak), "leakage {leak} A");
            [1e3 * up, 1e3 * down, kicks[0], kicks[1], leak * 1e12]
        },
    )?;
    for (i, label) in ["up_mV", "dn_mV", "p_kick_mV", "n_kick_mV", "leak_pA"]
        .iter()
        .enumerate()
    {
        relative(label, [tight[i], ax[i], mx[i]], 3.);
    }
    Ok(())
}

// Only the PFD and divider are digital. Each divided rising half-supply
// crossing feeds back through the switched mirrors and passive RC filter.
fn pll(cfg: &PllConfig, cycles: u64, preset: Preset, workers: usize) -> Result<(Trace, Node)> {
    let mut b = CircuitBuilder::new();
    let vdd = drive(&mut b, "vdd", Source::Dc(VDD));
    let [up_n, dn, ctrl, zero] = ["up_n", "dn", "ctrl", "zero"].map(|s| b.node(s));
    b.ic(vdd, VDD);
    b.ic(up_n, VDD);
    let pumps = [(up_n, Logic::High), (dn, Logic::Low)].map(|(pad, idle)| {
        let mut d = SsL2e::new(vdd, pad, GROUND, 100., Coupling::Pin4);
        d.transition = 12. * PS;
        d.drive(-d.transition, idle, 6, 6);
        b.l2e(d)
    });
    charge_pump(&mut b, vdd, up_n, dn, ctrl);
    b.capacitor(ctrl, GROUND, cfg.c_p);
    b.resistor(ctrl, zero, cfg.r_z);
    b.capacitor(zero, GROUND, cfg.c_z);
    b.ic(ctrl, cfg.v_ctrl_init);
    b.ic(zero, cfg.v_ctrl_init);
    let out = ring(&mut b, vdd, ctrl);
    let clock = cross(
        out,
        Threshold::Absolute {
            low: 0.4 * VDD,
            high: HALF,
        },
        cfg.vco_part,
        cfg.vco_slot,
        cfg.vco_driver,
    );
    // Reduce the step ceiling when the VCO runs longer between corrections.
    let step = 8. * PS / f64::from(cfg.n_div);
    let mut sim = preset.simulator(b, workers, step, vec![clock], false)?;
    let mut trace = Trace::new(&sim);
    let end = (cycles as f64 + 0.35) / cfg.f_ref_hz;
    // Equal clock-to-Q delays. Even MX must discover the exact crossing
    // before either gate changes, then land on its scheduled drive time.
    const DELAY: f64 = 32. * PS;
    assert!(sim.config.max_step < DELAY);
    let mut next = 1;
    let mut divided = f64::INFINITY;
    let mut reset = f64::INFINITY;
    let mut pfd = [false; 2];
    while sim.time < end {
        let reference = next as f64 / cfg.f_ref_hz + DELAY;
        let limit = end.min(reference).min(divided).min(reset);
        let (step, events) = sim.step(limit)?;
        assert!(step.end > step.start);
        sim.recycle_step(step);
        for event in events {
            if event.value == Logic::High {
                trace.vco_edges.push(event.time);
                if trace.vco_edges.len().is_multiple_of(cfg.n_div as usize) {
                    assert!(divided.is_infinite());
                    divided = event.time + DELAY;
                }
            }
        }
        let prev = pfd;
        if sim.time == reference {
            pfd[0] = true;
            next += 1;
        }
        if sim.time == divided {
            pfd[1] = true;
            divided = f64::INFINITY;
        }
        if sim.time == reset {
            pfd = [false; 2];
            reset = f64::INFINITY;
        }
        if pfd != prev {
            // Delayed common reset gives both switches a finite on-time
            // even at lock. The leading edge sets the net pump direction.
            if pfd == [true; 2] {
                reset = sim.time + 40. * PS;
            }
            // UP closes a PMOS, DOWN closes an NMOS.
            for (i, high) in [!pfd[0], pfd[1]].into_iter().enumerate() {
                if prev[i] != pfd[i] {
                    let level = if high { Logic::High } else { Logic::Low };
                    sim.circuit
                        .driver_mut(pumps[i])
                        .drive(sim.time, level, 6, 6);
                }
            }
            assert!(sim.jump()?.is_empty());
        }
        trace.push(&sim);
    }
    sim.finish_transient()?;
    trace.digest = sim.trajectory_digest().unwrap();
    Ok((trace, ctrl))
}

fn check_pll(cfg: PllConfig, cycles: u64) -> Result<()> {
    let n = cfg.n_div as usize;
    let period = 1. / cfg.f_ref_hz;
    assert_eq!(cfg.f_ref_hz * n as f64, cfg.f0_hz);
    let [tight, ax, mx] = sweep(
        &format!("pll /{n}"),
        |preset, workers| pll(&cfg, cycles, preset, workers),
        |trace, &ctrl| {
            // Pair each divided edge with the same numbered REF, so a cycle
            // slip cannot be hidden by choosing the nearest REF edge.
            assert_eq!(trace.vco_edges.len() / n, cycles as usize);
            // Lock is the first REF cycle after the last excursion, with
            // at least 16 full observations inside both bands. Sample
            // Vctrl a quarter period after each REF to avoid pump switching.
            let mut last_bad = 0;
            let mut settled = 0.;
            let mut offset = 0.;
            const WINDOW: usize = 16;
            for (i, group) in trace.vco_edges.chunks_exact(n).enumerate() {
                let reference = (i + 1) as f64 / cfg.f_ref_hz;
                let phase_ps = (group[n - 1] - reference) / PS;
                let v = trace.at(ctrl, (i as f64 + 1.25) * period);
                let locked = (v - cfg.v_nom).abs() <= 0.002 && phase_ps.abs() <= 5.;
                if !locked {
                    last_bad = i + 1;
                }
                if i >= cycles as usize - WINDOW {
                    settled += v * 1e3 / WINDOW as f64;
                    offset += phase_ps / WINDOW as f64;
                }
            }
            assert!(
                last_bad > 0 && last_bad + WINDOW <= cycles as usize,
                "no sustained acquisition, last bad cycle {last_bad}/{cycles}"
            );
            (
                [(last_bad + 1) as f64 * period * 1e9, settled, offset],
                trace.vco_edges.clone(),
            )
        },
    )?;
    check_edges("pll", [&tight.1, &ax.1, &mx.1]);
    let [tight, ax, mx] = [tight.0, ax.0, mx.0];
    relative("lock_ns", [tight[0], ax[0], mx[0]], 2.);
    absolute("settled_mV", [tight[1], ax[1], mx[1]], 2.);
    absolute("mean_phase_ps", [tight[2], ax[2], mx[2]], 1.);
    Ok(())
}

#[test]
fn charge_pump_pll() -> Result<()> {
    check_pll(
        PllConfig {
            f_ref_hz: 500e6,
            n_div: 2,
            f0_hz: 1e9,
            v_nom: 0.614,
            v_ctrl_init: 0.59,
            c_z: 0.75e-12,
            c_p: 50e-15,
            r_z: 9000.,
            ..PllConfig::default()
        },
        26,
    )
}

#[test]
#[ignore = "divide-by-four PLL with a slower loop filter"]
fn long_lock_pll() -> Result<()> {
    check_pll(
        PllConfig {
            f_ref_hz: 250e6,
            n_div: 4,
            f0_hz: 1e9,
            v_nom: 0.614,
            v_ctrl_init: 0.59,
            c_z: 4e-12,
            c_p: 200e-15,
            r_z: 5000.,
            ..PllConfig::default()
        },
        52,
    )
}

// FastSPICE trap. Use the same topology and measurements for any future
// --preset vx candidate. A rail-only abstraction must fail the analog checks even
// if both clocked comparator decisions happen to be correct.
fn pass_gate(b: &mut CircuitBuilder, vdd: Node, a: Node, z: Node, en: Node) {
    let en_b = b.private_node();
    inverter(b, en, en_b, vdd, 2.);
    b.capacitor(en_b, GROUND, 4. * FF);
    nmos(b, z, en, a, 4.);
    mos(b, MosType::Pmos, [z, en_b, a, vdd], 8.);
}

struct Trap {
    boost: Node,
    top: Node,
    dac: [Node; 3],
    data: Node,
    clk: Node,
    out: [Node; 2],
}

fn trap() -> (CircuitBuilder, Trap) {
    let mut b = CircuitBuilder::new();
    let vdd = drive(&mut b, "vdd", Source::Dc(VDD));
    let vin = wave(
        &mut b,
        "vin",
        &[
            (0., 0.76),
            (380., 0.76),
            (440., 0.96),
            (1140., 0.96),
            (1200., 0.35),
        ],
    );
    let pre = wave(&mut b, "pre", &[(0., VDD), (60., VDD), (120., 0.)]);
    let sample = wave(
        &mut b,
        "sample",
        &[(0., 0.), (180., 0.), (240., VDD), (800., VDD), (860., 0.)],
    );
    let reset = wave(&mut b, "reset", &[(0., 0.), (870., 0.), (930., VDD)]);
    let [base, boost, top] = ["base", "boost", "top"].map(|s| b.node(s));
    // Precharge with an NMOS, then lift the floating gate by connecting
    // the other end of the flying capacitor to the changing input.
    nmos(&mut b, base, pre, GROUND, 3.);
    nmos(&mut b, boost, pre, vdd, 2.);
    b.capacitor(boost, base, 100. * FF);
    pass_gate(&mut b, vdd, vin, base, sample);
    nmos(&mut b, boost, reset, GROUND, 4.);
    nmos(&mut b, base, reset, GROUND, 4.);
    nmos(&mut b, top, boost, vin, 8.);

    // Static CMOS code drivers switch 100 -> 011. Disconnect the LSB
    // pass gate before toggling its driver again, leaving two floating plates.
    let code = wave(&mut b, "code", &[(0., 0.), (1870., 0.), (1930., VDD)]);
    let data_n = wave(
        &mut b,
        "data_n",
        &[
            (0., VDD),
            (1870., VDD),
            (1930., 0.),
            (2380., 0.),
            (2440., VDD),
        ],
    );
    let en = wave(&mut b, "pass", &[(0., VDD), (2180., VDD), (2240., 0.)]);
    let data = b.node("data");
    let dac = ["lsb", "middle", "msb"].map(|s| b.node(s));
    inverter(&mut b, code, dac[2], vdd, 4.);
    inverter(&mut b, dac[2], dac[1], vdd, 3.);
    inverter(&mut b, data_n, data, vdd, 2.);
    pass_gate(&mut b, vdd, data, dac[0], en);
    for (node, weight) in dac.into_iter().zip([1., 2., 4.]) {
        b.capacitor(top, node, weight * 20. * FF);
    }
    b.capacitor(top, GROUND, 20. * FF); // dummy unit
    let reference = drive(&mut b, "ref", Source::Dc(0.87));
    let clk = wave(
        &mut b,
        "compare",
        &[
            (0., 0.),
            (1300., 0.),
            (1360., VDD),
            (1650., VDD),
            (1710., 0.),
            (2580., 0.),
            (2640., VDD),
        ],
    );
    let out = strong_arm(&mut b, vdd, clk, [top, reference]);
    (
        b,
        Trap {
            boost,
            top,
            dac,
            data,
            clk,
            out,
        },
    )
}

#[test]
fn fastspice_bootstrap_strongarm_cdac_pass_gate() -> Result<()> {
    let [tight, ax, mx] = sweep(
        "trap",
        |preset, workers| {
            let (b, p) = trap();
            let sim = preset.simulator(b, workers, 6. * PS, vec![], true)?;
            Ok((Trace::capture(sim, 2900. * PS)?, p))
        },
        |trace, p| {
            let mv = |node, t| 1e3 * trace.at(node, t * PS);
            let boost = mv(p.boost, 780.);
            let track = mv(p.top, 780.);
            let hold = mv(p.top, 1260.);
            let step = mv(p.top, 1820.) - mv(p.top, 2160.);
            let isolated = mv(p.top, 2520.);
            assert!(boost > 1600. && (track - 960.).abs() < 5.);
            assert!((hold - 960.).abs() < 25. && (hold - mv(p.top, 1100.)).abs() < 2.);
            assert!((step - 150.).abs() < 5.);
            assert!((isolated - mv(p.top, 2320.)).abs() < 4.);
            trace.bit(p.data, 2160. * PS, true);
            trace.bit(p.data, 2520. * PS, false);
            for (i, &node) in p.dac.iter().enumerate() {
                trace.bit(node, 1260. * PS, i == 2);
                trace.bit(node, 2520. * PS, i != 2);
            }
            let mut delays = [0.; 2];
            for (i, start) in [1300., 2580.].into_iter().enumerate() {
                for (j, &node) in p.out.iter().enumerate() {
                    trace.bit(node, (start - 40.) * PS, true);
                    trace.bit(node, (start + 280.) * PS, j != i);
                }
                let t = trace.edge(p.clk, true, start * PS, (start + 60.) * PS);
                delays[i] = (trace.edge(p.out[i], false, t, (start + 280.) * PS) - t) / PS;
            }
            [boost, track, hold, step, isolated, delays[0], delays[1]]
        },
    )?;
    for (i, label) in [
        "boost_mV",
        "track_mV",
        "held_mV",
        "cdac_step_mV",
        "isolated_mV",
    ]
    .iter()
    .enumerate()
    {
        absolute(label, [tight[i], ax[i], mx[i]], 2.);
    }
    for (i, label) in [(5, "compare_high_ps"), (6, "compare_low_ps")] {
        relative(label, [tight[i], ax[i], mx[i]], 2.);
    }
    Ok(())
}
