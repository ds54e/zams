//! Offline commercial transient gates. Run the scaled cases with
//! `--release --test v0430_commercial_bench_suite -- --ignored --nocapture --test-threads=1`.
//! Timings include construction, initialization and capture of the accepted mesh.
//! The three logged errors are AX vs tight AX, MX vs tight AX and MX vs AX.
//! All three must pass. Worker replays compare every state bit before accepting
//! a result. There is no wall-time assertion on shared CI hardware.

use std::{sync::Arc, time::Instant};
use zams_solve::{
    api::{AdapterMode, BoundaryChange, Coupling, PhysTime},
    benchmarks::{PllConfig, VpiSolverAdapter},
    cross, AnalogSolverBridge, CircuitBuilder, Config, ErrPreset, Logic, Method, Mos1, MosType,
    Node, ReducedPreset, Result, Simulator, Source, SsE2l, SsL2e, Threshold, TralConfig, GROUND,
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
    vco_edges: Vec<PhysTime>,
}

impl Trace {
    fn push(&mut self, time: f64, state: Arc<[f64]>) {
        assert!(time.is_finite() && state.iter().all(|v| v.is_finite()));
        assert!(self.time.last().is_none_or(|&prev| prev <= time));
        self.time.push(time);
        self.state.push(state);
    }

    fn capture(mut sim: Simulator, stop: f64) -> Result<Self> {
        let mut trace = Self::default();
        trace.push(sim.time, sim.x.clone());
        while sim.time < stop {
            let (step, _) = sim.step(stop)?;
            assert!(step.end > step.start);
            trace.push(sim.time, sim.x.clone());
            sim.recycle_step(step);
        }
        sim.finish_transient()?;
        trace.digest = sim.trajectory_digest().unwrap();
        Ok(trace)
    }

    fn check_replay(&self, other: &Self) {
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
    fn edge(&self, node: Node, rising: bool, start: f64, end: f64) -> f64 {
        let first = self.time.partition_point(|&t| t <= start);
        for i in first..self.time.len() {
            if self.time[i - 1] >= end {
                break;
            }
            let a = self.state[i - 1][node.0];
            let b = self.state[i][node.0];
            if (a < HALF && b >= HALF && rising) || (a > HALF && b <= HALF && !rising) {
                let t = self.time[i - 1] + (self.time[i] - self.time[i - 1]) * (HALF - a) / (b - a);
                if (start..=end).contains(&t) {
                    return t;
                }
            }
        }
        panic!("missing edge on {node:?}, rising={rising}, {start:e}..{end:e} s")
    }

    fn bit(&self, node: Node, t: f64, high: bool) {
        let v = self.at(node, t);
        assert!(
            (v - if high { VDD } else { 0. }).abs() <= 0.2 * VDD,
            "logic error on {node:?} at {t:e} s, expected high={high}, got {v} V"
        );
    }
}

fn sweep<P, T>(
    name: &str,
    run: impl Fn(Preset, usize) -> Result<(Trace, P)>,
    measure: impl Fn(&Trace, &P) -> T,
) -> Result<[T; 3]> {
    let timed = |preset, workers| {
        let start = Instant::now();
        let (trace, probes) = run(preset, workers)?;
        let wall = start.elapsed().as_secs_f64();
        eprintln!(
            "{name} {preset:?} {workers}T wall_s={wall:.9} samples={} digest={:016x}",
            trace.time.len(),
            trace.digest
        );
        Ok((trace, probes))
    };
    let profile = |preset| -> Result<_> {
        let (trace, probes) = timed(preset, 1)?;
        let metrics = measure(&trace, &probes);
        let (replay, _) = timed(preset, 4)?;
        trace.check_replay(&replay);
        eprintln!("{name} {preset:?} 1T vs 4T = 0 ULP");
        Ok(metrics)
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
    // Explicit node loads plus linear gate overlap. Level one has no weak
    // inversion, so use finite width-scaled reverse junction leakage.
    b.mos1(Mos1 {
        w: width_um * 1e-6,
        l: 0.18e-6,
        vth: 0.34,
        kp: if kind == MosType::Nmos { 180e-6 } else { 90e-6 },
        lambda: 0.04,
        isat: width_um * 50e-12,
        cgso: 1e-10,
        cgdo: 1e-10,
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
            columns,
        },
    )
}

fn check_sram(rows: usize) -> Result<()> {
    let [tight, ax, mx] = sweep(
        &format!("sram {rows}x8"),
        |preset, workers| {
            let (b, probes) = sram(rows);
            let sim = preset.simulator(b, workers, 12. * PS, vec![], true)?;
            Ok((Trace::capture(sim, 2200. * PS)?, probes))
        },
        |trace, p| {
            let w = trace.edge(p.select_n, false, 300. * PS, 500. * PS);
            let r = trace.edge(p.select_n, false, 1450. * PS, 1600. * PS);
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
                assert!(
                    trace.at(c.lines[1 - low], 1900. * PS) - trace.at(c.lines[low], 1900. * PS)
                        > 0.1
                );
                read = read.max(trace.edge(c.sense[1 - low], false, r, 1900. * PS) - r);
            }
            // Sample the VDD branch at uniform intervals in precharged
            // standby, after DC initialization and before any edge.
            let leakage = [20., 40., 60., 80.]
                .map(|t| -trace.at(p.supply, t * PS))
                .iter()
                .sum::<f64>()
                / 4.;
            assert!((1e-11..1e-8).contains(&(leakage / (rows * 8) as f64)));
            [write / PS, read / PS, leakage * 1e9]
        },
    )?;
    for (i, label, limit) in [
        (0, "write_ps", 1.),
        (1, "read_ps", 1.),
        (2, "standby_nA", 3.),
    ] {
        relative(label, [tight[i], ax[i], mx[i]], limit);
    }
    eprintln!("sram bits={} wrong=0", rows * 8);
    Ok(())
}

#[test]
fn sram_4x8() -> Result<()> {
    check_sram(4)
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

// Closed-loop charge pump. Integrate VCO phase in cycles and drive the
// digital divider from actual periodic crossings, including during pull-in.
fn pll(cfg: &PllConfig, cycles: u64, preset: Preset, workers: usize) -> Result<(Trace, Node)> {
    let mut b = CircuitBuilder::new();
    let rail = drive(&mut b, "rail", Source::Dc(1.));
    let [up, dn, ctrl, zero, phase] = ["up", "dn", "ctrl", "zero", "phase"].map(|s| b.node(s));
    let pumps = [up, dn].map(|pad| {
        let mut d = SsL2e::new(rail, pad, GROUND, 50., Coupling::Pin4);
        d.drive(0., Logic::Low, 6, 6);
        b.l2e(d)
    });
    b.vccs(GROUND, ctrl, up, dn, cfg.i_cp);
    // A small bleed requires two ps of net UP pulse per reference cycle.
    b.current(
        ctrl,
        GROUND,
        Source::Dc(cfg.i_cp * (2. * PS * cfg.f_ref_hz)),
    );
    b.capacitor(ctrl, GROUND, cfg.c_p);
    b.resistor(ctrl, zero, cfg.r_z);
    b.capacitor(zero, GROUND, cfg.c_z);
    b.ic(ctrl, cfg.v_ctrl_init);
    b.ic(zero, cfg.v_ctrl_init);
    const C_PHASE: f64 = 1e-12;
    b.capacitor(phase, GROUND, C_PHASE);
    b.current(
        GROUND,
        phase,
        Source::Dc(C_PHASE * (cfg.f0_hz - cfg.k_vco_hz_per_v * cfg.v_nom)),
    );
    b.vccs(GROUND, phase, ctrl, GROUND, C_PHASE * cfg.k_vco_hz_per_v);
    let clock = cross(
        phase,
        Threshold::Periodic {
            period: 1.,
            offset: 0.,
        },
        cfg.vco_part,
        cfg.vco_slot,
        cfg.vco_driver,
    );
    let sim = preset.simulator(b, workers, 1. / cfg.f0_hz, vec![clock], false)?;
    let nodes: Vec<_> = (0..sim.x.len()).map(Node).collect();
    let tick = cfg.tick_sec;
    let end = PhysTime::from_sec((cycles as f64 + 0.5) / cfg.f_ref_hz, tick)?;
    let mut bridge = AnalogSolverBridge::new(sim, tick, cfg.history_capacity)?;
    bridge.bind_input(cfg.up_slot, pumps[0])?;
    bridge.bind_input(cfg.dn_slot, pumps[1])?;
    bridge.stop_at(end)?;
    let mut host = VpiSolverAdapter::new(bridge, [cfg.vco_part]);
    let mut next = 1;
    let mut trace = Trace::default();
    let mut pfd = [false; 2];
    loop {
        let reference = PhysTime::from_clock_edge(next, cfg.f_ref_hz, tick)?;
        let limit = end.min(reference);
        let at = host.next_event_time(limit)?.unwrap_or(limit);
        let prev = pfd;
        if at == reference {
            pfd[0] = true;
            next += 1;
        }
        for event in host.step_to(at)? {
            if Logic::from_value(&event.drive.value)? == Logic::High {
                trace.vco_edges.push(event.at);
                if trace.vco_edges.len().is_multiple_of(cfg.n_div as usize) {
                    pfd[1] = true;
                }
            }
        }
        // Two set flops and an asynchronous reset. An early divided clock
        // sinks current until REF arrives, a late one sources it.
        if pfd == [true; 2] {
            pfd = [false; 2];
        }
        if pfd != prev {
            let changes = std::array::from_fn::<_, 2, _>(|i| BoundaryChange {
                slot: [cfg.up_slot, cfg.dn_slot][i],
                value: if pfd[i] { Logic::High } else { Logic::Low }.value(),
                strength: vec![(6, 6)],
                forced_bits: vec![],
            });
            assert!(host.put_digital(at, &changes)?.is_empty());
        }
        host.bridge_mut().seal_with_mesh(at, 0, &nodes, |t, x| {
            trace.push(t.diff_sec(PhysTime(0), tick), Arc::from(x));
        })?;
        if at == end {
            break;
        }
    }
    trace.digest = host.bridge().committed_trajectory_hash();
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
                let reference =
                    PhysTime::from_clock_edge(i as u64 + 1, cfg.f_ref_hz, cfg.tick_sec).unwrap();
                let phase_ps = group[n - 1].diff_sec(reference, cfg.tick_sec) / PS;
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
            assert!((offset - 2.).abs() < 0.5, "pump balance at {offset} ps");
            [(last_bad + 1) as f64 * period * 1e9, settled, offset]
        },
    )?;
    relative("lock_ns", [tight[0], ax[0], mx[0]], 2.);
    absolute("settled_mV", [tight[1], ax[1], mx[1]], 2.);
    absolute("phase_ps", [tight[2], ax[2], mx[2]], 5.);
    Ok(())
}

#[test]
fn charge_pump_pll() -> Result<()> {
    check_pll(
        PllConfig {
            f_ref_hz: 100e6,
            n_div: 12,
            f0_hz: 1.2e9,
            c_z: 8e-12,
            c_p: 0.8e-12,
            r_z: 10000.,
            ..PllConfig::default()
        },
        80,
    )
}

#[test]
#[ignore = "2.4 GHz VCO and slow 100 pF loop filter"]
fn long_lock_pll() -> Result<()> {
    check_pll(
        PllConfig {
            f_ref_hz: 40e6,
            n_div: 60,
            f0_hz: 2.4e9,
            c_z: 100e-12,
            c_p: 10e-12,
            r_z: 6970.,
            ..PllConfig::default()
        },
        400,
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
    nmos(&mut b, top, boost, vin, 10.);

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
