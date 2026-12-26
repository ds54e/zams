//! Compare fx with an independent, unreduced Zams transient. Both use the
//! same MOS1 cards, stored bits, drivers and binary-exact BE grid. The
//! reference solves DC first. Check every initial voltage against fx's rail
//! initialization before timing either transient.
use std::time::{Duration, Instant};
use zams_solve::array_dormancy::{
    ArraySample, ArrayStep, ArrayTrace, Cell6T, DormancyArrayFx, DormancyConfig, BL, BLB, Q, QB,
    VDD, WL,
};
use zams_solve::{
    CircuitBuilder, Config, Method, Mos1, MosType, Node, Result, Simulator, Source, GROUND,
};
use MosType::{Nmos, Pmos};

const DD: f64 = 1.2;
const DT: f64 = 1. / (1_u64 << 38) as f64; // 3.64 ps
const PERIOD: usize = 144;
const STROBE: usize = 31;
const SENSE: f64 = 0.075;

fn mos(kind: MosType, pins: [Node; 4], width_um: f64) -> Mos1 {
    Mos1 {
        w: width_um * 1e-6,
        l: 0.18e-6,
        vth: 0.34,
        kp: if kind == Nmos { 180e-6 } else { 90e-6 },
        lambda: 0.04,
        isat: width_um * 5e-12,
        cox: 5e-3,
        cgso: 1.5e-10,
        cgdo: 1.5e-10,
        cj: width_um * 0.16e-15,
        mj: 0.5,
        ..Mos1::level1(kind, pins)
    }
}

fn cell() -> Cell6T {
    Cell6T {
        mos: [
            mos(Pmos, [Q, QB, VDD, VDD], 0.8),
            mos(Nmos, [Q, QB, GROUND, GROUND], 2.),
            mos(Nmos, [Q, WL, BL, GROUND], 1.2),
            mos(Pmos, [QB, Q, VDD, VDD], 0.8),
            mos(Nmos, [QB, Q, GROUND, GROUND], 2.),
            mos(Nmos, [QB, WL, BLB, GROUND], 1.2),
        ],
        storage_cap: 5e-15,
    }
}

fn bit(row: usize, col: usize) -> bool {
    (row + col) % 2 == 1
}

fn wire_cap(rows: usize) -> f64 {
    (16. + 0.85 * rows as f64) * 1e-15
}

fn engine(rows: usize, cols: usize) -> Result<DormancyArrayFx> {
    let columns = (0..cols)
        .map(|c| (0..rows).map(|r| (cell(), bit(r, c))).collect())
        .collect();
    DormancyArrayFx::new(
        DD,
        wire_cap(rows),
        mos(Pmos, [BL, WL, VDD, VDD], 6.),
        columns,
    )
}

fn config() -> DormancyConfig {
    DormancyConfig {
        v_bl_wake: 0.30,
        wake_i_tol: 3e-6,
        ..DormancyConfig::default()
    }
}

// Decode one WL at a time. Both gate edges span four grid intervals.
fn reads(selected: &[usize]) -> Vec<ArrayStep> {
    let mut steps = Vec::new();
    for &row in selected {
        for tick in 1..=PERIOD {
            let pulse = |start: usize, end: usize| {
                DD * tick
                    .saturating_sub(start)
                    .min(end.saturating_sub(tick))
                    .min(4) as f64
                    / 4.
            };
            let mut step = ArrayStep {
                dt: DT,
                precharge_n: pulse(4, 43),
                ..ArrayStep::default()
            };
            let v = pulse(12, 35);
            if v > 0. {
                step.wordlines.insert(row, v);
            }
            steps.push(step);
        }
    }
    steps
}

fn drive(steps: &[ArrayStep], signal: impl Fn(&ArrayStep) -> f64) -> Source {
    if steps.iter().all(|s| signal(s) == 0.) {
        return Source::Dc(0.);
    }
    let mut points = vec![(0., 0.)];
    for (i, step) in steps.iter().enumerate() {
        let v = signal(step);
        if v != points.last().unwrap().1 || steps.get(i + 1).is_some_and(|s| signal(s) != v) {
            points.push(((i + 1) as f64 * DT, v));
        }
    }
    Source::Pwl(points)
}

struct Reference {
    sim: Simulator,
    lines: Vec<[Node; 2]>,
    latches: Vec<Vec<[Node; 2]>>,
}

impl Reference {
    fn new(rows: usize, cols: usize, steps: &[ArrayStep]) -> Result<Self> {
        let mut b = CircuitBuilder::new();
        let dd = b.node("vdd");
        b.voltage(dd, GROUND, Source::Dc(DD));
        b.ic(dd, DD);
        let pre = b.node("precharge_n");
        b.voltage(pre, GROUND, drive(steps, |s| s.precharge_n));
        let words: Vec<_> = (0..rows)
            .map(|r| {
                let wl = b.node(&format!("wl{r}"));
                b.voltage(
                    wl,
                    GROUND,
                    drive(steps, |s| s.wordlines.get(&r).copied().unwrap_or_default()),
                );
                wl
            })
            .collect();

        let mut lines = Vec::new();
        let mut latches = Vec::new();
        for c in 0..cols {
            let pair = [b.private_node(), b.private_node()];
            for (j, &line) in pair.iter().enumerate() {
                b.ic(line, DD);
                b.capacitor(line, GROUND, wire_cap(rows));
                b.mos1(mos(Pmos, [line, pre, dd, dd], 6.));
                if steps.iter().any(|s| s.sink[j] != 0.) {
                    b.current(line, GROUND, drive(steps, |s| s.sink[j]));
                }
            }
            let mut cells = Vec::new();
            for (r, &wl) in words.iter().enumerate() {
                let q = [b.private_node(), b.private_node()];
                for j in 0..2 {
                    b.ic(q[j], if bit(r, c) == (j == 0) { DD } else { 0. });
                    b.capacitor(q[j], GROUND, 5e-15);
                    b.mos1(mos(Nmos, [q[j], q[1 - j], GROUND, GROUND], 2.));
                    b.mos1(mos(Pmos, [q[j], q[1 - j], dd, dd], 0.8));
                    b.mos1(mos(Nmos, [q[j], wl, pair[j], GROUND], 1.2));
                }
                cells.push(q);
            }
            lines.push(pair);
            latches.push(cells);
        }
        b.set_newton_tolerances(1e-7, 1e-12, 1e-9)?;
        let circuit = b.build()?;
        assert_eq!(circuit.mos_models().count(), cols * (6 * rows + 2));
        let sim = Simulator::new(
            circuit,
            Config {
                method: Method::BackwardEuler,
                initial_step: DT,
                max_step: DT,
                adaptive: false,
                observe_trajectory_hash: false,
                ..Config::default()
            },
            vec![],
            true,
        )?;
        for (c, cells) in latches.iter().enumerate() {
            for (r, q) in cells.iter().enumerate() {
                for (j, n) in q.iter().enumerate() {
                    let rail = if bit(r, c) == (j == 0) { DD } else { 0. };
                    assert!((sim.x[n.0] - rail).abs() < 1e-6);
                }
            }
            assert!(lines[c].iter().all(|n| (sim.x[n.0] - DD).abs() < 1e-6));
        }
        Ok(Self {
            sim,
            lines,
            latches,
        })
    }

    fn cycle(&mut self, row: usize) -> Result<Vec<Vec<ArraySample>>> {
        let mut columns = vec![];
        columns.resize_with(self.lines.len(), || Vec::with_capacity(PERIOD));
        for _ in 0..PERIOD {
            let end = self.sim.time + DT;
            let (step, _) = self.sim.step(end)?;
            assert_eq!(self.sim.time, end);
            self.sim.recycle_step(step);
            for (c, samples) in columns.iter_mut().enumerate() {
                let v = |n: Node| self.sim.x[n.0];
                samples.push(ArraySample {
                    bitlines: self.lines[c].map(v),
                    active: vec![(row, self.latches[c][row].map(v))],
                });
            }
        }
        Ok(columns)
    }
}

fn delay(wave: &[ArraySample], low: usize) -> f64 {
    let differential = |s: &ArraySample| s.bitlines[1 - low] - s.bitlines[low];
    for (i, edge) in wave.windows(2).enumerate() {
        let a = differential(&edge[0]);
        let b = differential(&edge[1]);
        if a < SENSE && b >= SENSE {
            // WL goes through half supply on tick 14.
            return (i as f64 + 1. + (SENSE - a) / (b - a) - 14.) * DT;
        }
    }
    panic!("missing differential sense crossing");
}

fn compare(exact: &[Vec<ArraySample>], fx: &ArrayTrace, cycle: usize, row: usize) {
    let mut peak = 0_f64;
    let mut relative = 0_f64;
    let mut delay_error = 0_f64;
    let start = cycle * PERIOD;
    assert_eq!(fx.columns.len(), exact.len());
    for (c, full) in exact.iter().enumerate() {
        let wave = &fx.columns[c][start..start + PERIOD];
        let low = usize::from(bit(row, c));
        for (t, (s, reference)) in wave.iter().zip(full).enumerate() {
            for j in 0..2 {
                let v = reference.bitlines[j];
                let err = (s.bitlines[j] - v).abs();
                assert!(err.is_finite() && v > 0.);
                peak = peak.max(err);
                relative = relative.max(err / v);
            }
            if (12..34).contains(&t) {
                let x = s.active.iter().find(|(r, _)| *r == row).unwrap().1;
                for (u, v) in x.into_iter().zip(reference.active[0].1) {
                    assert!((u - v).abs() < 1e-3);
                }
            }
        }
        for w in [full.as_slice(), wave] {
            let bl = w[STROBE - 1].bitlines;
            assert!(
                bl[1 - low] - bl[low] > SENSE,
                "row {row} col {c} at strobe {bl:?}"
            );
            assert!(w
                .last()
                .unwrap()
                .bitlines
                .into_iter()
                .all(|v| (v - DD).abs() < 1e-3));
        }
        let target = delay(full, low);
        let measured = delay(wave, low);
        assert!(target > 0. && measured > 0.);
        delay_error = delay_error.max((measured / target - 1.).abs());
    }
    eprintln!("WL{row} peak={peak:e} V relative={relative:e} delay_error={delay_error:e}");
    assert!(peak < 1e-3 && relative < 0.005 && delay_error < 0.005);
}

#[test]
fn full_3072_mos_read_and_row_handoff() -> Result<()> {
    let steps = reads(&[0, 37]);
    let fx = engine(64, 8)?;
    let mut full = Reference::new(64, 8, &steps)?;
    let start = Instant::now();
    let first = full.cycle(0)?;
    let full_wall = start.elapsed();
    let start = Instant::now();
    let fast = fx.run(&steps[..PERIOD], config(), 1)?;
    let fx_wall = start.elapsed();
    let speedup = full_wall.as_secs_f64() / fx_wall.as_secs_f64();
    eprintln!(
        "64x8 full={full_wall:?} fx={fx_wall:?} speedup={speedup:.2}x {:?}",
        fast.audit
    );
    compare(&first, &fast, 0, 0);
    #[cfg(not(debug_assertions))]
    if std::env::var_os("CI").is_none() {
        assert!(speedup >= 10.);
    }
    assert!(fast.audit.dormant_fraction >= 0.98 && fast.audit.template_convolutions > 0);
    assert!(fast.audit.max_accepted_kcl_defect <= config().wake_i_tol);
    // Count actual Newton stamps against the same column solver with the
    // leakage gate tight enough to keep all 512 cells active.
    let awake = fx.run(
        &steps[..PERIOD],
        DormancyConfig {
            i_dormant_tol: 1e-30,
            ..config()
        },
        1,
    )?;
    assert_eq!(awake.audit.dormant_fraction, 0.);
    eprintln!(
        "64x8 active Newton cell evaluations={} all-awake={}",
        fast.audit.active_cell_evaluations, awake.audit.active_cell_evaluations
    );
    assert!(fast.audit.active_cell_evaluations > 0);
    assert!(fast.audit.active_cell_evaluations * 50 <= awake.audit.active_cell_evaluations);
    let second = full.cycle(37)?;
    full.sim.finish_transient()?;
    let both = fx.run(&steps, config(), 1)?;
    compare(&first, &both, 0, 0);
    compare(&second, &both, 1, 37);
    assert_eq!(both.audit.wake_events, 16);
    for column in &both.columns {
        assert_eq!(column[STROBE - 1].active[0].0, 0);
        assert!(column[PERIOD - 1].active.is_empty());
        assert_eq!(column[PERIOD + STROBE - 1].active[0].0, 37);
        assert!(column.last().unwrap().active.is_empty());
    }
    // Force interval replays partway through both reads, with the selected
    // latch active and the rest of the column frozen at the checkpoint.
    let narrow = DormancyConfig {
        v_bl_wake: 0.11,
        audit_interval: 8,
        ..config()
    };
    let retried = fx.run(&steps, narrow, 1)?;
    assert!(retried.audit.rollback_steps >= 16);
    compare(&first, &retried, 0, 0);
    compare(&second, &retried, 1, 37);
    Ok(())
}

// Hold the number of columns and the selected wordline fixed. Include
// grouping the initial states, every KCL audit and all trace capture.
fn timed_read(fx: &DormancyArrayFx, steps: &[ArrayStep]) -> Result<(Duration, ArrayTrace)> {
    let cfg = DormancyConfig {
        v_bl_wake: 0.8,
        ..config()
    };
    let start = Instant::now();
    let trace = fx.run(steps, cfg, 1)?;
    Ok((start.elapsed(), trace))
}

#[test]
fn scaling_12288_mos_one_active_wordline() -> Result<()> {
    let steps = reads(&[0]);
    let small = engine(16, 16)?;
    let large = engine(128, 16)?;
    let mut times = [Vec::new(), Vec::new()];
    let mut work = [0; 2];
    for _ in 0..7 {
        for (i, fx) in [&small, &large].into_iter().enumerate() {
            let (elapsed, trace) = timed_read(fx, &steps)?;
            times[i].push(elapsed);
            assert_eq!(trace.audit.rollback_steps, 0, "{:?}", trace.audit);
            assert_eq!(trace.audit.wake_events, 16);
            work[i] = trace
                .columns
                .iter()
                .flatten()
                .map(|s| s.active.len())
                .sum::<usize>();
            for (c, col) in trace.columns.iter().enumerate() {
                let sense = &col[STROBE - 1];
                let low = usize::from(bit(0, c));
                assert!(sense.bitlines[1 - low] - sense.bitlines[low] > SENSE);
                assert_eq!(sense.active.len(), 1);
                assert!(col.iter().all(|s| s.active.len() <= 1));
            }
        }
    }
    let [small, large] = times.map(|mut runs| {
        runs.sort();
        runs[3]
    });
    let ratio = large.as_secs_f64() / small.as_secs_f64();
    eprintln!("16x16={small:?} 128x16={large:?} ratio={ratio:.2} active cell-steps={work:?}");
    assert_eq!(work[0], work[1]);
    #[cfg(not(debug_assertions))]
    if std::env::var_os("CI").is_none() {
        assert!(ratio < 1.75, "8x more rows took {ratio:.2}x as long");
    }
    Ok(())
}

#[test]
fn bit_exact_replay_through_bl_rollbacks() -> Result<()> {
    let fx = engine(64, 8)?;
    let steps = reads(&[0, 37]);
    let cfg = DormancyConfig {
        v_bl_wake: 0.11,
        ..config()
    };
    let one = fx.run(&steps, cfg, 1)?;
    assert!(one.audit.rollback_steps > 0);
    assert!(one.audit.wake_events > 16);
    for workers in [4, 8] {
        let other = fx.run(&steps, cfg, workers)?;
        assert_eq!(one.audit, other.audit);
        for a in [&one.audit, &other.audit] {
            assert!(a.max_accepted_kcl_defect <= cfg.wake_i_tol);
        }
        let audit_bits = |t: &ArrayTrace| {
            [
                t.audit.dormant_fraction,
                t.audit.max_audit_kcl_defect,
                t.audit.max_accepted_kcl_defect,
            ]
            .map(f64::to_bits)
        };
        assert_eq!(audit_bits(&one), audit_bits(&other));
        assert_eq!(one.columns.len(), other.columns.len());
        for (a, b) in one.columns.iter().zip(&other.columns) {
            assert_eq!(a.len(), b.len());
            for (x, y) in a.iter().zip(b) {
                assert_eq!(x.bitlines.map(f64::to_bits), y.bitlines.map(f64::to_bits));
                assert_eq!(x.active.len(), y.active.len());
                for ((r, u), (s, v)) in x.active.iter().zip(&y.active) {
                    assert_eq!(r, s);
                    assert_eq!(u.map(f64::to_bits), v.map(f64::to_bits));
                }
            }
        }
    }
    Ok(())
}

fn drain(current: f64) -> ArrayStep {
    ArrayStep {
        dt: DT,
        sink: [current, 0.],
        ..ArrayStep::default()
    }
}

#[test]
fn wake_uses_exact_previous_charge_on_both_lines() -> Result<()> {
    let rows = 16;
    let fx = engine(rows, 1)?;
    let steps = [drain(60e-6), drain(640e-6)];
    let cfg = DormancyConfig {
        v_bl_wake: 0.01,
        ..config()
    };
    let trace = fx.run(&steps, cfg, 1)?;
    assert_eq!(trace.audit.rollback_steps, 1);
    assert_eq!(trace.audit.wake_events, rows);
    let old = &trace.columns[0][0];
    let new = &trace.columns[0][1];
    assert!(old.active.is_empty());
    assert_eq!(new.active.len(), rows);
    assert!((old.bitlines[0] - DD).abs() > 0.001);
    assert!((new.bitlines[0] - DD).abs() > cfg.v_bl_wake);
    assert!(drain_defects(rows, &steps, &trace.columns[0])[1] < 2e-12);
    Ok(())
}

// Reconstruct both bitline residuals from individual terminal charges for
// drain() steps. Frozen rows retain their last reported storage voltages.
fn drain_defects(rows: usize, steps: &[ArrayStep], wave: &[ArraySample]) -> Vec<f64> {
    use zams_solve::{DeviceEval, EvalPoint, LocalStamp};
    let branch = |m: Mos1, p: usize, before: [f64; 4], after: [f64; 4]| {
        let mut stamp = LocalStamp::default();
        let mut eval = |x: [f64; 4]| {
            m.evaluate(
                &EvalPoint {
                    x: &x,
                    time: 0.,
                    init_lim: false,
                    enable_lim: false,
                    tran: true,
                },
                &mut stamp,
            );
            (stamp.f[p], stamp.q[p])
        };
        let (_, q0) = eval(before);
        let (i, q1) = eval(after);
        i + (q1 - q0) / DT
    };
    assert_eq!(wave.len(), steps.len());
    let mut bl = [DD; 2];
    let mut x: Vec<_> = (0..rows)
        .map(|r| if bit(r, 0) { [DD, 0.] } else { [0., DD] })
        .collect();
    let mut defects = Vec::new();
    for (step, sample) in steps.iter().zip(wave) {
        let mut next = x.clone();
        for &(r, v) in &sample.active {
            next[r] = v;
        }
        let mut peak = 0_f64;
        for j in 0..2 {
            let (a, b) = (bl[j], sample.bitlines[j]);
            let mut kcl = wire_cap(rows) * (b - a) / DT + step.sink[j];
            kcl += branch(
                mos(Pmos, [BL, WL, VDD, VDD], 6.),
                0,
                [a, 0., DD, DD],
                [b, 0., DD, DD],
            );
            for r in 0..rows {
                kcl += branch(
                    mos(Nmos, [Q, WL, BL, GROUND], 1.2),
                    2,
                    [x[r][j], 0., a, 0.],
                    [next[r][j], 0., b, 0.],
                );
            }
            assert!(kcl.is_finite());
            peak = peak.max(kcl.abs());
        }
        defects.push(peak);
        bl = sample.bitlines;
        x = next;
    }
    defects
}

#[test]
fn intermediate_slew_replays_from_the_last_certified_boundary() -> Result<()> {
    let rows = 16;
    let fx = engine(rows, 1)?;
    let mut steps = vec![drain(0.); 8];
    steps[3] = drain(50e-6); // non-rail charge at the first boundary
    steps[4] = drain(100e-6);
    steps[5] = drain(640e-6);
    let cfg = DormancyConfig {
        wake_i_tol: 1e-7,
        ..config()
    };
    assert_eq!(cfg.audit_interval, 1);
    // A loose run exposes the missed pulse. Both four-step boundaries pass.
    let loose = fx.run(&steps, config(), 1)?;
    assert_eq!(loose.audit.dormant_fraction, 1.);
    let defects = drain_defects(rows, &steps, &loose.columns[0]);
    assert!(defects[..5].iter().all(|&d| d < cfg.wake_i_tol));
    assert!(
        defects[5] > cfg.wake_i_tol && defects[7] < cfg.wake_i_tol,
        "{defects:?}"
    );
    assert!((loose.audit.max_accepted_kcl_defect - defects[5]).abs() < 1e-12);

    let immediate = fx.run(&steps, cfg, 1)?;
    let batched = fx.run(
        &steps,
        DormancyConfig {
            audit_interval: 4,
            ..cfg
        },
        1,
    )?;
    for (trace, replay) in [(&immediate, 5..6), (&batched, 4..8)] {
        assert!(trace.audit.max_audit_kcl_defect > cfg.wake_i_tol);
        assert!(trace.audit.max_accepted_kcl_defect <= cfg.wake_i_tol);
        let wave = &trace.columns[0];
        assert_eq!(wave[..replay.start], loose.columns[0][..replay.start]);
        assert!(wave[replay.clone()].iter().all(|s| s.active.len() == rows));
        let accepted = drain_defects(rows, &steps, wave);
        assert!(accepted.iter().all(|&d| d <= cfg.wake_i_tol));
        assert!(accepted[replay].iter().all(|&d| d < 2e-12));
    }
    assert_eq!(immediate.audit.rollback_steps, 1);
    assert_eq!(batched.audit.rollback_steps, 2);
    assert_eq!(batched.audit.wake_events, rows);
    assert_eq!(batched.audit.template_convolutions, 2 * 4);
    assert!((batched.audit.max_accepted_kcl_defect - defects[3]).abs() < 1e-12);
    Ok(())
}

#[test]
fn cutoff_loss_alone_rejects_a_frozen_step() -> Result<()> {
    // With no MOS capacitances, drawing 11.1 mA for 1 ps from 10 fF
    // takes BL just below -Vth. The grounded WL now turns on the pass gate.
    let mut latch = cell();
    for m in &mut latch.mos {
        *m = Mos1::level1(m.kind, m.terminals);
        m.vth = 0.1;
    }
    let fx = DormancyArrayFx::new(1., 1e-14, latch.mos[0].clone(), vec![vec![(latch, false)]])?;
    let steps = [0., 11.1e-3, -11.1e-3].map(|current| ArrayStep {
        dt: 1e-12,
        precharge_n: 1.,
        ..drain(current)
    });
    let cfg = DormancyConfig {
        v_bl_wake: 2.,
        i_dormant_tol: 1e-6,
        wake_i_tol: 1e-6,
        ..DormancyConfig::default()
    };
    let trace = fx.run(&steps, cfg, 1)?;
    let wave = &trace.columns[0];
    assert!(wave[0].active.is_empty());
    assert!(wave[1].bitlines[0] < -0.1);
    assert_eq!(wave[1].active.len(), 1);
    assert_eq!(trace.audit.rollback_steps, 1);
    assert!(trace.audit.max_audit_kcl_defect < cfg.wake_i_tol);
    Ok(())
}

#[test]
fn periodic_audit_retries_inside_radius() -> Result<()> {
    let steps = [drain(60e-6), drain(640e-6), drain(0.)];
    let cfg = DormancyConfig {
        audit_interval: 2,
        wake_i_tol: 1e-10,
        ..config()
    };
    let trace = engine(16, 1)?.run(&steps, cfg, 1)?;
    let wave = &trace.columns[0];
    assert!(wave[..2].iter().all(|s| s.active.len() == 16));
    assert!(wave
        .iter()
        .all(|s| (s.bitlines[0] - DD).abs() < cfg.v_bl_wake));
    assert!(trace.audit.max_audit_kcl_defect > cfg.wake_i_tol);
    assert!(trace.audit.max_accepted_kcl_defect <= cfg.wake_i_tol);
    assert!(trace.audit.rollback_steps >= 1);
    Ok(())
}

#[test]
fn invalid_inputs_and_uncertified_steps_return_no_trace() -> Result<()> {
    let fx = engine(8, 2)?;
    let steps = reads(&[0]);
    for cfg in [
        DormancyConfig {
            wake_i_tol: f64::NAN,
            ..config()
        },
        DormancyConfig {
            audit_interval: 0,
            ..config()
        },
        DormancyConfig {
            v_bl_wake: f64::INFINITY,
            ..config()
        },
    ] {
        assert!(fx.run(&steps, cfg, 1).is_err());
    }
    assert!(fx.run(&steps, config(), 0).is_err());
    assert!(fx.run(&[drain(f64::NAN)], config(), 1).is_err());
    let mut bad = drain(0.);
    bad.wordlines.insert(5, f64::NAN);
    assert!(fx.run(&[bad], config(), 1).is_err());
    assert!(fx.run(&reads(&[8]), config(), 1).is_err());
    let mut bad = cell();
    bad.mos[2].cgso = f64::NAN;
    assert!(
        DormancyArrayFx::new(DD, 1e-14, cell().mos[0].clone(), vec![vec![(bad, true)]]).is_err()
    );
    let active = &steps[15..16];
    let cfg = DormancyConfig {
        max_newton: 1,
        ..config()
    };
    let err = fx.run(active, cfg, 2).unwrap_err();
    assert!(err.to_string().contains("did not converge"), "{err}");
    let cfg = DormancyConfig {
        wake_i_tol: 1e-30,
        ..config()
    };
    let err = fx.run(active, cfg, 2).unwrap_err();
    assert!(err.to_string().contains("KCL"), "{err}");
    Ok(())
}

#[test]
fn template_multiplicity_and_residual_gate() -> Result<()> {
    let mut permuted = cell();
    permuted.mos[2].tnom = Some(27.); // Explicit default is the same operating point.
    permuted.mos.rotate_left(2);
    let mut reversed = cell();
    reversed.mos[2].terminals.swap(0, 2);
    let mut different = cell();
    different.mos[2].cj = different.mos[2].cj.next_up();
    let mut hotter = cell();
    hotter.mos[2].tnom = Some(28.);
    let mut column = vec![(cell(), false); 59];
    column.extend([
        (permuted, false),
        (cell(), true),
        (reversed, false),
        (different, false),
        (hotter, false),
    ]);
    let fx = DormancyArrayFx::new(
        DD,
        wire_cap(64),
        mos(Pmos, [BL, WL, VDD, VDD], 6.),
        vec![column],
    )?;
    let steps = [drain(0.), drain(0.)];
    let quiet = fx.run(&steps, config(), 1)?;
    assert_eq!(quiet.audit.dormant_fraction, 1.);
    assert_eq!(quiet.audit.template_convolutions, 5 * steps.len());
    // The IC leakage exceeds this limit even at zero wordline motion.
    let cfg = DormancyConfig {
        i_dormant_tol: 1e-14,
        ..config()
    };
    let exact = fx.run(&steps, cfg, 1)?;
    assert_eq!(exact.columns[0][0].active.len(), 64);
    for (a, b) in quiet.columns[0].iter().zip(&exact.columns[0]) {
        assert!(a
            .bitlines
            .iter()
            .zip(b.bitlines)
            .all(|(x, y)| (x - y).abs() < 1e-9));
    }
    Ok(())
}
