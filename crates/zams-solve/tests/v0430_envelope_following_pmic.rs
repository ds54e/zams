use std::time::Instant;
use zams_solve::{
    envelope::{run_fixed_clock, Envelope, EnvelopeError, FixedClock, StepKind},
    CircuitBuilder, Config, Mos1, MosType, Node, PulseWaveform, Simulator, Source, Switch, GROUND,
};

const T: f64 = 1. / 1_048_576.;
const N: usize = 2000;
const EDGE: usize = 1000;

fn pwm(lo: f64, hi: f64, delay: f64, width: f64) -> Source {
    Source::Pulse(PulseWaveform {
        lo,
        hi,
        delay: T * delay,
        rise: T / 32.,
        fall: T / 32.,
        width: T * width,
        period: T,
    })
}

fn simulator(b: CircuitBuilder, workers: usize) -> Simulator {
    let h = T / 64.;
    Simulator::new(
        b.build().unwrap(),
        Config {
            osdi_workers: workers,
            initial_step: h,
            max_step: h,
            adaptive: false,
            atol: 1e-11,
            rtol: 1e-8,
            ..Config::default()
        },
        vec![],
        true,
    )
    .unwrap()
}

// Synchronous 3.3 V buck, complementary level-one FETs and winding loss.
fn buck(workers: usize) -> (Simulator, Node) {
    let mut b = CircuitBuilder::new();
    let [vin, gate, sw, l, out] = ["vin", "gate", "sw", "l", "out"].map(|s| b.node(s));
    b.voltage(vin, GROUND, Source::Dc(3.3));
    b.voltage(gate, GROUND, pwm(3.3, 0., 0.125, 0.4375));
    for (kind, rail) in [(MosType::Pmos, vin), (MosType::Nmos, GROUND)] {
        let mut m = Mos1::level1(kind, [sw, gate, rail, rail]);
        m.vth = 0.65;
        m.kp = 200e-6;
        m.w = 20e-3;
        m.l = 1e-6;
        b.mos1(m);
    }
    b.inductor(sw, l, 1e-6);
    b.resistor(l, out, 0.065);
    b.capacitor(out, GROUND, 4.7e-6);
    b.resistor(out, GROUND, 1.);
    let at = (EDGE as f64 + 0.375) * T;
    b.current(
        out,
        GROUND,
        Source::Pwl(vec![(0., 0.), (at, 0.), (at + T / 512., 0.5)]),
    );
    (simulator(b, workers), out)
}

// Two non-overlapping phases charge the flying cap then stack it on Vin.
fn pump(workers: usize) -> (Simulator, Node) {
    let mut b = CircuitBuilder::new();
    let [vin, phi1, phi2, top, bottom, out] =
        ["vin", "phi1", "phi2", "top", "bottom", "out"].map(|s| b.node(s));
    b.voltage(vin, GROUND, Source::Dc(3.3));
    b.voltage(phi1, GROUND, pwm(1., 0., 0.1875, 0.53125));
    b.voltage(phi2, GROUND, pwm(0., 1., 0.25, 0.40625));
    for (p, n, phase) in [
        (top, vin, phi1),
        (bottom, GROUND, phi1),
        (top, out, phi2),
        (bottom, vin, phi2),
    ] {
        b.switch(Switch {
            p,
            n,
            control: Some((phase, GROUND)),
            ron: 1.5,
            roff: 1e7,
            threshold: 0.5,
            hysteresis: 0.,
            on: phase == phi1,
        });
    }
    b.capacitor(top, bottom, 22e-9);
    b.capacitor(out, GROUND, 4.7e-6);
    b.resistor(out, GROUND, 330.);
    (simulator(b, workers), out)
}

fn reference(sim: &mut Simulator, out: Node, cycles: usize) -> Reference {
    let mut v = vec![sim.voltage(out)];
    let mut ripple = vec![];
    for k in 1..=cycles {
        let stop = k as f64 * T;
        let mut low = sim.voltage(out);
        let mut high = low;
        while sim.time < stop {
            let (step, _) = sim.step(stop).unwrap();
            for x in [
                step.first[out.0],
                step.stage[out.0],
                step.last[out.0],
                sim.voltage(out),
            ] {
                assert!(x.is_finite());
                low = low.min(x);
                high = high.max(x);
            }
            sim.recycle_step(step);
        }
        v.push(sim.voltage(out));
        ripple.push((low, high));
    }
    Reference {
        voltage: v,
        range: ripple,
    }
}

fn plan() -> FixedClock {
    FixedClock {
        // 2 mV / 2 mA absolute floor plus 0.2% of each state.
        atol: 2e-3,
        rtol: 2e-3,
        ..FixedClock::new(T, N)
    }
}

struct Reference {
    voltage: Vec<f64>,
    range: Vec<(f64, f64)>,
}

fn check_steps(trace: &Envelope, cfg: FixedClock) {
    assert_eq!(trace.strobes[0].cycle, 0);
    assert_eq!(trace.strobes.last().unwrap().cycle, cfg.cycles - 1);
    let mut implicit = 0;
    for pair in trace.strobes.windows(2) {
        let (a, b) = (&pair[0], &pair[1]);
        let m = b.cycle - a.cycle;
        assert!(b.scaled_lte <= 1.);
        if b.kind == StepKind::Exact {
            assert_eq!(m, 1);
            assert_eq!(a.next, b.state);
            continue;
        }
        implicit += 1;
        assert!((5..=cfg.max_skip_cycles).contains(&m));
        if a.kind == StepKind::Exact {
            assert_eq!(b.kind, StepKind::BackwardEuler);
        }
        for i in 0..a.state.len() {
            let start_slope = a.next[i] - a.state[i];
            let end_slope = b.next[i] - b.state[i];
            let increment = if b.kind == StepKind::BackwardEuler {
                m as f64 * end_slope
            } else {
                // Sum the m outgoing cycles independently of the endpoint weights.
                let change = (end_slope - start_slope) / m as f64;
                (0..m).map(|j| start_slope + j as f64 * change).sum()
            };
            let residual = b.state[i] - a.state[i] - increment;
            let scale = cfg.atol + cfg.rtol * a.state[i].abs().max(b.state[i].abs());
            assert!(
                residual.abs() < 0.005 * scale,
                "cycle {} row {i} residual {residual:e}",
                b.cycle
            );
        }
    }
    assert!(implicit > 0);
}

fn range_error(trace: &Envelope, reference: &Reference, out: Node) -> (f64, f64) {
    let mut voltage: f64 = 0.;
    let mut ripple: f64 = 0.;
    for (cycle, &v) in reference.voltage.iter().enumerate() {
        let y = trace.sample(cycle, out).unwrap();
        // Compare even the unsampled clock boundaries. Both starts are identical.
        let error = (y - v).abs() / v.abs().max(1e-12);
        assert!(error.is_finite());
        voltage = voltage.max(error);
    }
    for (cycle, &(lo, hi)) in reference.range.iter().enumerate() {
        let pp = trace.ripple(cycle, out).unwrap();
        // The denominator is the ripple itself, including on the settled rail.
        let error = (pp / (hi - lo) - 1.).abs();
        assert!(error.is_finite());
        ripple = ripple.max(error);
    }
    (voltage, ripple)
}

fn benchmark(factory: fn(usize) -> (Simulator, Node)) -> (Envelope, Reference, Node) {
    let cfg = plan();
    let (mut sim, out) = factory(1);
    let initial = sim.x.clone();
    let t = Instant::now();
    let trace = run_fixed_clock(&sim, cfg).unwrap();
    let mut fast = [t.elapsed(); 3];
    assert_eq!(sim.time, 0.);
    assert_eq!(sim.x, initial);
    let t = Instant::now();
    let full = reference(&mut sim, out, N);
    let mut base = [t.elapsed(); 3];
    // Median of three independent runs, excluding circuit construction.
    for i in 1..3 {
        let (mut fresh, _) = factory(1);
        let t = Instant::now();
        let other = run_fixed_clock(&fresh, cfg).unwrap();
        fast[i] = t.elapsed();
        assert_eq!(trace.cycle_maps, other.cycle_maps);
        let t = Instant::now();
        let _full = reference(&mut fresh, out, N);
        base[i] = t.elapsed();
    }
    base.sort();
    fast.sort();
    let speedup = base[1].as_secs_f64() / fast[1].as_secs_f64();
    let (voltage, ripple) = range_error(&trace, &full, out);
    eprintln!(
        "{N} cycles, {} maps, {} rejects, full {:?}, envelope {:?}, {speedup:.2}x, peak voltage error {:.4}%, peak ripple error {:.4}%",
        trace.cycle_maps,trace.rejected,base[1],fast[1],voltage*100.,ripple*100.,
    );
    check_steps(&trace, cfg);
    assert!(voltage < 0.01 && ripple < 0.01);
    // Count every cycle map, including rejected trials, even on shared CI hosts.
    assert!(
        trace.cycle_maps * 10 <= N,
        "{} maps over {N} cycles",
        trace.cycle_maps
    );
    if !cfg!(debug_assertions) && std::env::var_os("CI").is_none() {
        assert!(speedup >= 10., "{speedup:.2}x over {N} cycles");
    }
    (trace, full, out)
}

#[test]
fn buck_startup_and_load_step() {
    let (trace, full, out) = benchmark(buck);
    let edge = trace.strobes.partition_point(|s| s.cycle < EDGE);
    assert!(trace.strobes[..edge]
        .windows(2)
        .any(|s| s[1].cycle - s[0].cycle >= 100));
    // The step falls inside the cycle. Check both excursions at full resolution.
    let transient = &trace.strobes[edge..edge + 20];
    for (j, p) in transient.iter().enumerate() {
        assert_eq!((p.cycle, p.kind), (EDGE + j, StepKind::Exact));
    }
    let extrema = |points: &[(f64, f64)], settled: f64| {
        let min = points[..8]
            .iter()
            .map(|p| p.0)
            .fold(f64::INFINITY, f64::min);
        let max = points[8..]
            .iter()
            .map(|p| p.1)
            .fold(f64::NEG_INFINITY, f64::max);
        [settled - min, max - settled]
    };
    let observed: Vec<_> = transient.iter().map(|s| s.range[out.0]).collect();
    let actual = extrema(&observed, trace.sample(N, out).unwrap());
    let expected = extrema(&full.range[EDGE..EDGE + 20], full.voltage[N]);
    for (a, e) in actual.into_iter().zip(expected) {
        assert!(
            e > 0.02 && (a / e - 1.).abs() < 0.01,
            "excursion {a} V vs {e} V"
        );
    }
    let resumed: Vec<_> = trace.strobes[edge..]
        .windows(2)
        .filter(|s| s[1].kind != StepKind::Exact)
        .map(|s| (s[1].kind, s[1].cycle - s[0].cycle))
        .collect();
    assert_eq!(resumed[0], (StepKind::BackwardEuler, 5));
    assert!(resumed.iter().any(|&(_, m)| m >= 100));
}

#[test]
fn charge_pump_startup() {
    let (trace, full, out) = benchmark(pump);
    assert!(full.voltage[0] < 0.01 && full.voltage[N] > 5.5);
    // Exercise second order during the rising envelope.
    assert!(trace
        .strobes
        .iter()
        .any(|s| s.kind == StepKind::Trapezoidal && s.state[out.0] < 0.9 * full.voltage[N]));
}

#[test]
fn rejects_bad_controls_and_bad_states() {
    let (mut sim, _) = buck(1);
    let cfg = FixedClock::new(T, 10);
    for period in [0., -T, f64::NAN, f64::INFINITY, f64::MAX] {
        assert!(matches!(
            run_fixed_clock(&sim, FixedClock { period, ..cfg }),
            Err(EnvelopeError::InvalidClock)
        ));
    }
    for (atol, rtol) in [
        (0., 1e-4),
        (-1., 0.),
        (1e-5, -1.),
        (f64::NAN, 1e-3),
        (1e-5, f64::NAN),
        (1., f64::INFINITY),
    ] {
        assert!(matches!(
            run_fixed_clock(&sim, FixedClock { atol, rtol, ..cfg }),
            Err(EnvelopeError::InvalidTolerance)
        ));
    }
    std::sync::Arc::make_mut(&mut sim.x)[0] = f64::NAN;
    assert!(matches!(
        run_fixed_clock(&sim, cfg),
        Err(EnvelopeError::NonFinite)
    ));
}

#[test]
fn rejects_delayed_history() {
    let mut b = CircuitBuilder::new();
    let tap = b.delay_tap(T / 2.).unwrap();
    b.current(GROUND, tap.a, pwm(0., 1., 0.125, 0.5));
    let sim = simulator(b, 1);
    assert!(sim.circuit.has_delay_history());
    assert!(matches!(
        run_fixed_clock(&sim, plan()),
        Err(EnvelopeError::UnsupportedHistory)
    ));
}

#[test]
fn nonconvergent_seed_replays_from_the_last_exact_cycle() {
    use zams_solve::{DeviceEval, EvalFlags, EvalPoint, LocalStamp};

    // At 10 mV per cycle the first five-cycle extrapolation reaches 75 mV.
    // The clamp settles at 60 mV and cannot converge beyond 70 mV.
    struct Clamp([Node; 1]);
    impl DeviceEval for Clamp {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.f[0] = (p.x[0] - 0.05).max(0.);
            s.jf[0] = f64::from(p.x[0] > 0.05);
            EvalFlags {
                limited: p.x[0] > 0.07,
                ..EvalFlags::default()
            }
        }
    }
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    b.current(GROUND, x, Source::Pwl(vec![(0., 0.), (T, 0.01)]));
    b.resistor(x, GROUND, 1e9);
    b.capacitor(x, GROUND, T);
    b.device(Box::new(Clamp([x])));
    let mut sim = simulator(b, 1);
    sim.advance(T).unwrap();
    let trace = run_fixed_clock(&sim, FixedClock::new(T, 8)).unwrap();
    assert_eq!(trace.rejected, 1);
    assert_eq!(trace.cycle_maps, 9);
    assert_eq!(trace.strobes.len(), 8);
    for s in &trace.strobes {
        assert_eq!(s.kind, StepKind::Exact);
        assert_eq!(s.state, sim.x);
        sim.advance((s.cycle + 2) as f64 * T).unwrap();
        assert_eq!(s.next, sim.x);
    }
}

#[test]
fn nonconvergent_cycle_returns_the_transient_failure() {
    use zams_solve::{DeviceEval, EvalFlags, EvalPoint, LocalStamp};
    // After a quiet prefix the current ramp makes V^2 + V + I = 0 insoluble.
    struct Square([Node; 1]);
    impl DeviceEval for Square {
        fn nodes(&self) -> &[Node] {
            &self.0
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            s.f[0] = p.x[0] * p.x[0];
            s.jf[0] = 2. * p.x[0];
            EvalFlags::default()
        }
    }
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    b.resistor(x, GROUND, 1.);
    b.device(Box::new(Square([x])));
    b.current(
        x,
        GROUND,
        Source::Pwl(vec![(0., 0.), (90. * T, 0.), (91. * T, 1.)]),
    );
    let sim = simulator(b, 1);
    assert!(matches!(
        run_fixed_clock(&sim, FixedClock::new(T, 100)),
        Err(EnvelopeError::Transient(_))
    ));
    assert_eq!(sim.time, 0.);
}

fn same_trace(a: &Envelope, b: &Envelope) {
    assert_eq!(a.cycle_maps, b.cycle_maps);
    assert_eq!(a.rejected, b.rejected);
    assert_eq!(a.strobes.len(), b.strobes.len());
    for (u, v) in a.strobes.iter().zip(&b.strobes) {
        assert_eq!(
            (u.cycle, u.kind, u.scaled_lte.to_bits()),
            (v.cycle, v.kind, v.scaled_lte.to_bits())
        );
        for (x, y) in u
            .state
            .iter()
            .chain(u.next.iter())
            .zip(v.state.iter().chain(v.next.iter()))
        {
            assert_eq!(x.to_bits(), y.to_bits());
        }
        for (&(a, b), &(c, d)) in u.range.iter().zip(&v.range) {
            assert_eq!((a.to_bits(), b.to_bits()), (c.to_bits(), d.to_bits()));
        }
    }
}

#[test]
fn identical_strobes_and_ripple_across_worker_counts() {
    for build in [buck, pump] {
        let (sim, out) = build(1);
        let serial = run_fixed_clock(&sim, plan()).unwrap();
        for n in [4, 8] {
            let other = run_fixed_clock(&build(n).0, plan()).unwrap();
            same_trace(&serial, &other);
            for k in 0..N {
                assert_eq!(
                    serial.sample(k, out).unwrap().to_bits(),
                    other.sample(k, out).unwrap().to_bits()
                );
                assert_eq!(
                    serial.ripple(k, out).unwrap().to_bits(),
                    other.ripple(k, out).unwrap().to_bits()
                );
            }
        }
    }
}

#[test]
fn below_five_replays_every_transient_sample() {
    let (mut sim, out) = pump(1);
    let mut cfg = FixedClock {
        cycles: 256,
        ..plan()
    };
    assert!(run_fixed_clock(&sim, cfg).unwrap().strobes.len() < cfg.cycles);
    cfg.max_skip_cycles = 4;
    let trace = run_fixed_clock(&sim, cfg).unwrap();
    let Reference {
        voltage: states,
        range: ranges,
    } = reference(&mut sim, out, cfg.cycles);
    assert_eq!(trace.cycle_maps, cfg.cycles);
    assert_eq!(trace.strobes.len(), cfg.cycles);
    for (k, s) in trace.strobes.iter().enumerate() {
        assert_eq!((s.cycle, s.kind), (k, StepKind::Exact));
        assert_eq!(s.range[out.0], ranges[k]);
        assert_eq!(s.state[out.0].to_bits(), states[k].to_bits());
        assert_eq!(s.next[out.0].to_bits(), states[k + 1].to_bits());
    }
}

#[test]
fn short_pulse_inside_a_skip_forces_a_real_transient() {
    let mut b = CircuitBuilder::new();
    let x = b.node("x");
    b.resistor(x, GROUND, 1.);
    b.capacitor(x, GROUND, T);
    b.current(
        GROUND,
        x,
        Source::Pulse(PulseWaveform {
            lo: 0.,
            hi: 1.,
            delay: 70.25 * T,
            rise: T / 64.,
            fall: T / 64.,
            width: T / 4.,
            period: 500. * T,
        }),
    );
    let mut sim = simulator(b, 1);
    let trace = run_fixed_clock(&sim, FixedClock::new(T, 256)).unwrap();
    let Reference { range: ranges, .. } = reference(&mut sim, x, 256);
    let pulse = trace.strobes.iter().find(|s| s.cycle == 70).unwrap();
    assert_eq!(pulse.kind, StepKind::Exact);
    assert_eq!(pulse.range[x.0], ranges[70]);
    assert!(pulse.range[x.0].1 > 0.2);
    for after in [false, true] {
        assert!(trace
            .strobes
            .iter()
            .any(|s| s.kind != StepKind::Exact && (s.cycle > 70) == after));
    }
}

#[test]
fn rejected_switch_path_restores_the_last_good_strobe() {
    // The load triggers on a capacitor voltage. There is no source knot
    // announcing the transition, and a speculative cycle changes the switch.
    let mut b = CircuitBuilder::new();
    let ramp = b.node("ramp");
    let out = b.node("out");
    b.current(GROUND, ramp, Source::Pwl(vec![(0., 0.), (T, 0.01)]));
    b.resistor(ramp, GROUND, 1e9);
    b.capacitor(ramp, GROUND, T);
    b.current(GROUND, out, Source::Dc(1e-3));
    b.resistor(out, GROUND, 1000.);
    b.switch(Switch {
        p: out,
        n: GROUND,
        control: Some((ramp, GROUND)),
        ron: 1.,
        roff: 1e8,
        threshold: 0.5,
        hysteresis: 0.,
        on: false,
    });
    let mut sim = simulator(b, 1);
    sim.advance(3. * T).unwrap();
    let trace = run_fixed_clock(&sim, FixedClock::new(T, 128)).unwrap();
    assert!(trace.rejected > 0);
    assert_eq!(sim.time, 3. * T);
    let at = trace.strobes.iter().position(|s| s.cycle == 47).unwrap();
    let edge = &trace.strobes[at];
    assert_eq!(edge.kind, StepKind::Exact);
    assert!(edge.range[out.0].0 < 0.002 && edge.range[out.0].1 > 0.99);
    assert!(trace.strobes[at + 1..]
        .iter()
        .any(|s| s.kind == StepKind::BackwardEuler));
    for k in 1..=128 {
        sim.advance((3 + k) as f64 * T).unwrap();
        assert!((trace.sample(k, out).unwrap() - sim.voltage(out)).abs() < 1e-8);
    }
}
