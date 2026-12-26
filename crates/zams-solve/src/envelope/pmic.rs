use super::{fixed_clock::run_observed, Envelope, EnvelopeError, FixedClock};
use crate::{DenseStep, Node, Simulator};
use EnvelopeError::{
    IncompleteFinalCycle, InvalidClock, InvalidTolerance, MissingCycle, NodeOutOfRange, NonFinite,
};

/// Positive rail and inclusive limits. Times are in seconds.
#[derive(Clone, Copy, Debug)]
pub struct PmicSignoffSpec {
    pub v_nominal: f64,
    /// Absolute simulator time. Require a pre-step phase and two post-step strobes.
    pub t_step: f64,
    pub settle_band_v: f64,
    pub max_droop_v: f64,
    pub max_overshoot_v: f64,
    pub max_ripple_pp_v: f64,
    pub max_settle_s: f64,
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct PmicLoadStepReport {
    pub dc_v: f64,
    pub ripple_pp_v: f64,
    pub droop_v: f64,
    pub overshoot_v: f64,
    /// Elapsed seconds from the load edge to the first permanently in-band strobe.
    pub t_settle: Option<f64>,
    pub settled: bool,
    pub droop_pass: bool,
    pub overshoot_pass: bool,
    pub ripple_pass: bool,
    pub settle_pass: bool,
    pub passed: bool,
}

#[derive(Default)]
struct FinalCycleIntegral {
    area: f64,
    duration: f64,
    prev_end: f64,
}

impl FinalCycleIntegral {
    fn observe(&mut self, d: &DenseStep, out: Node) {
        // A Newton replay rewinds the clock. Discard the whole previous trial.
        if d.start < self.prev_end {
            *self = Self::default();
        }
        let dt = d.end - d.start;
        let q = d.polynomial(out);
        self.area += dt * (q.c + q.b / 2. + q.a / 3.);
        self.duration += dt;
        self.prev_end = d.end;
    }

    fn mean(&self, start: f64, end: f64) -> Result<f64, EnvelopeError> {
        if self.duration <= 0. || self.duration != end - start || self.prev_end != end {
            return Err(IncompleteFinalCycle);
        }
        Ok(self.area / self.duration)
    }
}

/// Follow the clock once, integrating the dense output over the final complete
/// cycle for DC and using that cycle's sampled range for switching ripple.
/// Peaks include stages and endpoints from the right limit of the load edge.
/// Settling uses clock phases. Every cycle from the one containing the edge
/// through the final cycle must be observed. Set `max_skip_cycles` to 1 to
/// guarantee coverage.
pub fn certify_pmic_load_step(
    sim: &Simulator,
    clock: FixedClock,
    out: Node,
    spec: PmicSignoffSpec,
) -> Result<PmicLoadStepReport, EnvelopeError> {
    let invalid = |v: f64| !v.is_finite() || v <= 0.;
    if invalid(spec.v_nominal)
        || invalid(spec.settle_band_v)
        || invalid(spec.max_settle_s)
        || invalid(spec.max_droop_v)
        || invalid(spec.max_overshoot_v)
        || invalid(spec.max_ripple_pp_v)
    {
        return Err(InvalidTolerance);
    }
    let time = |k: usize| (k as f64).mul_add(clock.period, sim.time);
    let at = spec.t_step;
    if clock.cycles < 3 || invalid(at) || at <= sim.time || at > time(clock.cycles - 2) {
        return Err(InvalidClock);
    }
    let Node(i) = out;
    sim.x.get(i).ok_or(NodeOutOfRange(i))?;
    let mut integral = FinalCycleIntegral::default();
    let mut edge = (spec.v_nominal, spec.v_nominal);
    let env = run_observed(sim, clock, |k, d, right| {
        if k + 1 == clock.cycles {
            integral.observe(d, out);
        } else if time(k) < at && at < time(k + 1) && d.end >= at {
            if d.start < at {
                edge = (spec.v_nominal, spec.v_nominal);
            }
            let mut include = |v: f64| {
                edge.0 = edge.0.min(v);
                edge.1 = edge.1.max(v);
            };
            include(right[i]);
            if d.start >= at {
                include(d.first[i]);
            } else if d.end == at || sim.circuit.next_break(d.start).is_some_and(|t| t <= at) {
                // A source jump at the edge can land on a slightly later
                // clock stop. Only the outgoing state is post-step here.
                return;
            }
            if d.time_at(d.middle) >= at {
                include(d.stage[i]);
            }
            // The incoming limit of a later jump is itself post-step.
            include(d.last[i]);
        }
    })?;
    let dc = integral.mean(time(clock.cycles - 1), time(clock.cycles))?;
    spec.report(&env, out, clock, sim.time, dc, edge)
}

impl PmicSignoffSpec {
    fn report(
        self,
        env: &Envelope,
        Node(i): Node,
        clock: FixedClock,
        start: f64,
        dc_v: f64,
        (mut low, mut high): (f64, f64),
    ) -> Result<PmicLoadStepReport, EnvelopeError> {
        let mut previous = f64::NEG_INFINITY;
        let mut next = 0;
        let mut t_settle = None;
        let mut post = 0;
        for s in &env.strobes {
            let time = (s.cycle as f64).mul_add(clock.period, start);
            if s.cycle >= clock.cycles || !time.is_finite() || time <= previous {
                return Err(InvalidClock);
            }
            // A gap ending exactly at the edge is entirely pre-step. Any
            // later gap loses at least the cycle immediately before this one.
            if s.cycle > next && time > self.t_step {
                return Err(MissingCycle(s.cycle - 1));
            }
            next = s.cycle + 1;
            previous = time;
            let &(lo, hi) = s.range.get(i).ok_or(NodeOutOfRange(i))?;
            let &v = s.state.get(i).ok_or(NodeOutOfRange(i))?;
            let &end = s.next.get(i).ok_or(NodeOutOfRange(i))?;
            let valid = [lo, hi, v, end].into_iter().all(f64::is_finite);
            if !valid || lo > v.min(end) || hi < v.max(end) {
                return Err(NonFinite);
            }
            if time >= self.t_step {
                post += 1;
                low = low.min(lo);
                high = high.max(hi);
                if (v - self.v_nominal).abs() > self.settle_band_v {
                    t_settle = None;
                } else {
                    t_settle.get_or_insert(time - self.t_step);
                }
            }
        }
        if next != clock.cycles {
            return Err(MissingCycle(clock.cycles - 1));
        }
        if env.strobes.len() < 3 || post < 2 {
            return Err(InvalidClock);
        }
        let last = env.strobes.last().ok_or(InvalidClock)?;
        let droop_v = self.v_nominal - low;
        let overshoot_v = high - self.v_nominal;
        let ripple_pp_v = last.range[i].1 - last.range[i].0;
        let values = [dc_v, droop_v, overshoot_v, ripple_pp_v];
        if !values.into_iter().all(f64::is_finite) {
            return Err(NonFinite);
        }
        let droop_pass = droop_v <= self.max_droop_v;
        let overshoot_pass = overshoot_v <= self.max_overshoot_v;
        let ripple_pass = ripple_pp_v <= self.max_ripple_pp_v;
        let settle_pass = t_settle.is_some_and(|t| t <= self.max_settle_s);
        Ok(PmicLoadStepReport {
            dc_v,
            ripple_pp_v,
            droop_v,
            overshoot_v,
            t_settle,
            settled: t_settle.is_some(),
            droop_pass,
            overshoot_pass,
            ripple_pass,
            settle_pass,
            passed: droop_pass && overshoot_pass && ripple_pass && settle_pass,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{envelope::run_fixed_clock, parse_netlist, Config};
    use PmicSignoffSpec as Spec;

    const T: f64 = 1e-6;
    const N: usize = 160;
    const S: Spec = Spec {
        v_nominal: 1.33,
        t_step: 64.375e-6,
        settle_band_v: 0.035,
        max_droop_v: 0.3,
        max_overshoot_v: 0.3,
        max_ripple_pp_v: 0.1,
        max_settle_s: 40. * T,
    };

    fn buck(workers: usize) -> (Simulator, Node) {
        let deck = ".model n nmos level=1 vto=0.65 kp=200u
.model p pmos level=1 vto=-0.65 kp=200u
Vin in 0 3.3
Vg g 0 pulse(3.3 0 125n 31.25n 31.25n 468.75n 1u)
Mp sw g in in p w=20m l=1u
Mn sw g 0 0 n w=20m l=1u
L1 sw l 1u
Rw l out 65m
C1 out 0 4.7u
Rload out 0 1
Iload out 0 pwl(0 0 64.375u 0 64.39u 0.5)";
        let c = parse_netlist(deck).unwrap();
        let out = c.node("out").unwrap();
        let cfg = Config {
            osdi_workers: workers,
            initial_step: T / 64.,
            max_step: T / 64.,
            adaptive: false,
            ..Config::default()
        };
        (Simulator::new(c, cfg, vec![], true).unwrap(), out)
    }

    #[test]
    fn buck_vs_full_waveform() {
        let (mut sim, out) = buck(1);
        let mut clock = FixedClock::new(T, N);
        clock.max_skip_cycles = 1;
        let env = run_fixed_clock(&sim, clock).unwrap();
        let r = certify_pmic_load_step(&sim, clock, out, S).unwrap();
        let (mut samples, mut phases) = (vec![], vec![]);
        let (mut dc, mut tail) = (0., 0);
        for (k, strobe) in env.strobes[..N].iter().enumerate() {
            assert_eq!(sim.voltage(out), strobe.state[out.0]);
            if sim.time >= S.t_step {
                phases.push((sim.time, (sim.voltage(out) - S.v_nominal).abs()));
            }
            tail = samples.len();
            dc = 0.;
            let stop = (k + 1) as f64 * T;
            while sim.time < stop {
                let (d, _) = sim.step(stop).unwrap();
                for u in [0., d.middle, 1.] {
                    if d.time_at(u) >= S.t_step {
                        samples.push(d.node_at(out, u));
                    }
                }
                if sim.time >= S.t_step {
                    samples.push(sim.voltage(out));
                }
                let y = |u| d.node_at(out, u);
                dc += (d.end - d.start) * (y(0.) + 4. * y(0.5) + y(1.)) / (6. * T);
            }
        }
        let lo = |x: &[f64]| x.iter().copied().fold(f64::INFINITY, f64::min);
        let hi = |x: &[f64]| x.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        let j = phases.iter().rposition(|p| p.1 > S.settle_band_v).unwrap() + 1;
        assert!(phases[0].1 <= S.settle_band_v && j > 1);
        assert!(r.passed && r.droop_v > 0. && r.overshoot_v > 0. && r.ripple_pp_v > 0.);
        assert!((r.dc_v - dc).abs() < 1e-12);
        assert!((r.droop_v - (S.v_nominal - lo(&samples))).abs() < 1e-12);
        assert!((r.overshoot_v - (hi(&samples) - S.v_nominal)).abs() < 1e-12);
        assert!((r.ripple_pp_v - (hi(&samples[tail..]) - lo(&samples[tail..]))).abs() < 1e-12);
        assert!((r.t_settle.unwrap() - (phases[j].0 - S.t_step)).abs() < 1e-12);
    }

    #[test]
    fn full_observation_is_bit_exact_and_limits_bind() {
        let mut clock = FixedClock::new(T, N);
        clock.max_skip_cycles = 1;
        let run = |n, spec| {
            let (sim, out) = buck(n);
            certify_pmic_load_step(&sim, clock, out, spec).unwrap()
        };
        let bits = |r: PmicLoadStepReport| {
            let volts = [r.dc_v, r.droop_v, r.overshoot_v, r.ripple_pp_v];
            (volts.map(f64::to_bits), r.t_settle.map(f64::to_bits))
        };
        let a = run(1, S);
        assert!(a.passed);
        for n in [4, 8] {
            let b = run(n, S);
            assert_eq!(a, b);
            assert_eq!(bits(a), bits(b));
        }
        let mut bad = S;
        bad.settle_band_v = 1e-10;
        let r = run(1, bad);
        assert!(!r.passed && !r.settled && !r.settle_pass && r.t_settle.is_none());
        for field in &FIELDS[..4] {
            let mut s = S;
            *field(&mut s) = 1e-12;
            assert!(!run(1, s).passed);
        }
    }

    const FIELDS: [fn(&mut Spec) -> &mut f64; 7] = [
        |s| &mut s.max_droop_v,
        |s| &mut s.max_overshoot_v,
        |s| &mut s.max_ripple_pp_v,
        |s| &mut s.max_settle_s,
        |s| &mut s.t_step,
        |s| &mut s.v_nominal,
        |s| &mut s.settle_band_v,
    ];

    #[test]
    fn rejects_skipped_cycles_after_the_load_step() {
        let (sim, out) = buck(1);
        let clock = FixedClock::new(T, N);
        let env = run_fixed_clock(&sim, clock).unwrap();
        assert!(env
            .strobes
            .windows(2)
            .any(|pair| pair[0].cycle >= 64 && pair[1].cycle > pair[0].cycle + 1));
        assert!(matches!(
            certify_pmic_load_step(&sim, clock, out, S),
            Err(MissingCycle(k)) if k > 64
        ));
    }

    #[test]
    fn load_edge_excludes_the_incoming_limit_even_on_a_straddling_step() {
        let c = parse_netlist("V1 out 0 pwl(0 3 1.5u 3 1.5u 1)\nR1 out 0 1").unwrap();
        let out = c.node("out").unwrap();
        let cfg = Config {
            initial_step: 2. * T,
            max_step: 2. * T,
            adaptive: false,
            ..Config::default()
        };
        let mut sim = Simulator::new(c, cfg, vec![], true).unwrap();
        let spec = Spec {
            v_nominal: 1.,
            t_step: 1.5e-6,
            ..S
        };
        let stop = spec.t_step.next_up();
        for period in [T, spec.t_step, stop] {
            let r = certify_pmic_load_step(&sim, FixedClock::new(period, 4), out, spec).unwrap();
            assert_eq!((r.droop_v, r.overshoot_v), (0., 0.));
            assert!(r.passed);
        }
        // Move the observation edge past the stage but before the jump.
        // The incoming 3 V now belongs in the measured window.
        let earlier = Spec {
            t_step: 1.4e-6,
            ..spec
        };
        let r = certify_pmic_load_step(&sim, FixedClock::new(T, 4), out, earlier).unwrap();
        assert_eq!(r.overshoot_v, 2.);
        assert!(!r.overshoot_pass);

        // The source jump coalesces with the clock stop one ULP later.
        let (d, _) = sim.step(stop).unwrap();
        assert!(d.start < spec.t_step && spec.t_step < d.end);
        assert_eq!(d.last[out.0], 3.);
        assert_eq!(sim.voltage(out), 1.);
    }

    #[test]
    fn final_cycle_dc_requires_a_complete_replay() {
        let step = |start, end, v| DenseStep {
            start,
            end,
            middle: 0.5,
            first: [v].into(),
            stage: vec![v],
            last: [v].into(),
            method: crate::Method::BackwardEuler,
        };
        let mut dc = FinalCycleIntegral::default();
        assert!(matches!(dc.mean(1., 2.), Err(IncompleteFinalCycle)));
        dc.observe(&step(1., 1.5, 9.), Node(0));
        assert!(matches!(dc.mean(1., 2.), Err(IncompleteFinalCycle)));
        dc.observe(&step(1.75, 2., 9.), Node(0));
        assert!(matches!(dc.mean(1., 2.), Err(IncompleteFinalCycle)));

        // A rewind discards the old area even at a different start time.
        let start = 1_f64.next_up();
        dc.observe(&step(start, 1.5, 2.), Node(0));
        dc.observe(&step(1.5, 2., 2.), Node(0));
        assert_eq!(dc.mean(start, 2.).unwrap(), 2.);
        dc.observe(&step(1., 2., 0.), Node(0));
        assert_eq!(dc.mean(1., 2.).unwrap(), 0.);
    }

    #[test]
    fn rejects_bad_specs_and_records() {
        let (sim, out) = buck(1);
        let mut clock = FixedClock::new(T, N);
        clock.max_skip_cycles = 1;
        let check = |s| certify_pmic_load_step(&sim, clock, out, s);
        for x in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            for field in FIELDS {
                let mut s = S;
                *field(&mut s) = x;
                assert!(check(s).is_err());
            }
        }
        assert!(check(Spec { t_step: 1., ..S }).is_err());
        let invalid = Node(sim.x.len());
        assert!(matches!(
            certify_pmic_load_step(&sim, clock, invalid, S),
            Err(NodeOutOfRange(i)) if i == invalid.0
        ));
        let report = |e: &Envelope| S.report(e, out, clock, 0., 1.33, (1.33, 1.33));
        let mut env = run_fixed_clock(&sim, clock).unwrap();
        assert!(report(&env).is_ok());
        for k in [63, 64, 65, N - 2, N - 1] {
            let removed = env.strobes.remove(k);
            if k < 64 {
                assert!(report(&env).is_ok());
            } else {
                assert!(matches!(report(&env), Err(MissingCycle(i)) if i == k));
            }
            env.strobes.insert(k, removed);
        }
        let k = env.strobes[1].cycle;
        for cycle in [0, env.strobes[2].cycle + 1] {
            env.strobes[1].cycle = cycle;
            assert!(report(&env).is_err());
        }
        env.strobes[1].cycle = k;
        for x in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            env.strobes[0].range[out.0].0 = x;
            assert!(report(&env).is_err());
        }
        env.strobes.truncate(1);
        assert!(report(&env).is_err());
        assert!(report(&Envelope::default()).is_err());
    }
}
