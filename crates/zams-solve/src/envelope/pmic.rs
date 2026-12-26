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
    /// Complementary 1.048576 MHz buck with a PWM duty ramp and ramped LDO reference.
    pub fn buck_ldo_startup() -> BuckLdoStartupSpec {
        BuckLdoStartupSpec {
            cycles: 1000,
            ramp: 12,
            up: 320,
            down: 680,
            light_a: 0.05,
            heavy_a: 0.25,
        }
    }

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

/// Timing in whole switching periods, load currents in amperes.
#[derive(Clone, Copy, Debug)]
pub struct BuckLdoStartupSpec {
    pub cycles: usize,
    pub ramp: usize,
    pub up: usize,
    pub down: usize,
    pub light_a: f64,
    pub heavy_a: f64,
}

const PERIOD: f64 = 1. / 1_048_576.;
const PASS_VT: f64 = 0.45;
const DRIFT_LIMIT: f64 = 0.005;

/// Compression counts all envelope cycle evaluations, excluding the separate reference.
#[derive(Debug, Default, PartialEq)]
pub struct BuckLdoEnvelopeReport {
    pub cycle_maps: usize,
    /// Half-open intervals of skipped switching cycles.
    pub jumps: Vec<std::ops::Range<usize>>,
    pub compression: f64,
    /// Worst relative errors by rail (buck, LDO). Columns are clock voltage,
    /// peak-to-peak ripple, overshoot, undershoot and settling time.
    pub errors: [[f64; 5]; 2],
    pub passed: bool,
}

#[derive(Clone, Copy, Default)]
struct Cycle {
    // Clock phase, low and high for each output.
    rails: [[f64; 3]; 2],
    // Mpass: false for saturation, true for triode, None near a boundary or cutoff.
    region: Option<bool>,
}

impl Cycle {
    fn resolve(sim: &mut Simulator, nodes: [Node; 3], end: f64) -> Result<Self, EnvelopeError> {
        let [Node(buck), Node(ldo), Node(gate)] = nodes;
        let mut rails = [buck, ldo].map(|i| [sim.x[i]; 3]);
        let sign = (sim.x[ldo] - sim.x[gate] - PASS_VT).signum();
        let mut margin = f64::INFINITY;
        let mut edge_end = sim.time;
        while sim.time < end {
            // h/128 gives eight intervals per PWM slew, sixteen at half step.
            if let Some(dt) = sim.circuit.source_ramp_duration(sim.time) {
                if dt < PERIOD {
                    edge_end = sim.time + dt;
                }
            }
            let stop = if sim.time < edge_end {
                (sim.time + sim.config.max_step / 128.).min(edge_end)
            } else {
                end
            };
            let (step, crossings) = sim.step(stop)?;
            if !crossings.is_empty() {
                return Err(EnvelopeError::UnsupportedHistory);
            }
            for v in [&step.first[..], &step.stage, &step.last, &sim.x] {
                if !v.iter().all(|x| x.is_finite()) {
                    return Err(NonFinite);
                }
                for ([_, lo, hi], i) in rails.iter_mut().zip([buck, ldo]) {
                    *lo = lo.min(v[i]);
                    *hi = hi.max(v[i]);
                }
                // Mpass must stay on the same side of both cutoff and dropout.
                margin = margin
                    .min(v[buck] - v[gate] - PASS_VT)
                    .min(sign * (v[ldo] - v[gate] - PASS_VT));
            }
            sim.recycle_step(step);
        }
        // Both terminals can move. Rearm only outside the two-terminal drift bound.
        let region = (margin > 2. * DRIFT_LIMIT).then_some(sign > 0.);
        Ok(Self { rails, region })
    }
}

impl BuckLdoStartupSpec {
    fn build(self, workers: usize) -> Result<(Simulator, [Node; 3]), EnvelopeError> {
        let (ramp, up, down) = (self.ramp, self.up, self.down);
        let (light, heavy) = (self.light_a, self.heavy_a);
        if !(1000..=1_000_000).contains(&self.cycles)
            || !(0 < ramp && ramp < up && up < down && down < self.cycles)
            || !(1..=256).contains(&workers)
        {
            return Err(InvalidClock);
        }
        if !(0. < light && light < heavy && heavy.is_finite()) {
            return Err(InvalidTolerance);
        }
        let [r, u, d] = [ramp, up, down].map(|k| k as f64 * PERIOD);
        let h = PERIOD / 32.;
        // A 17/32 on-time leaves headroom at 250 mA.
        let (width, slew) = (17. * h, h / 16.);
        // Vsoft drives the first ramp cycles. The periodic gate pulse takes over at r.
        let mut soft = String::new();
        for i in 0..ramp {
            let t = i as f64 * PERIOD + 4. * h;
            let off = t + slew + width * (i + 1) as f64 / ramp as f64;
            soft += &format!(" {t} 0 {} -3.3 {off} -3.3 {} 0", t + slew, off + slew);
        }
        let c = crate::parse_netlist(&format!(
            ".model n nmos level=1 vto=0.65 kp=200u
.model p pmos level=1 vto=-0.65 kp=200u
.model pass pmos level=1 vto=-{PASS_VT} kp=200u
Vin in 0 3.3
Vsoft ss 0 pwl(0 0{soft})
Vg g ss pulse(3.3 0 {} {slew} {slew} {width} {PERIOD})
Mp sw g in in p w=20m l=1u
Mn sw g 0 0 n w=20m l=1u
L1 sw l 470n
Rw l buck 260m
Cb buck 0 4.7u
Rb buck 0 3
Vref ref 0 pwl(0 0 {r} 1.2)
Eamp drive buck ldo ref 12
Rg drive gate 1k
Cg gate 0 200p
Mpass ldo gate buck buck pass w=30m l=1u
Co ldo 0 4.7u
Iload ldo 0 pwl(0 0 {r} {light} {u} {light} {u} {heavy} {d} {heavy} {d} {light})",
            r + 4. * h
        ))?;
        let node = |name| c.node(name).ok_or(InvalidClock);
        let nodes = [node("buck")?, node("ldo")?, node("gate")?];
        let cfg = crate::Config {
            osdi_workers: workers,
            initial_step: h,
            max_step: h,
            adaptive: false,
            atol: 1e-11,
            rtol: 1e-8,
            ..Default::default()
        };
        Ok((Simulator::new(c, cfg, vec![], true)?, nodes))
    }

    fn trace(
        self,
        workers: usize,
        fast: bool,
    ) -> Result<(Vec<Cycle>, BuckLdoEnvelopeReport), EnvelopeError> {
        let (mut sim, nodes) = self.build(workers)?;
        let mut report = BuckLdoEnvelopeReport::default();
        let mut trace = vec![Cycle::default(); self.cycles];
        let mut slope = vec![0.; sim.x.len()];
        let mut k = 0;
        for stop in [self.up, self.down, self.cycles] {
            slope.fill(f64::INFINITY);
            while k < stop {
                let start = sim.x.clone();
                let end = (k + 1) as f64 * PERIOD;
                trace[k] = Cycle::resolve(&mut sim, nodes, end)?;
                report.cycle_maps += 1;
                k += 1;
                if !fast || k <= self.ramp || trace[k - 1].region.is_none() {
                    slope.fill(f64::INFINITY);
                    continue;
                }
                let (mut drift, mut curvature) = (0_f64, 0_f64);
                for ((prev, x), y) in slope.iter_mut().zip(&*start).zip(&*sim.x) {
                    let d = y - x;
                    drift = drift.max(d.abs());
                    curvature = curvature.max((d - *prev).abs());
                    *prev = d;
                }
                // Bound free drift to 5 mV or 5 mA and leave the last cycle dense.
                let span = DRIFT_LIMIT / drift.max(curvature).max(f64::MIN_POSITIVE);
                let m = (span as usize).min(stop.saturating_sub(k + 1));
                if m >= 10 {
                    // Damped implicit extrapolation with the measured decay rate.
                    let gain = drift / (drift / m as f64 + curvature).max(f64::MIN_POSITIVE);
                    for (x, d) in std::sync::Arc::make_mut(&mut sim.x).iter_mut().zip(&slope) {
                        *x += gain * d;
                    }
                    slope.fill(f64::INFINITY);
                    report.jumps.push(k..k + m);
                    k += m;
                    sim.time = k as f64 * PERIOD;
                    // Reproject at extrapolated charge and reset the controller.
                    // The next step queries source breakpoints from the new time.
                    sim.jump()?;
                }
            }
        }
        for jump in &report.jumps {
            let (left, right) = (trace[jump.start - 1], trace[jump.end]);
            crate::linear::parallel(&mut trace[jump.clone()], workers, 8, |i, c| {
                let u = (i + 1) as f64 / (jump.len() + 1) as f64;
                *c = left;
                for (rail, end) in c.rails.iter_mut().zip(right.rails) {
                    for (x, y) in rail.iter_mut().zip(end) {
                        *x += u * (y - *x);
                    }
                }
                Ok(())
            })?;
        }
        Ok((trace, report))
    }

    /// Compare all cycles, including gaps. Each startup/load window uses its last
    /// cycle's midrange for excursions and a 1 mV band about its final clock phase
    /// for settling. Require at least two settled strobes. Mpass must stay in
    /// saturation once the LDO settles in each trace. The 0.5% error gate
    /// measures envelope consistency with the dense T/32 solve at the same mesh.
    pub fn certify(self, workers: usize) -> Result<BuckLdoEnvelopeReport, EnvelopeError> {
        let fast = self.trace(workers, true)?;
        self.assess(workers, fast, &self.trace(workers, false)?.0)
    }

    fn assess(
        self,
        workers: usize,
        (mut fast, mut report): (Vec<Cycle>, BuckLdoEnvelopeReport),
        full: &[Cycle],
    ) -> Result<BuckLdoEnvelopeReport, EnvelopeError> {
        // An unobserved region change invalidates the jump. Replay densely and
        // charge the rejected work. Never substitute reference samples.
        if report.jumps.iter().any(|j| {
            let region = fast[j.start - 1].region;
            fast[j.end].region != region
                || full[j.start - 1..=j.end].iter().any(|c| c.region != region)
        }) {
            fast = self.trace(workers, false)?.0;
            report.jumps.clear();
            report.cycle_maps += self.cycles;
        }
        report.compression = self.cycles as f64 / report.cycle_maps as f64;
        report.passed = report.compression >= 10.;
        let compare = |error: &mut f64, x: f64, y: f64| {
            if [x, y].into_iter().any(|v| !v.is_finite()) {
                *error = f64::INFINITY;
                return;
            }
            let e = if x == y { 0. } else { (x / y - 1.).abs() };
            *error = error.max(e);
        };
        for r in 0..2 {
            let [voltage, ripple, over, under, settling] = &mut report.errors[r];
            let pp = |c: &Cycle| c.rails[r][2] - c.rails[r][1];
            for (a, b) in fast.iter().zip(full) {
                compare(voltage, a.rails[r][0], b.rails[r][0]);
                compare(ripple, pp(a), pp(b));
            }
            let mut start = 0;
            for end in [self.up, self.down, self.cycles] {
                let metrics = |v: &[Cycle]| {
                    let [target, l, h] = v[end - 1].rails[r];
                    let center = (l + h) * 0.5;
                    let (mut lo, mut hi, mut settle) = (center, center, 0.);
                    for (i, c) in v[start..end].iter().enumerate() {
                        let [x, a, b] = c.rails[r];
                        lo = lo.min(a);
                        hi = hi.max(b);
                        if (x - target).abs() > 0.001 {
                            settle = (i + 1) as f64;
                        }
                    }
                    [hi - center, center - lo, settle]
                };
                let [a, b, c] = metrics(&fast);
                let [x, y, z] = metrics(full);
                let settled_ok = [c, z]
                    .into_iter()
                    .all(|t| t.is_finite() && t + 2. <= (end - start) as f64);
                report.passed &= settled_ok;
                if r == 1 && settled_ok {
                    report.passed &= fast[start + c as usize..end]
                        .iter()
                        .chain(&full[start + z as usize..end])
                        .all(|cycle| cycle.region == Some(false));
                }
                compare(over, a, x);
                compare(under, b, y);
                compare(settling, c, z);
                start = end;
            }
        }
        report.passed &= report.errors.into_iter().flatten().all(|e| e <= 0.005);
        Ok(report)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{envelope::run_fixed_clock, parse_netlist, Config};
    use PmicSignoffSpec as Spec;

    fn worst_error(r: &BuckLdoEnvelopeReport) -> f64 {
        assert!(r.errors.into_iter().flatten().all(f64::is_finite), "{r:?}");
        r.errors.into_iter().flatten().fold(0., f64::max)
    }

    #[test]
    fn buck_ldo_startup_load_steps_and_worker_bits() -> Result<(), EnvelopeError> {
        let s = Spec::buck_ldo_startup();
        let r = s.certify(1)?;
        let worst = worst_error(&r);
        eprintln!("T/32 envelope error={worst:.17e} {r:?}");
        assert!(r.passed && r.compression >= 10. && r.cycle_maps <= 100);
        assert!(worst <= 0.005);
        let (serial, _) = s.trace(1, true)?;
        let bits = |c: &Cycle| c.rails.map(|x| x.map(f64::to_bits));
        for w in [4, 8] {
            let other = s.certify(w)?;
            assert_eq!(other, r);
            let errors = |v: &BuckLdoEnvelopeReport| v.errors.map(|e| e.map(f64::to_bits));
            assert_eq!(errors(&other), errors(&r));
            let (trace, _) = s.trace(w, true)?;
            assert!(serial.iter().map(bits).eq(trace.iter().map(bits)));
        }
        let dense = |i| !r.jumps.iter().any(|j| j.contains(&i));
        assert_eq!(r.cycle_maps, (0..s.cycles).filter(|&i| dense(i)).count());
        assert!((0..=s.ramp).all(dense));
        assert!(r.jumps.iter().all(|j| j.len() >= 10));
        for edge in [s.up, s.down] {
            assert!((edge - 1..edge + 5).all(dense));
            assert_eq!(serial[edge + 4].region, Some(false));
        }
        for cycle in &serial[s.up..s.down] {
            assert_eq!(cycle.region, Some(false));
        }
        for i in [s.up - 1, s.down - 1, s.cycles - 1] {
            assert_eq!(serial[i].region, Some(false));
            assert!(r.jumps.iter().any(|j| j.end == i));
            let [[_, l, h], [_, a, b]] = serial[i].rails;
            assert!(h - l > 0.02 && b - a > 0.0005 && l - b > 0.3 && a > 1.);
        }
        Ok(())
    }

    #[test]
    fn buck_ldo_jump_matches_continuous_state() -> Result<(), EnvelopeError> {
        let s = Spec::buck_ldo_startup();
        let (mut sim, _) = s.build(1)?;
        let (mut continuous, _) = s.build(1)?;
        // Gear2 leaves a real BDF stencil to discard across each skipped interval.
        sim.config.method = crate::Method::Gear2;
        continuous.config.method = crate::Method::Gear2;
        sim.advance((s.ramp + 1) as f64 * PERIOD)?;
        for k in [s.up, s.down] {
            let edge = k as f64 * PERIOD;
            // Supply only the incoming state. The continuous solve independently
            // applies the load change and provides the outgoing state.
            continuous.advance(edge - continuous.config.max_step)?;
            sim.x = continuous.step(edge)?.0.last;
            assert!(sim.previous_charge_sample().is_some());
            sim.time = edge;
            sim.jump()?;
            assert!(sim.previous_charge_sample().is_none());
            assert_eq!(sim.circuit.next_break(edge), Some(edge + PERIOD / 8.));
            let end = edge + PERIOD;
            loop {
                assert_eq!(sim.time, continuous.time);
                assert_eq!(sim.x, continuous.x);
                assert_eq!(sim.accepted_charge(), continuous.accepted_charge());
                assert_eq!(sim.accepted_qdot(), continuous.accepted_qdot());
                if sim.time == end {
                    break;
                }
                let (a, _) = sim.step(end)?;
                let (b, _) = continuous.step(end)?;
                assert_eq!((a.method, a.stage), (b.method, b.stage));
            }
        }
        Ok(())
    }

    #[test]
    fn buck_ldo_dropout_blocks_skips() -> Result<(), EnvelopeError> {
        let mut s = Spec::buck_ldo_startup();
        s.heavy_a = 0.35;
        assert_eq!(s.trace(1, true)?.0[s.down - 1].region, None);
        let r = s.certify(4)?;
        assert!(!r.passed && (1.0..10.).contains(&r.compression));
        assert!(r.jumps.iter().all(|j| j.end <= s.up || j.start > s.down));
        Ok(())
    }

    #[test]
    fn buck_ldo_steady_dropout_cannot_certify() -> Result<(), EnvelopeError> {
        let mut s = Spec::buck_ldo_startup();
        s.heavy_a = 0.4;
        let (mut fast, report) = s.trace(1, true)?;
        let (mut full, _) = s.trace(1, false)?;
        for trace in [&fast, &full] {
            assert_eq!(trace[s.down - 1].region, Some(true));
            for end in [s.up, s.down, s.cycles] {
                for (a, b) in trace[end - 2].rails.iter().zip(trace[end - 1].rails) {
                    assert!((a[0] - b[0]).abs() <= 0.001);
                }
            }
        }
        let r = s.certify(1)?;
        assert!(r.compression >= 10. && r.errors.into_iter().flatten().all(|e| e <= 0.005));
        assert!(!r.passed);
        // Changing only the region labels must restore certification.
        for c in fast[s.up..s.down].iter_mut().chain(&mut full[s.up..s.down]) {
            c.region = Some(false);
        }
        assert!(s.assess(1, (fast, report), &full)?.passed);
        Ok(())
    }

    #[test]
    fn buck_ldo_rejects_unexpected_crossing() -> Result<(), EnvelopeError> {
        use crate::api::{AmsDriverHandle, AmsSignalId};
        let (sim, nodes) = Spec::buck_ldo_startup().build(1)?;
        let guard = crate::cross(
            sim.circuit.node("ref").unwrap(),
            crate::Threshold::Absolute {
                low: 0.04,
                high: 0.05,
            },
            0,
            0,
            AmsDriverHandle {
                net: AmsSignalId(0),
                ordinal: 0,
            },
        );
        let mut sim = Simulator::new(sim.circuit, sim.config, vec![guard], true)?;
        assert!(matches!(
            Cycle::resolve(&mut sim, nodes, PERIOD),
            Err(EnvelopeError::UnsupportedHistory)
        ));
        Ok(())
    }

    #[test]
    fn buck_ldo_dense_reference_converges_at_half_step() -> Result<(), EnvelopeError> {
        let s = Spec::buck_ldo_startup();
        let mut base = s.trace(1, false)?;
        assert!(base.0[s.up..s.down].iter().all(|c| c.region == Some(false)));
        let mut worst = [0.; 2];
        let mut steps = [0; 2];
        for (i, n) in [64, 128].into_iter().enumerate() {
            let (mut sim, nodes) = s.build(1)?;
            assert_eq!(sim.config.max_step, PERIOD / 32.);
            sim.set_replay_step(PERIOD / n as f64);
            assert_eq!(sim.config.max_step, PERIOD / n as f64);
            let fine = (1..=s.cycles)
                .map(|k| Cycle::resolve(&mut sim, nodes, k as f64 * PERIOD))
                .collect::<Result<Vec<_>, _>>()?;
            assert!(fine[s.up..s.down].iter().all(|c| c.region == Some(false)));
            let mut r = s.assess(1, base, &fine)?;
            worst[i] = worst_error(&r);
            steps[i] = sim.stats.accepted;
            eprintln!(
                "T/{}->T/{n} worst={:.17e} accepted={} errors={:?}",
                n / 2,
                worst[i],
                steps[i],
                r.errors
            );
            r.errors = Default::default();
            base = (fine, r);
        }
        let [worst_32_64, worst_64_128] = worst;
        assert!(steps[1] > steps[0], "{steps:?}");
        assert!(worst_32_64 <= 0.002);
        assert!(worst_64_128 > 0.);
        assert!(worst_64_128 <= 0.65 * worst_32_64);
        Ok(())
    }

    #[test]
    fn buck_ldo_ripple_gate_and_hidden_region_replay() -> Result<(), EnvelopeError> {
        let s = Spec::buck_ldo_startup();
        let (mut full, _) = s.trace(1, false)?;
        for error in [0.0049, 0.0051, f64::NAN] {
            let (mut fast, report) = s.trace(1, true)?;
            let i = report.jumps[0].start;
            let [_, lo, hi] = full[i].rails[0];
            fast[i].rails[0][2] = fast[i].rails[0][1] + (hi - lo) * (1. + error);
            let r = s.assess(1, (fast, report), &full)?;
            assert_eq!(r.passed, error < 0.005);
        }
        let (fast, report) = s.trace(1, true)?;
        let maps = report.cycle_maps;
        let i = report.jumps[0].start;
        full[i].region = None;
        let r = s.assess(1, (fast, report), &full)?;
        assert!(!r.passed && r.jumps.is_empty());
        assert_eq!(r.cycle_maps, maps + s.cycles);
        assert_eq!(r.errors, [[0.; 5]; 2]);

        // Keep the replay trigger but double only the reference buck ripple.
        let [_, lo, hi] = full[i].rails[0];
        full[i].rails[0][2] = lo + 2. * (hi - lo);
        let r = s.assess(1, s.trace(1, true)?, &full)?;
        assert!(!r.passed && r.jumps.is_empty());
        assert_eq!(r.cycle_maps, maps + s.cycles);
        assert!((r.errors[0][1] - 0.5).abs() < 1e-12);
        assert_eq!(r.errors, [[0., r.errors[0][1], 0., 0., 0.], [0.; 5]]);
        Ok(())
    }

    #[test]
    fn buck_ldo_rejects_bad_specifications() {
        use BuckLdoStartupSpec as B;
        let s = Spec::buck_ldo_startup();
        let reject = |b: B| assert!(b.certify(1).is_err());
        for x in [0., -1., f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            reject(B { light_a: x, ..s });
            reject(B { heavy_a: x, ..s });
        }
        reject(B { heavy_a: 0.05, ..s });
        reject(B { ramp: 0, ..s });
        reject(B { up: s.ramp, ..s });
        for down in [s.up - 1, s.up, s.cycles] {
            reject(B { down, ..s });
        }
        for cycles in [999, usize::MAX] {
            reject(B { cycles, ..s });
        }
        assert!(s.certify(0).is_err());
    }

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
