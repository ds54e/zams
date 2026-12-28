//! Petzold–Kundert envelope following on an integer clock. Every slope is
//! a full transient cycle at its own absolute time, including source edges.
//! Samples use the simulator's starting phase. Only the strobes carry
//! resolved switching cycles. Tolerances control local extrapolation error.
use crate::{api::AmsError, floquet::GmresWorkspace, Method, Node, Simulator};
use std::sync::Arc;

pub const MIN_SKIP_CYCLES: usize = 5;

#[derive(Clone, Copy, Debug)]
pub struct FixedClock {
    /// Seconds per complete switching word.
    pub period: f64,
    pub cycles: usize,
    /// Use 1 through 4 for an entirely cycle-by-cycle transient.
    pub max_skip_cycles: usize,
    /// Componentwise envelope tolerances in native MNA units.
    pub atol: f64,
    pub rtol: f64,
}

impl FixedClock {
    pub fn new(period: f64, cycles: usize) -> Self {
        Self {
            period,
            cycles,
            max_skip_cycles: 512,
            atol: 1e-5,
            rtol: 1e-3,
        }
    }
}

#[derive(Debug)]
pub enum EnvelopeError {
    InvalidClock,
    InvalidTolerance,
    NodeOutOfRange(usize),
    MissingCycle(usize),
    IncompleteFinalCycle,
    UnsupportedHistory,
    NonFinite,
    Transient(AmsError),
}

impl std::fmt::Display for EnvelopeError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Self::InvalidClock => "invalid or unrepresentable envelope clock or cycle count",
            Self::InvalidTolerance => "invalid envelope or transient tolerance",
            Self::NodeOutOfRange(i) => return write!(f, "envelope node index {i} is out of range"),
            Self::MissingCycle(k) => {
                return write!(
                    f,
                    "PMIC load-step window is missing cycle {k}. Use max_skip_cycles = 1 for full coverage"
                )
            }
            Self::IncompleteFinalCycle => "PMIC DC requires dense output over the entire final cycle",
            Self::UnsupportedHistory => "envelope replay requires deterministic one-step BE or TR-BDF2 without hidden history",
            Self::NonFinite => "invalid envelope state or non-finite arithmetic",
            Self::Transient(e) => return write!(f, "envelope transient failed ({e})"),
        })
    }
}

impl std::error::Error for EnvelopeError {}

impl From<AmsError> for EnvelopeError {
    fn from(e: AmsError) -> Self {
        Self::Transient(e)
    }
}

type Result<T> = std::result::Result<T, EnvelopeError>;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StepKind {
    Exact,
    BackwardEuler,
    Trapezoidal,
}

/// A sampled clock boundary and the full cycle leaving it.
#[derive(Debug)]
pub struct Strobe {
    pub cycle: usize,
    /// How this boundary was reached. The initial boundary is exact.
    pub kind: StepKind,
    pub state: Arc<[f64]>,
    pub next: Arc<[f64]>,
    /// Per-component minima and maxima on accepted endpoints and stages.
    pub range: Vec<(f64, f64)>,
    /// Largest normalized predictor correction across the full MNA state.
    pub scaled_lte: f64,
    switches: Vec<(usize, bool)>,
    closed: bool,
}

impl Strobe {
    fn slope(&self, i: usize) -> f64 {
        self.next[i] - self.state[i]
    }
}

#[derive(Debug, Default)]
pub struct Envelope {
    /// Includes cycle zero and the last cycle. Its `next` is the final state.
    pub strobes: Vec<Strobe>,
    /// Includes all Newton, directional derivative and rejected trials.
    pub cycle_maps: usize,
    /// Rejected macro-steps, including any switching path mismatches.
    pub rejected: usize,
}

impl Envelope {
    /// Peak-to-peak excursion in a cycle, linear between measured cycles.
    pub fn ripple(&self, cycle: usize, Node(i): Node) -> Option<f64> {
        let k = self.strobes.partition_point(|s| s.cycle <= cycle);
        let a = self.strobes.get(k.checked_sub(1)?)?;
        let (low, high) = *a.range.get(i)?;
        let pp = high - low;
        if cycle == a.cycle {
            return Some(pp);
        }
        let b = self.strobes.get(k)?;
        let u = (cycle - a.cycle) as f64 / (b.cycle - a.cycle) as f64;
        Some(pp + u * (b.range[i].1 - b.range[i].0 - pp))
    }

    /// Clock-phase sample, with cubic interpolation through both measured cycles.
    pub fn sample(&self, cycle: usize, Node(i): Node) -> Option<f64> {
        let k = self.strobes.partition_point(|s| s.cycle <= cycle);
        let a = self.strobes.get(k.checked_sub(1)?)?;
        let x = *a.state.get(i)?;
        if cycle == a.cycle {
            return Some(x);
        }
        if cycle == a.cycle + 1 {
            return Some(a.next[i]);
        }
        let b = self.strobes.get(k)?;
        let h = (b.cycle - a.cycle) as f64;
        let j = (cycle - a.cycle) as f64;
        // Newton differences at 0, 1, h, h+1 keep the outgoing increments
        // aligned with their cycles, including for a linear ramp in slope.
        let middle = (b.state[i] - a.next[i]) / (h - 1.);
        let second = (middle - a.slope(i)) / h;
        let third = ((b.slope(i) - middle) / h - second) / (h + 1.);
        Some(x + j * (a.slope(i) + (j - 1.) * (second + (j - h) * third)))
    }
}

fn finite(x: f64) -> Result<f64> {
    x.is_finite().then_some(x).ok_or(EnvelopeError::NonFinite)
}

fn measure_cycle(
    sim: &mut Simulator,
    cycle: usize,
    end: f64,
    nominal: [f64; 2],
    maps: &mut usize,
    observe: &mut impl FnMut(usize, &crate::DenseStep, &[f64]),
) -> Result<Strobe> {
    if end <= sim.time {
        return Err(EnvelopeError::InvalidClock);
    }
    *maps += 1;
    let start = sim.time;
    let state = sim.x.clone();
    let mut range: Vec<_> = state.iter().map(|&x| (x, x)).collect();
    let initial = sim.circuit.switches.clone();
    let mut switches = vec![];
    while sim.time < end {
        let before = sim.circuit.switches.clone();
        let (mut step, _) = sim.step(end)?;
        // A PULSE edge can itself land next to a continuous load knot.
        // Use the transient solver's coalescing rule for this adjacent pair.
        // It excludes jumps, distinct fixed knots and delayed events.
        if sim.time.next_up() == end && sim.circuit.coincident_pulse_end(sim.time, end, true) == end
        {
            sim.time = end;
        }
        if sim.circuit.evolution.is_some() {
            return Err(EnvelopeError::UnsupportedHistory);
        }
        for x in [&step.first[..], &step.stage, &step.last, &sim.x] {
            for ((lo, hi), &v) in range.iter_mut().zip(x) {
                finite(v)?;
                *lo = lo.min(v);
                *hi = hi.max(v);
            }
        }
        for (i, (a, b)) in before.iter().zip(sim.circuit.switches.iter()).enumerate() {
            if a.on != b.on {
                switches.push((i, b.on));
            }
        }
        // Dense integrals cover the exact clock window. Keep the simulator
        // itself at the source knot so the next step starts on its right.
        if step.start == start {
            step.start = nominal[0];
        }
        if sim.time == end {
            step.end = nominal[1];
        }
        observe(cycle, &step, &sim.x);
        sim.recycle_step(step);
    }
    let closed = initial
        .iter()
        .zip(sim.circuit.switches.iter())
        .all(|(a, b)| a.on == b.on);
    Ok(Strobe {
        cycle,
        state,
        range,
        switches,
        closed,
        kind: StepKind::Exact,
        next: sim.x.clone(),
        scaled_lte: 0.,
    })
}

fn peak(values: &[f64]) -> f64 {
    values.iter().fold(0., |p, v| p.max(v.abs()))
}

fn difference_step(state: &[f64], direction: &[f64]) -> Option<f64> {
    let size = peak(direction);
    if size == 0. || direction.iter().any(|v| !v.is_finite()) {
        return None;
    }
    let eps = 1e-5 * peak(state).max(1.) / size;
    (eps.is_finite() && eps > 0.).then_some(eps)
}

impl FixedClock {
    fn scale(self, a: f64, b: f64) -> Result<f64> {
        finite(self.atol + self.rtol * a.abs().max(b.abs()))
    }

    // Solve x = base + w (Phi(x) - x). Freeze component scales during
    // Newton and the line search. Every trial replays the same checkpoint.
    fn correct(
        self,
        a: &Strobe,
        prev: &Strobe,
        m: usize,
        mut map: impl FnMut(&[f64]) -> Result<Option<Strobe>>,
        gmres: &mut GmresWorkspace,
    ) -> Result<Option<Strobe>> {
        let h = m as f64;
        // Estimate the dominant slope derivative from two measured cycles.
        // A decaying real mode alternates when 1 + (h+1) lambda / 2 < 0.
        let (mut xx, mut xg, mut gg) = (0., 0., 0.);
        for i in 0..a.state.len() {
            let dx = a.state[i] - prev.state[i];
            let dg = a.slope(i) - prev.slope(i);
            xx += dx * dx;
            xg += dx * dg;
            gg += dg * dg;
        }
        let stiff = finite((h + 1.) * gg.sqrt())? > 2. * finite(xx)?.sqrt();
        let be = a.kind == StepKind::Exact || stiff;
        // Petzold's trapezoid sums the cycles leaving k through k+h-1.
        // Linear interpolation gives g[k+j] = g[k] + j (g[k+h]-g[k]) / h.
        let w = if be { h } else { (h - 1.) / 2. };
        let base_w = if be { 0. } else { (h + 1.) / 2. };
        // A scalar secant seed can already solve a single slow pole. It
        // never replaces either the independent predictor or the residual.
        let gain = if xg < 0. && xx > 0. {
            h / (1. - w * xg / xx)
        } else {
            h
        };
        // Sum the extrapolated increments over the same integer cycles.
        let delta = (a.cycle - prev.cycle) as f64;
        let predictor_w = if be { 0. } else { h * (h - 1.) / (2. * delta) };
        let n = a.state.len();
        let mut predicted = Vec::with_capacity(n);
        let mut scale = Vec::with_capacity(n);
        for i in 0..n {
            let g = a.slope(i);
            let p = finite(a.state[i] + h * g + predictor_w * (g - prev.slope(i)))?;
            predicted.push(p);
            scale.push(self.scale(a.state[i], p)?);
        }
        let residual = |b: &Strobe| -> Result<Vec<f64>> {
            (0..n)
                .map(|i| {
                    let rhs = (a.state[i] - b.state[i]) + base_w * a.slope(i) + w * b.slope(i);
                    finite(rhs / scale[i])
                })
                .collect()
        };
        let seed: Vec<_> = (0..n).map(|i| a.state[i] + gain * a.slope(i)).collect();
        let Some(mut b) = map(&seed)? else {
            return Ok(None);
        };
        let mut rhs = residual(&b)?;
        for _ in 0..8 {
            if !b.closed || b.switches != a.switches {
                return Ok(None);
            }
            let norm = peak(&rhs);
            if norm <= 0.002 {
                b.kind = if be {
                    StepKind::BackwardEuler
                } else {
                    StepKind::Trapezoidal
                };
                for (i, &p) in predicted.iter().enumerate() {
                    let s = self.scale(a.state[i], b.state[i])?;
                    b.scaled_lte = b.scaled_lte.max(finite((p - b.state[i]).abs() / s)?);
                }
                return Ok(Some(b));
            }
            // Directional Fréchet difference of Phi. Normalize both Arnoldi
            // vectors and the final GMRES residual check to the same displacement.
            let mut first_error = None;
            let dx = gmres.solve(&rhs, 0., 1e-3, 32, |v, out| {
                let direction: Vec<_> = v.iter().zip(&scale).map(|(d, s)| d * s).collect();
                let Some(eps) = difference_step(&b.state, &direction) else {
                    out.fill(f64::NAN);
                    return;
                };
                let x: Vec<_> = direction
                    .iter()
                    .zip(&b.state[..])
                    .map(|(d, x)| x + eps * d)
                    .collect();
                match map(&x) {
                    Ok(Some(p)) if p.closed && p.switches == a.switches => {
                        for i in 0..n {
                            out[i] = v[i] + w * (v[i] - (p.next[i] - b.next[i]) / eps / scale[i]);
                        }
                    }
                    Ok(_) => out.fill(f64::NAN),
                    Err(e) => {
                        first_error.get_or_insert(e);
                        out.fill(f64::NAN);
                    }
                }
            });
            if let Some(e) = first_error {
                return Err(e);
            }
            let Ok(dx) = dx else { return Ok(None) };
            let mut damping = 1.;
            loop {
                let x: Vec<_> = b
                    .state
                    .iter()
                    .zip(dx.iter())
                    .zip(&scale)
                    .map(|((x, d), s)| x + damping * d * s)
                    .collect();
                let Some(trial) = map(&x)? else {
                    return Ok(None);
                };
                let r = residual(&trial)?;
                if trial.closed
                    && trial.switches == a.switches
                    && peak(&r) <= (1. - 1e-4 * damping) * norm
                {
                    (b, rhs) = (trial, r);
                    break;
                }
                if damping <= 1. / 64. {
                    return Ok(None);
                }
                damping *= 0.5;
            }
        }
        Ok(None)
    }

    fn follow(
        self,
        sim: &mut Simulator,
        time: impl Fn(usize) -> f64,
        mut measure: impl FnMut(&mut Simulator, usize, f64, &mut usize) -> Result<Strobe>,
    ) -> Result<Envelope> {
        let mut run = Envelope::default();
        let mut gmres = GmresWorkspace::default();
        gmres.workers = sim.config.osdi_workers.clamp(1, 256);
        let mut proposal = MIN_SKIP_CYCLES;
        let mut smooth = 0;
        run.strobes
            .push(measure(sim, 0, time(1), &mut run.cycle_maps)?);
        while run.strobes.last().unwrap().cycle + 1 < self.cycles {
            let a = run.strobes.last().unwrap();
            let k = a.cycle;
            let prev = &run.strobes[run.strobes.len().saturating_sub(2)];
            let limit = sim.circuit.periodic_until(time(k), self.period);
            let mut m = proposal.min(self.max_skip_cycles).min(self.cycles - k - 1);
            // The outgoing slope must also lie entirely before the edge.
            m = m.min((((limit - time(k)) / self.period) as usize).saturating_sub(1));
            while m >= MIN_SKIP_CYCLES && time(k + m + 1) >= limit {
                m -= 1;
            }
            if a.kind == StepKind::Exact {
                let mut curvature: f64 = 0.;
                for i in 0..a.state.len() {
                    let s = self.scale(a.state[i], a.next[i])?;
                    curvature = curvature.max(finite((a.slope(i) - prev.slope(i)).abs() / s)?);
                }
                // Require two consecutive smooth differences before rearming BE.
                smooth = if k > 0
                    && prev.kind == StepKind::Exact
                    && a.closed
                    && prev.closed
                    && a.switches == prev.switches
                    && time(k + 1) < limit
                    && curvature * (MIN_SKIP_CYCLES as f64).powi(2) < 0.8
                {
                    smooth + 1
                } else {
                    0
                };
                if smooth < 2 {
                    m = 1;
                }
            }
            let mut accepted = None;
            while m >= MIN_SKIP_CYCLES {
                let mark = sim.snapshot()?;
                let mut map = |x: &[f64]| {
                    if x.iter().any(|v| !v.is_finite()) {
                        return Err(EnvelopeError::NonFinite);
                    }
                    sim.restore(&mark)?;
                    sim.time = time(k + m);
                    sim.x = x.into();
                    // A failed transient from an extrapolated state rejects
                    // only this skip. Exact cycles still report the failure.
                    match measure(sim, k + m, time(k + m + 1), &mut run.cycle_maps) {
                        Ok(b) => Ok(Some(b)),
                        Err(EnvelopeError::Transient(_)) => Ok(None),
                        Err(e) => Err(e),
                    }
                };
                if let Some(b) = self.correct(a, prev, m, &mut map, &mut gmres)? {
                    let order = if b.kind == StepKind::BackwardEuler {
                        2.
                    } else {
                        3.
                    };
                    let factor = (0.85 / b.scaled_lte.powf(1. / order)).clamp(0.25, 4.);
                    proposal = (m as f64 * factor) as usize;
                    if b.scaled_lte <= 1. {
                        accepted = Some(b);
                        break;
                    }
                    m = proposal.min(m - 1);
                } else {
                    m /= 2;
                }
                sim.restore(&mark)?;
                run.rejected += 1;
                if m < MIN_SKIP_CYCLES {
                    smooth = 0;
                }
            }
            let b = if let Some(b) = accepted {
                smooth = 0;
                b
            } else {
                proposal = MIN_SKIP_CYCLES;
                measure(sim, k + 1, time(k + 2), &mut run.cycle_maps)?
            };
            run.strobes.push(b);
        }
        Ok(run)
    }
}

/// Follow a deterministic BE or TR-BDF2 transient from the current strobe.
/// The caller retains its state. Nonperiodic source ramps run cycle by cycle.
pub fn run_fixed_clock(sim: &Simulator, cfg: FixedClock) -> Result<Envelope> {
    run_observed(sim, cfg, |_, _, _| {})
}

pub(super) fn run_observed(
    sim: &Simulator,
    cfg: FixedClock,
    mut observe: impl FnMut(usize, &crate::DenseStep, &[f64]),
) -> Result<Envelope> {
    let end = (cfg.cycles as f64).mul_add(cfg.period, sim.time);
    if cfg.cycles == 0
        || cfg.max_skip_cycles == 0
        || !end.is_finite()
        || cfg.period <= 0.
        || !cfg.period.recip().is_finite()
        || end - end.next_down() > cfg.period
        || sim.time + cfg.period <= sim.time
    {
        return Err(EnvelopeError::InvalidClock);
    }
    if !cfg.atol.is_finite()
        || cfg.atol <= 0.
        || !cfg.rtol.is_finite()
        || cfg.rtol < 0.
        || [
            sim.config.atol,
            sim.config.rtol,
            sim.config.max_step,
            sim.config.min_step,
            sim.config.initial_step,
        ]
        .iter()
        .any(|&v| !v.is_finite() || v <= 0.)
    {
        return Err(EnvelopeError::InvalidTolerance);
    }
    let c = &sim.circuit;
    if sim.x.is_empty() || sim.x.len() != c.initial().len() || sim.x.iter().any(|v| !v.is_finite())
    {
        return Err(EnvelopeError::NonFinite);
    }
    if !matches!(sim.config.method, Method::BackwardEuler | Method::TrBdf2)
        || !c.periodic_memoryless()
        || c.native_events()
        || c.evolution.is_some()
        || !c.norton_drives.is_empty()
        || !sim.guards.is_empty()
        || !c.transitions.is_empty()
        || !c.drivers.is_empty()
        || !c.event_bindings.is_empty()
        || sim.config.white_noise_seed.is_some()
        || c.tral.is_some()
        || sim.config.tral.is_some()
    {
        return Err(EnvelopeError::UnsupportedHistory);
    }
    sim.with_isolated_replay(sim.snapshot()?.as_ref(), &mut None, |s| {
        // Replay piecewise-linear cycles on the ordinary transient mesh when
        // skipping is disabled. Nonlinear clamps still need charge refinement.
        if cfg.max_skip_cycles >= MIN_SKIP_CYCLES || c.traits().nonlinear() {
            s.prepare_clock_charge();
        }
        let nominal = |k: usize| (k as f64).mul_add(cfg.period, sim.time);
        // step() already merges a source just before its limit. A knot one
        // ULP later would instead start the next cycle with no representable
        // interior stage. Land on it for both exact cycles and skip trials.
        let boundary = |k| {
            let t = nominal(k);
            if k > 0 && k < cfg.cycles && c.next_break(t) == Some(t.next_up()) {
                t.next_up()
            } else {
                t
            }
        };
        Ok(cfg.follow(s, boundary, |sim, k, end, maps| {
            measure_cycle(
                sim,
                k,
                end,
                [nominal(k), nominal(k + 1)],
                maps,
                &mut observe,
            )
        }))
    })?
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn adjacent_load_knot_shares_the_clock_boundary() {
        use crate::{parse_netlist, Config};

        let clock = FixedClock::new(2e-6, 12);
        let edge = 5. * clock.period;
        for (delay, knot) in [
            ("50n", edge.next_down()),
            ("50n", edge),
            ("50n", edge.next_up()),
            ("0", edge.next_down()),
            ("0", edge.next_up()),
        ] {
            let deck = format!(
                "Vin in 0 12
                 Vg clk 0 PULSE(0 1 {delay} 5n 5n 940n 2u)
                 Vref ref 0 1
                 Shi in sw clk 0 hs
                 Slo sw 0 ref clk ls
                 .model hs sw(ron=0.05 roff=1meg vt=0.5 vh=-0.05)
                 .model ls sw(ron=0.04 roff=1meg vt=0.5 vh=-0.05)
                 L1 sw coil 10u
                 R1 coil out 0.05
                 C1 out cap 47u
                 Resr cap 0 .05
                 Rload out 0 5
                 Iload out 0 PWL(0 0 {knot:e} 0 10.01u 0.5)"
            );
            let run = |workers| {
                let c = parse_netlist(&deck).unwrap();
                let out = c.node("out").unwrap();
                assert_eq!(c.next_break(knot.next_down()), Some(knot));
                let config = Config {
                    method: Method::TrBdf2,
                    osdi_workers: workers,
                    adaptive: false,
                    initial_step: 40e-9,
                    max_step: 40e-9,
                    ..Config::default()
                };
                let mut sim = Simulator::new(c, config, vec![], true).unwrap();
                let env = run_observed(&sim, clock, |_, d, _| {
                    assert!(d.start.next_up() < d.end);
                })
                .unwrap();
                sim.config.adaptive = true;
                sim.advance(clock.cycles as f64 * clock.period).unwrap();
                let last = env.strobes.last().unwrap().next[out.0];
                assert!((last - sim.voltage(out)).abs() < clock.atol + clock.rtol * last.abs());
                env.strobes
                    .iter()
                    .flat_map(|s| s.next.iter().map(|x| x.to_bits()))
                    .collect::<Vec<_>>()
            };
            let one = run(1);
            assert_eq!(one, run(4));
            assert_eq!(one, run(8));
        }
    }

    #[test]
    fn rejects_degenerate_difference_directions() {
        for direction in [[0., 0.], [f64::NAN; 2], [1., f64::NAN], [1., f64::INFINITY]] {
            assert_eq!(difference_step(&[1., 1.], &direction), None);
        }
    }

    #[test]
    fn trapezoid_and_predictor_sum_outgoing_cycles() {
        // Relative to cycle 2 the increments are c*j and c*(8+j). The
        // second component keeps the secant nonstiff even where g[0] = 0.
        let c = 1e-6;
        let ramp = |cycle: usize, x: &[f64]| {
            let j = cycle as f64 - 2.;
            Strobe {
                cycle,
                kind: StepKind::Trapezoidal,
                state: x.into(),
                next: [x[0] + c * j, x[1] + c * (8. + j)].into(),
                range: vec![],
                scaled_lte: 0.,
                switches: vec![],
                closed: true,
            }
        };
        let cfg = FixedClock {
            atol: c,
            rtol: 0.,
            ..FixedClock::new(1., 8)
        };
        for prev in [ramp(1, &[c, -7. * c]), ramp(0, &[3. * c, -13. * c])] {
            let a = ramp(2, &[0., 0.]);
            let step = |m| {
                cfg.correct(
                    &a,
                    &prev,
                    m,
                    |x| Ok(Some(ramp(2 + m, x))),
                    &mut GmresWorkspace::default(),
                )
                .unwrap()
                .unwrap()
            };
            let one = step(1);
            assert_eq!(one.kind, StepKind::Trapezoidal);
            assert_eq!(one.state, a.next);
            assert_eq!(one.scaled_lte, 0.);

            let five = step(5);
            assert_eq!(five.kind, StepKind::Trapezoidal);
            assert!((five.state[0] - 10. * c).abs() < 1e-12 * c);
            assert!(five.scaled_lte < 1e-12);
            let trace = Envelope {
                strobes: vec![a, five],
                ..Envelope::default()
            };
            for j in 0..=5 {
                let sum: f64 = (0..j).map(|i| c * i as f64).sum();
                assert!((trace.sample(2 + j, Node(0)).unwrap() - sum).abs() < 1e-12 * c);
            }
        }
    }
}
