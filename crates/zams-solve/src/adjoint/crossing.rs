//! Implicit differentiation of threshold times on the recorded dense trajectory.
use super::{
    AdjointTape, CrossingSeed, DcMismatchDerivative, HalfStep, JumpAdjoints, Measurement, Midpoint,
    TransientMismatch, TransientParameter,
};
use crate::api::AmsError::CrossingUnresolved;
use crate::{error, voltage, Node, Quadratic, Result, GAMMA, GROUND};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrossingDirection {
    Rising,
    Falling,
    Either,
}

impl CrossingDirection {
    fn matches(self, slope: f64) -> bool {
        !matches!(self, Self::Rising if slope < 0.) && !matches!(self, Self::Falling if slope > 0.)
    }
}

/// A fixed affine guard g = sum(weight * voltage) - threshold.
/// Include a moving reference or rail in `terms` to differentiate it too.
#[derive(Clone, Debug)]
pub struct CrossingSpec {
    pub terms: Vec<(Node, f64)>,
    pub threshold: f64,
    pub direction: CrossingDirection,
    /// One-based index among matching crossings from the start of the tape.
    pub occurrence: usize,
}

pub(super) struct CrossingPoint<'a> {
    pub time: f64,
    /// Smooth edges have time headroom. A fixed jump instead has two
    /// voltage margins. Earlier counted jumps must also keep their signs.
    pub headroom_s: Option<f64>,
    pub jumps: Vec<JumpMargin>,
    // Independent dense solves are not stages of the time-stepping recurrence.
    half: Option<HalfStep<'a>>,
}

pub(super) struct JumpMargin {
    parent: usize,
    pub voltage: [f64; 2],
}

impl JumpMargin {
    pub fn seed(
        &self,
        spec: &CrossingSpec,
        outgoing: bool,
        rhs: &mut [Vec<f64>],
        jumps: &mut JumpAdjoints,
    ) -> Result<()> {
        let row = if outgoing {
            &mut jumps
                .points
                .get_mut(&self.parent)
                .ok_or(CrossingUnresolved(
                    "unresolved voltage margin at a source jump",
                ))?
                .rhs
        } else {
            &mut rhs[self.parent]
        };
        spec.add_seed(row, 1.)
    }
}

impl CrossingSpec {
    fn prescribed_voltage(&self, circuit: &crate::Circuit) -> bool {
        match self.terms.as_slice() {
            [(p, _)] => circuit.is_prescribed_voltage(*p, GROUND),
            [(p, a), (n, b)] if *a == -*b => circuit.is_prescribed_voltage(*p, *n),
            _ => false,
        }
    }

    fn add_seed(&self, row: &mut [f64], scale: f64) -> Result<()> {
        for &(node, weight) in &self.terms {
            if node != GROUND {
                row[node.0] += scale * weight;
                if !row[node.0].is_finite() {
                    return Err(error("non-finite crossing weight"));
                }
            }
        }
        Ok(())
    }

    /// First matching crossing of a single node.
    pub fn new(node: Node, threshold: f64, direction: CrossingDirection) -> Self {
        Self {
            terms: vec![(node, 1.)],
            threshold,
            direction,
            occurrence: 1,
        }
    }
}

#[derive(Debug)]
pub struct TimingSensitivity {
    /// Nominal crossing time or signed propagation delay, in seconds.
    pub time: f64,
    /// Signed derivatives in seconds per native parameter unit, in request order.
    pub parameters: Vec<DcMismatchDerivative>,
    // Per-limit guard distances and physical voltage gradients, before
    // the caller supplies the draw columns and their correlations.
    margins: Vec<(f64, Vec<DcMismatchDerivative>)>,
}

impl TimingSensitivity {
    /// Project onto draw columns as in [AdjointTape::mismatch_projected].
    /// The nominal output is the measured time, independent of its linearization.
    pub fn project(
        self,
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
    ) -> Result<TransientMismatch> {
        for (margin, gradient) in self.margins {
            let spread = TransientMismatch::project(gradient.len(), draws, correlation, || {
                Ok((margin, gradient))
            })?;
            if spread.variance.sqrt() >= margin {
                return Err(CrossingUnresolved(
                    "grazing crossing: mismatch sigma reaches the voltage margin at a source jump",
                ));
            }
        }
        TransientMismatch::project(self.parameters.len(), draws, correlation, || {
            Ok((self.time, self.parameters))
        })
    }
}

// The dense basis uses the method's exact stage fraction even when rounding
// the absolute stage timestamp loses bits of the step.
fn lagrange(u: f64, m: f64) -> [f64; 3] {
    [
        (u - m) * (u - 1.) / m,
        u * (u - 1.) / (m * (m - 1.)),
        u * (u - m) / (1. - m),
    ]
}

impl Midpoint {
    fn fraction(self) -> f64 {
        if matches!(self, Self::TrBdf2) {
            GAMMA
        } else {
            0.5
        }
    }

    // Differentiate the very same polynomial at fixed u. Only a true
    // implicit stage retains an independent middle weight.
    fn crossing_seed(self, a: f64, b: f64, u: f64, scale: f64) -> Result<CrossingSeed> {
        let mut weights = lagrange(u, self.fraction()).map(|w| scale * w);
        let mut older = None;
        let mid = weights[1];
        match self {
            Self::Chord => {
                weights = [weights[0] + 0.5 * mid, 0., weights[2] + 0.5 * mid];
            }
            Self::History(t) => {
                // correct_midpoint subtracts a scaled difference of
                // consecutive secants, including on nonuniform meshes.
                let h = b - a;
                let k = 0.25 * h / (b - t);
                let back = k * h / (a - t);
                older = Some((t, -mid * back));
                weights[0] += mid * (0.5 + k + back);
                weights[1] = 0.;
                weights[2] += mid * (0.5 - k);
            }
            Self::TrBdf2 | Self::Half { .. } => {}
        }
        if weights.iter().any(|w| !w.is_finite()) || older.is_some_and(|(_, w)| !w.is_finite()) {
            return Err(error("non-finite crossing weight"));
        }
        Ok(CrossingSeed {
            start: a,
            end: b,
            weights,
            older,
            midpoint: self,
        })
    }
}

// Keep exact sample zeros at their recorded fractions. In particular,
// roundoff in the quadratic formula could otherwise push u = 1 off the step.
// For a known root r > 0 the other root is c / (a*r) by Vieta's formula.
pub(crate) fn step_roots(p: Quadratic, middle: f64, right: f64, m: f64) -> Result<Vec<f64>> {
    if ![p.a, p.b, p.c].iter().all(|v| v.is_finite()) {
        return Err(error("non-finite crossing polynomial"));
    }
    if middle == 0. && right == 0. {
        if p.c == 0. {
            return Err(CrossingUnresolved("grazing crossing on a flat interval"));
        }
        return Ok(vec![m, 1.]);
    }
    let r = if right == 0. {
        1.
    } else if middle == 0. {
        m
    } else {
        let mut roots = p.roots();
        // Count the roots certified by the samples. Comparing u to m
        // instead can double-count a root rounded just below the stage.
        let earlier = usize::from(p.c == 0. || p.c.signum() != middle.signum());
        if middle.signum() != right.signum() && roots.len() == earlier {
            // The final sign change rounded past 1 and was filtered by roots().
            roots.push(1.);
        }
        return Ok(roots);
    };
    let mut roots = vec![r];
    if p.a != 0. && p.c != 0. {
        let mut other = p.c / (p.a * r);
        if r == m {
            if p.c.signum() != right.signum() {
                return Ok(roots);
            }
            // Equal endpoint signs require both roots on the step.
            other = other.clamp(0., 1.);
        }
        if (0. ..=1.).contains(&other) && other != r {
            roots.push(other);
            roots.sort_by(f64::total_cmp);
        }
    }
    Ok(roots)
}

// A linear dense step has no internal curvature information. Only for
// grazing detection, estimate the joint slope from the quadratic through
// the adjacent endpoints, allowing for the two different step lengths.
fn check_chord((h, slope): (f64, f64), (other_h, other): (f64, f64)) -> Result<()> {
    let correction = (other - slope) * (h / (h + other_h));
    if !correction.is_finite() || (other != 0. && correction.abs() >= 0.5 * slope.abs()) {
        return Err(CrossingUnresolved(
            "grazing threshold crossing (inconsistent adjacent slopes)",
        ));
    }
    Ok(())
}

// dg/du = h * dg/dt. A short step can have a tiny dg/du at full slew.
pub(crate) fn checked_slew(slope: f64, h: f64) -> Result<f64> {
    let slew = slope / h;
    if !slew.is_finite() || slew.abs() <= 1e-12 {
        return Err(CrossingUnresolved(
            "grazing crossing (near-zero slope or non-finite slew)",
        ));
    }
    Ok(slew)
}

// If the crossing step alone cannot establish 16 atol of swing, look for
// 8 atol on either side along the same monotone edge. This only certifies
// the edge. The time and reverse weights still use the original polynomial.
#[derive(Clone, Copy, Default)]
pub(super) struct CrossingSpan {
    from: Option<f64>,
    pending: Option<f64>,
}

impl CrossingSpan {
    const GRAZING: crate::api::AmsError =
        CrossingUnresolved("grazing crossing (insufficient monotone swing)");

    fn observe(&mut self, p: Quadratic, right: f64) -> Result<()> {
        let dv = right - p.c;
        // The two endpoint derivatives are dv +/- a.
        let turn = p.a.abs() >= dv.abs();
        if let Some(level) = self.pending {
            if turn || dv.signum() != level.signum() {
                return Err(Self::GRAZING);
            }
            if right * level.signum() > level.abs() {
                self.pending = None;
            }
        }
        if turn {
            // A later edge can use only the swing after this extremum.
            self.from = Some(if p.a == 0. {
                right
            } else {
                p.at(-p.b / (2. * p.a))
            });
        } else if self.from.is_none_or(|x| (p.c - x).signum() != dv.signum()) {
            self.from = Some(p.c);
        }
        Ok(())
    }

    fn check(&mut self, p: Quadratic, right: f64, slope: f64, atol: f64) -> Result<()> {
        if slope.abs() > 16. * atol {
            return Ok(());
        }
        let sign = slope.signum();
        let margin = 8. * atol;
        if p.a.abs() >= 0.5 * (right - p.c).abs() || -sign * self.from.unwrap_or(p.c) <= margin {
            return Err(Self::GRAZING);
        }
        if sign * right <= margin {
            self.pending = Some(sign * margin);
        }
        Ok(())
    }

    pub(super) fn finish(&self) -> Result<()> {
        if self.pending.is_some() {
            return Err(Self::GRAZING);
        }
        Ok(())
    }
}

fn check_corner(incoming: f64, outgoing: f64) -> Result<()> {
    if !outgoing.is_finite() || (incoming - outgoing).abs() > 1e-10 * incoming.abs() {
        return Err(CrossingUnresolved(
            "non-differentiable crossing at a waveform corner",
        ));
    }
    Ok(())
}

impl Measurement {
    pub(super) fn observe_crossing(
        &mut self,
        a: f64,
        b: f64,
        [left, middle, right]: [f64; 3],
        midpoint: Midpoint,
        direction: CrossingDirection,
        atol: f64,
    ) -> Result<()> {
        let m = midpoint.fraction();
        let h = b - a;
        let p = Quadratic::through(left, middle, right, m);
        self.span.observe(p, right)?;
        if let Some(incoming) = self.knot_slope.take() {
            check_corner(incoming, p.b / h)?;
        }
        let dv = right - left;
        let secant = (h, dv / h);
        let previous = self.previous_secant.replace(secant);
        if let Some(seed) = &self.crossing {
            if seed.end == a && matches!(seed.midpoint, Midpoint::Chord) {
                if let Some(bracket) = previous {
                    check_chord(bracket, secant)?;
                }
            }
            return Ok(());
        }
        for u in step_roots(p, middle, right, m)? {
            if u == 0. && left == 0. {
                continue;
            }
            // Derivatives in normalized time. Endpoint slopes differ
            // from the secant by +/- p.a. A turn or at least 50%
            // variation makes the bracket unreliable near an extremum.
            let slope = 2. * p.a * u + p.b;
            if !direction.matches(slope) {
                continue;
            }
            let slew = checked_slew(slope, h)?;
            self.span.check(p, right, slope, atol)?;
            if matches!(midpoint, Midpoint::Chord) {
                if let Some(adjacent) = previous {
                    check_chord(secant, adjacent)?;
                }
            }
            if !dv.is_finite() || p.a.abs() >= 0.5 * dv.abs() {
                return Err(CrossingUnresolved(
                    "grazing threshold crossing (inconsistent endpoint slopes)",
                ));
            }
            if u == 1. && right == 0. {
                self.knot_slope = Some(slew);
            }
            self.value = if u == 1. { b } else { a + u * h };
            self.crossing = Some(midpoint.crossing_seed(a, b, u, -h / slope)?);
            break;
        }
        Ok(())
    }
}

#[test]
fn inductive_feed_inherits_bias_at_first_step_trigger() -> Result<()> {
    use crate::{parse_netlist, Config, Method, Simulator};
    let c = parse_netlist(
        "* forced current with a biased return
Iin 0 feed PWL(0 0 10n -1m)
L1 feed out 1u
R1 out bias 1k
Vbias bias 0 0.1
Vramp ramp 0 PWL(0 0 20n 1)",
    )?;
    let feed = c.node("feed").unwrap();
    let trigger = CrossingSpec::new(feed, -0.0016, CrossingDirection::Falling);
    let mut target = CrossingSpec::new(c.node("ramp").unwrap(), 0.3, CrossingDirection::Rising);
    target.terms.push((c.node("bias").unwrap(), -1.));
    let run = |osdi_workers| -> Result<_> {
        let config = Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: 1e-9,
            max_step: 1e-9,
            osdi_workers,
            ..Default::default()
        };
        let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
        assert!((sim.voltage(feed) - 0.1).abs() < 1e-12);
        sim.jump()?;
        assert!(sim.voltage(feed).abs() < 1e-12);
        let tape = AdjointTape::record(&mut sim, 9e-9)?;
        let params = [TransientParameter::Primitive("vbias".into())];
        let delay = tape.delay_gradient(&trigger, &target, &params, osdi_workers)?;
        // Vfeed = Vbias + L I' + R I. The target moves by 20 ns/V
        // and the falling feed crosses 10 ns/V later.
        assert!((delay.time - (8e-9 - 16e-12)).abs() < 1e-18);
        let bias = delay.parameters[0].derivative;
        assert!((bias - 10e-9).abs() < 1e-18, "{bias:e}");
        Ok([delay.time, bias].map(f64::to_bits))
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn sign_change_survives_root_rounding_above_one() {
    let p = Quadratic::through(-1., -0.71, 1e-18, GAMMA);
    assert_eq!(step_roots(p, -0.71, 1e-18, GAMMA).unwrap(), [1.]);
}

#[test]
fn sign_change_rounding_across_stage_counts_once() {
    let p = Quadratic::through(-1., -1e-18, 0.01, GAMMA);
    let roots = step_roots(p, -1e-18, 0.01, GAMMA).unwrap();
    assert_eq!(roots.len(), 1);
    assert!((roots[0] - GAMMA).abs() < 1e-15);
}

impl AdjointTape {
    /// Differentiate a simple crossing on the recorded, fixed mesh. Each step
    /// owns (start, end], so an endpoint uses the incoming slope exactly once.
    /// Short steps can establish guard resolution across a monotone edge.
    /// With no parameters, an exact touch of a prescribed voltage does
    /// not count toward the requested crossing occurrence.
    pub fn crossing_gradient(
        &self,
        crossing: &CrossingSpec,
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<TimingSensitivity> {
        self.timing_gradient(None, crossing, params, workers)
    }

    /// Target time minus trigger time. Both occurrences are counted independently
    /// from the tape start. Their signed weights share a single reverse sweep.
    pub fn delay_gradient(
        &self,
        trigger: &CrossingSpec,
        target: &CrossingSpec,
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<TimingSensitivity> {
        self.timing_gradient(Some(trigger), target, params, workers)
    }

    fn timing_gradient(
        &self,
        trigger: Option<&CrossingSpec>,
        target: &CrossingSpec,
        params: &[TransientParameter],
        workers: usize,
    ) -> Result<TimingSensitivity> {
        let mut rhs = vec![vec![0.; self.injectable.len()]; self.biases.len()];
        let mut jumps = self.jump_adjoints()?;
        let target_spec = target;
        let trigger_spec = trigger;
        let nominal = params.is_empty();
        let target = self.seed_crossing(target, 1., &mut rhs, &mut jumps, nominal)?;
        let trigger = trigger
            .map(|spec| self.seed_crossing(spec, -1., &mut rhs, &mut jumps, nominal))
            .transpose()?;
        let time = target.time - trigger.as_ref().map_or(0., |p| p.time);
        let mut margins = Vec::new();
        if nominal && workers > 0 {
            return Ok(TimingSensitivity {
                time,
                parameters: Vec::new(),
                margins,
            });
        }
        // A zero time seed cannot measure whether a jump survives a draw.
        // Differentiate each guard separately, before delay cancellation.
        for (spec, point) in
            std::iter::once((target_spec, &target)).chain(trigger_spec.zip(trigger.as_ref()))
        {
            for jump in &point.jumps {
                for (i, &margin) in jump.voltage.iter().enumerate() {
                    let mut voltage = vec![vec![0.; self.injectable.len()]; self.biases.len()];
                    let mut limits = self.jump_adjoints()?;
                    jump.seed(spec, i == 1, &mut voltage, &mut limits)?;
                    let gradient =
                        self.derivatives_with_halves(voltage, params, workers, None, limits)?;
                    margins.push((margin, gradient));
                }
            }
        }
        // Combine the signed seeds before factoring a shared half-step.
        let (half, extra) = match (target.half, trigger.and_then(|p| p.half)) {
            (Some(mut a), Some(b)) if a.step == b.step => {
                for (x, y) in a.lambda.iter_mut().zip(b.lambda) {
                    *x += y;
                }
                (Some(a), None)
            }
            pair => pair,
        };
        let parameters = self.derivatives_with_halves(
            rhs,
            params,
            workers,
            half.into_iter().chain(extra),
            jumps,
        )?;
        Ok(TimingSensitivity {
            time,
            parameters,
            margins,
        })
    }

    pub(super) fn seed_crossing(
        &self,
        spec: &CrossingSpec,
        sign: f64,
        rhs: &mut [Vec<f64>],
        projections: &mut JumpAdjoints,
        nominal: bool,
    ) -> Result<CrossingPoint<'_>> {
        if spec.occurrence == 0
            || !spec.threshold.is_finite()
            || spec.terms.is_empty()
            || spec
                .terms
                .iter()
                .any(|&(n, w)| !w.is_finite() || (n != GROUND && n.0 >= self.injectable.len()))
        {
            return Err(error("invalid crossing specification"));
        }
        let guard = |x: &[f64]| {
            spec.terms
                .iter()
                .map(|&(n, w)| w * voltage(x, n))
                .sum::<f64>()
                - spec.threshold
        };
        let middle_guard = |i: usize| {
            let (kind, stage, _) = &self.dense[i];
            if matches!(kind, Midpoint::TrBdf2) {
                guard(&self.biases[self.steps[i].endpoint - 1].x)
            } else {
                guard(stage)
            }
        };
        const TURN: &str = "grazing crossing at transient boundary";
        let mut missing = "requested transient crossing not found";
        let mut remaining = spec.occurrence;
        let mut jumps = Vec::new();
        let mut start = 0;
        let mut left = guard(&self.biases[start].x);
        let mut previous = None;
        let mut span = CrossingSpan::default();
        for (index, step) in self.steps.iter().enumerate() {
            if let Some(first) = self.outgoing.get(&index) {
                let outgoing = guard(first);
                if outgoing != left {
                    if index > 0 && left.abs().min(outgoing.abs()) <= self.atol {
                        return Err(CrossingUnresolved("grazing crossing at a source jump"));
                    }
                    // A strict straddle moves with the fixed source corner.
                    // It contributes a time but no voltage seed, including
                    // when it is one end of a delay measurement.
                    if index > 0
                        && left.signum() != outgoing.signum()
                        && spec.direction.matches(outgoing - left)
                    {
                        jumps.push(JumpMargin {
                            parent: start,
                            voltage: [left.abs(), outgoing.abs()],
                        });
                        remaining -= 1;
                        if remaining == 0 {
                            return Ok(CrossingPoint {
                                time: self.biases[start].t,
                                headroom_s: None,
                                jumps,
                                half: None,
                            });
                        }
                    }
                    left = outgoing;
                    previous = None;
                    span = CrossingSpan::default();
                }
            }
            let end = step.endpoint;
            let midpoint = self.dense[index].0;
            let m = midpoint.fraction();
            let middle = middle_guard(index);
            let right = guard(&self.biases[end].x);
            let p = Quadratic::through(left, middle, right, m);
            span.observe(p, right)?;
            let dv = right - left;
            let secant = (step.h, dv / step.h);
            if matches!(midpoint, Midpoint::Chord) && left == 0. && right == 0. {
                return Err(CrossingUnresolved(
                    "grazing crossing on a flat chord (refine the mesh or use TR-BDF2 interior samples)",
                ));
            }
            // A double root can round to a negative discriminant. Do not
            // silently jump over that contact to a later simple crossing.
            if p.a != 0. && p.grazing(self.atol) {
                return Err(CrossingUnresolved(
                    "grazing crossing at a transient extremum",
                ));
            }
            // Check the joint before searching for roots. A perturbation of
            // an unresolved extremum can add two roots or remove both, even
            // when neither adjacent polynomial has a root at the joint.
            let next = self.steps.get(index + 1);
            let mut outgoing_rate = None;
            if right.abs() <= self.atol {
                if let Some(next) = next {
                    let first = self.outgoing.get(&(index + 1)).map_or(right, |x| guard(x));
                    if first != right {
                        return Err(CrossingUnresolved("grazing crossing at a source jump"));
                    }
                    let q = Quadratic::through(
                        first,
                        middle_guard(index + 1),
                        guard(&self.biases[next.endpoint].x),
                        self.dense[index + 1].0.fraction(),
                    );
                    let incoming = checked_slew(2. * p.a + p.b, step.h)?;
                    let rate = checked_slew(q.b, next.h)?;
                    if rate.signum() != incoming.signum() {
                        // A prescribed voltage that touches the threshold exactly
                        // does not change sides. For nominal timing we can keep
                        // looking, but a perturbation may create or remove edges.
                        if !nominal || right != 0. || !spec.prescribed_voltage(&self.circuit) {
                            return Err(CrossingUnresolved(TURN));
                        }
                        missing = TURN;
                    }
                    outgoing_rate = Some(rate);
                }
            }
            for u in step_roots(p, middle, right, m)? {
                if u == 0. && p.c == 0. {
                    continue;
                }
                let slope = 2. * p.a * u + p.b;
                if !spec.direction.matches(slope) {
                    continue;
                }
                let slew = checked_slew(slope, step.h)?;
                if u == 1. && right == 0. {
                    if let Some(rate) = outgoing_rate {
                        if slew.signum() != rate.signum() {
                            continue;
                        }
                        check_corner(slew, rate)?;
                    }
                }
                if matches!(midpoint, Midpoint::Chord) {
                    if let Some(adjacent) = previous {
                        check_chord(secant, adjacent)?;
                    }
                    if let Some(next) = next {
                        let first = self.outgoing.get(&(index + 1)).map_or(right, |x| guard(x));
                        let dv = guard(&self.biases[next.endpoint].x) - first;
                        check_chord(secant, (next.h, dv / next.h))?;
                    }
                }
                // A TR-BDF2 stage can resolve two simple roots even at equal
                // endpoint voltages. For reconstructed midpoints reject turns
                // and limited corrections just as in observe_crossing.
                if !matches!(midpoint, Midpoint::TrBdf2) && p.a.abs() >= 0.5 * dv.abs() {
                    return Err(CrossingUnresolved(
                        "grazing crossing (inconsistent endpoint slopes)",
                    ));
                }
                let mut edge = span;
                edge.check(p, right, slope, self.atol)?;
                let mut last = right;
                for i in index + 1..self.steps.len() {
                    if edge.pending.is_none() {
                        break;
                    }
                    if self.outgoing.get(&i).is_some_and(|x| guard(x) != last) {
                        return Err(CrossingSpan::GRAZING);
                    }
                    let y = guard(&self.biases[self.steps[i].endpoint].x);
                    let q =
                        Quadratic::through(last, middle_guard(i), y, self.dense[i].0.fraction());
                    edge.observe(q, y)?;
                    last = y;
                }
                edge.finish()?;
                remaining -= 1;
                if remaining > 0 {
                    continue;
                }
                // dt/dx_j = -L_j(u) * dg/dx / (dg/dt). Accumulate even
                // when both crossings use the same step or share an endpoint.
                let seed = midpoint.crossing_seed(
                    self.biases[start].t,
                    self.biases[end].t,
                    u,
                    -sign * step.h / slope,
                )?;
                let half = self.scatter_crossing(index, spec, seed, rhs, projections)?;
                let time = if u == 1. {
                    self.biases[end].t
                } else {
                    self.biases[start].t + u * step.h
                };
                // Around the root, g(u+d) = slope*d + a*d². The voltage
                // headroom to its vertex is slope²/(4|a|). Divide by the
                // physical slew |slope|/h to compare directly with jitter.
                let headroom_s = if p.a == 0. {
                    f64::INFINITY
                } else {
                    0.25 * step.h * (slope / p.a).abs()
                };
                return Ok(CrossingPoint {
                    time,
                    headroom_s: Some(headroom_s),
                    jumps,
                    half,
                });
            }
            previous = Some(secant);
            start = end;
            left = right;
        }
        Err(CrossingUnresolved(missing))
    }

    fn scatter_crossing(
        &self,
        index: usize,
        spec: &CrossingSpec,
        seed: CrossingSeed,
        rhs: &mut [Vec<f64>],
        projections: &mut JumpAdjoints,
    ) -> Result<Option<HalfStep<'_>>> {
        let start_of = |i: usize| self.steps[..i].last().map_or(0, |s| s.endpoint);
        let end = self.steps[index].endpoint;
        let start = start_of(index);
        let [left, mid, right] = seed.weights;
        let first = projections
            .points
            .get_mut(&start)
            .map_or(&mut rhs[start], |p| &mut p.rhs);
        spec.add_seed(first, left)?;
        spec.add_seed(&mut rhs[end], right)?;
        // History before the tape is fixed. The previous accepted endpoint
        // can itself follow a TR-BDF2 stage, so count steps, not samples.
        if let Some((_, w)) = seed.older {
            let older = index.checked_sub(1).map(start_of);
            // correct_midpoint limits each row separately. A moving
            // reference can hide a clipped row in an otherwise smooth
            // guard. Its unrestricted history weights would be wrong.
            for &(node, weight) in &spec.terms {
                if node == GROUND || weight == 0. || w == 0. {
                    continue;
                }
                let a = self.biases[start].x[node.0];
                let b = self.biases[end].x[node.0];
                let chord = 0.5 * (a + b);
                let limit = 0.25 * (b - a).abs();
                let stage = self.dense[index].1[node.0];
                let flat = a == b && older.is_some_and(|k| self.biases[k].x[node.0] != a);
                if (flat || stage != chord) && (stage == chord - limit || stage == chord + limit) {
                    return Err(CrossingUnresolved(
                        "grazing crossing on a limited dense midpoint",
                    ));
                }
            }
            if let Some(older) = older {
                spec.add_seed(&mut rhs[older], w)?;
            }
        }
        match seed.midpoint {
            Midpoint::TrBdf2 => spec.add_seed(&mut rhs[end - 1], mid)?,
            Midpoint::Half { alpha, flow } if mid != 0. => {
                let mut half = self.half_step(index, start, alpha, flow);
                spec.add_seed(&mut half.lambda, mid)?;
                return Ok(Some(half));
            }
            _ => {}
        }
        Ok(None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{brent, parse_netlist, Config, Method, Simulator};

    const METHODS: [Method; 5] = [
        Method::TrBdf2,
        Method::BackwardEuler,
        Method::Trapezoidal,
        Method::SpiceTrap,
        Method::Gear2,
    ];
    const STOP: f64 = 0.84e-9;
    const NOMINAL: [f64; 5] = [16e-6, 1e-14, 2000., 90e-15, 650.];
    const AXES: [&str; 5] = ["m1.w", "d1.is", "r1", "c1", "rg"];

    fn grids() -> impl Iterator<Item = (Method, bool)> {
        // Adaptive Euler solves a half-step and adaptive SpiceTrap uses
        // history. Their fixed-step variants both interpolate chords.
        METHODS
            .into_iter()
            .map(|m| (m, false))
            .chain([(Method::BackwardEuler, true), (Method::SpiceTrap, true)])
    }

    fn inverter(
        [width, saturation, load, cap, gate]: [f64; 5],
        method: Method,
        adaptive: bool,
        osdi_workers: usize,
    ) -> Result<Simulator> {
        let c = parse_netlist(&format!(
            "* Diode-clamped NMOS inverter with an RC input
Vdd dd 0 1.2
Vin in 0 PWL(0 0 0.65n 1.2)
Rg in g {gate}
Cg g 0 100f
M1 out g 0 0 n W={width} L=1u
.model n NMOS(level=1 kp=130u vto=0.36 lambda=0.04)
D1 out 0 {saturation} 0.026
R1 dd out {load}
C1 out 0 {cap}"
        ))?;
        Simulator::new(
            c,
            Config {
                method,
                adaptive,
                initial_step: 12e-12,
                max_step: 12e-12,
                atol: if adaptive { 1e-9 } else { 1e-13 },
                rtol: if adaptive { 2e-4 } else { 1e-10 },
                osdi_workers,
                ..Default::default()
            },
            vec![],
            true,
        )
    }

    fn timings(tape: &AdjointTape, workers: usize) -> Result<[TimingSensitivity; 2]> {
        let node = |name| tape.circuit.node(name).unwrap();
        let trigger = CrossingSpec::new(node("g"), 0.54, CrossingDirection::Rising);
        let mut target = CrossingSpec::new(node("out"), 0., CrossingDirection::Falling);
        target.terms.push((node("dd"), -0.3));
        let params = AXES.map(|name| TransientParameter::Primitive(name.into()));
        Ok([
            tape.crossing_gradient(&target, &params, workers)?,
            tape.delay_gradient(&trigger, &target, &params, workers)?,
        ])
    }

    #[test]
    fn inverter_crossing_and_delay_richardson() -> Result<()> {
        for (method, adaptive) in grids() {
            let tape = AdjointTape::record(&mut inverter(NOMINAL, method, adaptive, 1)?, STOP)?;
            let result = timings(&tape, 1)?;
            // Rebuild and rebias each perturbation. Freeze the accepted stencils
            // and independently bracket both edges on the forward dense output.
            let forward = |values| -> Result<_> {
                let mut sim = inverter(values, method, adaptive, 1)?;
                let gate = sim.circuit.node("g").unwrap();
                let out = sim.circuit.node("out").unwrap();
                let dd = sim.circuit.node("dd").unwrap();
                let mut trigger = None;
                for step in &tape.steps {
                    let end = tape.biases[step.endpoint].t;
                    let s = sim.frozen_adjoint_step(end, step.method)?;
                    let rising = |u| s.node_at(gate, u) - 0.54;
                    let falling = |u| s.node_at(out, u) - 0.3 * s.node_at(dd, u);
                    if rising(0.) < 0. && rising(1.) >= 0. {
                        let nominal = result[0].time - result[1].time;
                        assert!(
                            s.start < nominal && nominal < s.end,
                            "{method:?} changed trigger bracket"
                        );
                        trigger = Some(s.time_at(brent(0., 1., 1e-14, rising)?));
                    }
                    if falling(0.) > 0. && falling(1.) <= 0. {
                        let nominal = result[0].time;
                        assert!(
                            s.start < nominal && nominal < s.end,
                            "{method:?} changed target bracket, nominal {nominal:e} vs {:e}..{:e}",
                            s.start,
                            s.end
                        );
                        let time = s.time_at(brent(0., 1., 1e-14, falling)?);
                        return Ok([time, time - trigger.expect("input crosses first")]);
                    }
                }
                panic!("{method:?} missed the output edge")
            };
            for (s, reference) in result.iter().zip(forward(NOMINAL)?) {
                assert!(
                    (s.time / reference - 1.).abs() < 1e-9,
                    "{method:?} {} vs {reference}",
                    s.time
                );
            }
            let mut worst = 0_f64;
            for (i, name) in AXES.iter().enumerate() {
                let central = |h: f64| -> Result<_> {
                    let mut hi = NOMINAL;
                    let mut lo = NOMINAL;
                    hi[i] += h;
                    lo[i] -= h;
                    let (p, m) = (forward(hi)?, forward(lo)?);
                    Ok([0, 1].map(|j| (p[j] - m[j]) / (hi[i] - lo[i])))
                };
                // Stay on the same polynomial even on the short adaptive steps.
                let h = NOMINAL[i] * if adaptive { 1e-5 } else { 1e-3 };
                let (coarse, fine) = (central(h)?, central(0.5 * h)?);
                for (j, s) in result.iter().enumerate() {
                    let fd = (4. * fine[j] - coarse[j]) / 3.;
                    let adj = s.parameters[i].derivative;
                    let relative = ((adj - fd) / fd).abs();
                    assert!(
                        relative <= 1e-6,
                        "{method:?} {name} [{j}] {adj:e} vs {fd:e}, error {relative:e}"
                    );
                    worst = worst.max(relative);
                }
            }
            eprintln!(
                "{method:?} adaptive={adaptive} inverter worst Richardson relative error {worst:e}"
            );
        }
        Ok(())
    }

    #[test]
    fn tral_nonlinear_crossing_and_delay_central_differences() -> Result<()> {
        for (method, adaptive) in grids() {
            for certify in [false, true] {
                check_tral_edges(method, adaptive, certify)?;
            }
        }
        Ok(())
    }

    fn check_tral_edges(method: Method, adaptive: bool, certify: bool) -> Result<()> {
        use crate::adjoint::{ParamScope, ScopedParam};
        use crate::{linear::Backend, CircuitBuilder, Source, TralConfig};

        const H: f64 = 1. / 131072.;
        const END: f64 = 24. * H;
        const R: f64 = 256.;
        const Q: f64 = 1. / 1048576.;
        let case = format!("{method:?} adaptive={adaptive} certify={certify}");
        let params = [
            TransientParameter::Primitive("r1".into()),
            TransientParameter::Osdi(ScopedParam {
                instance: 0,
                name: "qcoef".into(),
                scope: ParamScope::Model,
                step: Q * 1e-3,
            }),
        ];
        let build = |[r, qcoef]: [f64; 2]| -> Result<_> {
            // The only storage is the native Q(v) = qcoef * v².
            let mut b = CircuitBuilder::with_mock_model("quadratic")?;
            // Resolve the Gear predictor's first correction on native
            // steps. Keep the ramp small enough to certify latent ones.
            b.set_newton_tolerances(5e-6, 1e-14, 1e-10)?;
            let input = b.node("in");
            let out = b.node("out");
            b.voltage(input, GROUND, Source::Pwl(vec![(0., 1.), (END, 1.01)]));
            b.resistor(input, out, r);
            b.record_sens_primitive("r1", 'r', None);
            b.resistor(out, GROUND, R);
            b.add_osdi_instance(
                "quadratic",
                &[("qcoef".into(), qcoef)],
                &[],
                &[],
                &[out, GROUND],
                27.,
            )?;
            let config = Config {
                method,
                adaptive,
                backend: Backend::Sparse,
                initial_step: H,
                max_step: H,
                rtol: 1e-3,
                tral: Some(TralConfig {
                    certify,
                    rho_v: 5e-3,
                    max_latent_steps: if certify { 1 } else { 5 },
                    ..Default::default()
                }),
                ..Default::default()
            };
            Ok((Simulator::new(b.build()?, config, vec![], true)?, out))
        };
        let (mut sim, out) = build([R, Q])?;
        let tape = AdjointTape::record(&mut sim, END)?;
        assert!(sim.tral_stats().latent_hits > 0);
        if certify {
            assert!(sim.tral_stats().certify_evals > 0);
            assert_eq!(sim.tral_stats().defect_wakes, 0);
        }
        // Fix both levels inside distinct latent steps. Trap and
        // adaptive Euler then require two independent affine solves.
        let [trigger, target] = [9, 15].map(|i| {
            let start = tape.steps[i - 1].endpoint;
            let end = tape.steps[i].endpoint;
            assert_eq!(tape.steps[i].method, method);
            assert!(!tape.stages[end - 1].tral.is_empty(), "{case}");
            if method == Method::Trapezoidal || (method == Method::BackwardEuler && adaptive) {
                assert!(matches!(tape.dense[i].0, Midpoint::Half { .. }), "{case}");
                assert!(!tape.dense[i].2.is_empty(), "{case}");
                if !certify {
                    // The parent also needs the affine history correction.
                    assert!(!tape.stages[start - 1].tral.is_empty(), "{case}");
                }
            }
            let left = tape.biases[start].x[out.0];
            let right = tape.biases[end].x[out.0];
            CrossingSpec::new(out, 0.5 * (left + right), CrossingDirection::Rising)
        });
        let results = [
            tape.crossing_gradient(&target, &params, 1)?,
            tape.delay_gradient(&trigger, &target, &params, 1)?,
        ];
        // Rebuild and rebias each perturbation. Ordinary steps must
        // keep the same mesh and anchors up to both bracketed roots.
        let forward = |values| -> Result<_> {
            let (mut sim, out) = build(values)?;
            let mut steps = tape.steps.iter();
            let mut edge = |level: f64, nominal: f64| -> Result<f64> {
                for step in steps.by_ref() {
                    let (s, _) = sim.step(END)?;
                    assert_eq!(s.end, tape.biases[step.endpoint].t);
                    assert_eq!(s.method, step.method);
                    assert_eq!(
                        sim.has_latent_tral_anchor(),
                        !tape.stages[step.endpoint - 1].tral.is_empty()
                    );
                    let guard = |u| s.node_at(out, u) - level;
                    if guard(0.) < 0. && guard(1.) > 0. {
                        assert!(s.start < nominal && nominal < s.end);
                        return Ok(s.time_at(brent(0., 1., 1e-14, guard)?));
                    }
                }
                panic!("{case} missed crossing at {level:e}")
            };
            let start = edge(trigger.threshold, results[0].time - results[1].time)?;
            let end = edge(target.threshold, results[0].time)?;
            Ok([end, end - start])
        };
        for (result, time) in results.iter().zip(forward([R, Q])?) {
            assert!((result.time / time - 1.).abs() <= 1e-9, "{case}");
        }
        let mut worst = 0_f64;
        // R also shifts the DC bias, so it needs a smaller relative step.
        for (i, h) in [R * 5e-7, Q * 2e-4].into_iter().enumerate() {
            for delta in [h, 0.5 * h] {
                let mut hi = [R, Q];
                let mut lo = hi;
                hi[i] += delta;
                lo[i] -= delta;
                let (p, m) = (forward(hi)?, forward(lo)?);
                for (j, result) in results.iter().enumerate() {
                    let fd = (p[j] - m[j]) / (hi[i] - lo[i]);
                    let adj = result.parameters[i].derivative;
                    let rel = ((adj - fd) / fd).abs();
                    let axis = ["r1", "qcoef"][i];
                    let measure = ["crossing", "delay"][j];
                    assert!(
                        rel <= 1e-6,
                        "{case} {measure} {axis} h={delta:e} {adj:e} vs {fd:e}, error {rel:e}"
                    );
                    worst = worst.max(rel);
                }
            }
        }
        eprintln!("{case} worst TRAL relative error {worst:e}");
        Ok(())
    }

    fn bits(results: &[TimingSensitivity; 2]) -> Vec<u64> {
        results
            .iter()
            .flat_map(|s| std::iter::once(s.time).chain(s.parameters.iter().map(|p| p.derivative)))
            .map(f64::to_bits)
            .collect()
    }

    #[test]
    fn crossing_and_delay_zero_ulp() -> Result<()> {
        for (method, adaptive) in grids() {
            let run = |workers| {
                let tape =
                    AdjointTape::record(&mut inverter(NOMINAL, method, adaptive, workers)?, STOP)?;
                timings(&tape, workers).map(|s| bits(&s))
            };
            let serial = run(1)?;
            if method == Method::TrBdf2 {
                // Recorded at 03f21441, time then AXES for each objective.
                assert_eq!(
                    serial,
                    [
                        0x3e09e637ecdc4697,
                        0xbf0051aa54afb12d,
                        0xc0790394226dcbac,
                        0xbd4c608f17287829,
                        0x4091251954140e60,
                        0x3d43c190cf342a9c,
                        0x3dfb3fe2f56130be,
                        0xbf0051aa54afb12d,
                        0xc0790394226dcbac,
                        0xbd4c608f17287829,
                        0x4091251954140e60,
                        0x3d27ffcf0a2230b9,
                    ]
                );
            }
            assert_eq!(serial, run(4)?, "{method:?} adaptive={adaptive}");
        }
        Ok(())
    }

    #[test]
    fn repeated_edges_share_one_step_and_track_the_reference() -> Result<()> {
        let c = parse_netlist("Vin in 0 PWL(0 0 4 4 8 0 12 4)\nVref ref 0 0.5")?;
        let edge = |weight| CrossingSpec {
            terms: vec![
                (c.node("in").unwrap(), 1.),
                (c.node("ref").unwrap(), weight),
            ],
            threshold: 1.,
            direction: CrossingDirection::Rising,
            occurrence: 2,
        };
        let params = [TransientParameter::Primitive("vref".into())];
        for method in METHODS {
            let config = Config {
                method,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            let mut sim = Simulator::new(c.clone(), config, vec![], true)?;
            let tape = AdjointTape::record(&mut sim, 12.)?;
            // Both edges lie on [9, 10]. The ramp rises by one volt per second.
            let target = tape.crossing_gradient(&edge(-1.), &params, 1)?;
            let delay = tape.delay_gradient(&edge(-0.5), &edge(-1.), &params, 1)?;
            assert!((target.time - 9.5).abs() < 1e-13, "{method:?}");
            assert!((delay.time - 0.25).abs() < 1e-13, "{method:?}");
            assert!(
                (delay.parameters[0].derivative - 0.5).abs() < 1e-13,
                "{method:?}"
            );
        }
        Ok(())
    }

    #[test]
    fn jump_voltage_margins_use_correlated_draws_at_each_limit() -> Result<()> {
        let c = parse_netlist(
            "* at 1 s the feed jumps from R to R - L
I1 0 e PWL(0 1 1 1 2 0)
L1 e x 0.1
R1 x 0 1",
        )?;
        let e = c.node("e").unwrap();
        let config = Config {
            method: Method::TrBdf2,
            adaptive: false,
            initial_step: 0.25,
            max_step: 0.25,
            ..Default::default()
        };
        let tape = AdjointTape::record(&mut Simulator::new(c, config, vec![], true)?, 2.)?;
        let params = ["r1", "l1"].map(|p| TransientParameter::Primitive(p.into()));
        let edge = |v| CrossingSpec::new(e, v, CrossingDirection::Falling);
        let draws = [[(0, 0.004)], [(1, 0.004)]];
        let target = edge(0.905);
        // Independent 4 mV shifts give 5.66 mV rms at the outgoing
        // limit. Equal correlated shifts cancel in R - L.
        let timing = || tape.crossing_gradient(&target, &params, 1);
        assert!(timing()?.project(&draws, None).is_err());
        let common = [vec![1., 1.], vec![1., 1.]];
        let stable = timing()?.project(&draws, Some(&common))?;
        assert_eq!((stable.output, stable.variance), (1., 0.));
        let (time, gradient) = tape.objective_gradient(
            crate::adjoint::TransientObjective::Crossing {
                node: e,
                threshold: target.threshold,
                direction: target.direction,
            },
            &params,
            1,
        )?;
        assert_eq!(time, stable.output);
        assert!(gradient.iter().all(|p| p.derivative == 0.));
        // L alone cannot move the incoming limit, even with 10 mV rms.
        tape.crossing_gradient(&edge(0.995), &params, 1)?
            .project(&[[(1, 0.01)]], None)?;
        // Identical delay endpoints cancel in time, but both must exist.
        let delay = tape.delay_gradient(&target, &target, &params, 1)?;
        assert!(delay.project(&draws, None).is_err());
        Ok(())
    }

    #[test]
    fn jump_contacts_from_either_side_reject_both_limits_within_one_ulp() -> Result<()> {
        for sign in [1., -1.] {
            let c = parse_netlist(&format!(
                "* two opposing jumps with a nonzero bias
I1 0 e PWL(0 0 1 0 2 {sign} 3 {sign})
L1 e x 1
R1 x b 1
Vb b 0 4"
            ))?;
            let e = c.node("e").unwrap();
            let config = Config {
                method: Method::TrBdf2,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            let tape = AdjointTape::record(&mut Simulator::new(c, config, vec![], true)?, 3.)?;
            // The first jump lands on 4 + sign. The second leaves 4 + 2*sign.
            for limit in [
                tape.outgoing[&1][e.0],
                tape.biases[tape.steps[1].endpoint].x[e.0],
            ] {
                for level in [limit.next_down(), limit, limit.next_up()] {
                    for direction in [CrossingDirection::Rising, CrossingDirection::Falling] {
                        let spec = CrossingSpec::new(e, level, direction);
                        let err = tape.crossing_gradient(&spec, &[], 1).unwrap_err();
                        assert!(err.to_string().contains("grazing"), "{sign} {level} {err}");
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn grazing_and_corner_guards() -> Result<()> {
        let record = |c, method, stop| {
            let config = Config {
                method,
                adaptive: false,
                initial_step: 1.,
                max_step: 1.,
                ..Default::default()
            };
            AdjointTape::record(&mut Simulator::new(c, config, vec![], true)?, stop)
        };
        let c = parse_netlist(
            "* Flat interval, unresolved slew, sharp corner and turning contact
Vflat flat 0 1
Vslow slow 0 PWL(0 0 2 2e-10)
Vkink kink 0 PWL(0 0 1 1 2 3)
Vturn turn 0 PWL(0 0 1 1 2 0)",
        )?;
        for method in METHODS {
            let tape = record(c.clone(), method, 2.)?;
            for (name, threshold, reason) in [
                ("flat", 1., "grazing"),
                ("slow", 5e-11, "grazing"),
                ("kink", 1., "corner"),
                ("turn", 1., "grazing"),
            ] {
                let edge =
                    CrossingSpec::new(c.node(name).unwrap(), threshold, CrossingDirection::Either);
                let err = tape.crossing_gradient(&edge, &[], 1).unwrap_err();
                assert!(err.to_string().contains(reason), "{method:?} {name} {err}");
            }
        }
        // Integrating the ramp gives v(t) = (t - 1/2)^2. The two
        // endpoints are clear of the threshold but the vertex touches it.
        let c = parse_netlist("C1 out 0 1\nI1 0 out PWL(0 -1 1 1)\n.ic v(out)=0.25")?;
        let tangent = CrossingSpec::new(c.node("out").unwrap(), 0., CrossingDirection::Either);
        for method in [Method::TrBdf2, Method::Trapezoidal] {
            let tape = record(c.clone(), method, 1.)?;
            let err = tape.crossing_gradient(&tangent, &[], 1).unwrap_err();
            assert!(err.to_string().contains("grazing"), "{method:?} {err}");
        }
        Ok(())
    }
}
