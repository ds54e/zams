//! Implicit differentiation of threshold times on the recorded dense trajectory.
use super::{
    AdjointTape, CrossingSeed, DcMismatchDerivative, Measurement, Midpoint, TransientMismatch,
    TransientParameter,
};
use crate::{error, voltage, Method, Node, Quadratic, Result, GAMMA, GROUND};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CrossingDirection {
    Rising,
    Falling,
    Either,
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

pub(super) struct CrossingPoint {
    pub time: f64,
    /// Time shift whose linearized voltage reaches the local extremum.
    pub headroom_s: f64,
}

impl CrossingSpec {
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
}

impl TimingSensitivity {
    /// Project onto draw columns as in [AdjointTape::mismatch_projected].
    /// The nominal output is the measured time, independent of its linearization.
    pub fn project(
        self,
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
    ) -> Result<TransientMismatch> {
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

// Keep exact sample zeros at their recorded fractions. In particular,
// roundoff in the quadratic formula could otherwise push u = 1 off the step.
// For a known root r > 0 the other root is c / (a*r) by Vieta's formula.
fn step_roots(p: Quadratic, middle: f64, right: f64, m: f64) -> Result<Vec<f64>> {
    if ![p.a, p.b, p.c].iter().all(|v| v.is_finite()) {
        return Err(error("non-finite crossing polynomial"));
    }
    if middle == 0. && right == 0. {
        if p.c == 0. {
            return Err(error("grazing crossing on a flat interval"));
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
    if other != 0. && correction.abs() >= 0.5 * slope.abs() {
        return Err(error(
            "grazing threshold crossing (inconsistent adjacent slopes)",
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
        let m = if matches!(midpoint, Midpoint::TrBdf2) {
            GAMMA
        } else {
            0.5
        };
        let h = b - a;
        let p = Quadratic::through(left, middle, right, m);
        if let Some(incoming) = self.knot_slope.take() {
            let outgoing = p.b / h;
            if !outgoing.is_finite() || (incoming - outgoing).abs() > 1e-10 * incoming.abs() {
                return Err(error("non-differentiable crossing at a waveform corner"));
            }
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
            if (direction == CrossingDirection::Rising && slope < 0.)
                || (direction == CrossingDirection::Falling && slope > 0.)
            {
                continue;
            }
            if !(slope / h).is_finite()
                || slope.abs() <= 16. * atol
                || (slope / h).abs() <= 1e-12
                || !dv.is_finite()
                || dv.abs() <= 16. * atol
            {
                return Err(error(
                    "grazing or non-finite threshold crossing (near-zero slope)",
                ));
            }
            if matches!(midpoint, Midpoint::Chord) {
                if let Some(adjacent) = previous {
                    check_chord(secant, adjacent)?;
                }
            }
            if p.a.abs() >= 0.5 * dv.abs() {
                return Err(error(
                    "grazing threshold crossing (inconsistent endpoint slopes)",
                ));
            }
            if u == 1. && right == 0. {
                self.knot_slope = Some(slope / h);
            }
            self.value = if u == 1. { b } else { a + u * h };
            // Differentiate the very same polynomial at fixed u.
            let mut weights = lagrange(u, m).map(|w| (-h / slope) * w);
            let mut older = None;
            let mid = weights[1];
            match midpoint {
                Midpoint::Chord => {
                    weights = [weights[0] + 0.5 * mid, 0., weights[2] + 0.5 * mid];
                }
                Midpoint::History(t) => {
                    // correct_midpoint subtracts a scaled difference
                    // of consecutive secants. A limited correction has
                    // a zero endpoint slope and was rejected above.
                    let k = 0.25 * h / (b - t);
                    let back = k * h / (a - t);
                    older = Some((t, -mid * back));
                    weights[0] += mid * (0.5 + k + back);
                    weights[1] = 0.;
                    weights[2] += mid * (0.5 - k);
                }
                Midpoint::TrBdf2 | Midpoint::Half { .. } => {}
            }
            if weights.iter().any(|w| !w.is_finite()) || older.is_some_and(|(_, w)| !w.is_finite())
            {
                return Err(error("non-finite crossing weight"));
            }
            self.crossing = Some(CrossingSeed {
                start: a,
                end: b,
                weights,
                older,
                midpoint,
            });
            break;
        }
        Ok(())
    }
}

#[test]
fn inductive_feed_inherits_bias_at_first_step_trigger() -> Result<()> {
    use crate::{parse_netlist, Config, Simulator};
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
    /// Differentiate a simple crossing on a fixed TR-BDF2 mesh. Each step
    /// owns (start, end], so an endpoint uses the incoming slope exactly once.
    /// A grazing crossing (|dg/dt| * h <= 16 * recorded atol) is ill-conditioned.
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
        let mut time = self.seed_crossing(target, 1., &mut rhs)?.time;
        if let Some(trigger) = trigger {
            time -= self.seed_crossing(trigger, -1., &mut rhs)?.time;
        }
        Ok(TimingSensitivity {
            time,
            parameters: self.derivatives(rhs, params, workers)?,
        })
    }

    pub(super) fn seed_crossing(
        &self,
        spec: &CrossingSpec,
        sign: f64,
        rhs: &mut [Vec<f64>],
    ) -> Result<CrossingPoint> {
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
        let guard = |i: usize| {
            spec.terms
                .iter()
                .map(|&(n, w)| w * voltage(&self.biases[i].x, n))
                .sum::<f64>()
                - spec.threshold
        };
        let mut remaining = spec.occurrence;
        let mut left = guard(0);
        for (index, step) in self.steps.iter().enumerate() {
            if step.method != Method::TrBdf2 {
                return Err(error("crossing sensitivity requires TR-BDF2"));
            }
            let end = step.endpoint;
            let middle = guard(end - 1);
            let right = guard(end);
            let p = Quadratic::through(left, middle, right, GAMMA);
            left = right;
            for u in step_roots(p, middle, right, GAMMA)? {
                if u == 0. && p.c == 0. {
                    continue;
                }
                // dg/du = h * dg/dt. Test in guard units before dividing.
                let slope = 2. * p.a * u + p.b;
                if (spec.direction == CrossingDirection::Rising && slope < 0.)
                    || (spec.direction == CrossingDirection::Falling && slope > 0.)
                {
                    continue;
                }
                if !slope.is_finite() || slope.abs() <= 16. * self.atol {
                    return Err(error("grazing crossing in transient sensitivity"));
                }
                if u == 1. && right == 0. {
                    if let Some(next) = self.steps.get(index + 1) {
                        if next.method != Method::TrBdf2 {
                            return Err(error("crossing sensitivity requires TR-BDF2"));
                        }
                        // The outgoing polynomial starts at zero. Its first
                        // nonzero coefficient gives the sign just after the join.
                        let j = next.endpoint;
                        let q = Quadratic::through(0., guard(j - 1), guard(j), GAMMA);
                        let outgoing = if q.b != 0. { q.b } else { q.a };
                        if !outgoing.is_finite() || outgoing == 0. {
                            return Err(error("grazing crossing at transient boundary"));
                        }
                        if outgoing.signum() != slope.signum() {
                            continue;
                        }
                    }
                }
                remaining -= 1;
                if remaining > 0 {
                    continue;
                }
                // dt/dx_j = -L_j(u) * dg/dx / (dg/dt). Accumulate even
                // when both crossings use the same step or share an endpoint.
                let scale = -sign * step.h / slope;
                for (row, basis) in rhs[end - 2..=end].iter_mut().zip(lagrange(u, GAMMA)) {
                    for &(node, weight) in &spec.terms {
                        if node != GROUND {
                            row[node.0] += scale * basis * weight;
                            if !row[node.0].is_finite() {
                                return Err(error("non-finite crossing weight"));
                            }
                        }
                    }
                }
                let time = if u == 1. {
                    self.biases[end].t
                } else {
                    self.biases[end - 2].t + u * step.h
                };
                // Around the root, g(u+d) = slope*d + a*d². The voltage
                // headroom to its vertex is slope²/(4|a|). Divide by the
                // physical slew |slope|/h to compare directly with jitter.
                let headroom_s = if p.a == 0. {
                    f64::INFINITY
                } else {
                    0.25 * step.h * (slope / p.a).abs()
                };
                return Ok(CrossingPoint { time, headroom_s });
            }
        }
        Err(error("requested transient crossing not found"))
    }
}
