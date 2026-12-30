use super::*;
use crate::integrate::{NortonObservation, ReplayedSlope};

/// The difference of the two dense polynomials is itself quadratic. Form it
/// from the three paired samples so common-mode motion cancels before fitting.
pub(super) struct Trace<'a> {
    pub step: &'a DenseStep,
    pub node: Node,
    reference: Node,
    pub poly: Quadratic,
}

impl<'a> Trace<'a> {
    pub fn new(step: &'a DenseStep, node: Node, reference: Node) -> Self {
        let poly = step.sample_polynomial(|x| x[node.0] - crate::voltage(x, reference));
        Self {
            step,
            node,
            reference,
            poly,
        }
    }

    pub fn at(&self, u: f64) -> f64 {
        self.step.sample_at(u).map_or_else(
            || self.poly.at(u),
            |x| x[self.node.0] - crate::voltage(x, self.reference),
        )
    }

    pub fn arc_ends(&self) -> impl Iterator<Item = f64> {
        let turn = -self.poly.b / (2. * self.poly.a);
        Some(turn)
            .filter(|u| *u > 0. && *u < 1.)
            .into_iter()
            .chain([1.])
    }

    pub fn root(&self, level: f64, left: f64, right: f64) -> Result<f64> {
        if level == self.at(left) {
            return Ok(left);
        }
        if level == self.at(right) {
            return Ok(right);
        }
        (Quadratic {
            c: self.poly.c - level,
            ..self.poly
        })
        .roots()
        .into_iter()
        .find(|u| *u >= left && *u <= right)
        .map_or_else(
            || crate::brent(left, right, 4. * f64::EPSILON, |u| self.at(u) - level),
            Ok,
        )
    }

    fn end_slope(&self) -> f64 {
        // Backward Euler uses the rate at the right endpoint for the
        // entire step. Its independently solved half step can make the
        // fitted quadratic overshoot that rate.
        let delta = if self.step.method == crate::Method::BackwardEuler {
            self.at(1.) - self.at(0.)
        } else {
            2. * self.poly.a + self.poly.b
        };
        delta / (self.step.end - self.step.start)
    }
}

// Differentiating a quadratic loses an order of accuracy. Limit the
// restart allowance to one percent even with a loose voltage tolerance.
fn slope_tolerance(rtol: f64, slope: f64, scale: f64) -> f64 {
    rtol.sqrt().min(0.01) * slope.abs().max(scale.abs())
}

impl NortonPort {
    // The interpolation error belongs to the step that delivered the
    // crossing. Its replay can be arbitrarily short near the left end.
    pub(in crate::bridge) fn replay_tolerance(&self, step: &DenseStep, rtol: f64) -> Option<f64> {
        let slope = self.slope?;
        let trace = Trace::new(step, self.node, self.ref_node);
        let excursion = 2. * trace.poly.a / (step.end - step.start);
        Some(slope_tolerance(rtol, slope, excursion))
    }

    pub(in crate::bridge) fn replay_slope(
        &self,
        step: &DenseStep,
        tolerance: f64,
    ) -> Option<ReplayedSlope> {
        let slope = self.slope?;
        let trace = Trace::new(step, self.node, self.ref_node);
        let h = step.end - step.start;
        let fitted = (2. * trace.poly.a + trace.poly.b) / h;
        let rate = trace.end_slope();
        (rate.is_finite() && tolerance.is_finite() && (fitted - slope).abs() <= tolerance)
            .then_some(ReplayedSlope {
                rate,
                tolerance: Some(tolerance),
            })
    }

    /// A jump can pass multiple thresholds at one time. Publish the settled
    /// value once and consume the entire jump, including an exact landing.
    pub(super) fn jump(&self, state: &mut NortonObservation, before: f64, v: f64) -> bool {
        // A charge projection can round a held voltage to an adjacent
        // float. Preserve the observed side only if no level was touched.
        let ulps = if state.replayed_slope.is_some() {
            32.
        } else {
            8.
        };
        if (before - v).abs() <= ulps * f64::EPSILON * before.abs().max(v.abs())
            && self.levels.partition_point(|&l| l < before.min(v))
                == self.levels.partition_point(|&l| l <= before.max(v))
        {
            return false;
        }
        state.slope_above = None;
        state.replayed_slope = None;
        let rising = v > before;
        let next = self
            .levels
            .partition_point(|&l| l < v || (rising && l == v));
        let changed = next != state.band && self.direction.accepts(next > state.band);
        state.band = next;
        changed
    }

    pub(super) fn triggers(
        &self,
        trace: &Trace<'_>,
        state: &mut NortonObservation,
        corner: bool,
        rtol: f64,
        include: impl Fn(f64) -> Result<bool>,
        mut emit: impl FnMut(f64) -> Result<()>,
    ) -> Result<()> {
        let p = trace.poly;
        if ![p.a, p.b, p.c].iter().all(|x| x.is_finite()) {
            return Err(error("non-finite differential Norton polynomial"));
        }
        let included = |u| include(trace.step.time_at(u));
        if let Some(slope) = self.slope {
            let threshold = (trace.step.end - trace.step.start) * slope;
            let start = p.b - threshold;
            let end = 2. * p.a + start;
            if !start.is_finite() || !end.is_finite() {
                return Err(error("non-finite normalized Norton slope"));
            }
            // Equality has no side. Carry the incoming side over a plateau,
            // and let its first strict outgoing side own a boundary crossing.
            let outgoing = if start == 0. { p.a } else { start };
            // A capacitive pad can keep its voltage while feedback steps
            // dv/dt. Compare one-sided rates in V/s across the restart. Only
            // bridge a small fitting mismatch while returning to the side
            // already delivered. Keep the original step's tolerance even
            // when the threshold is zero or an Euler restart has no curvature.
            let h = trace.step.end - trace.step.start;
            let approaching = state.replayed_slope.filter(|before| {
                let after = p.b / h;
                // A tag 3 checkpoint must finish its old hold with the
                // original rule to reproduce the peer's saved deadline.
                let tolerance = before
                    .tolerance
                    .unwrap_or_else(|| slope_tolerance(rtol, slope, before.rate));
                let chord = trace.step.method == crate::Method::BackwardEuler
                    && p.a.abs() <= 8. * f64::EPSILON * p.c.abs();
                (after - before.rate).abs() <= tolerance
                    && start != 0.
                    && state.slope_above.is_some_and(|old| {
                        (start > 0.) != old
                            && (p.a != 0. && (p.a > 0.) == old
                                || chord && (before.rate > slope) == old)
                    })
            });
            if let Some(before) = approaching {
                // Check continuity again until the solved endpoint catches
                // up. A partial observation cannot consume a future catch-up.
                if included(1.)? {
                    let rate = trace.end_slope();
                    state.replayed_slope =
                        (rate.is_finite() && rate != slope && (rate > slope) == (start > 0.))
                            .then_some(ReplayedSlope { rate, ..before });
                }
            } else if outgoing != 0. {
                state.replayed_slope = None;
                let above = outgoing > 0.;
                if state
                    .slope_above
                    .replace(above)
                    .is_some_and(|old| old != above)
                {
                    emit(0.)?;
                }
                if end != 0. && (end > 0.) != above {
                    let u = -start / (2. * p.a);
                    if included(u)? {
                        state.slope_above = Some(end > 0.);
                        emit(u)?;
                    }
                }
            }
        }
        if self.levels.is_empty() {
            return Ok(());
        }
        let mut left = 0.;
        for right in trace.arc_ends() {
            let begin = trace.at(left);
            let end = trace.at(right);
            let rising = end > begin;
            if end == begin {
                left = right;
                continue;
            }
            // A shortened prefix can land behind a published level. Keep
            // that band while catching up, but reconcile at a reversal.
            let lo = self.levels.partition_point(|&l| l < begin);
            let hi = lo + usize::from(self.levels.get(lo) == Some(&begin));
            let next = state.band.clamp(lo, hi);
            if next != state.band && (next > state.band) == rising {
                if !included(left)? {
                    return Ok(());
                }
                if self.direction.accepts(rising) {
                    emit(left)?;
                }
                state.band = next;
            }
            let slope = 2. * p.a + p.b;
            let outward = right == 1. && !corner && slope != 0. && (slope > 0.) == rising;
            loop {
                let index = if rising {
                    Some(state.band)
                } else {
                    state.band.checked_sub(1)
                };
                let Some(&level) = index.and_then(|i| self.levels.get(i)) else {
                    break;
                };
                let crossed = if rising { end > level } else { end < level };
                if !(crossed || (outward && end == level)) {
                    break;
                }
                let u = trace.root(level, left, right)?;
                if !included(u)? {
                    return Ok(());
                }
                if self.direction.accepts(rising) {
                    emit(u)?;
                }
                if rising {
                    state.band += 1
                } else {
                    state.band -= 1
                }
            }
            left = right;
        }
        Ok(())
    }
}
