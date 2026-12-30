use super::*;
use crate::integrate::NortonObservation;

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
}

impl NortonPort {
    /// A jump can pass multiple thresholds at one time. Publish the settled
    /// value once and consume the entire jump, including an exact landing.
    pub(super) fn jump(&self, state: &mut NortonObservation, before: f64, v: f64) -> bool {
        // A charge projection can round a held voltage to an adjacent
        // float. Preserve the observed side only if no level was touched.
        if (before - v).abs() <= 8. * f64::EPSILON * before.abs().max(v.abs())
            && self.levels.partition_point(|&l| l < before.min(v))
                == self.levels.partition_point(|&l| l <= before.max(v))
        {
            return false;
        }
        state.slope_above = None;
        state.replayed_slope = false;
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
            // Restarting on a shortened prefix can put the derivative back
            // on the incoming side. Backward Euler has no reliable curvature.
            // Retain the delivery until the derivative catches up or turns away.
            let approaching = state.replayed_slope
                && state.slope_above.is_some_and(|old| {
                    start != 0.
                        && (start > 0.) != old
                        && (trace.step.method == crate::Method::BackwardEuler
                            || p.a != 0. && (p.a > 0.) == old)
                });
            if approaching {
                if end != 0. && (end > 0.) != (start > 0.) && included(-start / (2. * p.a))? {
                    state.replayed_slope = false;
                }
            } else if outgoing != 0. {
                state.replayed_slope = false;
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
