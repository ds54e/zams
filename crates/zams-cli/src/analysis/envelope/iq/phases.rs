//! Behavioral control extrema and changes of branch on a reconstructed carrier period.
use super::{Circuit, HarmonicBalance, LoadedDeck, Result, GROUND, TAU, Z};
use crate::expr::{
    knots::{crossings, difference, sort_unique, thresholds},
    Bounds,
};
use crate::{devices::Extra, expr::Expr};
use std::collections::BTreeSet;
use zams_solve::Node;

#[derive(Default)]
pub(super) struct Controls {
    inputs: BTreeSet<(Node, Node)>,
    thresholds: Vec<Expr>,
    rounding: Vec<Expr>,
}

impl Controls {
    pub(super) fn bind(deck: &LoadedDeck, circuit: &Circuit) -> Result<Self> {
        let mut controls = Self::default();
        let input = |n: Node| {
            if n == GROUND {
                Expr::Number(0.)
            } else {
                Expr::Input(n.0)
            }
        };
        for (extra, _) in &deck.extra {
            let Extra::Behavior { expr, .. } = extra else {
                continue;
            };
            let mut expr = expr.clone();
            expr.bind(&mut |e| {
                let (p, n) = match e {
                    Expr::Voltage(p, n) => (
                        circuit.node(p).ok_or("unknown IQ voltage control")?,
                        circuit.node(n).ok_or("unknown IQ voltage control")?,
                    ),
                    Expr::Current(n) => (
                        circuit.branch(n).ok_or("unknown IQ current control")?,
                        GROUND,
                    ),
                    _ => return Err("unresolved IQ control".into()),
                };
                controls.inputs.insert((p, n));
                Ok(difference(input(p), input(n)))
            })?;
            thresholds(&expr, &mut controls.thresholds, &mut controls.rounding);
        }
        Ok(controls)
    }

    pub(super) fn phases(
        &self,
        frame: &HarmonicBalance,
        m: usize,
        forcing: impl Iterator<Item = Z>,
    ) -> Result<Vec<f64>> {
        let grid: Vec<_> = (0..=m).map(|i| TAU * i as f64 / m as f64).collect();
        let mut phases = grid.clone();
        for z in forcing.filter(|z| z.re != 0. || z.im != 0.) {
            let peak = (-z.im.atan2(z.re)).rem_euclid(TAU);
            phases.extend([peak, (peak + 0.5 * TAU).rem_euclid(TAU)]);
        }
        for &(p, n) in &self.inputs {
            let coeff = |block: &[Z], node: Node| {
                if node == GROUND {
                    Z::default()
                } else {
                    block[node.0]
                }
            };
            let harmonics: Vec<_> = frame
                .harmonics
                .iter()
                .skip(1)
                .map(|b| coeff(b, p) - coeff(b, n))
                .collect();
            if harmonics.iter().any(|z| z.abs() > 0.) {
                crossings(
                    &grid,
                    |theta| {
                        harmonics
                            .iter()
                            .enumerate()
                            .map(|(i, z)| {
                                let h = (i + 1) as f64;
                                -h * (*z * root(h * theta)).im
                            })
                            .sum()
                    },
                    &mut phases,
                );
            }
        }
        // Bound the rounded value on each phase interval. Subdivide only where
        // an integer boundary remains reachable, including grazing contacts.
        let mut budget = 32768usize;
        for rounded in &self.rounding {
            for w in grid.windows(2) {
                rounding_crossings(frame, rounded, w[0], w[1], &mut budget, &mut phases)?;
            }
        }
        sort_unique(&mut phases);
        let extrema = phases.clone();
        for guard in &self.thresholds {
            // A compound threshold can turn around between two monotone input samples.
            let mut brackets = extrema.clone();
            crossings(
                &extrema,
                |theta| {
                    let (x, velocity) = state_at(frame, theta);
                    guard.eval_path(&x, 0., 0., &|i| velocity[i]).1
                },
                &mut brackets,
            );
            sort_unique(&mut brackets);
            crossings(
                &brackets,
                |theta| guard.eval(&state_at(frame, theta).0, 0., usize::MAX).0,
                &mut phases,
            );
        }
        sort_unique(&mut phases);
        // An entire pulse may lie between two adjacent thresholds. Check its open interval too.
        let midpoints: Vec<_> = if self.thresholds.is_empty() && self.rounding.is_empty() {
            vec![]
        } else {
            phases.windows(2).map(|w| 0.5 * (w[0] + w[1])).collect()
        };
        phases.retain(|theta| grid.binary_search_by(|v| v.total_cmp(theta)).is_err());
        phases.extend(midpoints);
        Ok(phases)
    }
}

// Use the same summation order as state_at. Independent sine and cosine
// enclosures also cover a compound operand with several harmonics or probes.
fn rounding_crossings(
    frame: &HarmonicBalance,
    rounded: &Expr,
    lo: f64,
    hi: f64,
    budget: &mut usize,
    phases: &mut Vec<f64>,
) -> Result<()> {
    let mut pending = vec![(lo, hi)];
    let unresolved = "IQ envelope harmonic truncation: unresolved rounding boundary";
    while let Some((a, b)) = pending.pop() {
        *budget = budget.checked_sub(1).ok_or(unresolved)?;
        let input = |i: usize| {
            let mut x = Bounds::point(frame.harmonics[0][i].re);
            for (h, block) in frame.harmonics.iter().enumerate().skip(1) {
                let angle = Bounds::new(h as f64 * a, h as f64 * b);
                let z = block[i];
                let term = angle
                    .trig(true)
                    .mul(Bounds::point(z.re))
                    .add(angle.trig(false).mul(Bounds::point(-z.im)));
                x = x.add(term.mul(Bounds::point(2.)));
            }
            x
        };
        let range = rounded.bounds(&input, Bounds::point(0.));
        if range.is_some_and(|v| v.lo == v.hi) {
            continue;
        }
        let mid = a + (b - a) * 0.5;
        if mid == a || mid == b {
            // Adjacent representable phases must witness both sides of this
            // single jump. Otherwise a narrower pulse cannot be resolved.
            let at = |theta| rounded.eval(&state_at(frame, theta).0, 0., usize::MAX).0;
            let (left, right) = (at(a), at(b));
            if !range.is_some_and(|v| {
                v.hi - v.lo == 1. && left.min(right) == v.lo && left.max(right) == v.hi
            }) {
                return Err(unresolved.into());
            }
            phases.extend([a, b]);
        } else {
            pending.extend([(mid, b), (a, mid)]);
        }
    }
    Ok(())
}

pub(super) fn root(theta: f64) -> Z {
    let (sin, cos) = theta.sin_cos();
    Z::new(cos, sin)
}

// State and its fast-time derivative from the retained Fourier coefficients.
pub(super) fn state_at(frame: &HarmonicBalance, theta: f64) -> (Vec<f64>, Vec<f64>) {
    let mut x: Vec<_> = frame.harmonics[0].iter().map(|z| z.re).collect();
    let mut dx = vec![0.; x.len()];
    for (h, block) in frame.harmonics.iter().enumerate().skip(1) {
        let phase = root(h as f64 * theta);
        let rate = TAU * frame.frequency_hz * h as f64;
        for ((v, d), z) in x.iter_mut().zip(&mut dx).zip(block) {
            let term = *z * phase * 2.;
            *v += term.re;
            *d -= rate * term.im;
        }
    }
    (x, dx)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bounded_rounding_and_unresolved_crossing_count() -> Result<()> {
        let frame = HarmonicBalance {
            frequency_hz: 1.,
            harmonics: vec![vec![Z::default()], vec![Z::new(0.5, 0.)]],
            fft_size: 16,
        };
        for name in ["floor", "ceil", "int"] {
            let rounded = Expr::Call(name.into(), vec![Expr::Input(0)]);
            let mut phases = vec![];
            rounding_crossings(&frame, &rounded, 0., TAU, &mut 8192, &mut phases)?;
            assert!(!phases.is_empty(), "{name}");
        }
        let mut expr = Expr::parse("floor(1/(v(in)-0.24))")?;
        expr.bind(&mut |_| Ok(Expr::Input(0)))?;
        let err = rounding_crossings(&frame, &expr, 0., TAU, &mut 128, &mut vec![]).unwrap_err();
        assert!(err.to_string().contains("unresolved rounding boundary"));
        Ok(())
    }
}
