//! Continuous conductance in parallel with the switch's off-state stamp.
use super::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
use crate::detmath;

pub(crate) struct SmoothSwitch {
    pub nodes: Vec<Node>,
    pub threshold: f64,
    pub width: f64,
    pub delta_g: f64,
    pub kelvin: f64,
}

impl SmoothSwitch {
    pub(crate) fn fraction(control: f64, threshold: f64, width: f64) -> (f64, f64) {
        let (f, df) = Self::transition(control, threshold, width);
        (f, df.min(f64::MAX))
    }

    fn transition(control: f64, threshold: f64, width: f64) -> (f64, f64) {
        let delta = control - threshold;
        // Map the open transition band to the whole tanh domain, so
        // both endpoints match the constant conductances with zero slope.
        if delta <= -width {
            (0., 0.)
        } else if delta >= width {
            (1., 0.)
        } else {
            let z = delta / width;
            let a = 1. - z * z;
            let t = detmath::tanh(z / a);
            let f = 0.5 * (1. + t);
            if t.abs() == 1. {
                return (f, 0.);
            }
            let numerator = 0.5 * (1. - t * t) * (1. + z * z);
            let df = numerator / (a * a * width);
            // A subnormal width can underflow the denominator even
            // when the slope is representable. Keep finite results verbatim.
            if df.is_infinite() {
                return (f, numerator / (a * a) / width);
            }
            (f, df)
        }
    }
}

impl DeviceEval for SmoothSwitch {
    fn validate_parameters(&self) -> crate::Result<()> {
        if !self.threshold.is_finite()
            || !self.delta_g.is_finite()
            || !self.width.is_finite()
            || self.width <= 0.
        {
            return Err(crate::error("invalid smooth switch parameters"));
        }
        Ok(())
    }

    fn noise_capability(&self) -> super::NoiseCapability {
        super::NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, x: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        // The fixed contact already contributes the off-state thermal noise.
        let (p, n) = if let Some(&row) = self.nodes.get(4) {
            (row, crate::GROUND)
        } else {
            (self.nodes[0], self.nodes[1])
        };
        let (f, _) = Self::fraction(x[2] - x[3], self.threshold, self.width);
        let g = self.delta_g * f;
        Ok(vec![(p, n, 4. * super::BOLTZMANN * self.kelvin * g)])
    }
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        false
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"SmoothSwitch");
        h.numbers(&[self.threshold, self.width, self.delta_g]);
        Some(h.0)
    }
    fn evaluate(&self, p: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        // The solver has already cleared the local stamp for these pins.
        let x = p.x;
        let v = x[0] - x[1];
        let control = x[2] - x[3];
        let (f, df) = Self::transition(control, self.threshold, self.width);
        let g = self.delta_g * f;
        let dg = self.delta_g * df;
        let mut current = g * v;
        let mut slope = dg * v;
        if !current.is_finite() || !slope.is_finite() {
            // Opposite finite rails can overflow their difference, even
            // for a fully off contact. Scale before subtracting in that case.
            if v.is_infinite() {
                let half = 0.5 * x[0] - 0.5 * x[1];
                current = (g * half) * 2.;
                slope = (self.delta_g * df.min(f64::MAX) * half) * 2.;
            } else if df.is_infinite() {
                // Fold in the terminal voltage before dividing by a tiny width.
                let z = (control - self.threshold) / self.width;
                let (_, unit) = Self::fraction(z, 0., 1.);
                let ratio = v / self.width;
                slope = if ratio.is_finite() {
                    self.delta_g * ratio
                } else {
                    self.delta_g * v / self.width
                } * unit;
            } else if dg.is_infinite() {
                slope = self.delta_g * (df * v);
            }
            current = current.clamp(f64::MIN, f64::MAX);
            slope = slope.clamp(f64::MIN, f64::MAX);
        }
        if self.nodes.len() == 5 {
            // The explicit current equation is Goff * V - I = 0.
            out.f[4] = current;
            out.jf[20..24].copy_from_slice(&[g, -g, slope, -slope]);
        } else {
            out.f[..2].copy_from_slice(&[current, -current]);
            out.jf[..8].copy_from_slice(&[g, -g, slope, -slope, -g, g, -slope, slope]);
        }
        EvalFlags::default()
    }
}

#[cfg(test)]
#[test]
fn smooth_switch_extremes_and_signed_zeros() {
    let tiny = f64::from_bits(1);
    let max = f64::MAX;
    for width in [tiny, f64::MIN_POSITIVE, 0.25, max] {
        assert_eq!(SmoothSwitch::fraction(-max, max, width), (0., 0.));
        assert_eq!(SmoothSwitch::fraction(max, -max, width), (1., 0.));
        assert_eq!(SmoothSwitch::fraction(width, 0., width), (1., 0.));
        assert_eq!(SmoothSwitch::fraction(-width, 0., width), (0., 0.));
        assert_eq!(
            SmoothSwitch::fraction(0., 0., width),
            (0.5, (0.5 / width).min(max))
        );
    }
    let mut law = SmoothSwitch {
        nodes: (0..4).map(Node).collect(),
        threshold: 0.,
        width: tiny,
        delta_g: 2.,
        kelvin: 300.,
    };
    let stamp = |law: &SmoothSwitch, x: [f64; 4]| {
        let mut s = LocalStamp::default();
        s.clear(4);
        law.evaluate(
            &EvalPoint {
                x: &x,
                time: 0.,
                init_lim: false,
                enable_lim: false,
                tran: false,
            },
            &mut s,
        );
        s.validate(4, false).unwrap();
        s
    };
    let s = stamp(&law, [max, -max, -max, max]);
    assert_eq!(s.f[0].to_bits(), 0);
    assert_eq!(s.f[1].to_bits(), (-0.0f64).to_bits());
    assert_eq!(stamp(&law, [0., 0., 0., 0.]).jf[2], 0.);
    assert_eq!(stamp(&law, [tiny, 0., 0., 0.]).jf[2], 1.);
    assert_eq!(stamp(&law, [1., 0., 0., 0.]).jf[2], max);
    law.delta_g = 0.25;
    assert_eq!(stamp(&law, [tiny, 0., 0., 0.]).jf[2], 0.125);
    law.threshold = f64::NAN;
    assert!(law.validate_parameters().is_err());
}
