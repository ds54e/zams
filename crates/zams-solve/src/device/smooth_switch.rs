//! Continuous conductance in parallel with the switch's off-state stamp.
use super::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};

pub(crate) struct SmoothSwitch {
    pub nodes: Vec<Node>,
    pub threshold: f64,
    pub width: f64,
    pub delta_g: f64,
    pub kelvin: f64,
}

impl SmoothSwitch {
    pub(crate) fn fraction(control: f64, threshold: f64, width: f64) -> (f64, f64) {
        let z = (control - threshold) / width;
        // Map the open transition band to the whole tanh domain, so
        // both endpoints match the constant conductances with zero slope.
        if z <= -1. {
            (0., 0.)
        } else if z >= 1. {
            (1., 0.)
        } else {
            let a = 1. - z * z;
            let t = (z / a).tanh();
            (
                0.5 * (1. + t),
                0.5 * (1. - t * t) * (1. + z * z) / (a * a * width),
            )
        }
    }
    fn conductance(&self, x: &[f64]) -> (f64, f64) {
        let (f, df) = Self::fraction(x[2] - x[3], self.threshold, self.width);
        (self.delta_g * f, self.delta_g * df)
    }
}

impl DeviceEval for SmoothSwitch {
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
        let (g, _) = self.conductance(x);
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
        let n = self.nodes.len();
        out.clear(n);
        let x = p.x;
        let v = x[0] - x[1];
        let (g, dg) = self.conductance(x);
        let stamp = |out: &mut LocalStamp, row: usize, sign: f64| {
            out.f[row] = sign * g * v;
            let slope = sign * dg * v;
            out.jf[row * n..row * n + 4].copy_from_slice(&[sign * g, -sign * g, slope, -slope]);
        };
        if n == 5 {
            // The explicit current equation is Goff * V - I = 0.
            stamp(out, 4, 1.);
        } else {
            stamp(out, 0, 1.);
            stamp(out, 1, -1.);
        }
        EvalFlags::default()
    }
}
