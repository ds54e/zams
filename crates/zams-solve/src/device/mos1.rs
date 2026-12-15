use super::{depletion, diode_tangent, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
use crate::pnjlim;

// ngspice-47 physical constants for MOS1 thermal voltage.
const K_OVER_Q: f64 = 1.38064852e-23 / 1.6021766208e-19;
const MEYER_MIN_VDSAT: f64 = 0.025;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MosType {
    Nmos,
    Pmos,
}

/// Shichman-Hodges level-one MOS. Threshold is polarity-normalized (negative for depletion mode).
/// Cox is per area, overlap capacitances per width (CGBO per length), CJ per junction.
#[derive(Clone, Debug, PartialEq)]
pub struct Mos1 {
    pub terminals: [Node; 4],
    pub kind: MosType,
    pub vth: f64,
    pub kp: f64,
    /// Temperature of the model parameters in Celsius. Defaults to deck TNOM.
    pub tnom: Option<f64>,
    pub phi: f64,
    pub gamma: f64,
    /// Junction saturation current (A), or density JS (A/m²) with both areas.
    pub isat: f64,
    pub js: f64,
    pub ad: f64,
    pub asrc: f64,
    pub w: f64,
    pub l: f64,
    pub lambda: f64,
    pub cox: f64,
    pub cgso: f64,
    pub cgdo: f64,
    pub cgbo: f64,
    pub cj: f64,
    pub mj: f64,
    pub pb: f64,
    pub gmin: f64,
}
impl Mos1 {
    pub fn new(kind: MosType, d: Node, g: Node, s: Node, b: Node) -> Self {
        Self {
            terminals: [d, g, s, b],
            kind,
            vth: 0.45,
            kp: 1e-4,
            tnom: None,
            phi: 0.6,
            gamma: 0.,
            isat: 1e-14,
            js: 0.,
            ad: 0.,
            asrc: 0.,
            w: 10e-6,
            l: 1e-6,
            lambda: 0.02,
            cox: 3e-3,
            cgso: 1e-10,
            cgdo: 1e-10,
            cgbo: 1e-10,
            cj: 1e-15,
            mj: 0.5,
            pb: 0.8,
            gmin: 1e-12,
        }
    }

    // At fixed terminal voltages the channel scales as W/L, intrinsic
    // charge as W*L, and overlap as W or L. Evaluate the same device law
    // with differentiated coefficients for both Meyer and transient charge.
    // Junction areas are independent instance parameters.
    pub(crate) fn geometry_partials(&self) -> [(&'static str, f64, Self); 2] {
        let mut dw = self.clone();
        dw.isat = 0.;
        dw.js = 0.;
        dw.gmin = 0.;
        dw.cj = 0.;
        let mut dl = dw.clone();
        dw.kp /= self.w;
        dw.cox /= self.w;
        dw.cgso /= self.w;
        dw.cgdo /= self.w;
        dw.cgbo = 0.;
        dl.kp /= -self.l;
        dl.cox /= self.l;
        dl.cgso = 0.;
        dl.cgdo = 0.;
        dl.cgbo /= self.l;
        [("w", self.w, dw), ("l", self.l, dl)]
    }

    fn sign(&self) -> f64 {
        match self.kind {
            MosType::Nmos => 1.,
            MosType::Pmos => -1.,
        }
    }

    fn kelvin(&self) -> f64 {
        self.tnom.unwrap_or(27.) + 273.15
    }

    /// Refer the model to the operating temperature once, before Newton iteration.
    /// This infallible interface disables invalid junction capacitance. Circuit
    /// construction uses the checked path and rejects the model instead.
    pub fn at_temperature(mut self, temp_c: f64) -> Self {
        if self.apply_temperature(temp_c).is_err() {
            self.cj = 0.;
        }
        self
    }

    pub(crate) fn apply_temperature(&mut self, temp_c: f64) -> crate::Result<()> {
        let nominal = self.kelvin();
        let t = temp_c + 273.15;
        if t != nominal {
            let eg = |t: f64| 1.16 - 7.02e-4 * t * t / (t + 1108.);
            let ratio = t / nominal;
            let vt = K_OVER_Q * t;
            // Eliminate the common 300.15 K reference from the two built-in
            // potential shifts. Only the bandgap term in VTO changes polarity.
            let phi = ratio * (self.phi - eg(nominal)) + eg(t) - 3. * vt * ratio.ln();
            // Use SPICE's 0.1 V floor for derived surface potentials if the
            // temperature shift leaves the square root and charge laws undefined.
            let phi = if phi <= 0. { 0.1 } else { phi };
            let body = if self.gamma == 0. {
                0.
            } else {
                self.gamma * (phi.sqrt() - self.phi.sqrt())
            };
            self.vth += 0.5 * (self.sign() * (eg(nominal) - eg(t)) + phi - self.phi) + body;
            self.phi = phi;
            self.kp /= ratio * ratio.sqrt();
            let scale = (eg(nominal) / (K_OVER_Q * nominal) - eg(t) / vt).exp();
            self.isat *= scale;
            self.js *= scale;
        }
        self.tnom = Some(temp_c);
        (self.cj, self.pb) =
            super::DiodeCapacitance::mos_junction(self.cj, self.pb, self.mj, t, nominal)?;
        Ok(())
    }

    fn saturation_currents(&self) -> [f64; 2] {
        if self.js == 0. || self.ad == 0. || self.asrc == 0. {
            [self.isat; 2]
        } else {
            [self.js * self.ad, self.js * self.asrc]
        }
    }

    // Threshold and d(Vgs - Von)/dVbs in the active source orientation.
    fn threshold(&self, vbs: f64) -> (f64, f64) {
        if self.gamma == 0. {
            return (self.vth, 0.);
        }
        let root = self.phi.sqrt();
        let (body, slope) = if vbs <= 0. {
            let body = (self.phi - vbs).sqrt();
            (body, 0.5 / body)
        } else {
            // Continue the square root along its tangent under forward bias.
            let body = root - 0.5 * vbs / root;
            (body.max(0.), if body > 0. { 0.5 / root } else { 0. })
        };
        (self.vth + self.gamma * (body - root), self.gamma * slope)
    }

    /// Full small-signal Meyer capacitances in active drain, source, bulk order.
    fn meyer(&self, overdrive: f64, vds: f64) -> [f64; 3] {
        let c = self.cox * self.w * self.l;
        let depletion = (-overdrive / self.phi).clamp(0., 1.);
        let gb = c * depletion;
        let channel = (2. / 3.) * c * (1. - 2. * depletion).max(0.);
        // DEVqmeyer's 25 mV floor applies only to capacitive partitioning.
        let sat = overdrive.max(MEYER_MIN_VDSAT);
        if vds >= sat {
            [0., channel, gb]
        } else {
            let denom = 2. * sat - vds;
            let gd = channel * (1. - (sat / denom).powi(2));
            let gs = channel * (1. - ((sat - vds) / denom).powi(2));
            [gd, gs, gb]
        }
    }

    // Meyer capacitances are not globally integrable. Transients require
    // continuous terminal charges and their exact derivatives. Integrate the
    // depletion and inversion ramps, then use the symmetric charge-sheet
    // integral (2/3) Cox (u² + uv + v²)/(u + v) for the channel.
    fn gate_charge(
        &self,
        x: &[f64],
        (drain, source): (usize, usize),
        von: f64,
        body: f64,
        out: &mut LocalStamp,
    ) {
        let sign = self.sign();
        let c = self.cox * self.w * self.l;
        let overdrive = |i: usize| sign * (x[1] - x[i]) - von;
        let u = overdrive(source);
        let v = overdrive(drain);
        // The active source switches at Vds = 0. Use the mean of the
        // two one-sided slopes there to preserve drain/source symmetry.
        let source_partials = |slope: f64| {
            if x[drain] == x[source] {
                (0.5 * slope, 0.5 * slope)
            } else {
                (0., slope)
            }
        };
        // With body effect the depletion ramp follows the same active
        // overdrive as Meyer. Keep the two-terminal law for zero gamma.
        let depletion = if self.gamma == 0. { overdrive(3) } else { u }.min(0.);
        let depth = (-depletion / self.phi).min(1.);
        let qgb = sign * c * (depletion * depth + 0.5 * self.phi * depth * depth);
        out.q[1] += qgb;
        let cap = c * depth;
        if self.gamma == 0. {
            pair(&mut out.jq, 1, 3, cap);
        } else {
            // du = sign * (dVgs + body * dVbs).
            let (cd, cs) = source_partials(-cap * (1. + body));
            for (col, value) in [(1, cap), (drain, cd), (source, cs), (3, cap * body)] {
                out.jq[4 + col] += value;
                out.jq[12 + col] -= value;
            }
        }

        let ramp = |u: f64| {
            let slope = (1. + 2. * u / self.phi).clamp(0., 1.);
            (u.max(0.) + 0.25 * self.phi * slope * slope, slope)
        };
        let (s, ds) = ramp(u);
        if s == 0. {
            return;
        }
        // The integrated inversion ramp has a constant phi/4 offset.
        // Taper that offset to zero at drain pinch-off. A quadratic in
        // Vds preserves the symmetric first derivative at Vds=0.
        let sat = u.max(MEYER_MIN_VDSAT);
        let ratio = ((u - v) / sat).min(1.);
        let (end, slope) = ramp(v);
        let d = (end - 0.25 * self.phi * ratio * ratio).max(0.);
        // Derivatives of the drain endpoint with respect to v and u.
        let (dd, cross) = if d == 0. {
            (0., 0.)
        } else {
            let k = 0.5 * self.phi * ratio / sat;
            (
                slope + k,
                -k * if u > MEYER_MIN_VDSAT { 1. - ratio } else { 1. },
            )
        };
        let sum = d + s;
        // Split the homogeneous integral by each endpoint's contribution.
        for (i, a, b, da, db) in [
            (drain, d, s, [dd, cross], [0., ds]),
            (source, s, d, [0., ds], [dd, cross]),
        ] {
            let weight = 1. - (b / sum).powi(2);
            let scale = (2. / 3.) * c;
            let q = sign * scale * a * weight;
            out.q[1] += q;
            out.q[i] -= q;
            let product = 2. * (a / sum) * (b / sum);
            let qa = scale * (weight + product * (b / sum));
            let qb = -scale * product * (a / sum);
            let ci = qa * da[0] + qb * db[0];
            let cj = qa * da[1] + qb * db[1];
            // Both endpoint overdrives contain the same -Von(Vbs).
            let cb = (ci + cj) * body;
            let (cd, cs) = source_partials(cb);
            for (col, value) in [(drain, ci + cd), (source, cj + cs), (1, -ci - cj), (3, -cb)] {
                out.jq[4 * i + col] += value;
                out.jq[4 + col] -= value;
            }
        }
    }
}

fn pair(matrix: &mut [f64], i: usize, j: usize, value: f64) {
    matrix[4 * i + i] += value;
    matrix[4 * j + j] += value;
    matrix[4 * i + j] -= value;
    matrix[4 * j + i] -= value;
}

impl DeviceEval for Mos1 {
    fn validate_parameters(&self) -> crate::Result<()> {
        super::positive_parameter("MOS1", "w", self.w)?;
        super::positive_parameter("MOS1", "l", self.l)
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::Unknown
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"Mos1");
        if self.cox != 0. {
            h.bytes(b"pinch-off charge");
            if self.gamma != 0. {
                h.bytes(b"body-biased charge");
            }
        }
        h.word(self.kind as u64);
        h.numbers(&[
            self.vth,
            self.kp,
            self.kelvin(),
            self.phi,
            self.gamma,
            self.isat,
            self.js,
            self.ad,
            self.asrc,
            self.w,
            self.l,
            self.lambda,
            self.cox,
            self.cgso,
            self.cgdo,
            self.cgbo,
            self.cj,
            self.mj,
            self.pb,
            self.gmin,
        ]);
        Some(h.0)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn nodes(&self) -> &[Node] {
        &self.terminals
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.cox != 0. || self.cj != 0. || self.cgso != 0. || self.cgdo != 0. || self.cgbo != 0.
    }
    fn ac_charge_integrable(&self) -> bool {
        // The small-signal Meyer partition is not a charge Jacobian.
        self.cox == 0.
    }
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        row != 1 && (row != 3 || col != 1)
    }
    fn charge_entry(&self, row: usize, col: usize) -> bool {
        let pair = |a, b| (row == a || row == b) && (col == a || col == b);
        (self.cox != 0. && (self.gamma != 0. || row < 3 && col < 3 || pair(1, 3)))
            || (self.cj != 0. && (pair(0, 3) || pair(2, 3)))
            || (self.cgdo != 0. && pair(0, 1))
            || (self.cgso != 0. && pair(2, 1))
            || (self.cgbo != 0. && pair(1, 3))
    }

    fn dc_junctions(&self, visit: &mut dyn FnMut(Node, Node, f64, f64)) {
        let [d, _, s, bulk] = self.terminals;
        for (pin, isat) in [d, s].into_iter().zip(self.saturation_currents()) {
            let (p, n) = match self.kind {
                MosType::Nmos => (bulk, pin),
                MosType::Pmos => (pin, bulk),
            };
            visit(p, n, isat, K_OVER_Q * self.kelvin());
        }
    }

    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        let vt = K_OVER_Q * self.kelvin();
        let mut fraction: f64 = 1.;
        for (i, isat) in [0, 2].into_iter().zip(self.saturation_currents()) {
            let a = self.sign() * (old[3] - old[i]);
            let b = self.sign() * (new[3] - new[i]);
            if isat > 0. && b > a {
                let critical = vt * (vt / (2f64.sqrt() * isat)).ln();
                fraction = fraction.min((pnjlim(b, a, vt, critical) - a) / (b - a));
            }
        }
        fraction.max(1e-12)
    }

    fn evaluate(&self, p: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        out.clear(4);
        let x = p.x;
        let sign = self.sign();
        let vds = sign * (x[0] - x[2]);
        let (d, s) = if vds < 0. { (2, 0) } else { (0, 2) };
        let vds = vds.abs();
        let (von, body) = self.threshold(sign * (x[3] - x[s]));
        let u = sign * (x[1] - x[s]) - von;
        if u > 0. {
            let beta = self.kp * self.w / self.l;
            let modulation = 1. + self.lambda * vds;
            let drop = vds.min(u);
            let channel = beta * drop * (u - 0.5 * drop);
            let gm = beta * modulation * drop;
            let gds = beta * modulation * (u - drop) + self.lambda * channel;
            let gmb = gm * body;
            out.f[d] = sign * channel * modulation;
            out.f[s] = -out.f[d];
            for (j, df) in [(d, gds), (1, gm), (s, -(gds + gm + gmb)), (3, gmb)] {
                out.jf[4 * d + j] = df;
                out.jf[4 * s + j] = -df;
            }
        }

        if self.cox != 0. {
            if p.tran {
                self.gate_charge(x, (d, s), von, body, out);
            } else {
                for (i, cap) in [d, s, 3].into_iter().zip(self.meyer(u, vds)) {
                    pair(&mut out.jq, 1, i, cap);
                }
            }
        }
        for (i, cap) in [
            (0, self.cgdo * self.w),
            (2, self.cgso * self.w),
            (3, self.cgbo * self.l),
        ] {
            let q = cap * (x[1] - x[i]);
            out.q[1] += q;
            out.q[i] -= q;
            pair(&mut out.jq, 1, i, cap);
        }

        // Junctions stay on their physical terminals even in inverse mode.
        let vt = K_OVER_Q * self.kelvin();
        for (i, isat) in [0, 2].into_iter().zip(self.saturation_currents()) {
            let v = sign * (x[3] - x[i]);
            let (current, conductance) = if v <= -3. * vt {
                (-isat, 0.)
            } else {
                let (knee, current, g) = diode_tangent(v, isat, vt);
                (current + g * (v - knee), g)
            };
            out.f[i] -= sign * (current + self.gmin * v);
            pair(&mut out.jf, i, 3, conductance + self.gmin);
            let (q, cap) = depletion(v, self.cj, self.mj, self.pb, 0.5);
            out.q[i] -= sign * q;
            pair(&mut out.jq, i, 3, cap);
        }
        out.f[3] = -(out.f[0] + out.f[2]);
        out.q[3] = -(out.q[0] + out.q[1] + out.q[2]);
        EvalFlags::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn mos1_infallible_temperature_scaling_disables_invalid_cold_junctions() {
        for kind in [MosType::Nmos, MosType::Pmos] {
            let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
            m.tnom = Some(27.);
            m.cj = 1e-12;
            m.pb = 0.1;
            m.mj = 0.5;
            let cold = m.at_temperature(-40.);
            assert_eq!(cold.cj, 0.);
            assert_eq!(cold.tnom, Some(-40.));
        }
    }
}
