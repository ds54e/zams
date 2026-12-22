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
///
/// Transient, AC and PAC use the same conservative Ward–Dutton charges by
/// default. In saturation the drain holds 40% of the mobile charge. This
/// changes switching delays relative to the previous endpoint partition.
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
    /// Set to 0.4 for Ward–Dutton or a value in (0.5, 1] for legacy Meyer
    /// AC. Transient and PAC always use Ward–Dutton.
    pub xqc: f64,
    pub cgso: f64,
    pub cgdo: f64,
    pub cgbo: f64,
    pub cj: f64,
    pub mj: f64,
    pub pb: f64,
    pub gmin: f64,
    /// Number of parallel unit devices.
    pub multiplier: f64,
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
            xqc: 0.4,
            cgso: 1e-10,
            cgdo: 1e-10,
            cgbo: 1e-10,
            cj: 1e-15,
            mj: 0.5,
            pb: 0.8,
            gmin: crate::CircuitBuilder::DEFAULT_GMIN,
            multiplier: 1.,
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

    // Integrate the depletion and inversion ramps and differentiate the same
    // terminal charges for transient, AC and periodic small-signal analysis.
    fn gate_charge(
        &self,
        x: &[f64],
        (drain, source): (usize, usize),
        von_s: f64,
        body_s: f64,
        out: &mut LocalStamp,
    ) {
        let sign = self.sign();
        let c = self.cox * self.w * self.l;
        let (von_d, body_d) = self.threshold(sign * (x[3] - x[drain]));
        let u = sign * (x[1] - x[source]) - von_s;
        let v = sign * (x[1] - x[drain]) - von_d;

        // Smooth the change of active source, with no offset at Vds = 0.
        // The weights are the partials of the smooth maximum w.r.t. u and v.
        let (u_dep, ws, wd) = if self.gamma == 0. {
            (sign * (x[1] - x[3]) - von_s, 0., 0.)
        } else if self.phi > 0. {
            let span = (u - v).hypot(MEYER_MIN_VDSAT);
            let skew = (u - v) / span;
            (
                0.5 * (u + v + span - MEYER_MIN_VDSAT),
                0.5 * (1. + skew),
                0.5 * (1. - skew),
            )
        } else {
            (u, 1., 0.)
        };
        // Round the positive part of the overdrive only near threshold.
        // Return its value, voltage slope and derivative w.r.t. half-width.
        // A constant offset in strong inversion would leave residual charge
        // at the pinched-off end and change the 40/60 partition.
        let ramp = |x: f64, width: f64| {
            if x <= -width {
                (0., 0., 0.)
            } else if x >= width {
                (x, 1., 0.)
            } else {
                let t = 0.5 * (1. + x / width);
                (width * t * t, t, t * (1. - t))
            }
        };
        let span = 0.5 * MEYER_MIN_VDSAT;

        // Keep the integrated weak-inversion gate slope. The part of
        // the two-thirds ramp outside the mobile sheet belongs to the
        // gate/bulk pair. Both ramps are linear above threshold, where
        // their difference (referenced to inversion) vanishes.
        let depletion = u_dep.min(0.);
        let depth = (-depletion / self.phi).min(1.);
        let (weak, dw, _) = ramp(u_dep + 0.25 * self.phi, 0.25 * self.phi);
        let (mobile, dm, _) = ramp(u_dep, 0.5 * span);
        let qgb = depletion * depth
            + 0.5 * self.phi * depth * depth
            + (2. / 3.) * (weak - 0.25 * self.phi - mobile);
        out.q[1] += sign * c * qgb;
        let cap = c * (depth + (2. / 3.) * (dw - dm));
        if self.gamma == 0. {
            pair(&mut out.jq, 1, 3, cap);
        } else {
            for (col, value) in [
                (1, cap),
                (drain, -cap * wd * (1. + body_d)),
                (source, -cap * ws * (1. + body_s)),
                (3, cap * (ws * body_s + wd * body_d)),
            ] {
                out.jq[4 + col] += value;
                out.jq[12 + col] -= value;
            }
        }

        let (s, ds, _) = ramp(u, 0.5 * span);
        if s == 0. {
            return;
        }
        // Taper the drain rounding with zero slope at reversal. For u >=
        // span, width <= u - (u - v) whenever the width is positive, so
        // the sheet is exactly (u, max(v, 0)) throughout inversion.
        let ratio = ((u - v) / span).min(1.);
        let width = 0.5 * span * (1. - ratio * ratio);
        let (d, slope, dw) = ramp(v, width);
        let cross = -ratio * dw;
        let dd = slope - cross;

        // Ward–Dutton linear partition. With z measured from the opposite
        // terminal, the moment at endpoint a is
        // C ∫₀¹ z sqrt((1-z)b² + z a²) dz = 2C/15 [3a + b r(1+r)],
        // r = b/(a+b). This form also holds at a = b. At pinch-off the
        // moments are 4Cs/15 and 6Cs/15 and both drain derivatives vanish.
        // Each triple gives the moment and its partials w.r.t. v and u.
        let scale = (2. / 15.) * c;
        let sum = d + s;
        let channel =
            [(d, s, [dd, cross], [0., ds]), (s, d, [0., ds], [dd, cross])].map(|(a, b, da, db)| {
                let r = b / sum;
                let qa = scale * (a / sum) * (3. + r * (3. + 2. * r));
                let qb = scale * 2. * r * (1. + r * (1. - r));
                (
                    scale * (3. * a + b * r * (1. + r)),
                    qa * da[0] + qb * db[0],
                    qa * da[1] + qb * db[1],
                )
            });
        for (i, (q, ci, cj)) in [drain, source].into_iter().zip(channel) {
            out.q[1] += sign * q;
            out.q[i] -= sign * q;
            // Each endpoint has its own threshold and bulk derivative.
            for (col, value) in [
                (drain, ci * (1. + body_d)),
                (source, cj * (1. + body_s)),
                (1, -ci - cj),
                (3, -(ci * body_d + cj * body_s)),
            ] {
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
        if self.xqc != 0.4 && !(self.xqc > 0.5 && self.xqc <= 1.) {
            return Err(crate::error(
                "MOS1 xqc must be 0.4 or in (0.5, 1] for Meyer AC",
            ));
        }
        super::positive_parameter("MOS1", "m", self.multiplier)?;
        super::positive_parameter("MOS1", "w", self.w)?;
        super::positive_parameter("MOS1", "l", self.l)
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::Unknown
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"Mos1");
        if self.multiplier != 1. {
            h.numbers(&[self.multiplier]);
        }
        if self.cox != 0. {
            h.bytes(b"Ward-Dutton 40/60");
            h.word(self.xqc.to_bits());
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
        self.cox == 0. || self.xqc <= 0.5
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
                let critical = super::junction_critical(isat, vt);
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
            if p.tran || self.ac_charge_integrable() {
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
                let (_, current, g) = diode_tangent(v, isat, vt);
                (current, g)
            };
            out.f[i] -= sign * (current + self.gmin * v);
            pair(&mut out.jf, i, 3, conductance + self.gmin);
            let (q, cap) = depletion(v, self.cj, self.mj, self.pb, 0.5);
            out.q[i] -= sign * q;
            pair(&mut out.jq, i, 3, cap);
        }
        out.f[3] = -(out.f[0] + out.f[2]);
        out.q[3] = -(out.q[0] + out.q[1] + out.q[2]);
        out.scale(self.multiplier);
        EvalFlags::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn transient_gate_charge_partials_across_reversal_and_inversion() {
        for kind in [MosType::Nmos, MosType::Pmos] {
            let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
            m.cgdo = 0.;
            m.cgso = 0.;
            m.cgbo = 0.;
            m.cj = 0.;
            for gamma in [0., 0.2, 0.5] {
                m.gamma = gamma;
                let stamp = |x: [f64; 4]| {
                    let mut out = LocalStamp::default();
                    m.evaluate(
                        &EvalPoint {
                            x: &x,
                            time: 0.,
                            init_lim: false,
                            enable_lim: false,
                            tran: true,
                        },
                        &mut out,
                    );
                    assert_eq!(out.q.iter().sum::<f64>(), 0.);
                    out
                };
                let von = m.threshold(-0.4).0;
                for u in [-0.4, -0.1, 0., 0.006, 0.0125, 0.025, 0.15, 0.3, 0.55] {
                    for vd in [0., 0.012, 0.1875, 0.8] {
                        let mut x = [vd, u + von, -0., -0.4].map(|v| m.sign() * v);
                        for _ in 0..2 {
                            let out = stamp(x);
                            for j in 0..4 {
                                let h = 1.5e-8;
                                let [lo2, lo, hi, hi2] = [-2., -1., 1., 2.].map(|k| {
                                    let mut y = x;
                                    y[j] += k * h;
                                    stamp(y).q
                                });
                                for i in 0..4 {
                                    let fd = (8. * (hi[i] - lo[i]) - (hi2[i] - lo2[i])) / (12. * h);
                                    let got = out.jq[4 * i + j];
                                    assert!(
                                        (got - fd).abs() < 2e-21,
                                        "gamma={gamma} x={x:?} ({i},{j}) {got:e} vs {fd:e}"
                                    );
                                }
                            }
                            x.swap(0, 2);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn inversion_blend_does_not_overshoot_saturation_capacitance() {
        let mut m = Mos1::new(MosType::Nmos, Node(0), Node(1), Node(2), Node(3));
        m.cgso = 0.;
        m.cgdo = 0.;
        m.cgbo = 0.;
        let stamp = |vg| {
            let mut out = LocalStamp::default();
            m.evaluate(
                &EvalPoint {
                    x: &[0.15, vg, 0., 0.],
                    time: 0.,
                    init_lim: false,
                    enable_lim: false,
                    tran: true,
                },
                &mut out,
            );
            out
        };
        let vg = 0.4625;
        let h = 1e-7;
        let fd = (stamp(vg + h).q[1] - stamp(vg - h).q[1]) / (2. * h);
        assert!((stamp(vg).jq[5] - 20e-15).abs() < 1e-26);
        assert!((fd - 20e-15).abs() < 2e-21);
        for mv in 0..=25 {
            let cgg = stamp(m.vth + f64::from(mv) * 1e-3).jq[5];
            assert!(cgg >= 0. && cgg <= m.cox * m.w * m.l);
        }
    }

    #[test]
    fn inversion_gate_slope_matches_meyer_through_pinch_off() {
        for kind in [MosType::Nmos, MosType::Pmos] {
            let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
            m.cgso = 0.;
            m.cgdo = 0.;
            m.cgbo = 0.;
            m.cj = 0.;
            for u in [0.03, 0.1, 0.5] {
                for ratio in [0., 0.25, 0.8, 0.999, 1., 1.1] {
                    let vd = u * ratio;
                    let mut x = [vd, m.vth + u, -0., 0.].map(|v| v * m.sign());
                    let expected = m.meyer(u, vd).iter().sum::<f64>();
                    for _ in 0..2 {
                        let mut out = LocalStamp::default();
                        m.evaluate(
                            &EvalPoint {
                                x: &x,
                                time: 0.,
                                init_lim: false,
                                enable_lim: false,
                                tran: true,
                            },
                            &mut out,
                        );
                        assert!((out.jq[5] - expected).abs() < 1e-26, "{x:?}");
                        assert_eq!(out.q.iter().sum::<f64>(), 0.);
                        x.swap(0, 2);
                    }
                }
            }
        }
    }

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
