use super::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
use crate::detmath;
use crate::pnjlim;
#[path = "mos1_derivative.rs"]
mod derivative;

fn depletion(v: f64, c0: f64, m: f64, pb: f64, fc: f64) -> (f64, f64) {
    if c0 == 0. || m == 0. || v == 0. {
        (c0 * v, c0)
    } else {
        // For the abrupt junction, rationalize 1 - sqrt(1 - v/pb)
        // to retain the small-signal limit without log/exp cancellation.
        // Leave the knee continuation and extreme scales to the general law.
        if m == 0.5 && v <= fc * pb {
            let root = detmath::sqrt(1. - v / pb);
            let q = c0 * (v / (0.5 + 0.5 * root));
            let c = c0 / root;
            if q.is_normal() && c.is_normal() {
                return (q, c);
            }
        }
        super::depletion_curve(v, c0, m, pb, fc).at_bias
    }
}

// ngspice-47 physical constants for MOS1 thermal voltage.
const K_OVER_Q: f64 = 1.38064852e-23 / 1.6021766208e-19;
const MEYER_MIN_VDSAT: f64 = 0.025;

fn bandgap(t: f64) -> f64 {
    1.16 - 7.02e-4 * t * t / (t + 1108.)
}

fn surface_potential(phi: f64, nominal: f64, t: f64) -> f64 {
    if nominal == t {
        return phi;
    }
    let ratio = t / nominal;
    ratio * (phi - bandgap(nominal)) + bandgap(t) - 3. * (K_OVER_Q * t) * detmath::log(ratio)
}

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
    /// Flicker coefficient, exponent and MOS1 noise model selector.
    pub kf: f64,
    pub af: f64,
    pub nlev: u8,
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
    /// Oxide capacitance density retained for noise when a Meyer gate owns the charge.
    pub meyer_cox: f64,
}
impl Mos1 {
    /// SPICE and Spectre level-one defaults before model and instance overrides.
    /// Netlist readers stamp area-dependent junction charge separately.
    pub fn level1(kind: MosType, [d, g, s, b]: [Node; 4]) -> Self {
        Self {
            w: 100e-6,
            l: 100e-6,
            vth: 0.,
            kp: 2e-5,
            lambda: 0.,
            cox: 0.,
            cgso: 0.,
            cgdo: 0.,
            cgbo: 0.,
            cj: 0.,
            ..Self::new(kind, d, g, s, b)
        }
    }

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
            kf: 0.,
            af: 1.,
            nlev: 0,
            xqc: 0.4,
            cgso: 1e-10,
            cgdo: 1e-10,
            cgbo: 1e-10,
            cj: 1e-15,
            mj: 0.5,
            pb: 0.8,
            gmin: crate::CircuitBuilder::DEFAULT_GMIN,
            multiplier: 1.,
            meyer_cox: 0.,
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

    /// Convert physical terminal currents and voltages to channel polarity.
    pub fn sign(&self) -> f64 {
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
            let ratio = t / nominal;
            let vt = K_OVER_Q * t;
            // Eliminate the common 300.15 K reference from the two built-in
            // potential shifts. Only the bandgap term in VTO changes polarity.
            let phi = surface_potential(self.phi, nominal, t);
            // Use SPICE's 0.1 V floor for derived surface potentials if the
            // temperature shift leaves the square root and charge laws undefined.
            let phi = if phi <= 0. { 0.1 } else { phi };
            let body = if self.gamma == 0. {
                0.
            } else {
                self.gamma * (detmath::sqrt(phi) - detmath::sqrt(self.phi.max(0.)))
            };
            self.vth +=
                0.5 * (self.sign() * (bandgap(nominal) - bandgap(t)) + phi - self.phi) + body;
            self.phi = phi;
            self.kp /= ratio * detmath::sqrt(ratio);
            let scale = detmath::exp(bandgap(nominal) / (K_OVER_Q * nominal) - bandgap(t) / vt);
            self.isat *= scale;
            self.js *= scale;
        }
        self.tnom = Some(temp_c);
        (self.cj, self.pb) =
            super::DiodeCapacitance::mos_junction(self.cj, self.pb, self.mj, t, nominal)?;
        Ok(())
    }

    // Current and transconductance of a single channel, excluding junctions.
    pub(crate) fn channel(&self, u: f64, vds: f64) -> (f64, f64, f64) {
        if u <= 0. {
            return (0., 0., 0.);
        }
        let beta = self.kp * self.w / self.l;
        let modulation = 1. + self.lambda * vds;
        let drop = vds.min(u);
        let channel = beta * drop * (u - 0.5 * drop);
        let gm = beta * modulation * drop;
        let gds = beta * modulation * (u - drop) + self.lambda * channel;
        (channel * modulation, gm, gds)
    }
    fn noise_bias(&self, x: &[f64]) -> (f64, f64, f64) {
        let b = self.bias(x);
        self.channel(b.u, b.vds)
    }

    /// Intrinsic small-signal gds at fixed gate, active source and bulk.
    /// The channel law excludes junctions and numerical shunts.
    pub fn channel_conductance(&self, pins: &[f64; 4]) -> f64 {
        self.channel_drive(pins).drain_conductance
    }

    /// Evaluate the channel current and its partials at the intrinsic bias.
    pub fn channel_drive(&self, pins: &[f64; 4]) -> super::ChannelDrive {
        let b = self.bias(pins);
        let (id, gm, gds) = self.channel(b.u, b.vds);
        super::ChannelDrive {
            reversed: b.d == 2,
            current: self.sign() * self.multiplier * id,
            drain_conductance: self.multiplier * gds,
            gm: self.multiplier * gm,
            gmbs: self.multiplier * (gm * b.body),
        }
    }

    fn white_power(&self, gm: f64) -> f64 {
        self.multiplier * (8. / 3.) * super::BOLTZMANN * self.kelvin() * gm.abs()
    }

    fn flicker_law(&self, id: f64, gm: f64) -> super::PowerLaw {
        // Use the MOS1 noise fallback oxide thickness (100 nm) without
        // enabling intrinsic gate charge on cards that omit TOX.
        let cox = if self.meyer_cox > 0. {
            self.meyer_cox
        } else if self.cox > 0. {
            self.cox
        } else {
            3.9 * 8.854214871e-12 / 1e-7
        };
        // NLEV=0 uses Leff². NLEV=1 uses channel area. NLEV=2
        // refers gate noise through gm and applies AF to frequency.
        let (strength, width, exp) = match self.nlev {
            0 => (detmath::pow(id.abs(), self.af), self.l, 1.),
            1 => (detmath::pow(id.abs(), self.af), self.w, 1.),
            _ => (gm * gm, self.w, self.af),
        };
        let pwr = self.multiplier * self.kf * strength / (cox * width * self.l);
        super::PowerLaw { pwr, exp }
    }

    fn saturation_currents(&self) -> [f64; 2] {
        if self.js == 0. || self.ad == 0. || self.asrc == 0. {
            [self.isat; 2]
        } else {
            [self.js * self.ad, self.js * self.asrc]
        }
    }

    pub(crate) fn junction_transition(vt: f64) -> [f64; 2] {
        [-3.003 * vt, -3.001 * vt]
    }

    // Junction current and its first three voltage derivatives, before
    // GMIN and parallel copies. The offset adjoint differentiates G twice.
    #[inline]
    pub(crate) fn junction(v: f64, isat: f64, vt: f64) -> [f64; 4] {
        // A hard switch at -3 VT skips Is*exp(-3) in KCL. Keep Shockley
        // through the knee and reach the exact reverse plateau within
        // 0.1% of its voltage, so deep reverse bias adds no conductance.
        let [lo, hi] = Self::junction_transition(vt);
        if v <= lo {
            return [-isat, 0., 0., 0.];
        }
        if isat == 0. {
            return [0.; 4];
        }
        if v >= hi {
            let (i, g) = if v == 0. {
                (isat * v, isat / vt)
            } else {
                let (_, i, g) = super::diode_tangent(v, isat, vt);
                (i, g)
            };
            return [i, g, g / vt, g / vt / vt];
        }

        // Multiply only the exponential by a C3 smoothstep. Its first
        // derivative is 140 x^3 (1-x)^3, so the join is monotone and
        // all three derivatives match at both ends.
        let x = (v - lo) / (hi - lo);
        let q = x * (1. - x);
        let k = vt / (hi - lo);
        let w = detmath::powi(x, 4) * (35. + x * (-84. + x * (70. - 20. * x)));
        let dw = 140. * k * detmath::powi(q, 3);
        let ddw = 420. * detmath::powi(k, 2) * detmath::powi(q, 2) * (1. - 2. * x);
        let dddw = 840. * detmath::powi(k, 3) * q * (1. - 5. * q);
        let e = isat * detmath::exp(v / vt);
        [
            e * w - isat,
            e / vt * (w + dw),
            e / vt / vt * (w + 2. * dw + ddw),
            e / vt / vt / vt * (w + 3. * (dw + ddw) + dddw),
        ]
    }

    /// Signed distance to cutoff, including body effect and reverse operation.
    pub(crate) fn overdrive(&self, x: &[f64]) -> f64 {
        self.bias(&self.terminals.map(|n| crate::voltage(x, n))).u
    }

    // Threshold and d(Vgs - Von)/dVbs in the active source orientation.
    fn threshold(&self, vbs: f64) -> (f64, f64) {
        if self.gamma == 0. {
            return (self.vth, 0.);
        }
        // The zero-PHI limit retains the reverse-bias shift, with no
        // depletion left to remove at zero or forward bias.
        let phi = self.phi.max(0.);
        if phi == 0. && vbs >= 0. {
            return (self.vth, 0.);
        }
        let root = detmath::sqrt(phi);
        let (shift, slope) = if vbs <= 0. {
            // Rationalize the difference of roots near zero body bias.
            let body = detmath::sqrt(phi - vbs);
            (-vbs / (body + root), 0.5 / body)
        } else {
            // Continue the square root along its tangent under forward bias.
            let shift = -0.5 * vbs / root;
            (
                shift.max(-root),
                if shift > -root { 0.5 / root } else { 0. },
            )
        };
        (self.vth + self.gamma * shift, self.gamma * slope)
    }

    pub(crate) fn stamp_meyer(
        &mut self,
        builder: &mut crate::CircuitBuilder,
        temp: f64,
        mut oxide: Oxide,
    ) -> crate::Result<std::sync::Arc<MeyerGate>> {
        let [d, g, s, b] = self.terminals;
        let mut model = self.clone();
        model.apply_temperature(temp)?;
        if oxide.derived_gamma {
            oxide.threshold_slope +=
                model.gamma * (detmath::sqrt(model.phi.max(0.)) - detmath::sqrt(self.phi.max(0.)));
        }
        let nodes = [
            d,
            g,
            s,
            b,
            builder.aux_unknown(),
            builder.aux_unknown(),
            builder.aux_unknown(),
        ];
        // Each auxiliary charge is Cox*W*L*(Vg - Vpin). Near a rail
        // the difference may be tiny while both operands have volt-scale
        // roundoff. Allow a few ulps for the Newton updates and the
        // nonuniform divided differences, even at zero stored charge.
        let roundoff = 32. * f64::EPSILON * model.cox * model.w * model.l * model.multiplier;
        for &row in &nodes[4..] {
            builder.charge_atol(row, roundoff);
        }
        let gate = builder.register_meyer(MeyerGate {
            nodes,
            model,
            oxide,
            index: 0,
            initial: None,
            unloaded: false,
        });
        // The gate owns intrinsic storage. Keep overlaps on the channel
        // and register both stamps under the same sensitivity axes.
        self.meyer_cox = self.cox;
        self.cox = 0.;
        Ok(gate)
    }

    /// Gate fractions and partials with respect to overdrive and active Vds,
    /// in active drain, source, bulk order. The saturation floor is capacitive only.
    #[inline]
    fn meyer_partition(&self, u: f64, vds: f64) -> [(f64, f64, f64); 3] {
        let gb = if self.phi > 0. {
            (-u / self.phi).clamp(0., 1.)
        } else {
            f64::from(u < 0.)
        };
        let dgb = if gb > 0. && gb < 1. {
            -1. / self.phi
        } else {
            0.
        };
        let channel = (2. / 3.) * (1. - 2. * gb).max(0.);
        let slope = if channel > 0. { -4. / 3. * dgb } else { 0. };
        let sat = u.max(MEYER_MIN_VDSAT);
        if vds >= sat {
            return [(0., 0., 0.), (channel, slope, 0.), (gb, dgb, 0.)];
        }
        let denom = 2. * sat - vds;
        let denom2 = detmath::powi(denom, 2);
        let dr = if u > MEYER_MIN_VDSAT {
            -vds / denom2
        } else {
            0.
        };
        let split = |r: f64, sign: f64| {
            let f = 1. - r * r;
            let df = -2. * channel * r * sign;
            (channel * f, slope * f + df * dr, df * sat / denom2)
        };
        [
            split(sat / denom, 1.),
            split((sat - vds) / denom, -1.),
            (gb, dgb, 0.),
        ]
    }

    // Split first at D/S reversal and at the body-law joins. On each
    // resulting interval u and u-|Vds| are affine or affine minus a
    // square root. Split at their sole possible stationary point before
    // bracketing roots, so even two crossings near a tangent are visible.
    fn meyer_intervals(&self, left: [f64; 4], right: [f64; 4]) -> Vec<f64> {
        let mut cuts = vec![0., 1.];
        let v = |i: usize, t: f64| self.sign() * (left[i] + t * (right[i] - left[i]));
        let phi = self.phi.max(0.);
        for (s, d) in [(0, 2), (2, 0)] {
            let body = |t| v(3, t) - v(s, t);
            let ds = |t| v(d, t) - v(s, t);
            let mut split = |a: f64, b: f64, level| {
                let t = (level - a) / (b - a);
                if t > 0. && t < 1. {
                    cuts.push(t);
                }
            };
            split(ds(0.), ds(1.), 0.);
            split(ds(0.), ds(1.), MEYER_MIN_VDSAT);
            split(body(0.), body(1.), 0.);
            split(body(0.), body(1.), 2. * phi);
            for pin in [s, d] {
                let gate = |t| v(1, t) - v(pin, t);
                // d(gate - Vth)/dt = gate' + gamma * body' / (2 sqrt(phi-body)).
                let root = -0.5 * self.gamma * (body(1.) - body(0.)) / (gate(1.) - gate(0.));
                if root > 0. {
                    split(body(0.), body(1.), phi - root * root);
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let mut boundaries = cuts.clone();
        for pair in cuts.windows(2) {
            let mid = 0.5 * (pair[0] + pair[1]);
            let (d, s) = if v(0, mid) < v(2, mid) {
                (2, 0)
            } else {
                (0, 2)
            };
            for (pin, level) in [
                (s, -phi),
                (s, -0.5 * phi),
                (s, 0.),
                (s, MEYER_MIN_VDSAT),
                (d, 0.),
            ] {
                let margin = |t| v(1, t) - v(pin, t) - self.threshold(v(3, t) - v(s, t)).0 - level;
                let [mut a, mut b] = [pair[0], pair[1]];
                let fa = margin(a);
                let fb = margin(b);
                if fa == 0. || fb == 0. || (fa < 0.) == (fb < 0.) {
                    continue;
                }
                if self.gamma == 0. {
                    boundaries.push(a + (b - a) * (fa / (fa - fb)));
                    continue;
                }
                for _ in 0..64 {
                    let t = a + 0.5 * (b - a);
                    if t == a || t == b {
                        break;
                    }
                    if (margin(t) < 0.) == (fa < 0.) {
                        a = t;
                    } else {
                        b = t;
                    }
                }
                boundaries.push(b);
            }
        }
        boundaries.sort_by(f64::total_cmp);
        boundaries.dedup();
        boundaries
    }

    fn meyer(&self, overdrive: f64, vds: f64) -> [f64; 3] {
        let c = self.cox * self.w * self.l;
        self.meyer_partition(overdrive, vds).map(|(f, _, _)| f * c)
    }

    // Invert g = Vsb + gamma * (sqrt(phi + Vsb) - sqrt(phi)) for
    // the body shift and its first two derivatives with respect to g.
    // Refer both VTO and PHI to the same temperature. Then the only
    // moving coordinates under a thermal perturbation are the endpoint
    // overdrives, apart from the explicit width of the depletion ramp.
    fn depletion_shift(&self) -> impl Fn(f64) -> (f64, f64, f64) {
        let gamma = self.gamma;
        let t = self.kelvin();
        let phi = surface_potential(self.phi, t, 300.15).max(0.);
        let root = detmath::sqrt(phi);
        let dvth = 0.5 * (self.sign() * (bandgap(300.15) - bandgap(t)) + self.phi - phi)
            + gamma * (detmath::sqrt(self.phi) - root);
        let a = root + 0.5 * gamma;
        move |gap| {
            let g = gap + dvth;
            if g < 0. {
                // Forward continuation follows the tangent until depletion vanishes.
                if g <= -2. * root * a {
                    return (-gamma * root, 0., 0.);
                }
                let slope = 0.5 * gamma / a;
                return (slope * g, slope, 0.);
            }
            let r = detmath::sqrt(a * a + g);
            let slope = 0.5 * gamma / r;
            (gamma * g / (r + a), slope, -0.5 * slope / (r * r))
        }
    }

    // Integrate the depletion and inversion ramps and differentiate the same
    // terminal charges for transient, AC and periodic small-signal analysis.
    fn gate_charge<const JAC: bool>(
        &self,
        x: &[f64],
        b: Bias,
        charges: &mut [f64; 4],
        jq: &mut [f64; 16],
    ) {
        let Bias {
            d: drain,
            s: source,
            body: body_s,
            u,
            ..
        } = b;
        let sign = self.sign();
        let c = self.cox * self.w * self.l;
        let (von_d, body_d) = self.threshold(sign * (x[3] - x[drain]));
        let v = sign * (x[1] - x[drain]) - von_d;

        // Smooth the change of active source, with no offset at Vds = 0.
        // The weights are the partials of the smooth maximum w.r.t. u and v.
        let bulk = sign * (x[1] - x[3]) - self.vth;
        let (u_dep, ws, wd, shift, ds, dd) = if self.gamma == 0. {
            (bulk, 0., 0., 0., 0., 0.)
        } else if self.phi > 0. {
            let span = detmath::hypot(u - v, MEYER_MIN_VDSAT);
            let skew = (u - v) / span;
            let dep = 0.5 * (u + v + span - MEYER_MIN_VDSAT);
            let ws = 0.5 * (1. + skew);
            let wd = 0.5 * (1. - skew);
            // Compare the smooth maxima with and without body effect.
            // Use the secant of hypot to retain small threshold shifts.
            let shift = self.depletion_shift();
            let (qs, ss, _) = shift(bulk - u);
            let (qd, sd, _) = shift(bulk - v);
            let diff = (u - v) + (qs - qd);
            let span0 = detmath::hypot(diff, MEYER_MIN_VDSAT);
            let skew0 = diff / span0;
            let secant = (diff + (u - v)) / (span0 + span);
            let q = 0.5 * (qs + qd + secant * (qs - qd));
            let ds = ws - 0.5 * (1. + skew0) * (1. - ss);
            let dd = wd - 0.5 * (1. - skew0) * (1. - sd);
            (dep, ws, wd, q, ds, dd)
        } else {
            // With no depletion ramp the gap is Vsb + Von - VTO.
            (u, 1., 0., b.von - self.vth, body_s / (1. + body_s), 0.)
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
        let phi = self.phi.max(0.);
        let depth = if phi > 0. {
            (-depletion / phi).min(1.)
        } else {
            f64::from(depletion < 0.)
        };
        let (weak, dw, _) = ramp(u_dep + 0.25 * phi, 0.25 * phi);
        let (mobile, dm, _) = ramp(u_dep, 0.5 * span);
        let qgb = depletion * depth
            + 0.5 * phi * depth * depth
            + (2. / 3.) * (weak - 0.25 * phi - mobile);
        charges[1] += sign * c * (qgb + shift);
        if JAC {
            let cap = c * (depth + (2. / 3.) * (dw - dm));
            if self.gamma == 0. {
                pair(jq, 1, 3, cap);
            } else {
                let cs = c * ds - cap * ws;
                let cd = c * dd - cap * wd;
                for (col, value) in [
                    (1, cap),
                    (drain, cd * (1. + body_d)),
                    (source, cs * (1. + body_s)),
                    (3, -c * (ds + dd) - cs * body_s - cd * body_d),
                ] {
                    jq[4 + col] += value;
                    jq[12 + col] -= value;
                }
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
            charges[1] += sign * q;
            charges[i] -= sign * q;
            if !JAC {
                continue;
            }
            // Each endpoint has its own threshold and bulk derivative.
            for (col, value) in [
                (drain, ci * (1. + body_d)),
                (source, cj * (1. + body_s)),
                (1, -ci - cj),
                (3, -(ci * body_d + cj * body_s)),
            ] {
                jq[4 * i + col] += value;
                jq[4 + col] -= value;
            }
        }
    }
}

// TOX can also enter the conductive law through process defaults.
// Slopes here are with respect to ln(TOX), before body bias.
#[derive(Clone, Debug, Default)]
pub(crate) struct Oxide {
    pub tox: f64,
    pub derived_gamma: bool,
    pub derived_kp: bool,
    pub threshold_slope: f64,
}

// Meyer specifies differential capacitances. Multiplying a voltage by
// the instantaneous capacitance and differentiating would add V*dC/dt.
// Instead, integrate three linear charge rows and route their rates through
// the bias-dependent partition. The ordinary DAE history then handles
// rejected steps, multiple stages, and restarts without mutable device state.
#[derive(Clone, Debug)]
pub(crate) struct MeyerGate {
    pub oxide: Oxide,
    pub index: usize,
    initial: Option<[f64; 3]>,
    pub unloaded: bool,
    pub nodes: [Node; 7],
    pub model: Mos1,
}

// Compare two- and three-point Gauss rules on a single smooth regime.
fn meyer_mean(sample: &impl Fn(f64) -> [f64; 3], lo: f64, hi: f64, depth: u8) -> [f64; 3] {
    let mid = 0.5 * (lo + hi);
    let pair = |x| {
        let h = 0.5 * (hi - lo) * x;
        let a = sample(mid - h);
        let b = sample(mid + h);
        std::array::from_fn::<_, 3, _>(|i| a[i] + b[i])
    };
    let two = pair(0.5773502691896258);
    let three = pair(0.7745966692414834);
    let center = sample(mid);
    let mean = std::array::from_fn(|i| (5. * three[i] + 8. * center[i]) / 18.);
    if depth == 0 || (0..3).all(|i| (mean[i] - 0.5 * two[i]).abs() <= 1e-10) {
        return mean;
    }
    let a = meyer_mean(sample, lo, mid, depth - 1);
    let b = meyer_mean(sample, mid, hi, depth - 1);
    std::array::from_fn(|i| 0.5 * (a[i] + b[i]))
}

impl MeyerGate {
    fn rate_row(pin: usize) -> usize {
        match pin {
            0 => 4,
            2 => 5,
            3 => 6,
            _ => unreachable!(),
        }
    }

    // Use capacitances at both ends of the initial voltage jump. Store
    // them by physical terminal so a reversal cannot exchange the history.
    pub fn at_start(&self, bias: &[f64]) -> Self {
        let mut start = self.clone();
        let x = self.model.terminals.map(|node| crate::voltage(bias, node));
        start.initial = Some(self.fractions(x));
        start
    }

    fn fractions(&self, x: [f64; 4]) -> [f64; 3] {
        let m = &self.model;
        let sign = m.sign();
        let vds = sign * (x[0] - x[2]);
        let (d, s) = if vds < 0. { (2, 0) } else { (0, 2) };
        let u = sign * (x[1] - x[s]) - m.threshold(sign * (x[3] - x[s])).0;
        let mut initial = [0.; 3];
        for (pin, (fraction, ..)) in [d, s, 3].into_iter().zip(m.meyer_partition(u, vds.abs())) {
            initial[Self::rate_row(pin) - 4] = fraction;
        }
        initial
    }

    // Only the impulse sees the integral of the partition along the edge.
    // The finite post-edge KCL still uses the endpoint fractions. The three
    // private charges store C*(Vpin - Vg), so use Vg as the voltage origin.
    pub(crate) fn impulse_correction(&self, charge: &[f64], bias: &[f64]) -> [f64; 3] {
        let m = &self.model;
        let c = m.cox * m.w * m.l * m.multiplier;
        let [d, s, b] = [4, 5, 6].map(|i| charge[self.nodes[i].0] / c);
        let left = [d, 0., s, b];
        let vg = crate::voltage(bias, self.nodes[1]);
        let right = m.terminals.map(|node| crate::voltage(bias, node) - vg);
        let end = self.fractions(right);
        let at = |t: f64| std::array::from_fn(|i| left[i] + t * (right[i] - left[i]));
        let cuts = m.meyer_intervals(left, right);
        let mut delta = [0.; 3];
        for pair in cuts.windows(2) {
            let [lo, hi] = [pair[0], pair[1]];
            // Interior Gauss points avoid sampling the wrong side of a
            // discontinuity (zero PHI). Linear depletion integrates exactly.
            let sample = |t| self.fractions(at(t));
            let mean = meyer_mean(&sample, lo, hi, 16);
            for i in 0..3 {
                delta[i] += (hi - lo) * (mean[i] - end[i]);
            }
        }
        delta
    }

    // GAMMA changes the Meyer fractions only through overdrive. Reuse
    // the channel's equivalent gate shift, opposite in sign to signed VTO.
    pub fn gamma_partial(&self, dv_gate: f64, bias: &[f64], out: &mut LocalStamp) {
        self.partial("vto", bias, out);
        out.scale(-dv_gate);
    }

    // Differentiate the actual rate equations at fixed terminal voltages
    // and currents. The adjoint propagates the bias/history dependence.
    // For AC the operating-point rates are zero, but d(fraction)/dp
    // still multiplies the AC rate in the conductance Jacobian.
    pub fn partial(&self, axis: &str, bias: &[f64], out: &mut LocalStamp) {
        out.clear(7);
        let m = &self.model;
        let x = self.nodes.map(|node| crate::voltage(bias, node));
        let c = m.cox * m.w * m.l * m.multiplier;
        let dc = match axis {
            "w" => c / m.w,
            "l" => c / m.l,
            "m" => c / m.multiplier,
            "cox" => c / m.cox,
            "tox" => -c / self.oxide.tox,
            _ => 0.,
        };
        for i in [0, 2, 3] {
            let k = Self::rate_row(i);
            out.q[k] = -dc * (x[1] - x[i]);
            out.jq[7 * k + 1] = -dc;
            out.jq[7 * k + i] = dc;
        }
        if !matches!(axis, "tox" | "vth" | "vto" | "vt0") {
            return;
        }
        let sign = m.sign();
        let vds = sign * (x[0] - x[2]);
        let (d, s) = if vds < 0. { (2, 0) } else { (0, 2) };
        let vds = vds.abs();
        let (von, body) = m.threshold(sign * (x[3] - x[s]));
        let u = sign * (x[1] - x[s]) - von;
        let du = match axis {
            "vth" => -1.,
            "tox" => {
                let body_shift = if self.oxide.derived_gamma {
                    von - m.vth
                } else {
                    0.
                };
                -(self.oxide.threshold_slope + body_shift) / self.oxide.tox
            }
            _ => -sign,
        };
        if axis == "tox" && u > 0. {
            // The channel is proportional to KP. GAMMA also changes gmb
            // independently of its shift of the overdrive.
            let beta = m.multiplier * m.kp * m.w / m.l;
            let gain = if self.oxide.derived_kp {
                -1. / self.oxide.tox
            } else {
                0.
            };
            let drop = vds.min(u);
            let ddrop = if u < vds { du } else { 0. };
            let modulation = 1. + m.lambda * vds;
            let di = beta * drop * (du + gain * (u - 0.5 * drop));
            let gm = beta * modulation * (ddrop + gain * drop);
            let gds = beta * modulation * (du - ddrop + gain * (u - drop)) + m.lambda * di;
            let mut gmb = gm * body;
            if self.oxide.derived_gamma {
                gmb += beta * modulation * drop * body / self.oxide.tox;
            }
            out.f[d] = sign * di * modulation;
            out.f[s] = -out.f[d];
            for (j, df) in [(d, gds), (1, gm), (s, -gds - gm - gmb), (3, gmb)] {
                out.jf[7 * d + j] = df;
                out.jf[7 * s + j] = -df;
            }
        }
        for (i, (_, slope, _)) in [d, s, 3].into_iter().zip(m.meyer_partition(u, vds)) {
            let k = Self::rate_row(i);
            let df = slope * du;
            out.f[1] += df * x[k];
            out.f[i] -= df * x[k];
            out.jf[7 + k] = df;
            out.jf[7 * i + k] = -df;
        }
    }
}

impl DeviceEval for MeyerGate {
    fn ac_jacobian_partial(&self, x: &[f64], axis: usize, out: &mut LocalStamp) -> bool {
        // At DC all three rate unknowns are zero. Only the mixed
        // voltage/rate derivatives of fraction(V) * rate survive.
        if self.initial.is_some() || x[4..].iter().any(|&v| v != 0.) {
            return false;
        }
        out.clear(7);
        let m = &self.model;
        let sign = m.sign();
        let vds = sign * (x[0] - x[2]);
        let (d, s) = if vds < 0. { (2, 0) } else { (0, 2) };
        let (von, body) = m.threshold(sign * (x[3] - x[s]));
        let u = sign * (x[1] - x[s]) - von;
        for (i, (_, du, dv)) in [d, s, 3].into_iter().zip(m.meyer_partition(u, vds.abs())) {
            let k = Self::rate_row(i);
            for (j, slope) in [
                (d, dv),
                (1, du),
                (s, -dv - (1. + body) * du),
                (3, body * du),
            ] {
                let col = if axis == k {
                    j
                } else if axis == j {
                    k
                } else {
                    continue;
                };
                out.jf[7 + col] += sign * slope;
                out.jf[7 * i + col] -= sign * slope;
            }
        }
        true
    }
    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        // Only the UIC startup circuit registers this limiter. A floating
        // source can otherwise alternate between cutoff and inversion.
        // Limit the Newton correction to one depletion ramp per iteration.
        if self.model.phi <= 0. {
            return 1.;
        }
        let step = [0, 2]
            .map(|i| ((old[1] - old[i]) - (new[1] - new[i])).abs())
            .into_iter()
            .fold(0., f64::max);
        (0.5 * self.model.phi / step).min(1.)
    }

    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn dc_block_entry(&self, row: usize, col: usize) -> bool {
        // Each private rate satisfies F_k = x_k = 0 at DC. Once those
        // singleton blocks are solved, fraction(V) * x_k cannot couple
        // the terminal voltages, even across a conducting body diode.
        col >= 4 && (row < 4 || row == col)
    }
    fn charge_entry(&self, row: usize, col: usize) -> bool {
        row >= 4 && (col == 1 || col == [0, 2, 3][row - 4])
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn white_noise_sources(&self, _: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        Ok(Vec::new())
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"MOS1 Meyer gate v2");
        if self.unloaded {
            h.bytes(b"unloaded drain");
        }
        h.word(self.model.checkpoint_fingerprint()?);
        Some(h.0)
    }

    fn evaluate(&self, p: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        out.clear(7);
        let m = &self.model;
        let x = p.x;
        let sign = m.sign();
        let vds = sign * (x[0] - x[2]);
        let (d, s) = if vds < 0. { (2, 0) } else { (0, 2) };
        let (von, body) = m.threshold(sign * (x[3] - x[s]));
        let u = sign * (x[1] - x[s]) - von;
        let c = m.cox * m.w * m.l * m.multiplier;
        for (i, (fraction, du, dv)) in [d, s, 3].into_iter().zip(m.meyer_partition(u, vds.abs())) {
            // The rate rows stay attached to physical terminals in reverse mode.
            let k = Self::rate_row(i);
            let (fraction, du, dv) = if let Some(initial) = self.initial {
                (0.5 * (fraction + initial[k - 4]), 0.5 * du, 0.5 * dv)
            } else {
                (fraction, du, dv)
            };
            out.q[k] = -c * (x[1] - x[i]);
            out.jq[7 * k + 1] = -c;
            out.jq[7 * k + i] = c;
            out.f[k] = x[k];
            out.jf[7 * k + k] = 1.;
            out.f[1] += fraction * x[k];
            out.f[i] -= fraction * x[k];
            out.jf[7 + k] = fraction;
            out.jf[7 * i + k] = -fraction;
            for (j, slope) in [
                (d, dv),
                (1, du),
                (s, -dv - (1. + body) * du),
                (3, body * du),
            ] {
                let tangent = sign * x[k] * slope;
                out.jf[7 + j] += tangent;
                out.jf[7 * i + j] -= tangent;
            }
        }
        // When both overlaps vanish, pinch-off can remove the entire
        // dynamic load of a floating drain. Regularize only the transient
        // D-S mode. On an unloaded drain, one ppm leaves the fastest
        // pole below the resolution of the private rates. The difference
        // of the two rates is C_ox W L dVds/dt, with no gate feedthrough.
        // During the UIC jump a loaded drain already has a path. Charging
        // the numerical D-S regularizer from its declared IC adds a 1/h
        // current to all three startup probes and corrupts their LTE.
        // Retain the regularizer for unloaded drains and subsequent steps.
        if p.tran && m.cgdo == 0. && m.cgso == 0. && (self.initial.is_none() || self.unloaded) {
            let fraction = if self.unloaded { 5e-5 } else { 1e-6 };
            let current = fraction * (x[5] - x[4]);
            for (i, sign) in [(0, 1.), (2, -1.)] {
                out.f[i] += sign * current;
                out.jf[7 * i + 5] += sign * fraction;
                out.jf[7 * i + 4] -= sign * fraction;
            }
        }
        EvalFlags::default()
    }
}

fn pair(matrix: &mut [f64], i: usize, j: usize, value: f64) {
    matrix[4 * i + i] += value;
    matrix[4 * j + j] += value;
    matrix[4 * i + j] -= value;
    matrix[4 * j + i] -= value;
}

impl DeviceEval for Mos1 {
    fn insulated_gate(&self, pin: Node) -> bool {
        let [d, g, s, b] = self.terminals;
        // The separate Meyer stamp is not an integrable Q(V).
        self.meyer_cox == 0. && pin == g && g != crate::GROUND && ![d, s, b].contains(&g)
    }
    fn ac_jacobian_partial(&self, x: &[f64], axis: usize, out: &mut LocalStamp) -> bool {
        self.ac_partial(x, axis, out);
        true
    }
    fn validate_parameters(&self) -> crate::Result<()> {
        if self.xqc != 0.4 && !(self.xqc > 0.5 && self.xqc <= 1.) {
            return Err(crate::error(
                "MOS1 xqc must be 0.4 or in (0.5, 1] for Meyer AC",
            ));
        }
        if self.nlev > 2 {
            return Err(crate::error("expected MOS1 NLEV 0, 1 or 2"));
        }
        if !self.kf.is_finite() || self.kf < 0. || !self.af.is_finite() {
            return Err(crate::error("invalid MOS1 flicker parameters"));
        }
        // A cutoff initial sample can hide a non-finite channel coefficient.
        if [self.vth, self.kp, self.lambda, self.gamma, self.phi]
            .iter()
            .any(|v| !v.is_finite())
        {
            return Err(crate::error("non-finite MOS1 channel parameter"));
        }
        super::positive_parameter("MOS1", "m", self.multiplier)?;
        super::positive_parameter("MOS1", "w", self.w)?;
        super::positive_parameter("MOS1", "l", self.l)
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        if self.kf == 0. {
            crate::NoiseCapability::WhiteOnly
        } else {
            crate::NoiseCapability::Colored
        }
    }
    fn white_noise_sources(&self, bias: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        let [d, _, s, _] = self.terminals;
        let (_, gm, _) = self.noise_bias(bias);
        Ok(vec![(d, s, self.white_power(gm))])
    }
    fn model_flicker(&self) -> bool {
        true
    }
    fn flicker_noise_sources(
        &self,
        bias: &[f64],
    ) -> crate::Result<Vec<(Node, Node, super::PowerLaw)>> {
        if self.kf == 0. {
            return Ok(Vec::new());
        }
        let [d, _, s, _] = self.terminals;
        let (id, gm, _) = self.noise_bias(bias);
        Ok(vec![(d, s, self.flicker_law(id, gm))])
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"Mos1");
        if self.kf != 0. {
            h.numbers(&[self.kf, self.af, f64::from(self.nlev)]);
        }
        if self.multiplier != 1. {
            h.numbers(&[self.multiplier]);
        }
        if self.cox != 0. {
            h.bytes(b"Ward-Dutton 40/60");
            h.word(self.xqc.to_bits());
        }
        if self.meyer_cox != 0. {
            h.numbers(&[self.meyer_cox]);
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
            if isat > 0. && b - a > 2. * vt {
                let critical = super::junction_critical(isat, vt);
                fraction = fraction.min((pnjlim(b, a, vt, critical) - a) / (b - a));
            }
        }
        // A wide, saturated channel driving only GMIN can propose a
        // quadrillion-volt correction. Raising the fraction to 1e-12
        // would undo pnjlim and overflow the body diode exponential.
        fraction.max(f64::MIN_POSITIVE)
    }

    fn evaluate(&self, p: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        let bias = self.bias(p.x);
        let channel = self.channel(bias.u, bias.vds);
        self.stamp_bias::<true>(p.x, p.tran, bias, channel, out);
        EvalFlags::default()
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Bias {
    pub(crate) d: usize,
    s: usize,
    pub(crate) vds: f64,
    pub(crate) von: f64,
    body: f64,
    pub(crate) u: f64,
}

// Keep contiguous vectors across the arithmetic boundary. Interleaving
// scalar stamp stores with this polynomial inhibits LLVM's SLP pass.
// Use the exact operation order of channel(), with no FMA contraction.
type Quad = [f64; 4];
#[inline(never)]
fn channel4(beta: Quad, lambda: Quad, u: Quad, vds: Quad) -> [Quad; 3] {
    let drop: Quad = std::array::from_fn(|i| vds[i].min(u[i]));
    let modulation: Quad = std::array::from_fn(|i| 1. + lambda[i] * vds[i]);
    let channel: Quad = std::array::from_fn(|i| beta[i] * drop[i] * (u[i] - 0.5 * drop[i]));
    let current = std::array::from_fn(|i| channel[i] * modulation[i]);
    let gm = std::array::from_fn(|i| beta[i] * modulation[i] * drop[i]);
    let gds = std::array::from_fn(|i| {
        beta[i] * modulation[i] * (u[i] - drop[i]) + lambda[i] * channel[i]
    });
    [current, gm, gds]
}

impl Mos1 {
    pub(crate) fn op_bias(&self, x: &[f64]) -> (usize, f64, f64, f64) {
        let b = self.bias(x);
        (b.d, b.von + b.u, b.u, b.vds)
    }
    #[inline]
    pub(crate) fn bias(&self, x: &[f64]) -> Bias {
        let sign = self.sign();
        let vds = sign * (x[0] - x[2]);
        let (d, s) = if vds < 0. { (2, 0) } else { (0, 2) };
        let (von, body) = self.threshold(sign * (x[3] - x[s]));
        Bias {
            d,
            s,
            vds: vds.abs(),
            von,
            body,
            u: sign * (x[1] - x[s]) - von,
        }
    }

    /// Independent four-terminal stamps. The array operations expose the
    /// channel polynomial to LLVM's packed arithmetic without contraction.
    /// Orientation, cutoff and body bias are local to each lane.
    pub fn evaluate_batch(lanes: &mut [(&Self, [f64; 4], &mut LocalStamp)], tran: bool) {
        let (groups, tail) = lanes.as_chunks_mut::<4>();
        for group in groups {
            let b = group.each_ref().map(|(m, x, _)| m.bias(x));
            let beta = group.each_ref().map(|(m, _, _)| m.kp * m.w / m.l);
            let lambda = group.each_ref().map(|(m, _, _)| m.lambda);
            let [current, gm, gds] = channel4(beta, lambda, b.map(|p| p.u), b.map(|p| p.vds));
            for (i, (m, x, out)) in group.iter_mut().enumerate() {
                m.stamp_bias::<true>(x, tran, b[i], (current[i], gm[i], gds[i]), out);
            }
        }
        for (m, x, out) in tail {
            let b = m.bias(x);
            m.stamp_bias::<true>(x, tran, b, m.channel(b.u, b.vds), out);
        }
    }

    #[inline]
    fn resist<const JAC: bool>(
        &self,
        x: &[f64],
        b: Bias,
        channel: (f64, f64, f64),
    ) -> ([f64; 4], [f64; 16]) {
        let mut f = [0.; 4];
        let mut jf = [0.; 16];
        let sign = self.sign();
        let Bias { d, s, body, u, .. } = b;
        if u > 0. {
            let (channel, gm, gds) = channel;
            let gmb = gm * body;
            f[d] = sign * channel;
            f[s] = -f[d];
            if JAC {
                for (j, df) in [(d, gds), (1, gm), (s, -(gds + gm + gmb)), (3, gmb)] {
                    jf[4 * d + j] = df;
                    jf[4 * s + j] = -df;
                }
            }
        }

        // Junctions stay on their physical terminals even in inverse mode.
        let vt = K_OVER_Q * self.kelvin();
        // The entire stamp is multiplied below. GMIN is a single shunt per junction.
        let gmin = self.gmin / self.multiplier;
        for (i, isat) in [0, 2].into_iter().zip(self.saturation_currents()) {
            let v = sign * (x[3] - x[i]);
            let [current, conductance, ..] = Self::junction(v, isat, vt);
            f[i] -= sign * (current + gmin * v);
            if JAC {
                pair(&mut jf, i, 3, conductance + gmin);
            }
        }
        f[3] = -(f[0] + f[2]);
        (f, jf)
    }

    #[inline]
    pub(crate) fn resist_only(&self, x: &[f64; 4]) -> ([f64; 4], [f64; 16]) {
        debug_assert!(!self.has_nonlinear_charge());
        let bias = self.bias(x);
        let (mut f, mut jf) = self.resist::<true>(x, bias, self.channel(bias.u, bias.vds));
        if self.multiplier != 1. {
            for v in f.iter_mut().chain(&mut jf) {
                *v *= self.multiplier;
            }
        }
        (f, jf)
    }

    // Physical flow consumes only terminal currents and charges. The
    // Jacobian buffers in this scratch stamp are unspecified on return.
    pub(crate) fn flow(&self, x: &[f64; 4], out: &mut LocalStamp) {
        let b = self.bias(x);
        self.stamp_bias::<false>(x, true, b, self.channel(b.u, b.vds), out);
    }

    fn stamp_bias<const JAC: bool>(
        &self,
        x: &[f64],
        tran: bool,
        b: Bias,
        channel: (f64, f64, f64),
        out: &mut LocalStamp,
    ) {
        let sign = self.sign();
        let Bias { d, s, u, vds, .. } = b;
        let (f, jf) = self.resist::<JAC>(x, b, channel);
        let mut charges = [0.; 4];
        let mut jq = [0.; 16];
        if self.cox != 0. {
            if tran || self.ac_charge_integrable() {
                self.gate_charge::<JAC>(x, b, &mut charges, &mut jq);
            } else if JAC {
                for (i, cap) in [d, s, 3].into_iter().zip(self.meyer(u, vds)) {
                    pair(&mut jq, 1, i, cap);
                }
            }
        }
        for (i, cap) in [
            (0, self.cgdo * self.w),
            (2, self.cgso * self.w),
            (3, self.cgbo * self.l),
        ] {
            let q = cap * (x[1] - x[i]);
            charges[1] += q;
            charges[i] -= q;
            if JAC {
                pair(&mut jq, 1, i, cap);
            }
        }

        if self.cj != 0. {
            for i in [0, 2] {
                let v = sign * (x[3] - x[i]);
                let (q, cap) = depletion(v, self.cj, self.mj, self.pb, 0.5);
                charges[i] -= sign * q;
                if JAC {
                    pair(&mut jq, i, 3, cap);
                }
            }
        }
        charges[3] = -(charges[0] + charges[1] + charges[2]);
        out.dq_dt.clear();
        self.store::<JAC, _>(&mut out.f, f);
        self.store::<JAC, _>(&mut out.q, charges);
        if JAC {
            self.store::<JAC, _>(&mut out.jf, jf);
            self.store::<JAC, _>(&mut out.jq, jq);
        }
    }

    // Scale fixed-size rows before publishing them. Packed and scalar invalid
    // operations may choose different NaN payloads. Canonicalize after scaling,
    // leaving signed zeros and the physical flow path untouched.
    #[inline]
    fn store<const CANONICAL: bool, const N: usize>(&self, dst: &mut Vec<f64>, values: [f64; N]) {
        let values = if self.multiplier == 1. {
            values
        } else {
            values.map(|v| v * self.multiplier)
        };
        dst.clear();
        if CANONICAL {
            dst.extend_from_slice(&values.map(|v| if v.is_nan() { f64::NAN } else { v }));
        } else {
            dst.extend_from_slice(&values);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn meyer_gate_step_captures_narrow_depletion_at_cutoff() {
        let g = Node(0);
        let z = crate::GROUND;
        let mut model = Mos1::new(MosType::Nmos, z, g, z, z);
        model.vth = 0.5;
        model.phi = 0.6;
        model.gamma = 0.;
        let c = model.cox * model.w * model.l;
        let gate = MeyerGate {
            model,
            oxide: Oxide::default(),
            index: 0,
            initial: None,
            unloaded: false,
            nodes: [z, g, z, z, Node(1), Node(2), Node(3)],
        };
        let correction = gate.impulse_correction(&[0., -5. * c, -5. * c, -5. * c], &[0.48]);
        let bulk = gate.fractions([0., 0.48, 0., 0.])[2] + correction[2];
        // Triangular bulk fraction from VTO down to the final gate voltage.
        let expected = c * (0.5 - 0.48) * (0.5 - 0.48) / (2. * 0.6);
        assert!((c * (5. - 0.48) * bulk / expected - 1.).abs() < 1e-11);
    }

    #[test]
    fn reverse_junction_matches_both_limits_and_voltage_derivatives() {
        let vt = K_OVER_Q * 398.15;
        let isat = 1e-9;
        let at = |v| Mos1::junction(v, isat, vt);
        let lo = -3.003 * vt;
        let hi = -3.001 * vt;
        assert_eq!(at(lo), [-isat, 0., 0., 0.]);
        assert_eq!(at(lo.next_up())[0], -isat);
        let [i, g, dg, ddg] = at(hi);
        assert_eq!([dg, ddg], [g / vt, g / vt / vt]);
        assert!((at(hi.next_down())[0] - i).abs() <= 2. * f64::EPSILON * isat);

        // Check the derivatives used by Newton, AC and the offset Hessian
        // against the next lower order, including both signs of curvature.
        let h = 1e-4 * (hi - lo);
        for x in [0.2, 0.5, 0.8] {
            let v = lo + x * (hi - lo);
            let [left, mid, right] = [v - h, v, v + h].map(at);
            assert!(-isat < mid[0] && mid[0] < i && mid[1] > 0.);
            for order in 1..=3 {
                let fd = (right[order - 1] - left[order - 1]) / (2. * h);
                assert!(
                    (mid[order] / fd - 1.).abs() < 1e-6,
                    "{x} {order} {mid:?} {fd}"
                );
            }
        }
    }

    #[test]
    fn mos1_inversion_at_zero_vds_has_no_intrinsic_gate_bulk_capacitance() {
        for kind in [MosType::Nmos, MosType::Pmos] {
            let mut m = Mos1::level1(kind, [Node(0), Node(1), Node(2), Node(3)]);
            m.vth = 0.45;
            m.gamma = 0.5;
            m.cox = 3e-3;
            let c = m.cox * m.w * m.l;
            for phi in [0.6, 0., -0.1] {
                m.phi = phi;
                if phi <= 0. {
                    assert_eq!(m.threshold(0.1), (m.vth, 0.));
                    assert!(m.meyer(0., 0.).iter().all(|v| v.is_finite()));
                }
                let stamp = |vsb: f64| {
                    let x = [0., 2., 0., -vsb].map(|v| m.sign() * v);
                    let mut out = LocalStamp::default();
                    Mos1::evaluate_batch(&mut [(&m, x, &mut out)], true);
                    out.validate(4, true).unwrap();
                    out
                };
                let qg = m.sign() * c * (2. - m.vth);
                for vsb in [0., 2.5] {
                    let out = stamp(vsb);
                    assert!((out.q[1] - qg).abs() <= 4. * f64::EPSILON * c);
                    assert!(out.jq[7].abs() <= f64::EPSILON * c);
                }
                let fd = (stamp(2.5 + 1e-5).q[1] - stamp(2.5 - 1e-5).q[1]) / 2e-5;
                assert!(fd.abs() < 1e-10 * c);
            }
        }
    }

    #[test]
    fn mos1_inversion_charge_tracks_both_thermal_overdrives() {
        for kind in [MosType::Nmos, MosType::Pmos] {
            let mut card = Mos1::level1(kind, [Node(0), Node(1), Node(2), Node(3)]);
            card.gamma = 0.5;
            card.cox = 3e-3;
            let c = card.cox * card.w * card.l;
            let sign = card.sign();
            let x = [0.2, 1.5, 0., -0.5].map(|v| sign * v);
            let h = 1e-3;
            let [(lo, a), (m, mid), (hi, b)] = [-h, 0., h].map(|dt| {
                let m = card.clone().at_temperature(73. + dt);
                let mut out = LocalStamp::default();
                Mos1::evaluate_batch(&mut [(&m, x, &mut out)], true);
                (m, out)
            });
            // In inversion the explicit phi ramp is flat. Move each
            // endpoint just enough to reproduce the change of overdrive.
            let [dd, ds] = [0, 2].map(|i| {
                let vbs = sign * (x[3] - x[i]);
                let dv = hi.threshold(vbs).0 - lo.threshold(vbs).0;
                sign * dv / (2. * h * (1. + m.threshold(vbs).1))
            });
            for i in 0..4 {
                let tangent = dd * mid.jq[4 * i] + ds * mid.jq[4 * i + 2];
                let fd = (b.q[i] - a.q[i]) / (2. * h);
                assert!(
                    (tangent - fd).abs() < 1e-11 * c,
                    "{i}: {tangent:e} vs {fd:e}"
                );
            }
        }
    }

    #[test]
    fn mos1_flow_matches_full_stamp_with_reused_scratch() {
        let mut flow = LocalStamp::default();
        for kind in [MosType::Nmos, MosType::Pmos] {
            let mut m = Mos1::new(kind, Node(0), Node(1), Node(2), Node(3));
            m.multiplier = 3.;
            m.gmin = 1e-12;
            m.cox = 1e-3;
            m.gamma = 0.3;
            for (isat, js, cj) in [(0., 0., 0.), (1e-14, 0., 1e-15), (0., 0.01, 0.)] {
                m.isat = isat;
                m.js = js;
                m.ad = 1e-12;
                m.asrc = 2e-12;
                m.cj = cj;
                for x in [
                    [1., 1.4, 0., 0.],
                    [0., 1.2, 0.5, 0.1],
                    [0., 0., 1., 1.],
                    [0.2, 0.2, 0.2, 0.2],
                ] {
                    let mut full = LocalStamp::default();
                    Mos1::evaluate_batch(&mut [(&m, x, &mut full)], true);
                    m.flow(&x, &mut flow);
                    assert!(flow.jf.is_empty() && flow.jq.is_empty());
                    assert!(full.f.iter().chain(&full.q).map(|v| v.to_bits()).eq(flow
                        .f
                        .iter()
                        .chain(&flow.q)
                        .map(|v| v.to_bits())));
                }
            }
        }
    }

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
