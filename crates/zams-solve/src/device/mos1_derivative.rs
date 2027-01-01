//! Mixed small-signal derivatives. Work in four terminal coordinates, before
//! node aliasing. VTO acts like a negative gate voltage on intrinsic terms.
use super::*;
use crate::detmath;
use std::array::from_fn;

// Second-order forward differentiation for the intrinsic charge partition.
// Each request consumes one row of the Hessian. Carry the selected
// directional derivative dx = g[axis] and its four partials h. Keep
// the product rule in row order, including its two separate cross terms.
#[derive(Clone, Copy, Default)]
struct Jet {
    v: f64,
    dx: f64,
    g: [f64; 4],
    h: [f64; 4],
}
impl Jet {
    fn constant(v: f64) -> Self {
        Self {
            v,
            ..Self::default()
        }
    }
    fn map(self, v: f64, d: f64, dd: f64) -> Self {
        Self {
            v,
            dx: self.dx * d,
            g: self.g.map(|x| x * d),
            h: from_fn(|j| self.h[j] * d + self.dx * self.g[j] * dd),
        }
    }
    fn inv(self) -> Self {
        let r = self.v.recip();
        self.map(r, -r * r, 2. * r * r * r)
    }
    fn scale(self, d: f64) -> Self {
        self.map(self.v * d, d, 0.)
    }
    fn square(self) -> Self {
        self * self
    }
    fn ramp(self, width: Self) -> Self {
        if self.v <= -width.v {
            Self::default()
        } else if self.v >= width.v {
            self
        } else {
            (width + self).square() * width.inv().scale(0.25)
        }
    }
}
impl std::ops::Add for Jet {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        Self {
            v: self.v + r.v,
            dx: self.dx + r.dx,
            g: from_fn(|i| self.g[i] + r.g[i]),
            h: from_fn(|i| self.h[i] + r.h[i]),
        }
    }
}
impl std::ops::Sub for Jet {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        self + r.scale(-1.)
    }
}
#[allow(clippy::suspicious_arithmetic_impl)] // Second-order product rule.
impl std::ops::Mul for Jet {
    type Output = Self;
    fn mul(self, r: Self) -> Self {
        Self {
            v: self.v * r.v,
            dx: self.dx * r.v + self.v * r.dx,
            g: from_fn(|i| self.g[i] * r.v + self.v * r.g[i]),
            h: from_fn(|j| self.h[j] * r.v + self.v * r.h[j] + self.dx * r.g[j] + self.g[j] * r.dx),
        }
    }
}

#[derive(Clone, Copy)]
enum Axis {
    Voltage(usize),
    Gamma { dvth: f64 },
}

impl Axis {
    fn voltage(self, pin: usize) -> f64 {
        f64::from(matches!(self, Self::Voltage(i) if i == pin))
    }
}

struct Channel {
    axis: Axis,
    d: usize,
    s: usize,
    u: Jet,
    v: Jet,
    vds: Jet,
    current: Jet,
}

impl Mos1 {
    pub(crate) fn check_ac_bias(&self, x: &[f64]) -> crate::Result<()> {
        let ch = self.small_signal(x, 0);
        let Channel {
            d, s, u, v, vds, ..
        } = ch;
        if !u.v.is_finite() || !v.v.is_finite() || !vds.v.is_finite() {
            return Err(crate::error("non-finite MOS1 small-signal bias"));
        }
        // Allow for rounding in the terminal differences and body correction.
        let tol = 8. * f64::EPSILON * u.v.abs().max(vds.v).max(1.);
        let tied = self.terminals[d] == self.terminals[s];
        let reversal = vds.v <= tol && !tied;
        let cutoff = u.v < -tol && v.v < -tol;
        // Reversal cannot change the channel stamp when both ends are off
        // or the two current rows always cancel on the same node.
        if u.v.abs() <= tol || (u.v - vds.v).abs() <= tol || (reversal && !cutoff) {
            return Err(crate::error(
                "non-differentiable MOS1 small-signal response at a channel boundary",
            ));
        }

        let intrinsic = self.cox != 0. && self.ac_charge_integrable();
        if self.gamma != 0. {
            // The forward continuation of threshold is C1 but not C2. A
            // bulk tie fixes the bias. Otherwise only a nonzero dependence
            // of current or charge on this endpoint exposes the jump.
            for i in [s, d] {
                if self.terminals[3] == self.terminals[i] || (x[3] - x[i]).abs() > tol {
                    continue;
                }
                // Each intrinsic charge has its opposite on the gate.
                // A terminal tied to the gate contributes no net charge.
                let affects_charge = intrinsic
                    && self
                        .intrinsic_charge(&ch, x)
                        .iter()
                        .zip(self.terminals)
                        .any(|(q, node)| node != self.terminals[1] && q.g[i] != 0.);
                if (i == s && !tied && u.v > 0.) || affects_charge {
                    return Err(crate::error(
                        "non-differentiable MOS1 body effect at zero bias",
                    ));
                }
            }
        }
        if self.cox != 0. || self.meyer_cox != 0. {
            let phi = self.phi.max(0.);
            // Even in cutoff, swapping the active source changes the Meyer
            // partition above accumulation and the Ward–Dutton sheet in its ramp.
            if reversal {
                let smooth = if intrinsic {
                    u.v < -0.25 * MEYER_MIN_VDSAT - tol
                } else {
                    u.v <= -phi - tol
                };
                if !smooth {
                    return Err(crate::error(
                        "non-differentiable MOS1 gate charge at drain reversal",
                    ));
                }
                // Meyer is fully accumulated. Ward–Dutton still needs the
                // independent depletion check below.
                if !intrinsic {
                    return Ok(());
                }
            }
            // Meyer uses source overdrive. Ward–Dutton uses the smoothed
            // depletion coordinate, which can differ even in cutoff.
            let dep = if intrinsic {
                self.depletion_overdrive(&ch, x).0.v
            } else {
                u.v
            };
            // Only Meyer distributes the half-phi corner to the channel.
            let gate_bulk = self.terminals[1] != self.terminals[3];
            if ((gate_bulk || !intrinsic) && (dep + 0.5 * phi).abs() <= tol)
                || (gate_bulk && (dep + phi).abs() <= tol)
            {
                return Err(crate::error(
                    "non-differentiable MOS1 gate charge at a depletion boundary",
                ));
            }
        }
        Ok(())
    }

    fn small_signal(&self, x: &[f64], axis: usize) -> Channel {
        self.direction(x, Axis::Voltage(axis))
    }

    fn direction(&self, x: &[f64], axis: Axis) -> Channel {
        let sign = self.sign();
        let (d, s) = if sign * (x[0] - x[2]) < 0. {
            (2, 0)
        } else {
            (0, 2)
        };
        let x: [Jet; 4] = from_fn(|i| {
            let mut z = Jet::constant(x[i]);
            z.g[i] = 1.;
            z.dx = axis.voltage(i);
            z
        });
        let overdrive = |i: usize| {
            let b = (x[3] - x[i]).scale(sign);
            let (von, body) = self.threshold(b.v);
            let curve = if b.v < 0. {
                0.5 * body / (self.phi.max(0.) - b.v)
            } else {
                0.
            };
            let mut threshold = b.map(von, -body, -curve);
            if let Axis::Gamma { dvth } = axis {
                // Von and VTH already share the thermal shift. Their
                // difference contains only the bias-dependent body term.
                threshold.dx = dvth + (von - self.vth) / self.gamma;
                threshold.h = threshold.g.map(|v| v / self.gamma);
            }
            (x[1] - x[i]).scale(sign) - threshold
        };
        let (u, v) = (overdrive(s), overdrive(d));
        let vds = (x[d] - x[s]).scale(sign);
        let drop = if u.v < vds.v { u } else { vds };
        let current = if u.v > 0. {
            (drop * (u - drop.scale(0.5)) * (Jet::constant(1.) + vds.scale(self.lambda)))
                .scale(self.kp * self.w / self.l)
        } else {
            Jet::default()
        };
        Channel {
            axis,
            d,
            s,
            u,
            v,
            vds,
            current,
        }
    }

    fn depletion_overdrive(&self, ch: &Channel, x: &[f64]) -> (Jet, Jet) {
        let Channel { s, u, v, .. } = *ch;
        let gate = |pin: usize| {
            let mut z = Jet::constant(self.sign() * (x[1] - x[pin]) - self.vth);
            z.g[1] = self.sign();
            z.g[pin] = -self.sign();
            z.dx = match ch.axis {
                Axis::Voltage(i) => z.g[i],
                Axis::Gamma { dvth } => -dvth,
            };
            z
        };
        if self.gamma == 0. {
            (gate(3), Jet::default())
        } else if self.phi <= 0. {
            (u, gate(s) - u)
        } else {
            let span = |diff: Jet| {
                let r = detmath::hypot(diff.v, MEYER_MIN_VDSAT);
                diff.map(
                    r,
                    diff.v / r,
                    detmath::powi(MEYER_MIN_VDSAT, 2) / detmath::powi(r, 3),
                )
            };
            let width = Jet::constant(MEYER_MIN_VDSAT);
            let dep = (u + v + span(u - v) - width).scale(0.5);
            let shift = self.depletion_shift();
            let bulk = gate(3);
            let [qs, qd] = [bulk - u, bulk - v].map(|gap| {
                let (value, slope, curve) = shift(gap.v);
                let mut q = gap.map(value, slope, curve);
                if matches!(ch.axis, Axis::Gamma { .. }) {
                    // The inverse depletion law is q = gamma * f(g - q).
                    // The common VTH shift cancels in the gap. Its conversion
                    // to the depletion law's 300.15 K reference still moves g.
                    // Differentiate q and its slope with respect to gamma.
                    let phi = surface_potential(self.phi, self.kelvin(), 300.15).max(0.);
                    let dg = detmath::sqrt(self.phi) - detmath::sqrt(phi) - value / self.gamma;
                    q.dx += value / self.gamma + slope * dg;
                    let ds = slope * (1. - slope) / self.gamma + curve * dg;
                    for (h, g) in q.h.iter_mut().zip(gap.g) {
                        *h += ds * g;
                    }
                }
                q
            });
            let delta = span(u - v + (qs - qd)) - span(u - v);
            (dep, (qs + qd + delta).scale(0.5))
        }
    }

    fn intrinsic_charge(&self, ch: &Channel, x: &[f64]) -> [Jet; 4] {
        let Channel { d, s, u, v, .. } = *ch;
        let mut charges = [Jet::default(); 4];
        let k = Jet::constant;
        let span = 0.5 * MEYER_MIN_VDSAT;
        let (dep, shift) = self.depletion_overdrive(ch, x);
        let phi = self.phi.max(0.);
        let depth = if dep.v >= 0. {
            k(0.)
        } else if dep.v <= -phi {
            k(1.)
        } else {
            dep.scale(-1. / phi)
        };
        let weak = (dep + k(0.25 * phi)).ramp(k(0.25 * phi));
        let mobile = dep.ramp(k(0.5 * span));
        let qgb = dep * depth + depth.square().scale(0.5 * phi) + (weak - mobile).scale(2. / 3.);
        charges[3] = (qgb + shift).scale(-1.);
        let sheet = u.ramp(k(0.5 * span));
        if sheet.v != 0. {
            let ratio = (u - v).scale(1. / span);
            let width = if ratio.v >= 1. {
                k(0.)
            } else {
                (k(1.) - ratio.square()).scale(0.5 * span)
            };
            let end = v.ramp(width);
            let inverse = (sheet + end).inv();
            for (i, a, b) in [(d, end, sheet), (s, sheet, end)] {
                let r = b * inverse;
                charges[i] = (a.scale(3.) + b * r * (k(1.) + r)).scale(-2. / 15.);
            }
        }
        charges[1] = (charges[0] + charges[2] + charges[3]).scale(-1.);
        charges
    }

    /// Derivative of the local F, G and C stamps with respect to signed VTO,
    /// KP or channel length modulation at fixed terminal voltages.
    pub(crate) fn process_stamp(&self, x: &[f64], axis: &str, out: &mut LocalStamp) {
        let ch = self.small_signal(x, 1);
        let Channel {
            d,
            s,
            u,
            vds,
            current,
            ..
        } = ch;
        let sign = self.sign();
        if axis == "vth0" {
            self.stamp_partial(x, &ch, out);
            out.scale(-1.);
            out.f[d] = -sign * self.multiplier * current.g[1];
            out.f[s] = -out.f[d];
            return;
        }
        out.clear(4);
        if u.v <= 0. {
            return;
        }
        let drop = if u.v < vds.v { u } else { vds };
        let base = drop * (u - drop.scale(0.5));
        let partial = if axis == "kp" {
            base * (Jet::constant(1.) + vds.scale(self.lambda))
        } else {
            (base * vds).scale(self.kp)
        };
        let partial = partial.scale(sign * self.multiplier * self.w / self.l);
        out.f[d] = partial.v;
        out.f[s] = -partial.v;
        for j in 0..4 {
            out.jf[4 * d + j] = partial.g[j];
            out.jf[4 * s + j] = -partial.g[j];
        }
    }

    pub(super) fn ac_partial(&self, x: &[f64], axis: usize, out: &mut LocalStamp) {
        self.stamp_partial(x, &self.small_signal(x, axis), out);
    }

    // For nonzero GAMMA return the equivalent gate-voltage change for
    // channel noise and the Meyer partition, both functions of overdrive.
    pub(crate) fn gamma_stamp(
        &self,
        x: &[f64],
        nominal_phi: f64,
        out: &mut LocalStamp,
    ) -> Option<f64> {
        if self.gamma == 0. {
            return None;
        }
        // Differentiate apply_temperature at the model's actual TNOM.
        let dvth = detmath::sqrt(self.phi.max(0.)) - detmath::sqrt(nominal_phi.max(0.));
        let ch = self.direction(x, Axis::Gamma { dvth });
        self.stamp_partial(x, &ch, out);
        out.f[ch.d] = self.sign() * self.multiplier * ch.current.dx;
        out.f[ch.s] = -out.f[ch.d];
        Some(self.sign() * ch.u.dx)
    }

    fn stamp_partial(&self, x: &[f64], ch: &Channel, out: &mut LocalStamp) {
        let Channel {
            axis,
            d,
            s,
            u,
            vds,
            current,
            ..
        } = *ch;
        let sign = self.sign();
        let mut jf = [0.; 16];
        let mut jq = [0.; 16];
        for j in 0..4 {
            jf[4 * d + j] = sign * current.h[j];
            jf[4 * s + j] = -jf[4 * d + j];
        }
        if self.cox != 0. {
            let c = sign * self.cox * self.w * self.l;
            if self.ac_charge_integrable() {
                for (i, q) in self.intrinsic_charge(ch, x).iter().enumerate() {
                    for j in 0..4 {
                        jq[4 * i + j] = c * q.h[j];
                    }
                }
            } else {
                for (i, (_, a, b)) in [d, s, 3].into_iter().zip(self.meyer_partition(u.v, vds.v)) {
                    pair(&mut jq, 1, i, sign * c * (a * u.dx + b * vds.dx));
                }
            }
        }
        let vt = K_OVER_Q * self.kelvin();
        for (i, isat) in [0, 2].into_iter().zip(self.saturation_currents()) {
            let dv = sign * (axis.voltage(3) - axis.voltage(i));
            if dv == 0. {
                continue;
            }
            let v = sign * (x[3] - x[i]);
            let [_, _, dg, _] = Self::junction(v, isat, vt);
            pair(&mut jf, i, 3, dv * dg);
            if self.cj != 0. {
                let at = v.min(0.5 * self.pb);
                let cap = depletion(at, self.cj, self.mj, self.pb, 0.5).1;
                pair(&mut jq, i, 3, dv * cap * self.mj / (self.pb - at));
            }
        }
        out.dq_dt.clear();
        self.store::<false, _>(&mut out.f, [0.; 4]);
        self.store::<false, _>(&mut out.q, [0.; 4]);
        self.store::<false, _>(&mut out.jf, jf);
        self.store::<false, _>(&mut out.jq, jq);
    }
}
type NoisePartials = ([f64; 4], Vec<(&'static str, f64)>);
impl Mos1 {
    // All currents here are per copy. The PSD returned by the device
    // already includes the number of statistically independent copies.
    pub(crate) fn noise_partials(
        &self,
        x: &[f64],
        hz: f64,
        oxide: Option<&Oxide>,
    ) -> crate::Result<NoisePartials> {
        // A shorted channel injects no noise. Both id and gm vanish,
        // so the logarithmic derivatives below would be undefined.
        if self.terminals[0] == self.terminals[2] {
            return Ok(([0.; 4], Vec::new()));
        }
        let ch = self.small_signal(x, 1);
        let Channel {
            u, current, vds, s, ..
        } = ch;
        let id = current.v;
        let gm = current.g[1];
        // Match the source hooks' channel rounding. The differentiated
        // polynomial above applies beta last and can round differently.
        let (noise_id, noise_gm, _) = self.noise_bias(x);
        let white = self.white_power(noise_gm);
        let flicker = if self.kf == 0. {
            0.
        } else {
            self.flicker_law(noise_id, noise_gm).density(hz)?
        };
        let (di, dg) = if u.v <= 0. {
            (0., 0.)
        } else if self.nlev == 2 {
            (0., (white + 2. * flicker) / gm)
        } else {
            (self.af * flicker / id, white / gm)
        };
        let dx = from_fn(|i| di * current.g[i] + dg * current.h[i]);
        let scale = di * id + dg * gm;
        let threshold = -dx[1];
        let mut params = Vec::with_capacity(5 + usize::from(oxide.is_some()));
        params.extend([
            (
                "w",
                (scale - if self.nlev == 0 { 0. } else { flicker }) / self.w,
            ),
            (
                "l",
                (-scale
                    - if self.nlev == 0 {
                        2. * flicker
                    } else {
                        flicker
                    })
                    / self.l,
            ),
            ("vth0", threshold),
            ("kp", scale / self.kp),
            ("lambda", scale * vds.v / (1. + self.lambda * vds.v)),
        ]);
        if let Some(o) = oxide {
            let body_shift = if o.derived_gamma {
                self.sign() * (x[1] - x[s]) - u.v - self.vth
            } else {
                0.
            };
            let gain = if o.derived_kp { scale } else { 0. };
            params.push((
                "tox",
                (flicker - gain + threshold * self.sign() * (o.threshold_slope + body_shift))
                    / o.tox,
            ));
        }
        Ok((dx, params))
    }
}
