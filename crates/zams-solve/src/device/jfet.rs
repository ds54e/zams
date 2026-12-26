//! Level-one junction FET. Use intrinsic D,G,S first, then optional
//! external terminals. AREA scales geometry, M counts independent copies.
use super::{DeviceEval, EvalFlags, EvalPoint, LocalStamp, NoiseCapability, PowerLaw, BOLTZMANN};
use crate::{
    detmath::{exp, expm1, log, log1p},
    error, Node, Result,
};

const REF: f64 = 300.15;
const KQ: f64 = BOLTZMANN / 1.602176634e-19;
fn potential_shift(t: f64) -> f64 {
    let gap = 1.16 - 7.02e-4 * t * t / (t + 1108.);
    gap - t / REF * 1.1150877 - 3. * KQ * t * log(t / REF)
}

#[derive(Debug)]
pub(crate) struct Jfet {
    nodes: Vec<Node>,
    series: Vec<(usize, usize, f64)>,
    sign: f64,
    m: f64,
    t: f64,
    vt: f64,
    isat: f64,
    gmin: f64,
    vto: f64,
    beta: f64,
    lambda: f64,
    b: f64,
    cubic: f64,
    cgd: f64,
    cgs: f64,
    pb: f64,
    fc: f64,
    kf: f64,
    af: f64,
}

impl Jfet {
    pub(crate) fn external_pins(&self) -> [usize; 3] {
        let mut pins = [0, 1, 2];
        for &(inner, outer, _) in &self.series {
            pins[inner] = outer;
        }
        pins
    }

    pub fn new(
        nodes: [Node; 3],
        card: &crate::ModelCard,
        instance: (f64, f64),
        temperatures: (f64, f64),
        gmin: f64,
        mut private: impl FnMut() -> Node,
    ) -> Result<Self> {
        let (area, m) = instance;
        let (t, nom) = temperatures;
        let get = |key: &str, default| {
            card.numeric
                .iter()
                .find(|(k, _)| k == key)
                .map_or(default, |(_, v)| *v)
        };
        let given = |key: &str| card.numeric.iter().any(|(k, _)| k == key);
        let tn = get("tnom", nom) + 273.15;
        let vt = KQ * t * get("n", 1.);
        let ratio = t / tn;
        let dt = t - tn;
        let isat = get("is", 1e-14)
            * area
            * exp((ratio - 1.) * get("eg", 1.11) / vt + get("xti", 0.) * log(ratio));
        let v0 = get("vto", -2.);
        let vto = v0 + dt * get("vtotc", -get("tcv", 0.));
        let beta = area
            * get("beta", 1e-4)
            * exp(if given("betatce") {
                log(1.01) * dt * get("betatce", 0.)
            } else {
                log(ratio) * get("bex", 0.)
            });
        let p = get("pb", 1.);
        let p0 = (p - potential_shift(tn)) * REF / tn;
        let pb = p0 * t / REF + potential_shift(t);
        let scale = |v, temp| 1. + 0.5 * (4e-4 * (temp - REF) - (v - p0) / p0);
        let cap = area * scale(pb, t) / scale(p, tn);
        let b = get("b", 1.);
        let cubic = if b == 1. { 0. } else { (1. - b) / (p - v0) };
        for (key, value) in [
            ("area", area),
            ("m", m),
            ("temperature", t),
            ("tnom", tn),
            ("thermal voltage", vt),
            ("pb", pb),
            ("capacitance scale", cap),
        ] {
            super::positive_parameter("JFET", key, value)?;
        }
        if ![isat, beta, cubic, vto].iter().all(|v| v.is_finite()) {
            return Err(error("invalid JFET temperature scaling"));
        }
        let resistances = [(0, get("rd", 0.)), (2, get("rs", 0.))];
        let count = resistances.iter().filter(|(_, r)| *r > 0.).count();
        let mut series = Vec::with_capacity(count);
        let mut pins = Vec::with_capacity(3 + count);
        pins.extend(nodes);
        for (i, r) in resistances {
            if r > 0. {
                series.push((i, pins.len(), area * m / r));
                pins.push(pins[i]);
                pins[i] = private();
            }
        }
        Ok(Self {
            nodes: pins,
            series,
            sign: match card.model_type.as_str() {
                "njf" => 1.,
                "pjf" => -1.,
                _ => return Err(error("expected NJF or PJF model")),
            },
            m,
            t,
            vt,
            isat,
            gmin,
            vto,
            beta,
            lambda: get("lambda", 0.),
            b,
            cubic,
            cgd: cap * get("cgd", 0.),
            cgs: cap * get("cgs", 0.),
            pb,
            fc: get("fc", 0.5).min(0.95),
            kf: get("kf", 0.),
            af: get("af", 1.),
        })
    }

    // Subtract the channel charge polynomials at the two ends. Above
    // pinch-off the downstream contribution and its derivative vanish.
    #[inline]
    fn channel(&self, x: &[f64]) -> (f64, f64, f64) {
        let v = self.sign * (x[0] - x[2]);
        let u = self.sign * (x[1] - x[2]) - self.vto;
        let a = u.max(0.);
        let b = (u - v).max(0.);
        let delta = if a > 0. && b > 0. { v } else { a - b };
        let gain = self.beta * (1. + self.lambda * v.abs());
        // Default square law. Keep the full expression when the quadratic
        // factor can overflow, since zero times infinity produces NaN.
        // The zero addend preserves the sign when both ends are -0.
        let sum = a + b;
        let (shape, gm, gd) = if self.b == 1. && sum <= 1e150 {
            (delta * (sum + 0.), gain * delta * 2., gain * b * 2.)
        } else {
            (
                delta * (self.b * sum + self.cubic * (a * a + a * b + b * b)),
                gain * delta * (2. * self.b + 3. * self.cubic * sum),
                gain * b * (2. * self.b + 3. * self.cubic * b),
            )
        };
        let gd = gd + self.beta * self.lambda * v.signum() * shape;
        (gain * shape, gm, gd)
    }
    fn gate(&self, v: f64) -> (f64, f64) {
        let (i, g) = if v < -3. * self.vt {
            let a = 3. * self.vt / (std::f64::consts::E * v);
            let d = self.isat * a * a * a;
            (-self.isat - d, 3. * d / v)
        } else if v == 0. && self.isat > 0. {
            (self.isat * v, self.isat / self.vt)
        } else {
            let (_, i, g) = super::diode_charge::diode_tangent_math::<true>(v, self.isat, self.vt);
            (i, g)
        };
        (i + self.gmin * v, g + self.gmin)
    }

    // Both the transient stamp and UIC use the physical gate-to-terminal
    // voltage, including for a PJF and for private drain/source rows.
    pub(crate) fn gate_charge(&self, terminal: usize, volts: f64) -> (f64, f64) {
        let c = if terminal == 0 { self.cgd } else { self.cgs };
        if c == 0. {
            return (0., 0.);
        }
        self.junction_charge(self.sign * volts, c)
    }

    fn junction_charge(&self, v: f64, c: f64) -> (f64, f64) {
        if v == 0. {
            return (self.m * self.sign * (c * v), self.m * c);
        }
        // Specialize the common side of the junction knee at M = 1/2.
        // Retain the general law's log1p, exp and expm1 rounding sequence.
        if v <= self.fc * self.pb {
            let z = 0.5 * log1p(-v / self.pb);
            let cap = c * exp(-z);
            let q = -c * (self.pb * (expm1(z) / 0.5));
            if cap.is_normal() && q.is_normal() {
                return (self.m * self.sign * q, self.m * cap);
            }
        }
        let (q, cap) = super::depletion_curve_math::<true>(v, c, 0.5, self.pb, self.fc).at_bias;
        (self.m * self.sign * q, self.m * cap)
    }
}

impl DeviceEval for Jfet {
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn supports_adjoint(&self) -> bool {
        false
    }
    fn check_sensitivity(&self) -> Result<()> {
        Err(error("JFET sensitivity is unsupported"))
    }
    fn check_ac_sensitivity(&self) -> Result<()> {
        self.check_sensitivity()
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.cgs != 0. || self.cgd != 0.
    }
    fn charge_entry(&self, r: usize, c: usize) -> bool {
        [(0, self.cgd), (2, self.cgs)]
            .into_iter()
            .any(|(k, cap)| cap != 0. && [k, 1].contains(&r) && [k, 1].contains(&c))
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"Jfet");
        h.numbers(&[
            self.sign,
            self.m,
            self.t,
            self.vt,
            self.isat,
            self.gmin,
            self.vto,
            self.beta,
            self.lambda,
            self.b,
            self.cubic,
            self.cgd,
            self.cgs,
            self.pb,
            self.fc,
            self.kf,
            self.af,
        ]);
        for &(i, _, g) in &self.series {
            h.numbers(&[i as f64, g]);
        }
        Some(h.0)
    }
    fn noise_capability(&self) -> NoiseCapability {
        if self.kf == 0. {
            NoiseCapability::WhiteOnly
        } else {
            NoiseCapability::Colored
        }
    }
    fn model_flicker(&self) -> bool {
        true
    }
    fn white_noise_sources(&self, x: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
        let k = 4. * BOLTZMANN * self.t;
        let mut sources = Vec::with_capacity(1 + self.series.len());
        sources.push((
            self.nodes[0],
            self.nodes[2],
            k * self.m * (2. / 3.) * self.channel(x).1.abs(),
        ));
        for &(i, j, g) in &self.series {
            sources.push((self.nodes[i], self.nodes[j], k * g));
        }
        Ok(sources)
    }
    fn flicker_noise_sources(&self, x: &[f64]) -> Result<Vec<(Node, Node, PowerLaw)>> {
        if self.kf == 0. {
            return Ok(vec![]);
        }
        let id = self.channel(x).0;
        let pwr = self.m * self.kf * exp(self.af * log(id.abs().max(1e-38)));
        Ok(vec![(
            self.nodes[0],
            self.nodes[2],
            PowerLaw { pwr, exp: 1. },
        )])
    }
    fn dc_junctions(&self, visit: &mut dyn FnMut(Node, Node, f64, f64)) {
        for k in [0, 2] {
            let (a, c) = if self.sign > 0. { (1, k) } else { (k, 1) };
            visit(self.nodes[a], self.nodes[c], self.isat * self.m, self.vt);
        }
    }
    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        let mut alpha = 1f64;
        for i in [0, 2] {
            let a = self.sign * (old[1] - old[i]);
            let b = self.sign * (new[1] - new[i]);
            if a != b && self.isat > 0. {
                let v = super::pnjlim(b, a, self.vt, super::junction_critical(self.isat, self.vt));
                alpha = alpha.min(((v - a) / (b - a)).clamp(1e-12, 1.));
            }
        }
        alpha
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let n = self.nodes.len();
        let (id, gm, gd) = self.channel(p.x);
        for (j, m) in [(0, self.m), (2, -self.m)] {
            s.f[j] += self.sign * m * id;
            s.jf[j * n] += m * gd;
            s.jf[j * n + 1] += m * gm;
            s.jf[j * n + 2] -= m * (gd + gm);
        }
        #[inline(always)]
        fn pair(f: &mut [f64], jac: &mut [f64], n: usize, i: usize, j: usize, y: f64, g: f64) {
            f[i] += y;
            f[j] -= y;
            jac[i * n + i] += g;
            jac[j * n + j] += g;
            jac[i * n + j] -= g;
            jac[j * n + i] -= g;
        }
        for (j, c) in [(0, self.cgd), (2, self.cgs)] {
            let v = self.sign * (p.x[1] - p.x[j]);
            let (i, g) = self.gate(v);
            pair(
                &mut s.f,
                &mut s.jf,
                n,
                1,
                j,
                self.m * self.sign * i,
                self.m * g,
            );
            if c != 0. {
                let (q, cap) = self.junction_charge(v, c);
                pair(&mut s.q, &mut s.jq, n, 1, j, q, cap);
            }
        }
        for &(i, j, g) in &self.series {
            pair(&mut s.f, &mut s.jf, n, i, j, g * (p.x[i] - p.x[j]), g);
        }
        EvalFlags::default()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn flicker_noise_uses_pure_channel_current() {
        let nodes: Vec<Node> = (0..3).map(Node).collect();
        let j = Jfet {
            nodes: nodes.clone(),
            series: vec![],
            sign: 1.,
            m: 1.,
            t: 300.15,
            beta: 1e-4,
            vto: -2.,
            lambda: 0.01,
            b: 1.,
            cubic: 0.,
            isat: 1e-14,
            vt: 0.025851999786435,
            gmin: 1e-12,
            kf: 1e-18,
            af: 1.,
            cgd: 0.,
            cgs: 0.,
            pb: 0.8,
            fc: 0.5,
        };
        let x = [2., 0.5, 0.];
        let sources = j.flicker_noise_sources(&x).unwrap();
        assert_eq!(sources.len(), 1);
        let id_channel = j.channel(&x).0;
        assert!(id_channel > 0.);
        let expected = j.m * j.kf * exp(j.af * log(id_channel.abs().max(1e-38)));
        assert_eq!(sources[0].2.pwr.to_bits(), expected.to_bits());
    }
}
