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
struct Nominal {
    vto: f64,
    beta: f64,
    isat: f64,
    beta_scale: f64,
    isat_scale: f64,
    cubic_slope: f64,
}

struct Channel {
    v: f64,
    a: f64,
    b: f64,
    delta: f64,
    shape: f64,
    gain: f64,
    gm: f64,
    gd: f64,
}

#[derive(Debug)]
pub(crate) struct Jfet {
    nominal: Nominal,
    nodes: Vec<Node>,
    series: Vec<(usize, usize, f64)>,
    sign: f64,
    m: f64,
    t: f64,
    vt: f64,
    isat: f64,
    vcrit: f64,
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
    pub(crate) fn polarity(&self) -> f64 {
        self.sign
    }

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
        let is0 = get("is", 1e-14);
        let is_temp = exp((ratio - 1.) * get("eg", 1.11) / vt + get("xti", 0.) * log(ratio));
        let isat = is0 * area * is_temp;
        let v0 = get("vto", -2.);
        let vto = v0 + dt * get("vtotc", -get("tcv", 0.));
        let beta0 = get("beta", 1e-4);
        let beta_temp = exp(if given("betatce") {
            log(1.01) * dt * get("betatce", 0.)
        } else {
            log(ratio) * get("bex", 0.)
        });
        let beta = area * beta0 * beta_temp;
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
            nominal: Nominal {
                vto: v0,
                beta: beta0,
                isat: is0,
                beta_scale: area * beta_temp,
                isat_scale: area * is_temp,
                cubic_slope: if b == 1. { 0. } else { cubic / (p - v0) },
            },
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
            vcrit: if isat > 0. {
                super::junction_critical(isat, vt)
            } else {
                0.
            },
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
    fn channel_law(&self, x: &[f64]) -> Channel {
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
        Channel {
            v,
            a,
            b,
            delta,
            shape,
            gain,
            gm,
            gd,
        }
    }

    #[inline]
    fn channel(&self, x: &[f64]) -> (f64, f64, f64) {
        let c = self.channel_law(x);
        (c.gain * c.shape, c.gm, c.gd)
    }

    // Hold the conducting source fixed when taking the drain derivative.
    fn orient(&self, pins: &mut [f64; 3]) -> f64 {
        let vds = self.sign * (pins[0] - pins[2]);
        if vds < 0. {
            pins.swap(0, 2);
        }
        vds
    }

    pub(crate) fn point(
        &self,
        mut pins: [f64; 3],
        caps: crate::TerminalCaps,
    ) -> crate::DevicePoint {
        let vds = self.orient(&mut pins);
        let drive = self.sign * (pins[1] - pins[2]);
        let vov = drive - self.vto;
        let (_, gm, gd) = self.channel(&pins);
        crate::DevicePoint {
            ft: crate::DevicePoint::transition_frequency(self.m * gm, caps.c[4]),
            caps,
            gm: self.m * gm,
            gds: self.m * gd,
            reversed: vds < 0.,
            drive,
            vov: Some(vov),
            headroom: vds.abs() - vov.max(0.),
        }
    }

    // Measure only the channel. The gate junctions and numerical shunts
    // are not part of the drain-to-source drive.
    pub(crate) fn channel_drive(&self, mut bias: [f64; 3]) -> super::ChannelDrive {
        let reversed = self.orient(&mut bias) < 0.;
        let (id, gm, gds) = self.channel(&bias);
        super::ChannelDrive {
            reversed,
            current: self.sign * self.m * id,
            drain_conductance: self.m * gds,
            gm: self.m * gm,
            gmbs: 0.,
        }
    }

    #[inline]
    fn gate_junction(&self, v: f64, isat: f64) -> (f64, f64) {
        if v < -3. * self.vt {
            let a = 3. * self.vt / (std::f64::consts::E * v);
            let d = isat * a * a * a;
            (-isat - d, 3. * d / v)
        } else if v == 0. && isat > 0. {
            (isat * v, isat / self.vt)
        } else {
            let (_, i, g) = super::diode_tangent(v, isat, self.vt);
            (i, g)
        }
    }

    fn gate(&self, v: f64) -> (f64, f64) {
        let (i, g) = self.gate_junction(v, self.isat);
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
        let (q, cap) = super::depletion_curve(v, c, 0.5, self.pb, self.fc).at_bias;
        (self.m * self.sign * q, self.m * cap)
    }
}

impl super::TransistorSensitivity for Jfet {
    fn parameters(&self) -> Vec<(&'static str, f64)> {
        let p = &self.nominal;
        vec![
            ("vto", p.vto),
            ("beta", p.beta),
            ("lambda", self.lambda),
            ("is", p.isat),
        ]
    }

    fn partial(&self, axis: &str, x: &[f64], out: &mut LocalStamp) -> Result<()> {
        out.clear(self.nodes.len());
        let p = &self.nominal;
        let scale = self.m * self.sign;
        if axis == "is" {
            // Gate leakage is linear in IS on both sides of -3 VT. GMIN
            // and depletion charge are independent of this parameter.
            for j in [0, 2] {
                let v = self.sign * (x[1] - x[j]);
                let di = scale * self.gate_junction(v, p.isat_scale).0;
                out.f[1] += di;
                out.f[j] -= di;
            }
        } else {
            let c = self.channel_law(x);
            let di = match axis {
                // Both overdrives move by -dVTO. The cubic coefficient
                // also depends on the unscaled PB - VTO on the model card.
                "vto" if self.b == 1. => -c.gm,
                "vto" => {
                    -c.gm + c.gain * c.delta * p.cubic_slope * (c.a * c.a + c.a * c.b + c.b * c.b)
                }
                "beta" => p.beta_scale * (1. + self.lambda * c.v.abs()) * c.shape,
                "lambda" => self.beta * c.v.abs() * c.shape,
                _ => return Err(error("unknown JFET parameter")),
            };
            out.f[0] = scale * di;
            out.f[2] = -out.f[0];
        }
        Ok(())
    }
}

impl DeviceEval for Jfet {
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn check_paired_ac_mismatch(&self) -> Result<()> {
        // Each sweep evaluates the full JFET stamp at its own bias.
        Ok(())
    }
    fn check_ac_sensitivity(&self) -> Result<()> {
        Err(error("JFET small-signal sensitivity is unsupported"))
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
                let v = super::pnjlim(b, a, self.vt, self.vcrit);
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
    fn source_follower_dc_and_transient_sensitivity() -> Result<()> {
        super::super::sensitivity::certify_transistor(
            [
                ("j1.vto", -1.6),
                ("j1.beta", 1.2e-3),
                ("j1.lambda", 0.05),
                ("j1.is", 2e-7),
            ],
            |[vto, beta, lambda, isat]| {
                format!(
                    "Vdd d 0 5
Vin g 0 SIN(0.2 0.18 35meg)
J1 d g out jmod area=1.3 m=1.5 temp=42
Rs out 0 1.5k
Cl out 0 4p
.model jmod NJF(VTO={vto} BETA={beta} LAMBDA={lambda} IS={isat} B=0.77 VTOTC=2m BEX=-0.5 RD=15 RS=10 CGS=3p CGD=1p)"
                )
            },
        )
    }

    #[test]
    fn checkpointed_adjoint_source_follower_vto_sensitivity() -> Result<()> {
        use crate::adjoint::{AdjointTape, TransientObjective, TransientParameter};
        use crate::checkpoint_sens::{checkpointed_transient_sensitivity, CheckpointSchedule};
        use crate::{parse_netlist, Config, Simulator};

        const VTO: f64 = -1.6;
        const OFFSET: f64 = 0.2;
        const STOP: f64 = 5.1e-9;
        let start = |vto: f64, offset: f64| {
            let c = parse_netlist(&format!(
                ".options gmin=0 reltol=1e-10 abstol=1e-15 vntol=1e-12
Vdd d 0 5
Vin g 0 SIN({offset} 0.18 35meg)
J1 d g out jmod
Rs out 0 1.5k
Cl out 0 4p
.model jmod NJF(VTO={vto} BETA=1.2m LAMBDA=0.05 IS=0 RD=15 RS=10)"
            ))?;
            let config = Config {
                initial_step: 2e-10,
                max_step: 2e-10,
                adaptive: false,
                ..Config::default()
            };
            Simulator::new(c, config, vec![], true)
        };
        let mut sim = start(VTO, OFFSET)?;
        let out = sim.circuit.node("out").unwrap();
        let objective = TransientObjective::Terminal(out);
        // The checkpoint catalog accepts source offsets. With B=1 and no
        // gate leakage or junction charge, Vin and VTO enter only as
        // Vin - VTO, including at the initial DC solve.
        let result = checkpointed_transient_sensitivity(
            &mut sim,
            STOP,
            out,
            &[TransientParameter::Primitive("vin.offset".into())],
            CheckpointSchedule::single_sweep(4)?,
        )?;
        assert!(result.replayed_steps > 0 && result.peak_checkpoints <= 4);
        let checkpointed = -result.gradients[0].derivative;
        let tape = AdjointTape::record(&mut start(VTO, OFFSET)?, STOP)?;
        let (_, full) = tape.objective_gradient(
            objective,
            &[TransientParameter::Primitive("j1.vto".into())],
            1,
        )?;
        assert!((checkpointed - full[0].derivative).abs() <= 1e-12);
        let sample = |vto, offset| result.replay_objective(start(vto, offset)?, objective);
        for h in [2e-4, 1e-4] {
            let dvto = (sample(VTO + h, OFFSET)? - sample(VTO - h, OFFSET)?) / (2. * h);
            let dvin = (sample(VTO, OFFSET + h)? - sample(VTO, OFFSET - h)?) / (2. * h);
            for (name, fd, analytic) in [
                ("j1.vto", dvto, checkpointed),
                ("vin.offset", dvin, result.gradients[0].derivative),
            ] {
                let relative = ((analytic - fd) / fd).abs();
                assert!(
                    relative <= 1e-6,
                    "{name} h={h} adjoint={analytic} fd={fd} rel={relative}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn reversed_pjf_linear_region_sensitivity() -> Result<()> {
        super::super::sensitivity::certify_transistor(
            [
                ("j2.vto", -1.6),
                ("j2.beta", 1.2e-3),
                ("j2.lambda", 0.07),
                ("j2.is", 1e-6),
            ],
            |[vto, beta, lambda, isat]| {
                format!(
                    "Vdd d 0 -0.75
Vin g 0 SIN(-0.2 0.1 35meg)
J2 out g d pj
Rs out 0 1.5k
Cl out 0 4p
.model pj PJF(VTO={vto} BETA={beta} LAMBDA={lambda} IS={isat} CGS=3p CGD=1p)"
                )
            },
        )
    }

    #[test]
    fn flicker_noise_uses_pure_channel_current() {
        let nodes: Vec<Node> = (0..3).map(Node).collect();
        let j = Jfet {
            nominal: Nominal {
                vto: -2.,
                beta: 1e-4,
                isat: 1e-14,
                beta_scale: 1.,
                isat_scale: 1.,
                cubic_slope: 0.,
            },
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
            vcrit: crate::device::junction_critical(1e-14, 0.025851999786435),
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
