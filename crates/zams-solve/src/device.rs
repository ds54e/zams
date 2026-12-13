//! Terminal-local device laws. Currents and charges are positive into each terminal.
use crate::{pnjlim, Node};
pub use zams_api::noise::NoiseCapability;
mod bjt;
pub use bjt::{Bjt, BjtModel, BjtType};
mod diode_charge;
pub(crate) use diode_charge::{
    diode_tangent, junction_tangent, Breakdown, DepletionScale, DiodeCharge,
};
pub use diode_charge::{DiodeCapacitance, DiodeModel, FoundryDiodeModel};
mod tabulated;
pub use tabulated::TabulatedPassive;

/// Voltages in the exact order returned by `DeviceEval::nodes`, including ground.
pub struct EvalPoint<'a> {
    pub x: &'a [f64],
    pub time: f64,
    pub init_lim: bool,
    pub enable_lim: bool,
    pub tran: bool,
}

#[derive(Clone, Debug, Default)]
pub struct LocalStamp {
    pub f: Vec<f64>,
    pub q: Vec<f64>,
    pub jf: Vec<f64>,
    pub jq: Vec<f64>,
    /// Explicit charge derivative at fixed terminal voltages (empty means zero).
    pub dq_dt: Vec<f64>,
}
impl LocalStamp {
    pub fn clear(&mut self, m: usize) {
        self.dq_dt.clear();
        for (v, len) in [
            (&mut self.f, m),
            (&mut self.q, m),
            (&mut self.jf, m * m),
            (&mut self.jq, m * m),
        ] {
            v.resize(len, 0.);
            v.fill(0.);
        }
    }

    pub(crate) fn validate(&self, m: usize, conserving: bool) -> crate::Result<()> {
        if self.f.len() != m
            || self.q.len() != m
            || (!self.dq_dt.is_empty() && self.dq_dt.len() != m)
            || self.jf.len() != m * m
            || self.jq.len() != m * m
            || self
                .f
                .iter()
                .chain(&self.q)
                .chain(&self.jf)
                .chain(&self.jq)
                .chain(&self.dq_dt)
                .any(|v| !v.is_finite())
        {
            return Err(crate::error("invalid initial device stamp"));
        }
        if conserving {
            let balanced = |sum: f64, scale: f64| sum.abs() <= 1e-12 * scale.max(1e-30);
            if !balanced(self.q.iter().sum(), self.q.iter().map(|v| v.abs()).sum())
                || (0..m).any(|j| {
                    let col = self.jq.iter().skip(j).step_by(m);
                    !balanced(col.clone().sum(), col.map(|v| v.abs()).sum())
                })
            {
                return Err(crate::error(
                    "nonconserving device charge or capacitance columns",
                ));
            }
        }
        Ok(())
    }
    fn pair(&mut self, f: f64, g: f64, q: f64, c: f64) {
        self.clear(2);
        self.f.copy_from_slice(&[f, -f]);
        self.q.copy_from_slice(&[q, -q]);
        self.jf.copy_from_slice(&[g, -g, -g, g]);
        self.jq.copy_from_slice(&[c, -c, -c, c]);
    }
}
#[derive(Clone, Copy, Debug, Default)]
pub struct EvalFlags {
    pub limited: bool,
    pub bound_step: Option<f64>,
}

pub(crate) fn shot_noise(current: f64) -> f64 {
    2. * 1.602176634e-19 * current.abs()
}

pub(crate) const BOLTZMANN: f64 = 1.380649e-23;

pub(crate) fn thermal_noise(temperature: f64, resistance: f64) -> f64 {
    4. * BOLTZMANN * temperature / resistance
}

/// One-sided stationary current noise density `pwr / frequency_hz.powf(exp)`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PowerLaw {
    /// Density in A²/Hz at 1 Hz, finite and nonnegative.
    pub pwr: f64,
    /// Finite frequency exponent.
    pub exp: f64,
}

impl PowerLaw {
    pub(crate) fn density(self, hz: f64) -> f64 {
        if self.pwr == 0. {
            return 0.;
        }
        let scale = hz.powf(self.exp);
        if scale.is_normal() {
            self.pwr / scale
        } else {
            // The ratio can be representable even if its denominator is not.
            (self.pwr.ln() - self.exp * hz.ln()).exp()
        }
    }
}

pub trait DeviceEval: Send + Sync {
    /// Stable identity of a memoryless law and all its static parameters.
    /// Implement this only if independently constructed instances replay identically.
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        None
    }
    /// Whether this device supports recording its linearization on an adjoint tape.
    fn supports_adjoint(&self) -> bool {
        true
    }
    fn is_time_invariant(&self) -> bool {
        false
    }
    /// Known base frequencies in Hz and whether they account for all explicit
    /// time dependence. A partial list can still constrain the transient mesh.
    fn forcing_tones(&self) -> (&[f64], bool) {
        (&[], self.is_time_invariant())
    }
    /// Highest harmonic of the reported tones in the explicit forcing law.
    /// A single sinusoid has order one, and its nth power has order n.
    fn forcing_harmonic_order(&self) -> usize {
        1
    }
    /// Whether the time mesh accounts for explicit time dependence in peak searches.
    fn soa_time_resolved(&self) -> bool {
        self.forcing_tones().1
    }
    /// Validate device support before assembling named SPICE sensitivities.
    fn check_sensitivity(&self) -> crate::Result<()> {
        Ok(())
    }
    /// Independent white current sources (positive terminal, negative terminal,
    /// one-sided A²/Hz) at the supplied terminal voltages.
    fn white_noise_sources(&self, _bias: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        Err(crate::error(format!(
            "unsupported noise model for {}",
            std::any::type_name::<Self>()
        )))
    }
    /// Independent stationary power-law current sources at terminal-local `bias`.
    /// Return circuit node pairs, as for `white_noise_sources`. A flicker-only
    /// device implements the white hook with an empty source list. A positive
    /// power at a sampled bias is unsupported in white-only noise analyses.
    fn flicker_noise_sources(&self, _bias: &[f64]) -> crate::Result<Vec<(Node, Node, PowerLaw)>> {
        // This implementation has no power-law sources at any bias.
        zams_api::noise::report_declaration(NoiseCapability::WhiteOnly);
        Ok(Vec::new())
    }
    /// Distinguish intrinsic model flicker from explicit behavioral injections.
    fn model_flicker(&self) -> bool {
        false
    }
    /// Bias-independent spectral support for white-only analyses.
    fn noise_capability(&self) -> NoiseCapability {
        // These legacy CLI adapters predate this method. Behavior and Mutual
        // inherit the empty power-law implementation above. TypedDevice reads
        // the IR's static flicker rows before accessing its bias. Only these
        // adapters have that query contract. A type name or an empty result
        // alone never certifies a spectrum.
        match std::any::type_name::<Self>() {
            "zams::devices::Behavior"
            | "zams::devices::Mutual"
            | "zams_cli::vams::device::TypedDevice" => {
                zams_api::noise::query_declaration(|| self.flicker_noise_sources(&[]))
            }
            _ => NoiseCapability::Unknown,
        }
    }
    fn nodes(&self) -> &[Node];
    fn has_nonlinear_resist(&self) -> bool;
    fn has_nonlinear_charge(&self) -> bool;
    /// For an HB tangent controlled by a branch voltage, append the voltage
    /// knots separating its smooth regions and return the controlling terminals.
    /// An empty knot list declares a smooth law over the full voltage range.
    fn hb_voltage_regions(&self, _knots: &mut Vec<f64>) -> Option<[Node; 2]> {
        None
    }
    /// Structural support of the DC current Jacobian over all biases.
    fn resist_entry(&self, _row: usize, _col: usize) -> bool {
        true
    }
    /// Structural support over all biases. Override for sparse terminal charge laws.
    fn charge_entry(&self, _row: usize, _col: usize) -> bool {
        self.has_nonlinear_charge()
    }
    fn charge_conserving_terminals(&self) -> bool {
        true
    }
    fn evaluate(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags;
    /// Fraction of the proposed Newton update allowed by a junction limiter.
    fn damping(&self, _old: &[f64], _new: &[f64]) -> f64 {
        1.
    }
}

#[derive(Clone, Debug)]
pub struct NonlinearCapacitor {
    pub terminals: [Node; 2],
    pub c0: f64,
    pub beta: f64,
}
impl NonlinearCapacitor {
    pub fn new(p: Node, n: Node, c0: f64, beta: f64) -> Self {
        Self {
            terminals: [p, n],
            c0,
            beta,
        }
    }
}
impl DeviceEval for NonlinearCapacitor {
    fn hb_voltage_regions(&self, _: &mut Vec<f64>) -> Option<[Node; 2]> {
        Some(self.terminals)
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"NonlinearCapacitor");
        h.numbers(&[self.c0, self.beta]);
        Some(h.0)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn white_noise_sources(&self, _: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        Ok(Vec::new())
    }
    fn nodes(&self) -> &[Node] {
        &self.terminals
    }
    fn resist_entry(&self, _row: usize, _col: usize) -> bool {
        false
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let v = p.x[0] - p.x[1];
        let b = self.beta * v * v;
        s.pair(0., 0., v * (self.c0 + b), self.c0 + 3. * b);
        EvalFlags::default()
    }
}

/// Integrate C = C0 (1 - v/PB)^(-M) up to the knee vk = FC * PB.
/// Above vk, with d = v - vk, use C = Ck + slope*d and
/// Q = Qk + Ck*d + slope*d²/2, where slope = M*Ck / (PB - vk).
/// This is the FC forward formula C0 * (1 - FC*(1+M) + M*v/PB) / (1-FC)^(1+M).
fn depletion(v: f64, c0: f64, m: f64, pb: f64, fc: f64) -> (f64, f64) {
    if c0 == 0. || m == 0. || v == 0. {
        return (c0 * v, c0);
    }
    depletion_curve(v, c0, m, pb, fc).at_bias
}

struct DepletionCurve {
    // (Q, C) at min(v, knee) and at v. Parameter derivatives of the forward
    // tangent need its starting values as well as its endpoint.
    base: (f64, f64),
    at_bias: (f64, f64),
    log: f64,
}

fn depletion_curve(v: f64, c0: f64, m: f64, pb: f64, fc: f64) -> DepletionCurve {
    let knee = fc * pb;
    let u = v.min(knee);
    let ratio = -u / pb;
    let log = if v > knee {
        (-fc).ln_1p()
    } else if ratio.is_infinite() {
        (-u).ln() - pb.ln()
    } else {
        ratio.ln_1p()
    };
    if m == 0. || v == 0. {
        return DepletionCurve {
            base: (c0 * u, c0),
            at_bias: (c0 * v, c0),
            log,
        };
    }
    let exponent = -m * log;
    let mut c = c0 * exponent.exp();
    if !c.is_normal() {
        c = (c0.ln() + exponent).exp();
    }
    let power = 1. - m;
    let z = power * log;
    let integral = if z == 0. { log } else { z.exp_m1() / power };
    let mut q = -c0 * (pb * integral);
    if u != 0. && !q.is_normal() {
        // Compute the scale and power together when their product is
        // representable but an intermediate overflows or underflows.
        q = if log == 0. {
            c0 * u
        } else {
            let log_integral = if z == 0. {
                log.abs().ln()
            } else {
                let log_numerator = if z > 700. { z } else { z.exp_m1().abs().ln() };
                log_numerator - power.abs().ln()
            };
            (c0.ln() + pb.ln() + log_integral).exp().copysign(u)
        };
    }
    let at_bias = if v <= knee {
        (q, c)
    } else {
        let d = v - knee;
        let mut delta = c * (m * (d / pb) / (1. - fc));
        if !delta.is_normal() {
            delta = (c0.ln() + exponent + m.ln() + d.ln() - pb.ln() - (-fc).ln_1p()).exp();
        }
        (q + d * (c + 0.5 * delta), c + delta)
    };
    DepletionCurve {
        base: (q, c),
        at_bias,
        log,
    }
}

#[derive(Clone, Debug)]
pub struct NonlinearDiode {
    pub terminals: [Node; 2],
    pub isat: f64,
    pub vt: f64,
    pub cj: f64,
    pub mj: f64,
    pub pb: f64,
    pub tt: f64,
}
impl NonlinearDiode {
    fn current(&self, v: f64) -> (f64, f64) {
        let knee = 40. * self.vt;
        let z = v.min(knee) / self.vt;
        let g = self.isat * z.exp() / self.vt;
        let i = self.isat * z.exp_m1() + g * (v - v.min(knee));
        (i, g)
    }
    pub fn new(a: Node, c: Node, isat: f64, vt: f64) -> Self {
        Self {
            terminals: [a, c],
            isat,
            vt,
            cj: 1e-12,
            mj: 0.5,
            pb: 0.8,
            tt: 1e-10,
        }
    }
}
impl DeviceEval for NonlinearDiode {
    fn hb_voltage_regions(&self, knots: &mut Vec<f64>) -> Option<[Node; 2]> {
        knots.extend([40. * self.vt, 0.5 * self.pb]);
        Some(self.terminals)
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"NonlinearDiode");
        h.numbers(&[self.isat, self.vt, self.cj, self.mj, self.pb, self.tt]);
        Some(h.0)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn white_noise_sources(&self, bias: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        let [p, n] = self.terminals;
        Ok(vec![(p, n, shot_noise(self.current(bias[0] - bias[1]).0))])
    }
    fn nodes(&self) -> &[Node] {
        &self.terminals
    }
    fn has_nonlinear_resist(&self) -> bool {
        true
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.cj != 0. || self.tt != 0.
    }
    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        let a = old[0] - old[1];
        let b = new[0] - new[1];
        if a == b {
            return 1.;
        }
        let critical = self.vt * (self.vt / (2f64.sqrt() * self.isat)).ln();
        ((pnjlim(b, a, self.vt, critical) - a) / (b - a)).clamp(1e-12, 1.)
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        let v = p.x[0] - p.x[1];
        let (i, g) = self.current(v);
        let (q, c) = depletion(v, self.cj, self.mj, self.pb, 0.5);
        s.pair(i, g, q + self.tt * i, c + self.tt * g);
        EvalFlags::default()
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MosType {
    Nmos,
    Pmos,
}

/// Symmetric charge-sheet level-one MOS. Threshold is polarity-normalized (negative for depletion mode).
/// Cox is per area, overlap capacitances per width (CGBO per length), CJ per junction.
#[derive(Clone, Debug)]
pub struct Mos1 {
    pub terminals: [Node; 4],
    pub kind: MosType,
    pub vth: f64,
    pub kp: f64,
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
}
/// Soft positive part of gate overdrive and its derivative.
fn inversion(v: f64) -> (f64, f64) {
    const S: f64 = 0.025;
    let e = (-v.abs() / S).exp();
    (
        v.max(0.) + S * e.ln_1p(),
        if v >= 0. { 1. / (1. + e) } else { e / (1. + e) },
    )
}
impl DeviceEval for Mos1 {
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::Unknown
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"Mos1");
        h.word(self.kind as u64);
        h.numbers(&[
            self.vth,
            self.kp,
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
    fn resist_entry(&self, row: usize, col: usize) -> bool {
        matches!(row, 0 | 2) && col < 3
    }
    fn charge_entry(&self, row: usize, col: usize) -> bool {
        let channel = self.cox != 0. && row < 3 && col < 3;
        let pair = |a, b| (row == a || row == b) && (col == a || col == b);
        channel
            || (self.cj != 0. && (pair(0, 3) || pair(2, 3)))
            || (self.cgdo != 0. && pair(0, 1))
            || (self.cgso != 0. && pair(2, 1))
            || (self.cgbo != 0. && pair(1, 3))
    }
    fn evaluate(&self, p: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        out.clear(4);
        let [d, g, s, b] = [p.x[0], p.x[1], p.x[2], p.x[3]];
        let sign = if self.kind == MosType::Nmos { 1. } else { -1. };
        let (us, ds) = inversion(sign * (g - s) - self.vth);
        let (ud, dd) = inversion(sign * (g - d) - self.vth);
        let beta = self.kp * self.w / self.l;
        let vds = d - s;
        let mag = vds.hypot(1e-3);
        let modulation = 1. + self.lambda * (mag - 1e-3);
        let channel = sign * 0.5 * beta * (us - ud) * (us + ud);
        let current = channel * modulation + self.gmin * vds;
        out.f[0] = current;
        out.f[2] = -current;
        let extra = channel * self.lambda * vds / mag + self.gmin;
        let gd = beta * ud * dd * modulation + extra;
        let gs = -beta * us * ds * modulation - extra;
        // Integrate a linearly interpolated inversion density with the
        // Ward-Dutton weights x/L and 1-x/L at the drain and source.
        let c = self.cox * self.w * self.l / 6.;
        let cd = self.cgdo * self.w;
        let cs = self.cgso * self.w;
        let cb = self.cgbo * self.l;
        let (qd, jd) = depletion(sign * (b - d), self.cj, self.mj, self.pb, 0.5);
        let (qs, js) = depletion(sign * (b - s), self.cj, self.mj, self.pb, 0.5);
        out.q[0] = -sign * (c * (2. * ud + us) + qd) + cd * (d - g);
        out.q[2] = -sign * (c * (ud + 2. * us) + qs) + cs * (s - g);
        out.q[1] = sign * 3. * c * (ud + us) + cd * (g - d) + cs * (g - s) + cb * (g - b);
        if self.cj == 0. && self.cgbo == 0. {
            out.q[2] = -(out.q[0] + out.q[1]);
        } else {
            out.q[3] = -(out.q[0] + out.q[1] + out.q[2]);
        }
        for (j, df) in [gd, -(gd + gs), gs, 0.].into_iter().enumerate() {
            out.jf[j] = df;
            out.jf[8 + j] = -df;
        }
        let drain = [2. * c * dd + jd + cd, -c * (2. * dd + ds) - cd, c * ds, -jd];
        let source = [c * dd, -c * (dd + 2. * ds) - cs, 2. * c * ds + js + cs, -js];
        let gate = [
            -3. * c * dd - cd,
            3. * c * (dd + ds) + cd + cs + cb,
            -3. * c * ds - cs,
            -cb,
        ];
        for j in 0..4 {
            out.jq[j] = drain[j];
            out.jq[4 + j] = gate[j];
            out.jq[8 + j] = source[j];
            if self.cj == 0. && self.cgbo == 0. {
                out.jq[8 + j] = -(drain[j] + gate[j]);
            } else {
                out.jq[12 + j] = -(drain[j] + gate[j] + source[j]);
            }
        }
        EvalFlags::default()
    }
}
