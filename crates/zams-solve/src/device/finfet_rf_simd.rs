//! Quasi-static multi-gate and bulk RF compact cores. These reduced models
//! use illustrative parameters, independent of foundry model cards.
//! Terminals and matrix axes are [drain, gate, source, bulk]. Currents and
//! charges are positive into the device. Each pack shares a parameter set.
//! SI units throughout. Threshold, flat-band and Fermi voltages are polarity
//! normalized. Overlaps are F/m, junctions F per device and rdsw is Ω·m.
//! A nonfinite bias, an exponential outside the normal scaling range or a
//! failed surface solve rejects the whole pack or bank. No bias clipping.

use super::MosType;
use crate::{error, Result};
use std::array::from_fn;
use std::ops::{Add, Div, Mul, Sub};

pub type Lane8 = [f64; 8];

/// The gate wraps both sidewalls and the top of each fin.
#[derive(Clone, Copy, Debug)]
pub struct FinFetCmgParams {
    pub nfin: f64,
    pub hfin: f64,
    pub tfin: f64,
    pub l_eff: f64,
    pub eot: f64,
    pub vth0: f64,
    pub u0: f64,
    pub vsat: f64,
    pub eta0: f64,
    pub nfactor: f64,
    pub rdsw: f64,
    pub clm: f64,
    pub cgso: f64,
    pub cgdo: f64,
    pub cjd: f64,
    pub cjs: f64,
    pub polarity: MosType,
    pub temp_k: f64,
}

impl Default for FinFetCmgParams {
    fn default() -> Self {
        Self {
            nfin: 3.,
            hfin: 32e-9,
            tfin: 6.5e-9,
            l_eff: 21e-9,
            eot: 0.9e-9,
            vth0: 0.28,
            u0: 0.025,
            vsat: 1.1e5,
            eta0: 0.045,
            nfactor: 1.15,
            rdsw: 50e-6,
            clm: 0.08,
            cgso: 1e-10,
            cgdo: 1e-10,
            cjd: 2e-17,
            cjs: 2e-17,
            polarity: MosType::Nmos,
            temp_k: 300.,
        }
    }
}

/// Bulk MOS with body coefficient gamma (√V) and Fermi potential phi_f.
#[derive(Clone, Copy, Debug)]
pub struct PspRfParams {
    pub w_eff: f64,
    pub l_eff: f64,
    pub eot: f64,
    pub vfb: f64,
    pub gamma: f64,
    pub phi_f: f64,
    pub u0: f64,
    pub vsat: f64,
    pub eta0: f64,
    pub rdsw: f64,
    pub clm: f64,
    pub cgso: f64,
    pub cgdo: f64,
    pub cjd: f64,
    pub cjs: f64,
    pub polarity: MosType,
    pub temp_k: f64,
}

impl Default for PspRfParams {
    fn default() -> Self {
        Self {
            w_eff: 2e-6,
            l_eff: 130e-9,
            eot: 2.5e-9,
            vfb: -0.75,
            gamma: 0.45,
            phi_f: 0.4,
            u0: 0.045,
            vsat: 1e5,
            eta0: 0.025,
            rdsw: 65e-6,
            clm: 0.05,
            cgso: 2e-10,
            cgdo: 2e-10,
            cjd: 5e-16,
            cjs: 5e-16,
            polarity: MosType::Nmos,
            temp_k: 300.,
        }
    }
}

/// g and c contain the signed current and charge Jacobians. gm is g[0][1].
#[derive(Clone, Copy, Debug, Default)]
pub struct Evaluation<T = f64> {
    pub current: [T; 4],
    pub charge: [T; 4],
    pub g: [[T; 4]; 4],
    pub c: [[T; 4]; 4],
    /// Second and third gate derivatives of drain current (no factorials).
    pub gm2: T,
    pub gm3: T,
    /// Polarity-normalized surface potentials at [drain, source], relative to bulk.
    pub psi: [T; 2],
}

impl<T> Evaluation<T> {
    fn map<U>(self, mut f: impl FnMut(T) -> U) -> Evaluation<U> {
        Evaluation {
            current: self.current.map(&mut f),
            charge: self.charge.map(&mut f),
            g: self.g.map(|row| row.map(&mut f)),
            c: self.c.map(|row| row.map(&mut f)),
            gm2: f(self.gm2),
            gm3: f(self.gm3),
            psi: self.psi.map(f),
        }
    }
}

impl Evaluation<Lane8> {
    pub fn lane(&self, i: usize) -> Evaluation {
        self.map(|x| x[i])
    }
}

// One expression graph, with fixed-width independent arithmetic for LLVM SLP.
#[derive(Clone, Copy)]
struct Pack<const N: usize>([f64; N]);

macro_rules! arithmetic {
    ($trait:ident, $op:ident, $symbol:tt) => {
        impl<const N: usize> $trait for Pack<N> {
            type Output = Self;
            #[inline(always)]
            fn $op(self, y: Self) -> Self {
                Self(from_fn(|i| self.0[i] $symbol y.0[i]))
            }
        }
        impl<const N: usize> $trait<f64> for Pack<N> {
            type Output = Self;
            #[inline(always)]
            fn $op(self, y: f64) -> Self {
                Self(self.0.map(|x| x $symbol y))
            }
        }
    };
}
arithmetic!(Add, add, +);
arithmetic!(Sub, sub, -);
arithmetic!(Mul, mul, *);
arithmetic!(Div, div, /);

// Shared Taylor coefficients. Factorials through 14! are exactly representable.
const INV_FACT: [f64; 15] = {
    let mut table = [1.; 15];
    let mut factorial = 1.;
    let mut i = 1;
    while i < table.len() {
        factorial *= i as f64;
        table[i] = 1. / factorial;
        i += 1;
    }
    table
};

impl<const N: usize> Pack<N> {
    const ZERO: Self = Self([0.; N]);
    fn sqrt(self) -> Self {
        Self(self.0.map(f64::sqrt))
    }
    // Binary range reduction. Exact high-part product for |k| <= 1022.
    const HI: f64 = 0.693_147_180_369_123_8;
    const LO: f64 = 1.908_214_929_270_587_7e-10;
    fn exp(self) -> Self {
        // Round to the nearest integer in the low bits of a biased mantissa.
        const BIAS: f64 = 6_755_399_441_055_744.;
        let rounded = self * std::f64::consts::LOG2_E + BIAS;
        let k = rounded - BIAS;
        let r = self - k * Self::HI - k * Self::LO;
        let scale = Self(from_fn(|i| {
            let bits = (rounded.0[i].to_bits() << 52).wrapping_add(1.0_f64.to_bits());
            // Only normal powers of two can be synthesized this way.
            std::hint::select_unpredictable(k.0[i].abs() <= 1022., f64::from_bits(bits), f64::NAN)
        }));
        // Taylor through r^13 on |r| <= ln(2)/2.
        let mut y = Self([INV_FACT[13]; N]);
        for &coeff in INV_FACT[..13].iter().rev() {
            y = y * r + coeff;
        }
        y * scale
    }
    fn ln(self) -> Self {
        // For positive normals reduce the mantissa to [1/√2, √2).
        const SHIFT: u64 = 1.0_f64.to_bits() - std::f64::consts::FRAC_1_SQRT_2.to_bits();
        const BIAS: f64 = (1_u64 << 52) as f64;
        let exponent = self.0.map(|x| x.to_bits().wrapping_add(SHIFT) >> 52);
        let m = Self(from_fn(|i| {
            let power = exponent[i].wrapping_sub(1023) << 52;
            let x = self.0[i];
            let fraction = f64::from_bits(x.to_bits().wrapping_sub(power));
            std::hint::select_unpredictable((x > 0.) & x.is_normal(), fraction, f64::NAN)
        }));
        let k = Self(exponent.map(|bits| f64::from_bits(BIAS.to_bits() | bits) - (BIAS + 1023.)));
        // ln(m) = 2 atanh(z), |z| <= 0.172.
        let z = (m - 1.) / (m + 1.);
        let z2 = z * z;
        let mut y = Self([1. / 21.; N]);
        for j in (0..10).rev() {
            y = y * z2 + 1. / (2 * j + 1) as f64;
        }
        k * Self::HI + (z * y * 2. + k * Self::LO)
    }
    fn log1p(self) -> Self {
        let u = self + 1.;
        u.ln() + (self - (u - 1.)) / u
    }
    fn inv(self) -> Self {
        Self(self.0.map(f64::recip))
    }
    fn finite(self) -> bool {
        self.0.into_iter().fold(true, |v, x| v & x.is_finite())
    }
}

// Forward derivatives in D-B, G-B and S-B, plus two higher gate derivatives.
#[derive(Clone, Copy)]
struct Jet<const N: usize> {
    v: Pack<N>,
    d: [Pack<N>; 3],
    g2: Pack<N>,
    g3: Pack<N>,
}

impl<const N: usize> Jet<N> {
    fn variable(v: Pack<N>, j: usize) -> Self {
        let mut d = [Pack::ZERO; 3];
        d[j] = Pack([1.; N]);
        Self {
            v,
            d,
            g2: Pack::ZERO,
            g3: Pack::ZERO,
        }
    }
    fn shift(self, x: f64) -> Self {
        Self {
            v: self.v + x,
            ..self
        }
    }
    fn scale(self, x: f64) -> Self {
        Self {
            v: self.v * x,
            d: self.d.map(|v| v * x),
            g2: self.g2 * x,
            g3: self.g3 * x,
        }
    }
    fn chain(self, v: Pack<N>, a: Pack<N>, b: Pack<N>, c: Pack<N>) -> Self {
        let g = self.d[1];
        Self {
            v,
            d: self.d.map(|x| x * a),
            g2: self.g2 * a + g * g * b,
            g3: self.g3 * a + g * (self.g2 * b * 3. + g * g * c),
        }
    }
    fn sqrt(self) -> Self {
        let v = self.v.sqrt();
        let a = v.inv() * 0.5;
        let b = a * a * a * (-2.);
        self.chain(v, a, b, b * a * a * (-6.))
    }
    fn inv(self) -> Self {
        let v = self.v.inv();
        self.chain(v, v * v * (-1.), v * v * v * 2., v * v * v * v * (-6.))
    }
    fn exp(self) -> Self {
        let v = self.v.exp();
        self.chain(v, v, v, v)
    }
    fn gradient(self) -> [Pack<N>; 4] {
        let [d, g, s] = self.d;
        [d, g, s, (d + g + s) * (-1.)]
    }
}

impl<const N: usize> Add for Jet<N> {
    type Output = Self;
    fn add(self, y: Self) -> Self {
        Self {
            v: self.v + y.v,
            d: from_fn(|j| self.d[j] + y.d[j]),
            g2: self.g2 + y.g2,
            g3: self.g3 + y.g3,
        }
    }
}
impl<const N: usize> Sub for Jet<N> {
    type Output = Self;
    fn sub(self, y: Self) -> Self {
        self + y.scale(-1.)
    }
}
impl<const N: usize> Mul for Jet<N> {
    type Output = Self;
    fn mul(self, y: Self) -> Self {
        let (a, b) = (self.d[1], y.d[1]);
        Self {
            v: self.v * y.v,
            d: from_fn(|j| self.d[j] * y.v + self.v * y.d[j]),
            g2: self.g2 * y.v + self.v * y.g2 + a * b * 2.,
            g3: self.g3 * y.v + self.v * y.g3 + (self.g2 * b + a * y.g2) * 3.,
        }
    }
}

// Endpoint mobile sheet / Cox, depletion sheet / Cox and surface potential.
type End<const N: usize> = (Jet<N>, Jet<N>, Pack<N>);

fn fin<const N: usize>(gate: Jet<N>, ch: Jet<N>, t: f64, n: f64, vth: f64) -> End<N> {
    // w + ln(w) = z. The seed matches exp(z) in weak inversion and
    // z - ln(z) in strong inversion. Halley works on the logarithmic law.
    let nt = n * t;
    let z = (gate.shift(-vth) - ch.scale(n)).scale(1. / nt);
    let s = z.v.exp().log1p();
    let mut w = s - (s + 1.).ln() * s / (s + 2.);
    for _ in 0..2 {
        let r = (w + 1.).inv();
        let delta = (w + w.ln() - z.v) * r;
        w = w - w * delta / (delta * r * 0.5 + 1.);
    }
    let r = (w + 1.).inv();
    let a = w * r;
    let b = a * r * r;
    let mobile = z.chain(w, a, b, b * r * r * (w * (-2.) + 1.)).scale(nt);
    let psi = (gate - mobile).scale(1. / n);
    (mobile, psi.scale(n - 1.), psi.v)
}

// Signed physical root: U(x) = x + x sqrt(H), x = psi/t,
// H = b h(-x) + c h(x), h(x) = (exp(x)-1-x)/x². Factoring x²
// removes the double root at flat band. Return U, its first three
// derivatives and -∂U/∂(Vch/t) at fixed x.
fn field<const N: usize>(x: Pack<N>, b: Pack<N>, c: Pack<N>) -> [Pack<N>; 5] {
    let near = |series: Pack<N>, direct: Pack<N>| {
        Pack(from_fn(|i| {
            std::hint::select_unpredictable(x.0[i].abs() < 0.25, series.0[i], direct.0[i])
        }))
    };
    let e = x.exp();
    let f = e.inv();
    let ix = near(Pack([1.; N]), x).inv();
    let ix2 = ix * ix;
    let hp = (e - 1. - x) * ix2;
    let h = b * (f - 1. + x) * ix2 + c * hp;
    let d = (c * (e - 1.) - b * (f - 1.)) * ix2 - h * ix * 2.;
    let dd = (c * e + b * f - h * 2.) * ix2 - d * ix * 4.;
    let ddd = (c * e - b * f - d * 6.) * ix2 - dd * ix * 6.;
    // Same analytic function near zero, with the cancellations removed.
    let [mut p, mut q, mut r, mut s, mut plus] = [Pack::ZERO; 5];
    for k in (0..=12).rev() {
        let coeff = INV_FACT[k + 2];
        let term = if k % 2 == 0 { c + b } else { c - b };
        s = s * x + r * 3.;
        r = r * x + q * 2.;
        q = q * x + p;
        p = p * x + term * coeff;
        plus = plus * x + coeff;
    }
    let a = near(p, h).sqrt();
    let half = a.inv() * 0.5;
    let a1 = near(q, d) * half;
    let a2 = (near(r, dd) - a1 * a1 * 2.) * half;
    let a3 = (near(s, ddd) - a1 * a2 * 6.) * half;
    [
        x * (a + 1.),
        a + 1. + x * a1,
        a1 * 2. + x * a2,
        a2 * 3. + x * a3,
        x * c * near(plus, hp) * half,
    ]
}

fn bulk<const N: usize>(gate: Jet<N>, ch: Jet<N>, t: f64, p: &PspRfParams) -> (End<N>, bool) {
    let over = gate.shift(-p.vfb);
    let u = over.v / t;
    let body = p.gamma * p.gamma / t;
    let b = Pack([body; N]);
    let c = b * ((ch.v + 2. * p.phi_f) / (-t)).exp();
    // Smooth depletion predictor. Estimate the exponential correction in
    // log space, then take the tangent intercept for the Halley seed.
    let v = (u * u + 1.).sqrt();
    let k = b + c;
    let low = v * v / (v + (k + (k * (k + v * 4.)).sqrt()) * 0.5);
    let slope = ((k / (low + 1. + (low + 1.).inv())).sqrt() + 1.).inv();
    let dep = u * slope;
    let m = (v - v * slope) * 2. + k;
    let e = dep.exp();
    let f = e.inv();
    let excess = (b * f + c * e) * ((e + f).inv() * (-2.) + 1.);
    let w = (excess / (m + v) + 1.).ln();
    let seed = dep - (e - 1.) / (e + 1.) * (excess / ((m + w) * (w + 1.)) + 1.).ln();
    let [y, dy, ..] = field(seed, b, c);
    let mut x = seed - (y - u) / dy;
    for _ in 0..2 {
        let [y, dy, ddy, ..] = field(x, b, c);
        let delta = (y - u) / dy;
        x = x - delta * dy / (dy - delta * ddy * 0.5);
    }
    // Implicit inverse derivatives, including the independent endpoint bias.
    let [y, dy, ddy, dddy, channel] = field(x, b, c);
    let converged = (0..N).fold(true, |valid, i| {
        valid & ((y.0[i] - u.0[i]).abs() <= 128. * f64::EPSILON * (1. + u.0[i].abs()))
    });
    let a = dy.inv();
    let a2 = a * a / t;
    let mut psi = over.chain(
        x * t,
        a,
        ddy * a * a2 * (-1.),
        (ddy * ddy * a * 3. - dddy) * a2 * a2,
    );
    psi.d = from_fn(|j| psi.d[j] + channel * a * ch.d[j]);
    // Free-carrier sheet as a rationalized difference of fields, retaining
    // the thermal background in the majority-carrier term at flat band.
    let z = psi.scale(1. / t);
    let holes = (z + z.scale(-1.).exp()).scale(body);
    let electrons = (psi - ch)
        .shift(-2. * p.phi_f)
        .scale(1. / t)
        .exp()
        .scale(body);
    let mobile = electrons * ((holes + electrons).sqrt() + holes.sqrt()).inv().scale(t);
    ((mobile, over - psi - mobile, psi.v), converged)
}

#[derive(Clone, Copy)]
enum Channel<'a> {
    Fin(f64),
    Bulk(&'a PspRfParams),
}

struct Model<'a> {
    channel: Channel<'a>,
    sign: f64,
    t: f64,
    n: f64,
    beta: f64,
    oxide: f64,
    resistance: f64,
    inv_sat: f64,
    dibl: f64,
    clm: f64,
    overlap: [f64; 2],
    junction: [f64; 2],
}

impl FinFetCmgParams {
    fn geometry(&self) -> Result<(f64, f64, Channel<'_>)> {
        positive(&[self.nfin, self.hfin, self.tfin, self.nfactor])?;
        if self.nfactor < 1. || !self.vth0.is_finite() {
            return Err(error("invalid FinFET swing or threshold"));
        }
        Ok((
            self.nfin * (2. * self.hfin + self.tfin),
            self.nfactor,
            Channel::Fin(self.vth0),
        ))
    }
}
impl PspRfParams {
    fn geometry(&self) -> Result<(f64, f64, Channel<'_>)> {
        positive(&[self.gamma, self.phi_f])?;
        if !self.vfb.is_finite() {
            return Err(error("invalid RF flat-band voltage"));
        }
        Ok((self.w_eff, 1., Channel::Bulk(self)))
    }
}

fn positive(values: &[f64]) -> Result<()> {
    if values.iter().all(|&x| x.is_finite() && x > 0.) {
        Ok(())
    } else {
        Err(error("expected positive finite compact model parameters"))
    }
}

macro_rules! evaluators {
    ($params:ident, $scalar:ident, $lane8:ident, $bank:ident) => {
        impl $params {
            fn prepare(&self) -> Result<Model<'_>> {
                let (w, n, channel) = self.geometry()?;
                let l = self.l_eff;
                positive(&[w, l, self.eot, self.temp_k, self.u0, self.vsat])?;
                if [
                    self.rdsw, self.eta0, self.clm, self.cgdo, self.cgso, self.cjd, self.cjs,
                ]
                .iter()
                .any(|&x| !x.is_finite() || x < 0.)
                {
                    return Err(error(
                        "expected nonnegative finite compact model parasitics",
                    ));
                }
                let cox = 3.9 * 8.854_187_812_8e-12 / self.eot;
                let model = Model {
                    channel,
                    n,
                    sign: if self.polarity == MosType::Nmos {
                        1.
                    } else {
                        -1.
                    },
                    t: (1.380_649e-23 / 1.602_176_634e-19) * self.temp_k,
                    beta: self.u0 * cox * w / l,
                    oxide: cox * w * l,
                    resistance: self.rdsw / w,
                    inv_sat: self.u0 / (self.vsat * l),
                    dibl: self.eta0,
                    clm: self.clm,
                    overlap: [self.cgdo * w, self.cgso * w],
                    junction: [self.cjd, self.cjs],
                };
                positive(&[model.t, model.beta, model.oxide, model.inv_sat])?;
                Ok(model)
            }
        }

        /// Evaluate one [D, G, S, B] bias.
        pub fn $scalar(p: &$params, v: [f64; 4]) -> Result<Evaluation> {
            Ok(p.prepare()?.eval(v.map(|x| [x]))?.map(|x| x[0]))
        }

        /// Evaluate eight biases in terminal-major order.
        pub fn $lane8(p: &$params, v: [Lane8; 4]) -> Result<Evaluation<Lane8>> {
            p.prepare()?.eval(v)
        }

        /// Evaluate a device-major slice in input order with a budget of 1..=256 workers.
        pub fn $bank(p: &$params, v: &[[f64; 4]], threads: usize) -> Result<Vec<Evaluation>> {
            p.prepare()?.bank(v, threads)
        }
    };
}
evaluators!(
    FinFetCmgParams,
    eval_finfet_scalar,
    eval_finfet_lane8,
    eval_finfet_bank
);
evaluators!(
    PspRfParams,
    eval_psp_rf_scalar,
    eval_psp_rf_lane8,
    eval_psp_rf_bank
);

impl Model<'_> {
    fn eval<const N: usize>(&self, v: [[f64; N]; 4]) -> Result<Evaluation<[f64; N]>> {
        let v = v.map(Pack);
        if !v.iter().all(|x| x.finite()) {
            return Err(error("nonfinite compact model voltage"));
        }
        let sign = self.sign;
        let [d, g, s] = from_fn(|j| Jet::variable((v[j] - v[3]) * sign, j));
        let ds = d - s;
        let t = self.t;
        let span = (ds * ds).shift(t * t).sqrt().shift(-t);
        let gate = g + span.scale(self.dibl);
        let end = |ch| match self.channel {
            Channel::Fin(vth) => (fin(gate, ch, t, self.n, vth), true),
            Channel::Bulk(p) => bulk(gate, ch, t, p),
        };
        let ((md, bd, pd), valid_d) = end(d);
        let ((ms, bs, ps), valid_s) = end(s);
        let sum = ms + md;
        let diff = ms - md;
        // The drift-diffusion primitive is t*m + m²/(2n). Limit velocity
        // at the injecting end, estimated by a smooth maximum of the
        // two endpoint sheets including the thermal contribution n*t.
        let nt = self.n * t;
        let drive = diff * sum.scale(0.5 / self.n).shift(t);
        let square = diff * diff;
        let injection = (sum + square * square.shift(nt * nt).sqrt().inv())
            .scale(0.5)
            .shift(nt);
        let field = drive * injection.inv().scale(self.inv_sat);
        let loss = (field * field).shift(1.).sqrt() + sum.scale(0.5 * self.resistance * self.beta);
        let id = (drive * span.scale(self.clm).shift(1.) * loss.inv()).scale(self.beta);

        // Ward–Dutton moment ∫₀¹ z m(z) dz, with (m+n*t)² linear in z.
        // Expand about the linear sheet to avoid subtracting n*t/2 at cutoff.
        let inv = sum.shift(2. * nt).inv();
        let curvature = (diff * diff * inv).scale(1. / 30.);
        let moment = |a: Jet<N>, b: Jet<N>| {
            (a.scale(2.) + b).scale(1. / 6.) + curvature * (b.shift(nt) * inv).shift(2.)
        };
        let qd = (d - g).scale(self.overlap[0]) + d.scale(self.junction[0])
            - moment(md, ms).scale(self.oxide);
        let qs = (s - g).scale(self.overlap[1]) + s.scale(self.junction[1])
            - moment(ms, md).scale(self.oxide);
        let qb = (bd + bs).scale(-0.5 * self.oxide)
            - d.scale(self.junction[0])
            - s.scale(self.junction[1]);
        let qg = (qd + qs + qb).scale(-1.);
        // Close the last row in terminal summation order, including each
        // capacitance column. Polarity cancels for first derivatives.
        let [qd0, qg0, qs0] = [qd, qg, qs].map(|x| x.v * sign);
        let [cd, cg, cs] = [qd, qg, qs].map(Jet::gradient);
        let cb = from_fn(|j| (cd[j] + cg[j] + cs[j]) * (-1.));
        let zero = Pack::ZERO;
        let g = id.gradient();
        let out = Evaluation {
            current: [id.v * sign, zero, id.v * (-sign), zero],
            charge: [qd0, qg0, qs0, (qd0 + qg0 + qs0) * (-1.)],
            g: [g, [zero; 4], g.map(|x| x * (-1.)), [zero; 4]],
            c: [cd, cg, cs, cb],
            gm2: id.g2 * sign,
            gm3: id.g3,
            psi: [pd, ps],
        };
        let mut finite = valid_d & valid_s;
        let out = out.map(|x| {
            finite &= x.finite();
            x.0
        });
        if !finite {
            return Err(error("compact model evaluation out of range"));
        }
        Ok(out)
    }

    fn bank(&self, v: &[[f64; 4]], threads: usize) -> Result<Vec<Evaluation>> {
        if threads == 0 || threads > 256 {
            return Err(error("device bank requires 1..=256 workers"));
        }
        let mut out = vec![Evaluation::default(); v.len()];
        // Each worker owns whole packs. Only the last pack can need padding.
        let chunk = v.len().div_ceil(8).div_ceil(threads).max(1) * 8;
        let run = |input: &[[f64; 4]], output: &mut [Evaluation]| -> Result<()> {
            for (src, dst) in input.chunks(8).zip(output.chunks_mut(8)) {
                let pack: [Lane8; 4] = from_fn(|j| from_fn(|i| src.get(i).unwrap_or(&src[0])[j]));
                let values = self.eval(pack)?;
                for (i, y) in dst.iter_mut().enumerate() {
                    *y = values.lane(i);
                }
            }
            Ok(())
        };
        if chunk >= v.len() {
            run(v, &mut out)?;
        } else {
            std::thread::scope(|scope| -> Result<()> {
                let mut handles = Vec::new();
                for (src, dst) in v.chunks(chunk).zip(out.chunks_mut(chunk)) {
                    let worker = std::thread::Builder::new()
                        .spawn_scoped(scope, move || run(src, dst))
                        .map_err(|e| error(format!("cannot start device worker: {e}")))?;
                    handles.push(worker);
                }
                for worker in handles {
                    worker
                        .join()
                        .map_err(|_| error("compact model worker panicked"))??;
                }
                Ok(())
            })?;
        }
        Ok(out)
    }
}

#[test]
fn packed_elementary_functions_track_binary64() {
    for j in -2048..2048 {
        let v = Pack::<8>(from_fn(|i| (8 * j + i as i32) as f64 * (708. / 16384.)));
        let exp = v.exp();
        let log = exp.ln();
        let log1p = exp.log1p();
        for i in 0..8 {
            let y = exp.0[i];
            for (got, reference) in [
                (y, v.0[i].exp()),
                (log.0[i], y.ln()),
                (log1p.0[i], y.ln_1p()),
            ] {
                assert!(
                    got.to_bits().abs_diff(reference.to_bits()) <= 5,
                    "{got} vs {reference}"
                );
            }
        }
    }
}
