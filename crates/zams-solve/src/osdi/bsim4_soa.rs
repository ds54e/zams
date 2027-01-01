// SPDX-License-Identifier: Apache-2.0 AND ECL-2.0 AND BSD-3-Clause
// SPDX-FileCopyrightText: 2025 University of California
// SPDX-FileCopyrightText: 1985 - 2018, Regents of the University of California and others
// SPDX-FileCopyrightText: zams contributors
// UC Berkeley BSIM Research Group, BSIM4 4.8.3
// Zams contributors adapted the equations from ngspice-47's b4temp.c and
// b4ld.c for batched Rust evaluation and bias derivatives (ECL-2.0 §4).
// See THIRD_PARTY_NOTICES.md, LICENSES/ECL-2.0.txt and LICENSES/BSD-3-Clause.txt.
//! Quasi-static BSIM4.8.3 for the native batch evaluator.
//!
//! Transpose qualified cards once with [`Tile::new`]. [`Tile::eval_batch`]
//! linearizes a tile. [`Tile::eval_residual_batch`] uses the same value
//! equations for trial steps and leaves the linearization untouched.
//!
//! The descriptor's two gate aliases are omitted. Rows are D G S B D' S' B' SB DB.
//! A collapsed private row and column are zero. Voltage, current and charge have
//! their physical signs. Only the limiter state is polarity normalized.
//!
//! Equations follow UC Berkeley BSIM4 4.8.3 (University of California, 2025,
//! ECL-2.0, inputs identified in zams-osdi/pdk/bsim4_ecl.sha256). The Rust
//! formulation differentiates the channel in three independent bias coordinates.
//! No simulator-owned pointers, history or integration coefficients enter setup.
#![allow(
    dead_code,
    reason = "reference kernel for the separately dispatched native batch path"
)]

use crate::detmath;
use std::array::from_fn;
use std::cell::Cell;
use std::ops::{Add, BitAnd, BitOr, Div, Mul, Neg, Not, Sub};

/// A selection operates independently per lane. Tile-wide tests only
/// bypass work whose result would be discarded by every lane.
pub(crate) trait SimdF64:
    Copy
    + Add<Output = Self>
    + Sub<Output = Self>
    + Mul<Output = Self>
    + Div<Output = Self>
    + Neg<Output = Self>
{
    type Mask: Copy
        + BitAnd<Output = Self::Mask>
        + BitOr<Output = Self::Mask>
        + Not<Output = Self::Mask>;
    const WIDTH: usize;
    fn pack(f: impl FnMut(usize) -> f64) -> Self;
    fn lane(self, i: usize) -> f64;
    fn lane_sqrt(self) -> Self;
    fn lt(self, rhs: Self) -> Self::Mask;
    fn eq(self, rhs: Self) -> Self::Mask;
    fn any(m: Self::Mask) -> bool {
        let values = Self::select(m, Self::one(), Self::zero());
        (0..Self::WIDTH).any(|i| values.lane(i) != 0.)
    }
    fn select(mask: Self::Mask, yes: Self, no: Self) -> Self;
    fn splat(x: f64) -> Self {
        Self::pack(|_| x)
    }
    fn zero() -> Self {
        Self::splat(0.)
    }
    fn one() -> Self {
        Self::splat(1.)
    }
    fn abs(self) -> Self {
        Self::pack(|i| self.lane(i).abs())
    }
    fn min(self, other: Self) -> Self {
        Self::select(self.lt(other), self, other)
    }
    fn max(self, other: Self) -> Self {
        Self::select(self.lt(other), other, self)
    }

    #[inline(always)]
    fn exp_scale(self, factor: Self) -> (Self, Self) {
        let scale = Self::pack(|i| {
            let z = self.lane(i).to_bits();
            let hi = EXP_TABLE[z as usize & 127][0].to_bits();
            f64::from_bits(
                hi.wrapping_add((z & !127) << 45)
                    .wrapping_sub(factor.lane(i).to_bits())
                    .wrapping_add(1.0f64.to_bits()),
            )
        });
        (
            scale,
            Self::pack(|i| EXP_TABLE[self.lane(i).to_bits() as usize & 127][1]),
        )
    }

    #[inline(always)]
    fn log_parts(self) -> [Self; 6] {
        let delta = |i| self.lane(i).to_bits().wrapping_sub(0x3fe6_0000_0000_0000);
        let power = |i| delta(i) & 0xfff0_0000_0000_0000;
        let m = Self::pack(|i| f64::from_bits(self.lane(i).to_bits().wrapping_sub(power(i))));
        let high = Self::pack(|i| f64::from_bits(m.lane(i).to_bits() & !4095));
        let e = Self::pack(|i| {
            f64::from_bits(
                (power(i).wrapping_add(0x4000_0000_0000_0000) >> 52) | 0x4330_0000_0000_0000,
            )
        });
        let gather = |j: usize| Self::pack(|i| LOG_TABLE[(delta(i) >> 44) as usize & 255][j]);
        [m, high, e, gather(0), gather(1), gather(2)]
    }

    // Positive normal values occupy a single interval in the bit
    // encoding. Test both bounds with one unsigned comparison per lane.
    #[inline]
    fn all_positive_normal(self) -> bool {
        let start = f64::MIN_POSITIVE.to_bits();
        (0..Self::WIDTH).fold(true, |valid, i| {
            valid & (self.lane(i).to_bits().wrapping_sub(start) < f64::INFINITY.to_bits() - start)
        })
    }
    fn lane_exp(self) -> Self {
        det_exp(self)
    }
    fn lane_log(self) -> Self {
        det_log(self)
    }
}

#[derive(Clone, Copy, Debug)]
#[repr(transparent)]
pub(crate) struct Lane1(pub(crate) f64);
#[derive(Clone, Copy, Debug)]
#[repr(C, align(32))]
pub(crate) struct Lane4(pub(crate) [f64; 4]);
#[derive(Clone, Copy, Debug)]
#[repr(C, align(64))]
pub(crate) struct Lane8(pub(crate) [f64; 8]);

// Keep comparison results the same width as the operands. LLVM can
// combine these blends with packed comparisons without expanding bool
// arrays between operations. The bitwise blend also preserves signed zeros.
#[derive(Clone, Copy, Debug)]
#[repr(transparent)]
struct Predicate {
    bits: u64,
}

impl From<bool> for Predicate {
    fn from(value: bool) -> Self {
        Self {
            bits: 0u64.wrapping_sub(u64::from(value)),
        }
    }
}
impl PartialEq<bool> for Predicate {
    fn eq(&self, value: &bool) -> bool {
        self.bits == Self::from(*value).bits
    }
}
impl Predicate {
    fn select(self, yes: f64, no: f64) -> f64 {
        f64::from_bits((self.bits & yes.to_bits()) | (!self.bits & no.to_bits()))
    }
}

#[derive(Clone, Copy)]
pub(crate) struct Mask<const W: usize>([Predicate; W]);

impl<const W: usize> BitAnd for Mask<W> {
    type Output = Self;
    fn bitand(self, rhs: Self) -> Self {
        Self(from_fn(|i| Predicate {
            bits: self.0[i].bits & rhs.0[i].bits,
        }))
    }
}
impl<const W: usize> BitOr for Mask<W> {
    type Output = Self;
    fn bitor(self, rhs: Self) -> Self {
        Self(from_fn(|i| Predicate {
            bits: self.0[i].bits | rhs.0[i].bits,
        }))
    }
}
impl<const W: usize> Not for Mask<W> {
    type Output = Self;
    fn not(self) -> Self {
        Self(self.0.map(|x| Predicate { bits: !x.bits }))
    }
}

macro_rules! portable {
    ($lane:ident,$n:literal,|$f:ident| $pack:expr,$get:expr) => {
        impl SimdF64 for $lane {
            type Mask = Mask<$n>;
            const WIDTH: usize = $n;
            #[inline]
            fn pack(mut $f: impl FnMut(usize) -> f64) -> Self {
                Self($pack)
            }
            #[inline]
            fn lane(self, i: usize) -> f64 {
                $get(self.0, i)
            }
            #[inline]
            fn lane_sqrt(self) -> Self {
                Self::pack(|i| detmath::sqrt(self.lane(i)))
            }
            #[inline]
            fn lt(self, rhs: Self) -> Self::Mask {
                Mask(from_fn(|i| Predicate::from(self.lane(i) < rhs.lane(i))))
            }
            #[inline]
            fn eq(self, rhs: Self) -> Self::Mask {
                Mask(from_fn(|i| Predicate::from(self.lane(i) == rhs.lane(i))))
            }
            #[inline]
            fn any(m: Self::Mask) -> bool {
                m.0.into_iter().fold(0, |bits, p| bits | p.bits) != 0
            }
            #[inline]
            fn select(m: Self::Mask, y: Self, n: Self) -> Self {
                Self::pack(|i| m.0[i].select(y.lane(i), n.lane(i)))
            }
        }
        impl Add for $lane {
            type Output = Self;
            #[inline]
            fn add(self, rhs: Self) -> Self {
                Self::pack(|i| self.lane(i) + rhs.lane(i))
            }
        }
        impl Sub for $lane {
            type Output = Self;
            #[inline]
            fn sub(self, rhs: Self) -> Self {
                Self::pack(|i| self.lane(i) - rhs.lane(i))
            }
        }
        impl Mul for $lane {
            type Output = Self;
            #[inline]
            fn mul(self, rhs: Self) -> Self {
                Self::pack(|i| self.lane(i) * rhs.lane(i))
            }
        }
        impl Div for $lane {
            type Output = Self;
            #[inline]
            fn div(self, rhs: Self) -> Self {
                Self::pack(|i| self.lane(i) / rhs.lane(i))
            }
        }
        impl Neg for $lane {
            type Output = Self;
            #[inline]
            fn neg(self) -> Self {
                Self::pack(|i| -self.lane(i))
            }
        }
    };
}
portable!(Lane1, 1, |f| f(0), |x, _| x);
portable!(Lane4, 4, |f| from_fn(&mut f), |x: [f64; 4], i: usize| x[i]);
portable!(Lane8, 8, |f| from_fn(&mut f), |x: [f64; 8], i: usize| x[i]);

// Identical rounding points to bsim4_ecl_math.h, including the final add
// after scaling. Do not contract any of these products into fused operations.
#[inline(never)]
fn det_exp<V: SimdF64>(arg: V) -> V {
    if V::any(!arg.abs().lt(V::splat(700.))) {
        return exp_extreme(arg);
    }
    exp_reduced(arg, V::one())
}

#[cold]
fn exp_extreme<V: SimdF64>(arg: V) -> V {
    let c = V::splat;
    let ax = arg.abs();
    let x = V::select(ax.lt(c(751.)), arg, V::zero());
    let large = V::select(
        x.lt(V::zero()),
        c(f64::from_bits(511 << 52)),
        c(f64::from_bits(1535 << 52)),
    );
    let factor = V::select(ax.lt(c(700.)), V::one(), large);
    let y = exp_reduced(x, factor) * factor;
    let y = V::select(c(750.).lt(arg), c(f64::INFINITY), y);
    let y = V::select(arg.lt(c(-750.)), V::zero(), y);
    V::select(arg.eq(arg), y, arg + arg)
}

#[inline(always)]
fn exp_reduced<V: SimdF64>(x: V, factor: V) -> V {
    let c = V::splat;
    let bias = c(6755399441055744.);
    let z = x * c(f64::from_bits(0x4067_1547_652b_82fe)) + bias;
    let k = z - bias;
    let r = (x - k * c(f64::from_bits(0x3f76_2e42_fefc_0000)))
        + k * c(f64::from_bits(0x3d3c_610c_a86c_3899));
    let (a, tail) = z.exp_scale(factor);
    let s = r * r;
    let p = c(f64::from_bits(0x3fa5_5555_5555_54b9)) + r * c(f64::from_bits(0x3f81_1111_4f8a_7306));
    let q = c(0.5) + r * c(f64::from_bits(0x3fc5_5555_5555_54dd));
    let t = r + (tail + s * (q + s * (p + s * c(f64::from_bits(0x3f56_c16c_6e38_286f)))));
    a + a * t
}

#[inline(never)]
fn det_log<V: SimdF64>(arg: V) -> V {
    if !arg.all_positive_normal() {
        return log_extreme(arg);
    }
    log_normal(arg, V::zero())
}

#[cold]
fn log_extreme<V: SimdF64>(arg: V) -> V {
    let c = V::splat;
    let valid = V::zero().lt(arg) & arg.lt(c(f64::INFINITY));
    let x = V::select(valid, arg, V::one());
    let tiny = x.lt(c(f64::MIN_POSITIVE));
    let norm = V::select(tiny, x, V::zero()) * c(18014398509481984.);
    let y = log_normal(V::select(tiny, norm, x), V::select(tiny, c(54.), V::zero()));
    let y = V::select(arg.eq(V::zero()), c(f64::NEG_INFINITY), y);
    let y = V::select(arg.lt(V::zero()), c(f64::NAN), y);
    let y = V::select(arg.eq(c(f64::INFINITY)), arg, y);
    V::select(arg.eq(arg), y, arg + arg)
}

#[inline(always)]
fn log_normal<V: SimdF64>(x: V, adjustment: V) -> V {
    let c = V::splat;
    let [m, mh, e, inv, hi, lo] = x.log_parts();
    let e = e - c(4503599627371520.) - adjustment;
    let r = (mh * inv - c(1.)) + (m - mh) * inv;
    let base = e * c(f64::from_bits(0x3fe6_2e42_fefa_3800)) + hi;
    let tail = e * c(f64::from_bits(0x3d2e_f357_93c7_6730)) + lo;
    let h = base + r;
    let l = (r - (h - base)) + tail;
    let s = r * r;
    let p = c(-0.5) + r * c(f64::from_bits(0x3fd5_5555_5555_5555));
    let q =
        -c(f64::from_bits(0x3fd0_0000_0000_01c2)) + r * c(f64::from_bits(0x3fc9_9999_9999_a266));
    let u =
        -c(f64::from_bits(0x3fc5_5555_52a6_07f9)) + r * c(f64::from_bits(0x3fc2_4924_8e22_e9e9));
    let v =
        -c(f64::from_bits(0x3fc0_00a7_cab5_23c1)) + r * c(f64::from_bits(0x3fbc_7344_772c_2ad7));
    h + (l + s * ((p + s * q) + (s * s) * (u + s * v)))
}

#[inline(never)]
fn det_exp_3<V: SimdF64>(args: [V; 3]) -> [V; 3] {
    let lim = V::splat(700.);
    if !V::any(!args[0].abs().lt(lim) | !args[1].abs().lt(lim) | !args[2].abs().lt(lim)) {
        let one = V::one();
        [
            exp_reduced(args[0], one),
            exp_reduced(args[1], one),
            exp_reduced(args[2], one),
        ]
    } else {
        args.map(det_exp)
    }
}

#[inline(never)]
fn det_log_3<V: SimdF64>(args: [V; 3]) -> [V; 3] {
    if args[0].all_positive_normal()
        && args[1].all_positive_normal()
        && args[2].all_positive_normal()
    {
        let zero = V::zero();
        [
            log_normal(args[0], zero),
            log_normal(args[1], zero),
            log_normal(args[2], zero),
        ]
    } else {
        args.map(det_log)
    }
}

const MAX_EXP: f64 = 5.834617425e14;
const MIN_EXP: f64 = 1.713908431e-15;
const EPS0: f64 = 8.85418e-12;
const EPS_SI: f64 = 1.03594e-10;
const Q_E: f64 = 1.60219e-19;
const KB_Q: f64 = 8.617087e-5;
const VT0: f64 = 300.15 * 1.380649e-23 / 1.602176634e-19;
#[allow(clippy::approx_constant)]
const BSIM_PI: f64 = 3.141592654;

fn exp64(x: f64) -> f64 {
    Lane1(x).lane_exp().0
}
fn log64(x: f64) -> f64 {
    Lane1(x).lane_log().0
}
fn pow(x: f64, p: f64) -> f64 {
    if p == 0. {
        1.
    } else if p == 1. {
        x
    } else if p == 0.5 {
        detmath::sqrt(x)
    } else {
        exp64(p * log64(x))
    }
}
fn dexp(x: f64) -> f64 {
    if x > 34. {
        MAX_EXP * (1. + x - 34.)
    } else if x < -34. {
        MIN_EXP
    } else {
        exp64(x)
    }
}

// minv and minvcv only appear in setup. Reduce atan to |x| <= sqrt(2)-1.
fn mstar(x: f64) -> f64 {
    let mut t = x.abs();
    let reciprocal = t > 1.;
    if reciprocal {
        t = 1. / t;
    }
    let shift = t > std::f64::consts::SQRT_2 - 1.;
    if shift {
        t = (t - 1.) / (t + 1.);
    }
    let mut series = 0.;
    for i in (0..22).rev() {
        series = 1. / (2 * i + 1) as f64 - t * t * series;
    }
    let mut a = t * series;
    if shift {
        a += std::f64::consts::FRAC_PI_4;
    }
    if reciprocal {
        a = std::f64::consts::FRAC_PI_2 - a;
    }
    0.5 + a.copysign(x) / BSIM_PI
}

// Define a scalar setup record and its transposition together. In a Lane8
// record every parameter (including every junction component) occupies one
// aligned cache line. No card lookup occurs during evaluation.
macro_rules! fields {
    ($name:ident { $($f:ident),* $(,)? } $(, $group:ident: $ty:ident[$n:literal])*) => {
        #[derive(Clone,Copy,Debug)]
        #[repr(C)]
        pub(crate) struct $name<T> { $( $f:T, )* $( $group:[$ty<T>; $n], )* }
        impl<V:SimdF64> $name<V> {
            fn gather<'a>(get:impl Fn(usize)->&'a $name<f64>)->Self {
                Self { $($f:V::pack(|i|get(i).$f),)* $($group:from_fn(|j| $ty::gather(|i|&get(i).$group[j])),)* }
            }
        }
        impl $name<f64> {
            fn finite(&self)->bool {
                $(self.$f.is_finite() &&)* $(self.$group.iter().all($ty::finite) &&)* true
            }
        }
    };
}

fields!(Component {
    cap,
    phi,
    grading,
    reverse,
    nvt,
    trap
});
fields!(Junction { conductance, isat, nvt, vf, ivf, c0, grad, overlap, fringe, kappa, a, b, c, e, r, k, f },
        component:Component[3]);
fields!(Params {
    sign, mi, mq, nf, body, rbpb, rbps, rbpd, rbsb, rbdb, vcrit,
    leff, weff, weff_cj, vtm, pocket_vt, coxe, coxp, toxe, toxp, poly, vfb,
    phi, sqrt_phi, xdep0, cdep0, vbi, factor, litl, vbsc, vth0, k1, k1ox, k2ox,
    lpe, narrow, k3, k3b, rolloff, kt, kt2, tr, eta0, etab, theta0, theta_out,
    dvt0, dvt1, dvt2, dvt0w, dvt1w, dvt2w, dvtp0, dvtp1, dvtp2, dvtp4,
    nfactor, cdsc, cdscb, cdscd, cit, mstar, voff, dwg, dwb, prwg, prwb, rds0, rdsmin,
    xj, a0, ags, a1, a2, b0, b1, keta, ketac, u0, ua, ub, uc, ud, vsat,
    delta, lambda, vtl, vtfbphi2, ados, bdos, fprout, pvag, pclm, pdiblb,
    pdits, pditsd, pditsl, pscbe1, pscbe2, alpha0, alpha1, beta0, gidlmod, gidlclamp,
    cvcharge, coxwl, mstarcv, voffcv, voffcbncv, noff, vfbzb, acde, ldeb, moin, abulkcv, xpart, cgbo
}, junction:Junction[2]);

impl Params<f64> {
    pub(super) fn threshold(&self) -> f64 {
        self.vth0.abs()
    }

    /// Channel charge corresponding to one voltage tolerance. CoxWL
    /// already includes NF, while MQ includes the parallel multiplier.
    pub(super) fn access_charge_atol(&self, vntol: f64) -> f64 {
        (self.mq * self.coxwl * vntol).abs()
    }

    /// Active private rows in tile order (D', S', B', SB, DB).
    pub(super) fn private_rows(&self) -> [bool; 5] {
        let body = self.body == 1.;
        [
            self.junction[1].conductance != 0.,
            self.junction[0].conductance != 0.,
            body,
            body,
            body,
        ]
    }
}

// The Berkeley adapter accepts instance parameters as model defaults.
// Only these inputs may also be assigned on a device.
const INSTANCE_PARAMETERS: &[&str] = &[
    "l", "w", "m", "nf", "sa", "sb", "sd", "sca", "scb", "scc", "sc", "min", "ad", "as", "pd",
    "ps", "nrd", "nrs", "rbdb", "rbsb", "rbpb", "rbps", "rbpd", "delvto", "mulu0", "dtemp",
    "trnqsmod", "acnqsmod", "rbodymod", "rgatemod", "geomod", "rgeomod", "mult_i", "mult_q",
];

pub(super) enum CardError {
    Unsupported,
    UnsupportedInput(String),
    Invalid(&'static str, f64),
}

// Descriptor-backed batches can decline the fast path without diagnosing
// the card. Standalone built-in devices report the failed setup check.
pub(crate) fn qualify_bsim4_soa(
    model: &[(String, f64)],
    instance: &[(String, f64)],
    temp_c: f64,
    tnom_c: Option<f64>,
) -> Option<Params<f64>> {
    checked_params(model, instance, temp_c, tnom_c).ok()
}

/// Model and instance inputs have already been expanded by the deck parser.
/// Resolve aliases before applying the adapter's last-assignment semantics.
pub(super) fn checked_params(
    model: &[(String, f64)],
    instance: &[(String, f64)],
    temp_c: f64,
    tnom_c: Option<f64>,
) -> Result<Params<f64>, CardError> {
    let mut card = Card::default();
    // Check both scopes. A supported override cannot make an unsupported
    // model safe, and the final instance values must also be supported.
    for (is_instance, scope) in [(false, model), (true, instance)] {
        for &(ref name, value) in scope {
            if !value.is_finite() {
                return Err(CardError::UnsupportedInput(name.clone()));
            }
            let name = name.to_ascii_lowercase();
            let name = match name.as_str() {
                "m" | "$mfactor" if value <= 0. => return Err(CardError::Unsupported),
                // Hierarchy expansion already merged any subcircuit multiplier.
                "$mfactor" => "m".into(),
                "minsd" => "min".into(),
                "delvt0" => "delvto".into(),
                "vtho" => "vth0".into(),
                "lvtho" => "lvth0".into(),
                "wvtho" => "wvth0".into(),
                "pvtho" => "pvth0".into(),
                _ => name,
            };
            if is_instance && !INSTANCE_PARAMETERS.contains(&name.as_str()) {
                return Err(CardError::UnsupportedInput(name));
            }
            let value = match name.trim_start_matches(['l', 'w', 'p']) {
                "ndep" if value > 1e20 => value * 1e-6,
                "ngate" | "nsd" if value > 1e23 => value * 1e-6,
                _ => value,
            };
            card.insert(name, value);
        }
        // The first value in each list is the default.
        for (selector, supported) in [
            ("mobmod", &[0.][..]),
            ("capmod", &[2.]),
            ("rdsmod", &[0.]),
            ("rgatemod", &[0.]),
            ("diomod", &[1.]),
            ("igcmod", &[0.]),
            ("igbmod", &[0.]),
            ("trnqsmod", &[0.]),
            ("acnqsmod", &[0.]),
            ("mtrlmod", &[0.]),
            ("rbodymod", &[0., 1.]),
            ("level", &[54., 14.]),
            ("type", &[1., -1.]),
            ("min", &[0., 1.]),
            ("permod", &[1., 0.]),
            ("tempmod", &[0., 1., 2., 3.]),
            ("gidlmod", &[0., 1.]),
            ("tnoimod", &[0., 1., 2.]),
            ("fnoimod", &[1., 0.]),
        ] {
            if !supported.contains(&card.get(selector, supported[0])) {
                return Err(CardError::UnsupportedInput(selector.into()));
            }
        }
    }
    card.nf = card.get("nf", 1.);
    card.temp = temp_c + 273.15 + card.z("dtemp");
    card.tnom = card.get("tnom", tnom_c.unwrap_or(27.)) + 273.15;
    if !(1. ..=i32::MAX as f64).contains(&card.nf) || card.nf.fract() != 0. {
        return Err(CardError::Invalid("nf", card.nf));
    }
    if !card.temp.is_finite() || !card.tnom.is_finite() || card.temp <= 0. || card.tnom <= 0. {
        return Err(CardError::Unsupported);
    }
    let sa = card.z("sa");
    let sb = card.z("sb");
    let sd = card.get("sd", 2. * card.z("dmcg"));
    card.stress = (sa > 0. && sb > 0. && (card.nf == 1. || sd > 0.)).then_some([sa, sb, sd]);
    let params = card.setup(card.get("type", 1.), card.z("rbodymod"))?;
    // Keep exact read tracking for generated bin and junction names. Only
    // model inputs inert in the selected DC / noiseless TRAN equations may
    // remain unread. Instance scope was checked before insertion.
    for (key, v) in &card.values {
        if !v.read.get() && !inactive_sky130_input(key, v.value, &card) {
            return Err(CardError::UnsupportedInput(key.clone()));
        }
    }
    params
        .finite()
        .then_some(params)
        .ok_or(CardError::Unsupported)
}

// Checked by dropping each input separately from the complete TT cards in
// the live descriptor test. The mode restrictions in qualify_bsim4_soa apply
// to both scopes. Do not extend these exceptions to noise analysis.
fn inactive_sky130_input(key: &str, value: f64, card: &Card) -> bool {
    match key {
        // Bin selection precedes setup. VERSION=4.5 only changes access noise.
        "lmin" | "lmax" | "wmin" | "wmax" => value >= 0.,
        "version" => value == 4.5,
        // TNOIMOD is deliberately absent: mode 1 creates D' and S' even
        // without diffusion resistance. The descriptor has no NOIMOD.
        "kf" => value == 0.,
        "af" | "ef" | "em" | "noia" | "noib" | "noic" | "ntnoi" | "tnoia" | "tnoib" | "rnoia"
        | "rnoib" => value >= 0.,
        // RGATEMOD=TRNQSMOD=ACNQSMOD=RDSMOD=0. Accept the TT defaults.
        "xgl" | "xgw" | "rdw" | "rdwmin" | "rsw" | "rswmin" => value == 0.,
        "ngcon" | "xrcrg2" => value == 1.,
        "rshg" => value == 0.1,
        "xrcrg1" => value == 12.,
        // MOBMOD=0.
        "eu" => value == 1.67,
        // All values were checked for finiteness before setup. CAPMOD=2
        // derives its flat-band voltage independently of VFBCV. DIOMOD=1
        // has no reverse breakdown branch. Keep these gates explicit even
        // if the evaluator later admits additional selector values.
        "vfbcv" => card.get("capmod", 2.) == 2.,
        "bvs" | "xjbvs" | "ijthsrev" => card.get("diomod", 1.) == 1.,
        // Active body and layout coefficients must be consumed by setup.
        "gbmin" => card.z("rbodymod") == 0. && value == 1e-12,
        "saref" | "sbref" => card.stress.is_none() && value > 0.,
        "wlod" | "kvth0" | "lkvth0" | "wkvth0" | "pkvth0" | "llodvth" | "wlodvth" | "stk2"
        | "lodk2" | "lodeta0" | "ku0" | "lku0" | "wku0" | "pku0" | "llodku0" | "wlodku0"
        | "kvsat" | "steta0" | "tku0" => card.stress.is_none(),
        // Both 5 V cards specify gate tunneling coefficients. Keep the
        // measured values behind both switches, including the shared oxide
        // factors. TOXE, TOXP, TOXM and TOXREF still go through setup.
        _ if card.z("igcmod") == 0. && card.z("igbmod") == 0. => match key {
            "aigbacc" => matches!(value, 0.43 | 1.),
            "bigbacc" => matches!(value, 0. | 0.054),
            "cigbacc" => matches!(value, 0. | 0.075),
            "nigbacc" | "nigc" => matches!(value, 0. | 1.),
            "aigbinv" => value == 0.35,
            "bigbinv" => value == 0.03,
            "cigbinv" => value == 0.006,
            "eigbinv" => value == 1.1,
            "nigbinv" => matches!(value, 0. | 3.),
            "aigc" | "aigsd" => value == 0.43,
            "bigc" | "bigsd" => value == 0.054,
            "cigc" | "cigsd" => value == 0.075,
            "dlcig" | "vfbsdoff" | "tvfbsdoff" => value == 0.,
            "ntox" | "pigcd" | "poxedge" => value == 1.,
            _ => false,
        },
        _ => false,
    }
}

pub(crate) fn qualify_recipe(recipe: &super::ArenaRecipe) -> Option<Params<f64>> {
    if !recipe.verified_bsim4
        || !recipe.model.eq_ignore_ascii_case("bsim4_ecl")
        || recipe.terminals.len() != 4
        || !recipe.inputs.strings.is_empty()
    {
        return None;
    }
    let model: Vec<_> = recipe
        .inputs
        .numeric
        .iter()
        .map(|(key, bits)| (key.clone(), f64::from_bits(*bits)))
        .collect();
    qualify_bsim4_soa(&model, &recipe.instance, recipe.temp_c, recipe.tnom_c)
}

struct CardValue {
    value: f64,
    read: Cell<bool>,
}

#[derive(Default)]
struct Card {
    values: std::collections::BTreeMap<String, CardValue>,
    nf: f64,
    stress: Option<[f64; 3]>,
    temp: f64,
    tnom: f64,
}

fn theta(x: f64) -> f64 {
    if x >= 34. {
        return 1. / (MAX_EXP - 2.);
    }
    let e = exp64(x);
    e / ((e - 1.) * (e - 1.) + 2. * e * MIN_EXP)
}
fn band_gap(t: f64) -> f64 {
    1.16 - 7.02e-4 * t * t / (t + 1108.)
}

struct Size {
    l: f64,
    w: f64,
    lc: f64,
    wc: f64,
    wj: f64,
    inverse: [f64; 3],
}

impl Card {
    fn insert(&mut self, name: String, value: f64) {
        self.values.insert(
            name,
            CardValue {
                value,
                read: Cell::new(false),
            },
        );
    }

    fn has(&self, k: &str) -> bool {
        self.values.contains_key(k)
    }
    fn get(&self, k: &str, d: f64) -> f64 {
        self.values.get(k).map_or(d, |v| {
            v.read.set(true);
            v.value
        })
    }
    fn z(&self, k: &str) -> f64 {
        self.get(k, 0.)
    }

    fn dimensions(&self) -> Result<Size, CardError> {
        let l = self.get("l", 5e-6) + self.z("xl");
        let w = self.get("w", 5e-6) / self.nf + self.z("xw");
        let trim = |axis: &str, cv: bool| {
            let term = |suffix: &str| {
                let key = format!("{axis}{suffix}");
                if cv {
                    self.get(&format!("{key}c"), self.z(&key))
                } else {
                    self.z(&key)
                }
            };
            let x = pow(l, self.get(&format!("{axis}ln"), 1.));
            let y = pow(w, self.get(&format!("{axis}wn"), 1.));
            term("l") / x + term("w") / y + term("wl") / (x * y)
        };
        let dwc = self.get("dwc", self.z("wint"));
        let wc = trim("w", true);
        let lc = l - 2. * (self.get("dlc", self.z("lint")) + trim("l", true));
        let wj = w - 2. * (self.get("dwj", dwc) + wc);
        let wc = w - 2. * (dwc + wc);
        let l = l - 2. * (self.z("lint") + trim("l", false));
        let w = w - 2. * (self.z("wint") + trim("w", false));
        for (key, value) in [
            ("leff", l),
            ("weff", w),
            ("leffcv", lc),
            ("weffcv", wc),
            ("weffcj", wj),
        ] {
            if !value.is_finite() || value <= 0. {
                return Err(CardError::Invalid(key, value));
            }
        }
        let inverse = if self.get("binunit", 1.) == 1. {
            [1e-6 / l, 1e-6 / w, 1e-12 / (l * w)]
        } else {
            [1. / l, 1. / w, 1. / (l * w)]
        };
        Ok(Size {
            l,
            w,
            lc,
            wc,
            wj,
            inverse,
        })
    }

    fn bin(&self, s: &Size, k: &str, default: f64) -> f64 {
        // Several source-side coefficients inherit the corresponding drain
        // coefficients, including the length/width/cross terms.
        let inherit = if k == "ketac" {
            Some("keta".to_owned())
        } else {
            k.strip_suffix("gisl").map(|prefix| format!("{prefix}gidl"))
        };
        let term = |prefix: &str| {
            let fallback = inherit
                .as_ref()
                .map_or(0., |key| self.z(&format!("{prefix}{key}")));
            self.get(&format!("{prefix}{k}"), fallback)
        };
        self.get(k, default)
            + term("l") * s.inverse[0]
            + term("w") * s.inverse[1]
            + term("p") * s.inverse[2]
    }

    fn setup(&self, sign: f64, body: f64) -> Result<Params<f64>, CardError> {
        let s = self.dimensions()?;
        let Size {
            l, w, lc, wc, wj, ..
        } = s;
        let g = |k: &str, d| self.get(k, d);
        let z = |k: &str| self.z(k);
        let b = |k: &str, d| self.bin(&s, k, d);
        let p = |k: &str| b(k, 0.);
        let nf = self.nf;
        let dt = self.temp - self.tnom;
        let ratio = self.temp / self.tnom;
        let tr = ratio - 1.;
        let mode = z("tempmod");
        let checked = g("paramchk", 1.) == 1.;
        let vtm = KB_Q * self.temp;
        let vt0 = KB_Q * self.tnom;
        let toxe = g(
            "toxe",
            if self.has("toxp") {
                z("toxp") + z("dtox")
            } else {
                3e-9
            },
        );
        let toxp = g(
            "toxp",
            if self.has("toxe") {
                toxe - z("dtox")
            } else {
                toxe
            },
        );
        let toxm = g("toxm", toxe);
        let epsrox = g("epsrox", 3.9);
        let coxe = epsrox * EPS0 / toxe;
        let coxp = epsrox * EPS0 / toxp;
        let factor = detmath::sqrt(EPS_SI / (epsrox * EPS0) * toxe);
        let xj = b("xj", 0.15e-6);
        let litl = detmath::sqrt(3. * 3.9 / epsrox * xj * toxe);
        let ni = 1.45e10
            * (self.tnom / 300.15)
            * detmath::sqrt(self.tnom / 300.15)
            * exp64(21.5565981 - band_gap(self.tnom) / (2. * vt0));
        let ndep = if !self.has("ndep") && self.has("gamma1") {
            let t = p("gamma1") * coxe;
            3.01248e22 * t * t
        } else {
            b("ndep", 1.7e17)
        };
        let nsub = b("nsub", 6e16);
        let phi = vt0 * log64(ndep / ni) + p("phin") + 0.4;
        let sqrt_phi = detmath::sqrt(phi);
        let xdep0 = detmath::sqrt(2. * EPS_SI / (Q_E * ndep * 1e6)) * sqrt_phi;
        let cdep0 = detmath::sqrt(Q_E * EPS_SI * ndep * 1e6 / 2. / phi);
        let vbi = vt0 * log64(b("nsd", 1e20) * ndep / (ni * ni));
        let ngate = p("ngate");
        let poly = if ngate > 1e18 && ngate < 1e25 {
            1e6 * 1.602176634e-19 * EPS_SI * ngate / (coxe * coxe)
        } else {
            0.
        };
        let mut vbm = b("vbm", -3.);
        // Resolve supported bin terms even when the base parameter is
        // absent. Only the base keys select explicit body coefficients.
        let [k1_bin, k2_bin] = ["k1", "k2"].map(p);
        let (k1, mut k2) = if self.has("k1") || self.has("k2") {
            (
                if self.has("k1") { k1_bin } else { 0.53 },
                if self.has("k2") { k2_bin } else { -0.0186 },
            )
        } else {
            let xt = b("xt", 1.55e-7);
            let vbx = -if self.has("vbx") {
                p("vbx")
            } else {
                phi - 7.7348e-4 * ndep * xt * xt
            }
            .abs();
            vbm = -vbm.abs();
            let gamma1 = if self.has("gamma1") {
                p("gamma1")
            } else {
                5.753e-12 * detmath::sqrt(ndep) / coxe
            };
            let gamma2 = if self.has("gamma2") {
                p("gamma2")
            } else {
                5.753e-12 * detmath::sqrt(nsub) / coxe
            };
            let k2 = (gamma1 - gamma2) * (detmath::sqrt(phi - vbx) - sqrt_phi)
                / (2. * (detmath::sqrt(phi * (phi - vbm)) - phi) + vbm);
            (gamma2 - 2. * k2 * detmath::sqrt(phi - vbm), k2)
        };
        let k1ox = k1 * toxe / toxm;
        let mut vth0 = p("vth0");
        let mut vfb = if self.has("vfb") {
            p("vfb")
        } else if self.has("vth0") {
            sign * vth0 - phi - k1 * sqrt_phi
        } else {
            -1.
        };
        if !self.has("vth0") {
            vth0 = sign * (vfb + phi + k1 * sqrt_phi);
        }
        let dvt0 = b("dvt0", 2.2);
        let dvt1 = b("dvt1", 0.53);
        let dvt0w = p("dvt0w");
        let dvt1w = b("dvt1w", 5.3e6);
        let dsub = b("dsub", g("drout", 0.56));
        let drout = b("drout", 0.56);
        let lpe0 = b("lpe0", 1.74e-7);
        let lpeb = p("lpeb");
        let delta = b("delta", 0.01);
        let fprout = p("fprout");
        let pclm = b("pclm", 1.3);
        let pdits = p("pdits");
        let pditsl = z("pditsl");
        let clc = b("clc", 1e-7);
        // Fatal checks use the effective geometry, before DVT scaling and
        // exponential transforms. PARAMCHK only controls advisory corrections.
        for (key, value) in [
            ("ndep", ndep),
            ("nsub", nsub),
            ("phi", phi),
            ("xj", xj),
            ("toxe", toxe),
            ("toxp", toxp),
            ("toxm", toxm),
            ("toxref", g("toxref", 3e-9)),
            ("pclm", pclm),
        ] {
            if !value.is_finite() || value <= 0. {
                return Err(CardError::Invalid(key, value));
            }
        }
        for (key, value) in [
            ("dvt1", dvt1),
            ("dvt1w", dvt1w),
            ("dsub", dsub),
            ("drout", drout),
            ("delta", delta),
            ("fprout", fprout),
            ("pdits", pdits),
            ("pditsl", pditsl),
            ("clc", clc),
        ] {
            if !value.is_finite() || value < 0. {
                return Err(CardError::Invalid(key, value));
            }
        }
        let lintnoi = z("lintnoi");
        if 2. * lintnoi > l {
            return Err(CardError::Invalid("lintnoi", lintnoi));
        }
        if !(0. ..=1e25).contains(&ngate) {
            return Err(CardError::Invalid("ngate", ngate));
        }
        for (key, value) in [("lpe0", lpe0), ("lpeb", lpeb)] {
            if value < -l {
                return Err(CardError::Invalid(key, value));
            }
        }
        let dvt1 = dvt1 * l;
        let dvt1w = dvt1w * w * l;
        let lt = factor * detmath::sqrt(xdep0);
        let narrow = toxe * phi / (w + b("w0", 2.5e-6));
        let rolloff = k1ox * (detmath::sqrt(1. + lpe0 / l) - 1.) * sqrt_phi;
        let kt = b("kt1", -0.11) + p("kt1l") / l;
        let k3 = b("k3", 80.);
        let shift = if mode < 2. {
            kt * tr
        } else {
            -b("kt1", -0.11) * tr
        };
        let flat = -dvt0w * theta(dvt1w / lt) * (vbi - phi) - dvt0 * theta(dvt1 / lt) * (vbi - phi)
            + k3 * narrow
            + (rolloff + shift)
            - phi
            - k1 * sqrt_phi;
        let lt = detmath::sqrt(EPS_SI / (epsrox * EPS0) * toxe * xdep0);
        let theta0 = theta(dsub * l / lt);
        let theta_out = b("pdiblc1", 0.39) * theta(drout * l / lt) + b("pdiblc2", 0.0086);

        let mut eta0 = b("eta0", 0.08) + p("teta0") * dt / self.tnom;
        let mut u0 = b("u0", if sign > 0. { 0.067 } else { 0.025 });
        if u0 > 1. {
            u0 /= 1e4;
        }
        u0 = u0 * (1. - p("up") * exp64(-l / b("lp", 1e-8))) * pow(ratio, b("ute", -1.5));
        let at = b("at", 3.3e4);
        let vsat = b("vsat", 8e4);
        let mut vsat = if mode == 0. {
            vsat - at * tr
        } else {
            vsat * (1. - at * dt)
        };
        let ([velocity, dvth, dk2, deta], well) = self.layout(tr);
        vsat *= velocity;
        vth0 += dvth;
        k2 += dk2;
        eta0 += deta;
        vth0 += p("kvth0we") * well;
        k2 += p("k2we") * well;
        // The last mulu0 assignment in 4.8.3 reads the original size
        // mobility again, overwriting the intermediate LOD/WPE corrections.
        u0 *= g("mulu0", 1.);
        let delvto = z("delvto");
        vth0 += delvto;
        vfb += sign * delvto;
        let vbsc = if k2 < 0. {
            let t = 0.5 * k1 / k2;
            (0.9 * (phi - t * t)).clamp(-30., -3.)
        } else {
            -30.
        }
        .min(vbm);
        let mobility = |base, slope| match mode {
            0. => base + slope * tr,
            3. => base * pow(ratio, slope),
            _ => base * (1. + slope * dt),
        };
        let wr = pow(wj * 1e6, b("wr", 1.)) * nf;
        let resistance = |r: f64| {
            let r = if mode == 0. {
                r + p("prt") * tr
            } else {
                r * (1. + p("prt") * dt)
            };
            let value = r * nf / wr;
            if checked {
                value.max(0.)
            } else {
                value
            }
        };
        let rb = |k: &str| {
            let r = g(k, 50.);
            if body == 0. {
                0.
            } else if r < 1e-3 {
                1e3
            } else {
                g("gbmin", 1e-12) + 1. / r
            }
        };
        let a2 = b("a2", 1.);
        let voffcv = p("voffcv") * (1. + p("tvoffcv") * dt);
        let t = l / (b("xn", 3.) * l + g("lc", 5e-9).max(0.));
        let cf = b(
            "cf",
            2. * epsrox * EPS0 / BSIM_PI * log64(1. + 0.4e-6 / toxe),
        );
        for (key, value) in [("vsat", vsat), ("u0", u0)] {
            if value <= 0. {
                return Err(CardError::Invalid(key, value));
            }
        }
        if w + b("w0", 2.5e-6) == 0. || w + p("b1") == 0. {
            return Err(CardError::Unsupported);
        }
        let junction = [false, true].map(|drain| self.junction(&s, drain, coxe, cf));
        for (side, names) in junction
            .iter()
            .zip([["vtss", "vtssws", "vtsswgs"], ["vtsd", "vtsswd", "vtsswgd"]])
        {
            for (component, key) in side.component.iter().zip(names) {
                if component.trap < 0. {
                    return Err(CardError::Invalid(key, component.trap));
                }
            }
        }
        Ok(Params {
            sign,
            mi: g("mult_i", 1.) * g("m", 1.),
            mq: g("mult_q", 1.) * g("m", 1.),
            nf,
            body,
            rbpb: rb("rbpb"),
            rbps: rb("rbps"),
            rbpd: rb("rbpd"),
            rbsb: rb("rbsb"),
            rbdb: rb("rbdb"),
            vcrit: VT0 * log64(VT0 / (std::f64::consts::SQRT_2 * 1e-14)),
            leff: l,
            weff: w,
            weff_cj: wj,
            vtm,
            pocket_vt: if mode < 2. { vtm } else { vt0 },
            coxe,
            coxp,
            toxe,
            toxp,
            poly,
            vfb,
            phi,
            sqrt_phi,
            xdep0,
            cdep0,
            vbi,
            factor,
            litl,
            vbsc,
            vth0: sign * vth0,
            k1,
            k1ox,
            k2ox: k2 * toxe / toxm,
            lpe: detmath::sqrt(1. + lpeb / l),
            narrow,
            k3,
            k3b: p("k3b"),
            rolloff,
            kt,
            kt2: b("kt2", 0.022),
            tr,
            eta0,
            etab: b("etab", -0.07),
            theta0,
            theta_out,
            dvt0,
            dvt1,
            dvt2: b("dvt2", -0.032),
            dvt0w,
            dvt1w,
            dvt2w: b("dvt2w", -0.032),
            dvtp0: p("dvtp0"),
            dvtp1: p("dvtp1"),
            dvtp2: p("dvtp5") + p("dvtp2") * dexp(-p("dvtp3") * log64(l)),
            dvtp4: p("dvtp4"),
            nfactor: b("nfactor", 1.) + p("tnfactor") * dt / self.tnom,
            cdsc: b("cdsc", 2.4e-4),
            cdscb: p("cdscb"),
            cdscd: p("cdscd"),
            cit: p("cit"),
            mstar: mstar(p("minv")),
            voff: b("voff", -0.08) * (1. + p("tvoff") * dt) + z("voffl") / l,
            dwg: p("dwg"),
            dwb: p("dwb"),
            prwg: if checked {
                b("prwg", 1.).max(0.)
            } else {
                b("prwg", 1.)
            },
            prwb: p("prwb"),
            rds0: if checked && b("rdsw", 200.) < 0. {
                0.
            } else {
                resistance(b("rdsw", 200.))
            },
            rdsmin: resistance(z("rdswmin")),
            xj,
            a0: b("a0", 1.),
            ags: p("ags"),
            a1: if checked && a2 > 1. { 0. } else { p("a1") },
            a2: if checked { a2.clamp(0.01, 1.) } else { a2 },
            b0: p("b0"),
            b1: p("b1"),
            keta: b("keta", -0.047),
            ketac: b("ketac", g("keta", -0.047)),
            u0,
            ua: mobility(b("ua", 1e-9), b("ua1", 1e-9)),
            ub: mobility(b("ub", 1e-19), b("ub1", -1e-18)),
            uc: mobility(b("uc", -0.0465e-9), b("uc1", -0.056e-9)),
            ud: mobility(p("ud"), p("ud1")),
            vsat,
            delta,
            lambda: if z("lambda") > 0. { p("lambda") } else { 0. },
            vtl: if z("vtl") > 0. {
                p("vtl") * ((1. - t) / (1. + t))
            } else {
                0.
            },
            vtfbphi2: (4. * (sign * vth0 - vfb - phi)).max(0.),
            ados: g("ados", 1.),
            bdos: g("bdos", 1.),
            fprout,
            pvag: p("pvag"),
            pclm,
            pdiblb: p("pdiblcb"),
            pdits,
            pditsd: p("pditsd"),
            pditsl,
            pscbe1: b("pscbe1", 4.24e8),
            pscbe2: b("pscbe2", 1e-5),
            alpha0: p("alpha0"),
            alpha1: p("alpha1"),
            beta0: p("beta0"),
            gidlmod: z("gidlmod"),
            gidlclamp: g("gidlclamp", -1e-5),
            cvcharge: z("cvchargemod"),
            coxwl: coxe * wc * lc * nf,
            mstarcv: mstar(p("minvcv")),
            voffcv,
            voffcbncv: voffcv + z("voffcvl") / l,
            noff: b("noff", 1.),
            vfbzb: flat + sign * vth0,
            acde: b("acde", 1.) * pow(ndep / 2e16, -0.25),
            ldeb: detmath::sqrt(EPS_SI * vt0 / (Q_E * ndep * 1e6)) / 3.,
            moin: b("moin", 15.),
            abulkcv: 1. + pow(clc / lc, b("cle", 0.6)),
            xpart: z("xpart"),
            cgbo: g("cgbo", 2. * g("dwc", z("wint")) * coxe) * lc * nf,
            junction,
        })
    }

    // Layout-dependent saturation velocity and threshold offsets.
    fn layout(&self, tr: f64) -> ([f64; 4], f64) {
        let z = |k: &str| self.z(k);
        let l = self.get("l", 5e-6);
        let w = self.get("w", 5e-6) / self.nf;
        let mut stress = [1., 0., 0., 0.];
        if let Some([sa, sb, sd]) = self.stress {
            let factor = |key: &str, suffix: &str| {
                let x = pow(l + z("xl"), z(&format!("llod{suffix}")));
                let y = pow(w + z("xw") + z("wlod").max(0.), z(&format!("wlod{suffix}")));
                1. + (z(&format!("l{key}")) / x
                    + z(&format!("w{key}")) / y
                    + z(&format!("p{key}")) / (x * y))
            };
            let ku = factor("ku0", "ku0") * (1. + z("tku0") * tr) + 1e-9;
            let kv = factor("kvth0", "vth");
            let kv = detmath::sqrt(kv * kv + 1e-9);
            let reference =
                1. / (self.get("saref", 1e-6) + 0.5 * l) + 1. / (self.get("sbref", 1e-6) + 0.5 * l);
            let avg = |edge: f64| {
                (0..self.nf as usize).fold(0., |acc, i| {
                    acc + 1. / self.nf / (edge + 0.5 * l + i as f64 * (sd + l))
                })
            };
            let actual = avg(sa) + avg(sb);
            let shift = actual - reference;
            let rho = z("ku0") / ku * actual;
            let rho0 = z("ku0") / ku * reference;
            let k = z("kvsat").clamp(-1., 1.);
            stress = [
                (1. + k * rho) / (1. + k * rho0),
                z("kvth0") / kv * shift,
                z("stk2") / pow(kv, self.get("lodk2", 1.)) * shift,
                z("steta0") / pow(kv, self.get("lodeta0", 1.)) * shift,
            ];
        }
        let mut well = 0.;
        // Extractors supply geometry independently of the model's WPE switch.
        let mut sc = ["sca", "scb", "scc"].map(z);
        if z("wpemod") == 1. {
            let x = z("sc");
            if x > 0. && !["sca", "scb", "scc"].iter().any(|k| self.has(k)) {
                let y = x + w;
                let r = self.get("scref", 1e-6);
                let integral = |t: f64, k: f64| (t / k + r / (k * k)) * exp64(-k * t / r);
                sc = [
                    r * r / (x * y),
                    (integral(x, 10.) - integral(y, 10.)) / w,
                    (integral(x, 20.) - integral(y, 20.)) / w,
                ];
            }
            well = sc[0].max(0.) + z("web") * sc[1].max(0.) + z("wec") * sc[2].max(0.);
        }
        (stress, well)
    }

    // Diffusion area, exposed perimeter and contact conductance. Even finger
    // counts contribute both outer edges to just one terminal.
    fn diffusion(&self, w: f64, drain: bool) -> (f64, f64, f64) {
        let nf = self.nf;
        let geo = self.z("geomod") as i32;
        let rg = self.z("rgeomod") as i32;
        let ends = if nf % 2. != 0. {
            1.
        } else if drain == (self.z("min") == 1.) {
            2.
        } else {
            0.
        };
        let internal = nf - ends;
        let d = self.z("dmcg") - self.z("dmcgt");
        let iso = d + self.get("dmci", self.z("dmcg"));
        let merged = self.z("dmdg") - self.z("dmcgt");
        let isolated = matches!((drain, geo), (false, 0 | 1 | 4) | (true, 0 | 2 | 6));
        let shared = matches!((drain, geo), (false, 2 | 3 | 5) | (true, 1 | 3 | 7));
        let single = matches!((drain, geo), (false, 9) | (true, 10));
        let (outer, inner, length, edge) = if geo >= 9 {
            if single {
                (1., nf - 1., iso, w)
            } else {
                (0., nf, d, 0.)
            }
        } else if isolated {
            (ends, internal, iso, w)
        } else if shared {
            (0., nf, d, 0.)
        } else {
            (ends, internal, merged, 0.)
        };
        let area = outer * (length * w) + inner * (d * w);
        let perimeter = outer * (length + length + edge) + inner * (d + d);
        let (ak, pk, nk) = if drain {
            ("ad", "pd", "nrd")
        } else {
            ("as", "ps", "nrs")
        };
        let area = self.get(ak, area).max(0.);
        let perimeter = if self.has(pk) && self.get("permod", 1.) != 0. {
            self.z(pk) - w * nf
        } else {
            self.get(pk, perimeter)
        }
        .max(0.);
        let sheet = self.z("rsh");
        let resistance = |width: f64| {
            if self.has(nk) {
                return sheet * self.z(nk);
            }
            if rg == 0 {
                return 0.;
            }
            let wide = |n: f64| if n > 0. { sheet * d / (width * n) } else { 0. };
            let mut inside = wide(internal);
            let outside = if geo >= 9 {
                inside = wide(if single { nf - 2. } else { nf });
                if single {
                    0.5 * sheet * d / width
                } else {
                    0.
                }
            } else if isolated || shared {
                if ends == 0. {
                    0.
                } else if matches!((drain, rg), (false, 1 | 2 | 5) | (true, 1 | 3 | 7)) {
                    wide(ends)
                } else if matches!((drain, rg), (false, 3 | 4 | 6) | (true, 2 | 4 | 8)) {
                    let span = if isolated {
                        3. * ends * iso
                    } else {
                        6. * ends * d
                    };
                    if span > 0. {
                        sheet * width / span
                    } else {
                        0.
                    }
                } else {
                    0.
                }
            } else if matches!(geo, 5 | 7) {
                sheet * merged / (width * ends)
            } else {
                sheet * merged / width
            };
            if inside <= 0. {
                outside
            } else if outside <= 0. {
                inside
            } else {
                inside * outside / (inside + outside)
            }
        };
        let active =
            self.z("tnoimod") == 1. || (sheet > 0. && resistance(self.get("w", 5e-6)) > 0.);
        let r = resistance(w);
        let conductance = if !active {
            0.
        } else if r > 0. {
            1. / r
        } else {
            1e3
        };
        (area, perimeter, conductance)
    }

    fn junction(&self, s: &Size, drain: bool, coxe: f64, cf: f64) -> Junction<f64> {
        let (area, perimeter, conductance) = self.diffusion(s.wj, drain);
        let edge = s.wj * self.nf;
        let side = |source: &str, dest: &str, default: f64| {
            let value = self.get(source, default);
            if drain {
                self.get(dest, value)
            } else {
                value
            }
        };
        let emission = side("njs", "njd", 1.);
        let nvt = KB_Q * self.temp * emission;
        let ratio = self.temp / self.tnom;
        let dt = self.temp - self.tnom;
        let eg0 = band_gap(self.tnom);
        let vt0 = KB_Q * self.tnom;
        let thermal = eg0 / vt0 - band_gap(self.temp) / (KB_Q * self.temp);
        let scale = exp64((thermal + side("xtis", "xtid", 3.) * log64(ratio)) / emission);
        // Resolve the card independently of this finger's diffusion.
        // An empty junction suppresses even the gate-edge current.
        let bottom = side("jss", "jsd", 1e-4);
        let wall = side("jsws", "jswd", 0.);
        let gate = side("jswgs", "jswgd", 0.);
        let isat = if area == 0. && perimeter == 0. {
            0.
        } else {
            area * (bottom * scale).max(0.)
                + perimeter * (wall * scale).max(0.)
                + edge * (gate * scale).max(0.)
        };
        let ijth = side("ijthsfwd", "ijthdfwd", 0.1).max(0.);
        let vf = if isat > 0. {
            nvt * log64(1. + ijth / isat)
        } else {
            0.
        };
        let ivf = if isat > 0. {
            isat * exp64(vf / nvt)
        } else {
            0.
        };
        let checked = self.get("paramchk", 1.) == 1.;
        let component = from_fn(|i| {
            let suffix = ["", "sw", "swg"][i];
            let unit = [area, perimeter, edge][i];
            let coeff = |key: &str, default| {
                side(
                    &format!("{key}{suffix}s"),
                    &format!("{key}{suffix}d"),
                    default,
                )
            };
            let cap = coeff("cj", [5e-4, 5e-10, self.get("cjsws", 5e-10)][i]).max(0.)
                * (1. + self.z(&format!("tcj{suffix}")) * dt).max(0.)
                * unit;
            let phi = (coeff("pb", if i == 2 { self.get("pbsws", 1.) } else { 1. }).max(0.1)
                - self.z(&format!("tpb{suffix}")) * dt)
                .max(0.01);
            let grading = coeff("mj", [0.5, 0.33, self.get("mjsws", 0.33)][i]);
            let ideal = |key: &str, default| {
                side(
                    &format!("{key}{suffix}"),
                    &format!("{key}{suffix}d"),
                    default,
                )
            };
            let nvt = vt0 * (ideal("njts", 20.) * (1. + ideal("tnjts", 0.) * (ratio - 1.)));
            let t = dexp(coeff("xts", 0.02) * (eg0 / (KB_Q * self.temp) * (ratio - 1.)));
            let width = if i == 2 {
                detmath::sqrt(self.z("jtweff").max(0.) / s.wj) + 1.
            } else {
                1.
            };
            Component {
                cap,
                phi,
                grading: if checked { grading.min(0.99) } else { grading },
                reverse: t * unit * width * coeff("jts", 0.),
                nvt,
                trap: coeff("vts", 10.),
            }
        });
        let (ov, fringe, kappa) = if drain {
            ("cgdo", "cgdl", "ckappad")
        } else {
            ("cgso", "cgsl", "ckappas")
        };
        let default = if self.z("dlc") > 0. {
            self.z("dlc") * coxe - self.z(fringe)
        } else {
            0.6 * self.get("xj", 0.15e-6) * coxe
        };
        let leak = |key: &str, d| {
            let base = self.get(&format!("{key}gidl"), d);
            self.bin(
                s,
                &format!("{key}{}", if drain { "gidl" } else { "gisl" }),
                base,
            )
        };
        Junction {
            conductance,
            isat,
            nvt,
            vf,
            ivf,
            // Forward depletion charge uses a quadratic continuation.
            // Sum the zero-bias capacitance and slope once in component order.
            c0: component.iter().fold(0., |sum, a| sum + a.cap),
            grad: component
                .iter()
                .fold(0., |sum, a| sum + a.cap * a.grading / a.phi),
            component,
            overlap: (self.get(ov, default) + cf) * s.wc,
            fringe: s.wc * self.bin(s, fringe, 0.),
            kappa: self.bin(s, kappa, self.get("ckappas", 0.6)).max(0.02),
            a: leak("a", 0.),
            b: leak("b", 2.3e9),
            c: leak("c", 0.5),
            e: leak("e", 0.8),
            r: leak("r", 1.),
            k: leak("k", 0.),
            f: leak("f", 1.),
        }
    }
}

// Forward partials with respect to intrinsic Vgs, Vds and Vbs. Keep dV/dVs
// implicit until stamping. P is 1 for a linearization and 0 for a residual.
// A residual D is exactly one lane vector, including across non-inlined
// model stages. All slope-only arithmetic has no consumer in that version.
#[derive(Clone, Copy)]
struct Partials<V> {
    g: V,
    d: V,
    b: V,
}

#[derive(Clone, Copy)]
struct D<V, const P: usize> {
    x: V,
    partials: [Partials<V>; P],
}

impl<V: SimdF64, const P: usize> D<V, P> {
    #[inline(always)]
    fn new(x: V, g: V, d: V, b: V) -> Self {
        Self {
            x,
            partials: [Partials { g, d, b }; P],
        }
    }
    #[inline(always)]
    fn grad(self) -> Partials<V> {
        self.partials.first().copied().unwrap_or(Partials {
            g: V::zero(),
            d: V::zero(),
            b: V::zero(),
        })
    }
    fn c(x: V) -> Self {
        Self::new(x, V::zero(), V::zero(), V::zero())
    }
    fn num(x: f64) -> Self {
        Self::c(V::splat(x))
    }
    fn gate(x: V) -> Self {
        Self::new(x, V::one(), V::zero(), V::zero())
    }
    fn drain(x: V) -> Self {
        Self::new(x, V::zero(), V::one(), V::zero())
    }
    fn bulk(x: V) -> Self {
        Self::new(x, V::zero(), V::zero(), V::one())
    }
    #[inline(always)]
    fn select(m: V::Mask, a: Self, b: Self) -> Self {
        Self::new(
            V::select(m, a.x, b.x),
            V::select(m, a.grad().g, b.grad().g),
            V::select(m, a.grad().d, b.grad().d),
            V::select(m, a.grad().b, b.grad().b),
        )
    }
    // Skip an expensive optional equation only when every lane omits
    // it. Mixed tiles use exactly the same per-lane selection.
    #[inline(always)]
    fn optional(mask: V::Mask, default: Self, compute: impl FnOnce() -> Self) -> Self {
        if V::any(mask) {
            Self::select(mask, compute(), default)
        } else {
            default
        }
    }
    fn lt(self, k: f64) -> V::Mask {
        self.x.lt(V::splat(k))
    }
    fn gt(self, k: f64) -> V::Mask {
        V::splat(k).lt(self.x)
    }
    fn chain(self, x: V, slope: V) -> Self {
        let q = self.grad();
        Self::new(x, q.g * slope, q.d * slope, q.b * slope)
    }
    fn lane_sqrt(self) -> Self {
        let x = self.x.lane_sqrt();
        self.chain(x, V::splat(0.5) / x)
    }
    fn sq(self) -> Self {
        self * self
    }
    fn lane_exp(self) -> Self {
        let x = self.x.lane_exp();
        self.chain(x, x)
    }
    fn lane_log(self) -> Self {
        self.chain(self.x.lane_log(), V::one() / self.x)
    }
    fn dexp(self) -> Self {
        let e = Self::select(self.gt(34.), (1. + self - 34.) * MAX_EXP, self.lane_exp());
        Self::select(self.lt(-34.), Self::num(MIN_EXP), e)
    }
    fn clipped_exp(self) -> Self {
        let e = Self::select(self.gt(34.), Self::num(MAX_EXP), self.lane_exp());
        Self::select(self.lt(-34.), Self::num(MIN_EXP), e)
    }
    fn smooth(self) -> Self {
        Self::optional(self.lt(-0.5), 1. + self, || {
            (1. + 3. * self) / (3. + 8. * self)
        })
    }
    fn inverse_body(self) -> Self {
        let low = self.lt(-0.9);
        let num = Self::select(low, 17. + 20. * self, Self::num(1.));
        num / (self + V::select(low, V::splat(0.8), V::one()))
    }
    fn bulk_floor(self) -> Self {
        Self::optional(self.lt(0.1), self, || (0.2 - self) / (3. - 20. * self))
    }
    fn theta(self) -> Self {
        Self::optional(self.lt(34.), Self::num(1. / (MAX_EXP - 2.)), || {
            let e = self.lane_exp();
            e / ((e - 1.).sq() + 2. * e * MIN_EXP)
        })
    }
}
impl<V: SimdF64, const P: usize> Add for D<V, P> {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        let (a, b) = (self.grad(), r.grad());
        Self::new(self.x + r.x, a.g + b.g, a.d + b.d, a.b + b.b)
    }
}
impl<V: SimdF64, const P: usize> Sub for D<V, P> {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        let (a, b) = (self.grad(), r.grad());
        Self::new(self.x - r.x, a.g - b.g, a.d - b.d, a.b - b.b)
    }
}
impl<V: SimdF64, const P: usize> Neg for D<V, P> {
    type Output = Self;
    fn neg(self) -> Self {
        let a = self.grad();
        Self::new(-self.x, -a.g, -a.d, -a.b)
    }
}
impl<V: SimdF64, const P: usize> Mul for D<V, P> {
    type Output = Self;
    #[allow(clippy::suspicious_arithmetic_impl, reason = "product rule")]
    fn mul(self, r: Self) -> Self {
        let (a, b) = (self.grad(), r.grad());
        Self::new(
            self.x * r.x,
            a.g * r.x + self.x * b.g,
            a.d * r.x + self.x * b.d,
            a.b * r.x + self.x * b.b,
        )
    }
}
impl<V: SimdF64, const P: usize> Div for D<V, P> {
    type Output = Self;
    #[inline(always)]
    fn div(self, r: Self) -> Self {
        let (a, b) = (self.grad(), r.grad());
        let x = self.x / r.x;
        Self::new(
            x,
            (a.g - x * b.g) / r.x,
            (a.d - x * b.d) / r.x,
            (a.b - x * b.b) / r.x,
        )
    }
}
impl<V: SimdF64, const P: usize> Add<V> for D<V, P> {
    type Output = Self;
    fn add(self, r: V) -> Self {
        Self {
            x: self.x + r,
            ..self
        }
    }
}
impl<V: SimdF64, const P: usize> Sub<V> for D<V, P> {
    type Output = Self;
    fn sub(self, r: V) -> Self {
        Self {
            x: self.x - r,
            ..self
        }
    }
}
impl<V: SimdF64, const P: usize> Mul<V> for D<V, P> {
    type Output = Self;
    fn mul(self, r: V) -> Self {
        self.chain(self.x * r, r)
    }
}
impl<V: SimdF64, const P: usize> Div<V> for D<V, P> {
    type Output = Self;
    fn div(self, r: V) -> Self {
        let a = self.grad();
        Self::new(self.x / r, a.g / r, a.d / r, a.b / r)
    }
}
macro_rules! constants {
    ($trait:ident,$method:ident,$op:tt)=>{
        impl<V:SimdF64,const P:usize> $trait<f64> for D<V, P> {
            type Output=Self;
            fn $method(self,r:f64)->Self {self $op V::splat(r)}
        }
        impl<V:SimdF64,const P:usize> $trait<D<V, P>> for f64 {
            type Output=D<V, P>;
            fn $method(self,r:D<V, P>)->D<V, P> {D::num(self) $op r}
        }
    }
}
constants!(Add,add,+);
constants!(Sub,sub,-);
impl<V: SimdF64, const P: usize> Mul<f64> for D<V, P> {
    type Output = Self;
    fn mul(self, r: f64) -> Self {
        self * V::splat(r)
    }
}
impl<V: SimdF64, const P: usize> Mul<D<V, P>> for f64 {
    type Output = D<V, P>;
    fn mul(self, r: D<V, P>) -> D<V, P> {
        r * V::splat(self)
    }
}
constants!(Div,div,/);

struct Bias<V, const P: usize> {
    ds: D<V, P>,
    gs: D<V, P>,
    bs: D<V, P>,
    body_slope: V,
    threshold: D<V, P>,
    n: D<V, P>,
    overdrive: D<V, P>,
    vg: D<V, P>,
    abulk: D<V, P>,
    abulk_cv: D<V, P>,
    sqrt_phis: D<V, P>,
}

fn poly_gate<V: SimdF64, const P: usize>(p: &Params<V>, gate: D<V, P>) -> D<V, P> {
    let c = V::splat;
    let delta = gate.x - (p.vfb + p.phi);
    let active = V::zero().lt(p.poly) & V::zero().lt(delta);
    if !V::any(active) {
        return gate;
    }
    let poly = V::select(active, p.poly, V::one());
    let t = (V::one() + c(2.) * delta.max(V::zero()) / poly).lane_sqrt();
    let v = c(2.) * delta / (t + V::one());
    let a = c(1.12) - c(0.5) * v * v / poly - c(0.05);
    let root = (a * a + c(0.224)).lane_sqrt();
    let drop = c(1.12) - c(0.5) * (a + root);
    let slope = V::one() - (c(0.5) - c(0.5) / t) * (V::one() + a / root);
    D::select(active, gate.chain(gate.x - drop, slope), gate)
}

#[inline(never)]
fn effective_gate<V: SimdF64, const P: usize>(
    p: &Params<V>,
    n: D<V, P>,
    overdrive: D<V, P>,
    m: V,
    offset: V,
) -> D<V, P> {
    let nv = n * p.vtm;
    let top = overdrive * m;
    let arg = top / nv;
    let e = D::select(arg.lt(-34.), D::num(MIN_EXP), arg.lane_exp());
    let top = D::select(arg.gt(34.), top, n * ((1. + e).lane_log() * p.vtm));
    let bottom = (D::c(offset) - D::c(V::one() - m) * overdrive) / nv;
    top / (n * (bottom.clipped_exp() * (p.coxe / p.cdep0)) + m)
}

#[inline(never)]
fn bias<V: SimdF64, const P: usize>(p: &Params<V>, vgs: V, vds: V, vbs: V) -> Bias<V, P> {
    let pick = D::<V, P>::select;
    let c = D::<V, P>::c;
    let ds = D::drain(vds);
    let gs = poly_gate(p, D::gate(vgs));
    let t = vbs - p.vbsc - V::splat(0.001);
    let r = (t * t - p.vbsc * V::splat(0.004)).lane_sqrt();
    let lower = V::splat(-0.002) / (r - t);
    let half = V::splat(0.5);
    let slope = V::select(
        t.lt(V::zero()),
        lower * p.vbsc / r,
        half * (V::one() + t / r),
    );
    let bs = V::select(
        t.lt(V::zero()),
        (V::one() + lower) * p.vbsc,
        half * (t + r) + p.vbsc,
    );
    let limit = p.phi * V::splat(0.95);
    let t = limit - bs - V::splat(0.001);
    let root = (t * t + limit * V::splat(0.004)).lane_sqrt();
    let body_slope = slope * (half * (V::one() + t / root));
    // Carry the partial with respect to effective body bias until
    // the final chain rule, including the nearly cancelling C-V terms.
    let bs = D::bulk(limit - half * (t + root));
    let sqrt_phis = (c(p.phi) - bs).lane_sqrt();
    let xdep = sqrt_phis.chain(sqrt_phis.x * p.xdep0 / p.sqrt_phi, p.xdep0 / p.sqrt_phi);
    let length = xdep.lane_sqrt() * p.factor;
    let theta = (c(p.dvt1) / (length * (bs * p.dvt2).smooth())).theta();
    let theta_w = (c(p.dvt1w) / (length * (bs * p.dvt2w).smooth())).theta();
    let eta = bs * p.etab + p.eta0;
    let eta = D::optional(eta.lt(1e-4), eta, || (2e-4 - eta) / (3. - 2e4 * eta));
    let barrier = p.vbi - p.phi;
    let threshold = c(p.vth0) + (sqrt_phis * p.k1ox - p.k1 * p.sqrt_phi) * p.lpe
        - bs * p.k2ox
        - theta * p.dvt0 * barrier
        - theta_w * p.dvt0w * barrier
        + (bs * p.k3b + p.k3) * p.narrow
        + ((bs * p.kt2 + p.kt) * p.tr + p.rolloff)
        - eta * p.theta0 * ds;
    // Keep the depletion and charge-sharing terms in Berkeley order.
    // The small source column of the capacitance matrix depends on n.b.
    let dep = V::splat(EPS_SI) / xdep.x * p.nfactor;
    let coupling = bs * p.cdscb + p.cdsc + ds * p.cdscd;
    let mut n = coupling * theta + dep + p.cit;
    for grad in &mut n.partials {
        grad.b = -dep / xdep.x * xdep.grad().b + coupling.x * theta.grad().b + p.cdscb * theta.x;
    }
    let n = (n / p.coxe).smooth();
    let threshold = D::optional(V::zero().lt(p.dvtp0), threshold, || {
        let arg = -ds * p.dvtp1;
        let tail = pick(arg.lt(-34.), D::num(MIN_EXP), arg.lane_exp());
        let pocket = (c(p.leff) / ((1. + tail) * p.dvtp0 + p.leff)).lane_log() * p.pocket_vt;
        threshold - n * pocket
    });
    let threshold = D::optional(!p.dvtp2.eq(V::zero()), threshold, || {
        let e = (2. * c(p.dvtp4) * ds).dexp();
        threshold - (e - 1.) * p.dvtp2 / (e + 1.)
    });
    let overdrive = gs - threshold;
    let vg = effective_gate(p, n, overdrive, p.mstar, p.voff);

    let coeff = 0.5 * c(p.k1ox) * p.lpe / sqrt_phis + p.k2ox - p.k3b * p.narrow;
    let ratio = c(p.leff) / (2. * (xdep * p.xj).lane_sqrt() + p.leff);
    let base = 1. + coeff * (ratio * p.a0 + p.b0 / (p.weff + p.b1));
    let slope = -coeff * (ratio * ratio.sq() * (p.ags * p.a0));
    // As in Berkeley, differentiate the channel at fixed effective gate
    // drive. Apply the gate chain rule after computing substrate current.
    let abulk = (base + slope * D::gate(vg.x)).bulk_floor() * (bs * p.keta).inverse_body();
    let abulk_cv = base.bulk_floor() * (bs * p.ketac).inverse_body() * p.abulkcv;
    Bias {
        ds,
        gs,
        bs,
        body_slope: if P == 0 { V::zero() } else { body_slope },
        threshold,
        n,
        overdrive,
        vg,
        abulk,
        abulk_cv,
        sqrt_phis,
    }
}

// Use the rationalized expression above pinch-off, and keep the drain
// tangent at the origin where the two orientations meet.
#[inline(never)]
fn smooth_vds<V: SimdF64, const P: usize>(sat: D<V, P>, drain: D<V, P>, delta: V) -> D<V, P> {
    let t = sat - drain - delta;
    let root = (t.x * t.x + V::splat(4.) * delta * sat.x).lane_sqrt();
    let root = D {
        x: root,
        ..t * (t.x / root) + sat * ((delta + delta) / root)
    };
    let v = D::select(
        t.lt(0.),
        sat * (1. - D::c(delta + delta) / (root - t)),
        sat - 0.5 * (t + root),
    );
    D::select(
        drain.x.eq(V::zero()),
        D::new(V::zero(), V::zero(), v.grad().d, V::zero()),
        v,
    )
}

fn centroid<V: SimdF64, const P: usize>(p: &Params<V>, field: D<V, P>) -> D<V, P> {
    D::c(p.ados * V::splat(1.9e-9))
        / (1. + (field.lane_log() * (p.bdos * V::splat(0.7))).lane_exp())
}

// Keep the saturation quadratic in its own vectorization unit. Inlining
// it into the channel law can exhaust LLVM's SLP search budget for Lane8.
#[inline(never)]
fn saturation<V: SimdF64, const P: usize>(
    p: &Params<V>,
    vg: D<V, P>,
    a: D<V, P>,
    w: D<V, P>,
    rds: D<V, P>,
    wvr: D<V, P>,
    esatl: D<V, P>,
) -> (D<V, P>, D<V, P>) {
    let pick = D::<V, P>::select;
    let c = D::<V, P>::c;
    let lambda = if V::any(!p.a1.eq(V::zero())) {
        let t = 1. - c(p.a2);
        let pos = t - vg * p.a1 - 0.0001;
        let neg = vg * p.a1 + p.a2 - 0.0001;
        pick(
            V::zero().lt(p.a1),
            c(p.a2) + t - 0.5 * (pos + (pos.sq() + 0.0004 * t).lane_sqrt()),
            pick(
                p.a1.lt(V::zero()),
                0.5 * (neg + (neg.sq() + 0.0004 * c(p.a2)).lane_sqrt()),
                c(p.a2),
            ),
        )
    } else {
        c(p.a2)
    };
    let v = vg + V::splat(2.) * p.vtm;
    let t = a * wvr;
    let qa = 2. * a * (t - 1. + 1. / lambda);
    let qb = v * (2. / lambda - 1.) + a * esatl + 3. * (v * t);
    let qc = v * (esatl + 2. * (v * wvr));
    let simple = rds.x.eq(V::zero()) & lambda.x.eq(V::one());
    let root = (qb.sq() - 2. * qa * qc).lane_sqrt();
    let mut quadratic = (qb - root) / qa;
    // At low Vds the gate derivative of Vdseff nearly cancels. Preserve
    // the adapter's rounding of the quadratic and its gate partials.
    for grad in &mut quadratic.partials {
        let inv = V::one() / lambda.x;
        let slope = lambda.grad().g / (lambda.x * lambda.x);
        let rel =
            w.grad().g / w.x + V::select(V::zero().lt(rds.x), rds.grad().g / rds.x, V::zero());
        let two = V::splat(2.);
        let da = two * (a.x * t.x * rel - a.x * slope + (two * t.x + inv - V::one()) * a.grad().g);
        let db = two * inv - V::one() - two * v.x * slope
            + a.x * esatl.grad().g
            + esatl.x * a.grad().g
            + V::splat(3.) * (t.x + v.x * t.x * rel + v.x * wvr.x * a.grad().g);
        let dc = esatl.x + v.x * esatl.grad().g + v.x * wvr.x * (V::splat(4.) + two * v.x * rel);
        grad.g = (db - (qb.x * db - da * qc.x - qa.x * dc) / root.x - quadratic.x * da) / qa.x;
    }
    let sat = D::optional(simple, quadratic, || (esatl * v) * (1. / (a * esatl + v)));
    (lambda, sat)
}

// Bias-dependent terms shared by the output resistance corrections.
struct Channel<V, const P: usize> {
    eff: D<V, P>,
    sat: D<V, P>,
    esat: D<V, P>,
    esatl: D<V, P>,
    rds: D<V, P>,
    vasat: D<V, P>,
    idl: D<V, P>,
    cwl: V,
}

#[inline(never)]
fn channel<V: SimdF64, const P: usize>(p: &Params<V>, bias: &Bias<V, P>) -> Channel<V, P> {
    let pick = D::<V, P>::select;
    let c = D::<V, P>::c;
    let Bias {
        ds,
        bs,
        threshold: vt,
        abulk: a,
        sqrt_phis,
        ..
    } = *bias;
    let vg = D::gate(bias.vg.x);
    let depth = sqrt_phis - p.sqrt_phi;
    let w = c(p.weff) - 2. * (vg * p.dwg + depth * p.dwb);
    let w = D::optional(w.lt(2e-8), w, || 2e-8 * (4e-8 - w) / (6e-8 - 2. * w));
    let weight = V::one() + vg.x * p.prwg;
    let mut t = depth * p.prwb + V::one() / weight;
    for grad in &mut t.partials {
        grad.g = -p.prwg / weight / weight;
    }
    let sum = t.x + (t.x * t.x + V::splat(0.01)).lane_sqrt();
    let rds = t.chain(sum, V::one() + t.x / (sum - t.x)) * (p.rds0 * V::splat(0.5)) + p.rdsmin;
    let field = (vg + vt + vt) / p.toxe;
    let base = bs * p.uc + p.ua;
    let mut scatter = field * (base + field * p.ub);
    for grad in &mut scatter.partials {
        grad.g = (base.x + V::splat(2.) * p.ub * field.x) / p.toxe;
    }
    let scatter = D::optional(!p.ud.eq(V::zero()), scatter, || {
        let inv = 1. / (vg + 2. * (vt.sq() + 0.0001).lane_sqrt());
        let t = inv * p.toxe;
        let mut offset = t * p.ud * t * vt * vt;
        for grad in &mut offset.partials {
            grad.g = -V::splat(2.) * offset.x * inv.x;
        }
        scatter + offset
    });
    let denom = D::optional(scatter.lt(-0.8), 1. + scatter, || {
        (0.6 + scatter) / (7. + 10. * scatter)
    });
    let u = p.u0 / denom.x;
    let mobility = denom.chain(u, -u / denom.x);
    let wvr = w * p.vsat * p.coxe * rds;
    let esat = 2. * c(p.vsat) / mobility;
    let esatl = esat.x * p.leff;
    let esatl = mobility.chain(esatl, -esatl / u);
    let v = vg + V::splat(2.) * p.vtm;
    let (lambda, sat) = saturation(p, vg, a, w, rds, wvr, esatl);
    let eff = smooth_vds(sat, ds, p.delta);
    let eff = D {
        x: eff.x.min(ds.x),
        ..eff
    };
    let excess = ds - eff;

    let (esatl, esat) = if V::any(V::zero().lt(p.lambda)) {
        let t = 1. + excess * (1. / (esat * p.litl));
        let boost = 1. + c(p.lambda) / (mobility * p.leff) * (1. - 2. / (t.sq() + 1.));
        let esatl = pick(
            V::zero().lt(p.lambda) & !boost.x.eq(V::one()),
            esatl * boost,
            esatl,
        );
        let esat = pick(V::zero().lt(p.lambda), esatl / p.leff, esat);
        (esatl, esat)
    } else {
        (esatl, esat)
    };
    let vasat =
        (esatl + sat + 2. * (wvr * vg) * (1. - 0.5 * a * sat / v)) / (2. / lambda - 1. + wvr * a);
    let tc = centroid(p, (vg + p.vtfbphi2) * (V::one() / (V::splat(2e8) * p.toxp)));
    let cox = c(V::splat(EPS_SI) * p.coxp) / (tc * p.coxp + EPS_SI);
    let cwl = cox * w / p.leff;
    let gche = mobility * cwl * (vg * (1. - 0.5 * eff * (a / v))) / (1. + eff / esatl);
    let idl = gche / (1. + gche * rds);

    Channel {
        eff,
        sat,
        esat,
        esatl,
        rds,
        vasat,
        idl,
        cwl: cwl.x,
    }
}

// Intrinsic drain and substrate currents in the forward orientation, per
// finger. The source-end velocity correction is applied after impact ionization.
#[inline(never)]
fn current<V: SimdF64, const P: usize>(p: &Params<V>, bias: &Bias<V, P>) -> [D<V, P>; 2] {
    let pick = D::<V, P>::select;
    let c = D::<V, P>::c;
    let zero = D::num(0.);
    let one = D::num(1.);
    let huge = D::num(MAX_EXP);
    let Bias {
        ds, bs, abulk: a, ..
    } = *bias;
    let vg = D::<V, P>::gate(bias.vg.x);
    let v = vg + V::splat(2.) * p.vtm;
    let Channel {
        eff,
        sat,
        esat,
        esatl,
        rds,
        vasat,
        idl,
        cwl,
    } = channel(p, bias);
    let excess = ds - eff;
    // Output resistance contributions (pocket, CLM, DIBL, DITS and SCBE).
    let fp = D::optional(V::zero().lt(p.fprout), one, || {
        1. / (1. + c(p.fprout * p.leff.lane_sqrt()) / v)
    });
    let pvag = D::optional(!p.pvag.eq(V::zero()), one, || {
        let t = c(p.pvag) / esatl * vg;
        pick(t.gt(-0.9), 1. + t, (0.8 + t) / (17. + 20. * t))
    });
    let clm = V::splat(MIN_EXP).lt(p.pclm) & excess.gt(1e-10);
    let cclm = pick(
        clm,
        fp * pvag * (1. + rds * idl) * (sat / esat + p.leff) / (p.pclm * p.litl),
        huge,
    );
    let va = vasat + pick(clm, cclm * excess, huge);
    let t = a * sat;
    let dibl = pick(
        V::splat(MIN_EXP).lt(p.theta_out),
        (v - v * t / (v + t)) / p.theta_out * (bs * p.pdiblb).inverse_body() * pvag,
        huge,
    );
    let dits = D::optional(V::splat(MIN_EXP).lt(p.pdits), huge, || {
        let t = ds * p.pditsd;
        (1. + (1. + c(p.pditsl * p.leff)) * pick(t.gt(34.), huge, t.lane_exp())) / p.pdits * fp
    });
    let onset = c(p.pscbe1 * p.litl);
    let scbe = D::optional(
        V::zero().lt(p.pscbe2) & !p.pscbe1.lt(V::zero()),
        huge,
        || {
            let active = (onset.x / V::splat(34.)).lt(excess.x);
            let factor = D::optional(active, huge, || {
                (onset / pick(active, excess, one)).lane_exp()
            });
            factor * p.leff / p.pscbe2
        },
    );
    let idsa =
        idl * (1. + excess / dibl) * (1. + excess / dits) * (1. + (va / vasat).lane_log() / cclm);
    let alpha = p.alpha0 + p.alpha1 * p.leff;
    let sub = D::optional(V::zero().lt(alpha) & V::zero().lt(p.beta0), zero, || {
        // Form the impact-ionization slope from the rounded current prefactor.
        // The bulk stamp subtracts this contribution from the junction slopes.
        let coeff = alpha / p.leff;
        let above = (p.beta0 / V::splat(34.)).lt(excess.x);
        let scale = coeff * V::splat(MIN_EXP);
        let drop = V::select(above, excess.x, V::one());
        let exponent = -p.beta0 / drop;
        let x = coeff * drop * exponent.lane_exp();
        let impact = excess.chain(
            V::select(above, x, scale * excess.x),
            V::select(above, x / drop * (V::one() - exponent), scale),
        );
        impact * (idsa * eff)
    });
    let id = idsa * (1. + excess / scbe) * eff;
    // The adapter treats C_ox W/L as fixed for this empirical correction.
    // The correction uses the effective-body partial of Vgsteff.
    let vg = bias.vg;
    let chain = |q: D<V, P>| {
        D::new(
            q.x,
            q.grad().g * vg.grad().g,
            q.grad().d + q.grad().g * vg.grad().d,
            (q.grad().b + q.grad().g * vg.grad().b) * bias.body_slope,
        )
    };
    let id = chain(id);
    let sub = chain(sub);
    let id = D::optional(V::zero().lt(p.vtl), id, || {
        let vtl = V::select(V::zero().lt(p.vtl), p.vtl, V::one());
        let speed = id * (c(V::one() / p.leff / cwl) / vg) / vtl;
        let reduction =
            1. / (((1. + (6. * speed.lane_log()).lane_exp()).lane_log()) / 6.).lane_exp();
        pick(speed.gt(0.), id * reduction, id)
    });
    [id * p.nf, sub * p.nf]
}

// The C-V model first differentiates at fixed effective gate drive and
// then applies the gate and centroid chain rules. Keep this order even in
// cutoff. The source column subtracts terms many orders larger than itself.
#[inline(never)]
fn cv_partition<V: SimdF64, const P: usize>(
    p: &Params<V>,
    vg: D<V, P>,
    a: D<V, P>,
    ds: V,
) -> [D<V, P>; 3] {
    let c = V::splat;
    let one = V::one();
    let half = c(0.5);
    let positive = V::zero().lt(p.k1ox);
    let denominator = V::select(
        positive,
        p.moin * p.vtm * p.k1ox * p.k1ox,
        c(0.25) * p.moin * p.vtm,
    );
    let phi = V::select(positive, p.k1ox * p.sqrt_phi, half * p.sqrt_phi);
    let sum = c(2.) * phi + vg.x;
    let delta = p.vtm * (one + sum * vg.x / denominator).lane_log();
    let t = vg.x - delta - c(0.001);
    let dt = one - c(2.) * p.vtm * (sum - phi) / (denominator + sum * vg.x);
    let root = (t * t + vg.x * c(0.004)).lane_sqrt();
    let drive = half * (t + root);
    let slope = half * (dt + (t * dt + c(0.002)) / root);

    let tox = c(2e8) * p.toxp;
    let field = (vg.x + p.vtfbphi2) / tox;
    let exponent = p.bdos * c(0.7);
    let power = (exponent * field.lane_log()).lane_exp();
    let centroid = p.ados * c(1.9e-9) / (one + power);
    let dt = -centroid * (exponent * power / (field * tox)) / (one + power);
    let cc = c(EPS_SI) / centroid;
    let frac = p.coxp / (p.coxp + cc);
    let cox = frac * cc;
    let ci = p.coxwl * cox / p.coxe;
    let dc = frac * frac * (-cc / centroid);
    let grad = (vg.chain(centroid, dt) * dc).grad();

    // VdseffCV with the reciprocal form on the saturation side.
    let sat = drive / a.x;
    let delta = c(0.02);
    let t = sat - ds - delta;
    let root = (t * t + c(0.08) * sat).lane_sqrt();
    let dg = slope / a.x;
    let db = -sat * a.grad().b / a.x;
    let fac = (t + delta + delta) / root;
    let dd = -t / root;
    let r = (delta + delta) / (root - t);
    let w = one - r;
    let u = sat * r / (root - t);
    let eff = D::<V, P>::select(
        t.lt(V::zero()),
        D::new(
            sat * w,
            dg * w + u * (fac * dg - dg),
            u * (dd + one),
            db * (w - u) + u * (fac * db),
        ),
        D::new(
            sat - half * (t + root),
            half * (dg - fac * dg),
            half * (one - dd),
            half * (db - fac * db),
        ),
    );
    let eff = D::select(
        ds.eq(V::zero()),
        D::new(V::zero(), V::zero(), eff.grad().d, V::zero()),
        eff,
    );

    // Partial derivatives with respect to drive, effective Vds, and AbulkCV.
    let charge = |x: V, ddrive: V, dv: V, da: V| {
        let q = x / cox;
        let gate = ci * (ddrive + dv * eff.grad().g);
        D::new(
            x,
            gate * vg.grad().g + q * grad.g,
            ci * dv * eff.grad().d + gate * vg.grad().d + q * grad.d,
            ci * (dv * eff.grad().b + da * a.grad().b) + gate * vg.grad().b + q * grad.b,
        )
    };
    let drop = a.x * eff.x;
    let den = c(12.) * (drive - half * drop + c(1e-20));
    let ratio = drop / den;
    let dv = a.x * (c(6.) * drop * (c(4.) * drive - drop) / (den * den) - half);
    let inv = charge(
        ci * (drive - drop * (half - ratio)),
        (one - c(12.) * ratio * ratio) * slope,
        dv,
        dv * eff.x / a.x,
    );
    let bulk_scale = one - a.x;
    let scale = c(12.) * bulk_scale * drop * drop / (den * den * a.x);
    let bulk = charge(
        ci * bulk_scale * (half * eff.x - drop * eff.x / den),
        scale * slope,
        -bulk_scale * dv / a.x,
        -(scale * drive / a.x + eff.x * (half - ratio)),
    );

    // 0/100, 40/60, and 50/50 source partitions.
    let source = D::optional(half.lt(p.xpart), -0.5 * inv, || {
        let den2 = (den + den) * (den + den);
        let tilt = -(c(0.25) - c(12.) * drop * (c(4.) * drive - drop) / den2);
        charge(
            -ci * (drive / c(2.) + drop / c(4.) - half * drop * drop / den),
            -(half + c(24.) * drop * drop / den2) * slope,
            tilt * a.x,
            tilt * eff.x,
        )
    });
    let source = D::optional(p.xpart.lt(half), source, || {
        let norm = den / c(12.);
        let k = half * ci / (norm * norm);
        let poly = drive * (c(2.) * drop * drop / c(3.) + drive * (drive - c(4.) * drop / c(3.)))
            - c(2.) * drop * drop * drop / c(15.);
        let x = -k * poly;
        let dx = -c(2.) * x / norm
            - k * (drive * (c(3.) * drive - c(8.) * drop / c(3.)) + c(2.) * drop * drop / c(3.));
        let dv =
            a.x * (x / norm + k * (c(4. / 3.) * drive * (drive - drop) + c(0.4) * drop * drop));
        let da = dv * eff.x / a.x;
        let gate = dx * slope + dv * eff.grad().g;
        D::new(
            x,
            gate * vg.grad().g + x / cox * grad.g,
            gate * vg.grad().d + dv * eff.grad().d + x / cox * grad.d,
            gate * vg.grad().b + dv * eff.grad().b + da * a.grad().b + x / cox * grad.b,
        )
    });
    [inv, bulk, source]
}

// Charge-thickness model. Compute the inversion and accumulation centroids
// separately. Qs is the Ward-Dutton partition in intrinsic orientation.
#[inline(never)]
fn charge<V: SimdF64, const P: usize>(p: &Params<V>, bias: &Bias<V, P>) -> [D<V, P>; 4] {
    let pick = D::<V, P>::select;
    let c = D::<V, P>::c;
    let Bias {
        ds,
        gs,
        bs,
        n,
        overdrive,
        abulk_cv: a,
        ..
    } = *bias;
    let bs = pick(bs.lt(0.), bs, c(p.phi) - (c(p.phi) - bs));
    let noff = n * p.noff;
    let offset = overdrive - p.voffcv;
    let thermal = noff.x * p.vtm;
    let arg = offset.x / thermal;
    let low = arg.lt(V::splat(-34.));
    let e = V::select(low, V::splat(MIN_EXP), arg.lane_exp());
    let x = thermal * (V::one() + e).lane_log();
    let slope = V::select(low, V::zero(), e / (V::one() + e));
    let grad = |v: V, dn: V| slope * (v - offset.x / noff.x * dn) + x / noff.x * dn;
    let normal = pick(
        V::splat(34.).lt(arg),
        offset,
        D::new(
            x,
            slope * gs.grad().g,
            grad(overdrive.grad().d, noff.grad().d),
            grad(overdrive.grad().b, noff.grad().b),
        ),
    );
    let vg = D::optional(!p.cvcharge.eq(V::zero()), normal, || {
        effective_gate(p, n, overdrive, p.mstarcv, p.voffcbncv)
    });
    let t = c(p.vfbzb) - gs + bs - 0.02;
    let root = (t.x * t.x + V::splat(0.08) * p.vfbzb.abs()).lane_sqrt();
    let flat_slope = V::splat(0.5) * (V::one() + t.x / root);
    let flat = D::new(
        p.vfbzb - V::splat(0.5) * (t.x + root),
        flat_slope * gs.grad().g,
        V::zero(),
        -flat_slope,
    );
    let tox = p.toxp * V::splat(1e8);
    let field = (gs - bs - p.vfbzb) / tox * p.acde;
    let raw = V::select(
        !field.gt(-34.),
        V::splat(MIN_EXP),
        V::select(!field.lt(34.), V::splat(MAX_EXP), field.x.lane_exp()),
    ) * p.ldeb;
    let slope_raw = V::select(field.gt(-34.) & field.lt(34.), p.acde * raw, V::zero());
    let link = p.toxp * V::splat(1e-3);
    let t = p.ldeb - raw - link;
    let root = (t * t + V::splat(4.) * link * p.ldeb).lane_sqrt();
    let half = V::splat(0.5);
    let acc = p.ldeb - half * (t + root);
    let slope = half * (V::one() + t / root);
    let cc = V::splat(EPS_SI) / acc;
    let frac = p.coxp / (p.coxp + cc);
    let cox = frac * cc;
    let ca = p.coxwl * cox / p.coxe;
    let grad = frac * frac * (-cc / acc);
    let dg = grad * ((slope_raw * (gs.grad().g / tox)) * slope);
    let db = grad * ((slope_raw * (-V::one() / tox)) * slope);
    let ac = ca * (flat.x - p.vfbzb);
    let qac = D::new(
        ac,
        ca * flat.grad().g + ac / cox * dg,
        V::zero(),
        ca * flat.grad().b + ac / cox * db,
    );
    let k = half * p.k1ox;
    let drop = gs - flat - bs - vg;
    let root = V::select(
        p.k1ox.eq(V::zero()),
        V::zero(),
        V::select(
            drop.lt(0.),
            k + drop.x / p.k1ox,
            (k * k + drop.x).lane_sqrt(),
        ),
    );
    let slope = V::select(
        p.k1ox.eq(V::zero()),
        V::zero(),
        V::select(drop.lt(0.), ca, ca * k / root),
    );
    let sub = ca * p.k1ox * (root - k);
    let qsub = D::new(
        sub,
        slope * (gs.grad().g - flat.grad().g - vg.grad().g) + sub / cox * dg,
        -slope * vg.grad().d,
        -slope * (flat.grad().b + V::one() + vg.grad().b) + sub / cox * db,
    );
    let [inv, bulk, source] = cv_partition(p, vg, a, ds.x);
    let gate_charge = inv.x + (qac.x + qsub.x - bulk.x);
    let bulk = D {
        x: bulk.x - (qac.x + qsub.x),
        ..bulk - qac - qsub
    };
    let gate = D {
        x: gate_charge,
        ..inv - bulk
    };
    let [gate, bulk, source] = [gate, bulk, source].map(|mut q| {
        for grad in &mut q.partials {
            grad.b = grad.b * bias.body_slope;
        }
        q
    });
    let drain = -(gate + bulk + source);
    [gate, drain, bulk, source].map(|q| pick(p.xpart.lt(V::zero()), D::num(0.), q))
}

// Both junctions stay on their physical terminals under channel reversal.
// The derivatives of the continued diode, depletion charge and overlap are
// local two-terminal slopes.
struct Pair<V> {
    i: V,
    g: V,
    q: V,
    c: V,
    qo: V,
    co: V,
}

// Component parameters are immutable for the life of a tile. Classify each
// physical junction once, including all lanes of a heterogeneous tile.
#[derive(Clone, Copy)]
enum Depletion {
    Power,
    SharedSidewall,
    Mixed,
}

struct JunctionPlan {
    tunneling: bool,
    depletion: Depletion,
}

impl JunctionPlan {
    fn new<V: SimdF64>(p: &Junction<V>) -> Self {
        let [bottom, side, edge] = &p.component;
        let tunneling = p.component.iter().any(|a| V::any(!a.reverse.eq(V::zero())));
        let half = V::splat(0.5);
        let power = |a: &Component<V>| !V::any(a.grading.eq(half) | a.grading.eq(V::one()));
        let depletion = if p.component.iter().all(power) {
            Depletion::Power
        } else if !V::any(!bottom.grading.eq(half))
            && power(side)
            && !V::any(!(side.phi.eq(edge.phi) & side.grading.eq(edge.grading)))
        {
            Depletion::SharedSidewall
        } else {
            Depletion::Mixed
        };
        Self {
            tunneling,
            depletion,
        }
    }
}

#[inline(always)]
fn reverse_depletion<V: SimdF64>(p: &Junction<V>, mode: Depletion, v: V) -> (V, V) {
    let zero = V::zero();
    let one = V::one();
    let (mut q, mut cap) = (zero, zero);
    if !V::any(v.lt(zero)) {
        return (q, cap);
    }
    let neg = v.min(zero);
    let arg = |a: &Component<V>| one - neg / a.phi;
    let (args, powers) = match mode {
        Depletion::Power => {
            // Expose the three independent reductions inside one call frame.
            // None of these lanes uses the square-root or MJ=1 law.
            let args = p.component.each_ref().map(arg);
            let logs = det_log_3(args);
            let powers = det_exp_3(from_fn(|i| -p.component[i].grading * logs[i]));
            (args, powers)
        }
        Depletion::SharedSidewall => {
            // BSIM defaults use a square root on the bottom and identical
            // potential and grading on the two sidewalls. Their areas differ.
            let [bottom, side, _] = &p.component;
            let x = arg(bottom);
            let y = arg(side);
            let t = (-side.grading * y.lane_log()).lane_exp();
            ([x, y, y], [one / x.lane_sqrt(), t, t])
        }
        Depletion::Mixed => {
            for a in &p.component {
                let arg = arg(a);
                let log_arg = arg.lane_log();
                let s = V::select(
                    a.grading.eq(V::splat(0.5)),
                    one / arg.lane_sqrt(),
                    (-a.grading * log_arg).lane_exp(),
                );
                // Unchecked MJ=1 uses the logarithmic limit. Keep even the
                // unselected division defined.
                let unit = a.grading.eq(one);
                let scale = a.phi * a.cap;
                let depletion = scale * (one - arg * s) / V::select(unit, one, one - a.grading);
                q = q + V::select(unit, -scale * log_arg, depletion);
                cap = cap + a.cap * s;
            }
            return (q, cap);
        }
    };
    // Keep the original bottom, sidewall, gate-edge accumulation order.
    for (i, a) in p.component.iter().enumerate() {
        q = q + a.phi * a.cap * (one - args[i] * powers[i]) / (one - a.grading);
        cap = cap + a.cap * powers[i];
    }
    (q, cap)
}

fn junction<V: SimdF64, const P: usize>(
    p: &Junction<V>,
    plan: &JunctionPlan,
    v: V,
    vg: V,
    nf: V,
    gmin: V,
) -> Pair<V> {
    let pick = V::select;
    let c = V::splat;
    let one = V::one();
    let zero = V::zero();
    let x = v / p.nvt;
    let e = x.lane_exp();
    let low = x.lt(c(-34.));
    let forward = p.vf.lt(v);
    let slope = p.ivf / p.nvt;
    let i = pick(
        low,
        p.isat * (c(MIN_EXP) - one),
        pick(
            forward,
            p.ivf - p.isat + slope * (v - p.vf),
            p.isat * (e - one),
        ),
    ) + gmin * v;
    let g = pick(low, zero, pick(forward, slope, p.isat * e / p.nvt)) + gmin;
    let (mut leakage, mut conductance) = (zero, zero);
    let c0 = p.c0;
    if plan.tunneling {
        for a in &p.component {
            let tunneling = !a.reverse.eq(zero);
            if !V::any(tunneling) {
                continue;
            }
            let near = (a.trap - v).lt(a.trap * c(1e-3));
            let inv = one / (a.trap - v);
            let t = pick(near, -v / a.nvt * c(1e3), -v / a.nvt * a.trap * inv);
            let dt = pick(
                near,
                one / a.nvt * c(1e3),
                a.trap / a.nvt * (inv + v * inv * inv),
            );
            let low = t.lt(c(-34.));
            let high = c(34.).lt(t);
            let ex = t.lane_exp();
            let val = pick(
                low,
                c(MIN_EXP),
                pick(high, c(MAX_EXP) * (one + t - c(34.)), ex),
            );
            let der = pick(low, zero, pick(high, c(MAX_EXP), ex));
            leakage = leakage + pick(tunneling, a.reverse * (val - one), zero);
            conductance = conductance + pick(tunneling, a.reverse * (der * dt), zero);
        }
    }
    let (q, cap) = reverse_depletion(p, plan.depletion, v);
    let cv = v * p.grad;
    let t = vg + c(0.02);
    let root = (t * t + c(0.08)).lane_sqrt();
    let d = c(0.5) * (t - root);
    let k = (one - c(4.) * d / p.kappa).lane_sqrt();
    let co = p.overlap + p.fringe - p.fringe * (one - one / k) * (c(0.5) - c(0.5) * t / root);
    let qo = (p.overlap + p.fringe) * vg - p.fringe * (d + c(0.5) * p.kappa * (k - one));
    Pair {
        i: i - leakage,
        g: if P == 0 { zero } else { g + conductance },
        q: pick(v.lt(zero), q, v * (c0 + c(0.5) * cv)),
        c: if P == 0 {
            zero
        } else {
            pick(v.lt(zero), cap, c0 + cv)
        },
        qo: qo * nf,
        co: if P == 0 { zero } else { co * nf },
    }
}

fn edge_leakage<V: SimdF64, const P: usize>(
    p: &Params<V>,
    j: &Junction<V>,
    gate: D<V, P>,
    ds: V,
    bs: V,
) -> D<V, P> {
    let enabled = V::zero().lt(j.a) & V::zero().lt(j.b);
    if !V::any(enabled) {
        return D::num(0.);
    }
    let new = !p.gidlmod.eq(V::zero());
    let ratio = V::select(new, j.r, V::one());
    // The implicit source slope sums nearly opposite gate and drain
    // slopes. Round the field and the cubic body factor as in b4ld.c.
    let scale = V::splat(3.) * p.toxe;
    let inverse = V::one() / scale;
    let field = D::new(
        (ds - gate.x * ratio - j.e) / scale,
        -ratio * inverse * gate.grad().g,
        inverse,
        V::zero(),
    );
    let v = D::bulk(bs) - D::drain(ds);
    let valid = enabled
        & field.gt(0.)
        & ((new & !j.c.lt(V::zero())) | (!new & V::zero().lt(j.c) & !v.gt(0.)));
    if !V::any(valid) {
        return D::num(0.);
    }
    let t = j.b / field.x;
    let regular = t.lt(V::splat(100.));
    let prefactor = j.a * p.weff_cj;
    let i = prefactor * field.x * V::select(regular & valid, -t, V::zero()).lane_exp();
    let floor = prefactor * V::splat(3.720075976e-44);
    let slope = V::select(
        new,
        i / field.x * (V::one() + t),
        i * (V::one() + t) / field.x,
    );
    let base = field.chain(
        V::select(regular, i, floor * field.x),
        V::select(regular, slope, floor),
    );
    let square = v.x * v.x;
    let cube = -v.x * square;
    let sum = j.c + cube;
    let old = v.chain(cube / sum, -V::splat(3.) * j.c * square / sum / sum);
    let factor = D::optional(new, old, || {
        let drop = (v.x - j.f).min(p.gidlclamp);
        let t = j.k / drop;
        let active = t.lt(V::splat(100.)) & !drop.eq(V::zero());
        let e = t.lane_exp();
        let factor = V::select(active, e, V::splat(2.688117142e43));
        D::new(
            factor,
            V::zero(),
            V::zero(),
            V::select(active, -e * t / drop, V::zero()),
        )
    });
    D::select(valid, base * factor * p.nf, D::num(0.))
}

fn fetlim<V: SimdF64>(v: V, old: V, threshold: V, init: V::Mask) -> V {
    let c = V::splat;
    let pick = V::select;
    let over = (old - threshold).abs();
    let high = c(2.) * over + c(2.);
    let low = over + c(1.);
    let on = threshold + c(3.5);
    let d = v - old;
    let down = !V::zero().lt(d);
    let strong = pick(
        down & v.lt(on),
        v.max(threshold + c(2.)),
        pick(low.lt(-d), old - low, pick(!d.lt(high), old + high, v)),
    );
    let weak = pick(down, v.max(threshold - c(0.5)), v.min(threshold + c(4.)));
    let off = pick(
        down,
        pick(high.lt(-d), old - high, v),
        pick(
            (threshold + c(0.5)).lt(v),
            threshold + c(0.5),
            pick(low.lt(d), old + low, v),
        ),
    );
    pick(
        init,
        threshold + c(0.1),
        pick(old.lt(threshold), off, pick(old.lt(on), weak, strong)),
    )
}

fn limvds<V: SimdF64>(v: V, old: V, init: V::Mask) -> V {
    let c = V::splat;
    let pick = V::select;
    let strong = pick(
        old.lt(v),
        v.min(c(3.) * old + c(2.)),
        pick(v.lt(c(3.5)), v.max(c(2.)), v),
    );
    let weak = pick(old.lt(v), v.min(c(4.)), v.max(c(-0.5)));
    pick(init, c(0.1), pick(old.lt(c(3.5)), weak, strong))
}

fn pnjlim<V: SimdF64>(v: V, old: V, crit: V, init: V::Mask) -> V {
    let c = V::splat;
    let pick = V::select;
    let vt = c(VT0);
    let floor = pick(V::zero().lt(old), -old - V::one(), c(2.) * old - V::one());
    let reverse = pick(v.lt(V::zero()), v.max(floor), v);
    let compress =
        crit.lt(v) & (vt + vt).lt((v - old).abs()) & (V::zero().lt(old) | V::zero().lt(v));
    let normal = if V::any(compress) {
        let delta = (v - old) / vt;
        let step = vt * (c(2.) + (V::one() + (delta.abs() - c(2.))).lane_log());
        let trial = pick(
            V::zero().lt(old),
            old + pick(delta.lt(V::zero()), -step, step),
            vt * (V::one() + v / vt).lane_log(),
        );
        let forward = pick(
            trial.abs().lt(c(f64::INFINITY)),
            trial.max(old.min(v)).min(old.max(v)),
            old,
        );
        pick(compress, forward, reverse)
    } else {
        reverse
    };
    let finite = |x: V| x.abs().lt(c(f64::INFINITY));
    pick(
        init,
        crit,
        pick(
            finite(v) & finite(old),
            normal,
            pick(finite(old), old, V::zero()),
        ),
    )
}

const DRAIN: usize = 4;
const SOURCE: usize = 5;
const BULK: usize = 6;
const SB: usize = 7;
const DB: usize = 8;
const GATE: usize = 1;
const N: usize = 9;
type Matrix<V> = [[V; N]; N];

/// OSDI state order is vbd, vbs, vgs, vds, vdbs, vdbd, vsbs, vges,
/// vgms, vses, vdes and von. A rejected Newton step leaves this input intact.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Input {
    pub(crate) v: [f64; N],
    pub(crate) prev: [f64; 12],
    pub(crate) gmin: f64,
    pub(crate) limit: bool,
    pub(crate) init: bool,
}

type SlotList = Vec<(u8, u8)>;

/// Precomputed structural nonzeros of `Tile::g` and `Tile::c` derived solely
/// from the immutable per-lane `(di, si, body)` collapse masks in `Params`.
struct JacobianPlan {
    g_slots: SlotList,
    c_slots: SlotList,
    g_clear: SlotList,
    c_clear: SlotList,
}

impl JacobianPlan {
    const G_PRE: [(usize, usize); 35] = [
        (0, 0),
        (0, DRAIN),
        (2, 2),
        (2, SOURCE),
        (3, 3),
        (3, BULK),
        (3, SB),
        (3, DB),
        (DRAIN, 0),
        (DRAIN, GATE),
        (DRAIN, DRAIN),
        (DRAIN, SOURCE),
        (DRAIN, BULK),
        (DRAIN, DB),
        (SOURCE, 2),
        (SOURCE, GATE),
        (SOURCE, DRAIN),
        (SOURCE, SOURCE),
        (SOURCE, BULK),
        (SOURCE, SB),
        (BULK, 3),
        (BULK, GATE),
        (BULK, DRAIN),
        (BULK, SOURCE),
        (BULK, BULK),
        (BULK, SB),
        (BULK, DB),
        (SB, 3),
        (SB, SOURCE),
        (SB, BULK),
        (SB, SB),
        (DB, 3),
        (DB, DRAIN),
        (DB, BULK),
        (DB, DB),
    ];

    const C_PRE: [(usize, usize); 22] = [
        (GATE, GATE),
        (GATE, DRAIN),
        (GATE, SOURCE),
        (GATE, BULK),
        (DRAIN, GATE),
        (DRAIN, DRAIN),
        (DRAIN, SOURCE),
        (DRAIN, BULK),
        (DRAIN, DB),
        (SOURCE, GATE),
        (SOURCE, DRAIN),
        (SOURCE, SOURCE),
        (SOURCE, BULK),
        (SOURCE, SB),
        (BULK, GATE),
        (BULK, DRAIN),
        (BULK, SOURCE),
        (BULK, BULK),
        (SB, SOURCE),
        (SB, SB),
        (DB, DRAIN),
        (DB, DB),
    ];

    fn build<V: SimdF64>(p: &Params<V>) -> Self {
        let zero = V::zero();
        let body = p.body.eq(V::one());
        let [js, jd] = &p.junction;
        let di = !jd.conductance.eq(zero);
        let si = !js.conductance.eq(zero);
        let modes = [
            (DRAIN, 0, V::any(di), V::any(!di)),
            (SOURCE, 2, V::any(si), V::any(!si)),
            (BULK, 3, V::any(body), V::any(!body)),
        ];
        let (g_slots, g_clear) = Self::analyze(&Self::G_PRE, &modes);
        let (c_slots, c_clear) = Self::analyze(&Self::C_PRE, &modes);
        Self {
            g_slots,
            c_slots,
            g_clear,
            c_clear,
        }
    }

    fn analyze(
        pre_entries: &[(usize, usize)],
        modes: &[(usize, usize, bool, bool); 3],
    ) -> (SlotList, SlotList) {
        let mut pre = [[false; N]; N];
        for &(r, c) in pre_entries {
            pre[r][c] = true;
        }
        let mut live = pre;
        let mut ever = pre;
        for &(private, pin, any_active, any_collapsed) in modes {
            if !any_collapsed {
                continue;
            }
            if !any_active {
                live[pin] = live[private];
                live[private] = [false; N];
                for j in 0..N {
                    ever[pin][j] |= live[pin][j];
                }
                for r in 0..N {
                    live[r][pin] = live[r][private];
                    live[r][private] = false;
                    ever[r][pin] |= live[r][pin];
                }
            } else {
                for j in 0..N {
                    live[pin][j] |= live[private][j];
                    ever[pin][j] |= live[pin][j];
                }
                for r in 0..N {
                    live[r][pin] |= live[r][private];
                    ever[r][pin] |= live[r][pin];
                }
            }
        }
        let mut slots = Vec::new();
        let mut clear = Vec::new();
        for r in 0..N {
            for c in 0..N {
                if live[r][c] {
                    slots.push((r as u8, c as u8));
                }
                if ever[r][c] && !pre[r][c] {
                    clear.push((r as u8, c as u8));
                }
            }
        }
        (slots, clear)
    }
}

#[repr(C, align(64))]
pub(crate) struct Tile<V: SimdF64 = Lane8> {
    params: Params<V>,
    pub(crate) v: [V; N],
    pub(crate) current: [V; N],
    pub(crate) charge: [V; N],
    pub(crate) next: [V; 12],
    pub(crate) limited: V::Mask,
    pub(crate) count: usize,
    junctions: [JunctionPlan; 2],
    jacobian: JacobianPlan,
    lr_dirty: bool,
    // Keep the full linearization out of the residual's working set.
    pub(crate) g: Matrix<V>,
    pub(crate) c: Matrix<V>,
    pub(crate) lr: [V; N],
    pub(crate) lq: [V; N],
}

impl Tile<Lane8> {
    /// Accumulate only live entries, retaining row-major order for aliased pins.
    pub(crate) fn scatter(
        &self,
        lanes: &[[usize; N]],
        f: &mut [f64],
        q: &mut [f64],
        jf: &mut [f64],
        jq: &mut [f64],
    ) -> bool {
        let n = f.len();
        let limited = Lane8::any(self.limited);
        let g_slots = self.g_slots();
        let c_slots = self.c_slots();
        for (i, rows) in lanes.iter().enumerate() {
            // With gate and intrinsic bulk tied, their large opposite
            // charges can bury the entire off-state channel charge. Stamp
            // the other plates against that common terminal, per instance,
            // before accumulating unrelated devices in the SIMD tile.
            let common = rows[GATE];
            let tied = common == rows[BULK];
            for (r, &row) in rows.iter().enumerate() {
                let mut current = self.current[r].lane(i);
                let mut charge = self.charge[r].lane(i);
                if limited {
                    current -= self.lr[r].lane(i);
                    charge -= self.lq[r].lane(i);
                }
                f[row] += current;
                if !(tied && row == common) {
                    q[row] += charge;
                    if tied {
                        q[common] -= charge;
                    }
                }
            }
            for &(r, c) in g_slots {
                let row = rows[r as usize];
                let col = rows[c as usize];
                jf[row * n + col] += self.g[r as usize][c as usize].lane(i);
            }
            if tied {
                for &(r, c) in c_slots {
                    let row = rows[r as usize];
                    if row != common {
                        let col = rows[c as usize];
                        let cap = self.c[r as usize][c as usize].lane(i);
                        jq[row * n + col] += cap;
                        jq[common * n + col] -= cap;
                    }
                }
            } else {
                for &(r, c) in c_slots {
                    let row = rows[r as usize];
                    let col = rows[c as usize];
                    jq[row * n + col] += self.c[r as usize][c as usize].lane(i);
                }
            }
        }
        limited
    }
}

impl<V: SimdF64> Tile<V> {
    /// Transpose once per group. Only the first count lanes may be scattered.
    pub(crate) fn new(cards: &[Params<f64>]) -> Self {
        assert!(!cards.is_empty() && cards.len() <= V::WIDTH);
        let params = Params::gather(|i| cards.get(i).unwrap_or(&cards[0]));
        let zero = [V::zero(); N];
        Self {
            junctions: params.junction.each_ref().map(JunctionPlan::new),
            jacobian: JacobianPlan::build(&params),
            lr_dirty: false,
            params,
            v: zero,
            current: zero,
            charge: zero,
            next: [V::zero(); 12],
            limited: V::one().lt(V::zero()),
            count: cards.len(),
            g: [zero; N],
            c: [zero; N],
            lr: zero,
            lq: zero,
        }
    }

    #[inline]
    pub(crate) fn g_slots(&self) -> &[(u8, u8)] {
        &self.jacobian.g_slots
    }

    #[inline]
    pub(crate) fn c_slots(&self) -> &[(u8, u8)] {
        &self.jacobian.c_slots
    }

    pub(crate) fn evaluate(&mut self, inputs: &[Input]) {
        self.eval_batch(inputs)
    }

    /// Evaluate I, Q, G, C and both limiter corrections for this tile.
    pub(crate) fn eval_batch(&mut self, inputs: &[Input]) {
        self.eval_inputs::<1>(inputs)
    }

    /// Gather unlimited voltages directly into the tile. Pad short batches
    /// with the first lane, just as in parameter and limiter input packing.
    pub(crate) fn eval_batch_unlim(&mut self, x: &[f64], lanes: &[[usize; N]], gmin: f64) {
        assert_eq!(self.count, lanes.len());
        self.v = from_fn(|r| V::pack(|i| x[lanes.get(i).unwrap_or(&lanes[0])[r]]));
        let zero = V::zero();
        let none = V::one().lt(zero);
        self.eval_packed::<1>([zero; 12], V::splat(gmin), none, none)
    }

    /// Update I, Q and trial limiter state. Leave the last G, C, lr and lq
    /// untouched. A subsequent linearization must use a full evaluation.
    pub(crate) fn eval_residual_batch(&mut self, inputs: &[Input]) {
        self.eval_inputs::<0>(inputs)
    }

    fn eval_inputs<const P: usize>(&mut self, inputs: &[Input]) {
        assert_eq!(self.count, inputs.len());
        let input = |i| inputs.get(i).unwrap_or(&inputs[0]);
        self.v = from_fn(|r| V::pack(|i| input(i).v[r]));
        let gmin = V::pack(|i| input(i).gmin);
        let limit = V::pack(|i| f64::from(input(i).limit)).eq(V::one());
        let (prev, init) = if V::any(limit) {
            (
                from_fn(|r| V::pack(|i| input(i).prev[r])),
                V::pack(|i| f64::from(input(i).init)).eq(V::one()) & limit,
            )
        } else {
            ([V::zero(); 12], limit)
        };
        self.eval_packed::<P>(prev, gmin, limit, init)
    }

    pub(crate) fn evaluate_packed(
        &mut self,
        prev: [V; 12],
        gmin: V,
        limit: V::Mask,
        init: V::Mask,
    ) {
        self.eval_packed::<1>(prev, gmin, limit, init)
    }

    fn eval_packed<const P: usize>(
        &mut self,
        prev: [V; 12],
        gmin: V,
        limit: V::Mask,
        init: V::Mask,
    ) {
        let p = &self.params;
        let pick = V::select;
        let zero = V::zero();
        let body = p.body.eq(V::one());
        let [js, jd] = &p.junction;
        let di = !jd.conductance.eq(zero);
        let si = !js.conductance.eq(zero);
        let v = self.v;
        let source = pick(si, v[SOURCE], v[2]);
        let rel = |x: V| p.sign * (x - source);
        let raw_ds = rel(pick(di, v[DRAIN], v[0]));
        let gate = rel(v[GATE]);
        let bulk = rel(pick(body, v[BULK], v[3]));
        let db = rel(pick(body, v[DB], v[3]));
        let sb = rel(pick(body, v[SB], v[3]));

        // The *previous* direction selects the MOS limiter. The new
        // direction selects the three PN junction drops to limit.
        let (gs, ds, bs, dbs, sbs, limited) = if V::any(limit | init) {
            let prev = prev.map(|v| pick(limit & !init, v, zero));
            let was_reverse = prev[3].lt(zero);
            let raw = pick(was_reverse, gate - raw_ds, gate);
            let old = pick(was_reverse, prev[2] - prev[3], prev[2]);
            let fet = pick(limit, fetlim(raw, old, prev[11], init), raw);
            let step = pick(was_reverse, fet - gate, fet - (gate - raw_ds));
            let drop = pick(limit, limvds(step, prev[3].abs(), init), step);
            let ds = pick(was_reverse, -drop, drop);
            let gs = pick(was_reverse, fet + ds, fet);
            let reverse = ds.lt(zero);
            let mut limited = init | !raw.eq(fet) | !step.eq(drop);
            let mut pn = |x: V, old: V, active: V::Mask| {
                let mask = limit & active;
                if !V::any(mask) {
                    return x;
                }
                let y = pick(mask, pnjlim(x, old, p.vcrit, init), x);
                limited = limited | !x.eq(y);
                y
            };
            let offset = pick(reverse, ds, zero);
            let bs = pn(
                pick(reverse, bulk - raw_ds, bulk),
                pick(reverse, prev[0], prev[1]),
                limit,
            ) + offset;
            let dbs = pick(
                body,
                pn(
                    pick(reverse, db - raw_ds, db),
                    pick(reverse, prev[5], prev[4]),
                    body,
                ) + offset,
                db,
            );
            let sbs = pick(
                body,
                pn(sb - offset, pick(reverse, prev[6] - prev[3], prev[6]), body) + offset,
                sb,
            );
            (gs, ds, bs, dbs, sbs, limited)
        } else {
            // Preserve the limiter's subtraction order even on an
            // unlimited tile. Replacing this by raw_ds can change a bit.
            let ds = gate - (gate - raw_ds);
            let reverse = ds.lt(zero);
            let offset = pick(reverse, ds, zero);
            let bs = pick(reverse, bulk - raw_ds, bulk) + offset;
            let dbs = pick(body, pick(reverse, db - raw_ds, db) + offset, db);
            let sbs = pick(body, (sb - offset) + offset, sb);
            (gate, ds, bs, dbs, sbs, limit)
        };
        let reverse = ds.lt(zero);
        let bd = bs - ds;
        let gd = gs - ds;
        let dbd = dbs - ds;
        let core = bias::<V, P>(
            p,
            pick(reverse, gd, gs),
            pick(reverse, -ds, ds),
            pick(reverse, bd, bs),
        );
        self.next = [
            bd,
            bs,
            gs,
            ds,
            dbs,
            dbd,
            sbs,
            gate,
            gate,
            rel(v[2]),
            rel(v[0]),
            core.threshold.x,
        ];
        self.limited = limited;
        let [id, sub] = current(p, &core);
        let q = charge(p, &core);
        let vsj = pick(body, sbs, bs);
        let vdj = pick(body, dbd, bd);
        let s = junction::<V, P>(js, &self.junctions[0], vsj, gs, p.nf, gmin);
        let d = junction::<V, P>(jd, &self.junctions[1], vdj, gd, p.nf, gmin);
        let need_gidl = V::zero().lt(jd.a) & V::zero().lt(jd.b);
        let need_gisl = V::zero().lt(js.a) & V::zero().lt(js.b);
        let (gidl, gisl) = if V::any(need_gidl | need_gisl) {
            let other_poly = poly_gate(p, D::<V, P>::gate(pick(reverse, gs, gd)));
            let gidl_gate = D::select(reverse, other_poly, core.gs);
            let gisl_gate = D::select(reverse, core.gs, other_poly);
            (
                edge_leakage::<V, P>(p, jd, gidl_gate, ds, bs),
                edge_leakage::<V, P>(p, js, gisl_gate, -ds, bd),
            )
        } else {
            (D::num(0.), D::num(0.))
        };
        let mut delta = [zero; N];
        if V::any(limited) {
            let correction = |x: V, node: usize| pick(limited, source + p.sign * x - v[node], zero);
            delta[GATE] = correction(gs, GATE);
            delta[DRAIN] = correction(ds, DRAIN);
            delta[0] = correction(pick(di, rel(v[0]), ds), 0);
            delta[2] = pick(si, correction(rel(v[2]), 2), zero);
            delta[BULK] = correction(bs, BULK);
            delta[SB] = correction(sbs, SB);
            delta[DB] = correction(dbs, DB);
            delta[3] = pick(body, zero, correction(bs, 3));
        }

        // Use the physical branch currents in both modes. Reconstructing I
        // from equivalent sources plus G*V would need the entire Jacobian
        // even in a residual probe, and rounds the sums differently.
        self.current = [zero; N];
        self.charge = [zero; N];
        let mi = p.mi;
        let mq = p.mq;
        let sign = p.sign;
        let rd = jd.conductance;
        let rs = js.conductance;
        let channel = pick(reverse, -id.x, id.x);
        let sub_d = pick(reverse, gidl.x, sub.x + gidl.x);
        let sub_s = pick(reverse, sub.x + gisl.x, gisl.x);
        let scale = sign * mi;
        // Use the same voltage differences as the limiter correction.
        let branch = |a: usize, b: usize, g: V| mi * g * ((v[a] - v[b]) + (delta[a] - delta[b]));
        let dp = branch(0, DRAIN, rd);
        let sp = branch(2, SOURCE, rs);
        let bp = branch(3, BULK, p.rbpb);
        let sb = branch(3, SB, p.rbsb);
        let db = branch(3, DB, p.rbdb);
        let ps = branch(BULK, SB, p.rbps);
        let pd = branch(BULK, DB, p.rbpd);
        self.current[0] = dp;
        self.current[2] = sp;
        self.current[3] = bp + sb + db;
        self.current[DRAIN] = scale * (channel + (sub_d - d.i)) - dp;
        self.current[SOURCE] = scale * (sub_s - channel - s.i) - sp;
        self.current[BULK] =
            -scale * pick(body, sub_d + sub_s, sub_d + sub_s - d.i - s.i) - bp + ps + pd;
        self.current[DB] = pick(body, scale * d.i - db - pd, zero);
        self.current[SB] = pick(body, scale * s.i - sb - ps, zero);
        let [gate_q, drain_q, bulk_q, _] = q;
        let qgb = p.cgbo * (gs - bs);
        let qg = gate_q.x + (d.qo + s.qo + qgb);
        let qb = bulk_q.x - qgb;
        let qend = drain_q.x - pick(reverse, s.qo, d.qo);
        let qother = -(qg + qb + qend);
        let scale = sign * mq;
        self.charge[GATE] = scale * qg;
        self.charge[DRAIN] = scale * (pick(reverse, qother, qend) - d.q);
        self.charge[SOURCE] = scale * (pick(reverse, qend, qother) - s.q);
        self.charge[BULK] = scale * pick(body, qb, qb + d.q + s.q);
        self.charge[DB] = pick(body, scale * d.q, zero);
        self.charge[SB] = pick(body, scale * s.q, zero);
        let nodes = [(DRAIN, 0, di), (SOURCE, 2, si), (BULK, 3, body)];
        for (private, pin, active) in nodes {
            for vector in [&mut self.current, &mut self.charge] {
                vector[pin] = pick(active, vector[pin], vector[private]);
                vector[private] = pick(active, vector[private], zero);
            }
        }
        if P == 0 {
            return;
        }

        // Clear only cells that can hold stale collapsed values and are not
        // unconditionally overwritten by conductances()/capacitances().
        for &(r, c) in &self.jacobian.g_clear {
            self.g[r as usize][c as usize] = zero;
        }
        for &(r, c) in &self.jacobian.c_clear {
            self.c[r as usize][c as usize] = zero;
        }
        if self.lr_dirty {
            self.lr = [zero; N];
            self.lq = [zero; N];
            self.lr_dirty = false;
        }
        conductances(
            &mut self.g,
            p,
            reverse,
            [id, sub, gidl, gisl].map(D::grad),
            &s,
            &d,
        );
        capacitances(&mut self.c, p, q.map(D::grad), reverse, &s, &d);

        for (private, pin, active) in nodes {
            if !V::any(!active) {
                continue;
            }
            let collapsed = !V::any(active);
            for matrix in [&mut self.g, &mut self.c] {
                if collapsed {
                    // Copy rows before columns so the diagonal moves twice.
                    matrix[pin] = matrix[private];
                    matrix[private] = [zero; N];
                    for row in matrix {
                        row[pin] = row[private];
                        row[private] = zero;
                    }
                    continue;
                }
                for j in 0..N {
                    matrix[pin][j] = pick(active, matrix[pin][j], matrix[private][j]);
                    matrix[private][j] = pick(active, matrix[private][j], zero);
                }
                for row in matrix {
                    row[pin] = pick(active, row[pin], row[private]);
                    row[private] = pick(active, row[private], zero);
                }
            }
        }
        if !V::any(limited) {
            return;
        }
        self.lr_dirty = true;
        for r in 0..N {
            for j in 0..N {
                self.lr[r] = self.lr[r] + self.g[r][j] * delta[j];
                self.lq[r] = self.lq[r] + self.c[r][j] * delta[j];
            }
        }
    }
}

// The substrate current changes ends on reversal. Junction and edge
// leakage slopes always belong to their physical drain or source.
fn conductances<V: SimdF64>(
    g: &mut Matrix<V>,
    p: &Params<V>,
    reverse: V::Mask,
    [id, sub, gidl, gisl]: [Partials<V>; 4],
    s: &Pair<V>,
    d: &Pair<V>,
) {
    let pick = V::select;
    let zero = V::zero();
    let body = p.body.eq(V::one());
    let mi = p.mi;
    let [js, jd] = &p.junction;
    let gm = pick(reverse, -id.g, id.g);
    let gmb = pick(reverse, -id.b, id.b);
    let forward_sum = pick(reverse, zero, gm + gmb);
    let reverse_sum = pick(reverse, -(gm + gmb), zero);
    let sub_sum = sub.g + sub.d + sub.b;
    let dd = pick(reverse, zero, sub.d);
    let ss = pick(reverse, sub.d, zero);
    let jd_g = pick(body, zero, d.g);
    let js_g = pick(body, zero, s.g);
    let rd = jd.conductance;
    let rs = js.conductance;
    g[DRAIN][DRAIN] = mi * (rd + id.d + d.g + reverse_sum + dd);
    g[DRAIN][GATE] = mi * (gm + pick(reverse, zero, sub.g));
    g[DRAIN][SOURCE] = -mi * (id.d + forward_sum + pick(reverse, zero, sub_sum));
    g[DRAIN][BULK] = -mi * (jd_g - gmb - pick(reverse, zero, sub.b));
    g[SOURCE][DRAIN] = -mi * (id.d + reverse_sum + pick(reverse, sub_sum, zero));
    g[SOURCE][GATE] = mi * (pick(reverse, sub.g, zero) - gm);
    g[SOURCE][SOURCE] = mi * (rs + id.d + s.g + forward_sum + ss);
    g[SOURCE][BULK] = -mi * (js_g + gmb - pick(reverse, sub.b, zero));
    g[BULK][DRAIN] = -mi * (jd_g - pick(reverse, sub.d + sub.g + sub.b, -sub.d));
    g[BULK][GATE] = -mi * sub.g;
    g[BULK][SOURCE] = -mi * (js_g - pick(reverse, -sub.d, sub.d + sub.g + sub.b));
    g[BULK][BULK] = mi * (jd_g + js_g - sub.b);
    for (row, other, leak) in [(DRAIN, SOURCE, gidl), (SOURCE, DRAIN, gisl)] {
        for (col, slope) in [
            (row, leak.d),
            (GATE, leak.g),
            (BULK, leak.b),
            (other, -(leak.g + leak.d + leak.b)),
        ] {
            g[row][col] = g[row][col] + mi * slope;
            g[BULK][col] = g[BULK][col] - mi * slope;
        }
    }
    for (pin, prime, access) in [(0, DRAIN, rd), (2, SOURCE, rs)] {
        g[pin][pin] = mi * access;
        g[pin][prime] = -mi * access;
        g[prime][pin] = -mi * access;
    }
    for (node, prime, slope, inner, outer) in [
        (DB, DRAIN, d.g, p.rbpd, p.rbdb),
        (SB, SOURCE, s.g, p.rbps, p.rbsb),
    ] {
        g[node][prime] = pick(body, -mi * slope, zero);
        g[prime][node] = g[node][prime];
        g[node][node] = pick(body, mi * (slope + inner + outer), zero);
        g[node][BULK] = -mi * inner;
        g[BULK][node] = -mi * inner;
        g[node][3] = -mi * outer;
        g[3][node] = -mi * outer;
    }
    g[BULK][3] = -mi * p.rbpb;
    g[3][BULK] = -mi * p.rbpb;
    g[BULK][BULK] = g[BULK][BULK] + mi * (p.rbpd + p.rbps + p.rbpb);
    g[3][3] = mi * (p.rbsb + p.rbdb + p.rbpb);
}

// The adapter retains the intrinsic source column, then reconstructs its
// bulk column after adding the physical overlaps and junction capacitances.
fn capacitances<V: SimdF64>(
    out: &mut Matrix<V>,
    p: &Params<V>,
    q: [Partials<V>; 4],
    rev: V::Mask,
    s: &Pair<V>,
    d: &Pair<V>,
) {
    let pick = V::select;
    let [g, dr, b, src] = q;
    let body = p.body.eq(V::one());
    let zero = V::zero();
    let gs0 = -(g.g + g.d + g.b);
    let ds0 = g.g + g.d + g.b + b.g + b.d + b.b + src.g + src.d + src.b;
    let bs0 = -(b.g + b.d + b.b);
    let sd0 = -(dr.d + g.d + b.d);
    let sg0 = -(dr.g + g.g + b.g);
    let ss0 = -(ds0 + gs0 + bs0);
    let db0 = -(dr.d + dr.g + ds0);
    let gg = g.g + d.co + s.co + p.cgbo;
    let gd = pick(rev, gs0, g.d) - d.co;
    let gs = pick(rev, g.d, gs0) - s.co;
    let dg = pick(rev, sg0, dr.g) - d.co;
    let sg = pick(rev, dr.g, sg0) - s.co;
    let bg = b.g - p.cgbo;
    let dd = pick(rev, d.c + d.co + ss0, dr.d + d.c + d.co);
    let ds = pick(rev, sd0, ds0);
    let sd = pick(rev, ds0, sd0);
    let ss = pick(rev, dr.d + s.c + s.co, s.c + s.co + ss0);
    let bd = pick(rev, bs0, b.d) - pick(body, zero, d.c);
    let bs = pick(rev, b.d, bs0) - pick(body, zero, s.c);
    let db = -(dg + dd + ds);
    let sb = -(sg + sd + ss);
    let db = pick(body, pick(rev, db + d.c, db0), db);
    let sb = pick(body, pick(rev, db0, sb + s.c), sb);
    let bb = pick(rev, -(bg + bd + bs), -(bd + bg + bs));
    for (r, terms) in [
        (GATE, [gg, gd, gs, -(gg + gd + gs)]),
        (DRAIN, [dg, dd, ds, db]),
        (SOURCE, [sg, sd, ss, sb]),
        (BULK, [bg, bd, bs, bb]),
    ] {
        for (j, a) in [GATE, DRAIN, SOURCE, BULK].into_iter().zip(terms) {
            out[r][j] = p.mq * a;
        }
    }
    for (r, j, cap) in [(DB, DRAIN, d.c), (SB, SOURCE, s.c)] {
        let v = pick(body, p.mq * cap, zero);
        out[r][j] = -v;
        out[j][r] = -v;
        out[r][r] = v;
    }
}

/// Four boundary equations and the five affine back-substitution rows.
/// The last column of each block is the RHS. Only lanes with valid pivots
/// can be scattered. Others must retain the full system.
pub(crate) struct Schur5<V: SimdF64> {
    pub(crate) boundary: [[V; 5]; 4],
    pub(crate) private: [[V; 5]; 5],
    pub(crate) valid: V::Mask,
}

impl<V: SimdF64> Tile<V> {
    /// Eliminate DB, SB, B', S', D' in order from G + alpha C. The first
    /// three pivots have sparse couplings. Normalize once and reuse each
    /// five-wide row for both the boundary block and solution recovery.
    pub(crate) fn schur5(&self, alpha: V, rhs: [V; N]) -> Schur5<V> {
        let a = |i: usize, j: usize| self.g[i][j] + alpha * self.c[i][j];
        let mut block: [[V; 5]; 5] = from_fn(|i| from_fn(|j| a(i + 4, j + 4)));
        let mut private: [[V; 5]; 5] = from_fn(|i| {
            [
                a(i + 4, 0),
                a(i + 4, 1),
                a(i + 4, 2),
                a(i + 4, 3),
                rhs[i + 4],
            ]
        });
        // Measure cancellation against the original private block in each
        // lane, including when a later pivot is small after elimination.
        let scale = block
            .iter()
            .flatten()
            .fold(V::zero(), |s, x| s.max(x.abs()));
        let floor =
            (scale * V::splat(crate::linear::rank_threshold(5))).max(V::splat(f64::MIN_POSITIVE));
        let mut valid = V::zero().eq(V::zero());
        for k in (0..5).rev() {
            let pivot = block[k][k];
            let ok = floor.lt(pivot.abs()) & pivot.abs().lt(V::splat(f64::INFINITY));
            valid = valid & ok;
            let pivot = V::select(ok, pivot, V::one());
            for v in &mut block[k][..k] {
                *v = *v / pivot;
            }
            private[k] = private[k].map(|v| v / pivot);
            for i in 0..k {
                let ratio = block[i][k];
                for j in 0..k {
                    block[i][j] = block[i][j] - ratio * block[k][j];
                }
                axpy(&mut private, i, k, ratio);
            }
        }
        for (i, row) in block.iter().enumerate().skip(1) {
            for (j, &coefficient) in row[..i].iter().enumerate() {
                axpy(&mut private, i, j, coefficient);
            }
        }
        let boundary = from_fn(|i| {
            let mut row = [a(i, 0), a(i, 1), a(i, 2), a(i, 3), rhs[i]];
            for (j, x) in private.iter().enumerate() {
                let ratio = a(i, 4 + j);
                for k in 0..5 {
                    row[k] = row[k] - ratio * x[k];
                }
            }
            row
        });
        Schur5 {
            boundary,
            private,
            valid,
        }
    }
}
fn axpy<V: SimdF64>(rows: &mut [[V; 5]; 5], i: usize, j: usize, factor: V) {
    for k in 0..5 {
        rows[i][k] = rows[i][k] - factor * rows[j][k];
    }
}

// Generated from prepare_bsim4_ecl.py::math_tables (80 decimal digits).
const EXP_TABLE: [[f64; 2]; 128] = [
    [1.0, 0.0],
    [1.0054299011128027, 9.447885451727066e-17],
    [1.0108892860517005, -1.507066976926039e-17],
    [1.016378314910953, -5.679155082825012e-17],
    [1.0218971486541166, 4.9997448722726326e-17],
    [1.0274459491187637, -4.823683599994895e-17],
    [1.0330248790212284, 7.357846871247418e-18],
    [1.0386341019613787, 5.773230223741951e-17],
    [1.0442737824274138, 8.189317638195515e-17],
    [1.0499440858006872, 5.326891139980878e-17],
    [1.0556451783605572, 1.6665881442326747e-18],
    [1.061377227289262, -1.128113245461828e-17],
    [1.0671404006768237, -7.402825309426177e-17],
    [1.0729348675259756, -3.578659767309563e-18],
    [1.0787607977571199, -6.170654745608695e-17],
    [1.0846183622133092, 2.919139999949279e-17],
    [1.0905077326652577, -2.7939114859515733e-17],
    [1.0964290818163769, -5.399285355184285e-17],
    [1.102382583307841, 4.776959425256223e-17],
    [1.1083684117236787, -7.927701432338473e-17],
    [1.1143867425958924, 9.341710609905046e-17],
    [1.1204377524096067, -5.534520675707472e-17],
    [1.1265216186082418, 4.585670326662351e-17],
    [1.1326385195987192, 2.8582430411116143e-17],
    [1.1387886347566916, 7.826573258636076e-17],
    [1.1449721444318042, 4.053626906769216e-17],
    [1.1511892299529827, 2.823784425951061e-17],
    [1.1574400736337511, -7.882802262487991e-17],
    [1.1637248587775775, 3.2904726646008416e-17],
    [1.1700437696832502, -1.5792094703347882e-18],
    [1.1763969916502812, 4.721368121170128e-17],
    [1.182784710984341, 1.3045277096919659e-17],
    [1.189207115002721, 3.3484623336251524e-17],
    [1.1956643920398273, 3.8611199774925664e-17],
    [1.202156731452703, 5.527550048505249e-17],
    [1.2086843236265816, -3.927184172445234e-17],
    [1.215247359980469, -6.346552106729483e-17],
    [1.2218460329727576, -8.684417614865944e-17],
    [1.22848053610687, -1.5456342819397733e-17],
    [1.2351510639369334, -8.70763476495455e-17],
    [1.241857812073484, 3.750854201303127e-17],
    [1.2486009771892048, -6.616854503526488e-17],
    [1.255380757024691, -5.346099009198751e-18],
    [1.2621973503942507, -2.443726321015018e-17],
    [1.2690509571917332, 2.1023049675215714e-18],
    [1.275941778396392, 7.771067937501065e-17],
    [1.2828700160787783, 1.3357510088834541e-17],
    [1.2898358734066657, 6.938291696959204e-17],
    [1.2968395546510096, 1.9572585293112036e-17],
    [1.3038812651919358, 6.632256961675804e-17],
    [1.3109612115247644, -5.478069123926778e-17],
    [1.318079601266064, -4.140839310392624e-17],
    [1.3252366431597413, -2.1571477251208752e-17],
    [1.3324325470831615, -3.8287766552120535e-17],
    [1.339667524053303, 6.663804589232195e-17],
    [1.3469417862329458, 2.3936187400285282e-17],
    [1.3542555469368927, 5.68648095791174e-17],
    [1.3616090206382248, 1.1264523354521684e-18],
    [1.3690024229745905, 7.007875046906994e-17],
    [1.3764359707545302, -5.0119214278381254e-17],
    [1.383909881963832, -4.8923067513522756e-17],
    [1.3914243757719262, -3.5260089953269434e-17],
    [1.3989796725383112, -6.872303720902018e-17],
    [1.4065759938190154, 5.001446664133532e-18],
    [std::f64::consts::SQRT_2, -6.835808657661922e-17],
    [1.4218926021691656, -1.1307344092910212e-17],
    [1.42961333839197, -8.416011634717156e-18],
    [1.4373759974489824, -2.9247977035436566e-17],
    [1.4451808069770467, -2.092304381843353e-17],
    [1.4530279958490526, -3.9778645875427124e-17],
    [1.460917794180647, -3.833464968654295e-17],
    [1.4688504333369818, 5.763611164480894e-17],
    [1.4768261459394993, -2.3591094770850053e-17],
    [1.4848451658727524, 7.260074661098575e-17],
    [1.4929077282912648, 9.50689710108796e-18],
    [1.5010140696264256, -4.272956133839906e-17],
    [1.5091644275934228, -6.735219232374683e-17],
    [1.5173590411982147, -2.8396044410430936e-17],
    [1.5255981507445384, -7.226635472101257e-17],
    [1.533881997840956, 5.786121003395918e-17],
    [1.5422108254079407, 5.1548301170786783e-17],
    [1.550584877685, -9.416257568878152e-18],
    [1.559004400237837, 2.4253985766689806e-17],
    [1.567469639965553, -6.604314051707707e-17],
    [1.5759808451078865, -6.432131775424189e-18],
    [1.5845382652524937, -1.2204007601863921e-17],
    [1.593142151342267, -6.336161863401293e-17],
    [1.6017927556826934, -3.7800879246373815e-17],
    [1.6104903319492543, 1.5341410053603723e-17],
    [1.6192351351948637, 1.2932855580427452e-17],
    [1.6280274218573478, -4.123367330661149e-17],
    [1.6368674497669644, 4.703083974463456e-17],
    [1.645755478153965, -6.152602891550265e-17],
    [1.6546917676561943, 5.827849326195279e-17],
    [1.6636765803267364, 3.540948262646183e-17],
    [1.6727101796415966, -3.2741571320938764e-17],
    [1.681792830507429, 4.875160526227062e-17],
    [1.6909247992693053, -5.718569790077838e-17],
    [1.7001063537185235, -4.719539664590972e-18],
    [1.709337763100463, -5.773451958805706e-17],
    [1.718619298122478, -1.0772487078934056e-17],
    [1.7279512309618377, -6.221808618533911e-17],
    [1.7373338352737062, 1.821405440362259e-17],
    [1.746767386199169, -6.155536546227639e-17],
    [1.7562521603732995, 1.685487290628973e-17],
    [1.7657884359332727, 5.3581249177694816e-17],
    [1.7753764925265212, 3.621615935336894e-17],
    [1.785016611318935, 8.588379527574144e-18],
    [1.7947090750031072, 1.01562190116415e-17],
    [1.804454167806624, -2.869134889187244e-17],
    [1.8142521755003989, -5.495118966122005e-17],
    [1.8241033854070534, -5.56965572431627e-17],
    [1.8340080864093424, 1.790126907604513e-17],
    [1.843966568958626, -3.2211766346200164e-17],
    [1.8539791250833855, 5.265370768556274e-17],
    [1.864046048397789, 3.5089866402403033e-17],
    [1.8741676341103, -3.266924100901318e-17],
    [1.8843441790323345, -4.3657593008079375e-17],
    [1.8945759815869656, 1.7963932659833022e-17],
    [1.9048633418176741, 3.4300925275214166e-17],
    [1.9152065613971474, -5.545065618639427e-17],
    [1.925605943636125, -5.149009745457733e-17],
    [1.9360617934922943, 5.336805878514151e-17],
    [1.9465744175792332, 3.498978661192973e-17],
    [1.9571441241754002, 4.5784915277060095e-17],
    [1.9677712232331759, -5.241934575393899e-17],
    [1.978456026387951, 2.0414278897578303e-17],
    [1.9891988469672663, 4.124842848606488e-18],
];
const LOG_TABLE: [[f64; 3]; 256] = [
    [1.453125, -0.37371640979358745, 3.364344013825529e-15],
    [1.44921875, -0.37102461812787624, 3.5739377400104385e-15],
    [1.4453125, -0.36832556115859916, -1.0849569622967912e-13],
    [1.44140625, -0.3656191995610243, 5.957709464929311e-14],
    [1.4375, -0.3629054936893681, -3.6708569716349383e-16],
    [1.43359375, -0.3601844035749764, -3.141012843579351e-14],
    [1.4296875, -0.35745588892177693, -2.6842260285856373e-14],
    [1.42578125, -0.35471990910286877, -6.025938639181278e-14],
    [1.421875, -0.35197642315711164, -6.654491643324795e-14],
    [1.41796875, -0.34922538978526063, -2.7672711265736626e-14],
    [1.4140625, -0.3464667673461008, -1.077574303757264e-13],
    [1.41015625, -0.34370051385326406, -5.438888329899065e-14],
    [1.40625, -0.34092658697068146, 8.82452633212564e-14],
    [1.40234375, -0.3381449440087181, 1.686950122813039e-15],
    [1.3984375, -0.3353555419212171, 7.925157831386559e-14],
    [1.39453125, -0.3325583373000427, -3.390686133672229e-14],
    [1.390625, -0.32975328637257917, 1.1118671389559323e-13],
    [1.38671875, -0.32694034499581903, -3.428840012666946e-14],
    [1.3828125, -0.32411946865431673, 1.0475750058776541e-13],
    [1.37890625, -0.3212906124538222, 8.788542769971545e-14],
    [1.375, -0.31845373111855224, 1.7625431312172662e-14],
    [1.37109375, -0.3156087789864159, 1.1259274624680829e-13],
    [1.3671875, -0.31275571000378477, -1.1211800740360982e-13],
    [1.36328125, -0.30989447772276435, -1.0033796982039214e-13],
    [1.359375, -0.30702503529482783, -8.403156304792425e-14],
    [1.35546875, -0.30414733546740536, 1.0863828679707913e-13],
    [1.3515625, -0.3012613305781997, 3.7923164802093147e-14],
    [1.34765625, -0.2983669725517757, -2.159269374197349e-14],
    [1.34375, -0.2954642128938758, 3.993416384387844e-14],
    [1.34375, -0.2954642128938758, 3.993416384387844e-14],
    [1.33984375, -0.29255300268641804, 4.0599978860151284e-14],
    [1.3359375, -0.28963329258294834, -9.43339818951269e-14],
    [1.33203125, -0.28670503280386583, -8.848109604006821e-14],
    [1.328125, -0.28376817313073843, 9.3834172236637e-14],
    [1.32421875, -0.2808226629008459, -4.188609137863701e-14],
    [1.3203125, -0.27786845100354185, 8.554360006566322e-14],
    [1.31640625, -0.27490548587275043, -4.8816703646769986e-14],
    [1.31640625, -0.27490548587275043, -4.8816703646769986e-14],
    [1.3125, -0.2719337154835557, -8.604306772808733e-14],
    [1.30859375, -0.26895308734560786, 1.0389630784002988e-13],
    [1.3046875, -0.2659635484972114, 7.343591369867797e-14],
    [1.30078125, -0.2629650455007777, -1.0364636459896663e-13],
    [1.296875, -0.25995752443691345, -1.2621729398885316e-14],
    [1.29296875, -0.2569409308975992, 9.874803015966392e-14],
    [1.29296875, -0.2569409308975992, 9.874803015966392e-14],
    [1.2890625, -0.25391520998095984, -3.600176732637335e-15],
    [1.28515625, -0.2508803062858078, -1.5973663463624904e-15],
    [1.28125, -0.2478361639045943, 1.3029797173308663e-14],
    [1.27734375, -0.24478272641772492, 3.399981108361833e-14],
    [1.2734375, -0.2417199368871934, 4.8230289429940886e-14],
    [1.2734375, -0.2417199368871934, 4.8230289429940886e-14],
    [1.26953125, -0.23864773785021498, 3.997050909530134e-14],
    [1.265625, -0.23556607131286, 9.30945949519689e-14],
    [1.26171875, -0.23247487874300532, -8.874507297974632e-14],
    [1.2578125, -0.22937410106487732, 3.149265065191484e-14],
    [1.2578125, -0.22937410106487732, 3.149265065191484e-14],
    [1.25390625, -0.22626367865041175, -4.1641267302872263e-14],
    [1.25, -0.22314355131425145, 4.169796584527195e-14],
    [1.24609375, -0.2200136583053336, 5.149667234141408e-14],
    [1.24609375, -0.2200136583053336, 5.149667234141408e-14],
    [1.2421875, -0.21687393830052315, -9.120937249914984e-14],
    [1.23828125, -0.21372432939779173, 7.359580186440514e-14],
    [1.234375, -0.21056476910735, 3.6507188831790577e-16],
    [1.23046875, -0.20739519434596332, -1.0726867577289733e-13],
    [1.23046875, -0.20739519434596332, -1.0726867577289733e-13],
    [1.2265625, -0.2042155414287663, 7.540916511956189e-14],
    [1.22265625, -0.20102574606062262, 3.188184937543774e-14],
    [1.21875, -0.19782574332998593, 6.604544877082384e-14],
    [1.21875, -0.19782574332998593, 6.604544877082384e-14],
    [1.21484375, -0.1946154676995775, -9.41653814571825e-14],
    [1.2109375, -0.19139485299956505, -6.440856150696892e-14],
    [1.20703125, -0.18816383241824042, 5.743078393200756e-14],
    [1.20703125, -0.18816383241824042, 5.743078393200756e-14],
    [1.203125, -0.18492233849406148, 4.9485167661250996e-14],
    [1.19921875, -0.18167030310769405, 5.937506333384701e-14],
    [1.19921875, -0.18167030310769405, 5.937506333384701e-14],
    [1.1953125, -0.17840765747291698, 9.86835038673495e-14],
    [1.19140625, -0.17513433212775453, -9.461516580665081e-14],
    [1.1875, -0.17185025692674571, 8.649239607212071e-14],
    [1.1875, -0.17185025692674571, 8.649239607212071e-14],
    [1.18359375, -0.16855536102980295, -3.714397754170472e-15],
    [1.1796875, -0.16524957289539088, 8.372091099235912e-14],
    [1.1796875, -0.16524957289539088, 8.372091099235912e-14],
    [1.17578125, -0.16193282026938505, 7.179390019295677e-14],
    [1.171875, -0.15860503017665906, 2.0472357800461955e-14],
    [1.171875, -0.15860503017665906, 2.0472357800461955e-14],
    [1.16796875, -0.15526612891108016, -4.3792508292406054e-14],
    [1.1640625, -0.15191604202573217, -1.0980754099855238e-13],
    [1.1640625, -0.15191604202573217, -1.0980754099855238e-13],
    [1.16015625, -0.1485546943231384, 1.24915489807516e-15],
    [1.15625, -0.14518200984457508, 7.718001336828099e-14],
    [1.15625, -0.14518200984457508, 7.718001336828099e-14],
    [1.15234375, -0.14179791186029433, 3.698459506697097e-14],
    [1.1484375, -0.13840232285906495, -5.4183331379008994e-14],
    [1.1484375, -0.13840232285906495, -5.4183331379008994e-14],
    [1.14453125, -0.13499516453748583, -1.8996158041578768e-14],
    [1.140625, -0.13157635778861732, -1.0195735223708473e-13],
    [1.140625, -0.13157635778861732, -1.0195735223708473e-13],
    [1.13671875, -0.12814582269197672, 4.668031403945796e-14],
    [1.1328125, -0.1247034785010328, 7.556920687451337e-14],
    [1.1328125, -0.1247034785010328, 7.556920687451337e-14],
    [1.12890625, -0.12124924363297396, 1.0427241278273008e-13],
    [1.125, -0.11778303565643, 4.654729747598445e-14],
    [1.125, -0.11778303565643, 4.654729747598445e-14],
    [1.12109375, -0.11430477128010352, 4.488953352238699e-14],
    [1.1171875, -0.11081436634026431, -2.5799991283069902e-14],
    [1.1171875, -0.11081436634026431, -2.5799991283069902e-14],
    [1.11328125, -0.10731173578915332, 6.526678802731071e-14],
    [1.11328125, -0.10731173578915332, 6.526678802731071e-14],
    [1.109375, -0.10379679368156758, -7.598636597194141e-14],
    [1.10546875, -0.10026945316371894, 4.378637617078398e-14],
    [1.10546875, -0.10026945316371894, 4.378637617078398e-14],
    [1.1015625, -0.09672962645845473, -9.638067658552277e-14],
    [1.1015625, -0.09672962645845473, -9.638067658552277e-14],
    [1.09765625, -0.0931772248541165, -6.678708517162898e-14],
    [1.09375, -0.08961215868976069, 7.355770219435029e-14],
    [1.09375, -0.08961215868976069, 7.355770219435029e-14],
    [1.08984375, -0.0860343373417436, -5.955922987625643e-14],
    [1.08984375, -0.0860343373417436, -5.955922987625643e-14],
    [1.0859375, -0.08244366921098845, -8.614512936087814e-14],
    [1.08203125, -0.07884006170775137, -2.465018906176612e-14],
    [1.08203125, -0.07884006170775137, -2.465018906176612e-14],
    [1.078125, -0.07522342123752424, -6.329065958724544e-14],
    [1.078125, -0.07522342123752424, -6.329065958724544e-14],
    [1.07421875, -0.07159365318693744, -7.137308225343178e-14],
    [1.0703125, -0.06795066190852594, 1.8195060030168815e-14],
    [1.0703125, -0.06795066190852594, 1.8195060030168815e-14],
    [1.06640625, -0.06429435070549516, 9.790518511990216e-14],
    [1.06640625, -0.06429435070549516, 9.790518511990216e-14],
    [1.0625, -0.06062462181648698, 5.213620639136504e-14],
    [1.0625, -0.06062462181648698, 5.213620639136504e-14],
    [1.05859375, -0.056941376400118315, -2.0109399435564958e-14],
    [1.05859375, -0.056941376400118315, -2.0109399435564958e-14],
    [1.0546875, -0.053244514518837605, 2.532168943117445e-14],
    [1.05078125, -0.04953393512232651, 4.9880309107981426e-14],
    [1.05078125, -0.04953393512232651, 4.9880309107981426e-14],
    [1.046875, -0.0458095360313564, 6.219834199475792e-14],
    [1.046875, -0.0458095360313564, 6.219834199475792e-14],
    [1.04296875, -0.04207121392073532, 4.826314000551128e-14],
    [1.04296875, -0.04207121392073532, 4.826314000551128e-14],
    [1.0390625, -0.03831886430202758, -1.0902154302203302e-13],
    [1.0390625, -0.03831886430202758, -1.0902154302203302e-13],
    [1.03515625, -0.034552381506728125, 6.839139742328777e-14],
    [1.03515625, -0.034552381506728125, 6.839139742328777e-14],
    [1.03125, -0.03077165866670839, -4.529814257790929e-14],
    [1.02734375, -0.026976587698300136, 9.806050516843177e-14],
    [1.02734375, -0.026976587698300136, 9.806050516843177e-14],
    [1.0234375, -0.023167059281604452, 7.007359704310036e-14],
    [1.0234375, -0.023167059281604452, 7.007359704310036e-14],
    [1.01953125, -0.019342962843211353, 8.041853850522586e-14],
    [1.01953125, -0.019342962843211353, 8.041853850522586e-14],
    [1.015625, -0.015504186535963527, -1.7274567499706107e-15],
    [1.015625, -0.015504186535963527, -1.7274567499706107e-15],
    [1.01171875, -0.011650617220084314, 1.0903974971735932e-13],
    [1.01171875, -0.011650617220084314, 1.0903974971735932e-13],
    [1.0078125, -0.0077821404420319595, -2.298941004620351e-14],
    [1.0078125, -0.0077821404420319595, -2.298941004620351e-14],
    [1.00390625, -0.0038986404156275967, -2.972634690092895e-14],
    [1.00390625, -0.0038986404156275967, -2.972634690092895e-14],
    [1.0, 0.0, 0.0],
    [1.0, 0.0, 0.0],
    [0.99609375, 0.0039138993211054185, 3.0910598346555043e-14],
    [0.9921875, 0.007843177460927109, 9.878410481031469e-14],
    [0.98828125, 0.011787955751970003, 7.223757580209288e-14],
    [0.984375, 0.01574835696806076, 7.840703382506278e-14],
    [0.98046875, 0.019724505347767263, 1.1326399700142234e-14],
    [0.9765625, 0.023716526617363343, -4.730054772033249e-14],
    [0.97265625, 0.027724548014930406, -7.554530328896727e-14],
    [0.96875, 0.03174869831468641, -1.0610652735224087e-13],
    [0.96484375, 0.03578910785154221, 4.3066973476878145e-14],
    [0.9609375, 0.039845908547249564, -4.9893776716773285e-14],
    [0.95703125, 0.04391923393473007, 1.0541743854342862e-13],
    [0.953125, 0.04800921918626955, 9.106054379130929e-14],
    [0.94921875, 0.05211600113898385, 3.0171021061886944e-14],
    [0.9453125, 0.05623971832278585, 9.023009281142904e-14],
    [0.94140625, 0.060380510988807146, 1.0033424888676119e-13],
    [0.9375, 0.0645385211375924, -2.1225608044809997e-14],
    [0.9375, 0.0645385211375924, -2.1225608044809997e-14],
    [0.93359375, 0.06871389254797577, 7.603386951772729e-14],
    [0.9296875, 0.07290677080800378, 8.399594274044337e-14],
    [0.92578125, 0.07711730334449385, -6.255850200176405e-14],
    [0.921875, 0.08134563945395712, -4.713370778300984e-15],
    [0.91796875, 0.0855919303353403, 6.322009333691484e-14],
    [0.9140625, 0.08985632912185793, 3.1218748807418837e-15],
    [0.9140625, 0.08985632912185793, 3.1218748807418837e-15],
    [0.91015625, 0.0941389909139616, -9.969653023079706e-14],
    [0.90625, 0.09844007281321865, 3.3871241029241416e-14],
    [0.90234375, 0.10275973395778237, -1.3438406228830954e-14],
    [0.8984375, 0.10709813555627079, 9.631011033519217e-14],
    [0.8984375, 0.10709813555627079, 9.631011033519217e-14],
    [0.89453125, 0.11145544092528326, 3.957125899799804e-14],
    [0.890625, 0.11583181552509814, 2.3568822182038756e-14],
    [0.88671875, 0.12022742699809896, 6.083738419972574e-14],
    [0.8828125, 0.12464244520720058, 7.601671269852866e-14],
    [0.8828125, 0.12464244520720058, 7.601671269852866e-14],
    [0.87890625, 0.1290770422751848, -4.2451216089619995e-14],
    [0.875, 0.13353139262449076, 3.1859736349078334e-14],
    [0.87109375, 0.1380056730195065, -6.278619479555556e-14],
    [0.87109375, 0.1380056730195065, -6.278619479555556e-14],
    [0.8671875, 0.14250006260726877, 1.4256439478199035e-14],
    [0.86328125, 0.14701474296180095, 8.710783796122478e-15],
    [0.859375, 0.151549898127314, -1.1307104809870373e-13],
    [0.859375, 0.151549898127314, -1.1307104809870373e-13],
    [0.85546875, 0.15610571466299916, 6.249274931606537e-14],
    [0.8515625, 0.16068238169054894, -7.547106028244807e-14],
    [0.84765625, 0.16528009093917717, -7.424679100316254e-14],
    [0.84765625, 0.16528009093917717, -7.424679100316254e-14],
    [0.84375, 0.16989903679541385, -1.6376276414097503e-14],
    [0.83984375, 0.17453941635199044, -9.076231556699796e-14],
    [0.83984375, 0.17453941635199044, -9.076231556699796e-14],
    [0.8359375, 0.17920142945763473, 7.626153677429339e-14],
    [0.83203125, 0.1838852787700489, 8.84637355812087e-14],
    [0.828125, 0.18859116980752333, 2.6693431578015818e-14],
    [0.828125, 0.18859116980752333, 2.6693431578015818e-14],
    [0.82421875, 0.1933193110035063, -1.0320443688698849e-14],
    [0.8203125, 0.19806991376208316, 1.0634128304268335e-14],
    [0.8203125, 0.19806991376208316, 1.0634128304268335e-14],
    [0.81640625, 0.20284319251481975, -6.827661787185498e-14],
    [0.8125, 0.20763936477828793, -4.3425422595242564e-14],
    [0.8125, 0.20763936477828793, -4.3425422595242564e-14],
    [0.80859375, 0.21245865121409224, 1.0115944196590467e-13],
    [0.8046875, 0.21730127569003344, -5.204008743405884e-14],
    [0.8046875, 0.21730127569003344, -5.204008743405884e-14],
    [0.80078125, 0.2221674653410446, 1.0970699320566433e-13],
    [0.796875, 0.22705745063535687, -1.078736749871691e-14],
    [0.796875, 0.22705745063535687, -1.078736749871691e-14],
    [0.79296875, 0.2319714654377094, 6.573097737831975e-14],
    [0.79296875, 0.2319714654377094, 6.573097737831975e-14],
    [0.7890625, 0.2369097470784709, -1.1318526912023687e-13],
    [0.78515625, 0.24187253642048745, -7.252318953240293e-16],
    [0.78515625, 0.24187253642048745, -7.252318953240293e-16],
    [0.78125, 0.2468600779316148, -8.899851356560444e-14],
    [0.78125, 0.2468600779316148, -8.899851356560444e-14],
    [0.77734375, 0.25187261975497677, 9.331234677945918e-14],
    [0.7734375, 0.25691041378513546, -1.0822171646799124e-13],
    [0.7734375, 0.25691041378513546, -1.0822171646799124e-13],
    [0.76953125, 0.26197371574153294, 4.102651071698446e-14],
    [0.76953125, 0.26197371574153294, 4.102651071698446e-14],
    [0.765625, 0.2670627852489815, 6.371947269815667e-14],
    [0.76171875, 0.2721778859158803, -6.465103064005256e-14],
    [0.76171875, 0.2721778859158803, -6.465103064005256e-14],
    [0.7578125, 0.27731928541629713, -6.279055732660844e-14],
    [0.7578125, 0.27731928541629713, -6.279055732660844e-14],
    [0.75390625, 0.28248725557477883, -1.0190482133505088e-13],
    [0.75, 0.28768207245184385, -6.292357389008195e-14],
    [0.75, 0.28768207245184385, -6.292357389008195e-14],
    [0.74609375, 0.29290401643288533, 4.727452940514406e-14],
    [0.74609375, 0.29290401643288533, 4.727452940514406e-14],
    [0.7421875, 0.29815337231912054, -4.4204083338755686e-14],
    [0.7421875, 0.29815337231912054, -4.4204083338755686e-14],
    [0.73828125, 0.3034304294199046, 1.548345993498083e-14],
    [0.73828125, 0.3034304294199046, 1.548345993498083e-14],
    [0.734375, 0.30873548164959175, 2.1522127491642888e-14],
    [0.734375, 0.30873548164959175, 2.1522127491642888e-14],
    [0.73046875, 0.3140688276250785, -1.0263280755261064e-13],
    [0.7265625, 0.3194307707663029, 5.834357420090924e-14],
];

#[cfg(test)]
mod tests {
    use super::*;

    // Copyright 2020 The SkyWater PDK Authors, Apache-2.0.
    // Numeric TT cards from sky130_fd_pr__{n,p}fet_01v8__tt.pm3.spice,
    // bins 62 and 71 at W=1.1 um and L=160 nm. Statistical offsets are zero.
    // Retain the binning coefficients so setup is part of every comparison.

    const SKY_N: &str = "
lmin=1.5e-07 lmax=1.8e-07 wmin=1e-06 wmax=1.26e-06 level=54 version=4.5 binunit=2 mobmod=0
capmod=2 igcmod=0 igbmod=0 geomod=0 diomod=1 rdsmod=0 rbodymod=1 rgatemod=0 permod=1 acnqsmod=0
trnqsmod=0 fnoimod=1 tnoimod=1 tempmod=0 toxe=4.148e-09 toxm=4.148e-09 dtox=0 epsrox=3.9
xj=1.5e-07 ngate=1e+23 ndep=1.7e+17 nsd=1e+20 rsh=1 rshg=0.1 wint=2.1859e-08 lint=1.1932e-08
vth0=0.03188143043 lvth0=5.379559551e-08 wvth0=5.328136997e-07 pvth0=-6.54306145e-14
k1=0.90707349 k2=-0.05039519017 lk2=-8.580291123e-09 wk2=-9.232858671e-08 pk2=1.043605365e-14
k3=2 k3b=0.54 w0=0 dvt0=0 dvt1=0.53 dvt2=-0.032 dvt0w=-3.58 dvt1w=1670600 dvt2w=0.068
dsub=0.45862506 minv=0 voffl=5.8197729e-09 lpe0=1.0325e-07 lpeb=-7.082e-08 vbm=-3 dvtp0=0
dvtp1=0 phin=0 cdsc=0 cdscb=0 cdscd=0.002052 cit=0 voff=-0.20753 nfactor=31.18353774
lnfactor=-3.852974707e-06 wnfactor=-3.501901831e-05 pnfactor=4.686303782e-12 eta0=0.00069413878
etab=-0.043998 u0=0.02879608017 lu0=-6.881424387e-11 wu0=-2.540180833e-09 pu0=8.369752616e-17
ua=-1.178876828e-09 lua=-4.297872073e-19 wua=2.5764227e-19 pua=5.227424441e-25
ub=1.121291289e-18 lub=2.249622141e-25 wub=1.151282322e-24 pub=-2.736174917e-31
uc=-4.773210041e-10 luc=7.042715317e-17 wuc=6.791025457e-16 puc=-8.565927871e-23 ud=0 up=0 lp=1
eu=1.67 vtl=0 xn=3 vsat=215198.7049 lvsat=-0.006714338574 wvsat=-0.04656449874
pvsat=8.166529149e-09 a0=1.5 ags=1.25 a1=0 a2=0.42385546 b0=0 b1=0 keta=0.7465502318
lketa=-9.416686003e-08 wketa=-9.08015609e-07 pketa=1.145334569e-13 dwg=0 dwb=0 pclm=0.1824279268
wpclm=-5.046101855e-08 pdiblc1=0.35697215 pdiblc2=0.0084061121 pdiblcb=-0.10329577
drout=0.50332666 pscbe1=791419880 pscbe2=1e-12 pvag=0 delta=0.01 fprout=0 pdits=0 pditsl=0
pditsd=0 lambda=0 lc=5e-09 rdsw=65.968 rsw=0 rdw=0 rdswmin=0 rdwmin=0 rswmin=0 prwb=0
prwg=0.021507 wr=1 alpha0=1.907954345e-07 lalpha0=-2.028209293e-14 walpha0=-1.955725927e-13
palpha0=2.466874455e-20 alpha1=0.85 beta0=9.447267864 lbeta0=5.553430207e-07
wbeta0=5.354963848e-06 pbeta0=-6.754537199e-13 agidl=0 bgidl=2300000000 cgidl=0.5 egidl=0.8
toxref=4.148e-09 dlcig=0 aigbacc=1 bigbacc=0 cigbacc=0 nigbacc=0 aigbinv=0.35 bigbinv=0.03
cigbinv=0.006 eigbinv=1.1 nigbinv=0 aigc=0.43 bigc=0.054 cigc=0.075 aigsd=0.43 bigsd=0.054
cigsd=0.075 nigc=0 poxedge=1 pigcd=1 ntox=1 vfbsdoff=0 dlc=9.87908e-09 dwc=0 xpart=0
cgso=2.449068e-10 cgdo=2.449068e-10 cgbo=1e-13 cgdl=0 cgsl=0 clc=1e-07 cle=0.6 cf=1.4067e-12
ckappas=0.6 vfbcv=-1 acde=0.4 moin=6.9 noff=3.4037 voffcv=-0.17287 xrcrg1=12 xrcrg2=1 rbpb=50
rbpd=50 rbps=50 rbdb=50 rbsb=50 gbmin=1e-12 ef=0.84 noia=2.5e+42 noib=0 noic=0 em=41000000
ntnoi=1 lintnoi=-1e-07 af=1 kf=0 tnoia=15000000 tnoib=9900000 rnoia=0.94 rnoib=0.26 xl=0 xw=0
dmcg=0 dmdg=0 dmcgt=0 xgw=0 xgl=0 ngcon=1 jss=0.00275 jsws=6e-10 ijthsfwd=0.1 ijthsrev=0.1
bvs=11.7 xjbvs=1 pbs=0.729 cjs=0.001339749237 mjs=0.44 pbsws=0.2 cjsws=3.67354204e-11
mjsws=0.0009 pbswgs=0.95578 cjswgs=2.38232788e-10 mjswgs=0.8 tnom=30 kt1=0.1618855327
lkt1=-4.829069745e-08 wkt1=-4.656490302e-07 pkt1=5.873510608e-14 kt2=-0.028878939
at=-342125.7857 lat=0.04829069745 wat=0.4656490302 pat=-5.873510608e-08 ute=-1.3190432
ua1=-2.3847336e-11 ub1=7.0775317e-19 uc1=1.4718625e-10 kt1l=0 prt=0 tvoff=0 njs=1.2928
tpb=0.0012287 tcj=0.000792 tpbsw=0 tcjsw=1e-05 tpbswg=0 tcjswg=0 xtis=2 tvfbsdoff=0 ll=0 wl=0
lln=1 wln=1 lw=0 ww=0 lwn=1 wwn=1 lwl=0 wwl=0 llc=0 wlc=0 lwc=0 wwc=0 lwlc=0 wwlc=0
saref=1.04e-06 sbref=1.04e-06 kvth0=9.8e-09 lkvth0=0 wkvth0=2e-07 pkvth0=0 llodvth=0 wlodvth=1
wlod=0 stk2=0 lodk2=1 lodeta0=1 ku0=-2.7e-08 lku0=0 wku0=0 pku0=0 tku0=0 llodku0=0 wlodku0=1
kvsat=0.2 steta0=0
";
    const SKY_P: &str = "
lmin=1.5e-07 lmax=1.8e-07 wmin=1e-06 wmax=1.26e-06 level=54 tnom=30 version=4.5 toxm=4.23e-09
xj=1.5e-07 lln=1 lwn=1 wln=1 wwn=1 lint=-1.3994e-08 ll=0 lw=0 lwl=0 wint=7.3039e-09 wl=0 ww=0
wwl=0 xl=0 xw=0 mobmod=0 binunit=2 dwg=-5.722e-09 dwb=-1.7864e-08 igcmod=0 igbmod=0 rgatemod=0
rbodymod=1 trnqsmod=0 acnqsmod=0 fnoimod=1 tnoimod=1 permod=1 geomod=0 rdsmod=0 tempmod=0
lintnoi=-2e-07 vfbsdoff=0 lambda=0 vtl=0 lc=5e-09 xn=3 rnoia=0.69 rnoib=0.34 tnoia=25000000
tnoib=0 epsrox=3.9 toxe=4.23e-09 dtox=0 ndep=1.7e+17 nsd=1e+20 rshg=0.1 rsh=1
vth0=-0.795606604232184 lvth0=-4.12748849389571e-08 wvth0=1.28815823322332e-08
pvth0=-2.67921454611697e-15 k1=4.11830102617436 lk1=-6.21811038460751e-07
wk1=-5.10199991329752e-06 pk1=1.06115475796693e-12 k2=-1.38668350242437 lk2=2.41632865262361e-07
wk2=1.98275275498596e-06 pk2=-4.1238878000402e-13 k3=-15.845 dvt0=4.4955 dvt1=0.294 dvt2=0.015
dvt0w=-4.9772 dvt1w=1147200 dvt2w=-0.00896 w0=0 k3b=2 phin=0 lpe0=0 lpeb=0 vbm=-3 dvtp0=0
dvtp1=0 vsat=-463072.955473881 lvsat=0.117522778187102 wvsat=0.828804087634571
pvsat=-1.72381304578939e-07 ua=-5.09677744853903e-09 lua=5.65915848821138e-16
wua=3.95559789295204e-15 pua=-8.22716894559309e-22 ub=3.63535079134925e-18
lub=-3.02391193148348e-25 wub=-2.74262889573271e-24 pub=5.70433898765656e-31
uc=2.22165827457476e-12 luc=-4.14419996966135e-19 wuc=-1.98048923694266e-18
puc=4.11917995413231e-25 rdsw=547.88 prwb=-0.32348 prwg=0.1376 wr=1 u0=-0.00491157762202928
lu0=1.63658428161063e-09 wu0=1.01963324847634e-08 pu0=-2.12071480084097e-15 a0=-2.08228480125189
la0=6.59173207242779e-07 wa0=5.23376113842361e-06 pa0=-1.08855951165845e-12
keta=0.761151985656444 lketa=-1.52669256858625e-07 wketa=-5.62536765411136e-07
pketa=1.17000896764331e-13 a1=0 a2=2.40751338627852 la2=-3.57890524904377e-07
wa2=-3.52379661186828e-06 pa2=7.32907409709259e-13 ags=1.25 b0=0 b1=1.46100643697067e-23
lb1=-2.60041613703535e-30 eu=1.67 rdswmin=0 rdw=0 rdwmin=0 rsw=0 rswmin=0
voff=-0.792461582861876 lvoff=8.86704846952355e-08 wvoff=5.35435571187402e-07
pvoff=-1.11364173580126e-13 nfactor=4.79901743330167 lnfactor=-5.1611128875755e-07
wnfactor=-4.88741235405034e-06 pnfactor=1.01652312069422e-12 up=0 ud=0 lp=1 tvfbsdoff=0 tvoff=0
cit=1e-05 cdsc=0.00013 cdscb=0.00078 cdscd=0 eta0=3.17607718361169 leta0=-6.16623627938668e-07
weta0=-3.68688528515757e-06 peta0=7.66827896689352e-13 etab=0.199797492392715
letab=-4.81184931026082e-08 wetab=-4.12450260063194e-07 petab=8.57847046900236e-14
dsub=0.467176730191369 ldsub=-4.11170271267622e-08 wdsub=-1.76100751651244e-07
pdsub=3.66268431344385e-14 voffl=0 minv=0 pclm=-2.99898054296121 lpclm=7.53132770381538e-07
wpclm=4.55215461206512e-06 ppclm=-9.46793533454201e-13 pdiblc1=-2.54577407474361
lpdiblc1=5.61155060948375e-07 wpdiblc1=3.43465214164761e-06 ppdiblc1=-7.14366429637004e-13
pdiblc2=-0.0496171610450667 lpdiblc2=1.08012415816681e-08 wpdiblc2=6.21929459819132e-08
ppdiblc2=-1.29353864488862e-14 pdiblcb=3.79591210725848 lpdiblcb=-8.05103267364477e-07
wpdiblcb=-4.25269383350002e-06 ppdiblcb=8.84509285042002e-13 drout=1 pscbe1=800000000
pscbe2=1.50686260347976e-08 lpscbe2=-1.18143172698268e-15 wpscbe2=-5.52596359163528e-15
ppscbe2=1.14933411549704e-21 pvag=0 delta=0.01 alpha0=1e-10 alpha1=1e-10 beta0=-1.5848823221769
lbeta0=2.15834422636934e-06 wbeta0=1.92355824372214e-05 pbeta0=-4.00077031995282e-12 fprout=0
pdits=0 pditsl=0 pditsd=0 agidl=9.98778569869926e-09 lagidl=-2.05654077190107e-15
wagidl=-1.4536654515994e-14 pagidl=3.02344969947256e-21 bgidl=1020475725.30667
lbgidl=-3.64443339588342 cgidl=300 egidl=0.1 aigbacc=0.43 bigbacc=0.054 cigbacc=0.075 nigbacc=1
aigbinv=0.35 bigbinv=0.03 cigbinv=0.006 eigbinv=1.1 nigbinv=3 aigc=0.43 bigc=0.054 cigc=0.075
nigc=1 aigsd=0.43 bigsd=0.054 cigsd=0.075 dlcig=0 poxedge=1 pigcd=1 ntox=1 toxref=4.23e-09
kt1=-0.212807338666664 lkt1=-8.84516102853977e-08 kt2=-0.12 at=-563008.159389326
lat=0.129400183327067 wat=0.835426621125335 pat=-1.73758712074616e-07 ute=-0.238289841333334
lute=4.60274143923742e-09 ua1=-1.73814038436491e-09 lua1=3.92814536263289e-16
wua1=2.11173939929144e-15 pua1=-4.39216454179828e-22 ub1=8.54839297333334e-19
lub1=-8.64895837737652e-26 uc1=2.28016756041765e-12 luc1=-2.7845798675616e-19
wuc1=-4.23580031211806e-17 puc1=8.80995635316812e-24 kt1l=0 prt=0 xrcrg1=12 xrcrg2=1 rbpb=50
rbpd=50 rbps=50 rbdb=50 rbsb=50 gbmin=1e-12 noia=1.5e+42 noib=0 noic=0 em=41000000 af=1 ef=1
kf=0 ntnoi=1 dmcg=0 dmcgt=0 dmdg=0 xgw=0 xgl=0 ngcon=1 diomod=1 njs=1.3632 jss=2.1483e-05
jsws=8.04e-10 xtis=5.2 bvs=12.69 xjbvs=1 ijthsrev=0.1 ijthsfwd=0.1 tpb=0.0020386 tpbsw=0.001246
tpbswg=0 tcj=0.0012407 tcjsw=0.00037357 tcjswg=2e-12 cgdo=5.248925e-11 cgso=5.248925e-11 cgbo=0
capmod=2 xpart=0 cgsl=9.54827175e-12 cgdl=9.54827175e-12 cf=1.2e-11 clc=1e-07 cle=0.6 dlc=-3e-09
dwc=0 vfbcv=-0.14469 acde=0.8 moin=18.13 noff=3.9 voffcv=-0.10701 ngate=1e+23 lwc=0 llc=0 lwlc=0
wlc=0 wwc=0 wwlc=0 ckappas=0.6 cjs=0.0007380194454 mjs=0.34629 pbs=0.6587 cjsws=9.888892e-11
mjsws=0.29781 pbsws=0.7418 cjswgs=2.39155046e-10 mjswgs=0.9274 pbswgs=1.4338 saref=1.04e-06
sbref=1.04e-06 wlod=0 kvth0=0 lkvth0=0 wkvth0=0 pkvth0=0 llodvth=0 wlodvth=1 stk2=0 lodk2=1
lodeta0=1 ku0=0 lku0=0 wku0=0 pku0=0 llodku0=0 wlodku0=1 kvsat=0 steta0=0 tku0=0
";

    type Values = Vec<(String, f64)>;
    fn parse(s: &str) -> Values {
        s.split_whitespace()
            .map(|field| {
                let (key, value) = field.split_once('=').unwrap();
                (key.to_owned(), value.parse().unwrap())
            })
            .collect()
    }

    #[derive(Clone)]
    struct Case {
        model: Values,
        osdi_only: Values,
        instance: Values,
        temp: f64,
        input: Input,
    }
    impl Case {
        fn params(&self) -> Params<f64> {
            qualify_bsim4_soa(&self.model, &self.instance, self.temp, None).unwrap()
        }
        fn scalar(&self) -> Tile<Lane1> {
            let mut tile = Tile::new(&[self.params()]);
            tile.evaluate(&[self.input]);
            tile
        }
        fn request(&self, flags: u32) -> String {
            use std::fmt::Write;
            let mut req = String::new();
            let x = &self.input;
            writeln!(
                req,
                "{} {} {} {}",
                self.model.len() + self.osdi_only.len() + self.instance.len(),
                flags,
                self.temp + 273.15,
                x.gmin
            )
            .unwrap();
            for (scope, list) in [(0, &self.model), (0, &self.osdi_only), (1, &self.instance)] {
                for (k, v) in list {
                    // Send both setters, in order, to the descriptor's one M slot.
                    let k = if k == "$mfactor" { "m" } else { k };
                    writeln!(req, "{scope} {k} {v}").unwrap();
                }
            }
            for v in x.v.into_iter().chain(x.prev) {
                writeln!(req, "{v}").unwrap();
            }
            req
        }
    }

    // Intrinsic Vgs, Vds, Vbs after polarity normalization.
    const BIASES: [[f64; 3]; 8] = [
        [-0.25, 1.3, -0.12],
        [0.35, 0.7, -0.08],
        [1.35, 0.05, 0.],
        [1.1, 1.4, -0.1],
        [1.8, 1.75, -0.3],
        [1.5, 0.7, -0.6],
        [0.85, -0.6, -0.75],
        [0.2, -0.35, -0.42],
    ];
    fn base_case(sign: f64, body: bool, index: usize) -> Case {
        let mut instance = parse("w=1.1e-6 l=1.6e-7 ad=2.3e-13 as=2.1e-13 pd=2.6e-6 ps=2.5e-6");
        let [gs, ds, bs] = BIASES[index];
        let mut v = [ds, gs, 0., bs, ds, 0., bs, bs - 0.007, bs + 0.009];
        if body {
            instance.extend(parse("nrd=2.25 nrs=1.75"));
            v[0] += 0.003;
            v[2] -= 0.002;
            v[3] += 0.012;
        }
        let input = Input {
            v: v.map(|x| sign * x),
            prev: [0.; 12],
            limit: false,
            init: false,
            gmin: 1e-12,
        };
        Case {
            model: Vec::new(),
            osdi_only: Vec::new(),
            instance,
            temp: 27.,
            input,
        }
    }

    fn sky(sign: f64, body: bool, index: usize) -> Case {
        let mut model = parse(if sign > 0. { SKY_N } else { SKY_P });
        model.push(("type".into(), sign));
        if !body {
            model.extend(parse("rbodymod=0 tnoimod=0"));
        }
        Case {
            model,
            ..base_case(sign, body, index)
        }
    }

    fn sweep() -> Vec<Case> {
        let mut cases = Vec::new();
        for index in 0..BIASES.len() {
            for sign in [1., -1.] {
                for body in [false, true] {
                    cases.push(sky(sign, body, index));
                }
            }
        }
        cases
    }
    fn values<V: SimdF64>(t: &Tile<V>, i: usize) -> Vec<f64> {
        let mut v: Vec<_> = t
            .current
            .iter()
            .chain(&t.charge)
            .chain(t.g.iter().flatten())
            .chain(t.c.iter().flatten())
            .chain(&t.lr)
            .chain(&t.lq)
            .chain(&t.next)
            .map(|x| x.lane(i))
            .collect();
        v.push(V::select(t.limited, V::one(), V::zero()).lane(i));
        v
    }

    fn extended() -> Vec<Case> {
        let mut cases = Vec::new();
        for sign in [1., -1.] {
            for body in [false, true] {
                // High and low temperature, limiting, LOD, velocity and C-V options.
                for index in 0..BIASES.len() {
                    let mut c = sky(sign, body, index);
                    c.temp = if index % 2 == 0 { -40. } else { 105. };
                    c.input.gmin = 3e-12;
                    if index == 0 {
                        c.input.init = true;
                        c.input.limit = true;
                    }
                    if index == 1 {
                        c.input.limit = true;
                        c.input.prev[11] = 0.58;
                        c.input.v[1] = 7. * sign;
                    }
                    if index == 2 {
                        c.input.limit = true;
                        c.input.prev[11] = 0.58;
                        c.input.v[1] = 10. * sign;
                        c.input.prev[3] = -1.;
                    }
                    if index == 3 {
                        c.input.limit = true;
                        c.input.prev[11] = 0.58;
                        c.input.v[3] = sign * 1.1;
                        c.input.v[6] = sign * 1.09;
                        c.input.v[7] = sign * 1.15;
                    }
                    if index == 4 {
                        c.model.extend(parse("xpart=0.5"));
                        c.instance.extend(parse("dtemp=3.25 nf=2 m=2 mult_i=0.8 mult_q=0.85 w=2.2e-6 sa=2.1e-7 sb=1.5e-7 sd=0.19e-6"));
                    }
                    if index == 5 {
                        c.model
                            .extend(parse("xpart=1 cvchargemod=1 minv=0.25 minvcv=-0.22"));
                    }
                    if index == 6 {
                        c.input.limit = true;
                        c.input.prev[11] = 0.4;
                        c.input.prev[3] = -0.5;
                        c.input.v[1] = sign * 3.;
                        c.input.v[4] = sign * (-4.5);
                        c.input.v[0] = sign * (-4.5);
                    }
                    if index == 7 {
                        c.model.extend(parse("a1=0.02 lambda=1e-10 vtl=1.8e5 fprout=25 pdits=0.15 pditsd=0.4 dvtp0=2e-8 dvtp1=1 dvtp2=0.08 dvtp4=0.4"));
                    }
                    cases.push(c);
                }
                // Bare 4.8.3 defaults and asymmetric access/diode variants.
                for index in 0..BIASES.len() {
                    let mut c = base_case(sign, body, index);
                    c.model = vec![
                        ("type".to_owned(), sign),
                        ("rbodymod".to_owned(), f64::from(body)),
                    ];
                    c.instance.clear();
                    if index == 3 {
                        c.model.extend(parse("rsh=0.35"));
                        c.instance.extend(parse("nrd=1.1"));
                    }
                    if index == 4 {
                        c.model.extend(parse("rsh=0.35"));
                        c.instance.extend(parse("nrs=2.1 delvto=0.01"));
                    }
                    if index == 5 {
                        c.model.extend(parse("gidlmod=1 agidl=1e-8 bgidl=2e9 egidl=0.1 kgidl=1.4 jtss=1e-7 jtssws=1e-12 njts=3 njtssw=5 wpemod=1 k2we=0.002 kvth0we=0.035"));
                        c.osdi_only.extend(parse("ku0we=0.05"));
                        c.instance.extend(parse("sc=1.1e-6 as=2e-12 ad=1e-12"));
                    }
                    if index == 6 {
                        c.model.extend(parse("xpart=-1"));
                    }
                    if index == 7 {
                        c.model
                            .extend(parse("rdsw=0 minv=0.15 rsh=1 dmcg=0.1e-6 geomod=1"));
                        c.instance.extend(parse("nf=2 rgeomod=1"));
                    }
                    cases.push(c);
                }
            }
        }
        // PMOS bin 71. Near cutoff the leakage slopes cancel in G[B',S'].
        // In the linear region the impact-ionization term in G[B',G] is tiny.
        let mut cutoff = sky(-1., true, 0);
        cutoff.instance.extend(parse("w=1.15e-6 l=1.7e-7"));
        let mut linear = sky(-1., true, 2);
        linear.instance.extend(parse("w=1.14e-6 l=1.65e-7"));
        linear.input.v[0] = -0.013;
        linear.input.v[GATE] = -1.8;
        linear.input.v[DRAIN] = -0.01;
        cases.extend([cutoff, linear]);
        cases.extend(cutoff_caps().map(|(c, _, _, _)| c));
        for sign in [1., -1.] {
            for body in [false, true] {
                let mut c = sky(sign, body, 3);
                c.input.v = [0.; N];
                cases.push(c);
            }
        }
        for model in [
            "rbodymod=1 paramchk=0 mjs=1 mjsws=1 mjswgs=1 cjs=0 cjsws=0 cjswgs=0",
            "rbodymod=1 paramchk=1 mjs=1 mjsws=1 mjswgs=1",
        ] {
            let mut c = base_case(1., true, 3);
            c.model = parse(model);
            cases.push(c);
        }
        cases
    }

    // Recorded couplings that survive cancellation in deep cutoff.
    fn cutoff_caps() -> [(Case, usize, usize, f64); 3] {
        let case = |model: &str| {
            let mut c = base_case(1., false, 0);
            c.temp = 56.;
            c.model = parse(model);
            c
        };
        [
            (
                case("rsh=0.42 rbodymod=1 rbps=22 rbpd=33 rbsb=75 rbdb=98 rbpb=50 gbmin=1e-10"),
                BULK,
                0,
                5.396311220961858e-28,
            ),
            (
                case("xpart=0.7 fprout=25 lambda=1e-10 vtl=1.8e5 xn=4 lc=4e-9"),
                0,
                2,
                1.9822150667904854e-27,
            ),
            (
                case("rbodymod=1 rsh=0.5 tnoimod=1"),
                BULK,
                DRAIN,
                5.396311220961858e-28,
            ),
        ]
    }

    #[test]
    fn small_cutoff_capacitances_match_recorded_osdi() {
        for (c, i, j, expected) in cutoff_caps() {
            let actual = c.scalar().c[i][j].0;
            assert!(
                (actual - expected).abs() <= 1e-9 * expected,
                "C[{i}][{j}] {actual:e} vs {expected:e}"
            );
        }
    }

    #[test]
    fn exp_log_accuracy_and_identical_rounding() {
        fn check(x: [f64; 8], logarithm: bool, peak: &mut f64) {
            let wide = if logarithm {
                Lane8(x).lane_log()
            } else {
                Lane8(x).lane_exp()
            };
            for start in [0, 4] {
                let v = Lane4::pack(|i| x[start + i]);
                let narrow = if logarithm {
                    v.lane_log()
                } else {
                    v.lane_exp()
                };
                for j in 0..4 {
                    let t = x[start + j];
                    let (scalar, reference) = if logarithm {
                        (log64(t), t.ln())
                    } else {
                        (exp64(t), t.exp())
                    };
                    assert_eq!(scalar.to_bits(), wide.lane(start + j).to_bits(), "{t}");
                    assert_eq!(scalar.to_bits(), narrow.lane(j).to_bits(), "{t}");
                    if scalar != reference {
                        let rel = ((scalar - reference) / reference).abs();
                        assert!(rel < 1e-14, "x={t}, result={scalar}, reference={reference}");
                        *peak = peak.max(rel);
                    }
                }
            }
        }
        let mut peaks = [0.; 2];
        for start in (0..10000).step_by(8) {
            let f = |i: usize| (start + i) as f64 / 9999.;
            check(from_fn(|i| 1400. * f(i) - 700.), false, &mut peaks[0]);
            check(
                from_fn(|i| {
                    // Uniform in the ordered encoding, covering every binary exponent.
                    let lo = 1e-300f64.to_bits();
                    let span = 1e300f64.to_bits() - lo;
                    let delta = span as u128 * (start + i) as u128 / 9999;
                    f64::from_bits(lo + delta as u64)
                }),
                true,
                &mut peaks[1],
            );
        }
        check(
            [
                f64::from_bits(1),
                f64::MIN_POSITIVE,
                1. - f64::EPSILON / 2.,
                1.,
                1. + f64::EPSILON,
                2.,
                f64::MAX,
                f64::INFINITY,
            ],
            true,
            &mut peaks[1],
        );
        check(
            [
                f64::NEG_INFINITY,
                -746.,
                -0.,
                0.,
                700.5,
                709.,
                710.,
                f64::INFINITY,
            ],
            false,
            &mut peaks[0],
        );
        assert!(log64(-1.).is_nan() && log64(f64::NAN).is_nan() && exp64(f64::NAN).is_nan());
        assert_eq!(log64(-0.), f64::NEG_INFINITY);
        eprintln!("maximum relative exp/log errors {peaks:?}");
    }

    #[test]
    fn hierarchical_mfactor_scales_current_charge_and_both_jacobians() {
        let deck = crate::parse_spice_str(
            "* hierarchical BSIM4 multiplier
             .model dut nmos level=54
             .subckt c d g s b
             M1 d g s b dut
             .ends
             X1 d g 0 0 c m=4",
            None,
        )
        .unwrap();
        let args = &deck.elements()[0].args;
        assert_eq!(args, &["dut", "$mfactor", "4"]);
        let mut case = base_case(1., false, 3);
        case.model = deck.models["dut"].numeric.clone();
        case.instance.clear();
        let single = case.scalar();
        assert_ne!(single.current[0].0, 0.);
        assert_ne!(single.g[0][GATE].0, 0.);
        assert_ne!(single.charge[GATE].0, 0.);
        assert_ne!(single.c[GATE][GATE].0, 0.);
        let reference = values(&single, 0);
        for (instance, copies) in [
            (vec![(args[1].clone(), args[2].parse().unwrap())], 4.),
            (parse("m=4"), 4.),
            (parse("m=8 $mfactor=0.5"), 0.5),
            (parse("$mfactor=0.5 m=8"), 8.),
            (parse("$MFACTOR=2 M=4"), 4.),
            (parse("m=2 $mfactor=3 $mfactor=2"), 2.),
            (parse("m=3 m=4"), 4.),
        ] {
            case.instance = instance;
            let p = case.params();
            assert_eq!((p.mi, p.mq), (copies, copies));
            let actual = values(&case.scalar(), 0);
            // I, Q, G and C precede the limiter state in values().
            for i in 0..2 * N + 2 * N * N {
                assert_eq!(
                    actual[i],
                    copies * reference[i],
                    "{:?} slot {i}",
                    case.instance
                );
            }
        }
    }

    #[test]
    fn vtho_and_bin_aliases_set_the_same_threshold_and_flat_band() {
        let mut case = base_case(1., false, 3);
        case.instance = parse("l=0.5e-6 w=2e-6");
        for (alias, canonical) in [
            ("vtho=0.6", "vth0=0.6"),
            (
                "VTHO=0.6 lvtho=0.1 wvtho=0.04 pvtho=0.06",
                "vth0=0.6 lvth0=0.1 wvth0=0.04 pvth0=0.06",
            ),
            ("vth0=0.3 vtho=0.6", "vth0=0.6"),
            ("vtho=0.3 vth0=0.6", "vth0=0.6"),
        ] {
            case.model = parse(canonical);
            let expected = case.params();
            let reference = values(&case.scalar(), 0);
            case.model = parse(alias);
            let actual = case.params();
            assert_ne!(actual.vfb, -1.);
            assert_eq!(actual.vth0, expected.vth0, "{alias}");
            assert_eq!(actual.vfb, expected.vfb, "{alias}");
            assert_eq!(values(&case.scalar(), 0), reference, "{alias}");
        }
    }

    #[test]
    fn instance_aliases_follow_osdi_assignment_order() {
        let params = |model, instance| {
            qualify_bsim4_soa(&parse(model), &parse(instance), 27., None).unwrap()
        };
        let expected = params("", "delvto=0.03");
        for (model, instance) in [
            ("", "delvto=0.01 delvt0=0.03"),
            ("", "delvt0=0.01 delvto=0.03"),
            ("delvto=0.01", "delvt0=0.03"),
            ("delvt0=0.01", "delvto=0.03"),
        ] {
            let actual = params(model, instance);
            assert_eq!(actual.vth0, expected.vth0);
            assert_eq!(actual.vfb, expected.vfb);
        }
        assert_eq!(params("m=8 $mfactor=0.5", "").mi, 0.5);
        assert_eq!(params("$mfactor=0.5 m=8", "").mq, 8.);
        assert_eq!(params("m=8", "$mfactor=0.5").mi, 0.5);
        assert_eq!(params("$mfactor=0.5", "m=8").mq, 8.);
        assert_eq!(params("", "m=1e300 $mfactor=1e300").mi, 1e300);
        let caps = |instance| {
            params("dmcg=1e-7", instance)
                .junction
                .map(|j| j.component[0].cap)
        };
        assert_ne!(caps("nf=2 min=0"), caps("nf=2 min=1"));
        assert_eq!(caps("nf=2 min=0 minsd=1"), caps("nf=2 min=1"));
    }

    #[test]
    fn unread_keys_and_invalid_selectors_fail_closed() {
        for key in [
            "foo_unsupported",
            "lvth0x",
            "llvth0",
            "off",
            "mult_fn",
            "kf",
            "rshg",
            "sc",
        ] {
            let input = [(key.to_owned(), 1.)];
            assert!(qualify_bsim4_soa(&input, &[], 27., None).is_none(), "{key}");
            assert!(qualify_bsim4_soa(&[], &input, 27., None).is_none(), "{key}");
        }
        for s in [
            "vtho=0.6",
            "$mfactor=0",
            "m=-1",
            "m=1e300 mult_i=1e300",
            "version=4.5",
            "wmin=1e-6",
            "kf=0",
            "af=1",
        ] {
            assert!(
                qualify_bsim4_soa(&[], &parse(s), 27., None).is_none(),
                "{s}"
            );
        }
        for s in [
            "tempmod=-1",
            "tempmod=0.5",
            "tempmod=4",
            "tempmod=99",
            "gidlmod=-1",
            "gidlmod=0.5",
            "gidlmod=2",
            "gidlmod=99",
        ] {
            assert!(
                qualify_bsim4_soa(&parse(s), &[], 27., None).is_none(),
                "{s}"
            );
        }
        for mode in 0..=3 {
            let model = parse(&format!("tempmod={mode} gidlmod=1"));
            assert!(qualify_bsim4_soa(&model, &[], 27., None).is_some());
        }
    }

    #[test]
    fn reverse_breakdown_and_flat_band_exceptions_require_inactive_selectors() {
        for (key, selector, off) in [
            ("bvs", "diomod", 1.),
            ("xjbvs", "diomod", 1.),
            ("ijthsrev", "diomod", 1.),
            ("vfbcv", "capmod", 2.),
        ] {
            for value in [f64::MIN, -9.875, 0., 0.125, f64::MAX] {
                let input = [(key.to_owned(), value)];
                assert!(checked_params(&input, &[], 27., None).is_ok(), "{key}");
                assert!(checked_params(&[], &input, 27., None).is_err(), "{key}");
            }
            for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
                let input = [(key.to_owned(), value)];
                assert!(checked_params(&input, &[], 27., None).is_err(), "{key}");
            }
            for mode in [0., 1., 2.] {
                // Test the exception itself as well as today's stricter
                // selector whitelist, so future modes cannot bypass the gate.
                let mut card = Card::default();
                card.insert(selector.into(), mode);
                assert_eq!(inactive_sky130_input(key, 17.5, &card), mode == off);
                let model = [(key.into(), 17.5), (selector.into(), mode)];
                assert_eq!(checked_params(&model, &[], 27., None).is_ok(), mode == off);
            }
        }
    }

    #[test]
    fn hv_gate_tunneling_requires_both_switches_off_and_valid_oxide() {
        let geometry = parse("w=8e-6 l=5e-7");
        let inputs =
            parse("aigc=0.43 aigsd=0.43 aigbacc=1 aigbinv=0.35 nigbinv=3 ntox=1 poxedge=1");
        for (selector, mode) in [("igcmod", 1.), ("igcmod", 2.), ("igbmod", 1.)] {
            let mut card = Card::default();
            card.insert(selector.into(), mode);
            for (key, value) in &inputs {
                assert!(inactive_sky130_input(key, *value, &Card::default()));
                assert!(!inactive_sky130_input(key, *value, &card));
            }
            let mut model = inputs.clone();
            model.push((selector.into(), mode));
            assert!(matches!(
                checked_params(&model, &geometry, 27., None),
                Err(CardError::UnsupportedInput(key)) if key == selector
            ));
        }
        let thin = qualify_bsim4_soa(&inputs, &geometry, 27., None).unwrap();
        for tox in [1.16e-8, 1.175e-8] {
            let mut model = inputs.clone();
            model.extend(parse(&format!(
                "igcmod=0 igbmod=0 toxe={tox} toxm={tox} toxref={tox}"
            )));
            let thick = qualify_bsim4_soa(&model, &geometry, 27., None).unwrap();
            assert!(thick.coxe < thin.coxe && thick.coxwl < thin.coxwl);
            for key in ["toxe", "toxp", "toxm", "toxref"] {
                model.push((key.into(), 0.));
                assert!(matches!(
                    checked_params(&model, &geometry, 27., None),
                    Err(CardError::Invalid(name, 0.)) if name == key
                ));
                model.pop();
            }
        }
    }

    #[test]
    fn native_admission_names_invalid_pex_geometry_and_selectors() {
        for (instance, key) in [("nf=1.5", "nf"), ("l=0", "leff"), ("w=1e-7 nf=2", "weff")] {
            assert!(matches!(
                checked_params(&parse("wint=3e-8"), &parse(instance), 27., None),
                Err(CardError::Invalid(name, _)) if name == key
            ));
        }
        for key in ["rbodymod", "permod", "tnoimod", "tempmod", "gidlmod"] {
            assert!(matches!(
                checked_params(&[(key.into(), 4.)], &[], 27., None),
                Err(CardError::UnsupportedInput(name)) if name == key
            ));
        }
    }

    #[test]
    fn unread_foundry_parameters_individually_require_osdi() {
        for sign in [1., -1.] {
            for body in [false, true] {
                let mut case = sky(sign, body, 3);
                assert!(qualify_bsim4_soa(&case.model, &case.instance, case.temp, None).is_some());
                for (key, value) in parse(
                    "version=4.8 noimod=1 kf=1e-30 lintnoi=1e-6 noiax=1 lnoia=1 wmaxx=1
                     rshg=1 xgl=1e-6 ngcon=0 toxref=0 aigc=1 rdw=1 rswmin=1 ku0we=0.05
                     permod=2 igcmod=1 igbmod=1 rgatemod=1 rdsmod=1 diomod=2 capmod=0 mobmod=2",
                ) {
                    case.model.push((key.clone(), value));
                    assert!(
                        qualify_bsim4_soa(&case.model, &case.instance, case.temp, None).is_none(),
                        "{key}"
                    );
                    case.model.pop();
                }
            }
        }
    }

    #[test]
    fn complete_sky130_cards_keep_tnoimod_access_nodes_without_squares() {
        for (sign, count) in [(1., 294), (-1., 337)] {
            let mut case = sky(sign, true, 3);
            assert_eq!(case.model.len(), count + 1); // TT card plus polarity
            assert!(case.osdi_only.is_empty());
            case.instance = parse("w=1.1e-6 l=1.6e-7");
            let conductance = |c: &Case| c.params().junction.map(|j| j.conductance);
            assert_eq!(conductance(&case), [1e3; 2]);
            case.model.extend(parse("tnoiMod=0"));
            assert_eq!(conductance(&case), [0.; 2]);
        }
    }

    #[test]
    fn unit_grading_with_zero_junction_capacitance_has_zero_charge() {
        // The adapter names the source components MJS/CJS, MJSWS/CJSWS and
        // MJSWGS/CJSWGS. Both reverse-biased drain and source use them here.
        let mut case = base_case(1., true, 3);
        for checked in [0, 1] {
            case.model = parse(&format!(
                "rbodymod=1 paramchk={checked} mjs=1 mjsws=1 mjswgs=1 cjs=0 cjsws=0 cjswgs=0"
            ));
            let t = case.scalar();
            assert!(values(&t, 0).iter().all(|x| x.is_finite()));
            for row in [SB, DB] {
                assert_eq!(t.charge[row].0, 0.);
                assert_eq!(t.c[row][row].0, 0.);
            }
        }
    }

    #[test]
    fn unit_grading_uses_the_logarithmic_limit_in_unchecked_lanes() {
        let mut case = base_case(1., true, 3);
        case.model = parse("rbodymod=1 mjs=1 cjs=0.001 cjsws=0 cjswgs=0");
        let checked = case.clone();
        case.model.extend(parse("paramchk=0"));
        let tile = batch::<Lane4>(&[checked, case]);
        assert_eq!(
            tile.params.junction[0].component[0].grading.0,
            [0.99, 1., 0.99, 0.99]
        );
        for (index, row, pin) in [(0, SB, 2), (1, DB, 0)] {
            let component = tile.params.junction[index].component[0];
            let v = tile.v[row].0[1] - tile.v[pin].0[1];
            let cap = component.cap.0[1];
            let phi = component.phi.0[1];
            let arg = 1. - v / phi;
            let q = -phi * cap * arg.ln();
            assert!(cap > 0. && v < 0.);
            assert!((tile.charge[row].0[1] - q).abs() <= 1e-14 * q.abs());
            assert!((tile.c[row][row].0[1] - cap / arg).abs() <= 1e-14 * cap);
        }
    }

    #[test]
    fn fatal_bsim4_oxide_and_noise_length_checks_report_the_parameter() {
        for checked in [0, 1] {
            let check = |params: &str| {
                checked_params(
                    &parse(&format!("paramchk={checked} {params}")),
                    &parse("l=2e-7 w=1e-6"),
                    27.,
                    None,
                )
            };
            for value in [0., -1e-9] {
                assert!(matches!(
                    check(&format!("toxref={value}")),
                    Err(CardError::Invalid("toxref", x)) if x == value
                ));
            }
            // Exactly zero noise length is allowed. LINT then reduces
            // effective channel length without changing the drawn length.
            assert!(check("toxref=3e-9 lintnoi=1e-7").is_ok());
            assert!(matches!(
                check("lint=1e-8 lintnoi=1e-7"),
                Err(CardError::Invalid("lintnoi", 1e-7))
            ));
        }
    }

    #[test]
    fn fatal_bsim4_checks_use_effective_values_even_without_paramchk() {
        let accepts = |params: &str, geometry: &str| {
            qualify_bsim4_soa(&parse(params), &parse(geometry), 27., None).is_some()
        };
        let short = "l=1.8e-7 w=1e-6";
        for key in [
            "ngate", "dvt1", "dvt1w", "dsub", "drout", "delta", "fprout", "pdits", "pditsl", "clc",
            "vtss", "vtsd", "vtssws", "vtsswd", "vtsswgs", "vtsswgd",
        ] {
            assert!(!accepts(&format!("paramchk=0 {key}=-1"), short), "{key}");
            assert!(accepts(&format!("{key}=0"), short), "{key}");
        }
        for params in [
            "pclm=0",
            "pclm=-1",
            "ngate=1.1e31",
            "nsub=0 k1=0.5 k2=-0.02",
            "clc=-1e-9 cle=1",
            "drout=-1 dsub=1",
            "lpe0=-2e-7",
            "lpeb=-2e-7",
        ] {
            assert!(!accepts(params, short), "{params}");
        }
        for params in [
            "pclm=0.3 lpclm=-0.08",
            "dvt1=0.5 ldvt1=-0.1",
            "pclm=0.3 wpclm=-0.4",
            "pclm=0.3 ppclm=-0.08",
            "binunit=2 pclm=0.3 lpclm=-8e-8",
        ] {
            assert!(!accepts(params, short), "{params}");
            assert!(accepts(params, "l=1e-6 w=2e-6"), "{params}");
        }
        assert!(accepts("pclm=-0.1 lpclm=0.08 ngate=1e31", short));
    }

    #[test]
    fn bsim4_empty_diffusion_consumes_densities_without_gate_edge_current() {
        let model =
            parse("level=14 jss=1e-5 jsws=1e-12 jswgs=1e-12 jsd=2e-5 jswd=2e-12 jswgd=2e-12");
        let qualify = |geometry| qualify_bsim4_soa(&model, &parse(geometry), 27., None).unwrap();
        let zero = qualify("ad=0 pd=0 as=0 ps=0");
        assert_eq!(zero.junction.map(|j| j.isat), [0., 0.]);
        let active = qualify("ad=0 pd=0 as=1e-12 ps=4e-6");
        assert!(active.junction[0].isat > 0.);
        assert_eq!(active.junction[1].isat, 0.);
        assert!(qualify_bsim4_soa(
            &parse("jswgg=1e-12"),
            &parse("ad=0 pd=0 as=0 ps=0"),
            27.,
            None
        )
        .is_none());
    }

    #[test]
    fn bsim4_inactive_layout_and_body_bins_leave_setup_unchanged() {
        let qualify = |model, instance| {
            qualify_bsim4_soa(&parse(model), &parse(instance), 27., None).unwrap()
        };
        let base = qualify("", "");
        let layout = qualify("lk2=1e-3", "sca=2 scb=0.02 scc=0.002");
        assert_eq!(layout.k2ox, base.k2ox);
        assert_eq!(layout.vth0, base.vth0);
        let fingers = qualify("jswd=1e-12", "nf=2");
        assert_eq!(fingers.junction[1].isat, 0.);
    }

    #[test]
    fn qualification_fails_closed() {
        for s in [
            "mobMod=1",
            "capmod=1",
            "rdsMod=1",
            "rgatemod=1",
            "diomod=2",
            "igcMod=1",
            "igbmod=1",
            "trnqsmod=1",
            "acnqsmod=1",
            "mtrlmod=1",
            "rbodymod=2",
            "rbodymod=0.5",
            "type=0",
            "tnoimod=3",
            "fnoimod=2",
            "tnom=-274",
            "toxe=NaN",
        ] {
            assert!(
                qualify_bsim4_soa(&parse(s), &[], 27., None).is_none(),
                "{s}"
            );
        }
        for s in ["rbodyMod=2", "rgatemod=1", "trnqsmod=1", "nf=0", "l=-1"] {
            assert!(
                qualify_bsim4_soa(&[], &parse(s), 27., None).is_none(),
                "{s}"
            );
        }
        assert!(qualify_bsim4_soa(&parse("rgateMod=1"), &parse("rgateMod=0"), 27., None).is_none());
        assert!(qualify_bsim4_soa(&[], &[], f64::NAN, None).is_none());
        assert!(qualify_bsim4_soa(&[], &parse("rbodyMod=1"), 27., Some(25.)).is_some());
    }

    fn batch<V: SimdF64>(cases: &[Case]) -> Tile<V> {
        let params: Vec<_> = cases.iter().map(Case::params).collect();
        let mut t = Tile::<V>::new(&params);
        t.evaluate(&cases.iter().map(|c| c.input).collect::<Vec<_>>());
        t
    }

    fn width<V: SimdF64>(cases: &[Case]) {
        for (group_index, group) in cases.chunks(V::WIDTH).enumerate() {
            let tile = batch::<V>(group);
            assert_eq!(tile.count, group.len());
            for i in 0..V::WIDTH {
                let case = group.get(i).unwrap_or(&group[0]);
                let expected = values(&case.scalar(), 0);
                for (slot, (a, b)) in values(&tile, i).into_iter().zip(expected).enumerate() {
                    assert!(
                        a.is_finite() && a.to_bits() == b.to_bits(),
                        "width {} group {group_index} lane {i} slot {slot} {a:e} vs {b:e}",
                        V::WIDTH
                    );
                }
            }
        }
    }

    #[test]
    fn bsim4_instance_shifts_match_scalar_in_each_lane() {
        for sign in [1., -1.] {
            let cases = [
                "",
                "mulu0=1",
                "delvto=0",
                "dtemp=0",
                "mulu0=1.25",
                "delvto=0.05",
                "dtemp=40",
                "mulu0=0.85 delvto=-0.05 dtemp=-15",
            ]
            .map(|params| {
                let mut c = sky(sign, false, 3);
                c.instance.extend(parse(params));
                c
            });
            // Compare all currents, charges, both Jacobians and limiter
            // histories against independent Lane1 evaluations.
            width::<Lane8>(&cases);
            let tile = batch::<Lane8>(&cases);
            let bits = |lane| {
                values(&tile, lane)
                    .into_iter()
                    .map(f64::to_bits)
                    .collect::<Vec<_>>()
            };
            for lane in 1..4 {
                assert_eq!(bits(lane), bits(0));
            }
            // Positive DELVTO raises Vtn and makes Vtp less negative.
            let id = |lane| sign * tile.current[0].lane(lane);
            assert!(id(0) > 0. && id(4) > id(0));
            assert!(sign * (id(5) - id(0)) < 0.);
            // The temperature coefficient depends on gate overdrive.
            // Compare against a separately configured ambient temperature.
            let mut hot = cases[0].clone();
            hot.temp += 40.;
            assert_ne!(id(6), id(0));
            assert_eq!(
                bits(6),
                values(&hot.scalar(), 0)
                    .into_iter()
                    .map(f64::to_bits)
                    .collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn mixed_tiles_and_padded_tails_are_bit_exact() {
        assert_eq!(std::mem::align_of::<Tile<Lane8>>(), 64);
        assert_eq!(std::mem::size_of::<Lane8>(), 64);
        let mut cases = sweep();
        cases.extend(extended());
        width::<Lane4>(&cases);
        width::<Lane8>(&cases);
        for n in 1..8 {
            width::<Lane4>(&cases[..n]);
            width::<Lane8>(&cases[..n]);
        }
    }

    #[test]
    fn poisoned_jacobians_match_fresh_tiles_and_dense_scatter_bit_for_bit() {
        // Cross both polarities with every private D, S and body mask.
        // The middle tile mixes polarities and all eight masks.
        let cases: Vec<_> = [1., -1.]
            .into_iter()
            .flat_map(|sign| (0..8).map(move |mask| sky(sign, mask & 4 != 0, mask)))
            .collect();
        let mut cards: Vec<_> = cases.iter().map(Case::params).collect();
        for (i, card) in cards.iter_mut().enumerate() {
            for (j, end) in card.junction.iter_mut().enumerate() {
                end.conductance = if i & (1 << j) == 0 { 0. } else { 0.375 };
            }
        }
        for range in [0..1, 7..8, 0..4, 2..7, 0..8, 4..12, 8..16] {
            let mut inputs: Vec<_> = cases[range.clone()].iter().map(|c| c.input).collect();
            let cards = &cards[range];
            let mut tile = Tile::<Lane8>::new(cards);
            let mut poisoned = Tile::<Lane8>::new(cards);
            for (reverse, limited) in [(false, false), (false, true), (true, false)] {
                for input in &mut inputs {
                    input.init = limited;
                    input.limit = limited;
                    if reverse {
                        input.v.swap(0, 2);
                        input.v.swap(DRAIN, SOURCE);
                        input.v.swap(DB, SB);
                    }
                }
                let poison = Lane8::splat(f64::NAN);
                // Probe every cell, including structural zeros, without
                // consulting the plan that selects the scatter entries.
                poisoned.g = [[poison; N]; N];
                poisoned.c = [[poison; N]; N];
                poisoned.eval_batch(&inputs);

                // The limiter multiplies dense rows, including structural
                // zeros. Check its corrections on a separate reused tile.
                tile.v.fill(poison);
                tile.current.fill(poison);
                tile.charge.fill(poison);
                tile.next.fill(poison);
                tile.lr.fill(poison);
                tile.lq.fill(poison);
                tile.lr_dirty = true;
                tile.eval_batch(&inputs);
                let mut fresh = Tile::<Lane8>::new(cards);
                fresh.eval_batch(&inputs);
                // Check padded lanes too. A cell with any nonzero bits in
                // the fresh tile must be fully defined in every lane.
                for (matrix, reference) in [(&poisoned.g, &fresh.g), (&poisoned.c, &fresh.c)] {
                    for (cell, expected) in matrix.iter().flatten().zip(reference.iter().flatten())
                    {
                        let bits = expected.0.map(f64::to_bits);
                        if bits != [0; Lane8::WIDTH] {
                            assert_eq!(cell.0.map(f64::to_bits), bits);
                        }
                    }
                }
                for i in 0..Lane8::WIDTH {
                    for (slot, (x, y)) in values(&tile, i)
                        .into_iter()
                        .zip(values(&fresh, i))
                        .enumerate()
                    {
                        assert!(x.is_finite(), "lane {i} slot {slot}");
                        assert_eq!(x.to_bits(), y.to_bits(), "lane {i} slot {slot}");
                    }
                }
                // Alias terminals within and across devices. The dense oracle
                // visits every cell in the original row-major stamp order.
                let lanes: Vec<[usize; N]> = (0..cards.len())
                    .map(|i| {
                        let mut rows = from_fn(|r| (i + r) % N);
                        if i % 2 == 1 {
                            rows[BULK] = rows[GATE];
                        }
                        rows
                    })
                    .collect();
                let (mut f, mut q, mut g, mut c) = ([0.; N], [0.; N], [0.; N * N], [0.; N * N]);
                let (mut df, mut dq, mut dg, mut dc) = (f, q, g, c);
                assert_eq!(
                    tile.scatter(&lanes, &mut f, &mut q, &mut g, &mut c),
                    limited
                );
                for (i, rows) in lanes.iter().enumerate() {
                    let common = rows[GATE];
                    let tied = common == rows[BULK];
                    for (r, &row) in rows.iter().enumerate() {
                        df[row] += fresh.current[r].lane(i) - fresh.lr[r].lane(i);
                        let plate = tied && row == common;
                        if !plate {
                            let charge = fresh.charge[r].lane(i) - fresh.lq[r].lane(i);
                            dq[row] += charge;
                            if tied {
                                dq[common] -= charge;
                            }
                        }
                        for (j, &col) in rows.iter().enumerate() {
                            dg[row * N + col] += fresh.g[r][j].lane(i);
                            if !plate {
                                let cap = fresh.c[r][j].lane(i);
                                dc[row * N + col] += cap;
                                if tied {
                                    dc[common * N + col] -= cap;
                                }
                            }
                        }
                    }
                }
                assert_eq!(f.map(f64::to_bits), df.map(f64::to_bits));
                assert_eq!(q.map(f64::to_bits), dq.map(f64::to_bits));
                assert_eq!(g.map(f64::to_bits), dg.map(f64::to_bits));
                assert_eq!(c.map(f64::to_bits), dc.map(f64::to_bits));

                let (mut pg, mut pc) = ([0.; N * N], [0.; N * N]);
                poisoned.scatter(&lanes, &mut [0.; N], &mut [0.; N], &mut pg, &mut pc);
                assert_eq!(pg.map(f64::to_bits), dg.map(f64::to_bits));
                assert_eq!(pc.map(f64::to_bits), dc.map(f64::to_bits));
            }
        }
    }

    #[test]
    fn sparse_jacobian_plan_preserves_structural_zeros_and_lr_reset() {
        for cases in [
            vec![sky(1., false, 0), sky(-1., false, 0)],
            vec![sky(1., true, 3), sky(-1., true, 7)],
            vec![sky(1., false, 6), sky(1., true, 3), sky(-1., true, 7)],
        ] {
            let cards: Vec<_> = cases.iter().map(Case::params).collect();
            let mut tile = Tile::<Lane8>::new(&cards);
            assert!(tile.g_slots().len() < N * N);
            assert!(tile.c_slots().len() < N * N);
            let mut inputs: Vec<_> = cases.iter().map(|c| c.input).collect();
            let limited_inputs: Vec<_> = inputs
                .iter()
                .map(|&x| Input {
                    init: true,
                    limit: true,
                    ..x
                })
                .collect();
            tile.eval_batch(&limited_inputs);
            assert!(Lane8::any(tile.limited));
            for pass in 0..2 {
                tile.eval_batch(&inputs);
                assert!(!Lane8::any(tile.limited));
                for r in 0..N {
                    for i in 0..Lane8::WIDTH {
                        assert_eq!(tile.lr[r].lane(i).to_bits(), 0, "pass {pass} lr[{r}]");
                        assert_eq!(tile.lq[r].lane(i).to_bits(), 0, "pass {pass} lq[{r}]");
                    }
                    for c in 0..N {
                        let in_g = tile.g_slots().contains(&(r as u8, c as u8));
                        let in_c = tile.c_slots().contains(&(r as u8, c as u8));
                        for i in 0..Lane8::WIDTH {
                            if !in_g {
                                assert_eq!(
                                    tile.g[r][c].lane(i).to_bits(),
                                    0,
                                    "pass {pass} g[{r}][{c}] lane {i}"
                                );
                            }
                            if !in_c {
                                assert_eq!(
                                    tile.c[r][c].lane(i).to_bits(),
                                    0,
                                    "pass {pass} c[{r}][{c}] lane {i}"
                                );
                            }
                        }
                    }
                }
                for inp in &mut inputs {
                    inp.v.swap(0, 2);
                    inp.v.swap(DRAIN, SOURCE);
                }
            }
        }
    }

    #[test]
    fn unlimited_gather_matches_inputs_for_reverse_bias_and_mixed_private_rows() {
        // Both directions and polarities share this short tile. Reuse it
        // after limiter initialization, then swap drain and source biases.
        let cases = [sky(1., false, 6), sky(1., true, 3), sky(-1., true, 7)];
        let cards = cases.each_ref().map(Case::params);
        let mut tile = Tile::<Lane8>::new(&cards);
        let mut inputs = cases.each_ref().map(|c| c.input);
        tile.eval_batch(&inputs.map(|x| Input {
            init: true,
            limit: true,
            ..x
        }));
        let lanes: [_; 3] = from_fn(|i| from_fn(|r| r * 3 + i));
        for _ in 0..2 {
            let mut reference = Tile::<Lane8>::new(&cards);
            reference.eval_batch(&inputs);
            let x: [f64; N * 3] = from_fn(|j| inputs[j % 3].v[j / 3]);
            tile.eval_batch_unlim(&x, &lanes, inputs[0].gmin);
            for i in 0..Lane8::WIDTH {
                let expected = values(&reference, i);
                for (a, b) in values(&tile, i).into_iter().zip(expected) {
                    assert!(a.is_finite());
                    assert_eq!(a.to_bits(), b.to_bits(), "lane {i}");
                }
                assert_eq!(
                    tile.v.map(|v| v.lane(i).to_bits()),
                    reference.v.map(|v| v.lane(i).to_bits())
                );
            }
            for input in &mut inputs {
                input.v.swap(0, 2);
                input.v.swap(DRAIN, SOURCE);
                input.v.swap(DB, SB);
            }
        }
    }

    fn residual_width<V: SimdF64>(cases: &[Case]) {
        assert_eq!(std::mem::size_of::<D<V, 0>>(), std::mem::size_of::<V>());
        for (k, group) in cases.chunks(V::WIDTH).enumerate() {
            let cards: Vec<_> = group.iter().map(Case::params).collect();
            let inputs: Vec<_> = group.iter().map(|c| c.input).collect();
            let mut probe = Tile::<V>::new(&cards);
            // A probe may run before the first linearization or after a
            // rejected step. It must not depend on or replace any stamp.
            let sentinel = V::splat(123.);
            probe.g = [[sentinel; N]; N];
            probe.c = [[sentinel; N]; N];
            probe.lr = [sentinel; N];
            probe.lq = [sentinel; N];
            probe.current = [V::splat(f64::NAN); N];
            probe.charge = probe.current;
            probe.eval_residual_batch(&inputs);
            let mut full = Tile::<V>::new(&cards);
            full.eval_batch(&inputs);
            for i in 0..V::WIDTH {
                let case = group.get(i).unwrap_or(&group[0]);
                let scalar = values(&case.scalar(), 0);
                let actual = values(&probe, i);
                let expected = values(&full, i);
                for (slot, &x) in actual.iter().enumerate() {
                    let msg = || format!("width {} group {k} lane {i} slot {slot}", V::WIDTH);
                    if (18..198).contains(&slot) {
                        assert_eq!(x, 123., "stamp changed at {}", msg());
                    } else {
                        assert!(x.is_finite(), "non-finite value at {}", msg());
                        assert_eq!(x.to_bits(), expected[slot].to_bits(), "full {}", msg());
                        assert_eq!(x.to_bits(), scalar[slot].to_bits(), "scalar {}", msg());
                    }
                }
            }
        }
    }

    #[test]
    fn residual_matches_full_and_scalar_including_padded_tails() {
        let mut cases = sweep();
        cases.extend(extended());
        let mut mobility = sky(1., false, 4);
        mobility.model.extend(parse("ud=1e14 pvag=0.1"));
        cases.push(mobility);
        residual_width::<Lane1>(&cases);
        residual_width::<Lane4>(&cases);
        residual_width::<Lane8>(&cases);
        for n in 1..8 {
            residual_width::<Lane4>(&cases[..n]);
            residual_width::<Lane8>(&cases[..n]);
        }
    }

    #[test]
    fn residual_matches_full_for_planar_and_body_tiles() {
        for body in [false, true] {
            for sign in [1., -1.] {
                let cases: Vec<_> = (0..BIASES.len()).map(|i| sky(sign, body, i)).collect();
                residual_width::<Lane1>(&cases);
                residual_width::<Lane4>(&cases);
                residual_width::<Lane8>(&cases);
            }
        }
    }

    fn parity(case: usize, actual: &[f64], expected: &[f64], peak: &mut [f64; 5]) {
        assert_eq!(actual.len(), 211);
        assert_eq!(expected.len(), 211);
        for (slot, (&x, &y)) in actual.iter().zip(expected).enumerate() {
            let rel = if x == y { 0. } else { ((x - y) / y).abs() };
            assert!(
                x.is_finite() && y.is_finite() && rel <= 1e-12,
                "case {case}, slot {slot}, Rust {x:e}, OSDI {y:e}, relative error {rel:e}"
            );
            let k = match slot {
                0..9 => 0,
                9..18 => 1,
                18..99 => 2,
                99..180 => 3,
                _ => 4,
            };
            peak[k] = peak[k].max(rel);
        }
    }

    #[test]
    fn sky130_osdi_golden_current_charge_and_jacobians() {
        let cases = sweep();
        assert_eq!(cases.len(), GOLDEN.len());
        let mut peak = [0.; 5];
        for (i, c) in cases.iter().enumerate() {
            let mut expected = [0.; 211];
            for field in GOLDEN[i].split_whitespace() {
                let (index, x) = field.split_once('=').unwrap();
                expected[index.parse::<usize>().unwrap()] = x.parse().unwrap();
            }
            parity(i, &values(&c.scalar(), 0), &expected, &mut peak);
        }
        eprintln!("max relative I Q G C state {peak:?}");
    }

    #[test]
    fn kcl_charge_and_common_mode_invariance() {
        fn conserved(v: &[f64], roundoff: f64) {
            let sum = v.iter().sum::<f64>();
            let norm = v.iter().map(|v| v.abs()).sum::<f64>();
            assert!(sum.abs() <= 1e-12 * norm + roundoff, "unbalanced {v:?}");
        }
        for case in sweep().into_iter().chain(extended()) {
            let t = case.scalar();
            for vector in [t.current, t.charge, t.lr, t.lq] {
                conserved(&vector.map(|x| x.0), 0.);
            }
            for matrix in [t.g, t.c] {
                // With xpart < 0 a whole row can vanish by cancellation of
                // capacitances that have already been rounded during stamping.
                let roundoff = 2.
                    * f64::EPSILON
                    * matrix
                        .iter()
                        .flatten()
                        .map(|x| x.0.abs())
                        .fold(0., f64::max);
                for i in 0..N {
                    conserved(&matrix[i].map(|x| x.0), roundoff);
                    conserved(&matrix.map(|row| row[i].0), roundoff);
                }
            }
        }
    }

    // Five-point central difference in physical node coordinates. Across the
    // sweep, compare with the infinity norm of each row. This is important for
    // e.g. a femtoampere junction term on a milliampere access resistor.
    // Also check every nonzero entry individually at well-conditioned biases.
    fn differences(c: &Case, h: f64, entrywise: bool, peaks: &mut [f64; 2]) {
        let mut t = Tile::<Lane1>::new(&[c.params()]);
        t.evaluate(&[c.input]);
        let matrices = [t.g, t.c];
        for j in 0..N {
            let [mm, m, p, pp] = [-2., -1., 1., 2.].map(|delta| {
                let mut input = c.input;
                input.v[j] += h * delta;
                t.evaluate(&[input]);
                [t.current, t.charge]
            });
            for (k, matrix) in matrices.iter().enumerate() {
                for (i, row) in matrix.iter().enumerate() {
                    let der = row[j].0;
                    let norm = if entrywise && der != 0. {
                        der.abs()
                    } else {
                        row.iter().map(|x| x.0.abs()).fold(0., f64::max)
                    };
                    let fd = (8. * (p[k][i].0 - m[k][i].0) - (pp[k][i].0 - mm[k][i].0)) / (12. * h);
                    let error = if fd == der {
                        0.
                    } else {
                        (fd - der).abs() / norm
                    };
                    assert!(
                        error < 1e-7,
                        "block {k}, [{i},{j}] analytic {der:e} numeric {fd:e}, error {error:e}"
                    );
                    peaks[k] = peaks[k].max(error);
                }
            }
        }
    }

    #[test]
    fn analytic_g_c_match_finite_differences() {
        let mut row = [0.; 2];
        let mut entry = [0.; 2];
        for c in sweep() {
            differences(&c, 1e-4, false, &mut row);
        }
        for index in [3, 4] {
            for sign in [1., -1.] {
                for body in [false, true] {
                    let mut c = sky(sign, body, index);
                    let v = &mut c.input.v;
                    v[0] = v[4];
                    v[2] = v[5];
                    v[3] = v[6];
                    v[7] = v[6];
                    v[8] = v[6];
                    if body {
                        c.input.gmin = 1e-5;
                    }
                    differences(&c, 2.5e-4, true, &mut entry);
                }
            }
        }
        eprintln!("maximum G C differences by row {row:?}, by entry {entry:?}");
    }

    fn schur<V: SimdF64>(cases: &[Case]) {
        for group in cases.chunks(V::WIDTH) {
            let t = batch::<V>(group);
            for alpha in [0., 1.5e12] {
                let rhs = from_fn(|i| V::splat(1e-4 * (i as f64 - 3.5)));
                let s = t.schur5(V::splat(alpha), rhs);
                let valid = V::select(s.valid, V::one(), V::zero());
                for (lane, c) in group.iter().enumerate() {
                    let full = c.params().body == 1.;
                    assert_eq!(valid.lane(lane), f64::from(full));
                    if !full {
                        continue;
                    }
                    let mut x = [0.25, -0.65, -0.15, 0.1, 0., 0., 0., 0., 0.];
                    let affine = |r: [V; 5]| {
                        r[4].lane(lane) - (0..4).map(|j| r[j].lane(lane) * x[j]).sum::<f64>()
                    };
                    let private = s.private.map(affine);
                    let residual = s.boundary.map(affine);
                    x[4..].copy_from_slice(&private);
                    for (i, b) in rhs.iter().enumerate() {
                        let ax = (0..N)
                            .map(|j| x[j] * (t.g[i][j].lane(lane) + alpha * t.c[i][j].lane(lane)))
                            .sum::<f64>();
                        let condensed = residual.get(i).copied().unwrap_or(0.);
                        assert!((b.lane(lane) - ax - condensed).abs() < 2e-15, "row {i}");
                    }
                }
            }
        }
    }

    #[test]
    fn schur_five_rejects_unresolved_pivots_per_lane() {
        let mut tile = Tile::<Lane8>::new(&[sky(1., true, 3).params(); 8]);
        for (i, row) in tile.g.iter_mut().enumerate().skip(DRAIN) {
            row[i] = Lane8::one();
        }
        tile.g[DB][DB] = Lane8([1., -1., 0., 1e-30, f64::NAN, f64::INFINITY, 1., 1.]);
        // The SB pivot in the last lane is tiny only after eliminating DB.
        tile.g[SB][DB].0[7] = 1.;
        tile.g[DB][SB].0[7] = 1. - f64::EPSILON;
        tile.g[SB][SB].0[6] = f64::from_bits(1);
        let schur = tile.schur5(Lane8::zero(), [Lane8::one(); N]);
        assert_eq!(
            schur.valid.0,
            [true, true, false, false, false, false, false, false]
        );
    }

    #[test]
    fn schur_five_reproduces_full_dc_and_transient_systems() {
        let cases = sweep();
        schur::<Lane1>(&cases);
        schur::<Lane4>(&cases);
        schur::<Lane8>(&cases);
    }

    // Run the descriptor in a separate process. The fixture uses the public
    // OSDI 0.4 callbacks directly, so the two implementations share neither
    // parameter setup nor node mapping, limiting, or assembly code.
    #[test]
    fn live_bsim4_ecl_dc_and_transient_when_installed() {
        use std::{fs, process::Command};
        use zams_osdi::abi;
        let lib = crate::osdi_dir::osdi_dir().join("osdi/bsim4_ecl.osdi");
        if !lib.is_file() {
            eprintln!("{} unavailable, using recorded vectors", lib.display());
            return;
        }
        let lib = zams_api::clean_canonicalize(&lib).unwrap();
        let dir = (0..)
            .find_map(|i| {
                let path =
                    crate::native::temp_dir().join(format!("bsim4-soa-{}-{i}", std::process::id()));
                match fs::create_dir(&path) {
                    Ok(()) => Some(path),
                    Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => None,
                    Err(e) => panic!("{} {e}", path.display()),
                }
            })
            .unwrap();
        let source = dir.join("host.c");
        let exe = dir.join(format!("host{}", crate::native::EXE_SUFFIX));
        fs::write(&source, HOST).unwrap();
        let libraries: &[&str] = if cfg!(any(windows, target_os = "macos")) {
            &[]
        } else {
            &["-ldl"]
        };
        crate::native::compile(&source, &exe, libraries);

        let mut cases: Vec<_> = sweep().into_iter().chain(extended()).collect();
        for setters in ["m=8 $mfactor=0.5", "$mfactor=0.5 m=8"] {
            let mut c = sky(1., true, 3);
            c.instance.extend(parse(setters));
            cases.push(c);
        }

        // Check the exceptions independently of the scalar equations. For
        // each full card, omit one inert field at a time in the live model.
        let mut identical = Vec::new();
        for sign in [1., -1.] {
            for body in [false, true] {
                let mut c = sky(sign, body, 3);
                c.instance = parse("w=1.1e-6 l=1.6e-7");
                let full = cases.len();
                cases.push(c.clone());
                let mut card = Card::default();
                for (key, value) in &c.model {
                    card.insert(key.clone(), *value);
                }
                for (i, (key, value)) in c.model.iter().enumerate() {
                    if inactive_sky130_input(key, *value, &card) {
                        let mut omitted = c.clone();
                        omitted.model.remove(i);
                        identical.push((full, cases.len(), key.clone()));
                        cases.push(omitted);
                    }
                }
                let mut variant = c.clone();
                variant.model.extend(parse(if sign > 0. {
                    "bvs=11.9 xjbvs=7 ijthsrev=0.25 vfbcv=0.123"
                } else {
                    "bvs=12.8 xjbvs=9 ijthsrev=0.75 vfbcv=-0.1446893"
                }));
                identical.push((full, cases.len(), "diomod=1 capmod=2".into()));
                cases.push(variant);
                c.model.extend(parse("fnoimod=0"));
                identical.push((full, cases.len(), "fnoimod".into()));
                cases.push(c);
            }
        }
        let mut peak = [0.; 5];
        for mode in [abi::ANALYSIS_DC | abi::ANALYSIS_STATIC, abi::ANALYSIS_TRAN] {
            let mut requests = String::new();
            for c in &cases {
                let mut flags = mode;
                if c.input.limit {
                    flags |= abi::ENABLE_LIM;
                }
                if c.input.init {
                    flags |= abi::INIT_LIM;
                }
                requests.push_str(&c.request(flags));
            }
            let input = dir.join("input");
            fs::write(&input, requests).unwrap();
            let result = Command::new(&exe)
                .arg(&lib)
                .current_dir(&dir)
                .stdin(fs::File::open(&input).unwrap())
                .output()
                .unwrap();
            assert!(
                result.status.success(),
                "{}",
                String::from_utf8_lossy(&result.stderr)
            );
            let out = String::from_utf8(result.stdout).unwrap();
            let lines: Vec<_> = out.lines().collect();
            assert_eq!(lines.len(), cases.len());
            // The host prints 17 significant digits, enough to round-trip f64.
            for &(full, variant, ref key) in &identical {
                assert_eq!(
                    lines[full], lines[variant],
                    "mode {mode}, case {full}, {key}"
                );
            }
            for (i, (c, line)) in cases.iter().zip(lines).enumerate() {
                let expected: Vec<_> = line
                    .split_whitespace()
                    .map(|t| t.parse().unwrap())
                    .collect();
                parity(i, &values(&c.scalar(), 0), &expected, &mut peak);
            }
        }
        fs::remove_dir_all(&dir).unwrap();
        eprintln!(
            "{} DC and TRAN cases each, max relative I Q G C state {peak:?}",
            cases.len()
        );
    }

    const HOST: &str = r#"
#include "osdi_0_4.h"
#include <assert.h>
#include <stdlib.h>
#include <string.h>
#ifdef _WIN32
#include <windows.h>
#else
#include <dlfcn.h>
#endif

int main(int argc, char **argv) {
    assert(argc==2);
#ifdef _WIN32
    HMODULE h=LoadLibraryA(argv[1]);
    assert(h);
    OsdiDescriptor *d=(void*)GetProcAddress(h,"OSDI_DESCRIPTORS");
#else
    void *h=dlopen(argv[1],RTLD_NOW|RTLD_LOCAL);
    if (!h) { fprintf(stderr,"%s",dlerror()); return 1; }
    OsdiDescriptor *d=dlsym(h,"OSDI_DESCRIPTORS");
#endif
    assert(d);
    assert(!strcmp(d->name,"bsim4_ecl") && d->num_nodes==11 && d->num_states==12);
    int count, flags;
    double temp, gmin;
    while(scanf("%d%d%lf%lf",&count,&flags,&temp,&gmin)==4) {
        void *m=calloc(1,d->model_size);
        unsigned char *x=calloc(1,d->instance_size);
        assert(x && m);
        for(int i=0;i<count;i++) {
            char key[64]; double v; unsigned scope,j=0;
            assert(scanf("%u%63s%lf",&scope,key,&v)==3);
            while(j<d->num_params && strcmp(key,d->param_opvar[j].name[0])) j++;
            if(j==d->num_params) { fprintf(stderr,"unknown %s\n",key); return 1; }
            void *slot=d->access(x,m,j,ACCESS_FLAG_SET|(scope?ACCESS_FLAG_INSTANCE:0));
            assert(slot);
            if((d->param_opvar[j].flags&PARA_TY_MASK)==PARA_TY_REAL) *(double*)slot=v;
            else *(int*)slot=(int)v;
        }
        double volts[9],prev[12],next[12];
        for(int i=0;i<9;i++) assert(scanf("%lf",volts+i)==1);
        for(int i=0;i<12;i++) assert(scanf("%lf",prev+i)==1);
        OsdiSimInfo sim={.prev_solve=volts,.prev_state=prev,.next_state=next,
            .flags=flags|CALC_RESIST_RESIDUAL|CALC_REACT_RESIDUAL|CALC_RESIST_JACOBIAN|
                   CALC_REACT_JACOBIAN|CALC_RESIST_LIM_RHS|CALC_REACT_LIM_RHS};
        char *names[]={"gmin",NULL};
        sim.paras.names=names;
        sim.paras.vals=&gmin;
        OsdiInitInfo info;
        d->setup_model(NULL,m,&sim.paras,&info);
        assert(!info.flags && !info.num_errors);
        d->setup_instance(NULL,x,m,temp,4,&sim.paras,&info);
        assert(!info.flags && !info.num_errors);
        uint32_t *map=(void*)(x+d->node_mapping_offset);
        const int rows[]={0,1,2,3,4,5,1,1,6,7,8};
        for(int i=0;i<11;i++) map[i]=rows[i];
        for(int i=0;i<7;i++) if(x[d->collapsed_offset+i]) {
            OsdiNodePair p=d->collapsible[i];
            map[p.node_1]=map[p.node_2];
        }
        for(int i=0;i<12;i++) ((uint32_t*)(x+d->state_idx_off))[i]=i;
        double out[198]={0};
        for(unsigned j=0;j<d->num_jacobian_entries;j++) {
            OsdiJacobianEntry e=d->jacobian_entries[j];
            int k=9*map[e.nodes.node_1]+map[e.nodes.node_2];
            ((double**)(x+d->jacobian_ptr_resist_offset))[j]=out+18+k;
            *(double**)(x+e.react_ptr_off)=out+99+k;
        }
        uint32_t ret=d->eval(NULL,x,m,&sim);
        assert(!(ret&~EVAL_RET_FLAG_LIM));
        d->load_residual_resist(x,m,out);
        d->load_residual_react(x,m,out+9);
        d->load_jacobian_resist(x,m);
        d->load_jacobian_react(x,m,1.);
        d->load_limit_rhs_resist(x,m,out+180);
        d->load_limit_rhs_react(x,m,out+189);
        for(int j=0;j<198;j++) printf("%.17g ",out[j]);
        for(int j=0;j<12;j++) printf("%.17g ",next[j]);
        printf("%u\n",ret);
        free(x); free(m);
    }
    return 0;
}

"#;
    // Recordings from bsim4_ecl, built with the pinned 4.8.3 inputs.
    // Each case lists the nonzero slots in values() order. Omitted entries
    // must equal zero exactly, including all inactive private rows.
    const GOLDEN: [&str; 32] = [
        // Bias 0, NMOS then PMOS, each with and without the body network (off first).
        "
0=1.4210893016335542e-12 2=1.2092283819838252e-13 3=-1.5420121398319365e-12
9=1.0814880661134084e-15 10=-1.471449594420485e-17 11=1.363843757564382e-16
12=-1.2031579459256419e-15 18=1.000036935562592e-12 19=8.358335116386218e-16
20=-1.0964741961121993e-15 21=-9.997762948781185e-13 36=-3.692877103061193e-17
37=-8.358159978841859e-16 38=1.0019061580843131e-12 39=-1.0010334133153981e-12
45=-1.0000000067915614e-12 46=-1.7513754435944124e-20 47=-1.0008096838882007e-12
48=2.0008097081935165e-12 99=6.437441482333418e-16 100=-2.7122906927940277e-16
101=3.7264526764757583e-19 102=-3.728877242215866e-16 108=-2.709332577210896e-16
109=1.020484657615098e-15 110=-2.720638037532481e-16 111=-4.7748759614076035e-16
117=-1.0612919344185649e-20 118=-2.713710194799947e-16 119=8.23866157211672e-16
120=-5.524845248123332e-16 126=-3.7280027759290806e-16 127=-4.778845688557007e-16
128=-5.521749987260715e-16 129=1.4028598451746803e-15 198=-1.42 199=-0.12 200=-0.25 201=1.3
202=-0.12 203=-1.42 204=-0.12 205=-0.25 206=-0.25 208=1.3 209=0.7762751437942506
",
        "
0=0.0013333333333332852 2=-0.0011428571428571427 3=0.0006800000000340001
4=-0.0013333333319211957 5=0.0011428571429850708 6=-0.0002800000000139997
7=-0.0005200000001539581 8=0.00011999999859394046 10=-1.471449594420485e-17
13=1.0781294918184273e-15 14=1.402432769465729e-16 15=-4.728972908653352e-16
16=-7.256042237654539e-17 17=-6.5820055957891475e-16 18=0.4444444444444444
22=-0.4444444444444444 38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003
51=-0.020000000001 52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444
55=8.358335116386218e-16 58=0.44444444444544445 59=-1.0964741961121993e-15
60=2.2370512188154595e-16 62=-1e-12 64=-8.358159978841859e-16 65=-0.5714285714285714
67=-3.692877103061193e-17 68=0.5714285714295732 69=-2.2370040760527964e-16
70=-1.0006567688995642e-12 73=-1.7513754435944124e-20 75=-0.020000000001
76=-6.791561419585813e-21 77=2.901959212186002e-20 78=0.060000000003 79=-0.020000000001
80=-0.020000000001 84=-0.020000000001 86=-1.0006567688995642e-12 87=-0.020000000001
88=0.040000000003000656 93=-0.020000000001 94=-1e-12 96=-0.020000000001 98=0.040000000003
109=1.020484657615098e-15 112=-2.709332577210896e-16 113=-2.720638037532481e-16
114=-4.7748759614076035e-16 136=-2.7122906927940277e-16 139=6.444820722822555e-16
140=3.7264526764757583e-19 141=-8.136799815468272e-20 143=-3.735442802723455e-16
145=-2.713710194799947e-16 148=-1.0612919344185649e-20 149=8.216885716791213e-16
150=-1.220063522267331e-19 151=-5.501849329275557e-16 154=-4.778845688557007e-16
157=6.078630523908006e-21 158=1.8751973403501523e-19 159=4.776909704911417e-16
167=-5.501849329275557e-16 169=5.501849329275557e-16 175=-3.735442802723455e-16
179=3.735442802723455e-16 198=-1.42 199=-0.12 200=-0.25 201=1.3 202=-0.111 203=-1.411 204=-0.127
205=-0.25 206=-0.25 207=-0.002 208=1.303 209=0.7762751437942506
",
        "
0=-1.515037060383739e-12 2=-1.1460029854384305e-13 3=1.6296373589275818e-12
9=-7.49919296041361e-16 10=-7.606654108732689e-16 11=-8.393196701604141e-17
12=1.5945166739306712e-15 18=1.7918406246351846e-12 19=-4.211398753503749e-13
20=-2.3825418356141517e-13 21=-1.1324465657233945e-12 36=-1.4817834260174277e-14
37=-1.7161630823271623e-13 38=1.2389875991446007e-12 39=-1.05255345665171e-12
45=-1.7770227903750102e-12 46=5.927561835830911e-13 47=-1.0007334155831853e-12
48=2.1850000223751048e-12 99=4.346766683332144e-16 100=-7.514247720164767e-17
101=1.4927520894748663e-18 102=-3.610269432210416e-16 108=-7.40002948678505e-17
109=7.824118406801756e-16 110=-8.081351474037695e-17 111=-6.275980310719481e-16
117=-1.2936852620209194e-19 118=-7.936055261554064e-17 119=6.023111280959586e-16
120=-5.228212069542159e-16 126=-3.6054700493916177e-16 127=-6.279088108629872e-16
128=-5.229903654450565e-16 129=1.5114461812472053e-15 198=-1.42 199=-0.12 200=-0.25 201=1.3
202=-0.12 203=-1.42 204=-0.12 205=-0.25 206=-0.25 208=1.3 209=0.6794650684594763
",
        "
0=-0.0013333333333332852 2=0.0011428571428571427 3=-0.0006800000000340001
4=0.0013333333318272479 5=-0.0011428571429787475 6=0.0002800000001020516 7=0.0005200000001537568
8=-0.00011999999859416632 10=-7.606654108732689e-16 13=-7.466703627039033e-16
14=-8.75813800903148e-17 15=8.97295957847805e-16 16=6.826945788831727e-17
17=6.293517379313647e-16 18=0.4444444444444444 22=-0.4444444444444444 38=0.5714285714285714
41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001 52=-0.020000000001
53=-0.020000000001 54=-0.4444444444444444 55=-4.211398753503749e-13 58=0.44444444444623626
59=-2.3825418356141517e-13 60=-1.3244656572339445e-13 62=-1e-12 64=-1.7161630823271623e-13
65=-0.5714285714285714 67=-1.4817834260174277e-14 68=0.5714285714298103
69=-5.1819729349132815e-14 70=-1.0006016051110074e-12 73=5.927561835830911e-13
75=-0.020000000001 76=-7.770227903750103e-13 77=3.1171939182802327e-19 78=0.06000000000318427
79=-0.020000000001 80=-0.020000000001 84=-0.020000000001 86=-1.0006016051110074e-12
87=-0.020000000001 88=0.0400000000030006 93=-0.020000000001 94=-1e-12 96=-0.020000000001
98=0.040000000003 109=7.824118406801756e-16 112=-7.40002948678505e-17 113=-8.081351474037695e-17
114=-6.275980310719481e-16 136=-7.514247720164767e-17 139=4.353888083571872e-16
140=1.4927520894748663e-18 141=-3.9007025687045254e-19 143=-3.613490129881439e-16
145=-7.936055261554064e-17 148=-1.2936852620209194e-19 149=6.005308476256844e-16
150=-5.848864841209097e-19 151=-5.204560399998208e-16 154=-6.279088108629872e-16
157=8.986802500933361e-20 158=-7.540449749614797e-19 159=6.285729878129394e-16
167=-5.204560399998208e-16 169=5.204560399998208e-16 175=-3.613490129881439e-16
179=3.613490129881439e-16 198=-1.42 199=-0.12 200=-0.25 201=1.3 202=-0.111 203=-1.411 204=-0.127
205=-0.25 206=-0.25 207=-0.002 208=1.303 209=0.6794650684594763
",
        // Bias 1, NMOS then PMOS, each with and without the body network (off first).
        "
0=3.9380587891035225e-10 2=-3.929439290727579e-10 3=-8.619498375944471e-13
9=4.942503741725984e-16 10=7.150380117649948e-16 11=-5.395468173402332e-17
12=-1.15533370420357e-15 18=4.537944562307984e-10 19=1.098191624411239e-08
20=-1.3872781385309806e-08 21=2.437070684966617e-09 36=-4.527944499678906e-10
37=-1.098191623908343e-08 38=1.3873784051210151e-08 39=-2.439073362158831e-09
45=-1.0000062629077992e-12 46=-5.028960424801529e-18 47=-1.0026659003458276e-12
48=2.0026771922140515e-12 99=7.117507353956142e-16 100=-2.992733238153164e-16
101=3.5482566332772247e-17 102=-4.4795997791307e-16 108=-2.705104688585348e-16
109=9.66509485862877e-16 110=-3.2893002207320944e-16 111=-3.6706899493113284e-16
117=-4.0796019304445913e-19 118=-3.1338364485984955e-16 119=8.894355243877746e-16
120=-5.756439193348806e-16 126=-4.4083230634403497e-16 127=-3.538525171877111e-16
128=-5.959880686473374e-16 129=1.3906728921790835e-15 198=-0.7799999999999999 199=-0.08 200=0.35
201=0.7 202=-0.08 203=-0.7799999999999999 204=-0.08 205=0.35 206=0.35 208=0.7
209=0.769241494541277
",
        "
0=0.0013333333333333344 2=-0.0011428571428571427 3=0.0006800000000340001
4=-0.0013333329395364554 5=0.0011428567499202306 6=-0.00028000000001399984
7=-0.0005200000001139074 8=0.00011999999923394046 10=7.150380117649948e-16
13=4.902750967402162e-16 14=-5.000565045661551e-17 15=-7.059085951499601e-16
16=-5.029995488261892e-17 17=-3.990989080160164e-16 18=0.4444444444444444 22=-0.4444444444444444
38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001
52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444 55=1.098191624411239e-08
58=0.44444444489823887 59=-1.3872781385309806e-08 60=2.4380706849666192e-09
62=-1.0000000000030676e-12 64=-1.098191623908343e-08 65=-0.5714285714285714
67=-4.527944499678906e-10 68=0.571428585302355 69=-2.4380706838216325e-09
70=-1.0021724348933596e-12 73=-5.028960424801529e-18 75=-0.020000000001 76=-6.26290545569477e-18
77=1.2436852629759165e-17 78=0.060000000003 79=-0.020000000001 80=-0.020000000001
84=-0.020000000001 86=-1.0021724348933596e-12 87=-0.020000000001 88=0.040000000003002176
93=-0.020000000001 94=-1.0000000000030676e-12 96=-0.020000000001 98=0.040000000003
109=9.66509485862877e-16 112=-2.705104688585348e-16 113=-3.2893002207320944e-16
114=-3.6706899493113284e-16 136=-2.992733238153164e-16 139=7.130162580125656e-16
140=3.5482566332772247e-17 141=-6.894297331600139e-18 143=-4.423312031984213e-16
145=-3.1338364485984955e-16 148=-4.0796019304445913e-19 149=8.871037615811809e-16
150=-1.0328336513819557e-17 151=-5.629838200144673e-16 154=-3.538525171877111e-16
157=2.333742374349484e-19 158=-3.067248582627649e-17 159=3.8429162877655265e-16
167=-5.629838200144673e-16 169=5.629838200144673e-16 175=-4.423312031984213e-16
179=4.423312031984213e-16 198=-0.7799999999999999 199=-0.08 200=0.35 201=0.7
202=-0.07100000000000001 203=-0.7709999999999999 204=-0.08700000000000001 205=0.35 206=0.35
207=-0.002 208=0.703 209=0.769241494541277
",
        "
0=-3.0500497714438577e-09 2=3.0491882351940628e-09 3=8.615362497926367e-13
9=-4.030553804817507e-16 10=-1.2349289692805099e-15 11=-4.301468448143827e-18
12=1.6422858182104044e-15 18=4.205543148364649e-09 19=4.6185803627916735e-08
20=-6.311603142584478e-08 21=1.2724684649563395e-08 36=-4.204543033980899e-09
37=-4.6185803547725035e-08 38=6.3117033490081e-08 39=-1.2726686908375078e-08
45=-1.0001143837496998e-12 46=-8.019170211685175e-17 47=-1.0020642362293016e-12
48=2.0022588116811184e-12 99=4.979441755327444e-16 100=-1.2433318087023566e-16
101=6.588463741721328e-17 102=-4.39495632079722e-16 108=-7.060692340402943e-17
109=7.751511443810885e-16 110=-1.901024946548671e-16 111=-5.14441726322192e-16
117=-5.983813816323195e-18 118=-1.520497186227859e-16 119=7.127942725622452e-16
120=-5.547607401231361e-16 126=-4.2135343831239174e-16 127=-4.987682448880669e-16
128=-5.885764153245914e-16 129=1.50869809852505e-15 198=-0.7799999999999999 199=-0.08 200=0.35
201=0.7 202=-0.08 203=-0.7799999999999999 204=-0.08 205=0.35 206=0.35 208=0.7
209=0.7210522865919603
",
        "
0=-0.0013333333333333344 2=0.0011428571428571427 3=-0.0006800000000340001
4=0.0013333302832925628 5=-0.0011428540936759218 6=0.000280000000014005 7=0.000520000000113712
8=-0.00011999999923416632 10=-1.2349289692805099e-15 13=-3.9922691897190297e-16
14=-8.024153730952852e-18 15=1.2158520103321908e-15 16=4.72448892354117e-17
17=3.7908314241576323e-16 18=0.4444444444444444 22=-0.4444444444444444 38=0.5714285714285714
41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001 52=-0.020000000001
53=-0.020000000001 54=-0.4444444444444444 55=4.6185803627916735e-08 58=0.44444444864998756
59=-6.311603142584478e-08 60=1.2725684649563401e-08 62=-1.0000000000075298e-12
64=-4.6185803547725035e-08 65=-0.5714285714285714 67=-4.204543033980899e-09
68=0.5714286345456044 69=-1.2725684626780551e-08 70=-1.0018707480603165e-12
73=-8.019170211685175e-17 75=-0.020000000001 76=-1.143837438664271e-16 77=2.173582967147427e-16
78=0.06000000000299998 79=-0.020000000001 80=-0.020000000001 84=-0.020000000001
86=-1.0018707480603165e-12 87=-0.020000000001 88=0.04000000000300187 93=-0.020000000001
94=-1.0000000000075298e-12 96=-0.020000000001 98=0.040000000003 109=7.751511443810885e-16
112=-7.060692340402943e-17 113=-1.901024946548671e-16 114=-5.14441726322192e-16
136=-1.2433318087023566e-16 139=4.991008722993203e-16 140=6.588463741721328e-17
141=-1.4688601376322685e-17 143=-4.259637274699752e-16 145=-1.520497186227859e-16
148=-5.983813816323195e-18 149=7.109092568734276e-16 150=-2.200444611472056e-17
151=-5.308712783195979e-16 154=-4.987682448880669e-16 157=3.453592391007568e-18
158=-5.582012131617573e-17 159=5.511347738132351e-16 167=-5.308712783195979e-16
169=5.308712783195979e-16 175=-4.259637274699752e-16 179=4.259637274699752e-16
198=-0.7799999999999999 199=-0.08 200=0.35 201=0.7 202=-0.07100000000000001
203=-0.7709999999999999 204=-0.08700000000000001 205=0.35 206=0.35 207=-0.002 208=0.703
209=0.7210522865919603
",
        // Bias 2, NMOS then PMOS, each with and without the body network (off first).
        "
0=4.6547135304181745e-05 2=-4.654713525335987e-05 3=-5.0821876378443916e-14
9=-7.173522992054554e-16 10=2.325878943067292e-15 11=-7.813644470117349e-16
12=-8.271621968501018e-16 18=0.0008656222270019892 19=6.909311277244905e-05
20=-0.0009512376336828592 21=1.652229390842089e-05 36=-0.000865622225994887
37=-6.909311277244905e-05 38=0.0009512376347121636 39=-1.6522295944827552e-05
45=-1.0071022139091897e-12 46=-8.820445725423018e-23 47=-1.0293044467489562e-12
48=2.0364066607463507e-12 99=1.6279279839981245e-15 100=-8.60213290710826e-16
101=-3.9410554908181775e-17 102=-7.283041383791167e-16 108=-8.1573876721264e-16
109=1.7293864877448077e-15 110=-7.37844683275816e-16 111=-1.758030372563517e-16
117=3.619675707058904e-16 118=-8.623090738039659e-16 119=1.2204976971214882e-15
120=-7.201561940234126e-16 126=-1.1741567874913751e-15 127=-6.864123230015874e-18
128=-4.432424589374904e-16 129=1.6242633696588814e-15 198=-0.050000000000000044 200=1.35
201=0.050000000000000044 203=-0.050000000000000044 205=1.35 206=1.35 208=0.05
209=0.7530452512346176
",
        "
0=0.0013333333333333344 2=-0.0011428571428571427 3=0.000680000000034 4=-0.001286786198038226
5=0.001096310007610968 6=-0.00028000000001399995 7=-0.000520000000033185
8=0.00011999999996425143 10=2.325878943067292e-15 13=-7.228148217241309e-16
14=-7.772147730555073e-16 15=-7.964234781353674e-16 16=-4.149673956227575e-18
17=-2.527619619605892e-17 18=0.4444444444444444 22=-0.4444444444444444 38=0.5714285714285714
41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001 52=-0.020000000001
53=-0.020000000001 54=-0.4444444444444444 55=6.909311277244905e-05 58=0.4453100666714486
59=-0.0009512376336828592 60=1.65222949155231e-05 62=-1.0092958371007102e-12
64=-6.909311277244905e-05 65=-0.5714285714285714 67=-0.000865622225994887 68=0.5723798090632779
69=-1.65222949155231e-05 70=-1.0237692320748028e-12 73=-8.820445725423018e-23 75=-0.020000000001
76=-7.14379550692842e-21 77=7.271416715306469e-21 78=0.060000000003 79=-0.020000000001
80=-0.020000000001 84=-0.020000000001 86=-1.0237692320748028e-12 87=-0.020000000001
88=0.04000000000302377 93=-0.020000000001 94=-1.0092958371007102e-12 96=-0.020000000001
98=0.040000000003009295 109=1.7293864877448077e-15 112=-8.1573876721264e-16
113=-7.37844683275816e-16 114=-1.758030372563517e-16 136=-8.60213290710826e-16
139=1.631268844063136e-15 140=-3.9410554908181775e-17 141=-1.2302305407906607e-16
143=-6.086219443650621e-16 145=-8.623090738039659e-16 148=3.619675707058904e-16
149=1.217798908107e-15 150=-1.2599322306036292e-16 151=-5.914641819485616e-16
154=-6.864123230015874e-18 157=-5.688757031913243e-16 158=1.5092051202555933e-16
159=4.2481931439578086e-16 167=-5.914641819485616e-16 169=5.914641819485616e-16
175=-6.086219443650621e-16 179=6.086219443650621e-16 198=-0.050000000000000044 200=1.35
201=0.050000000000000044 202=0.009 203=-0.04100000000000004 204=-0.007 205=1.35 206=1.35
207=-0.002 208=0.053000000000000005 209=0.7530452512346176
",
        "
0=-9.565218095236982e-06 2=9.565218044605331e-06 3=5.063165219248574e-14 9=5.150538844386003e-16
10=-2.4871926543932137e-15 11=5.707330544010205e-16 12=1.401405715553593e-15
18=0.00018196457822310043 19=1.6966473148112605e-05 20=-0.00020243984486978915
21=3.5087934985761324e-06 36=-0.00018196457721737552 37=-1.6966473148112605e-05
38=0.0002024398458918512 39=-3.5087955263630932e-06 45=-1.005724901972834e-12
46=-3.0936880977029407e-27 47=-1.0220620588642904e-12 48=2.0277869608371275e-12
99=1.4613191774934952e-15 100=-7.698324173965062e-16 101=5.14919465745001e-17
102=-7.429787066714892e-16 108=-6.382844287691945e-16 109=1.5536249057527917e-15
110=-6.443957333364588e-16 111=-2.709447436471384e-16 117=3.612553822581476e-16
118=-7.725207241627728e-16 119=1.1494287593106145e-15 120=-7.381634174059893e-16
126=-1.1842901309824483e-15 127=-1.127176419351285e-17 128=-5.565249725486559e-16
129=1.7520868677246171e-15 198=-0.050000000000000044 200=1.35 201=0.050000000000000044
203=-0.050000000000000044 205=1.35 206=1.35 208=0.05 209=0.7557004433452273
",
        "
0=-0.0013333333333333344 2=0.0011428571428571427 3=-0.000680000000034 4=0.0013237681152471561
5=-0.0011332919248196775 6=0.00028000000001399995 7=0.00052000000003314
8=-0.00011999999996442699 10=-2.4871926543932137e-15 13=5.201516250051577e-16
14=5.668501496824648e-16 15=1.3727747123609455e-15 16=3.8829047185558055e-18
17=2.353326262609011e-17 18=0.4444444444444444 22=-0.4444444444444444 38=0.5714285714285714
41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001 52=-0.020000000001
53=-0.020000000001 54=-0.4444444444444444 55=1.6966473148112605e-05 58=0.4446264090226692
59=-0.00020243984486978915 60=3.5087945043010344e-06 62=-1.0073896931752198e-12
64=-1.6966473148112605e-05 65=-0.5714285714285714 67=-0.00018196457721737552
68=0.5716310112744593 69=-3.5087945043010344e-06 70=-1.0180893464448262e-12
73=-3.0936880977029407e-27 75=-0.020000000001 76=-4.0732577904333722e-25
77=4.1137710984895867e-25 78=0.060000000003 79=-0.020000000001 80=-0.020000000001
84=-0.020000000001 86=-1.0180893464448262e-12 87=-0.020000000001 88=0.04000000000301809
93=-0.020000000001 94=-1.0073896931752198e-12 96=-0.020000000001 98=0.04000000000300739
109=1.5536249057527917e-15 112=-6.382844287691945e-16 113=-6.443957333364588e-16
114=-2.709447436471384e-16 136=-7.698324173965062e-16 139=1.463979586451285e-15
140=5.14919465745001e-17 141=-1.7789024574809804e-16 143=-5.67748869881181e-16
145=-7.725207241627728e-16 148=3.612553822581476e-16 149=1.1472998534764212e-15
150=-1.82396317653036e-16 151=-5.5363819391876e-16 154=-1.127176419351285e-17
157=-6.192016700590572e-16 158=-7.578727957025628e-19 159=6.312313070482726e-16
167=-5.5363819391876e-16 169=5.5363819391876e-16 175=-5.67748869881181e-16
179=5.67748869881181e-16 198=-0.050000000000000044 200=1.35 201=0.050000000000000044 202=0.009
203=-0.04100000000000004 204=-0.007 205=1.35 206=1.35 207=-0.002 208=0.053000000000000005
209=0.7557004433452273
",
        // Bias 3, NMOS then PMOS, each with and without the body network (off first).
        "
0=0.00012016747888797115 2=-0.0001201662175726102 3=-1.2613153609294633e-09
9=6.248017160722904e-16 10=1.4861684674692054e-15 11=-4.617618140432384e-16
12=-1.6492083694982574e-15 18=2.7543200822121194e-05 19=0.00046855316947669686
20=-0.0005737504216604171 21=7.765405136159908e-05 36=-2.7529480632194438e-05
37=-0.00046855286747285837 38=0.0005737362509776464 39=-7.765390287259355e-05
45=-1.3720189926756837e-08 46=-3.0200383848444696e-10 47=1.4170682770763953e-08
48=-1.4848900552266905e-10 99=6.371632009977439e-16 100=-5.778245561313304e-16
101=3.6470758393783794e-16 102=-4.240462288042514e-16 108=-2.702905143621776e-16
109=1.51032946640338e-15 110=-1.0225136358946681e-15 111=-2.1752531614653425e-16
117=-5.097746505683574e-19 118=-7.309834688732767e-16 119=1.3765675182887984e-15
120=-6.450742747649533e-16 126=-3.6636291198499795e-16 127=-2.0152144139877298e-16
128=-7.187614663319684e-16 129=1.2866458197157392e-15 198=-1.5 199=-0.1 200=1.1 201=1.4 202=-0.1
203=-1.5 204=-0.1 205=1.1 206=1.1 208=1.4 209=0.7724698740017751
",
        "
0=0.0013333333333332852 2=-0.0011428571428571427 3=0.0006800000000340001
4=-0.0012131658544543137 5=0.0010226909252915419 6=-0.0002800012597273706
7=-0.0005200000001339401 8=0.00011999999851394046 10=1.4861684674692054e-15
13=6.215005343571117e-16 14=-4.578586184225613e-16 15=-9.004904033098599e-16
16=-6.149417304639195e-17 17=-6.87825807047504e-16 18=0.4444444444444444 22=-0.4444444444444444
38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001
52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444 55=0.00046855316947669686
58=0.4444719876452665 59=-0.0005737504216604171 60=7.765405236159908e-05 62=-1e-12
64=-0.00046855286747285837 65=-0.5714285714285714 67=-2.7529480632194438e-05
68=0.5720023076795488 69=-7.765390187112091e-05 70=-1.0011944821783043e-12
73=-3.0200383848444696e-10 75=-0.020000000001 76=-1.3719189926756837e-08
77=1.417168424340926e-08 78=0.05999999985250952 79=-0.020000000001 80=-0.020000000001
84=-0.020000000001 86=-1.0011944821783043e-12 87=-0.020000000001 88=0.04000000000300119
93=-0.020000000001 94=-1e-12 96=-0.020000000001 98=0.040000000003 109=1.51032946640338e-15
112=-2.702905143621776e-16 113=-1.0225136358946681e-15 114=-2.1752531614653425e-16
136=-5.778245561313304e-16 139=6.378607061321713e-16 140=3.6470758393783794e-16
141=-5.759665102277927e-17 143=-3.671470829158997e-16 145=-7.309834688732767e-16
148=-5.097746505683574e-19 149=1.3743149768295494e-15 150=-8.634638284757751e-17
151=-5.564753504581268e-16 154=-2.0152144139877298e-16 157=8.666579647425693e-20
158=-1.600335744145925e-16 159=3.614683500168912e-16 167=-5.564753504581268e-16
169=5.564753504581268e-16 175=-3.671470829158997e-16 179=3.671470829158997e-16 198=-1.5 199=-0.1
200=1.1 201=1.4 202=-0.09100000000000001 203=-1.4909999999999999 204=-0.10700000000000001
205=1.1 206=1.1 207=-0.002 208=1.4029999999999998 209=0.7724698740017751
",
        "
0=-3.330176898094048e-05 2=3.33017600811863e-05 3=8.899754123852325e-12 9=-4.860798131992772e-16
10=-2.0296031137113487e-15 11=3.331257201956168e-16 12=2.182557206715009e-15
18=1.3135574610736617e-05 19=0.0001446830225468124 20=-0.00018162441974994877
21=2.380582259239975e-05 36=-1.3135511939596799e-05 37=-0.00014468303390089907
38=0.00018162437285607983 39=-2.3805827015583955e-05 45=-6.267113981814905e-11
46=1.1354086666404268e-11 47=4.689386894912278e-11 48=4.423184202622005e-12
99=4.012743518641134e-16 100=-4.413050103553727e-16 101=4.791206704140594e-16
102=-4.3909001192280014e-16 108=-2.3100261557622656e-17 109=1.309933210859829e-15
110=-9.465323164023983e-16 111=-3.4030063289980803e-16 117=-4.619954677554584e-17
118=-6.268459679018408e-16 119=1.3272955650741369e-15 120=-6.542500503967502e-16
126=-3.3197454353094493e-16 127=-2.417822326026153e-16 128=-8.598839190857981e-16
129=1.4336406952193584e-15 198=-1.5 199=-0.1 200=1.1 201=1.4 202=-0.1 203=-1.5 204=-0.1 205=1.1
206=1.1 208=1.4 209=0.6664289856340775
",
        "
0=-0.0013333333333332852 2=0.0011428571428571427 3=-0.0006800000000340001
4=0.0013000315643613447 5=-0.0011095553827829647 6=0.00028000000731218805
7=0.0005200000001337406 8=-0.00011999999851416632 10=-2.0296031137113487e-15
13=-4.828863989489555e-16 14=3.294401945437131e-16 15=1.4672300155362643e-15
16=5.780924380867137e-17 17=6.580100587716554e-16 18=0.4444444444444444 22=-0.4444444444444444
38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001
52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444 55=0.0001446830225468124
58=0.4444575800190551 59=-0.00018162441974994877 60=2.380582359239975e-05 62=-1e-12
64=-0.00014468303390089907 65=-0.5714285714285714 67=-1.3135511939596799e-05
68=0.5716101958014272 69=-2.3805826014290096e-05 70=-1.001060873034106e-12
73=1.1354086666404268e-11 75=-0.020000000001 76=-6.167113981814905e-11 77=4.789516280699641e-11
78=0.06000000000542189 79=-0.020000000001 80=-0.020000000001 84=-0.020000000001
86=-1.001060873034106e-12 87=-0.020000000001 88=0.04000000000300106 93=-0.020000000001 94=-1e-12
96=-0.020000000001 98=0.040000000003 109=1.309933210859829e-15 112=-2.3100261557622656e-17
113=-9.465323164023983e-16 114=-3.4030063289980803e-16 136=-4.413050103553727e-16
139=4.01950685800594e-16 140=4.791206704140594e-16 141=-8.460405132633442e-17
143=-3.5516229453294634e-16 145=-6.268459679018408e-16 148=-4.619954677554584e-17
149=1.3254641811496615e-15 150=-1.2682916737056024e-16 151=-5.255894991017146e-16
154=-2.417822326026153e-16 157=2.2511417065520807e-17 158=-3.3246303605960815e-16
159=5.517338515967027e-16 167=-5.255894991017146e-16 169=5.255894991017146e-16
175=-3.5516229453294634e-16 179=3.5516229453294634e-16 198=-1.5 199=-0.1 200=1.1 201=1.4
202=-0.09100000000000001 203=-1.4909999999999999 204=-0.10700000000000001 205=1.1 206=1.1
207=-0.002 208=1.4029999999999998 209=0.6664289856340775
",
        // Bias 4, NMOS then PMOS, each with and without the body network (off first).
        "
0=0.0004936750961349261 2=-0.0004936468057001126 3=-2.8290434813612584e-08
9=5.096422467714096e-16 10=2.5077605080898706e-15 11=-8.625815595857852e-16
12=-2.154821195275495e-15 18=4.998023967561072e-05 19=0.0005583248605076066
20=-0.0006830609540224013 21=7.475585383918402e-05 36=-4.974806058853275e-05
37=-0.0005583410056749772 38=0.000682843935299006 39=-7.475486903549619e-05
45=-2.3217908707796473e-07 46=1.6145167370541187e-08 47=2.1701872339525063e-07
48=-9.84803687827093e-10 99=6.010837925394314e-16 100=-5.933285442478381e-16
101=3.722529068038931e-16 102=-3.8000815509548646e-16 108=-2.694012242168937e-16
109=1.5476995961409654e-15 110=-1.0787232469722407e-15 111=-1.9957512495183104e-16
117=-1.1511416230645343e-18 118=-7.541345436028404e-16 119=1.3326338740260382e-15
120=-5.773481888001332e-16 126=-3.305314266994731e-16 127=-2.0023650829028715e-16
128=-6.261635338576907e-16 129=1.156931468847451e-15 198=-2.05 199=-0.3 200=1.8 201=1.75
202=-0.3 203=-2.05 204=-0.3 205=1.8 206=1.8 208=1.75 209=0.8056794600977383
",
        "
0=0.0013333333333332852 2=-0.0011428571428571427 3=0.0006800000000340005
4=-0.0008396582372073589 5=0.0006492103371640302 6=-0.00028002828809677477
7=-0.0005200000003339802 8=0.00011999999796394076 10=2.5077605080898706e-15
13=5.066640705599146e-16 14=-8.590637669194807e-16 15=-1.1090340660598177e-15
16=-1.6703143369825744e-16 17=-8.792953119722293e-16 18=0.4444444444444444
22=-0.4444444444444444 38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003
51=-0.020000000001 52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444
55=0.0005583248605076066 58=0.44449442468412004 59=-0.0006830609540224013
60=7.475585483918402e-05 62=-1e-12 64=-0.0005583410056749772 65=-0.5714285714285714
67=-4.974806058853275e-05 68=0.5721114153638704 69=-7.475486803549247e-05
70=-1.00000301653745e-12 73=1.6145167370541187e-08 75=-0.020000000001 76=-2.3217808707796472e-07
77=2.1701972339896964e-07 78=0.059999999016196306 79=-0.020000000001 80=-0.020000000001
84=-0.020000000001 86=-1.00000301653745e-12 87=-0.020000000001 88=0.040000000003
93=-0.020000000001 94=-1e-12 96=-0.020000000001 98=0.040000000003 109=1.5476995961409654e-15
112=-2.694012242168937e-16 113=-1.0787232469722407e-15 114=-1.9957512495183104e-16
136=-5.933285442478381e-16 139=6.015794382372916e-16 140=3.722529068038931e-16
141=-4.934730196310097e-17 143=-3.311564988302457e-16 145=-7.541345436028404e-16
148=-1.1511416230645343e-18 149=1.3309822730939253e-15 150=-7.397921810702542e-17
151=-5.017173697609948e-16 154=-2.0023650829028715e-16 157=1.2942643291239699e-19
158=-1.2279456316458278e-16 159=3.2290164502195753e-16 167=-5.017173697609948e-16
169=5.017173697609948e-16 175=-3.311564988302457e-16 179=3.311564988302457e-16 198=-2.05
199=-0.3 200=1.8 201=1.75 202=-0.291 203=-2.041 204=-0.307 205=1.8 206=1.8 207=-0.002 208=1.753
209=0.8056794600977383
",
        "
0=-0.00018857700857593767 2=0.0001885769864828912 3=2.2093046427134405e-11
9=-3.8579540496397017e-16 10=-3.0197697126485916e-15 11=6.754272073842825e-16
12=2.7301379102282796e-15 18=3.9441535695186266e-05 19=0.00025275862913586754
20=-0.00033029269099116526 21=3.809252616011149e-05 36=-3.944134319149957e-05
37=-0.00025275871581399646 38=0.0003302925937869435 39=-3.8092534781447486e-05
45=-1.9250368669295823e-10 46=8.667812894722814e-11 47=9.720422175497695e-11
48=8.621335990753142e-12 99=3.6777340646454294e-16 100=-4.586516124761469e-16
101=4.782468794874191e-16 102=-3.8736867347581514e-16 108=-2.137429769121184e-17
109=1.3398549447952294e-15 110=-9.889758260168523e-16 111=-3.2950482108716535e-16
117=-4.853178557044638e-17 118=-6.481748856948393e-16 119=1.2800481341205178e-15
120=-5.833414628552321e-16 126=-2.9786732320288477e-16 127=-2.3302844662424345e-16
128=-7.693191875910844e-16 129=1.3002149574182127e-15 198=-2.05 199=-0.3 200=1.8 201=1.75
202=-0.3 203=-2.05 204=-0.3 205=1.8 206=1.8 208=1.75 209=0.6773352201734779
",
        "
0=-0.0013333333333332852 2=0.0011428571428571427 3=-0.0006800000000340005
4=0.0011447563247663475 5=-0.0009542801563812515 6=0.00028000001975543544
7=0.0005200000003337782 8=-0.00011999999796416661 10=-3.0197697126485916e-15
13=-3.8291925659724055e-16 14=6.720627894545611e-16 15=1.729346335914474e-15
16=1.5816280008982124e-16 17=8.431170437869758e-16 18=0.4444444444444444 22=-0.4444444444444444
38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001
52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444 55=0.00025275862913586754
58=0.4444838859801396 59=-0.00033029269099116526 60=3.8092527160111496e-05 62=-1e-12
64=-0.00025275871581399646 65=-0.5714285714285714 67=-3.944134319149957e-05
68=0.5717588640223583 69=-3.809253378144304e-05 70=-1.000003648753112e-12
73=8.667812894722814e-11 75=-0.020000000001 76=-1.9150368669295823e-10 77=9.820422620505513e-11
78=0.06000000000962133 79=-0.020000000001 80=-0.020000000001 84=-0.020000000001
86=-1.000003648753112e-12 87=-0.020000000001 88=0.040000000003 93=-0.020000000001 94=-1e-12
96=-0.020000000001 98=0.040000000003 109=1.3398549447952294e-15 112=-2.137429769121184e-17
113=-9.889758260168523e-16 114=-3.2950482108716535e-16 136=-4.586516124761469e-16
139=3.6826633355217275e-16 140=4.782468794874191e-16 141=-6.80429030139934e-17
143=-3.198186975494516e-16 145=-6.481748856948393e-16 148=-4.853178557044638e-17
149=1.2786378745344382e-15 150=-1.0200421347256177e-16 151=-4.799269897965907e-16
154=-2.3302844662424345e-16 157=2.1458447258937038e-17 158=-2.879819382084143e-16
159=4.995519375737207e-16 167=-4.799269897965907e-16 169=4.799269897965907e-16
175=-3.198186975494516e-16 179=3.198186975494516e-16 198=-2.05 199=-0.3 200=1.8 201=1.75
202=-0.291 203=-2.041 204=-0.307 205=1.8 206=1.8 207=-0.002 208=1.753 209=0.6773352201734779
",
        // Bias 5, NMOS then PMOS, each with and without the body network (off first).
        "
0=0.00025607892110121594 2=-0.00025607891919917654 3=-1.9020393984765295e-12
9=1.4983586759101664e-16 10=2.388817182088971e-15 11=-4.738778718587831e-16
12=-2.0647751778212045e-15 18=6.209953355754177e-05 19=0.0005039923679381374
20=-0.0006246867077047067 21=5.8594806209027504e-05 36=-6.209953255754127e-05
37=-0.0005039923679381372 38=0.000624686708704706 39=-5.8594808209027476e-05
45=-1.0000005000143295e-12 46=-2.5682296788456047e-19 47=-9.999992109422292e-13
48=1.999999967779527e-12 99=6.600281336845343e-16 100=-5.944098883742732e-16
101=3.5877148708234734e-16 102=-4.243897323926085e-16 108=-2.7253054916687583e-16
109=1.5341767799545265e-15 110=-1.0608068628881986e-15 111=-2.0083936789945199e-16
117=-2.7820537515058005e-19 118=-7.494214052406385e-16 119=1.255605144464268e-15
120=-5.059055338484789e-16 126=-3.8721937914250787e-16 127=-1.9034548633961502e-16
128=-5.535697686584169e-16 129=1.1311346341405398e-15 198=-1.2999999999999998 199=-0.6 200=1.5
201=0.7 202=-0.6 203=-1.2999999999999998 204=-0.6 205=1.5 206=1.5 208=0.7 209=0.8515210371849058
",
        "
0=0.0013333333333333344 2=-0.0011428571428571427 3=0.0006800000000340005
4=-0.0010772544122411186 5=0.0008867782236649662 6=-0.00028000000001400044
7=-0.0005200000006339803 8=0.00011999999871394076 10=2.388817182088971e-15
13=1.4638474950569932e-16 14=-4.707699643586562e-16 15=-1.1434111321628306e-15
16=-3.0825546211438826e-16 17=-6.127653729587951e-16 18=0.4444444444444444
22=-0.4444444444444444 38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003
51=-0.020000000001 52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444
55=0.0005039923679381374 58=0.44450654397800193 59=-0.0006246867077047067
60=5.859480720902751e-05 62=-1e-12 64=-0.0005039923679381372 65=-0.5714285714285714
67=-6.209953255754127e-05 68=0.572053258137276 69=-5.859480720902747e-05
70=-1.0000000003828267e-12 73=-2.5682296788456047e-19 75=-0.020000000001
76=-5.000143296235043e-19 77=7.895297478226324e-19 78=0.060000000003 79=-0.020000000001
80=-0.020000000001 84=-0.020000000001 86=-1.0000000003828267e-12 87=-0.020000000001
88=0.040000000003 93=-0.020000000001 94=-1e-12 96=-0.020000000001 98=0.040000000003
109=1.5341767799545265e-15 112=-2.7253054916687583e-16 113=-1.0608068628881986e-15
114=-2.0083936789945199e-16 136=-5.944098883742732e-16 139=6.608342318992952e-16
140=3.5877148708234734e-16 141=-4.133475886523355e-17 143=-3.838610717421359e-16
145=-7.494214052406385e-16 148=-2.7820537515058005e-19 149=1.2544718410186515e-15
150=-6.135135543611623e-17 151=-4.4342087496674617e-16 154=-1.9034548633961502e-16
157=-4.164405615132916e-18 158=-1.0901559024605397e-16 159=3.035254822008019e-16
167=-4.4342087496674617e-16 169=4.4342087496674617e-16 175=-3.838610717421359e-16
179=3.838610717421359e-16 198=-1.2999999999999998 199=-0.6 200=1.5 201=0.7 202=-0.591 203=-1.291
204=-0.607 205=1.5 206=1.5 207=-0.002 208=0.703 209=0.8515210371849058
",
        "
0=-7.525323806007895e-05 2=7.525323615846757e-05 3=1.90161136648311e-12 9=-2.305213357768557e-16
10=-2.743609859068428e-15 11=2.684789968502237e-16 12=2.70565219799506e-15
18=3.626716598104026e-05 19=0.000176708602773334 20=-0.00023222421451076064
21=1.924844575638639e-05 36=-3.626716498104026e-05 37=-0.000176708602773334
38=0.00023222421551076064 39=-1.924844775638639e-05 45=-1.0000000000610599e-12
46=8.259762505735287e-24 47=-1.0000000008450952e-12 48=2.0000000008978956e-12
99=4.2810484053858414e-16 100=-4.615959537561726e-16 101=4.545769947052896e-16
102=-4.210858814877011e-16 108=-2.5336475018116045e-17 109=1.3260177118777838e-15
110=-9.609138478614022e-16 111=-3.3976738899826564e-16 117=-4.6501874542483514e-17
118=-6.433625090711922e-16 119=1.1947532992290746e-15 120=-5.048889156153989e-16
126=-3.562664909779846e-16 127=-2.2105924905041891e-16 128=-6.88416446072962e-16
129=1.2657421861013655e-15 198=-1.2999999999999998 199=-0.6 200=1.5 201=0.7 202=-0.6
203=-1.2999999999999998 204=-0.6 205=1.5 206=1.5 208=0.7 209=0.8148048173942697
",
        "
0=-0.0013333333333333344 2=0.0011428571428571427 3=-0.0006800000000340005
4=0.0012580800952822551 5=-0.001067603906705675 6=0.0002800000000140003 7=0.0005200000006337784
8=-0.00011999999871416661 10=-2.743609859068428e-15 13=-2.271834377392923e-16
14=2.6547399832047137e-16 15=1.8258606137746954e-15 16=2.9405571818567876e-16
17=5.854029665268747e-16 18=0.4444444444444444 22=-0.4444444444444444 38=0.5714285714285714
41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001 52=-0.020000000001
53=-0.020000000001 54=-0.4444444444444444 55=0.000176708602773334 58=0.44448071161042546
59=-0.00023222421451076064 60=1.924844675638639e-05 62=-1e-12 64=-0.000176708602773334
65=-0.5714285714285714 67=-3.626716498104026e-05 68=0.5716607956440821 69=-1.924844675638639e-05
70=-1.00000000073598e-12 73=8.259762505735287e-24 75=-0.020000000001 76=-6.105980549964964e-23
77=5.251786641360746e-23 78=0.060000000003 79=-0.020000000001 80=-0.020000000001
84=-0.020000000001 86=-1.00000000073598e-12 87=-0.020000000001 88=0.040000000003
93=-0.020000000001 94=-1e-12 96=-0.020000000001 98=0.040000000003 109=1.3260177118777838e-15
112=-2.5336475018116045e-17 113=-9.609138478614022e-16 114=-3.3976738899826564e-16
136=-4.615959537561726e-16 139=4.2887674086658675e-16 140=4.545769947052896e-16
141=-5.059387338793591e-17 143=-3.712639084277678e-16 145=-6.433625090711922e-16
148=-4.6501874542483514e-17 149=1.1937330455531004e-15 150=-7.509270392739313e-17
151=-4.2877595801203154e-16 154=-2.2105924905041891e-16 157=1.4225517121780582e-17
158=-2.5862023438495627e-16 159=4.654539663135946e-16 167=-4.2877595801203154e-16
169=4.2877595801203154e-16 175=-3.712639084277678e-16 179=3.712639084277678e-16
198=-1.2999999999999998 199=-0.6 200=1.5 201=0.7 202=-0.591 203=-1.291 204=-0.607 205=1.5
206=1.5 207=-0.002 208=0.703 209=0.8148048173942697
",
        // Bias 6, NMOS then PMOS, each with and without the body network (off first).
        "
0=-0.00025635093534535653 2=0.00025635093624738395 3=-9.020274199330728e-13
9=-6.852926575166283e-16 10=2.2491218247876112e-15 11=-1.1699969758357452e-16
12=-1.4468294696874085e-15 18=0.000650748784820965 19=-0.0004961951541329221
20=-6.983162329052267e-05 21=-8.472200739752029e-05 36=-0.0006507487838206087
37=0.0004961951541329223 38=6.983162429052316e-05 39=8.472200539716342e-05
45=-1.0003562151203838e-12 46=-1.7018174113624148e-19 47=-1.0000004883693463e-12
48=2.000356873671471e-12 99=1.4071198038329603e-15 100=-7.513458994031861e-16
101=4.212088689886113e-18 102=-6.599859931196602e-16 108=-1.065629507351717e-15
109=1.5461751625299338e-15 110=-2.8101748318292333e-16 111=-1.9952817199529344e-16
117=3.725077035164824e-16 118=-6.000765530279141e-16 119=7.097193019287185e-16
120=-4.821504524172868e-16 126=-7.139979999977256e-16 127=-1.947527100988337e-16
128=-4.329139074356813e-16 129=1.3416646175322407e-15 198=-0.15000000000000002 199=-0.75
200=0.85 201=-0.6 202=-0.75 203=-0.15000000000000002 204=-0.75 205=0.85 206=0.85 208=-0.6
209=0.7826477270639607
",
        "
0=0.0013333333333333344 2=-0.0011428571428571427 3=0.0006800000000340005
4=-0.0015896842686876948 5=0.0013992080791115267 6=-0.0002800000000140004
7=-0.0005200000007839803 8=0.00011999999986395637 10=2.2491218247876112e-15
13=-6.904488222086583e-16 14=-1.1404867760476397e-16 15=-9.872014357216358e-16
16=-3.7304938130345463e-16 17=-8.437350794909853e-17 18=0.4444444444444444
22=-0.4444444444444444 38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003
51=-0.020000000001 52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444
55=-0.0004961951541329221 58=0.4450951932292655 59=-6.983162329052267e-05
60=-8.472200639716338e-05 62=-1.0004671464233373e-12 64=0.0004961951541329223
65=-0.5714285714285714 67=-0.0006507487838206087 68=0.5714984030528619 69=8.472200639716342e-05
70=-1.0000000000043126e-12 73=-1.7018174113624148e-19 75=-0.020000000001
76=6.941554898754332e-19 77=-4.883640292172817e-19 78=0.060000000003 79=-0.020000000001
80=-0.020000000001 84=-0.020000000001 86=-1.0000000000043126e-12 87=-0.020000000001
88=0.040000000003 93=-0.020000000001 94=-1.0004671464233373e-12 96=-0.020000000001
98=0.04000000000300047 109=1.5461751625299338e-15 112=-1.065629507351717e-15
113=-2.8101748318292333e-16 114=-1.9952817199529344e-16 136=-7.513458994031861e-16
139=1.4099308119736782e-15 140=4.212088689886113e-18 141=-8.848085701179425e-17
143=-5.743161442485839e-16 145=-6.000765530279141e-16 148=3.725077035164824e-16
149=7.087535642513498e-16 150=-6.009272856285153e-17 151=-4.2109198617706655e-16
154=-1.947527100988337e-16 157=-1.4249286388985971e-16 158=-1.0856183581245991e-17
159=3.4810175756993943e-16 167=-4.2109198617706655e-16 169=4.2109198617706655e-16
175=-5.743161442485839e-16 179=5.743161442485839e-16 198=-0.15000000000000002 199=-0.75 200=0.85
201=-0.6 202=-0.741 203=-0.14100000000000001 204=-0.757 205=0.85 206=0.85 207=-0.002 208=-0.597
209=0.7826477270639607
",
        "
0=7.332896217738494e-05 2=-7.332896307898447e-05 3=9.01599528818229e-13 9=4.829205834651947e-16
10=-2.5311252145201705e-15 11=1.6921974739281645e-17 12=2.0312826563156942e-15
18=0.00024004876564436332 19=-0.0001686343102189111 20=-4.3118155760300236e-05
21=-2.829629966515198e-05 36=-0.0002400487646440276 37=0.0001686343102189111
38=4.311815676030024e-05 39=2.829629766481624e-05 45=-1.0003357442195879e-12
46=1.0593475695640765e-23 47=-1.0000000000589142e-12 48=2.000335744267909e-12
99=1.3494429035289929e-15 100=-6.452016636714098e-16 101=-4.205868982349015e-17
102=-6.621825500340929e-16 108=-9.871144677387592e-16 109=1.3415903314885834e-15
110=-3.655888951093352e-17 111=-3.1791697423889073e-16 117=4.83202480843954e-16
118=-4.680296600501005e-16 119=4.786603385282565e-16 120=-4.9383315932211e-16
126=-8.455309166341877e-16 127=-2.283590077670731e-16 128=-4.000427591938329e-16
129=1.4739326835950935e-15 198=-0.15000000000000002 199=-0.75 200=0.85 201=-0.6 202=-0.75
203=-0.15000000000000002 204=-0.75 205=0.85 206=0.85 208=-0.6 209=0.7456318835858409
",
        "
0=-0.0013333333333333344 2=0.0011428571428571427 3=-0.0006800000000340005
4=0.0014066622955197228 5=-0.001216186105943127 6=0.0002800000000140003 7=0.0005200000007837783
8=-0.0001199999998641819 10=-2.5311252145201705e-15 13=4.877709826641196e-16
14=1.405963704055182e-17 15=1.5935900483043308e-15 16=3.568131159450543e-16
17=7.88914305661139e-17 18=0.4444444444444444 22=-0.4444444444444444 38=0.5714285714285714
41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001 52=-0.020000000001
53=-0.020000000001 54=-0.4444444444444444 55=-0.0001686343102189111 58=0.44468449321008885
59=-4.3118155760300236e-05 60=-2.8296298664816238e-05 62=-1.0004333780794027e-12
64=0.0001686343102189111 65=-0.5714285714285714 67=-0.0002400487646440276 68=0.5714716895853317
69=2.8296298664816238e-05 70=-1.0000000000104526e-12 73=1.0593475695640765e-23
75=-0.020000000001 76=3.4300448864166524e-23 77=-4.6166076540537415e-23 78=0.060000000003
79=-0.020000000001 80=-0.020000000001 84=-0.020000000001 86=-1.0000000000104526e-12
87=-0.020000000001 88=0.040000000003 93=-0.020000000001 94=-1.0004333780794027e-12
96=-0.020000000001 98=0.04000000000300043 109=1.3415903314885834e-15 112=-9.871144677387592e-16
113=-3.655888951093352e-17 114=-3.1791697423889073e-16 136=-6.452016636714098e-16
139=1.3517440535582674e-15 140=-4.205868982349015e-17 141=-1.2439749870824586e-16
143=-5.400862013551215e-16 145=-4.680296600501005e-16 148=4.83202480843954e-16
149=4.77773399962824e-16 150=-8.448384194949129e-17 151=-4.084623788071862e-16
154=-2.283590077670731e-16 157=-3.077458653083408e-16 158=9.306558178785856e-18
159=5.267983148966281e-16 167=-4.084623788071862e-16 169=4.084623788071862e-16
175=-5.400862013551215e-16 179=5.400862013551215e-16 198=-0.15000000000000002 199=-0.75 200=0.85
201=-0.6 202=-0.741 203=-0.14100000000000001 204=-0.757 205=0.85 206=0.85 207=-0.002 208=-0.597
209=0.7456318835858409
",
        // Bias 7, NMOS then PMOS, each with and without the body network (off first).
        "
0=-5.931179532588663e-08 2=5.9312287234523125e-08 3=-4.919086364476993e-13
9=-1.30419335706372e-16 10=1.0100696702955001e-15 11=1.519162731628863e-16
12=-1.0315666077520144e-15 18=1.88273943724021e-06 19=-1.4882995032967212e-06
20=-8.89655592087341e-08 21=-3.054743747347547e-07 36=-1.8827384333351645e-06
37=1.488299503296722e-06 38=8.896655920883701e-08 39=3.054723708296055e-07
45=-1.0039050454048032e-12 46=-8.284066305450976e-22 47=-1.0000001029167352e-12
48=2.0039051491499452e-12 99=1.0723202293187594e-15 100=-4.3594470178195704e-16
101=-7.423617429288184e-19 102=-6.356331657938736e-16 108=-5.177786713079696e-16
109=1.102538578632314e-15 110=-2.7021294794094127e-16 111=-3.1454695938340315e-16
117=1.3587475416320888e-16 118=-3.815735818866563e-16 119=7.480291392441997e-16
120=-5.023303115207522e-16 126=-6.904163121739989e-16 127=-2.850202949637008e-16
128=-4.770738295603296e-16 129=1.4525104366980293e-15 198=-0.07 199=-0.42000000000000004 200=0.2
201=-0.35000000000000003 202=-0.42 203=-0.06999999999999995 204=-0.42 205=0.2 206=0.2 208=-0.35
209=0.7675155429845616
",
        "
0=0.0013333333333333344 2=-0.0011428571428571427 3=0.0006800000000340005
4=-0.0013333926451377005 5=0.0011429164551513772 6=-0.0002800000000140003
7=-0.0005200000004539803 8=0.00011999999994411167 10=1.0100696702955001e-15
13=-1.3581623557615412e-16 14=1.552512694754068e-16 15=-7.66493745376151e-16
16=-2.2563627581608123e-16 17=-3.737468300252053e-17 18=0.4444444444444444
22=-0.4444444444444444 38=0.5714285714285714 41=-0.5714285714285714 48=0.060000000003
51=-0.020000000001 52=-0.020000000001 53=-0.020000000001 54=-0.4444444444444444
55=-1.4882995032967212e-06 58=0.44444632718388283 59=-8.89655592087341e-08
60=-3.0547337082970815e-07 62=-1.0051111827485183e-12 64=1.488299503296722e-06
65=-0.5714285714285714 67=-1.8827384333351645e-06 68=0.5714286603951306 69=3.054733708297083e-07
70=-1.0000000833501046e-12 73=-8.284066305450976e-22 75=-0.020000000001
76=1.1555456311076862e-21 77=-1.5660811690956599e-22 78=0.060000000003 79=-0.020000000001
80=-0.020000000001 84=-0.020000000001 86=-1.0000000833501046e-12 87=-0.020000000001
88=0.040000000003 93=-0.020000000001 94=-1.0051111827485183e-12 96=-0.020000000001
98=0.04000000000300511 109=1.102538578632314e-15 112=-5.177786713079696e-16
113=-2.7021294794094127e-16 114=-3.1454695938340315e-16 136=-4.3594470178195704e-16
139=1.0755427879159764e-15 140=-7.423617429288184e-19 141=-3.7584595821333055e-17
143=-6.012711285697575e-16 145=-3.815735818866563e-16 148=1.3587475416320888e-16
149=7.466234724210781e-16 150=-2.519838453503561e-17 151=-4.757262601625951e-16
154=-2.850202949637008e-16 157=-9.236774220145827e-17 158=5.809742538703416e-20
159=3.7732993973977206e-16 167=-4.757262601625951e-16 169=4.757262601625951e-16
175=-6.012711285697575e-16 179=6.012711285697575e-16 198=-0.07 199=-0.42000000000000004 200=0.2
201=-0.35000000000000003 202=-0.41100000000000003 203=-0.061 204=-0.427 205=0.2 206=0.2
207=-0.002 208=-0.347 209=0.7675155429845616
",
        "
0=3.648691309035184e-08 2=-3.648740458724769e-08 3=4.91496895817889e-13 9=3.666570296685688e-17
10=-1.4189361370158223e-15 11=-1.7354877770871687e-16 12=1.5558192117576823e-15
18=7.242995701741205e-07 19=-5.331079019110673e-07 20=-5.1605870771700025e-08
21=-1.395857974913531e-07 36=-7.24298566927617e-07 37=5.331079019110675e-07
38=5.1606870771849924e-08 39=1.3958379424469954e-07 45=-1.003246503454899e-12
46=-2.146460277847622e-22 47=-1.0000001499000205e-12 48=2.0032466535695655e-12
99=8.944707260389472e-16 100=-2.661211487780133e-16 101=-1.54310019605635e-17
102=-6.129185753003704e-16 108=-3.704327283859191e-16 109=8.918883643393947e-16
110=-6.390423933682413e-17 111=-4.575513966166516e-16 117=1.6957438776635626e-16
118=-2.0497127479264512e-16 119=5.300309336731751e-16 120=-4.9463404664688625e-16
126=-6.936123854193844e-16 127=-4.2079594076873637e-16 128=-4.506956923757874e-16
129=1.5651040185639081e-15 198=-0.07 199=-0.42000000000000004 200=0.2 201=-0.35000000000000003
202=-0.42 203=-0.06999999999999995 204=-0.42 205=0.2 206=0.2 208=-0.35 209=0.7482664463587348
",
        "
0=-0.0013333333333333344 2=0.0011428571428571427 3=-0.0006800000000340005 4=0.001333369820255458
5=-0.0011428936302687299 6=0.0002800000000140003 7=0.0005200000004537784
8=-0.00011999999994431436 10=-1.4189361370158223e-15 13=4.171103399315851e-17
14=-1.7675525380687776e-16 15=1.3047762044227244e-15 16=2.1437483932802618e-16
17=3.482931307879095e-17 18=0.4444444444444444 22=-0.4444444444444444 38=0.5714285714285714
41=-0.5714285714285714 48=0.060000000003 51=-0.020000000001 52=-0.020000000001
53=-0.020000000001 54=-0.4444444444444444 55=-5.331079019110673e-07 58=0.4444451687440156
59=-5.1605870771700025e-08 60=-1.3958479424484746e-07 62=-1.0041905836420229e-12
64=5.331079019110675e-07 65=-0.5714285714285714 67=-7.24298566927617e-07 68=0.5714286230354422
69=1.3958479424484754e-07 70=-1.0000001213481386e-12 73=-2.146460277847622e-22
75=-0.020000000001 76=2.183289743347207e-21 77=-1.9018721602171634e-21 78=0.060000000003
79=-0.020000000001 80=-0.020000000001 84=-0.020000000001 86=-1.0000001213481386e-12
87=-0.020000000001 88=0.040000000003 93=-0.020000000001 94=-1.0041905836420229e-12
96=-0.020000000001 98=0.04000000000300419 109=8.918883643393947e-16 112=-3.704327283859191e-16
113=-6.390423933682413e-17 114=-4.575513966166516e-16 136=-2.661211487780133e-16
139=8.97051951866343e-16 140=-1.54310019605635e-17 141=-5.3613958249569987e-17
143=-5.618858428781963e-16 145=-2.0497127479264512e-16 148=1.6957438776635626e-16
149=5.288019877531709e-16 150=-3.5950772900925496e-17 151=-4.574543278259565e-16
154=-4.2079594076873637e-16 157=-1.343077683685839e-16 158=7.987581370173281e-18
159=5.47116127767147e-16 167=-4.574543278259565e-16 169=4.574543278259565e-16
175=-5.618858428781963e-16 179=5.618858428781963e-16 198=-0.07 199=-0.42000000000000004 200=0.2
201=-0.35000000000000003 202=-0.41100000000000003 203=-0.061 204=-0.427 205=0.2 206=0.2
207=-0.002 208=-0.347 209=0.7482664463587348
",
    ];
}
