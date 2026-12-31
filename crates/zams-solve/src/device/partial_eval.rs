//! Quasi-static MOS compact law with a size- and temperature-specific kernel.
//!
//! Biases are physical [Vgs, Vds, Vbs]. The two channel ends use the same
//! smooth inversion law, also in reverse operation. SI units throughout.
//! This is a reduced model with its own selectors, independent of the native
//! BSIM4 descriptor. Recompile after changing the card, geometry or temperature.

use super::{positive_parameter, MosType, BOLTZMANN};
use crate::{detmath, error, Result};

/// A parameter in SI bin units. Length and width terms carry an extra metre,
/// the cross term an extra square metre.
#[derive(Clone, Copy, Debug, Default)]
pub struct Binning {
    pub p_0: f64,
    pub p_l: f64,
    pub p_w: f64,
    pub p_p: f64,
}

impl Binning {
    pub const fn constant(p_0: f64) -> Self {
        Self {
            p_0,
            p_l: 0.,
            p_w: 0.,
            p_p: 0.,
        }
    }

    fn at(self, l: f64, w: f64) -> f64 {
        self.p_0 + self.p_l / l + self.p_w / w + self.p_p / (l * w)
    }
}

/// Drawn width covers all fingers. Each of the m parallel copies has nf
/// fingers, with per-finger bin dimensions w/nf - 2*wint and l - 2*lint.
#[derive(Clone, Copy, Debug)]
pub struct Instance {
    pub w: f64,
    pub l: f64,
    pub nf: f64,
    pub m: f64,
    pub temp_k: f64,
}

impl Default for Instance {
    fn default() -> Self {
        Self {
            w: 1e-6,
            l: 130e-9,
            nf: 1.,
            m: 1.,
            temp_k: 300.15,
        }
    }
}

/// Threshold is polarity normalized. With r = T/Tnom, the temperature laws
/// are Vth0 + kt1 (r-1), u0 r^ute and vsat - at (r-1), after binning.
#[derive(Clone, Copy, Debug)]
pub struct SpecializedModelCard {
    pub polarity: MosType,
    /// Constant, linear or quadratic inverse mobility (0, 1, 2).
    pub mob_mod: u8,
    /// Enable width-scaled series resistance (0, 1).
    pub rds_mod: u8,
    /// Enable gate-source leakage (0, 1).
    pub igc_mod: u8,
    /// Equal partition, linear sheet or curved sheet (0, 1, 2).
    pub cap_mod: u8,
    pub tnom_k: f64,
    pub lint: f64,
    pub wint: f64,
    pub vth0: Binning,
    pub kt1: Binning,
    pub u0: Binning,
    pub ute: Binning,
    pub vsat: Binning,
    pub at: Binning,
    /// Subthreshold slope factor n. The bulk coupling is n - 1.
    pub nfactor: Binning,
    /// Drain-induced barrier lowering and channel length modulation.
    pub eta0: Binning,
    pub lambda: Binning,
    /// Inverse mobility coefficients in 1/V and 1/V².
    pub ua: Binning,
    pub ub: Binning,
    /// Series resistance times width in Ω·m.
    pub rdsw: Binning,
    /// Gate current density scale (A/m²) and exponential slope (1/V).
    pub jgs: Binning,
    pub aigc: Binning,
    /// Oxide capacitance per area and overlaps per width (cgbo per length).
    pub cox: Binning,
    pub cgso: Binning,
    pub cgdo: Binning,
    pub cgbo: Binning,
}

impl Default for SpecializedModelCard {
    fn default() -> Self {
        let b = Binning::constant;
        Self {
            polarity: MosType::Nmos,
            mob_mod: 0,
            rds_mod: 0,
            igc_mod: 0,
            cap_mod: 2,
            tnom_k: 300.15,
            lint: 0.,
            wint: 0.,
            vth0: b(0.4),
            kt1: b(-0.15),
            u0: b(0.045),
            ute: b(-1.5),
            vsat: b(1e5),
            at: b(3.3e4),
            nfactor: b(1.3),
            eta0: b(0.04),
            lambda: b(0.06),
            ua: b(0.4),
            ub: b(0.15),
            rdsw: b(60e-6),
            jgs: b(2.),
            aigc: b(8.),
            cox: b(0.012),
            cgso: b(2e-10),
            cgdo: b(2e-10),
            cgbo: b(1e-10),
        }
    }
}

// Store products used by the bias equations. In particular the kernel needs
// neither the drawn dimensions nor the original binning coefficients.
#[derive(Clone, Copy, Debug)]
struct Parameters {
    sign: f64,
    vth: f64,
    n: f64,
    body: f64,
    nvt: f64,
    nvt_squared: f64,
    inv_nvt: f64,
    eta0: f64,
    lambda: f64,
    beta_over_n: f64,
    inv_sat: f64,
    ua: f64,
    ub: f64,
    series: f64,
    ig0: f64,
    aigc: f64,
    cox_area: f64,
    cgs: f64,
    cgd: f64,
    cgb: f64,
    cgg_overlap: f64,
}

impl SpecializedModelCard {
    fn parameters(&self, inst: &Instance) -> Result<Parameters> {
        let Instance {
            w,
            l,
            nf,
            m,
            temp_k,
        } = *inst;
        let leff = l - 2. * self.lint;
        let weff = w / nf - 2. * self.wint;
        let width = weff * nf * m;
        let area = width * leff;
        let ratio = temp_k / self.tnom_k;
        for (name, value) in [
            ("w", w),
            ("l", l),
            ("nf", nf),
            ("m", m),
            ("T", temp_k),
            ("Tnom", self.tnom_k),
            ("T/Tnom", ratio),
            ("Leff", leff),
            ("Weff", weff),
            ("finger area", leff * weff),
            ("total width", width),
            ("total area", area),
        ] {
            positive_parameter("compact MOS", name, value)?;
        }
        if nf.fract() != 0. || nf > i32::MAX as f64 {
            return Err(error("compact MOS requires an integral finger count"));
        }

        let bin = |p: Binning| p.at(leff, weff);
        let vth = bin(self.vth0) + bin(self.kt1) * (ratio - 1.);
        let u0 = bin(self.u0) * detmath::exp(bin(self.ute) * detmath::log(ratio));
        let vsat = bin(self.vsat) - bin(self.at) * (ratio - 1.);
        let cox = bin(self.cox);
        let cox_w_over_l = cox * width / leff;
        let beta = u0 * cox_w_over_l;
        let n = bin(self.nfactor);
        let nvt = n * (BOLTZMANN / 1.602_176_634e-19) * temp_k;
        let cgs = bin(self.cgso) * width;
        let cgd = bin(self.cgdo) * width;
        let cgb = bin(self.cgbo) * leff * nf * m;
        let p = Parameters {
            sign: if self.polarity == MosType::Nmos {
                1.
            } else {
                -1.
            },
            vth,
            n,
            body: n - 1.,
            nvt,
            nvt_squared: nvt * nvt,
            inv_nvt: nvt.recip(),
            eta0: bin(self.eta0),
            lambda: bin(self.lambda),
            beta_over_n: beta / n,
            inv_sat: u0 / (n * vsat * leff),
            ua: bin(self.ua),
            ub: bin(self.ub),
            series: beta * (bin(self.rdsw) / width),
            ig0: bin(self.jgs) * area,
            aigc: bin(self.aigc),
            cox_area: cox * area,
            cgs,
            cgd,
            cgb,
            cgg_overlap: cgs + cgd + cgb,
        };
        for (name, value) in [
            ("mobility", u0),
            ("saturation velocity", vsat),
            ("nVt", nvt),
            ("(nVt)^2", p.nvt_squared),
            ("1/nVt", p.inv_nvt),
            ("beta/n", p.beta_over_n),
            ("inverse saturation voltage", p.inv_sat),
            ("gate capacitance", p.cox_area),
        ] {
            positive_parameter("compact MOS", name, value)?;
        }
        if !vth.is_finite()
            || n < 1.
            || [
                p.eta0,
                p.lambda,
                p.ua,
                p.ub,
                p.series,
                p.ig0,
                p.aigc,
                cgs,
                cgd,
                cgb,
                p.cgg_overlap,
            ]
            .iter()
            .any(|&v| !v.is_finite() || v < 0.)
        {
            return Err(error("invalid binned compact MOS parameter"));
        }
        Ok(p)
    }
}

/// (ids, gm, gds, gmbs, igs, qg, qd, qb, cgg, cgd, cdg, cdd).
/// Currents and charges are positive into the terminal. The last four
/// entries are signed charge derivatives with respect to Vgs and Vds.
pub type Evaluation = (f64, f64, f64, f64, f64, f64, f64, f64, f64, f64, f64, f64);

type KernelFn = fn(&Parameters, [f64; 3]) -> Result<Evaluation>;

fn kernel<const MOB: u8, const RDS: u8, const IGC: u8, const CAP: u8>(
    p: &Parameters,
    bias: [f64; 3],
) -> Result<Evaluation> {
    evaluate(p, bias, [MOB, RDS, IGC, CAP])
}

// Keep the public kernel names and the const arguments in the same table.
// Each current kernel has three separate charge implementations.
macro_rules! kernels {
    ($($name:ident => ($mob:literal, $rds:literal, $igc:literal)),+ $(,)?) => {
        #[derive(Clone, Copy, Debug, Eq, PartialEq)]
        pub enum SpecializedKernel {
            $($name),+
        }

        fn bind(card: &SpecializedModelCard) -> Result<(SpecializedKernel, KernelFn)> {
            let (kind, caps): (_, [KernelFn; 3]) = match (card.mob_mod, card.rds_mod, card.igc_mod) {
                $(($mob, $rds, $igc) => (SpecializedKernel::$name, [
                    kernel::<$mob, $rds, $igc, 0>,
                    kernel::<$mob, $rds, $igc, 1>,
                    kernel::<$mob, $rds, $igc, 2>,
                ]),)+
                _ => return Err(error("unsupported compact MOS current selector")),
            };
            let run = caps.get(usize::from(card.cap_mod))
                .ok_or_else(|| error("unsupported compact MOS charge selector"))?;
            Ok((kind, *run))
        }
    };
}

kernels! {
    Mob0Rds0Igc0 => (0, 0, 0),
    Mob0Rds0Igc1 => (0, 0, 1),
    Mob0Rds1Igc0 => (0, 1, 0),
    Mob0Rds1Igc1 => (0, 1, 1),
    Mob1Rds0Igc0 => (1, 0, 0),
    Mob1Rds0Igc1 => (1, 0, 1),
    Mob1Rds1Igc0 => (1, 1, 0),
    Mob1Rds1Igc1 => (1, 1, 1),
    Mob2Rds0Igc0 => (2, 0, 0),
    Mob2Rds0Igc1 => (2, 0, 1),
    Mob2Rds1Igc0 => (2, 1, 0),
    Mob2Rds1Igc1 => (2, 1, 1),
}

/// Immutable, self-contained coefficients and dispatch for one instance.
#[derive(Clone, Copy, Debug)]
#[repr(align(64))]
pub struct FoldedInstance {
    p: Parameters,
    run: KernelFn,
    kind: SpecializedKernel,
    cap_mod: u8,
}

impl FoldedInstance {
    /// Current kernel and its bound charge mode.
    pub fn kernel(&self) -> (SpecializedKernel, u8) {
        (self.kind, self.cap_mod)
    }
}

/// Validate the complete mode tuple and fold all bias-independent terms.
pub fn compile_card(card: &SpecializedModelCard, inst: &Instance) -> Result<FoldedInstance> {
    let (kind, run) = bind(card)?;
    Ok(FoldedInstance {
        p: card.parameters(inst)?,
        run,
        kind,
        cap_mod: card.cap_mod,
    })
}

/// Reference path. Recompute the size and temperature laws for each bias
/// and choose the mobility, resistance, leakage and charge laws at runtime.
pub fn eval_generic(
    card: &SpecializedModelCard,
    inst: &Instance,
    vgs: f64,
    vds: f64,
    vbs: f64,
) -> Result<Evaluation> {
    if card.mob_mod > 2 || card.rds_mod > 1 || card.igc_mod > 1 || card.cap_mod > 2 {
        return Err(error("unsupported compact MOS selector"));
    }
    evaluate(
        &card.parameters(inst)?,
        [vgs, vds, vbs],
        [card.mob_mod, card.rds_mod, card.igc_mod, card.cap_mod],
    )
}

/// Evaluate the kernel selected by [`compile_card`] without reading the card.
#[inline]
pub fn eval_specialized(
    folded: &FoldedInstance,
    vgs: f64,
    vds: f64,
    vbs: f64,
) -> Result<Evaluation> {
    (folded.run)(&folded.p, [vgs, vds, vbs])
}

/// Evaluate [Vgs, Vds, Vbs] rows in input order, sharing one immutable
/// instance. Each job owns a disjoint output slice. No reductions are needed.
pub fn eval_batch(
    folded: &FoldedInstance,
    biases: &[[f64; 3]],
    threads: usize,
) -> Result<Vec<Evaluation>> {
    if !(1..=256).contains(&threads) {
        return Err(error("compact MOS batch requires 1..=256 workers"));
    }
    let mut out = vec![Evaluation::default(); biases.len()];
    let chunk = biases.len().div_ceil(threads).max(1);
    let jobs = biases.chunks(chunk).zip(out.chunks_mut(chunk));
    crate::linear::parallel_jobs(jobs, threads, |(src, dst)| {
        for (&bias, slot) in src.iter().zip(dst) {
            *slot = (folded.run)(&folded.p, bias)?;
        }
        Ok(())
    })?;
    Ok(out)
}

// First-order forward differentiation in normalized gate and drain bias.
// Bulk bias enters Id only via the affine gate shift (n - 1) Vbs.
#[derive(Clone, Copy)]
struct Tangent {
    v: f64,
    g: f64,
    d: f64,
}

impl Tangent {
    fn chain(self, v: f64, slope: f64) -> Self {
        Self {
            v,
            g: slope * self.g,
            d: slope * self.d,
        }
    }

    fn scale(self, a: f64) -> Self {
        self.chain(self.v * a, a)
    }

    fn shift(self, a: f64) -> Self {
        Self {
            v: self.v + a,
            ..self
        }
    }

    fn recip(self) -> Self {
        let r = self.v.recip();
        self.chain(r, -r * r)
    }

    fn sqrt_tangent(self) -> Self {
        let root = detmath::sqrt(self.v);
        self.chain(root, 0.5 / root)
    }

    // 2 nVt log(1 + exp(Vov / (2 nVt))). Evaluate the small exponential
    // on either side of threshold to avoid overflow and loss of weak inversion.
    fn sheet(self, p: &Parameters) -> Self {
        let e = detmath::exp(-0.5 * self.v.abs() * p.inv_nvt);
        let slope = if self.v >= 0. { 1. } else { e } / (1. + e);
        let v = self.v.max(0.) + 2. * (p.nvt * detmath::log1p(e));
        self.chain(v, slope)
    }
}

impl std::ops::Add for Tangent {
    type Output = Self;
    fn add(self, r: Self) -> Self {
        Self {
            v: self.v + r.v,
            g: self.g + r.g,
            d: self.d + r.d,
        }
    }
}

impl std::ops::Sub for Tangent {
    type Output = Self;
    fn sub(self, r: Self) -> Self {
        Self {
            v: self.v - r.v,
            g: self.g - r.g,
            d: self.d - r.d,
        }
    }
}

impl std::ops::Mul for Tangent {
    type Output = Self;
    #[allow(clippy::suspicious_arithmetic_impl, reason = "product rule")]
    fn mul(self, r: Self) -> Self {
        Self {
            v: self.v * r.v,
            g: self.g * r.v + self.v * r.g,
            d: self.d * r.v + self.v * r.d,
        }
    }
}

// One expression order for the reference and the 36 const instantiations.
// Inlining here makes each mode decision constant inside its bound kernel.
#[inline(always)]
fn evaluate(p: &Parameters, bias: [f64; 3], [mob, rds, igc, cap]: [u8; 4]) -> Result<Evaluation> {
    if !bias.into_iter().all(f64::is_finite) {
        return Err(error("nonfinite compact MOS bias"));
    }
    let [vg, vd, vb] = bias.map(|v| p.sign * v);
    let radius = detmath::sqrt(vd * vd + p.nvt_squared);
    let span = Tangent {
        v: vd * vd / (radius + p.nvt),
        g: 0.,
        d: vd / radius,
    };
    let gate = Tangent {
        v: vg - p.vth + p.body * vb,
        g: 1.,
        d: 0.,
    } + span.scale(p.eta0);
    let source = gate.sheet(p);
    let drain = (gate
        - Tangent {
            v: p.n * vd,
            g: 0.,
            d: p.n,
        })
    .sheet(p);
    let mean = (source + drain).scale(0.5);
    let diff = source - drain;

    // Limit the velocity at the injecting end, a smooth maximum of the two
    // endpoint sheets. Using the mean sheet here would lower the saturation
    // current as the receiving end pinches off.
    let injection = mean + (diff * diff).shift(p.nvt_squared).sqrt_tangent().scale(0.5);
    let drive = mean * diff;
    let field = drive.scale(p.inv_sat) * injection.recip();
    let field2 = field * field;
    let loss2 = match mob {
        0 => field2.shift(1.),
        1 => {
            let a = mean.scale(p.ua).shift(1.);
            field2 + a * a
        }
        _ => {
            let a = (mean * mean.scale(p.ub).shift(p.ua)).shift(1.);
            field2 + a * a
        }
    };
    let mut loss = loss2.sqrt_tangent();
    if rds == 1 {
        loss = loss + mean.scale(p.series);
    }
    let id = drive.scale(p.beta_over_n) * span.scale(p.lambda).shift(1.) * loss.recip();
    let igs = if igc == 1 {
        p.sign * p.ig0 * detmath::expm1(p.aigc * vg)
    } else {
        0.
    };

    // Zeroth and first moments of the channel sheet. For cap=2 integrate
    // a sheet whose (u + nVt)^2 varies linearly from source to drain. The
    // skew form avoids cancellation at Vds=0 and stays regular at cutoff.
    let (mobile, drain_share) = match cap {
        0 => (mean, mean.scale(0.5)),
        1 => (mean, mean.scale(0.5) - diff.scale(1. / 12.)),
        _ => {
            let skew = diff * mean.shift(p.nvt).scale(2.).recip();
            let curvature = diff * skew;
            let mobile = mean + curvature.scale(1. / 6.);
            let first =
                mobile.scale(0.5) - diff.scale(1. / 12.) + (curvature * skew).scale(1. / 60.);
            (mobile, first)
        }
    };
    let qgd = p.cgd * (vg - vd);
    let qb = p.cgb * (vb - vg);
    let qg = p.cox_area * mobile.v + p.cgs * vg + qgd - qb;
    let qd = -p.cox_area * drain_share.v - qgd;
    let cgg = p.cox_area * mobile.g + p.cgg_overlap;
    let cgd = p.cox_area * mobile.d - p.cgd;
    let cdg = -p.cox_area * drain_share.g - p.cgd;
    let cdd = -p.cox_area * drain_share.d + p.cgd;
    let gmbs = p.body * id.g;
    if ![id.v, id.g, id.d, gmbs, igs, qg, qd, qb, cgg, cgd, cdg, cdd]
        .into_iter()
        .all(f64::is_finite)
    {
        return Err(error("compact MOS evaluation out of range"));
    }
    // Converting both bias and output polarity cancels in first derivatives.
    Ok((
        p.sign * id.v,
        id.g,
        id.d,
        gmbs,
        igs,
        p.sign * qg,
        p.sign * qd,
        p.sign * qb,
        cgg,
        cgd,
        cdg,
        cdd,
    ))
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::hint::black_box;
    use std::time::Instant;

    fn card() -> SpecializedModelCard {
        let bin = |base: f64| Binning {
            p_0: base,
            p_l: base * 2e-9,
            p_w: base * -8e-9,
            p_p: base * 3e-16,
        };
        SpecializedModelCard {
            lint: 4e-9,
            wint: 12e-9,
            vth0: bin(0.39),
            u0: bin(0.043),
            vsat: bin(1.05e5),
            nfactor: bin(1.28),
            ua: bin(0.42),
            rdsw: bin(55e-6),
            cgdo: bin(2.1e-10),
            jgs: bin(2.3),
            ..SpecializedModelCard::default()
        }
    }

    fn instance() -> Instance {
        Instance {
            w: 2.4e-6,
            l: 160e-9,
            nf: 3.,
            m: 1.5,
            temp_k: 365.,
        }
    }

    fn bits(y: Evaluation) -> [u64; 12] {
        let (ids, gm, gds, gmbs, igs, qg, qd, qb, cgg, cgd, cdg, cdd) = y;
        [ids, gm, gds, gmbs, igs, qg, qd, qb, cgg, cgd, cdg, cdd].map(f64::to_bits)
    }

    #[test]
    fn folds_per_finger_bins_temperature_and_parallel_copies() {
        assert_eq!(std::mem::align_of::<FoldedInstance>(), 64);
        assert!(std::mem::size_of::<FoldedInstance>() <= 3 * 64);
        let c = SpecializedModelCard {
            mob_mod: 2,
            rds_mod: 1,
            igc_mod: 1,
            cap_mod: 2,
            ..card()
        };
        let i = instance();
        let f = compile_card(&c, &i).unwrap();
        assert_eq!(f.kernel(), (SpecializedKernel::Mob2Rds1Igc1, 2));
        let p = f.p;
        let l = 152e-9;
        let w = 776e-9;
        let width = w * 3. * 1.5;
        let factor = 1. + 2e-9 / l - 8e-9 / w + 3e-16 / (l * w);
        let r = 365. / 300.15;
        let n = 1.28 * factor;
        let u = 0.043 * factor / (r * f64::sqrt(r));
        let vsat = 1.05e5 * factor - 3.3e4 * (r - 1.);
        let beta = u * 0.012 * width / l;
        for (got, expected) in [
            (p.vth, 0.39 * factor - 0.15 * (r - 1.)),
            (p.beta_over_n, beta / n),
            (p.inv_sat, u / (n * vsat * l)),
            (p.inv_nvt, 1.602_176_634e-19 / (n * BOLTZMANN * 365.)),
            (p.series, beta * 55e-6 * factor / width),
            (p.ig0, 2.3 * factor * width * l),
            (p.cox_area, 0.012 * width * l),
            (p.cgd, 2.1e-10 * factor * width),
            (p.cgb, 1e-10 * l * 3. * 1.5),
        ] {
            assert!((got / expected - 1.).abs() < 2e-15, "{got} vs {expected}");
        }
        let eval = |f: &FoldedInstance| eval_specialized(f, 0.91, 0.6, -0.2).unwrap();
        let y = eval(&f);
        for twice in [
            Instance { m: 2. * i.m, ..i },
            Instance {
                w: 2. * i.w,
                nf: 2. * i.nf,
                ..i
            },
        ] {
            let doubled = eval(&compile_card(&c, &twice).unwrap());
            assert_eq!(
                bits(doubled),
                bits(y).map(|x| (2. * f64::from_bits(x)).to_bits())
            );
        }
    }

    #[test]
    fn rejects_invalid_cards_instances_and_biases() {
        let c = card();
        let i = instance();
        let reject = |card: SpecializedModelCard, inst: Instance| {
            assert!(compile_card(&card, &inst).is_err());
            assert!(eval_generic(&card, &inst, 0.8, 0.5, 0.).is_err());
        };
        for bad in [0., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            reject(c, Instance { w: bad, ..i });
            reject(c, Instance { l: bad, ..i });
            reject(c, Instance { nf: bad, ..i });
            reject(c, Instance { m: bad, ..i });
            reject(c, Instance { temp_k: bad, ..i });
            reject(SpecializedModelCard { tnom_k: bad, ..c }, i);
        }
        reject(c, Instance { nf: 1.25, ..i });
        reject(
            c,
            Instance {
                l: 2. * c.lint,
                ..i
            },
        );
        reject(
            c,
            Instance {
                w: c.wint * i.nf,
                ..i
            },
        );
        reject(
            c,
            Instance {
                w: f64::MAX,
                m: 4.,
                ..i
            },
        );
        for invalid in [
            SpecializedModelCard { mob_mod: 3, ..c },
            SpecializedModelCard { rds_mod: 2, ..c },
            SpecializedModelCard { igc_mod: 2, ..c },
            SpecializedModelCard { cap_mod: 3, ..c },
            SpecializedModelCard {
                u0: Binning::constant(0.),
                ..c
            },
            SpecializedModelCard {
                at: Binning::constant(1e8),
                ..c
            },
            SpecializedModelCard {
                jgs: Binning::constant(f64::NAN),
                ..c
            },
            SpecializedModelCard {
                vth0: Binning {
                    p_p: f64::MAX,
                    ..c.vth0
                },
                ..c
            },
        ] {
            reject(invalid, i);
        }
        let f = compile_card(&c, &i).unwrap();
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, f64::MAX] {
            assert!(eval_specialized(&f, 0.9, bad, 0.).is_err());
            assert!(eval_generic(&c, &i, 0.9, bad, 0.).is_err());
        }
        assert!(eval_batch(&f, &[], 0).is_err());
        assert!(eval_batch(&f, &[], 257).is_err());
        assert!(eval_batch(&f, &[], 4).unwrap().is_empty());
        assert!(eval_batch(&f, &[[0.; 3], [0., 0., f64::NAN]], 2).is_err());
    }

    #[test]
    fn selectors_change_their_respective_laws() {
        let i = instance();
        let run = |mob_mod, rds_mod, igc_mod, cap_mod| {
            let c = SpecializedModelCard {
                mob_mod,
                rds_mod,
                igc_mod,
                cap_mod,
                ..card()
            };
            let f = compile_card(&c, &i).unwrap();
            eval_specialized(&f, 1., 0.7, -0.1).unwrap()
        };
        let a = run(0, 0, 0, 0);
        let b = run(1, 0, 0, 0);
        let c = run(2, 0, 0, 0);
        assert!(a.0 > b.0 && b.0 > c.0 && c.0 > run(2, 1, 0, 0).0);
        assert_eq!(a.4, 0.);
        assert!(run(0, 0, 1, 0).4 > 0.);
        let linear = run(0, 0, 0, 1);
        let curved = run(0, 0, 0, 2);
        assert_ne!(a.6, linear.6);
        assert_ne!(linear.5, curved.5);
        assert_ne!(linear.11, curved.11);
    }

    // Fourth-order centered differences of values alone. Dyadic grid points
    // and steps make both offsets exact, including across Vds = 0.
    fn central(c: &SpecializedModelCard, i: &Instance, v: [f64; 3], axis: usize) -> [f64; 3] {
        const H: f64 = 1. / 16384.;
        let sample = |delta: f64| {
            let mut x = v;
            x[axis] += delta;
            let y = eval_generic(c, i, x[0], x[1], x[2]).unwrap();
            [y.0, y.5, y.6]
        };
        let [a, b, d, e] = [-2. * H, -H, H, 2. * H].map(sample);
        std::array::from_fn(|k| (8. * (d[k] - b[k]) - (e[k] - a[k])) / (12. * H))
    }

    #[test]
    fn exact_grid_and_analytical_jacobians_all_modes() {
        let mut worst = [0_f64; 7];
        let mut count = 0;
        for (polarity, inst, sign) in [
            (MosType::Nmos, instance(), 1.),
            (
                MosType::Pmos,
                Instance {
                    temp_k: 250.,
                    ..Instance::default()
                },
                -1.,
            ),
        ] {
            for mode in 0..36 {
                let c = SpecializedModelCard {
                    polarity,
                    mob_mod: mode / 12,
                    rds_mod: mode / 6 % 2,
                    igc_mod: mode / 3 % 2,
                    cap_mod: mode % 3,
                    ..card()
                };
                let f = compile_card(&c, &inst).unwrap();
                for g in -4..=22 {
                    for d in (-8..=20)
                        .map(|k| k as f64 / 16.)
                        .chain([-1. / 128., 1. / 128.])
                    {
                        for b in -4..=1 {
                            let [vg, vd, vb] =
                                [sign * g as f64 / 16., sign * d, sign * b as f64 / 8.];
                            let v = [vg, vd, vb];
                            let y = eval_specialized(&f, vg, vd, vb).unwrap();
                            let reference = eval_generic(&c, &inst, vg, vd, vb).unwrap();
                            assert_eq!(bits(y), bits(reference), "{:?} {v:?}", f.kernel());
                            // These cards have a monotone output characteristic,
                            // including the approach to pinch-off in both directions.
                            assert!(y.0 * vd >= 0. && y.2 > 0., "{:?} {v:?} {y:?}", f.kernel());
                            let [gm, cgg, cdg] = central(&c, &inst, v, 0);
                            let [gds, cgd, cdd] = central(&c, &inst, v, 1);
                            let [gmbs, ..] = central(&c, &inst, v, 2);
                            let fd = [gm, gds, gmbs, cgg, cgd, cdg, cdd];
                            let analytic = [y.1, y.2, y.3, y.8, y.9, y.10, y.11];
                            for k in 0..7 {
                                let (a, r) = (analytic[k], fd[k]);
                                let rel = if a == r { 0. } else { ((a - r) / r).abs() };
                                assert!(
                                    rel <= 1e-8,
                                    "{:?} {v:?} derivative {k}: {a} vs {r}, rel={rel}",
                                    f.kernel()
                                );
                                worst[k] = worst[k].max(rel);
                            }
                            count += 1;
                        }
                    }
                }
            }
        }
        assert_eq!(count, 2 * 36 * 27 * 31 * 6);
        eprintln!("{count} biases, 36 modes, 12 outputs, 0 ULP. Max relative FD errors [gm, gds, gmbs, cgg, cgd, cdg, cdd] {worst:?}");
    }

    #[test]
    fn batch_determinism_and_timing() {
        let c = SpecializedModelCard {
            mob_mod: 2,
            rds_mod: 1,
            igc_mod: 1,
            cap_mod: 2,
            ..card()
        };
        let i = instance();
        let f = compile_card(&c, &i).unwrap();
        // Non-divisible length exercises the short final worker slice.
        let biases: Vec<_> = (0..65_539)
            .map(|j| {
                [
                    (j % 128) as f64 / 80. - 0.25,
                    (j / 128 % 64) as f64 / 40. - 0.3,
                    (j / 8192) as f64 / 16. - 0.4,
                ]
            })
            .collect();
        let serial = eval_batch(&f, &biases, 1).unwrap();
        assert_eq!(serial.len(), biases.len());
        for (&[g, d, b], &y) in biases.iter().zip(&serial) {
            assert_eq!(bits(y), bits(eval_generic(&c, &i, g, d, b).unwrap()));
        }
        for workers in [4, 8] {
            let parallel = eval_batch(&f, &biases, workers).unwrap();
            assert_eq!(parallel.len(), serial.len());
            for (&y, &reference) in parallel.iter().zip(&serial) {
                assert_eq!(bits(y), bits(reference), "{workers} workers");
            }
        }

        // Same scalar loop, same biases, all twelve outputs consumed. Keep
        // card setup out of the specialized timing and alternate run order.
        fn measure(v: &[[f64; 3]], eval: impl Fn([f64; 3]) -> Result<Evaluation>) -> u128 {
            let start = Instant::now();
            for &bias in v {
                black_box(eval(bias).unwrap());
            }
            start.elapsed().as_nanos()
        }
        let generic = || {
            measure(&biases, |[g, d, b]| {
                eval_generic(black_box(&c), black_box(&i), g, d, b)
            })
        };
        let specialized = || {
            measure(&biases, |[g, d, b]| {
                eval_specialized(black_box(&f), g, d, b)
            })
        };
        let (mut reference, mut folded) = ([0; 7], [0; 7]);
        for k in 0..7 {
            if k % 2 == 0 {
                reference[k] = generic();
                folded[k] = specialized();
            } else {
                folded[k] = specialized();
                reference[k] = generic();
            }
        }
        reference.sort_unstable();
        folded.sort_unstable();
        let n = biases.len();
        let generic_ns = reference[3] as f64 / n as f64;
        let specialized_ns = folded[3] as f64 / n as f64;
        eprintln!("{n} rows, 1T == 4T == 8T bitwise. Median of 7, generic {generic_ns:.6} ns/eval, specialized {specialized_ns:.6} ns/eval, {:.6}x speedup", generic_ns / specialized_ns);
    }
}
