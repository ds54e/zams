use super::{depletion, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node};
use crate::detmath;

/// Built-in junction model. Voltages are in volts, currents in amperes and
/// series resistance in ohms. BV and IBV refer to the intrinsic junction.
#[derive(Clone, Copy, Debug)]
pub struct DiodeModel {
    pub isat: f64,
    pub vt: f64,
    pub rs: f64,
    /// Flicker current PSD is KF * |I|^AF / frequency.
    pub kf: f64,
    pub af: f64,
    /// Optional (BV, IBV) calibration point. IBV includes the junction leakage
    /// at -BV. A SPICE card specifying BV alone uses IBV = 1 mA.
    pub breakdown: Option<(f64, f64)>,
    pub capacitance: DiodeCapacitance,
    /// Geometry and process parameters for a foundry area/sidewall junction.
    pub foundry: Option<FoundryDiodeModel>,
}

impl Default for DiodeModel {
    fn default() -> Self {
        Self {
            isat: 1e-14,
            vt: 0.02585,
            rs: 0.,
            kf: 0.,
            af: 1.,
            breakdown: None,
            capacitance: DiodeCapacitance::default(),
            foundry: None,
        }
    }
}

pub(crate) fn diode_area(area: f64, copies: f64) -> crate::Result<f64> {
    super::positive_parameter("diode multiplier", "m", copies)?;
    if !area.is_finite() || area < 0. {
        return Err(crate::error(format!(
            "diode area must be finite and nonnegative, got area={area:?}"
        )));
    }
    if area == 0. {
        return Ok(0.);
    }
    // Two valid factors can still underflow or overflow before RS / AREA.
    let effective = area * copies;
    super::positive_parameter("diode effective area", "area*m", effective)?;
    Ok(effective)
}

/// Avalanche adds A * (exp(-BV/VT) - exp(-(BV+V)/VT)) to the
/// Shockley current. This vanishes at zero bias. Solving for A at -BV
/// includes reverse saturation leakage and avoids exponentiating +BV/VT.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Breakdown {
    // BV used for Newton limiting and the active exponential. Keep the
    // original test voltage for the directly calibrated law.
    pub bv: f64,
    test_bv: f64,
    pub ibv: f64,
    pub unshifted: bool,
    pub amplitude: f64,
    pub zero_exp: f64,
    pub normalization: f64,
    // Derivatives of the level-one onset with respect to ln(IS), ln(N VT).
    pub onset_partials: [f64; 2],
}

// The avalanche model continues linearly beyond its reverse overdrive
// range. This boundary does not constrain forward Shockley conduction.
pub(crate) const AVALANCHE_LIMIT: f64 = 80.;

impl Breakdown {
    pub fn new(bv: f64, ibv: f64, isat: f64, vt: f64) -> crate::Result<Self> {
        super::positive_parameter("diode breakdown", "thermal voltage", vt)?;
        if !bv.is_finite() || bv <= 0. || !ibv.is_finite() || ibv < 0. {
            return Err(crate::error(
                "diode breakdown requires finite BV > 0 and IBV >= 0",
            ));
        }
        let u = -bv / vt;
        let normalization = -detmath::expm1(u);
        // Below the resolvable test current, use BV itself as the
        // onset and IS as the scale, as for the foundry junction.
        let unshifted = ibv == 0. || (isat > 0. && ibv <= isat * bv / vt && bv > 3. * vt);
        let amplitude = if unshifted {
            isat
        } else {
            ibv / normalization - isat
        };
        if !amplitude.is_finite() || amplitude < 0. {
            return Err(crate::error("diode IBV must cover junction leakage at -BV"));
        }
        Ok(Self {
            bv,
            test_bv: bv,
            ibv,
            unshifted,
            amplitude,
            zero_exp: detmath::exp(u),
            normalization,
            onset_partials: [0.; 2],
        })
    }

    pub fn set_level_one_onset(&mut self, isat: f64, vt: f64, kelvin: f64) -> crate::Result<bool> {
        let (onset, partials) = avalanche_onset(self.bv, self.ibv, isat, vt, K_OVER_Q * kelvin);
        // The direct component must not switch to unshifted BV inside
        // the handover when IBV crosses IS * BV / VT. Use the specified
        // test current down to the leakage floor. IBV=0 stays unshifted.
        if self.unshifted && self.ibv > 0. && onset < 4. * vt {
            self.unshifted = false;
            self.amplitude = (self.ibv / self.normalization - isat).max(0.);
        }
        // The shifted exponential needs a reverse leakage interval. Keep
        // the calibration at -BV intact if that interval disappears.
        if isat == 0. || onset <= 3. * vt {
            return Ok(false);
        }
        if !onset.is_finite() {
            return Err(crate::error("invalid scaled diode breakdown onset"));
        }
        self.bv = onset;
        self.onset_partials = partials;
        Ok(true)
    }

    // The two laws need not agree at a fixed bias as temperature moves
    // the onset through 3 VT. Blend over the first thermal voltage
    // of reverse leakage, with zero weight slope at both endpoints.
    // Return the direct calibration, shifted weight and d(weight)/d(onset/VT).
    pub fn handover(self, level_one: bool, vt: f64) -> Option<(Self, f64, f64)> {
        if !level_one || self.bv >= 4. * vt {
            return None;
        }
        let x = self.bv / vt - 3.;
        let direct = Self {
            bv: self.test_bv,
            onset_partials: [0.; 2],
            ..self
        };
        Some((direct, x * x * (3. - 2. * x), 6. * x * (1. - x)))
    }

    // Positive overdrive, reverse current magnitude and slope. Share the
    // exact onset and avalanche continuation with sensitivities.
    pub fn excess_tangent(self, v: f64, isat: f64, vt: f64) -> Option<(f64, f64, f64)> {
        if v >= -self.bv {
            return None;
        }
        let over = -(self.bv + v);
        let (knee, i, g) = diode_tangent(over.min(AVALANCHE_LIMIT * vt), isat, vt);
        Some((over, i + g * (over - knee), g))
    }

    // Return current per unit amplitude and its voltage derivative. Continue
    // linearly 80 thermal voltages beyond the calibrated breakdown voltage.
    pub fn shape(self, v: f64, vt: f64) -> (f64, f64) {
        let z = -(self.bv + v) / vt;
        // min/max would otherwise turn a NaN bias into a finite avalanche.
        if z.is_nan() {
            return (z, z);
        }
        let e = detmath::exp(z.min(AVALANCHE_LIMIT));
        let current = if v.abs() < vt {
            -self.zero_exp * detmath::expm1(-v / vt)
        } else {
            self.zero_exp - e * (1. + (z - AVALANCHE_LIMIT).max(0.))
        };
        (current, e / vt)
    }
}

// Only the continuation above FC has a bias-independent starting point.
// In particular, FC * VJ / VJ need not round back to FC at the knee itself.
#[derive(Clone, Copy, Debug, Default)]
pub(super) struct DepletionKnee {
    q: f64,
    c: f64,
}

impl DepletionKnee {
    pub(super) fn new(cjo: f64, m: f64, vj: f64, fc: f64) -> Self {
        if cjo == 0. || m == 0. {
            return Self::default();
        }
        // Select the forward branch's log1p(-FC), including for FC = 0.
        let (q, c) = super::depletion_curve((fc * vj).next_up(), cjo, m, vj, fc).base;
        Self { q, c }
    }

    #[inline]
    pub(super) fn at(self, v: f64, cjo: f64, m: f64, vj: f64, fc: f64) -> (f64, f64) {
        let knee = fc * vj;
        if v > knee && self.c != 0. {
            // Match depletion_curve's rounding order. Leave exceptional
            // products to its log-space fallback.
            let d = v - knee;
            let delta = self.c * (m * (d / vj) / (1. - fc));
            if delta.is_normal() {
                return (self.q + d * (self.c + 0.5 * delta), self.c + delta);
            }
        }
        depletion(v, cjo, m, vj, fc)
    }
}

/// SPICE depletion and diffusion parameters. Defaults are CJO=TT=0,
/// VJ=1 V, M=0.5 and FC=0.5.
#[derive(Clone, Copy, Debug)]
pub struct DiodeCapacitance {
    cjo: f64,
    vj: f64,
    m: f64,
    fc: f64,
    pub(crate) tt: f64,
    knee: DepletionKnee,
}

impl Default for DiodeCapacitance {
    fn default() -> Self {
        Self {
            cjo: 0.,
            vj: 1.,
            m: 0.5,
            fc: 0.5,
            tt: 0.,
            knee: DepletionKnee::default(),
        }
    }
}

#[derive(Clone, Debug)]
pub(crate) struct DepletionScale {
    potential: f64,
    factor: f64,
    dv_dvj: f64,
    dc_dvj: f64,
    dc_dm: f64,
}

impl DiodeCapacitance {
    /// CJO in farads, VJ in volts and TT in seconds. FC is the fraction
    /// of VJ where the depletion capacitance switches to its forward tangent.
    pub fn new(cjo: f64, vj: f64, m: f64, fc: f64, tt: f64) -> crate::Result<Self> {
        if !cjo.is_finite() || cjo < 0. || !tt.is_finite() || tt < 0. {
            return Err(crate::error(
                "diode CJO and TT must be finite and nonnegative",
            ));
        }
        if cjo != 0.
            && (!vj.is_finite() || vj <= 0. || !m.is_finite() || m < 0. || !(0. ..1.).contains(&fc))
        {
            return Err(crate::error(
                "diode depletion requires finite VJ > 0, M >= 0 and 0 <= FC < 1",
            ));
        }
        Ok(Self {
            cjo,
            vj,
            m,
            fc,
            tt,
            knee: DepletionKnee::new(cjo, m, vj, fc),
        })
    }

    // The same SPICE TLEVC=0 law applies to basic and foundry junctions.
    // Keep the derivatives for sensitivities to the nominal model card.
    fn temperature_scale(
        self,
        kelvin: f64,
        nominal: f64,
        process: &FoundryDiodeModel,
    ) -> DepletionScale {
        let shift = |t: f64| {
            process.bandgap(t)
                - t / REF_TEMP * 1.1150877
                - 3. * K_OVER_Q * t * detmath::log(t / REF_TEMP)
        };
        let p0 = (self.vj - shift(nominal)) * REF_TEMP / nominal;
        let potential = shift(kelvin) + kelvin / REF_TEMP * p0;
        let slope = |t, p| 4e-4 * (t - REF_TEMP) - (p - p0) / p0;
        let a = slope(kelvin, potential);
        let b = slope(nominal, self.vj);
        let denom = 1. + self.m * b;
        let factor = (1. + self.m * a) / denom;
        // d(slope)/dVJ = shift(T) * d(p0)/dVJ / p0^2.
        let dc_dvj =
            self.cjo * self.m * (shift(kelvin) - factor * shift(nominal)) * (REF_TEMP / nominal)
                / (p0 * p0 * denom);
        DepletionScale {
            potential,
            factor,
            dv_dvj: kelvin / nominal,
            dc_dvj,
            dc_dm: self.cjo * (a - factor * b) / denom,
        }
    }

    pub(super) fn mos_junction(
        cj: f64,
        pb: f64,
        mj: f64,
        kelvin: f64,
        nominal: f64,
    ) -> crate::Result<(f64, f64)> {
        let cap = Self::new(cj, pb, mj, 0.5, 0.)?;
        if cj == 0. || kelvin == nominal {
            return Ok((cj, pb));
        }
        let scale = cap.temperature_scale(kelvin, nominal, &FoundryDiodeModel::default());
        // Keep MOS1's built-in potential floor, then validate the scaled
        // capacitance with the same constructor as the diode path.
        let pb = if scale.potential <= 0. {
            0.1
        } else {
            scale.potential
        };
        let scaled = Self::new(cj * scale.factor, pb, mj, cap.fc, cap.tt)?;
        Ok((scaled.cjo, scaled.vj))
    }

    pub(crate) fn scaled_area(self, area: f64) -> crate::Result<Self> {
        if area == 1. {
            return Ok(self);
        }
        Self::new(self.cjo * area, self.vj, self.m, self.fc, self.tt)
    }

    pub(crate) fn at_temperature(
        self,
        kelvin: f64,
        nominal: f64,
    ) -> crate::Result<(Self, Option<Box<DepletionScale>>)> {
        if self.cjo == 0. || kelvin == nominal {
            return Ok((self, None));
        }
        let scale = self.temperature_scale(kelvin, nominal, &FoundryDiodeModel::default());
        let cap = Self::new(
            self.cjo * scale.factor,
            scale.potential,
            self.m,
            self.fc,
            self.tt,
        )?;
        Ok((cap, Some(Box::new(scale))))
    }

    pub(crate) fn nominal_partials(
        self,
        v: f64,
        scale: Option<&DepletionScale>,
    ) -> Option<[(&'static str, f64, f64, f64); 3]> {
        let Some(s) = scale else {
            return self.depletion_partials(v);
        };
        let scaled = Self {
            cjo: self.cjo * s.factor,
            vj: s.potential,
            ..self
        };
        let [(_, _, q0, c0), (_, _, qv, cv), (_, _, qm, cm)] = scaled.depletion_partials(v)?;
        Some([
            ("cjo", self.cjo, q0 * s.factor, c0 * s.factor),
            (
                "vj",
                self.vj,
                q0 * s.dc_dvj + qv * s.dv_dvj,
                c0 * s.dc_dvj + cv * s.dv_dvj,
            ),
            ("m", self.m, qm + q0 * s.dc_dm, cm + c0 * s.dc_dm),
        ])
    }

    pub(crate) fn enabled(self) -> bool {
        self.cjo != 0. || self.tt != 0.
    }

    pub(crate) fn diffusion_only(self) -> bool {
        self.cjo == 0. && self.tt != 0.
    }

    /// Fixed-voltage derivatives of (stored charge, incremental capacitance).
    /// Omit depletion columns entirely for a conduction- or diffusion-only diode.
    pub(crate) fn depletion_partials(self, v: f64) -> Option<[(&'static str, f64, f64, f64); 3]> {
        let Self { cjo, vj, m, fc, .. } = self;
        if cjo == 0. {
            return None;
        }
        let knee = fc * vj;
        let super::DepletionCurve {
            base: (q_base, c_base),
            at_bias: (q, c),
            log,
        } = super::depletion_curve(v, cjo, m, vj, fc);
        // Below the knee Q = -CJO VJ log * expm1(z)/z. The logarithmic
        // derivative of expm1(z)/z tends to 1/2 at M=1 (also at v=0).
        let z = (1. - m) * log;
        let log_derivative = if z.abs() < 1e-3 {
            0.5 + z * (1. / 12. - z * z / 720.)
        } else {
            -1. / detmath::expm1(-z) - 1. / z
        };
        let mut dq_dm = -q_base * log * log_derivative;
        let mut dc_dm = -c * log;
        if v > knee {
            // Differentiate Ck * (1 + M*t) and its integral from the knee.
            let d = v - knee;
            let t = (d / vj) / (1. - fc);
            dc_dm += c_base * t;
            dq_dm += d * (-(0.5 * c + 0.5 * c_base) * log + 0.5 * c_base * t);
        }
        // On both branches Q = VJ * F(v/VJ), so the total derivative
        // includes the movement of FC*VJ without a separate boundary stamp.
        let dq_dvj = if m == 0. {
            0.
        } else if (v / vj).abs() * m.max(1.) < 1e-4 {
            // Q and v*C round to the same leading term at weak bias.
            // For x = min(v/VJ, FC), integrate -x*dC/dx from zero.
            let x = -detmath::expm1(log); // log = ln_1p(-x)
            let series =
                0.5 + (m + 1.) * x * (1. / 3. + (m + 2.) * x * (1. / 8. + (m + 3.) * x / 30.));
            let base = -(cjo * x) * (m * x) * series;
            if v > knee {
                // Beyond the knee dC/dx is constant.
                base - (c_base * ((v - knee) / vj)) * (0.5 * m * (v / vj + fc) / (1. - fc))
            } else {
                base
            }
        } else {
            detmath::mul_add(-v, c, q) / vj
        };
        let dc_dvj = if m == 0. {
            0.
        } else {
            let ratio = if v > knee {
                (v / vj) / (1. - fc)
            } else if v < -vj {
                1. / (vj / v - 1.)
            } else {
                (v / vj) / (1. - v / vj)
            };
            -c_base * m * ratio / vj
        };
        Some([
            ("cjo", cjo, q / cjo, c / cjo),
            ("vj", vj, dq_dvj, dc_dvj),
            ("m", m, dq_dm, dc_dm),
        ])
    }
}

// Largest binary64 argument for which the Shockley exponential is finite.
pub(super) const LOG_F64_MAX: f64 = 709.782712893384;

#[test]
fn shockley_overflow_threshold_matches_shared_log() {
    assert_eq!(LOG_F64_MAX.to_bits(), detmath::log(f64::MAX).to_bits());
    assert!(detmath::exp(LOG_F64_MAX).is_finite());
    assert!(detmath::exp(LOG_F64_MAX.next_up()).is_infinite());
}

// Keep expm1 and exp independent: recovering one from the other changes
// rounding. Deep in reverse bias expm1 rounds to -1, then exp underflows.
#[inline]
pub(super) fn shockley_factors(z: f64) -> (f64, f64) {
    if z < -40. {
        (-1., if z < -750. { 0. } else { detmath::exp(z) })
    } else if z == 0. {
        (z, 1.)
    } else {
        (detmath::expm1(z), detmath::exp(z))
    }
}

/// Per-unit Shockley law at the requested voltage. Newton limits trial
/// voltages separately. Form the scaled exponential in log space only when
/// exp(z) itself would overflow, retaining expm1 accuracy near equilibrium.
pub(crate) fn diode_tangent(v: f64, isat: f64, vt: f64) -> (f64, f64, f64) {
    if isat == 0. {
        return (v, 0., 0.);
    }
    let z = v / vt;
    if z > LOG_F64_MAX {
        let e = detmath::exp(detmath::log(isat) + z);
        (v, e - isat, e / vt)
    } else {
        let (em1, e) = shockley_factors(z);
        let g0 = isat / vt;
        // A tiny positive VT can overflow IS/VT even when the reverse
        // conductance is representable. Avoid infinity times zero.
        let g = if g0.is_infinite() && z < 0. {
            detmath::exp(detmath::log(isat) - detmath::log(vt) + z)
        } else {
            g0 * e
        };
        (v, isat * em1, g)
    }
}

// DC and TT charge share the same current and slope.
pub(crate) fn junction_tangent(
    v: f64,
    isat: f64,
    vt: f64,
    breakdown: Option<Breakdown>,
    level_one: bool,
) -> (f64, f64, f64) {
    let (_, mut i, mut g) = if level_one && v < -3. * vt {
        let (i, g) = reverse_leakage(v, isat, vt);
        (v, i, g)
    } else {
        diode_tangent(v, isat, vt)
    };
    if let Some(b) = breakdown {
        if level_one || b.unshifted {
            // Add only the excess over IS. The leakage at the onset
            // already contributes current, and can differ visibly from
            // -IS when the onset is close to 3 VT.
            if let Some((_, current, slope)) = b.excess_tangent(v, isat, vt) {
                i -= current;
                g += slope;
            }
        } else {
            let (shape, slope) = b.shape(v, vt);
            i += b.amplitude * shape;
            g += b.amplitude * slope;
        }
        if let Some((direct, w, _)) = b.handover(level_one, vt) {
            let (_, id, gd) = junction_tangent(v, isat, vt, Some(direct), false);
            i = (1. - w) * id + w * i;
            g = (1. - w) * gd + w * g;
        }
    }
    (v, i, g)
}

// dG/dV for both the conduction stamp and the TT contribution to dC/dV.
// Use the same branch boundaries as junction_tangent, including the
// constant-slope continuations past the exponential limits.
pub(crate) fn junction_curvature(
    v: f64,
    isat: f64,
    vt: f64,
    breakdown: Option<Breakdown>,
    level_one: bool,
) -> f64 {
    let mut curvature = if level_one && v < -3. * vt {
        -4. * reverse_leakage(v, isat, vt).1 / v
    } else {
        diode_tangent(v, isat, vt).2 / vt
    };
    if let Some(b) = breakdown {
        if level_one || b.unshifted {
            if let Some((over, _, g)) = b.excess_tangent(v, isat, vt) {
                if over / vt < AVALANCHE_LIMIT {
                    curvature -= g / vt;
                }
            }
        } else if -(b.bv + v) / vt < AVALANCHE_LIMIT {
            curvature -= b.amplitude * b.shape(v, vt).1 / vt;
        }
        if let Some((direct, w, _)) = b.handover(level_one, vt) {
            let cd = junction_curvature(v, isat, vt, Some(direct), false);
            curvature = (1. - w) * cd + w * curvature;
        }
    }
    curvature
}

fn reverse_leakage(v: f64, isat: f64, vt: f64) -> (f64, f64) {
    let r = detmath::powi(3. * vt / (std::f64::consts::E * v), 3);
    (-isat * (1. + r), 3. * isat * r / v)
}

pub(crate) struct DiodeCharge {
    pub(crate) copies: f64,
    pub(crate) level_one: bool,
    pub(crate) breakdown: Option<Breakdown>,
    pub(crate) nodes: [Node; 2],
    pub(crate) isat: f64,
    pub(crate) vt: f64,
    pub(crate) cap: DiodeCapacitance,
}

impl DiodeCharge {
    /// Charge only. MOS1 owns the diffusion current and its voltage limiting.
    pub(crate) fn mos_junction(
        nodes: [Node; 2],
        copies: f64,
        cj: f64,
        pb: f64,
        grading: f64,
        fc: f64,
        (kelvin, nominal): (f64, f64),
    ) -> crate::Result<Self> {
        let (cj, pb) = DiodeCapacitance::mos_junction(cj, pb, grading, kelvin, nominal)?;
        Ok(Self {
            nodes,
            cap: DiodeCapacitance::new(cj, pb, grading, fc, 0.)?,
            copies,
            level_one: false,
            isat: 0.,
            vt: K_OVER_Q * kelvin,
            breakdown: None,
        })
    }
}

impl DeviceEval for DiodeCharge {
    fn validate_parameters(&self) -> crate::Result<()> {
        // A charge-only MOS junction has IS=TT=0 and no diffusion law.
        if self.cap.tt != 0. {
            super::positive_parameter("diode diffusion", "is", self.isat)?;
            super::positive_parameter("diode diffusion", "thermal voltage", self.vt)?;
        }
        Ok(())
    }

    fn ac_charge_curvature(&self, v: f64) -> Option<f64> {
        let DiodeCapacitance {
            cjo,
            vj,
            m,
            fc,
            tt,
            knee,
        } = self.cap;
        let mut dc = 0.;
        if cjo != 0. && m != 0. {
            // Above FC the capacitance follows the tangent at FC.
            dc = if v > fc * vj {
                knee.c * m / vj / (1. - fc)
            } else {
                let base = super::depletion_curve(v, cjo, m, vj, fc).base.1;
                base * m / (vj - v)
            };
        }
        if tt != 0. {
            dc += tt * junction_curvature(v, self.isat, self.vt, self.breakdown, self.level_one);
        }
        Some(dc * self.copies)
    }

    fn hb_voltage_regions(&self, knots: &mut Vec<f64>) -> Option<[Node; 2]> {
        if self.cap.tt != 0. {
            if self.level_one {
                knots.push(-3. * self.vt);
            }
            if let Some(b) = self.breakdown {
                knots.push(-b.bv - AVALANCHE_LIMIT * self.vt);
            }
        }
        if self.cap.cjo != 0. {
            knots.push(self.cap.fc * self.cap.vj);
        }
        Some(self.nodes)
    }
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }
    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"DiodeCharge");
        if self.copies != 1. {
            h.numbers(&[self.copies]);
        }
        let c = self.cap;
        h.numbers(&[self.isat, self.vt, c.cjo, c.vj, c.m, c.fc, c.tt]);
        if let Some(b) = self.breakdown {
            h.numbers(&[b.bv, b.ibv]);
        }
        Some(h.0)
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn white_noise_sources(&self, _: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        Ok(Vec::new())
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn resist_entry(&self, _: usize, _: usize) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn evaluate(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        let v = point.x[0] - point.x[1];
        let cap = &self.cap;
        let (mut q, mut c) = if cap.cjo == 0. {
            (0., 0.)
        } else {
            cap.knee.at(v, cap.cjo, cap.m, cap.vj, cap.fc)
        };
        if cap.tt != 0. {
            let (_, i, g) = junction_tangent(v, self.isat, self.vt, self.breakdown, self.level_one);
            q += cap.tt * i;
            c += cap.tt * g;
        }
        out.pair(0., 0., self.copies * q, self.copies * c);
        EvalFlags::default()
    }
}

/// Foundry D card and instance geometry. IS, RS and CJO in the parent
/// model are nominal, per-unit-area parameters. VT is N*k*TNOM/q.
#[derive(Clone, Copy, Debug)]
pub struct FoundryDiodeModel {
    pub area: f64,
    pub pj: f64,
    pub multiplier: f64,
    pub jsw: f64,
    pub ns: Option<f64>,
    pub cjp: f64,
    pub php: f64,
    pub mjsw: f64,
    pub fcs: f64,
    pub isr: f64,
    pub nr: f64,
    /// Nominal tunneling current densities per unit area and perimeter.
    pub jtun: f64,
    pub jtunsw: f64,
    pub ntun: f64,
    pub xtitun: f64,
    pub keg: f64,
    pub ik: f64,
    pub ikr: f64,
    pub ikp: f64,
    pub rsw: Option<f64>,
    pub nbv: Option<f64>,
    pub level: u8,
    /// Nominal temperature in degrees Celsius.
    pub tnom: f64,
    pub tlev: u8,
    pub tlevc: u8,
    pub eg: f64,
    pub xti: f64,
    pub tcv: f64,
    pub cta: f64,
    pub ctp: f64,
    pub tpb: f64,
    pub tphp: f64,
    pub trs: f64,
    pub trs2: f64,
}

impl Default for FoundryDiodeModel {
    fn default() -> Self {
        Self {
            area: 1.,
            pj: 0.,
            multiplier: 1.,
            jsw: 0.,
            ns: None,
            cjp: 0.,
            php: 1.,
            mjsw: 0.33,
            fcs: 0.5,
            isr: 0.,
            nr: 2.,
            jtun: 0.,
            jtunsw: 0.,
            ntun: 30.,
            xtitun: 3.,
            keg: 1.,
            ik: 0.,
            ikr: 0.,
            ikp: 0.,
            rsw: None,
            nbv: None,
            level: 1,
            tnom: 27.,
            tlev: 0,
            tlevc: 0,
            eg: 1.11,
            xti: 3.,
            tcv: 0.,
            cta: 0.,
            ctp: 0.,
            tpb: 0.,
            tphp: 0.,
            trs: 0.,
            trs2: 0.,
        }
    }
}

const K_OVER_Q: f64 = super::BOLTZMANN / 1.602176634e-19;
const REF_TEMP: f64 = 300.15;

impl FoundryDiodeModel {
    fn bandgap(&self, kelvin: f64) -> f64 {
        let intercept = if self.tlev == 2 { self.eg } else { 1.16 };
        intercept - 7.02e-4 * kelvin * kelvin / (kelvin + 1108.)
    }

    fn activation(&self, temp: f64, nominal: f64) -> f64 {
        let activation = if self.tlev == 2 {
            self.bandgap(nominal) / nominal - self.bandgap(temp) / temp
        } else {
            (temp / nominal - 1.) * self.eg / temp
        };
        activation / K_OVER_Q
    }

    pub(crate) fn log_saturation_scale(&self, temp: f64, nominal: f64, emission: f64) -> f64 {
        (self.activation(temp, nominal) + self.xti * detmath::log(temp / nominal)) / emission
    }

    fn tunneling_currents(&self, temp: f64, nominal: f64, rs: f64) -> crate::Result<(f64, f64)> {
        if self.jtun == 0. && self.jtunsw == 0. {
            return Ok((0., 0.));
        }
        if [self.jtun, self.jtunsw]
            .iter()
            .any(|x| !x.is_finite() || *x < 0.)
            || !self.ntun.is_finite()
            || self.ntun <= 0.
        {
            return Err(crate::error(
                "diode jtun and jtunsw must be nonnegative and ntun positive",
            ));
        }
        let bottom = self.jtun * self.area;
        let side = self.jtunsw * self.pj;
        if bottom == 0. && side == 0. {
            return Ok((0., 0.));
        }
        if self.rsw.is_some() && (rs != 0. || self.rsw != Some(0.)) {
            return Err(crate::error(
                "unsupported diode jtun/jtunsw with separate RSW series path",
            ));
        }
        let scale = detmath::exp(
            self.keg * (self.activation(temp, nominal) / self.ntun)
                + self.xtitun / self.ntun * detmath::log(temp / nominal),
        );
        let (bottom, side) = (bottom * scale, side * scale);
        super::positive_parameter(
            "diode jtun/jtunsw",
            "current",
            (bottom + side) * self.multiplier,
        )?;
        Ok((bottom, side))
    }

    fn junction_cap(
        &self,
        mut cap: DiodeCapacitance,
        kelvin: f64,
        temp_coeff: f64,
        potential_coeff: f64,
    ) -> crate::Result<DiodeCapacitance> {
        let nominal = self.tnom + 273.15;
        if self.tlevc == 1 {
            cap.cjo *= 1. + temp_coeff * (kelvin - nominal);
            cap.vj -= potential_coeff * (kelvin - nominal);
        } else if kelvin != nominal {
            let scale = cap.temperature_scale(kelvin, nominal, self);
            cap.cjo *= scale.factor;
            cap.vj = scale.potential;
        }
        DiodeCapacitance::new(cap.cjo, cap.vj, cap.m, cap.fc, cap.tt)
    }

    // Build the same temperature-scaled laws for the forward stamp and
    // for local parameter derivatives at fixed terminal voltages.
    fn laws(self, model: DiodeModel, temp: f64) -> crate::Result<[JunctionLaw; 2]> {
        if !self.pj.is_finite() || self.pj < 0. {
            return Err(crate::error(format!(
                "diode pj must be finite and nonnegative, got pj={:?}",
                self.pj
            )));
        }
        diode_area(self.area, self.multiplier)?;
        let area = self.area;
        let nominal = self.tnom + 273.15;
        let n = model.vt / (K_OVER_Q * nominal);
        let ns = self.ns.unwrap_or(n);
        let nbv = self.nbv.unwrap_or(n);
        if !matches!(self.level, 1 | 3)
            || self.tlev > 2
            || self.tlevc > 1
            || [temp, nominal, n, ns, nbv, self.nr]
                .iter()
                .any(|x| !x.is_finite() || *x <= 0.)
            || [
                self.ik,
                self.ikr,
                self.ikp,
                model.rs,
                self.rsw.unwrap_or(0.),
                model.isat,
                self.jsw,
                self.isr,
                model.kf,
                self.cjp,
            ]
            .iter()
            .any(|x| !x.is_finite() || *x < 0.)
            || !model.af.is_finite()
        {
            return Err(crate::error(
                "invalid foundry diode temperature, geometry or model parameter",
            ));
        }
        let perimeter = self.pj;
        let total_perimeter = perimeter * self.multiplier;
        if self.pj > 0. {
            super::positive_parameter("diode effective perimeter", "pj*m", total_perimeter)?;
        }
        let vt = K_OVER_Q * temp;
        let scale = |density, size, emission| {
            if density == 0. || size == 0. {
                0.
            } else {
                density * size * detmath::exp(self.log_saturation_scale(temp, nominal, emission))
            }
        };
        let isat = scale(model.isat, area, n);
        // ngspice-47 uses N for the sidewall voltage law when NS is
        // omitted, but retains unity for the JSW temperature exponent.
        let jsw = scale(self.jsw, perimeter, self.ns.unwrap_or(1.));
        let isr = scale(self.isr, area, self.nr);
        let (itun, itunsw) = self.tunneling_currents(temp, nominal, model.rs)?;
        let vttun = self.ntun * vt;
        let dt = temp - nominal;
        let avalanche = model
            .breakdown
            .map(|(bv, ibv)| {
                let bv = if self.tlev == 0 {
                    bv - self.tcv * dt
                } else {
                    bv * (1. - self.tcv * dt)
                };
                let ibv = if self.level == 3 { ibv * area } else { ibv };
                Avalanche::new(bv, ibv, isat + jsw, nbv * vt, vt)
            })
            .transpose()?;
        let mut cap = model.capacitance;
        cap.cjo *= area;
        let cap = self.junction_cap(cap, temp, self.cta, self.tpb)?;
        let side_cap = self.junction_cap(
            DiodeCapacitance::new(self.cjp * perimeter, self.php, self.mjsw, self.fcs, cap.tt)?,
            temp,
            self.ctp,
            self.tphp,
        )?;
        let bottom = JunctionLaw {
            isat,
            vt: n * vt,
            vcrit: super::junction_critical(isat, n * vt),
            knee: self.ik * area,
            reverse_knee: self.ikr * area,
            isr,
            vtr: self.nr * vt,
            itun,
            vttun,
            vcrit_tun: if itun != 0. {
                super::junction_critical(itun, vttun)
            } else {
                0.
            },
            avalanche: avalanche.filter(|_| area > 0.),
            cap,
            multiplier: self.multiplier,
        };
        let side = JunctionLaw {
            isat: jsw,
            vt: ns * vt,
            vcrit: super::junction_critical(jsw, ns * vt),
            knee: self.ikp * perimeter,
            reverse_knee: 0.,
            isr: 0.,
            vtr: vt,
            itun: itunsw,
            vttun,
            vcrit_tun: if itunsw != 0. {
                super::junction_critical(itunsw, vttun)
            } else {
                0.
            },
            // The common BV onset uses IS + JSW even for split paths.
            // An explicit RSW (including zero) gives the sidewall its own
            // junction, which carries leakage and charge but no avalanche.
            avalanche: avalanche.filter(|_| jsw > 0. && self.rsw.is_none()),
            cap: side_cap,
            multiplier: self.multiplier,
        };
        bottom.validate()?;
        side.validate()?;
        Ok([bottom, side])
    }

    /// Return the linear diffusion capacitance stamped on the bottom
    /// and sidewall paths, in junction assembly order.
    pub(crate) fn stamp(
        self,
        builder: &mut crate::CircuitBuilder,
        nodes: [Node; 2],
        model: DiodeModel,
        temp: f64,
    ) -> crate::Result<[f64; 2]> {
        let [bottom, side] = self.laws(model, temp)?;
        let area = self.area;
        let perimeter = self.pj;
        let total_area = area * self.multiplier;
        let total_perimeter = perimeter * self.multiplier;
        let dt = temp - (self.tnom + 273.15);
        let (itun, itunsw, jsw) = (bottom.itun, side.itun, side.isat);
        let (cap, side_cap) = (bottom.cap, side.cap);
        let rs_factor = 1. + dt * (self.trs + dt * self.trs2);
        // At zero area a positive shared RS is an open circuit. An explicit
        // RSW still connects the sidewall independently of the bottom junction.
        let open = area == 0. && model.rs > 0. && rs_factor > 0.;
        let resistance = if area > 0. {
            model.rs / total_area * rs_factor
        } else {
            0.
        };
        if (itun != 0. || itunsw != 0.) && model.rs != 0. {
            super::positive_parameter("diode", "scaled rs", resistance)?;
        }
        let rsw = if perimeter > 0. {
            self.rsw.unwrap_or(0.) / total_perimeter * rs_factor
        } else {
            0.
        };
        if [resistance, rsw].iter().any(|r| !r.is_finite() || *r < 0.) {
            return Err(crate::error("invalid scaled diode series resistance"));
        }
        // MOS wrappers default AD and PD to zero. With neither junction
        // present there is no series path, numerical shunt or TT charge.
        let has_side =
            (jsw != 0. || itunsw != 0. || side_cap.cjo != 0.) && (!open || self.rsw.is_some());
        if area == 0. && !has_side {
            return Ok([0.; 2]);
        }
        let [p, n] = nodes;
        let mut series = |r| {
            if r == 0. {
                p
            } else {
                let j = builder.private_node();
                builder.series_resistor(p, j, r, temp);
                j
            }
        };
        let j = series(resistance);
        let js = if self.rsw.is_some() && has_side {
            series(rsw)
        } else {
            j
        };
        // SPICE adds a single numerical shunt per active foundry path.
        // A shared bottom and sidewall have one such path after RS.
        let mut gmin_caps = [0.; 2];
        if !open {
            gmin_caps[0] = builder.diode_gmin(j, n, cap.tt);
        }
        if has_side && (open || js != j) {
            gmin_caps[1] = builder.diode_gmin(js, n, side_cap.tt);
        }
        // A shared pair has one flicker source, but still stamps each
        // junction's charge, conduction and shot noise independently.
        let (bottom_noise, side_noise) = if has_side && j == js && model.kf != 0. {
            (Flicker::Combined(Box::new(side)), Flicker::OwnedByBottom)
        } else {
            (Flicker::Local, Flicker::Local)
        };
        let junction = |anode, law, flicker| FoundryJunction {
            nodes: [anode, n],
            law,
            kf: model.kf,
            af: model.af,
            flicker,
        };
        builder.device(Box::new(junction(j, bottom, bottom_noise)));
        if has_side {
            builder.device(Box::new(junction(js, side, side_noise)));
        }
        Ok(gmin_caps)
    }
}

/// SPICE matches the exponential breakdown branch to the specified test current.
/// Below the resolvable test current the unshifted BV is used.
#[derive(Clone, Copy)]
struct Avalanche {
    onset: f64,
    onset_partials: [f64; 2],
    vt: f64,
    direct: Option<Breakdown>,
}

// The compact and area/sidewall laws share the SPICE onset correction.
// Differentiate the same iteration, including its finite iteration limit.
fn avalanche_onset(bv: f64, ibv: f64, isat: f64, vtb: f64, vt: f64) -> (f64, [f64; 2]) {
    if isat == 0. || ibv / isat <= bv / vt {
        return (bv, [0.; 2]);
    }
    let ratio = ibv / isat;
    // In units of VTB, the shift iterates y = ln(1 + excess + N*y).
    // For N > 1 the gain at y=0 can exceed unity and amplify a tiny
    // change in temperature into a finite shift. Cap just that feedback
    // at unity, retaining the usual iteration once excess >= N - 1.
    let excess = ratio - bv / vt;
    if vtb / vt > 1. + excess {
        let mut y = 0_f64;
        let mut di = 0.;
        for _ in 0..25 {
            di = ratio / (1. + excess) + di / (1. + y);
            y = detmath::log1p(excess) + detmath::log1p(y);
        }
        return (bv - vtb * y, [vtb * di, -vtb * y]);
    }
    // At the leakage boundary the fixed point is BV and convergence is
    // slow. Start there so even a finite iteration joins the unshifted law.
    let mut onset = bv;
    let mut di = 0.;
    let mut dv = 0.;
    for _ in 0..25 {
        let r = ratio - onset / vt;
        let next = bv - vtb * detmath::log1p(r);
        let gain = vtb / (1. + r);
        di = gain * (ratio + di / vt);
        dv = next - bv + gain * (dv / vt);
        if next == onset {
            break;
        }
        onset = next;
    }
    (onset, [di, dv])
}

fn avalanche_tangent(v: f64, onset: f64, isat: f64, vt: f64) -> (f64, f64) {
    let z = -(v + onset) / vt;
    let e = isat * detmath::exp(z.min(AVALANCHE_LIMIT));
    (-e * (1. + (z - AVALANCHE_LIMIT).max(0.)), e / vt)
}

impl Avalanche {
    fn new(bv: f64, ibv: f64, isat: f64, vtb: f64, vt: f64) -> crate::Result<Self> {
        super::positive_parameter("diode nbv", "thermal voltage", vtb)?;
        if !bv.is_finite() || bv <= 0. || !ibv.is_finite() || ibv < 0. {
            return Err(crate::error("invalid scaled diode breakdown parameters"));
        }
        let (onset, onset_partials) = avalanche_onset(bv, ibv, isat, vtb, vt);
        // Without bottom or sidewall leakage no onset shift can scale IS
        // to IBV. Use the directly calibrated law on the bottom junction.
        let direct = if isat == 0. && ibv > 0. {
            Some(Breakdown::new(bv, ibv, 0., vtb)?)
        } else {
            None
        };
        Ok(Self {
            onset,
            onset_partials,
            vt: vtb,
            direct,
        })
    }
}

/// Derivatives of the scaled law with respect to one nominal card parameter.
pub(crate) struct JunctionPartial {
    law: JunctionLaw,
    disat: f64,
    dlog_vt: f64,
    donset: f64,
    dlog_vtb: f64,
}

impl DiodeModel {
    pub(crate) fn foundry_partials(
        self,
        temp: f64,
        axis: &str,
    ) -> crate::Result<(f64, [JunctionPartial; 2])> {
        let process = self
            .foundry
            .ok_or_else(|| crate::error("missing foundry diode model"))?;
        let laws = process.laws(self, temp)?;
        let tnom = process.tnom + 273.15;
        let n = self.vt / (K_OVER_Q * tnom);
        let log_scale = process.log_saturation_scale(temp, tnom, n);
        // Only bottom IS scales with the card's N. The sidewall and
        // breakdown voltages inherit N unless NS or NBV overrides it.
        let (nominal, disat, dlog_vt) = match axis {
            "is" if process.area == 0. => (self.isat, 0., 0.),
            "is" => (self.isat, process.area * detmath::exp(log_scale), 0.),
            "vt" => (self.vt, -laws[0].isat * log_scale / self.vt, 1. / self.vt),
            _ => {
                return Err(crate::error(format!(
                    "unsupported foundry diode axis {axis}"
                )))
            }
        };
        let dlog_vtb = if process.nbv.is_none() { dlog_vt } else { 0. };
        let total = laws[0].isat + laws[1].isat;
        let partials = std::array::from_fn(|i| {
            let law = laws[i];
            let donset = law.avalanche.map_or(0., |a| {
                let [di, dt] = a.onset_partials;
                if total == 0. {
                    0.
                } else {
                    di * (disat / total) + dt * dlog_vtb
                }
            });
            JunctionPartial {
                law,
                disat: if i == 0 { disat } else { 0. },
                dlog_vt: if i == 0 || process.ns.is_none() {
                    dlog_vt
                } else {
                    0.
                },
                donset,
                dlog_vtb,
            }
        });
        Ok((nominal, partials))
    }
}

impl JunctionPartial {
    fn primary_partial(&self, v: f64) -> crate::Result<(f64, f64)> {
        let law = &self.law;
        if let Some(a) = law.avalanche {
            if let Some(br) = a.direct {
                // With zero total leakage the direct law is normalized at -BV.
                let (shape, slope) = br.shape(v, a.vt);
                if self.disat != 0. {
                    // Positive IS replaces the direct branch with a shifted
                    // onset. Where the direct stamp vanishes, differentiate
                    // the ordinary forward or reverse leakage from the right.
                    if br.amplitude * shape != 0. || br.amplitude * slope != 0. {
                        return Err(crate::error(
                            "diode IS sensitivity is undefined at IS=0 with active breakdown, use a positive IS",
                        ));
                    }
                    let (_, di, dg) = junction_tangent(v, self.disat, law.vt, None, true);
                    return Ok((di, dg));
                }
                let u = -br.bv / a.vt;
                let z = -(br.bv + v) / a.vt;
                let scale = br.amplitude * self.dlog_vtb;
                let norm = u * br.zero_exp / br.normalization;
                return Ok((
                    scale * (z * slope * a.vt - u * br.zero_exp - shape * norm),
                    -scale * slope * (norm + 1. + if z < AVALANCHE_LIMIT { z } else { 0. }),
                ));
            }
        }
        // At fixed onset and thermal voltage the primary law is linear
        // in IS, including the right derivative at zero leakage.
        if law.isat == 0. || (self.dlog_vt == 0. && self.donset == 0. && self.dlog_vtb == 0.) {
            return Ok(law.primary(v, self.disat));
        }
        let (i, g) = law.primary(v, law.isat);
        let scale = self.disat / law.isat;
        if let Some(a) = law.active_avalanche(v) {
            let z = -(v + a.onset) / a.vt;
            let shift = self.donset + a.vt * z * self.dlog_vtb;
            let dz = if z < AVALANCHE_LIMIT {
                -shift / a.vt
            } else {
                0.
            };
            return Ok((i * scale + g * shift, g * (scale + dz - self.dlog_vtb)));
        }
        // Both normal branches depend on V/VT. Reverse leakage has G
        // proportional to VT^3, while the forward slope is IS exp(V/VT)/VT.
        let power = if v < -3. * law.vt {
            3.
        } else {
            -1. - v / law.vt
        };
        Ok((
            i * scale - g * v * self.dlog_vt,
            g * (scale + power * self.dlog_vt),
        ))
    }

    pub(crate) fn evaluate(&self, v: f64) -> crate::Result<(f64, f64, f64, f64)> {
        let law = &self.law;
        let (mut di, mut dg) = self.primary_partial(v)?;
        let reverse = -3. * law.vt;
        if law.isr != 0. && v < reverse && self.dlog_vt != 0. {
            // The clamped current follows the moving endpoint, but its
            // voltage slope stays zero. At equality the stamp is unclamped.
            di += law.recombination(reverse).1 * reverse * self.dlog_vt;
        }
        // Tunneling is independent of both axes. It enters only through
        // high injection, where G_out = F'(I) G needs the product rule.
        if law.knee > 0. || law.reverse_knee > 0. {
            let (i, g) = law.uncorrected(v);
            if let Some((knee, s)) = law.injection(i) {
                // Elasticity is I F''(I) / F'(I) for F(I) = I / (1 + s).
                let (slope, elasticity) = if s.is_infinite() {
                    (0.5 * detmath::sqrt(knee) / detmath::sqrt(i.abs()), -0.5)
                } else {
                    (
                        (1. + 0.5 * s) / detmath::powi(1. + s, 2),
                        -0.5 * (s / (1. + s)) * ((3. + s) / (2. + s)),
                    )
                };
                dg = slope * (dg + elasticity * (g / i) * di);
                di *= slope;
            }
        }
        di *= law.multiplier;
        dg *= law.multiplier;
        let tt = law.cap.tt;
        Ok((di, dg, tt * di, tt * dg))
    }
}

enum Flicker {
    Local,
    Combined(Box<JunctionLaw>),
    OwnedByBottom,
}

struct FoundryJunction {
    nodes: [Node; 2],
    law: JunctionLaw,
    kf: f64,
    af: f64,
    flicker: Flicker,
}

#[derive(Clone, Copy)]
struct JunctionLaw {
    isat: f64,
    vt: f64,
    vcrit: f64,
    knee: f64,
    reverse_knee: f64,
    isr: f64,
    vtr: f64,
    itun: f64,
    vttun: f64,
    vcrit_tun: f64,
    avalanche: Option<Avalanche>,
    cap: DiodeCapacitance,
    multiplier: f64,
}

impl JunctionLaw {
    fn validate(&self) -> crate::Result<()> {
        super::positive_parameter("diode n", "thermal voltage", self.vt)?;
        if self.isr != 0. {
            super::positive_parameter("diode nr", "thermal voltage", self.vtr)?;
        }
        if self.itun != 0. {
            super::positive_parameter("diode ntun", "thermal voltage", self.vttun)?;
        }
        if ![
            self.isat,
            self.isr,
            self.itun,
            self.knee,
            self.reverse_knee,
            self.cap.vj,
            self.cap.m,
        ]
        .iter()
        .all(|v| v.is_finite())
            || (self.isr > 0. && (self.cap.vj <= 0. || self.cap.m < 0.))
            || self.avalanche.is_some_and(|a| !a.onset.is_finite())
        {
            return Err(crate::error("invalid temperature-scaled diode junction"));
        }
        Ok(())
    }

    fn active_avalanche(&self, v: f64) -> Option<Avalanche> {
        self.avalanche.filter(|a| v < -3. * self.vt && v < -a.onset)
    }

    fn primary(&self, v: f64, isat: f64) -> (f64, f64) {
        if let Some(a) = self.avalanche {
            if let Some(br) = a.direct {
                let (i, g) = br.shape(v, a.vt);
                return (br.amplitude * i, br.amplitude * g);
            }
        }
        if let Some(a) = self.active_avalanche(v) {
            avalanche_tangent(v, a.onset, isat, a.vt)
        } else if v >= -3. * self.vt {
            let (_, i, g) = diode_tangent(v, isat, self.vt);
            (i, g)
        } else {
            reverse_leakage(v, isat, self.vt)
        }
    }

    fn recombination(&self, u: f64) -> (f64, f64) {
        let (_, ir, gr) = diode_tangent(u, self.isr, self.vtr);
        let x = 1. - u / self.cap.vj;
        let denom = x * x + 0.005;
        let generation = detmath::pow(denom, 0.5 * self.cap.m);
        (
            ir * generation,
            generation * (gr - ir * self.cap.m * x / (self.cap.vj * denom)),
        )
    }

    fn uncorrected(&self, v: f64) -> (f64, f64) {
        let (mut i, mut g) = self.primary(v, self.isat);
        if self.isr != 0. {
            let reverse = -3. * self.vt;
            let (ir, gr) = self.recombination(v.max(reverse));
            i += ir;
            if v >= reverse {
                g += gr;
            }
        }
        // The tunneling exponential sees -V. Its current reverses sign
        // while its differential conductance adds to the junction slope.
        if self.itun != 0. {
            let (_, it, gt) = diode_tangent(-v, self.itun, self.vttun);
            i -= it;
            g += gt;
        }
        (i, g)
    }

    fn injection(&self, i: f64) -> Option<(f64, f64)> {
        // Both high-injection corrections have the same derivative with
        // respect to signed junction current.
        let knee = if i < 0. { self.reverse_knee } else { self.knee };
        (knee > 0. && i.abs() > 1e-18).then(|| (knee, detmath::sqrt(i.abs() / knee)))
    }

    fn current(&self, v: f64) -> (f64, f64) {
        let (mut i, mut g) = self.uncorrected(v);
        if let Some((knee, s)) = self.injection(i) {
            if s.is_infinite() && i.is_finite() {
                // Here 1 + s rounds to s and even s can exceed f64::MAX.
                // Evaluate I/s and G/(2s) without forming the ratio.
                let (a, b) = (detmath::sqrt(i.abs()), detmath::sqrt(knee));
                return ((a * b).copysign(i), g * b / (2. * a));
            }
            i /= 1. + s;
            g *= (1. + 0.5 * s) / detmath::powi(1. + s, 2);
        }
        (i, g)
    }
}

impl DeviceEval for FoundryJunction {
    fn noise_capability(&self) -> crate::NoiseCapability {
        if self.kf == 0. {
            crate::NoiseCapability::WhiteOnly
        } else {
            crate::NoiseCapability::Colored
        }
    }
    fn check_sensitivity(&self) -> crate::Result<()> {
        Err(crate::error(
            "foundry diode parameter sensitivity is unsupported",
        ))
    }

    fn nodes(&self) -> &[Node] {
        &self.nodes
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        self.law.isat != 0.
            || self.law.isr != 0.
            || self.law.itun != 0.
            || self.law.avalanche.is_some_and(|a| a.direct.is_some())
    }
    fn resist_entry(&self, _: usize, _: usize) -> bool {
        self.has_nonlinear_resist()
    }
    fn has_nonlinear_charge(&self) -> bool {
        self.law.cap.enabled()
    }
    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let mut h = crate::fingerprint::Digest::new();
        h.bytes(b"FoundryDiode");
        let cap = self.law.cap;
        h.numbers(&[
            self.law.isat,
            self.law.vt,
            self.law.knee,
            self.law.reverse_knee,
            self.law.isr,
            self.law.vtr,
            cap.cjo,
            cap.vj,
            cap.m,
            cap.fc,
            cap.tt,
            self.kf,
            self.af,
        ]);
        if self.law.multiplier != 1. {
            h.numbers(&[self.law.multiplier]);
        }
        if self.law.itun != 0. {
            h.bytes(b"Tunneling");
            h.numbers(&[self.law.itun, self.law.vttun]);
        }
        if let Some(a) = self.law.avalanche {
            h.numbers(&[a.onset, a.vt]);
            if let Some(br) = a.direct {
                h.numbers(&[br.ibv]);
            }
        }
        Some(h.0)
    }
    fn white_noise_sources(&self, bias: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        let [p, n] = self.nodes;
        Ok(vec![(
            p,
            n,
            self.law.multiplier * super::shot_noise(self.law.current(bias[0] - bias[1]).0),
        )])
    }
    fn model_flicker(&self) -> bool {
        true
    }
    fn flicker_noise_sources(
        &self,
        bias: &[f64],
    ) -> crate::Result<Vec<(Node, Node, super::PowerLaw)>> {
        if self.kf == 0. || matches!(self.flicker, Flicker::OwnedByBottom) {
            return Ok(Vec::new());
        }
        let [p, n] = self.nodes;
        let v = bias[0] - bias[1];
        let mut current = self.law.current(v).0;
        if let Flicker::Combined(side) = &self.flicker {
            current += side.current(v).0;
        }
        Ok(vec![(
            p,
            n,
            super::PowerLaw {
                pwr: self.law.multiplier * (self.kf * detmath::pow(current.abs(), self.af)),
                exp: 1.,
            },
        )])
    }
    fn evaluate(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        let v = point.x[0] - point.x[1];
        let (i, g) = self.law.current(v);
        let cap = &self.law.cap;
        let (q, c) = cap.knee.at(v, cap.cjo, cap.m, cap.vj, cap.fc);
        // Scale each value once, before duplicating it with opposite signs.
        let m = self.law.multiplier;
        out.pair(i * m, g * m, (q + cap.tt * i) * m, (c + cap.tt * g) * m);
        EvalFlags::default()
    }
    fn dc_junctions(&self, visit: &mut dyn FnMut(Node, Node, f64, f64)) {
        let [p, n] = self.nodes;
        visit(p, n, self.law.isat, self.law.vt);
        visit(p, n, self.law.isr, self.law.vtr);
        if self.law.itun != 0. {
            visit(n, p, self.law.itun, self.law.vttun);
        }
    }
    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        let a = old[0] - old[1];
        let b = new[0] - new[1];
        if a == b {
            return 1.;
        }
        let limit = if let Some(br) = self.law.avalanche.filter(|x| b < -x.onset && b < a) {
            -br.onset - super::pnjlim(-br.onset - b, -br.onset - a, br.vt, 0.)
        } else {
            super::pnjlim(b, a, self.law.vt, self.law.vcrit)
        };
        let mut alpha = (limit - a) / (b - a);
        if self.law.itun != 0. {
            let reverse = super::pnjlim(-b, -a, self.law.vttun, self.law.vcrit_tun);
            alpha = alpha.min((-reverse - a) / (b - a));
        }
        alpha.clamp(1e-12, 1.)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn check_diffusion_partial(actual: (f64, f64, f64, f64), di: f64, dg: f64, tt: f64) {
        for (got, expected) in [
            (actual.0, di),
            (actual.1, dg),
            (actual.2, tt * di),
            (actual.3, tt * dg),
        ] {
            assert!(
                (got / expected - 1.).abs() < 1e-12,
                "{got:e} vs {expected:e}"
            );
        }
    }

    #[test]
    fn foundry_zero_is_breakdown_has_a_forward_right_derivative() -> crate::Result<()> {
        let process = FoundryDiodeModel {
            ik: 10e-3,
            ..Default::default()
        };
        let model = DiodeModel {
            isat: 0.,
            breakdown: Some((50., 1e-3)),
            foundry: Some(process),
            ..Default::default()
        };
        let (_, [bottom, _]) = model.foundry_partials(REF_TEMP, "is")?;
        // Keep the one-sided step below the high-injection cutoff.
        let h = 1e-24;
        let [right, _] = process.laws(DiodeModel { isat: h, ..model }, REF_TEMP)?;
        for v in [0.2, -1.] {
            let (di, dg, _, _) = bottom.evaluate(v)?;
            let (i, g) = right.current(v);
            assert!((di * h / i - 1.).abs() < 1e-12, "{di} vs {}", i / h);
            assert!((dg * h / g - 1.).abs() < 1e-12, "{dg} vs {}", g / h);
        }
        let err = bottom.evaluate(-50.).unwrap_err();
        assert!(err.to_string().contains("use a positive IS"), "{err}");
        Ok(())
    }

    #[test]
    fn foundry_is_partial_ignores_independent_leakage() -> crate::Result<()> {
        let tt = 2e-9;
        for exponent in -18..=-9 {
            for (isr, jtun) in [(1e-6, 0.), (0., 1e-6), (1e-6, 1e-6)] {
                let model = DiodeModel {
                    isat: 10_f64.powi(exponent),
                    foundry: Some(FoundryDiodeModel {
                        isr,
                        jtun,
                        ..Default::default()
                    }),
                    capacitance: DiodeCapacitance::new(1e-12, 1., 0.5, 0.5, tt)?,
                    ..Default::default()
                };
                let (_, [bottom, _]) = model.foundry_partials(REF_TEMP, "is")?;
                let r = (3. * model.vt).powi(3) * detmath::exp(-3.);
                check_diffusion_partial(bottom.evaluate(-1.)?, r - 1., 3. * r, tt);
                let z = 0.1 / model.vt;
                check_diffusion_partial(
                    bottom.evaluate(0.1)?,
                    detmath::expm1(z),
                    detmath::exp(z) / model.vt,
                    tt,
                );
            }
        }
        Ok(())
    }

    #[test]
    fn foundry_vt_partial_follows_the_recombination_cutoff() -> crate::Result<()> {
        let vt = K_OVER_Q * REF_TEMP;
        let tt = 1e-9;
        let isr = 1e-12;
        // M=0 leaves just the exponential at V or at the moving clamp.
        let model = DiodeModel {
            vt,
            foundry: Some(FoundryDiodeModel {
                isr,
                ..Default::default()
            }),
            capacitance: DiodeCapacitance::new(1e-12, 1., 0., 0.5, tt)?,
            ..Default::default()
        };
        let (_, [bottom, _]) = model.foundry_partials(REF_TEMP, "vt")?;
        for offset in [1e-6, 0., -1e-6] {
            let v = -3. * vt * (1. + offset);
            let (di, dg) = if offset > 0. {
                let r = detmath::exp(-3.) / (1. + offset).powi(3);
                let gr = isr * detmath::exp(-1.5) / (2. * vt);
                (
                    3. * model.isat * r / vt - 3. * gr,
                    -9. * model.isat * r / (v * vt),
                )
            } else {
                let z = v / vt;
                let g = model.isat * detmath::exp(z) / vt;
                (-z * g, -(1. + z) * g / vt)
            };
            check_diffusion_partial(bottom.evaluate(v)?, di, dg, tt);
        }
        Ok(())
    }

    #[test]
    fn foundry_partials_track_shared_breakdown_and_injection() -> crate::Result<()> {
        let process = FoundryDiodeModel {
            area: 2.,
            pj: 1.,
            jsw: 2e-14,
            multiplier: 3.,
            ik: 1e-2,
            ikr: 1e-4,
            ikp: 1e-3,
            isr: 4e-15,
            jtun: 1e-14,
            ..Default::default()
        };
        let model = DiodeModel {
            foundry: Some(process),
            breakdown: Some((4., 1e-3)),
            ..Default::default()
        };
        // Away from branch boundaries, independently rescale both laws
        // at a non-nominal temperature and compare logarithmic derivatives.
        let h = 1e-5;
        for axis in ["is", "vt"] {
            let (nominal, partials) = model.foundry_partials(330., axis)?;
            let at = |step: f64| {
                let mut m = model;
                if axis == "is" {
                    m.isat *= 1. + step;
                } else {
                    m.vt *= 1. + step;
                }
                process.laws(m, 330.)
            };
            let (lo, hi) = (at(-h)?, at(h)?);
            for (j, partial) in partials.iter().enumerate() {
                for v in [-3.96, -0.3, 0.64] {
                    let (il, gl) = lo[j].current(v);
                    let (ih, gh) = hi[j].current(v);
                    let (di, dg, _, _) = partial.evaluate(v)?;
                    for (d, delta) in [(di, ih - il), (dg, gh - gl)] {
                        let expected = process.multiplier * delta / (2. * h);
                        assert!(
                            (nominal * d - expected).abs() <= 2e-6 * expected.abs(),
                            "{axis} junction {j} at {v}: {} vs {expected}",
                            nominal * d
                        );
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn cached_depletion_matches_both_sides_of_the_rounded_knee() {
        for (cjo, vj, m, fc) in [
            (2e-12, 0.8, 0.45, 0.35),
            (1e-12, 0.7, 1., 0.),
            (1e-300, 1., 1100., 0.5),
            (1e-310, 0.8, 0.5, 0.37),
            (0., 1., 0.5, 0.5),
            (2e-12, 0.7, 0., 0.3),
        ] {
            let cache = DepletionKnee::new(cjo, m, vj, fc);
            let k = fc * vj;
            for v in [-1., -0., 0., k.next_down(), k, k.next_up(), k + 0.1] {
                let (q, c) = cache.at(v, cjo, m, vj, fc);
                let (qr, cr) = depletion(v, cjo, m, vj, fc);
                assert_eq!([q, c].map(f64::to_bits), [qr, cr].map(f64::to_bits));
            }
        }
    }

    #[test]
    fn low_ibv_uses_unshifted_onset_and_the_is_continuation() {
        let (bv, vt, isat) = (4., 0.03125, 1e-12);
        let threshold = isat * bv / vt;
        for ibv in [0., 0.1 * isat, threshold] {
            let b = Breakdown::new(bv, ibv, isat, vt).unwrap();
            let tangent = |v| junction_tangent(v, isat, vt, Some(b), false);
            for v in [-0., -bv + vt, -bv] {
                let (k, i, g) = tangent(v);
                let expected = diode_tangent(v, isat, vt);
                assert_eq!(
                    [k, i, g].map(f64::to_bits),
                    [expected.0, expected.1, expected.2].map(f64::to_bits)
                );
            }
            for z in [1., 80., 90.] {
                let v = -bv - z * vt;
                let (_, i, g) = tangent(v);
                let e = isat * z.min(80.).exp();
                assert!((i / e + 1. + (z - 80.).max(0.)).abs() < 1e-14);
                assert!((g * vt / e - 1.).abs() < 1e-14);
            }
        }
        for (bv, ibv, isat) in [
            (bv, threshold.next_up(), isat),
            (3. * vt, 2. * isat, isat),
            (bv, 1e-9, 0.),
        ] {
            let b = Breakdown::new(bv, ibv, isat, vt).unwrap();
            let (_, i, _) = junction_tangent(-bv, isat, vt, Some(b), false);
            assert_eq!(i.to_bits(), (-ibv).to_bits());
        }
    }

    #[test]
    fn weak_bias_vj_charge_partial_retains_quadratic_term() {
        let v = 2f64.powi(-60);
        for fc in [0., v / 2., 0.5] {
            for m in [0.5, 1., 2.] {
                let cap = DiodeCapacitance::new(2f64.powi(-40), 1., m, fc, 0.).unwrap();
                for bias in [-v, v] {
                    let (_, _, dq, _) = cap.depletion_partials(bias).unwrap()[1];
                    assert_eq!(dq, -m * 2f64.powi(-161));
                }
            }
        }
    }

    #[test]
    fn depletion_charge_partials_at_moving_knee_and_log_limit() {
        for fc in [0., 0.35] {
            for m in [0.4, 1. - 1e-7, 1., 1. + 1e-7, 1.4] {
                let cap = DiodeCapacitance::new(2e-12, 0.8, m, fc, 0.).unwrap();
                let knee = fc * cap.vj;
                for v in [-0.3, 0., knee - 0.01, knee, knee + 0.01, 0.7] {
                    for (name, nominal, dq, _) in cap.depletion_partials(v).unwrap() {
                        let charge = |p| {
                            let mut c = cap;
                            match name {
                                "cjo" => c.cjo = p,
                                "vj" => c.vj = p,
                                "m" => c.m = p,
                                _ => unreachable!(),
                            }
                            depletion(v, c.cjo, c.m, c.vj, c.fc).0
                        };
                        let step = nominal * 2e-5;
                        let (hi, lo) = (nominal + step, nominal - step);
                        let fd = (charge(hi) - charge(lo)) / (hi - lo);
                        if v == 0. {
                            assert_eq!((dq, fd), (0., 0.));
                        } else {
                            assert!(
                                (dq - fd).abs() < 1e-6 * fd.abs(),
                                "{name} at v={v}, m={m}, fc={fc}: dq={dq:e}, fd={fd:e}"
                            );
                        }
                    }
                }
            }
        }
    }
}
