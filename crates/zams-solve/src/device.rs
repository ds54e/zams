//! Terminal-local device laws. Currents and charges are positive into each terminal.
use crate::detmath;
use crate::{pnjlim, Node};
pub use zams_api::noise::NoiseCapability;
mod bjt;
pub mod finfet_rf_simd;
pub(crate) mod jfet;
pub use bjt::{Bjt, BjtModel, BjtType};
mod diode_charge;
pub(crate) use diode_charge::{
    diode_area, diode_tangent, junction_curvature, junction_tangent, Breakdown, DepletionScale,
    DiodeCharge, AVALANCHE_LIMIT,
};
pub use diode_charge::{DiodeCapacitance, DiodeModel, FoundryDiodeModel};
mod mos1;
pub(crate) use mos1::{MeyerGate, Oxide};
pub use mos1::{Mos1, MosType};
pub mod partial_eval;
mod smooth_switch;
pub(crate) use smooth_switch::SmoothSwitch;
pub mod soa_residual_split;
mod tabulated;
pub use tabulated::TabulatedPassive;

mod sensitivity;
pub(crate) use sensitivity::TransistorSensitivity;

/// Intrinsic channel drive in the conducting orientation, excluding junctions.
/// Current is signed into the active drain, which is pin S when reversed.
/// Separate the partials with respect to Vds, Vgs and Vbs so the caller
/// can account for tied terminals.
#[derive(Clone, Copy, Debug)]
pub struct ChannelDrive {
    pub reversed: bool,
    pub current: f64,
    pub drain_conductance: f64,
    pub gm: f64,
    pub gmbs: f64,
}

/// Fixed mutual flux law on two winding current rows.
pub struct Mutual(pub [Node; 2], pub f64);
impl DeviceEval for Mutual {
    fn noise_capability(&self) -> crate::NoiseCapability {
        crate::NoiseCapability::WhiteOnly
    }

    // This deterministic constitutive law adds no independent noise source.
    fn white_noise_sources(&self, _: &[f64]) -> crate::Result<Vec<(Node, Node, f64)>> {
        Ok(Vec::new())
    }

    fn checkpoint_fingerprint(&self) -> Option<u64> {
        let tag = crate::fnv1a(crate::FNV_OFFSET, b"K");
        Some(crate::fnv1a(tag, &self.1.to_le_bytes()))
    }
    fn nodes(&self) -> &[Node] {
        &self.0
    }
    fn has_constant_jacobian(&self) -> bool {
        true
    }
    fn is_time_invariant(&self) -> bool {
        true
    }
    fn has_nonlinear_resist(&self) -> bool {
        false
    }
    fn has_nonlinear_charge(&self) -> bool {
        true
    }
    fn charge_entry(&self, r: usize, c: usize) -> bool {
        r != c
    }
    fn charge_conserving_terminals(&self) -> bool {
        false
    }
    fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
        s.q.copy_from_slice(&[-self.1 * p.x[1], -self.1 * p.x[0]]);
        s.jq[1] = -self.1;
        s.jq[2] = -self.1;
        EvalFlags::default()
    }
}

pub(crate) fn positive_parameter(device: &str, key: &str, value: f64) -> crate::Result<()> {
    if !value.is_finite() || value <= 0. {
        return Err(crate::error(format!(
            "{device} {key} must be finite and positive, got {key}={value:?}"
        )));
    }
    Ok(())
}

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
    pub(crate) fn with_capacity(m: usize) -> Self {
        Self {
            f: Vec::with_capacity(m),
            q: Vec::with_capacity(m),
            jf: Vec::with_capacity(m * m),
            jq: Vec::with_capacity(m * m),
            dq_dt: Vec::with_capacity(m),
        }
    }

    pub fn clear(&mut self, m: usize) {
        if m == 2 {
            self.write_pair([0.; 2], [0.; 2], [0.; 4], [0.; 4]);
            return;
        }
        self.dq_dt.clear();
        for (v, len) in [
            (&mut self.f, m),
            (&mut self.q, m),
            (&mut self.jf, m * m),
            (&mut self.jq, m * m),
        ] {
            v.clear();
            v.resize(len, 0.);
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
    // Parallel copies share terminal voltages. Scale the entire local stamp
    // after evaluating one device so derivatives obey the same law.
    fn scale(&mut self, copies: f64) {
        if copies != 1. {
            for value in self
                .f
                .iter_mut()
                .chain(&mut self.jf)
                .chain(&mut self.q)
                .chain(&mut self.jq)
                .chain(&mut self.dq_dt)
            {
                *value *= copies;
            }
        }
    }

    fn pair(&mut self, f: f64, g: f64, q: f64, c: f64) {
        // Every pair entry is overwritten, including signed zeros.
        self.write_pair([f, -f], [q, -q], [g, -g, -g, g], [c, -c, -c, c]);
    }

    // Keep the fixed-size arrays local to the two callers. Most stamps
    // already have the right shape and only need their entries replaced.
    #[inline(always)]
    fn write_pair(&mut self, f: [f64; 2], q: [f64; 2], jf: [f64; 4], jq: [f64; 4]) {
        self.dq_dt.clear();
        if self.f.len() == 2 && self.q.len() == 2 && self.jf.len() == 4 && self.jq.len() == 4 {
            self.f.copy_from_slice(&f);
            self.q.copy_from_slice(&q);
            self.jf.copy_from_slice(&jf);
            self.jq.copy_from_slice(&jq);
            return;
        }
        self.f.clear();
        self.f.extend_from_slice(&f);
        self.q.clear();
        self.q.extend_from_slice(&q);
        self.jf.clear();
        self.jf.extend_from_slice(&jf);
        self.jq.clear();
        self.jq.extend_from_slice(&jq);
    }
}
#[derive(Clone, Copy, Debug, Default)]
pub struct EvalFlags {
    pub limited: bool,
    pub bound_step: Option<f64>,
}

/// SPICE critical voltage for Newton trial steps and the cold DC seed.
/// Taking logs separately also covers subnormal saturation currents.
pub(crate) fn junction_critical(isat: f64, vt: f64) -> f64 {
    vt * (detmath::log(vt / detmath::sqrt(2f64)) - detmath::log(isat))
}

pub(crate) fn shot_noise(current: f64) -> f64 {
    2. * 1.602176634e-19 * current.abs()
}

pub(crate) const BOLTZMANN: f64 = 1.380649e-23;

pub(crate) fn thermal_noise(temperature: f64, resistance: f64) -> f64 {
    4. * BOLTZMANN * temperature / resistance
}

/// One-sided stationary current noise density `pwr / frequency_hz^exp`.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PowerLaw {
    /// Density in A²/Hz at 1 Hz, finite and nonnegative.
    pub pwr: f64,
    /// Finite frequency exponent.
    pub exp: f64,
}

/// Resistor noise after geometry scaling. Each parallel copy has its
/// own independent source and carries one share of total current.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ResistorNoise {
    pub enabled: bool,
    pub kf: f64,
    pub af: f64,
    pub ef: f64,
    pub copies: f64,
}

impl ResistorNoise {
    pub fn from_model(
        get: impl Fn(&str) -> Option<f64>,
        length: f64,
        width: f64,
        copies: f64,
    ) -> crate::Result<Option<Self>> {
        if get("sw_et").unwrap_or(0.) != 0. {
            return Err(crate::error(
                "resistor sw_et must be zero (self-heating is unsupported)",
            ));
        }
        let enabled = get("isnoisy").or_else(|| get("noise")).unwrap_or(1.) != 0.;
        let kf = get("kf").unwrap_or(0.);
        if enabled && kf == 0. {
            return Ok(None);
        }
        let af = get("af").unwrap_or(1.);
        let ef = get("ef").unwrap_or(1.);
        let area = length * width;
        if ![kf, af, ef].iter().all(|&x| x.is_finite() && x >= 0.)
            || ![length, width, area, copies]
                .iter()
                .all(|&x| x.is_finite() && x > 0.)
            || !(kf / area).is_finite()
        {
            return Err(crate::error(
                "invalid resistor noise KF, AF, EF, geometry or multiplicity",
            ));
        }
        Ok(Some(Self {
            enabled,
            kf: if enabled { kf / area } else { 0. },
            af,
            ef,
            copies,
        }))
    }

    pub fn flicker(self, current: f64) -> PowerLaw {
        if !self.enabled || self.kf == 0. {
            return PowerLaw::default();
        }
        let pwr = if current == 0. {
            0.
        } else {
            self.copies * self.kf * detmath::pow(current.abs() / self.copies, self.af)
        };
        PowerLaw { pwr, exp: self.ef }
    }
}

impl PowerLaw {
    pub(crate) fn density(self, hz: f64) -> crate::Result<f64> {
        crate::complex::ScaledPower::from(self.pwr).density(hz, self.exp)
    }
}

pub(crate) trait NoiseDensity {
    fn density(self, hz: f64, exp: f64) -> crate::Result<f64>;
}

impl NoiseDensity for crate::complex::ScaledPower {
    fn density(self, hz: f64, exp: f64) -> crate::Result<f64> {
        // A DC sideband is singular even when its projected power vanishes.
        if !hz.is_finite() || hz <= 0. {
            return Err(crate::error(format!(
                "singular 1/f noise frequency {hz} Hz"
            )));
        }
        if self.is_zero() {
            return Ok(0.);
        }
        let scale = detmath::pow(hz, exp);
        let density = if scale.is_normal() {
            self.ratio(scale.into())
        } else {
            // Keep the denominator scaled too. A squared binary64 phasor
            // has exponents in [-2148, 2048], so four factors cover every
            // denominator that can yield a finite, nonzero density.
            let root = detmath::pow(hz, exp * 0.25);
            let scale = crate::complex::ScaledPower::from(root)
                .weighted(root)
                .weighted(root)
                .weighted(root);
            self.ratio(scale)
        };
        if !density.is_finite() {
            return Err(crate::error(format!(
                "non-finite 1/f noise density at {hz} Hz"
            )));
        }
        Ok(density)
    }
}

/// Receives the name, nominal value, fixed-bias partial and local AC gradient.
pub type BehavioralParameterSink<'a> = dyn FnMut(&str, f64, f64, &[f64]) + 'a;

pub trait DeviceEval: Send + Sync {
    /// A time-independent, voltage-controlled charge or resistance law
    /// that can be stamped entirely on the AX Newton boundary.
    fn ax_static_qr_eligible(&self) -> bool {
        false
    }

    /// Diagnostic label for a behavioral V/I law that needs grounded supplies
    /// established before its initial value and derivatives can be sampled.
    /// These laws stamp the first two terminals and only read any others.
    fn behavioral_source(&self) -> Option<&str> {
        None
    }

    /// Sample only after independent grounded supplies are known. A typed
    /// multiport can have a restricted domain without being a two-pin B law.
    fn needs_supply_seed(&self) -> bool {
        self.behavioral_source().is_some()
    }

    /// A finite change in a DC control can switch the law discontinuously.
    fn has_dc_discontinuity(&self) -> bool {
        false
    }

    /// Explain a failed behavioral charge or flux evaluation at this local
    /// bias. Called only for a non-finite stamp, outside the hot path.
    fn storage_error(&self, _bias: &[f64]) -> Option<String> {
        None
    }

    /// Record this device's terminals for checks across skipped cycles.
    /// Physical resistors can have nonlinear laws without being sources.
    fn needs_envelope_trace(&self) -> bool {
        false
    }

    /// Can a behavioral law leave its endpoint range during a clock skip?
    /// Both samples are in local terminal order at the same clock phase.
    fn crosses_envelope_boundary(
        &self,
        _time: f64,
        _from: &[f64],
        _to: &[f64],
        _rtol: f64,
    ) -> bool {
        false
    }

    /// Initialize private storage coordinates from the declared global UIC
    /// state before sampling charge. Only write the device's own auxiliary rows.
    fn seed_uic(&self, _state: &mut [f64]) {}

    /// Optional row-major Hessian of a behavioral source's scalar law
    /// at DC. The first two terminals stamp the law with opposite signs.
    fn behavioral_hessian(&self, _bias: &[f64]) -> Option<Vec<f64>> {
        None
    }

    /// For each named parameter of a scalar behavioral source, report its
    /// nominal value and the partial of the law at fixed bias. For AC also
    /// report the gradient of the partial in local node order. The first
    /// two terminals stamp the law with opposite signs.
    fn behavioral_parameters(
        &self,
        _bias: &[f64],
        _ac: bool,
        _add: &mut BehavioralParameterSink<'_>,
    ) {
    }

    /// Check instance parameters before the builder samples the device at its initial bias.
    fn validate_parameters(&self) -> crate::Result<()> {
        Ok(())
    }
    /// Nonlinear two-terminal I(V) laws can also have multiple operating
    /// points. Opt in only for monotone laws so a secant cannot skip a branch.
    fn allows_dc_prediction(&self) -> bool {
        self.nodes().len() <= 2 && !self.has_nonlinear_resist()
    }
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
    /// True only when both current and charge Jacobians are constant
    /// at every time and bias, including any branch-current derivatives.
    fn has_constant_jacobian(&self) -> bool {
        false
    }
    /// Can each private ddt argument be differentiated with constant
    /// weights? The outer source may still multiply a rate by a live input.
    fn has_affine_derivative_arguments(&self) -> bool {
        self.has_constant_jacobian()
    }
    /// Identify an incremental shunt g0 ± f(u) at a free node, where
    /// every control u has prescribed voltage. Return the node, whether
    /// f is added, and an identity for f including its control connections.
    /// Equal identities must give identical modulation at every bias.
    fn shunt_modulation(&self, _pinned: &[bool]) -> Option<(Node, bool, String)> {
        None
    }
    /// With the indicated voltages held at DC, are all other columns of
    /// both Jacobians constant? The DC columns remain live for PAC drives.
    fn has_constant_feedback(&self, _fixed: &dyn Fn(Node) -> bool) -> bool {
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
    /// Validate the small-signal stamp for AC, noise and STB derivatives,
    /// even when the device's own parameters are fixed.
    fn check_ac_sensitivity(&self) -> crate::Result<()> {
        Ok(())
    }
    /// Validate mismatch evaluated by differencing two complete AC sweeps.
    fn check_paired_ac_mismatch(&self) -> crate::Result<()> {
        self.check_ac_sensitivity()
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
    /// Exact derivatives of local G and C with respect to a terminal bias,
    /// when the model supplies them.
    fn ac_jacobian_partial(&self, _x: &[f64], _axis: usize, _out: &mut LocalStamp) -> bool {
        false
    }
    /// Whether the AC capacitance matrix is the derivative of terminal
    /// charges, so mixed bias derivatives commute in the AC adjoint.
    fn ac_charge_integrable(&self) -> bool {
        true
    }
    /// Analytic d²Q/dV² for a pure two-terminal charge law, with V = V0 - V1.
    fn ac_charge_curvature(&self, _v: f64) -> Option<f64> {
        None
    }
    /// Append branch voltages at which the differential capacitance jumps.
    fn charge_corners(&self, _corners: &mut Vec<(Node, Node, f64)>) {}
    /// One-sided dQ/dV at a reported two-terminal corner. Only the
    /// differentiated current projection uses this outgoing tangent.
    fn outgoing_capacitance(&self, _knee: f64, _rising: bool) -> Option<f64> {
        None
    }
    /// For an HB tangent controlled by a branch voltage, append the voltage
    /// knots separating its smooth regions and return the controlling terminals.
    /// An empty knot list declares a smooth law over the full voltage range.
    fn hb_voltage_regions(&self, _knots: &mut Vec<f64>) -> Option<[Node; 2]> {
        None
    }
    /// True only for a control pin which never stamps flow or charge,
    /// including constant terms invisible to the Jacobian.
    fn read_only_terminal(&self, _row: usize) -> bool {
        false
    }
    /// True only when this node is exclusively an insulated gate of this
    /// stamp, with no DC current and all gate storage represented by Q(V).
    fn insulated_gate(&self, _pin: Node) -> bool {
        false
    }
    /// True if this stamp packs unrelated instances, whose pins must not couple
    /// in the assembled Jacobian. Its flow and charge derivatives then get
    /// matrix slots only on resist_entry and charge_entry, which must cover
    /// every analysis. Other devices keep the full product of their pins.
    fn packs_instances(&self) -> bool {
        false
    }
    /// Structural support of the DC current Jacobian over all biases.
    fn resist_entry(&self, _row: usize, _col: usize) -> bool {
        true
    }
    /// Dependencies for the DC block solve after imposing any independent
    /// algebraic constraints on private device variables.
    fn dc_block_entry(&self, row: usize, col: usize) -> bool {
        self.resist_entry(row, col)
    }
    /// A control of a private ddt argument whose rate depends on a source slope.
    fn derivative_input(&self, _col: usize) -> bool {
        false
    }
    /// Structural support over all biases. Override for sparse terminal charge laws.
    fn charge_entry(&self, _row: usize, _col: usize) -> bool {
        self.has_nonlinear_charge()
    }
    /// Plates receiving exactly opposite charge stamps, independent of
    /// any additional control voltages in the device Jacobian.
    fn charge_plates(&self) -> Option<[Node; 2]> {
        None
    }
    fn charge_conserving_terminals(&self) -> bool {
        true
    }
    /// Reset a workspace stamp dedicated to this device. On first use its
    /// vectors are empty. Subsequent calls may rely on unwritten slots staying
    /// zero. Samples shared between devices always use `LocalStamp::clear`.
    fn clear_stamp(&self, out: &mut LocalStamp) {
        out.clear(self.nodes().len());
    }
    /// Small-signal linearization at the solved DC bias.
    fn evaluate_ac(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags {
        self.evaluate(point, out)
    }
    fn evaluate(&self, point: &EvalPoint<'_>, out: &mut LocalStamp) -> EvalFlags;
    /// Visit exponential junctions for cold DC initialization, in anode,
    /// cathode, saturation current and effective thermal voltage order.
    fn dc_junctions(&self, _visit: &mut dyn FnMut(Node, Node, f64, f64)) {}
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
    use crate::detmath::{exp, expm1, log as logarithm, log1p};
    let knee = fc * pb;
    let u = v.min(knee);
    let ratio = -u / pb;
    let log = if v > knee {
        log1p(-fc)
    } else if ratio.is_infinite() {
        logarithm(-u) - logarithm(pb)
    } else {
        log1p(ratio)
    };
    if m == 0. || v == 0. {
        return DepletionCurve {
            base: (c0 * u, c0),
            at_bias: (c0 * v, c0),
            log,
        };
    }
    let exponent = -m * log;
    let mut c = c0 * exp(exponent);
    if !c.is_normal() {
        c = exp(logarithm(c0) + exponent);
    }
    let power = 1. - m;
    let z = power * log;
    let integral = if z == 0. { log } else { expm1(z) / power };
    let mut q = -c0 * (pb * integral);
    if u != 0. && !q.is_normal() {
        // Compute the scale and power together when their product is
        // representable but an intermediate overflows or underflows.
        q = if log == 0. {
            c0 * u
        } else {
            let log_integral = if z == 0. {
                logarithm(log.abs())
            } else {
                let log_numerator = if z > 700. {
                    z
                } else {
                    logarithm(expm1(z).abs())
                };
                log_numerator - logarithm(power.abs())
            };
            exp(logarithm(c0) + logarithm(pb) + log_integral).copysign(u)
        };
    }
    let at_bias = if v <= knee {
        (q, c)
    } else {
        let d = v - knee;
        let mut delta = c * (m * (d / pb) / (1. - fc));
        if !delta.is_normal() {
            delta = exp(logarithm(c0) + exponent + logarithm(m) + logarithm(d)
                - logarithm(pb)
                - log1p(-fc));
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
        let (_, i, g) = diode_tangent(v, self.isat, self.vt);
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
    fn allows_dc_prediction(&self) -> bool {
        self.isat >= 0. && self.vt > 0.
    }
    fn hb_voltage_regions(&self, knots: &mut Vec<f64>) -> Option<[Node; 2]> {
        knots.push(0.5 * self.pb);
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
    fn dc_junctions(&self, visit: &mut dyn FnMut(Node, Node, f64, f64)) {
        visit(self.terminals[0], self.terminals[1], self.isat, self.vt);
    }
    fn damping(&self, old: &[f64], new: &[f64]) -> f64 {
        let a = old[0] - old[1];
        let b = new[0] - new[1];
        if a == b {
            return 1.;
        }
        let critical = junction_critical(self.isat, self.vt);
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
