//! Single-level, per-tone intercepts and their coupled HB adjoints.
//!
//! For [solve], the voltage SIN in the deck is a DC and phase template at the beat
//! frequency. Its positive peak amplitude drives **each** of the two bins.
//! Positive-frequency coefficients in [HarmonicBalance] are half phasors.
//! Powers use peak²/(2 R), with fixed input and output reference impedances.
//! Each side uses its adjacent carrier. These are finite-drive intercepts,
//! without extrapolation to zero drive or an assumption of equal output gain.
//! [Circuit::hb_imd3] uses two actual SIN sources and available input power.
//!
//! One sparse factorization of the full real HB Jacobian serves four real
//! transpose solves. The power and intercept readouts are linear combinations
//! of these adjoints. Only local stamp projections scale with parameter count.

use crate::{
    checkpoint_sens::MosPartial,
    complex::ComplexSum,
    error,
    linear::{Backend, LinearLu, Matrix},
    AnalyticWaveform, Circuit, CircuitBuilder, Complex64 as Z, DcMismatchParameter,
    HarmonicBalance, LocalStamp, Node, Result, SpiceDeck, SpiceTemplate, GROUND,
};
use std::collections::{BTreeMap, BTreeSet};
use std::f64::consts::{LN_10, TAU};
use zams_osdi::abi::ANALYSIS_TRAN;

#[expect(
    clippy::duplicate_mod,
    reason = "power_fsm keeps the portable digest private"
)]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

const RESIDUAL_LIMIT: f64 = 1e-12;

pub(crate) fn check_residual(worst: f64) -> Result<f64> {
    if !worst.is_finite() || worst > RESIDUAL_LIMIT {
        return Err(error(format!("unconverged two-tone HB residual {worst:e}")));
    }
    Ok(worst)
}

#[derive(Clone, Copy, Debug)]
pub struct Iip3Config<'a> {
    pub base_hz: f64,
    /// Ascending positive multiples of base_hz.
    pub tones: [usize; 2],
    /// Highest retained bin on the beat grid, at most 31.
    pub harmonics: usize,
    /// Single-ended output voltage node.
    pub output: &'a str,
    pub input_ohm: f64,
    pub load_ohm: f64,
    pub workers: usize,
}

/// Entries are ordered lower, upper. Voltages are peak amplitudes.
/// For a gradient each field is the signed derivative in its stated units
/// per unit of the corresponding parameter.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Metrics {
    pub fund_v: [f64; 2],
    pub im3_v: [f64; 2],
    pub fund_dbm: [f64; 2],
    pub im3_dbm: [f64; 2],
    pub input_dbm: f64,
    pub iip3_dbm: [f64; 2],
    pub oip3_dbm: [f64; 2],
}

impl Metrics {
    pub(crate) fn from_peaks(
        peaks: [f64; 4],
        residual_inf: f64,
        input_peak: f64,
        input_ohm: f64,
        load_ohm: f64,
    ) -> Result<Self> {
        if !resolved_im3(peaks, residual_inf) {
            return Err(error("unresolved two-tone IM3 product"));
        }
        Self::new(
            peaks,
            peaks.map(|v| dbm(v, load_ohm)),
            dbm(input_peak, input_ohm),
        )
    }

    // The intercepts are affine in dBm, so the same expression applies
    // both to values and to their directional derivatives.
    fn new([a, b, lo, hi]: [f64; 4], [fa, fb, pl, pu]: [f64; 4], input_dbm: f64) -> Result<Self> {
        let half_gap = [(fa - pl) * 0.5, (fb - pu) * 0.5];
        let result = Self {
            fund_v: [a, b],
            im3_v: [lo, hi],
            fund_dbm: [fa, fb],
            im3_dbm: [pl, pu],
            input_dbm,
            iip3_dbm: half_gap.map(|d| input_dbm + d),
            oip3_dbm: [fa + half_gap[0], fb + half_gap[1]],
        };
        if !result.values().all(f64::is_finite) {
            return Err(error("non-finite two-tone metric or derivative"));
        }
        Ok(result)
    }

    fn values(self) -> impl Iterator<Item = f64> {
        [self.input_dbm].into_iter().chain(
            [
                self.fund_v,
                self.im3_v,
                self.fund_dbm,
                self.im3_dbm,
                self.iip3_dbm,
                self.oip3_dbm,
            ]
            .into_iter()
            .flatten(),
        )
    }
}

fn dbm(peak: f64, ohm: f64) -> f64 {
    20. * peak.log10() + 10. * (500_f64.log10() - ohm.log10())
}

// Both the magnitude adjoint and the log-power slope divide by the bin
// magnitude. Require a margin over the measured residual even for tiny RF
// signals, and over roundoff relative to each adjacent carrier.
fn resolved_im3([a, b, lo, hi]: [f64; 4], residual_inf: f64) -> bool {
    let floor = 1e4 * residual_inf.max(1e-16);
    [(lo, a), (hi, b)]
        .into_iter()
        .all(|(im3, fund)| im3 > floor && im3 > 1e-12 * fund)
}

/// Finite-drive intercepts on independent phase axes, ordered by increasing
/// carrier frequency. The higher tone is muted for the blocker reference.
#[derive(Debug)]
pub struct QpIip3Report {
    pub orbit: crate::QpHarmonicBalance,
    pub unblocked: HarmonicBalance,
    pub metrics: Metrics,
    /// Largest retained |F + jωQ - drive| on the shifted verification grid
    /// (KCL in A, KVL in V), including the refinement solves.
    pub residual_inf: f64,
    /// Maximum absolute IM3 level change on order and grid refinement.
    pub im3_drift_db: [f64; 2],
    /// Difference product relative to the lower carrier, if resolved.
    pub im2_diff_dbc: Option<f64>,
    /// Change in lower carrier gain due to the higher tone (loss < 0).
    pub blocker_gain_db: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Gradient {
    pub parameter: String,
    pub nominal: f64,
    pub derivative: Metrics,
}

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Work {
    pub hb_solves: usize,
    pub hb_matvecs: usize,
    /// Factorizations of the final coupled Jacobian for the reverse pass.
    pub factorizations: usize,
    pub transpose_solves: usize,
}

#[derive(Debug)]
pub struct Iip3Report {
    pub orbit: HarmonicBalance,
    pub tones: [usize; 2],
    pub im3_bins: [usize; 2],
    pub residual_inf: f64,
    pub metrics: Metrics,
    pub gradients: Vec<Gradient>,
    /// Indices into gradients, largest |p d(IIP3)/dp| first on each side.
    pub culprits: [Vec<usize>; 2],
    pub work: Work,
}

impl Iip3Report {
    /// Hash the spectrum, metrics, work and ranked gradients in a fixed
    /// order, including the sign of zero. Worker count is deliberately absent.
    pub fn sha256(&self) -> String {
        let mut bytes = b"zams.iip3/1".to_vec();
        let word = |n: usize| (n as u64).to_le_bytes();
        for n in self.tones.into_iter().chain(self.im3_bins).chain([
            self.orbit.fft_size,
            self.orbit.harmonics.len(),
            self.orbit.harmonics.first().map_or(0, Vec::len),
            self.work.hb_solves,
            self.work.hb_matvecs,
            self.work.factorizations,
            self.work.transpose_solves,
            self.gradients.len(),
        ]) {
            bytes.extend(word(n));
        }
        let spectrum = self
            .orbit
            .harmonics
            .iter()
            .flatten()
            .flat_map(|z| [z.re, z.im]);
        for x in [self.orbit.frequency_hz, self.residual_inf]
            .into_iter()
            .chain(spectrum)
            .chain(self.metrics.values())
        {
            bytes.extend(x.to_le_bytes());
        }
        for g in &self.gradients {
            bytes.extend(word(g.parameter.len()));
            bytes.extend(g.parameter.as_bytes());
            bytes.extend(g.nominal.to_le_bytes());
            bytes.extend(g.derivative.values().flat_map(f64::to_le_bytes));
        }
        for side in &self.culprits {
            bytes.extend(side.iter().copied().flat_map(word));
        }
        portable_sha::hex(&portable_sha::sha256_bytes(&bytes))
    }
}

struct Drive {
    name: String,
    peak: f64,
    unit: Z,
}

enum Axis {
    Primitive(String),
    // The shared sensitivity stamp uses per-copy card units for parallel
    // resistors (R_eff = R/M) and bare diodes (IS_eff = IS*M).
    // Two-tone parameters use flattened SI units (`slopes *= scale`, `nominal /= scale`).
    ScaledPrimitive {
        key: String,
        scale: f64,
    },
    // The diode sensitivity stamp uses nominal n*kT/q as its coordinate.
    Emission {
        vt: String,
        n: f64,
    },
    Mos {
        instance: String,
        field: &'static str,
    },
    Amplitude,
}

struct Plan {
    drive: Drive,
    axes: BTreeMap<String, Axis>,
}

impl Plan {
    fn add_axis(axes: &mut BTreeMap<String, Axis>, key: String, axis: Axis) -> Result<()> {
        use std::collections::btree_map::Entry;
        match axes.entry(key) {
            Entry::Occupied(e) => Err(error(format!("ambiguous two-tone parameter {}", e.key()))),
            Entry::Vacant(e) => {
                e.insert(axis);
                Ok(())
            }
        }
    }

    fn bind(deck: &SpiceDeck, base_hz: f64) -> Result<Self> {
        let mut axes = BTreeMap::new();
        let mut add = |key, axis| Self::add_axis(&mut axes, key, axis);
        let mut drive = None;
        let mut names = BTreeSet::new();
        for e in deck.elements() {
            let name = e.name.to_ascii_lowercase();
            if !names.insert(name.clone()) {
                return Err(error(format!("ambiguous two-tone device {name}")));
            }
            let model = e.args.first().and_then(|key| deck.models.get(key));
            // Reject any separate multiplier before binding even a subset.
            // Elaboration folds scalar R/L/C into effective values and passes
            // copies to bare diodes; model-backed diodes and MOS1 carry copies
            // on the device stamp.
            let supported_multiplier = matches!(e.kind, 'r' | 'c' | 'l')
                || (e.kind == 'd' && model.is_none() && e.args.len() == 2);
            if !supported_multiplier && e.multiplier != 1. {
                return Err(error(format!("unsupported two-tone multiplier on {name}")));
            }
            let unsupported = || error(format!("unsupported two-tone device {name}"));
            match e.kind {
                'v' if e.args.iter().any(|s| s == "sin") => {
                    let args = e
                        .args
                        .iter()
                        .skip_while(|s| *s != "sin")
                        .skip(1)
                        .map(|s| crate::expr::number(s))
                        .collect::<Result<Vec<_>>>()?;
                    let (step, stop) = deck.tran.unwrap_or((1e-12, 1.));
                    let sin = AnalyticWaveform::parse("sin", &args, step, stop)?
                        .hb_sin_parameters(base_hz)
                        .ok_or_else(unsupported)?;
                    if drive.is_some() || sin.amplitude <= 0. {
                        return Err(error("expected one positive voltage SIN template"));
                    }
                    drive = Some(Drive {
                        name: name.clone(),
                        peak: sin.amplitude,
                        unit: sin
                            .unit_tone
                            .ok_or_else(|| error("invalid SIN at HB base frequency"))?,
                    });
                    let offset = format!("{name}.offset");
                    add(offset.clone(), Axis::Primitive(offset))?;
                    add(format!("{name}.amplitude"), Axis::Amplitude)?;
                }
                'v' | 'i' if e.args.len() == 1 || e.args.len() == 2 && e.args[0] == "dc" => {
                    add(name.clone(), Axis::Primitive(name))?;
                }
                'r' | 'c' | 'l' if e.args.len() == 1 && model.is_none() => {
                    let axis = if e.kind == 'r' && e.multiplier != 1. {
                        Axis::ScaledPrimitive {
                            key: name.clone(),
                            scale: e.multiplier,
                        }
                    } else {
                        Axis::Primitive(name.clone())
                    };
                    add(name, axis)?;
                }
                'd' => {
                    let value = |key| model?.numeric.iter().find(|(k, _)| k == key).map(|p| p.1);
                    let is = format!("{name}.is");
                    let is_axis = if model.is_none() && e.args.len() == 2 && e.multiplier != 1. {
                        Axis::ScaledPrimitive {
                            key: is.clone(),
                            scale: e.multiplier.recip(),
                        }
                    } else {
                        Axis::Primitive(is.clone())
                    };
                    add(is, is_axis)?;
                    let vt = format!("{name}.vt");
                    if model.is_none() && e.args.len() == 2 {
                        add(vt.clone(), Axis::Primitive(vt))?;
                    } else {
                        add(
                            format!("{name}.n"),
                            Axis::Emission {
                                vt,
                                n: value("n").unwrap_or(1.),
                            },
                        )?;
                    }
                    if value("cjo").is_some_and(|x| x > 0.) {
                        add(
                            format!("{name}.cj0"),
                            Axis::Primitive(format!("{name}.cjo")),
                        )?;
                    }
                    if value("rs").is_some_and(|x| x > 0.) {
                        let rs = format!("{name}.rs");
                        add(rs.clone(), Axis::Primitive(rs))?;
                    }
                }
                'm' if model.is_some_and(|m| m.is_mos1()) && !deck.meyer_mos1 => {
                    for field in ["w", "l", "vto", "kp", "lambda"] {
                        add(
                            format!("{name}.{field}"),
                            Axis::Mos {
                                instance: name.clone(),
                                field,
                            },
                        )?;
                    }
                }
                _ => return Err(unsupported()),
            }
        }
        Ok(Self {
            drive: drive.ok_or_else(|| error("missing voltage SIN template"))?,
            axes,
        })
    }

    fn select(&mut self, names: &[&str]) -> Result<Vec<(String, Axis)>> {
        if names.is_empty() {
            return Ok(std::mem::take(&mut self.axes).into_iter().collect());
        }
        names
            .iter()
            .map(|name| {
                self.axes
                    .remove_entry(&name.to_ascii_lowercase())
                    .ok_or_else(|| error(format!("unknown or repeated two-tone parameter {name}")))
            })
            .collect()
    }
}

// Group the independent real coordinates of one MNA unknown together:
// DC, Re X1, Im X1, ..., Re XK, Im XK. There is no imaginary DC variable.
struct Grid {
    k: usize,
    omega: f64,
    roots: Vec<Z>,
}

impl Grid {
    fn new(orbit: &HarmonicBalance) -> Self {
        let n = orbit.fft_size;
        Self {
            k: orbit.harmonics.len() - 1,
            omega: TAU * orbit.frequency_hz,
            roots: (0..n)
                .map(|j| Z::unit_degrees(-360. * j as f64 / n as f64))
                .collect(),
        }
    }

    fn re(&self, row: usize, h: usize) -> usize {
        row * (2 * self.k + 1) + (2 * h).saturating_sub(1)
    }

    // Only the retained prefix is needed. Remove the constant before each
    // non-DC projection so fixed linear stamps never leak into mixing terms.
    fn spectrum(&self, x: &[f64], highest: usize) -> Vec<Z> {
        let mut bins = vec![Z::default(); highest + 1];
        bins[0].re = x[0];
        if x.iter().all(|&v| v == x[0]) {
            return bins;
        }
        let scale = 1. / x.len() as f64;
        bins[0].re = crate::compensated_sum(x.iter().copied()) * scale;
        for (h, bin) in bins.iter_mut().enumerate().skip(1) {
            let mut sum = ComplexSum::default();
            for (j, &v) in x.iter().enumerate() {
                sum.add(self.roots[h * j % x.len()] * (v - x[0]));
            }
            *bin = sum.value() * scale;
        }
        bins
    }

    // The circuit retains all DC biases but its template swing is zeroed.
    // Reconstruct the physical residual independently of Newton's scaled test.
    fn residual(
        &self,
        c: &Circuit,
        states: &[Vec<f64>],
        source: Node,
        tones: [usize; 2],
        drive: Z,
    ) -> Result<f64> {
        let samples = states
            .iter()
            .map(|x| Ok((c.flow(0., x)?, c.charges(x)?)))
            .collect::<Result<Vec<_>>>()?;
        let mut worst = 0_f64;
        for row in 0..states[0].len() {
            let f = self.spectrum(
                &samples.iter().map(|s| s.0[row]).collect::<Vec<_>>(),
                self.k,
            );
            let q = self.spectrum(
                &samples.iter().map(|s| s.1[row]).collect::<Vec<_>>(),
                self.k,
            );
            for h in 0..=self.k {
                let mut r = f[h] + Z::new(0., self.omega * h as f64) * q[h];
                if row == source.0 && tones.contains(&h) {
                    r -= drive;
                }
                if !r.is_finite() {
                    return Err(error("non-finite two-tone HB residual"));
                }
                worst = worst.max(r.abs());
            }
        }
        check_residual(worst)
    }

    fn jacobian(&self, c: &Circuit, states: &[Vec<f64>]) -> Result<Matrix> {
        let samples = states
            .iter()
            .map(|x| c.transient_jacobians(0., x))
            .collect::<Result<Vec<_>>>()?;
        let dim = states[0].len();
        let mut jac = Matrix::new(dim * (2 * self.k + 1));
        for row in 0..dim {
            // A device can turn off on only part of the orbit.
            let cols: BTreeSet<_> = samples
                .iter()
                .flat_map(|(g, c)| g.row(row).iter().chain(c.row(row)))
                .map(|&(col, _)| col)
                .collect();
            for col in cols {
                let mut flow = Vec::with_capacity(samples.len());
                let mut charge = Vec::with_capacity(samples.len());
                for (g, c) in &samples {
                    flow.push(g.get(row, col));
                    charge.push(c.get(row, col));
                }
                let g = self.spectrum(&flow, 2 * self.k);
                let c = self.spectrum(&charge, 2 * self.k);
                for h in 0..=self.k {
                    let i = self.re(row, h);
                    let jw = Z::new(0., self.omega * h as f64);
                    // dR_h = sum_l (G_{h-l} + j h omega C_{h-l}) dX_l.
                    // Conjugate G and C separately for negative indices.
                    // The charge frequency is that of the residual row.
                    for l in 0..=self.k {
                        let j = self.re(col, l);
                        let diff = |a: &[Z]| if h >= l { a[h - l] } else { a[l - h].conj() };
                        let pos = diff(&g) + jw * diff(&c);
                        let neg = if l == 0 {
                            Z::default()
                        } else {
                            g[h + l] + jw * c[h + l]
                        };
                        let real = pos + neg;
                        let imag = pos - neg;
                        jac.add(i, j, real.re);
                        if h > 0 {
                            jac.add(i + 1, j, real.im);
                        }
                        if l > 0 {
                            jac.add(i, j + 1, -imag.im);
                            if h > 0 {
                                jac.add(i + 1, j + 1, imag.re);
                            }
                        }
                    }
                }
            }
        }
        Ok(jac)
    }
}

struct Dual {
    /// Time-domain weights for partial F and partial Q at each phase.
    weights: Vec<Vec<(f64, f64)>>,
    amplitude: f64,
}

impl Dual {
    fn project(
        grid: &Grid,
        lambda: &[f64],
        orbit: &HarmonicBalance,
        source: Node,
        tones: [usize; 2],
        unit: Z,
    ) -> Self {
        let mut wave = orbit.clone();
        let mut amplitude = 0.;
        let scale = 1. / orbit.fft_size as f64;
        for (h, band) in wave.harmonics.iter_mut().enumerate() {
            for (row, z) in band.iter_mut().enumerate() {
                let i = grid.re(row, h);
                // The transpose of the normalized, positive-bin DFT counts
                // each bin once, while real synthesis counts both signs.
                *z = if h == 0 {
                    Z::new(lambda[i] * scale, 0.)
                } else {
                    if row == source.0 && tones.contains(&h) {
                        amplitude -= lambda[i] * unit.re + lambda[i + 1] * unit.im;
                    }
                    Z::new(lambda[i], lambda[i + 1]) * (0.5 * scale)
                };
            }
        }
        let flow = wave.phase_states();
        // Periodic integration by parts transfers d/dt onto the dual.
        for (h, band) in wave.harmonics.iter_mut().enumerate() {
            for z in band {
                *z = Z::new(0., -grid.omega * h as f64) * *z;
            }
        }
        let weights = flow
            .into_iter()
            .zip(wave.phase_states())
            .map(|(f, q)| f.into_iter().zip(q).collect())
            .collect();
        Self { weights, amplitude }
    }
}

impl Axis {
    fn contract(
        &self,
        c: &Circuit,
        states: &[Vec<f64>],
        duals: &[Dual],
        peak: f64,
    ) -> Result<(f64, [f64; 4])> {
        let mut slopes = [0.; 4];
        let nominal = match self {
            Self::Amplitude => {
                for (slope, dual) in slopes.iter_mut().zip(duals) {
                    *slope = dual.amplitude;
                }
                peak
            }
            Self::Primitive(key)
            | Self::ScaledPrimitive { key, .. }
            | Self::Emission { vt: key, .. } => {
                let param = DcMismatchParameter::Primitive(key.clone());
                let mut nominal = 0.;
                for (slope, dual) in slopes.iter_mut().zip(duals) {
                    let samples = states
                        .iter()
                        .zip(&dual.weights)
                        .map(|(x, w)| (0., x.as_slice(), ANALYSIS_TRAN, w.as_slice()));
                    let partial = c.transient_derivative(&param, samples)?;
                    *slope = partial.derivative;
                    nominal = partial.nominal;
                }
                if let Self::Emission { n, .. } = self {
                    slopes = slopes.map(|v| v * (nominal / n));
                    nominal = *n;
                } else if let Self::ScaledPrimitive { scale, .. } = self {
                    slopes = slopes.map(|v| v * scale);
                    nominal /= scale;
                }
                nominal
            }
            Self::Mos { instance, field } => {
                let mos = c
                    .mos1_instance(instance)
                    .ok_or_else(|| error("missing MOS1 stamp"))?;
                let partial = MosPartial::new(mos, None, field, mos.multiplier)
                    .ok_or_else(|| error("unsupported MOS1 partial"))?;
                let rows = mos.terminals.map(|node| c.residual_row(node));
                let mut stamp = LocalStamp::default();
                for (j, x) in states.iter().enumerate() {
                    partial.evaluate(0., x, ANALYSIS_TRAN, &mut stamp);
                    for (i, row) in rows.iter().enumerate().filter(|(_, row)| **row != GROUND) {
                        for (slope, dual) in slopes.iter_mut().zip(duals) {
                            let (wf, wq) = dual.weights[j][row.0];
                            *slope += wf * stamp.f[i] + wq * stamp.q[i];
                        }
                    }
                }
                partial.nominal
            }
        };
        if !nominal.is_finite() {
            return Err(error("non-finite two-tone parameter"));
        }
        Ok((nominal, slopes))
    }
}

/// Solve one SPICE point and differentiate all supported flattened devices
/// (empty selection) or a case-insensitive list of individual parameters.
/// R, L, C and DC sources use bare instance names. The SIN accepts .offset
/// and .amplitude. Standard diodes accept .is, .n, active .cj0 and .rs
/// (literal IS/VT pairs use .vt). MOS1 uses .w, .l, .vto, .kp, .lambda
/// in intrinsic SI units at operating temperature, with signed VTO.
/// Parameters belong to individual instances, including for shared models.
/// Scalar passives and literal IS use their flattened values (`R/m`, `L/m`,
/// `C*m`, `IS*m`). Model parameters are per copy. Separate multipliers on
/// current sources and bare diodes are unsupported.
/// The drive phase, frequencies and reference impedances are fixed.
pub fn solve(
    template: &SpiceTemplate,
    point: usize,
    config: Iip3Config<'_>,
    parameters: &[&str],
) -> Result<Iip3Report> {
    if config.workers == 0
        || !(1..=31).contains(&config.harmonics)
        || [config.base_hz, config.input_ohm, config.load_ohm]
            .iter()
            .any(|&v| !v.is_finite() || v <= 0.)
    {
        return Err(error("invalid two-tone grid, impedance or worker count"));
    }
    // Bind exactly the same resolved deck used for the forward circuit.
    // The empty model cache refuses native libraries.
    let mut c = CircuitBuilder::new().build()?;
    let mut plan = None;
    c.apply_parameters_with(template, point, &[], &Default::default(), |deck, _| {
        plan = Some(Plan::bind(deck, config.base_hz)?);
        Ok(())
    })?;
    let mut plan = plan.ok_or_else(|| error("missing two-tone deck"))?;
    // A foundry diode can have a perfectly valid HB stamp without
    // supporting the standard junction partials. Reject it even for a
    // subset request that happens to omit its parameters.
    for axis in plan.axes.values() {
        if let Axis::Emission { vt, .. } = axis {
            c.transient_derivative(
                &DcMismatchParameter::Primitive(vt.clone()),
                std::iter::empty(),
            )?;
        }
    }
    let axes = plan.select(parameters)?;
    let drive = plan.drive;
    let source = c
        .branch(&drive.name)
        .ok_or_else(|| error("invalid SIN branch"))?;
    let output = c
        .probe_node(config.output)
        .ok_or_else(|| error("unknown two-tone output"))?;
    c.set_osdi_workers(config.workers);
    let mut sweep =
        Circuit::hb_power_sweep_config(config.base_hz, config.harmonics, source, output)
            .two_tone(config.tones);
    sweep.sweep.rtol = 1e-13;
    sweep.load_ohm = config.load_ohm;
    let mut work = Work::default();
    // The sweep checks ordered bins, the positive lower product, upper
    // truncation, and collisions against all products through third order.
    let mut forward = c.run_hb_two_tone_sweep_recycled(&[drive.peak], sweep)?;
    work.hb_solves += 1;
    work.hb_matvecs = forward.matvecs;
    let result = forward
        .points
        .pop()
        .ok_or_else(|| error("missing two-tone HB orbit"))?;
    let orbit = result.orbit;
    let [a, b] = config.tones;
    let bins = [a, b, 2 * a - b, 2 * b - a];
    let peaks = bins.map(|h| 2. * orbit.harmonics[h][output.0].abs());

    c.scale_drive(0.);
    let grid = Grid::new(&orbit);
    let states = orbit.phase_states();
    let residual_inf = grid.residual(&c, &states, source, config.tones, drive.unit * drive.peak)?;
    if result.im3_lo_dbc.is_none() || result.im3_hi_dbc.is_none() || !c.traits().nonlinear() {
        return Err(error("unresolved two-tone IM3 product"));
    }
    let metrics = Metrics::from_peaks(
        peaks,
        residual_inf,
        drive.peak,
        config.input_ohm,
        config.load_ohm,
    )?;

    let jacobian = grid.jacobian(&c, &states)?;
    let mut lu = LinearLu::factor(&jacobian, &Backend::Sparse, 1)?;
    work.factorizations += 1;
    let mut duals = Vec::with_capacity(bins.len());
    for h in bins {
        // J^T lambda = -grad(2 |X_h|). Both quadratures share this one RHS.
        let z = orbit.harmonics[h][output.0];
        let mut rhs = vec![0.; jacobian.dim()];
        let i = grid.re(output.0, h);
        rhs[i] = -2. * z.re / z.abs();
        rhs[i + 1] = -2. * z.im / z.abs();
        let lambda = lu.solve_transpose(&rhs)?;
        work.transpose_solves += 1;
        duals.push(Dual::project(
            &grid,
            &lambda,
            &orbit,
            source,
            config.tones,
            drive.unit,
        ));
    }

    // Give each parameter a complete phase reduction in the same order
    // at every worker count. Only the storage of the result is shared.
    let gradients = crate::BranchPool::map_sweep(
        axes.len(),
        config.workers,
        || Ok(()),
        |_, i| {
            let (parameter, axis) = &axes[i];
            let (nominal, dv) = axis.contract(&c, &states, &duals, drive.peak)?;
            let dp = std::array::from_fn(|i| (20. / LN_10) * dv[i] / peaks[i]);
            let input = if matches!(axis, Axis::Amplitude) {
                (20. / LN_10) / drive.peak
            } else {
                0.
            };
            let derivative = Metrics::new(dv, dp, input)?;
            Ok(Gradient {
                parameter: parameter.clone(),
                nominal,
                derivative,
            })
        },
    )?;
    let culprits = std::array::from_fn(|side| {
        let mut indices: Vec<_> = (0..gradients.len()).collect();
        let score = |g: &Gradient| (g.nominal * g.derivative.iip3_dbm[side]).abs();
        indices.sort_by(|&i, &j| {
            let (a, b) = (&gradients[i], &gradients[j]);
            score(b)
                .total_cmp(&score(a))
                .then(a.parameter.cmp(&b.parameter))
        });
        indices
    });
    Ok(Iip3Report {
        orbit,
        tones: config.tones,
        im3_bins: [bins[2], bins[3]],
        residual_inf,
        metrics,
        gradients,
        culprits,
        work,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    const CONFIG: Iip3Config<'static> = Iip3Config {
        base_hz: 200e6,
        tones: [5, 6],
        harmonics: 31,
        output: "out",
        input_ohm: 50.,
        load_ohm: 75.,
        workers: 1,
    };

    const N: usize = 17;
    const NAMES: [&str; N] = [
        "vdd",
        "vbias",
        "rin",
        "cin",
        "rd",
        "ld",
        "cout",
        "d1.is",
        "d1.n",
        "d1.cj0",
        "m1.w",
        "m1.l",
        "m1.vto",
        "m1.kp",
        "m1.lambda",
        "vrf.offset",
        "vrf.amplitude",
    ];
    // Bias the common-source stage in saturation, with both IM3 products
    // above 10 uV to resolve small changes in the intercept at both steps.
    const NOMINAL: [f64; N] = [
        1.2, 0.79, 350., 0.6e-12, 750., 120e-9, 0.87e-12, 1e-12, 1.2, 0.4e-12, 20e-6, 1e-6, 0.38,
        350e-6, 0.23, 0.03, 0.04,
    ];

    fn stage(p: [f64; N]) -> String {
        let [vdd, bias, rin, cin, rd, ld, cout, isat, n, cj, w, l, vt, kp, lambda, vo, va] = p;
        format!(
            "Vdd dd 0 {vdd:e}
Vbias bias 0 {bias:e}
Vrf in bias SIN({vo:e} {va:e} 200meg 0 0 23)
Rin in gate {rin:e}
Cin gate 0 {cin:e}
Rd dd load {rd:e}
Ld load out {ld:e}
Cout out 0 {cout:e}
M1 out gate 0 0 channel W={w:e} L={l:e}
.model channel NMOS(level=1 vto={vt:e} kp={kp:e} lambda={lambda:e} cox=3m cgdo=0.5n cgso=0.4n)
D1 out 0 clamp
.model clamp D(is={isat:e} n={n:e} cj0={cj:e} vj=0.92 m=0.45 tt=8p)"
        )
    }

    fn template(text: &str) -> Result<SpiceTemplate> {
        SpiceTemplate::from_stream(text.lines().map(|s| (s, None)))
    }

    // Fresh circuits, cold Newton solves and independent readout equations.
    // No derivative, seed, or operating point comes from the adjoint path.
    fn oracle(text: &str, input: f64) -> Result<[f64; 13]> {
        let c = crate::parse_netlist(text)?;
        c.set_osdi_workers(1);
        let out = c.node("out").unwrap();
        let mut cfg = Circuit::hb_power_sweep_config(200e6, 31, c.branch("vrf").unwrap(), out);
        cfg.rtol = 1e-13;
        let result = c.run_hb_two_tone_sweep_recycled(&[input], cfg.two_tone([5, 6]))?;
        let spectrum = &result.points[0].orbit.harmonics;
        let [a, b, x, y] = [5, 6, 4, 7].map(|h| 2. * spectrum[h][out.0].abs());
        let power = |v: f64, r: f64| 10. * (v * v / (2. * r) * 1000_f64).log10();
        let pin = power(input, 50.);
        let [fa, fb, lo, hi] = [a, b, x, y].map(|v| power(v, 75.));
        let [dl, du] = [10. * (a / x).log10(), 10. * (b / y).log10()];
        Ok([
            pin,
            a,
            b,
            x,
            y,
            fa,
            fb,
            lo,
            hi,
            pin + dl,
            pin + du,
            fa + dl,
            fb + du,
        ])
    }

    #[test]
    fn biased_mos_diode_two_step_central_fd() -> Result<()> {
        let deck = template(&stage(NOMINAL))?;
        let r = solve(&deck, 0, CONFIG, &NAMES)?;
        let single = solve(&deck, 0, CONFIG, &["m1.w"])?;
        assert_eq!(single.work, r.work);
        assert_eq!(single.gradients, [r.gradients[10].clone()]);
        check_fd(&r, NAMES, NOMINAL, |p| oracle(&stage(p), p[N - 1]))
    }

    #[test]
    fn shared_pmos_and_diode_two_step_central_fd() -> Result<()> {
        const DRIVE: f64 = 0.018;
        let names = [
            "d1.rs", "d1.is", "d1.n", "d1.cj0", "dlit.is", "dlit.vt", "ibias", "mp1.vto",
            "mp2.vto", "mp1.w", "rd", "ld", "cout",
        ];
        let nominal = [
            200., 1e-12, 1.2, 0.12e-12, 1e-13, 0.027, 0.35e-3, -0.38, -0.38, 9e-6, 800., 60e-9,
            0.35e-12,
        ];
        let pair = |p: [f64; 13]| {
            let [rs, isat, n, cj, lit_is, vt, bias, vto1, vto2, w, r, l, c] = p;
            // DELVTO perturbs just one signed threshold on the shared card.
            let (dv1, dv2) = (vto1 + 0.38, vto2 + 0.38);
            // Invert m=2 folding so FD steps are in flattened SI units.
            let (r, l, c, lit_is) = (2. * r, 2. * l, c / 2., lit_is / 2.);
            format!(
                "Vdd dd 0 1.2
Vrf gate 0 SIN(0.39 {DRIVE} 200meg 0 0 23)
Ibias 0 out DC {bias:e}
Mp1 out gate dd dd shared w={w:e} l=1u m=2 delvto={dv1:e}
Mp2 out gate dd dd shared w=12u l=1u delvto={dv2:e}
.model shared PMOS(level=1 vto=-0.38 kp=200u lambda=0.23 cox=3m cgdo=0.5n cgso=0.4n)
Rd load 0 {r:e} m=2
Ld out load {l:e} m=2
Cout out 0 {c:e} m=2
D1 out 0 clamp m=2
.model clamp D(is={isat:e} n={n:e} rs={rs:e} cj0={cj:e} vj=0.92 m=0.45 tt=8p)
Dlit out 0 {lit_is:e} {vt:e} m=2"
            )
        };
        let deck = template(&pair(nominal))?;
        let r = solve(&deck, 0, CONFIG, &names)?;
        check_fd(&r, names, nominal, |p| oracle(&pair(p), DRIVE))
    }

    fn check_fd<const M: usize>(
        r: &Iip3Report,
        names: [&str; M],
        nominal: [f64; M],
        readout: impl Fn([f64; M]) -> Result<[f64; 13]>,
    ) -> Result<()> {
        let metrics = [
            "input_dbm",
            "fund_v[0]",
            "fund_v[1]",
            "im3_v[0]",
            "im3_v[1]",
            "fund_dbm[0]",
            "fund_dbm[1]",
            "im3_dbm[0]",
            "im3_dbm[1]",
            "iip3_dbm[0]",
            "iip3_dbm[1]",
            "oip3_dbm[0]",
            "oip3_dbm[1]",
        ];
        assert_eq!(r.gradients.len(), M);
        assert_eq!(r.work.hb_solves, 1);
        assert_eq!(r.work.factorizations, 1);
        assert_eq!(r.work.transpose_solves, 4);
        assert_eq!(r.im3_bins, [4, 7]);
        assert!(r.residual_inf <= 1e-12);
        eprintln!(
            "{} parameters, {:?}, residual {:.4e}, {:?}",
            M, r.work, r.residual_inf, r.metrics
        );
        for (x, y) in r.metrics.values().zip(readout(nominal)?) {
            assert!((x - y).abs() <= 1e-10 * y.abs(), "{x:e} vs {y:e}");
        }
        let mut worst = [(f64::NEG_INFINITY, "", "", 0., 0., 0.); 2];
        for (i, g) in r.gradients.iter().enumerate() {
            assert_eq!(g.parameter, names[i]);
            assert!((g.nominal / nominal[i] - 1.).abs() < 1e-13, "{g:?}");
            // Smaller fractional changes for parameters that strongly move
            // the junction bias. Always compare *both* raw central slopes.
            let coarse = match names[i] {
                "vdd" | "vbias" | "m1.vto" | "d1.n" | "rd" | "m1.w" | "m1.l" | "m1.kp"
                | "dlit.vt" => 3e-5,
                "mp1.vto" | "mp2.vto" | "mp1.w" | "ibias" => 1e-4,
                "rin" | "cin" | "vrf.offset" | "vrf.amplitude" => 4e-4,
                _ => 2e-4,
            };
            for (s, step) in [coarse, coarse * 0.5].into_iter().enumerate() {
                let mut plus = nominal;
                let mut minus = nominal;
                plus[i] *= 1. + step;
                minus[i] *= 1. - step;
                let (high, low) = (readout(plus)?, readout(minus)?);
                for (j, actual) in g.derivative.values().enumerate() {
                    let fd = (high[j] - low[j]) / (plus[i] - minus[i]);
                    if j == 0 && names[i] != "vrf.amplitude" {
                        assert_eq!((actual, fd), (0., 0.));
                        continue;
                    }
                    let rel = ((actual - fd) / fd).abs();
                    assert!(
                        rel.is_finite(),
                        "{} {} adj {actual:e} fd {fd:e}",
                        names[i],
                        metrics[j]
                    );
                    if rel > worst[s].0 {
                        worst[s] = (rel, names[i], metrics[j], step, actual, fd);
                    }
                }
            }
        }
        for (label, (rel, param, metric, step, adj, fd)) in ["h", "h/2"].into_iter().zip(worst) {
            eprintln!(
                "{M} parameters, {label} worst ({param}, {metric}) at fractional step {step:e}, \
                 adj {adj:e} fd {fd:e} rel {rel:e}"
            );
        }
        assert!(worst.iter().all(|w| w.0 <= 1e-6));
        Ok(())
    }

    #[test]
    fn rejects_separate_multipliers_and_axis_collisions() -> Result<()> {
        let text = stage(NOMINAL);
        for extra in ["Iextra 0 out 10u m=2", "Dextra out 0 m=2"] {
            let deck = template(&format!("{text}\n{extra}"))?;
            let err = solve(&deck, 0, CONFIG, &["rd"]).unwrap_err();
            assert!(err.to_string().contains("multiplier"), "{extra}: {err}");
        }
        let mut axes = BTreeMap::new();
        Plan::add_axis(&mut axes, "vrf.amplitude".into(), Axis::Amplitude)?;
        let err = Plan::add_axis(
            &mut axes,
            "vrf.amplitude".into(),
            Axis::Primitive("vrf.amplitude".into()),
        )
        .unwrap_err();
        assert!(err
            .to_string()
            .contains("ambiguous two-tone parameter vrf.amplitude"));
        assert!(matches!(axes["vrf.amplitude"], Axis::Amplitude));
        Ok(())
    }

    #[test]
    fn im3_must_clear_both_floors_on_each_side() {
        for side in 0..2 {
            for (fund, residual, floor) in [(0.01, 0., 1e-12), (0.01, 1e-13, 1e-9), (8., 0., 8e-12)]
            {
                let mut peaks = [0.01, 0.01, 1e-5, 1e-5];
                peaks[side] = fund;
                peaks[side + 2] = floor;
                assert!(!resolved_im3(peaks, residual));
                peaks[side + 2] *= 2.;
                assert!(resolved_im3(peaks, residual));
            }
        }
    }

    #[test]
    fn deterministic_workers_and_fail_closed() -> Result<()> {
        let text = stage(NOMINAL);
        let deck = template(&text)?;
        let a = solve(&deck, 0, CONFIG, &[])?;
        let b = solve(
            &deck,
            0,
            Iip3Config {
                workers: 4,
                ..CONFIG
            },
            &[],
        )?;
        let bits = |r: &Iip3Report| {
            r.orbit
                .harmonics
                .iter()
                .flatten()
                .flat_map(|z| [z.re.to_bits(), z.im.to_bits()])
                .collect::<Vec<_>>()
        };
        let metric_bits = |m: Metrics| m.values().map(f64::to_bits).collect::<Vec<_>>();
        assert_eq!(bits(&a), bits(&b));
        assert_eq!(metric_bits(a.metrics), metric_bits(b.metrics));
        assert_eq!(a.residual_inf.to_bits(), b.residual_inf.to_bits());
        assert_eq!(a.work, b.work);
        assert_eq!(a.culprits, b.culprits);
        for (side, rank) in a.culprits.iter().enumerate() {
            assert_eq!(rank.len(), N);
            let score = |i: usize| {
                let g = &a.gradients[i];
                (g.nominal * g.derivative.iip3_dbm[side]).abs()
            };
            assert!(rank.windows(2).all(|pair| score(pair[0]) >= score(pair[1])));
        }
        assert_eq!(a.gradients.len(), N);
        assert_eq!(a.gradients.len(), b.gradients.len());
        for (g, h) in a.gradients.iter().zip(&b.gradients) {
            assert_eq!(g.parameter, h.parameter);
            assert_eq!(g.nominal.to_bits(), h.nominal.to_bits());
            assert_eq!(metric_bits(g.derivative), metric_bits(h.derivative));
        }
        assert_eq!(a.sha256(), b.sha256());
        eprintln!("1T = 4T SHA-256 {}", a.sha256());
        for tones in [
            [0, 1],
            [5, 5],
            [6, 5],
            [3, 6],
            [4, 6],
            [12, 23],
            [1, usize::MAX],
        ] {
            assert!(solve(&deck, 0, Iip3Config { tones, ..CONFIG }, &[]).is_err());
        }
        let linear = "Vrf in 0 sin(0 0.02 200meg)\nRin in out 50\nRload out 0 50";
        // A nonlinear DC rail does not generate IM3 on the isolated RF path.
        for rail in ["", "\nVdc rail 0 0.5\nDdc rail 0 1p 0.026"] {
            let deck = template(&format!("{linear}{rail}"))?;
            let err = solve(&deck, 0, CONFIG, &[]).unwrap_err();
            assert!(err.to_string().contains("IM3"), "{rail}: {err}");
        }
        let unsupported = template(&format!("{text}\nG1 out 0 gate 0 1m"))?;
        assert!(solve(&unsupported, 0, CONFIG, &["rd"])
            .unwrap_err()
            .to_string()
            .contains("unsupported"));
        assert!(solve(
            &deck,
            0,
            Iip3Config {
                output: "dd",
                ..CONFIG
            },
            &[]
        )
        .is_err());
        assert!(solve(&deck, 0, CONFIG, &["m1.bogus"]).is_err());
        assert!(solve(&deck, 0, CONFIG, &["m1.w", "M1.W"]).is_err());
        let foundry = template(&text.replace("tt=8p", "tt=8p jsw=1n pj=10u"))?;
        assert!(solve(&foundry, 0, CONFIG, &["rd"]).is_err());
        for v in [0., f64::NAN, f64::INFINITY] {
            assert!(solve(
                &deck,
                0,
                Iip3Config {
                    input_ohm: v,
                    ..CONFIG
                },
                &[]
            )
            .is_err());
        }
        // Corrupt the recomputed residual by omitting the applied tones.
        let mut c = crate::parse_netlist(&text)?;
        c.scale_drive(0.);
        let grid = Grid::new(&a.orbit);
        assert!(grid
            .residual(
                &c,
                &a.orbit.phase_states(),
                c.branch("vrf").unwrap(),
                CONFIG.tones,
                Z::default()
            )
            .is_err());
        Ok(())
    }
}
