//! One-sided cyclostationary noise about a single-tone HB orbit.
use super::{
    fft,
    pac::{conversion_grid, Conversion, GridTransform, SidebandAnalysis},
    Circuit, HarmonicBalance, GROUND, Z,
};
use crate::circuit::{terminal_bias, Diode};
use crate::complex::ComplexSum;
use crate::detmath;
use crate::device::shot_noise;
use crate::floquet::{NoiseSource, PhaseDiffusion, PhaseResponse};
use crate::{error, Bjt, DeviceEval, Node, PowerLaw, Result};
use std::collections::BTreeMap;
use std::sync::Arc;

/// A single stationary input translated by a signed multiple of the carrier.
#[derive(Debug)]
pub struct HbNoisePart {
    pub contributor: Arc<str>,
    pub kind: &'static str,
    pub sideband: i32,
    /// Fractional-frequency PSD, before phase integration.
    pub power: f64,
    pub exponent: f64,
}

/// One-sided near-carrier fractional frequency PSD, h0 + sum(h_a / f^a).
#[derive(Debug, Default)]
pub struct HbFrequencyNoise {
    pub h0: f64,
    pub laws: Vec<(f64, f64)>,
}

#[derive(Clone, Copy, PartialEq)]
enum Projection {
    Total,
    Ranked,
    Baseband,
}

use std::f64::consts::{FRAC_1_SQRT_2, TAU};

/// Time-averaged PSD and its sideband truncation diagnostic.
#[derive(Clone, Copy, Debug)]
pub struct HbNoisePoint {
    /// Output PSD per Hz, including all input sidebands from -K through K.
    pub output_psd: f64,
    /// Same orbit, adjoint and sources, retaining only |h| <= floor(K/2)
    /// in the fold. Compare with output_psd to diagnose sideband truncation.
    /// Cyclostationary cross terms can make this value larger than the full PSD.
    pub half_band_psd: f64,
}

type Psd = [[Z; 2]; 2];

/// Hermitian PSD matrices in probe order. Entry [a][b] is E[Y_a conj(Y_b)].
#[derive(Clone, Copy, Debug)]
pub struct HbCrossNoisePoint {
    pub output_psd: Psd,
    pub half_band_psd: Psd,
}

impl HbCrossNoisePoint {
    fn from_bands(bands: &[Band; 2], diagnostic: &str) -> Result<Self> {
        let power = bands.each_ref().map(Band::total);
        if power.iter().flatten().flatten().any(|z| !z.is_finite()) {
            return Err(error(diagnostic));
        }
        Ok(Self {
            output_psd: power[0],
            half_band_psd: power[1],
        })
    }
}

/// Linearized free-running phase spectrum at a positive offset.
#[derive(Clone, Copy, Debug)]
pub struct HbPhaseNoisePoint {
    /// Total one-sided phase density in rad²/Hz.
    pub phase_psd: f64,
    /// Contribution from power-law sources, including translated bands.
    pub flicker_phase_psd: f64,
    /// Single-sideband phase noise, 10 log10(phase_psd / 2).
    pub l_dbc_per_hz: f64,
}

impl HbPhaseNoisePoint {
    // Preserve the ordinary multiplication order. At extreme offsets the
    // squared amplitude gain can overflow or underflow before multiplication
    // by a compensating density. Apply the gain one factor at a time there.
    pub(crate) fn scale_power(power: f64, gain: f64) -> f64 {
        let scale = detmath::powi(gain, 2);
        if scale.is_normal() {
            power * scale
        } else if power == 0. {
            power
        } else {
            (power * gain) * gain
        }
    }

    pub(crate) fn from_psd(phase_psd: f64, flicker_phase_psd: f64) -> Result<Self> {
        if !phase_psd.is_finite() || !(0. ..=phase_psd).contains(&flicker_phase_psd) {
            return Err(error("invalid phase noise spectrum"));
        }
        let ssb = phase_psd * 0.5;
        let l_dbc_per_hz = if ssb.is_normal() || phase_psd == 0. {
            10. * detmath::log10(ssb)
        } else {
            10. * (detmath::log10(phase_psd) - std::f64::consts::LOG10_2)
        };
        Ok(Self {
            phase_psd,
            flicker_phase_psd,
            l_dbc_per_hz,
        })
    }
}

impl From<Node> for (Node, Node) {
    fn from(node: Node) -> Self {
        (node, GROUND)
    }
}

impl HarmonicBalance {
    /// Number of uniform samples in the PSD and attribution grid. The source
    /// callback sees these phases first, then a verification pass of M+1 phases.
    pub fn pnoise_sample_count(&self) -> usize {
        2 * conversion_grid(self.harmonics.len().saturating_sub(1))
    }
}

// With no conversion, only the center band is driven by the readout.
// Keep its low words through the source projection on both sampling grids.
enum Adjoint {
    Constant(Vec<ComplexSum>),
    Sidebands(Vec<Z>),
}

// Both grids belong to one immutable orbit. Only device spectra are
// reusable here, never results from a user-supplied stateful callback.
struct NoiseGrid {
    shifted: Vec<Vec<Z>>,
    states: Vec<Vec<f64>>,
    sources: Vec<Vec<NoiseSource>>,
    flicker: BTreeMap<usize, Vec<Z>>,
}

enum Sampling<'a> {
    Forced { flicker: bool },
    Sweep(&'a [NoiseGrid; 2]),
    Autonomous,
}

impl Adjoint {
    fn envelope<'a>(
        &'a self,
        grid: &mut GridTransform,
        dim: usize,
        n: usize,
        limit: usize,
        offset: f64,
    ) -> Result<impl Fn(Node, usize) -> ComplexSum + 'a> {
        let samples = match self {
            Self::Constant(_) => Vec::new(),
            Self::Sidebands(bins) => envelope(grid, bins, dim, n, limit, offset)?,
        };
        Ok(move |row: Node, i: usize| {
            if row == GROUND {
                return ComplexSum::default();
            }
            match self {
                Self::Constant(h) => h[row.0],
                Self::Sidebands(_) => samples[row.0 * n + i].into(),
            }
        })
    }
}

pub(super) fn signed(h: &[Vec<Z>]) -> Vec<Z> {
    h[1..]
        .iter()
        .rev()
        .flatten()
        .map(|z| z.conj())
        .chain(h.iter().flatten().copied())
        .collect()
}

impl Band {
    fn phase_point(self, gain: f64) -> Result<(HbPhaseNoisePoint, Vec<HbNoisePart>)> {
        let point = HbPhaseNoisePoint::from_psd(
            HbPhaseNoisePoint::scale_power(self.total()[0][0].re, gain),
            HbPhaseNoisePoint::scale_power(self.colored.powers()[0], gain),
        )?;
        Ok((point, self.parts))
    }
}

#[derive(Default)]
struct PhaseIntegral {
    white: f64,
    colored: f64,
    parts: BTreeMap<Arc<str>, f64>,
}

// Positive half of the 15-point Kronrod rule, including the center.
// The third column embeds the seven-point Gauss rule on the same nodes.
const PHASE_RULE: [(f64, f64, f64); 8] = [
    (0., 0.20948214108472782, 0.4179591836734694),
    (0.20778495500789848, 0.20443294007529889, 0.),
    (0.4058451513773972, 0.19035057806478542, 0.3818300505051189),
    (0.5860872354676911, 0.1690047266392679, 0.),
    (0.7415311855993945, 0.14065325971552592, 0.27970539148927664),
    (0.8648644233597691, 0.10479001032225019, 0.),
    (0.9491079123427585, 0.06309209262997855, 0.1294849661688697),
    (0.9914553711208126, 0.022935322010529224, 0.),
];

impl PhaseResponse<'_> {
    fn band(&self, hz: f64, projection: Projection) -> Result<Band> {
        if !hz.is_finite() || hz < 0. {
            return Err(error("expected nonnegative phase noise offset"));
        }
        let weights = self.weights(hz)?;
        self.circuit
            .project_phase(&self.orbit, hz, projection, weights)
    }

    /// Linearized spectrum including power laws and optional fractional-frequency parts.
    pub fn phase_noise_at(
        &self,
        hz: f64,
        ranked: bool,
    ) -> Result<(HbPhaseNoisePoint, Vec<HbNoisePart>)> {
        if hz <= 0. {
            return Err(error("expected positive phase noise offset"));
        }
        self.band(hz, Projection::for_report(ranked))?
            .phase_point(self.orbit.frequency_hz / hz)
    }

    /// White SSB level with the linewidth set by long-term diffusion.
    pub fn white_noise_at(
        &self,
        diffusion: PhaseDiffusion,
        hz: f64,
        ranked: bool,
    ) -> Result<(f64, Vec<HbNoisePart>)> {
        let base = diffusion.l_dbc_per_hz(hz)?;
        let band = self.band(hz, Projection::for_report(ranked))?;
        let density = band.white.powers()[0];
        let level = if hz == 0. {
            base
        } else if diffusion.c == 0. {
            10. * (detmath::log10(density) - std::f64::consts::LOG10_2
                + 2. * (detmath::log10(diffusion.f0_hz) - detmath::log10(hz)))
        } else {
            base + 10.
                * (detmath::log10(density)
                    - std::f64::consts::LOG10_2
                    - detmath::log10(diffusion.c))
        };
        Ok((level, band.parts))
    }

    // Start with octave panels down to the slowest decay or linewidth.
    // Refine on the requested variance, since the transfer to a tuning
    // node can have a narrow resonance anywhere inside an octave.
    fn integrate(
        &self,
        lo: f64,
        mut hi: f64,
        corner: f64,
        ranked: bool,
        measure: impl Fn(f64, f64, &Band) -> [f64; 2],
    ) -> Result<PhaseIntegral> {
        let f0 = self.orbit.frequency_hz;
        let floor = self.decay_hz.min(corner).min(f0 / 32.);
        if !(lo >= 0. && hi > lo && hi.is_finite() && floor > 0.) {
            return Err(error("invalid phase noise integration interval"));
        }
        let mut total = PhaseIntegral::default();
        let mut pending = Vec::new();
        let mut splits = 0;
        while hi > lo {
            let left = if hi <= floor { lo } else { (hi * 0.5).max(lo) };
            pending.push((left, hi));
            hi = left;
            while let Some((a, b)) = pending.pop() {
                let mid = a.midpoint(b);
                let half = (b - a) * 0.5;
                let mut panel = PhaseIntegral::default();
                let mut gauss = [0.; 2];
                for (x, wk, wg) in PHASE_RULE {
                    let mut sample = |hz| -> Result<()> {
                        let band = self.band(hz, Projection::for_report(ranked))?;
                        let w = half * wk;
                        let [white, colored] = measure(hz, w, &band);
                        panel.white += white;
                        panel.colored += colored;
                        if wg != 0. {
                            let [white, colored] = measure(hz, half * wg, &band);
                            gauss[0] += white;
                            gauss[1] += colored;
                        }
                        // Only period variance requests individual sources.
                        for part in band.parts {
                            *panel.parts.entry(part.contributor).or_default() +=
                                (w / f0 / f0) * part.power;
                        }
                        Ok(())
                    };
                    sample(mid - half * x)?;
                    if x != 0. {
                        sample(mid + half * x)?;
                    }
                }
                let resolved = [panel.white, panel.colored]
                    .into_iter()
                    .zip(gauss)
                    .all(|(k, g)| k.is_finite() && (k - g).abs() <= 1e-6 * k);
                if !resolved {
                    if splits >= 1024 || mid == a || mid == b {
                        return Err(crate::api::AmsError::NoiseUnresolved(format!(
                            "phase noise quadrature did not converge between {a:e} and {b:e} Hz"
                        )));
                    }
                    splits += 1;
                    pending.extend([(a, mid), (mid, b)]);
                    continue;
                }
                total.white += panel.white;
                total.colored += panel.colored;
                for (id, value) in panel.parts {
                    *total.parts.entry(id).or_default() += value;
                }
            }
        }
        Ok(total)
    }

    /// White period variance integrated over the Nyquist band of successive
    /// periods. Each density is one-sided and fractional, so divide by f0².
    pub fn period_variance(&self, ranked: bool) -> Result<(f64, BTreeMap<Arc<str>, f64>)> {
        let f0 = self.orbit.frequency_hz;
        let integral = self.integrate(0., 0.5 * f0, f0, ranked, |_, w, band| {
            [(w / f0 / f0) * band.white.powers()[0], 0.]
        })?;
        if !integral.white.is_finite() {
            return Err(error("non-finite period variance"));
        }
        Ok((integral.white, integral.parts))
    }

    /// RMS timing jitter over a continuous offset band. Regularize only the
    /// white linewidth. A power law needs a strictly positive lower limit.
    pub fn band_jitter(
        &self,
        diffusion: PhaseDiffusion,
        lo: f64,
        hi: f64,
        flicker: bool,
    ) -> Result<f64> {
        if flicker && lo <= 0. {
            return Err(error("flicker --jitter-band requires LO > 0"));
        }
        let f0 = self.orbit.frequency_hz;
        let width = std::f64::consts::PI * diffusion.c * f0 * f0;
        let PhaseIntegral { white, colored, .. } = self.integrate(
            lo,
            hi,
            if width > 0. { width } else { f0 },
            false,
            |hz, w, band| {
                let d = detmath::hypot(hz, width);
                let white = (w / d) * (band.white.powers()[0] / d);
                let colored = if flicker {
                    (w / hz) * (band.colored.powers()[0] / hz)
                } else {
                    0.
                };
                [white, colored]
            },
        )?;
        if !colored.is_finite() || detmath::sqrt(colored) * f0 > detmath::sqrt(0.1_f64) {
            return Err(error("flicker jitter exceeds 0.1 rad^2"));
        }
        let rms = detmath::hypot(detmath::sqrt(white), detmath::sqrt(colored)) / TAU;
        if !rms.is_finite() {
            return Err(error("non-finite integrated phase jitter"));
        }
        Ok(rms)
    }
}

impl Projection {
    fn for_report(ranked: bool) -> Self {
        if ranked {
            Self::Ranked
        } else {
            Self::Total
        }
    }
}

impl Circuit {
    /// Continuous PSD of a node or a differential pair on a stable forced orbit.
    /// The callback supplies independent white and power-law sources at each
    /// (time in seconds, instantaneous MNA bias). Passive channels are automatic.
    /// Supply junction shot noise from [Self::diode_white_noise] as individual
    /// two-terminal sources to enable integration across current reversals.
    /// Power-law sources must keep their order, terminals and exponent on both
    /// grids. Their powers and signed row weights may vary over the period.
    /// Both grids must agree on the complex power-law amplitudes at a common
    /// phase origin, since aliasing can preserve the folded power.
    /// After modulation, fold all distinct signed bin pairs below Nyquist.
    /// Any zero-frequency power-law bin is an error, even at zero gain.
    /// For circuits with intrinsic flicker use [Self::hb_pnoise_devices].
    pub fn hb_pnoise(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        probe: impl Into<(Node, Node)>,
        sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<HbNoisePoint> {
        let probe = probe.into();
        let point = self.hb_pnoise_cross(orbit, hz, probe, probe, sources)?;
        Ok(HbNoisePoint {
            output_psd: point.output_psd[0][0].re,
            half_band_psd: point.half_band_psd[0][0].re,
        })
    }

    /// Two differential readouts of the same realizations, sampled once per phase.
    pub fn hb_pnoise_cross(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        a: (Node, Node),
        b: (Node, Node),
        mut sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<HbCrossNoisePoint> {
        // Attribution callbacks cannot certify coverage of intrinsic flicker.
        self.require_white_declarations("HB PNoise", false)?;
        self.forced_noise(orbit, hz, [a, b], false, |t, bias| {
            self.require_white_device_noise(bias, "HB PNoise")?;
            self.visit_native_white_noise(t, bias, "HB PNoise", |_| {})?;
            sources(t, bias)
        })
    }

    /// Include all circuit noise hooks, including diode, device, PSP103 and BSIM4 flicker.
    pub fn hb_pnoise_devices(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        probes: [(Node, Node); 2],
    ) -> Result<HbCrossNoisePoint> {
        self.hb_model_noise(orbit, hz, probes, true)
    }

    /// Driven device spectrum with explicit selection of model flicker.
    pub fn hb_model_noise(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        probes: [(Node, Node); 2],
        flicker: bool,
    ) -> Result<HbCrossNoisePoint> {
        self.forced_noise(orbit, hz, probes, flicker, |t, x| {
            self.periodic_model_noise(t, x, flicker)
        })
    }

    /// Like hb_pnoise_devices, in input order, including repeated offsets.
    pub fn hb_pnoise_sweep(
        &self,
        orbit: &HarmonicBalance,
        frequencies: &[f64],
        probes: [(Node, Node); 2],
    ) -> Result<Vec<HbCrossNoisePoint>> {
        self.hb_model_noise_sweep(orbit, frequencies, probes, true)
    }

    /// Sample model noise once on both phase grids. Recompute the signed
    /// conversion, adjoints, noise folds and verification at every offset.
    pub fn hb_model_noise_sweep(
        &self,
        orbit: &HarmonicBalance,
        frequencies: &[f64],
        probes: [(Node, Node); 2],
        flicker: bool,
    ) -> Result<Vec<HbCrossNoisePoint>> {
        let selectors = self.noise_selectors(orbit, frequencies, probes)?;
        let plan = self.prepare_hb_conversion(orbit, SidebandAnalysis::Noise)?;
        let model = |t, bias: &[f64]| self.periodic_model_noise(t, bias, flicker);
        let mut grid = GridTransform::new(self.workspace.lock().unwrap().workers);
        let mut sample = |n: usize, shift: f64| -> Result<_> {
            let shifted = super::shifted_harmonics(&orbit.harmonics, TAU * shift / n as f64);
            let states = grid.synthesize(&shifted, n)?;
            let mut sources = Vec::with_capacity(n);
            for (i, bias) in states.iter().enumerate() {
                let t = ((i as f64 + shift) / n as f64) / orbit.frequency_hz;
                sources.push(model(t, bias)?);
            }
            Ok(NoiseGrid {
                flicker: if flicker {
                    self.flicker_modes(&shifted, n)?
                } else {
                    BTreeMap::new()
                },
                shifted,
                states,
                sources,
            })
        };
        let m = orbit.pnoise_sample_count();
        let grids = [sample(m, 0.)?, sample(m + 1, FRAC_1_SQRT_2)?];
        let k = orbit.harmonics.len() - 1;
        plan.sweep(self, orbit.frequency_hz, k, frequencies, |system, hz| {
            self.forced_point(
                orbit,
                hz,
                &selectors,
                system,
                Sampling::Sweep(&grids),
                model,
            )
        })
    }

    fn noise_selectors(
        &self,
        orbit: &HarmonicBalance,
        frequencies: &[f64],
        [a, b]: [(Node, Node); 2],
    ) -> Result<Vec<Vec<Z>>> {
        if frequencies.is_empty()
            || frequencies.iter().any(|&f| !f.is_finite() || f < 0.)
            || !orbit.frequency_hz.recip().is_finite()
        {
            return Err(error("invalid HB PNoise frequency or orbit period"));
        }
        if [a, b].contains(&(GROUND, GROUND)) {
            return Err(error("invalid HB PNoise probe"));
        }
        let mut selectors = vec![self.output_selector(a)?];
        if a != b {
            selectors.push(self.output_selector(b)?);
        }
        Ok(selectors)
    }

    fn forced_noise(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        probes: [(Node, Node); 2],
        flicker: bool,
        sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<HbCrossNoisePoint> {
        let selectors = self.noise_selectors(orbit, &[hz], probes)?;
        let system = self.hb_sideband_system(orbit, hz, SidebandAnalysis::Noise)?;
        self.forced_point(
            orbit,
            hz,
            &selectors,
            &system,
            Sampling::Forced { flicker },
            sources,
        )
    }

    fn forced_point(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        selectors: &[Vec<Z>],
        system: &Conversion,
        sampling: Sampling<'_>,
        mut sources: impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<HbCrossNoisePoint> {
        let center = system.uncoupled_center();
        let readout = |selector: &Vec<Z>| -> Result<Adjoint> {
            if let Some(adjoint) = &center {
                // HB uses Aᴴ rather than Aᵀ. The voltage selector is real.
                let mut h = adjoint(selector)?;
                for v in &mut h {
                    *v = v.conj();
                }
                Ok(Adjoint::Constant(h))
            } else {
                Ok(Adjoint::Sidebands(
                    system.readout_adjoint(selector, &mut Default::default())?,
                ))
            }
        };
        let adjoints = selectors.iter().map(readout).collect::<Result<Vec<_>>>()?;
        let k = orbit.harmonics.len() - 1;
        let dim = self.core.init.len();
        let mut bands = self.project_noise(
            orbit,
            hz,
            &adjoints,
            Projection::Total,
            sampling,
            |t, x, _| sources(t, x),
        )?;

        for (j, fh) in system.frequencies().enumerate() {
            self.add_channel_noise(
                fh,
                j.abs_diff(k) <= k / 2,
                &mut bands,
                None,
                |gain, i, row, amplitude| {
                    let h = match &adjoints[i % adjoints.len()] {
                        Adjoint::Constant(h) if j == k => h[row.0],
                        Adjoint::Constant(_) => return,
                        Adjoint::Sidebands(bins) => bins[j * dim + row.0].into(),
                    };
                    gain.add_scaled(h.conj(), amplitude);
                },
            )?;
        }
        HbCrossNoisePoint::from_bands(&bands, "non-finite HB PNoise spectrum")
    }

    // Each Bosma mode is coherent across wave rows. At negative frequency
    // conjugate the noise amplitudes before applying the readout adjoint.
    fn add_channel_noise(
        &self,
        hz: f64,
        half: bool,
        bands: &mut [Band; 2],
        ranked_sideband: Option<i32>,
        mut project: impl FnMut(&mut ComplexSum, usize, Node, Z),
    ) -> Result<()> {
        for (index, channel) in self
            .channels
            .iter()
            .chain(self.lumped_channels())
            .enumerate()
        {
            let mut contribution = Covariance::default();
            let scattering = channel.scattering(hz.abs())?;
            for mode in channel.noise_modes(&scattering, self.core.temperature)? {
                let gains = std::array::from_fn(|i| {
                    let mut gain = ComplexSum::default();
                    for (&row, &v) in channel.waves.iter().zip(&mode) {
                        project(&mut gain, i, row, if hz < 0. { v.conj() } else { v });
                    }
                    gain.value()
                });
                bands[0].white.add_mode(gains);
                if half {
                    bands[1].white.add_mode(gains);
                }
                if ranked_sideband.is_some() {
                    contribution.add_mode(gains);
                }
            }
            if let Some(sideband) = ranked_sideband {
                bands[0].parts.push(HbNoisePart {
                    contributor: format!("nport[{index}]").into(),
                    kind: "thermal",
                    sideband,
                    power: contribution.powers()[0],
                    exponent: 0.,
                });
            }
        }
        Ok(())
    }

    // Complex PPV coefficients use the positive exponential convention.
    // Contract lambda^H N at signed frequencies before squaring each mode.
    pub(crate) fn lumped_phase_power(
        &self,
        f0: f64,
        offset: f64,
        order: usize,
        mut coefficient: impl FnMut(usize, Node) -> Z,
    ) -> Result<f64> {
        Ok(self
            .lumped_phase_band(f0, offset, order, false, |j, row| {
                let v = coefficient(j.abs_diff(order), row);
                if j < order {
                    v.conj()
                } else {
                    v
                }
            })?
            .white
            .powers()[0])
    }

    fn lumped_phase_band(
        &self,
        f0: f64,
        offset: f64,
        order: usize,
        ranked: bool,
        mut coefficient: impl FnMut(usize, Node) -> Z,
    ) -> Result<Band> {
        if self.lumped_channels().is_empty() {
            return Ok(Band::default());
        }
        self.check_lumped_band(f0, order as f64 * f0 + offset)?;
        let mut bands = Default::default();
        for j in 0..=2 * order {
            // The mean-charge correction shifts only the baseband pencil.
            // At carrier harmonics the wave adjoint still uses S(h*f0).
            // Project the thermal modes at that same reference plane and
            // frequency so a change of wave impedance cancels out.
            let hz = if j == order {
                offset
            } else {
                (j as f64 - order as f64) * f0
            };
            // Each wave row is shared by all modes. A shooting coefficient
            // requires a full time integral, so compute it once per band.
            let mut rows = BTreeMap::new();
            let sideband = ranked.then_some(j as i32 - order as i32);
            self.add_channel_noise(
                hz,
                false,
                &mut bands,
                sideband,
                |gain, _, row, amplitude| {
                    let v = *rows.entry(row.0).or_insert_with(|| coefficient(j, row));
                    gain.add_product(v.conj(), amplitude);
                },
            )?;
        }
        let power = bands[0].white.powers()[0];
        if !power.is_finite() {
            return Err(error("nonfinite lumped nport noise"));
        }
        let [full, _] = bands;
        Ok(full)
    }

    /// PPV phase noise with all device sources. Integrating the fractional
    /// frequency fluctuation multiplies its PSD by (f0/offset)². This is the
    /// small-perturbation spectrum, without Lorentzian linewidth regularization.
    pub fn hb_auto_pnoise_at(
        &self,
        orbit: &HarmonicBalance,
        offset_hz: f64,
    ) -> Result<HbPhaseNoisePoint> {
        if !offset_hz.is_finite() || offset_hz <= 0. {
            return Err(error("expected positive HB phase noise offset"));
        }
        self.phase_point(orbit, offset_hz, Projection::Total)
            .map(|(point, _)| point)
    }

    /// The same spectrum as hb_auto_pnoise_at, plus source powers in S_y.
    pub fn hb_auto_pnoise_parts(
        &self,
        orbit: &HarmonicBalance,
        offset_hz: f64,
    ) -> Result<(HbPhaseNoisePoint, Vec<HbNoisePart>)> {
        if !offset_hz.is_finite() || offset_hz <= 0. {
            return Err(error("expected positive HB phase noise offset"));
        }
        self.phase_point(orbit, offset_hz, Projection::Ranked)
    }

    /// DC coefficients retain their exponents. Other translations see
    /// the stationary density at the corresponding carrier harmonic.
    pub fn hb_auto_frequency_noise(&self, orbit: &HarmonicBalance) -> Result<HbFrequencyNoise> {
        let band = self.phase_band(orbit, 0., Projection::Baseband)?;
        let mut result = HbFrequencyNoise {
            h0: band.white.powers()[0],
            laws: Vec::new(),
        };
        for part in band.parts {
            if part.sideband == 0 && part.exponent != 0. {
                if !(0.0..2.).contains(&part.exponent) {
                    return Err(error("expected 0 < flicker exponent < 2"));
                }
                result.laws.push((part.exponent, part.power));
            } else {
                result.h0 += part.power
            }
        }
        Ok(result)
    }

    pub fn hb_auto_white_parts(&self, orbit: &HarmonicBalance) -> Result<Vec<HbNoisePart>> {
        self.require_white_declarations("autonomous HB PNoise", false)?;
        Ok(self.phase_band(orbit, 0., Projection::Ranked)?.parts)
    }

    fn phase_point(
        &self,
        orbit: &HarmonicBalance,
        offset_hz: f64,
        projection: Projection,
    ) -> Result<(HbPhaseNoisePoint, Vec<HbNoisePart>)> {
        if let Some(response) = self.hb_phase_response(orbit)? {
            return response.phase_noise_at(offset_hz, projection == Projection::Ranked);
        }
        let full = self.phase_band(orbit, offset_hz, projection)?;
        full.phase_point(orbit.frequency_hz / offset_hz)
    }

    fn phase_band(
        &self,
        orbit: &HarmonicBalance,
        offset_hz: f64,
        projection: Projection,
    ) -> Result<Band> {
        let ppv = self.cached_adjoint(orbit)?;
        let lambda = signed(&ppv.harmonics);
        self.project_phase(orbit, offset_hz, projection, lambda)
    }

    fn project_phase(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        projection: Projection,
        lambda: Vec<Z>,
    ) -> Result<Band> {
        let dim = self.core.init.len();
        let k = orbit.harmonics.len() - 1;
        let em = self.lumped_phase_band(
            orbit.frequency_hz,
            hz,
            k,
            projection == Projection::Ranked,
            |j, row| lambda[j * dim + row.0],
        )?;
        let [mut full, _] = self.project_noise(
            orbit,
            hz,
            &[Adjoint::Sidebands(lambda)],
            projection,
            Sampling::Autonomous,
            |t, x, ids| self.periodic_noise_ids(t, x, true, ids),
        )?;
        full.white.diagonal[0] += em.white.powers()[0];
        full.parts.extend(em.parts);
        Ok(full)
    }

    // hb_local_noise emits these power laws first, in stamp order, even
    // at zero power. User callbacks exclude circuits declaring model KF.
    fn flicker_modes(&self, shifted: &[Vec<Z>], n: usize) -> Result<BTreeMap<usize, Vec<Z>>> {
        let mut modes = BTreeMap::new();
        let mut index = 0;
        let mut add = |p: Node, q: Node, power: &dyn Fn(f64) -> f64| -> Result<()> {
            let v: Vec<_> = shifted
                .iter()
                .map(|x| {
                    let at = |r: Node| x.get(r.0).copied().unwrap_or_default();
                    at(p) - at(q)
                })
                .collect();
            let swing = 2. * v[1..].iter().map(|z| z.abs()).sum::<f64>();
            // Rotating the verification grid can round a grazing contact
            // to either side of the triangle bound.
            if swing > 0. && v[0].re.abs() <= swing * (1. + 64. * f64::EPSILON) {
                modes.insert(index, flicker_integral(&v, n, power)?);
            }
            index += 1;
            Ok(())
        };
        for i in crate::circuit::flicker_resistors(&self.core.resistor_models) {
            let model = self.core.resistor_models[&i];
            if model.ef == 0. {
                continue;
            }
            let (p, q, r) = self.core.resistors[i];
            if let Some(&row) = self.core.resistor_branches.get(&i) {
                add(row, GROUND, &|i| model.flicker(i).pwr * (r * r))?;
            } else {
                add(p, q, &|v| model.flicker(v / r).pwr)?;
            }
        }
        for d in self.core.diodes.iter().filter(|d| d.kf != 0.) {
            add(d.p, d.n, &|v| {
                d.kf * detmath::pow(d.tangent(v).1.abs(), d.af)
            })?;
        }
        Ok(modes)
    }

    fn project_noise(
        &self,
        orbit: &HarmonicBalance,
        hz: f64,
        adjoints: &[Adjoint],
        projection: Projection,
        sampling: Sampling<'_>,
        mut sources: impl FnMut(f64, &[f64], Option<&mut Vec<Arc<str>>>) -> Result<Vec<NoiseSource>>,
    ) -> Result<[Band; 2]> {
        let k = orbit.harmonics.len() - 1;
        let dim = self.core.init.len();
        let mut m = orbit.pnoise_sample_count();
        // OSDI noise and BJT currents near saturation can vary more sharply
        // than the orbit, even after integrating the sign changes. Only
        // repeat model evaluations, never a user's source callback or a
        // forced sweep's two cached grids.
        let (grids, limit, flicker) = match sampling {
            Sampling::Sweep(grids) => (Some(grids), m, false),
            Sampling::Forced { flicker } => (None, m, flicker),
            Sampling::Autonomous if self.traits().osdi || !self.core.bjts.is_empty() => {
                (None, 8 * m, true)
            }
            Sampling::Autonomous => (None, m, true),
        };
        let workers = grids.map_or_else(|| self.workspace.lock().unwrap().workers, |_| 1);
        let mut grid = GridTransform::new(workers);
        let mut laws = Vec::new();
        let mut average = |m: usize, n: usize, shift: f64| -> Result<[Band; 2]> {
            if n == m {
                laws.clear();
            }
            let offset = TAU * shift / n as f64;
            let [full, half] = [k, k / 2].map(|limit| {
                adjoints
                    .iter()
                    .map(|lambda| lambda.envelope(&mut grid, dim, n, limit, offset))
                    .collect::<Result<Vec<_>>>()
            });
            let weights = [full?, half?];
            let cached = grids.map(|g| &g[n - m]);
            let fresh;
            let (shifted, states) = if let Some(g) = cached {
                (&g.shifted, &g.states)
            } else {
                let shifted = super::shifted_harmonics(&orbit.harmonics, offset);
                let states = grid.synthesize(&shifted, n)?;
                fresh = (shifted, states);
                (&fresh.0, &fresh.1)
            };
            let mut bands: [Band; 2] = Default::default();
            let mut pairs: Vec<Vec<[[crate::noise::PairGain; 2]; 2]>> = Vec::new();
            let mut traces: Vec<Trace> = Vec::new();
            let live;
            let modes = if let Some(g) = cached {
                &g.flicker
            } else {
                live = if flicker {
                    self.flicker_modes(shifted, n)?
                } else {
                    BTreeMap::new()
                };
                &live
            };
            let mut shots: BTreeMap<_, Vec<_>> = BTreeMap::new();
            for diode in &self.core.diodes {
                let current = states.iter().map(|x| diode.current(x)).collect();
                if let Some(shot) = JunctionShot::crossing(Junction::Diode(diode), current) {
                    shots.entry((diode.p, diode.n)).or_default().push(shot);
                }
            }
            for bjt in &self.core.bjts {
                let mut currents = [const { Vec::new() }; 3];
                for x in states {
                    let bias = terminal_bias(bjt.as_ref(), x);
                    let (_, values) = bjt.noise_bias(&bias);
                    for (trace, i) in currents.iter_mut().zip(values) {
                        trace.push(i);
                    }
                }
                for (j, (pins, current)) in bjt.shot_branches().zip(currents).enumerate() {
                    if let Some(shot) = JunctionShot::crossing(Junction::Bjt(bjt, j), current) {
                        shots.entry(pins).or_default().push(shot);
                    }
                }
            }
            let record = projection == Projection::Ranked && n == m;
            let mut white = BTreeMap::<Arc<str>, Vec<Z>>::new();
            let mut pair_ids = Vec::new();
            let mut law_ids = Vec::new();
            let mut project = |i: usize,
                               rows: &[(Node, f64)],
                               amplitude: f64,
                               mut trace: Option<(&mut Trace, bool)>,
                               id: Option<&Arc<str>>| {
                for (j, band) in bands.iter_mut().enumerate() {
                    let gains = std::array::from_fn(|a| {
                        let w = &weights[j][a % adjoints.len()];
                        let mut gain = ComplexSum::default();
                        let mut magnitude = 0.;
                        for &(node, weight) in rows {
                            let h = w(self.residual_row(node), i);
                            gain.add_scaled(h, Z::new(weight, 0.));
                            magnitude += h.value().abs() * weight.abs();
                        }
                        band.floor[usize::from(trace.is_some())][a] +=
                            detmath::powi(32. * f64::EPSILON * magnitude * amplitude, 2);
                        if trace.as_ref().is_some_and(|(_, split)| *split) {
                            gain.value()
                        } else {
                            gain.value() * amplitude
                        }
                    });
                    if let Some((samples, _)) = &mut trace {
                        for (samples, gain) in samples[j].iter_mut().zip(gains) {
                            samples.push(gain);
                        }
                    } else {
                        if j == 0 && record {
                            let trace = white
                                .entry(id.unwrap().clone())
                                .or_insert_with(|| vec![Z::default(); n]);
                            trace[i] = gains[0];
                        }
                        band.white.add_mode(gains.map(Z::conj));
                    }
                }
            };
            for (i, bias) in states.iter().enumerate() {
                let t = ((i as f64 + shift) / n as f64) / orbit.frequency_hz;
                let mut index = 0;
                let mut pair_index = 0;
                let mut ids = Vec::new();
                let capture = record || (projection == Projection::Baseband && i == 0 && n == m);
                let live;
                let local = if let Some(g) = cached {
                    &g.sources[i]
                } else {
                    live = sources(t, bias, capture.then_some(&mut ids))?;
                    &live
                };
                for (position, source) in local.iter().enumerate() {
                    let id = ids.get(position);
                    if let Some(pair) = source.pair(dim)? {
                        if i == 0 {
                            pairs.push(Vec::new());
                            if record {
                                pair_ids.push(id.unwrap().clone());
                            }
                        }
                        let gains = std::array::from_fn(|j| {
                            std::array::from_fn(|a| {
                                let w = &weights[j][a % adjoints.len()];
                                crate::noise::PairGain::new(pair, |r| {
                                    w(self.noise_tape_row(r), i).conj()
                                })
                            })
                        });
                        pairs
                            .get_mut(pair_index)
                            .ok_or_else(|| error("extra HB drain/gate source"))?
                            .push(gains);
                        pair_index += 1;
                        continue;
                    }
                    let (amplitude, trace) = if let Some(law) = source.power_law(dim)? {
                        if i == 0 && n == m {
                            if capture {
                                law_ids.push(id.unwrap().clone())
                            }
                            laws.push((
                                law.exp,
                                source.rows.iter().map(|r| r.0).collect::<Vec<_>>(),
                            ));
                        }
                        if !laws.get(index).is_some_and(|(exp, nodes)| {
                            *exp == law.exp
                                && nodes.iter().copied().eq(source.rows.iter().map(|r| r.0))
                        }) {
                            return Err(error("inconsistent HB power-law sources"));
                        }
                        if i == 0 {
                            traces.push(Trace::default());
                        }
                        index += 1;
                        (detmath::sqrt(law.pwr), Some(index - 1))
                    } else {
                        let density = source.white_density(dim)?;
                        if let [(p, 1.), (n, -1.)] = source.rows.as_slice() {
                            if shots.get_mut(&(*p, *n)).is_some_and(|group| {
                                group.iter_mut().any(|shot| {
                                    if !shot.take(i, density) {
                                        return false;
                                    }
                                    if record {
                                        shot.ids.push(id.unwrap().clone())
                                    }
                                    true
                                })
                            }) {
                                continue;
                            }
                        }
                        (detmath::sqrt(density), None)
                    };
                    project(
                        i,
                        &source.rows,
                        amplitude,
                        trace.map(|id| (&mut traces[id], modes.contains_key(&id))),
                        id,
                    );
                }
                if index != laws.len() || pair_index != pairs.len() {
                    return Err(error("inconsistent HB power-law source count"));
                }
            }
            for ((p, n), group) in shots {
                for shot in group {
                    let weights = shot.weights(shifted);
                    for (j, i) in shot.matched.into_iter().enumerate() {
                        let density = shot.source.density(shot.current[i]) * weights[i];
                        project(
                            i,
                            &[(p, 1.), (n, -1.)],
                            detmath::sqrt(density),
                            None,
                            shot.ids.get(j),
                        );
                    }
                }
            }
            // Parseval includes Nyquist exactly once for white sources.
            // The samples above include the junction product weights.
            for (id, mut trace) in white {
                fft(&mut trace, false);
                for (bin, gain) in trace.into_iter().enumerate() {
                    let r = if bin <= n / 2 {
                        bin as i32
                    } else {
                        bin as i32 - n as i32
                    };
                    bands[0].parts.push(HbNoisePart {
                        contributor: id.clone(),
                        kind: "white",
                        sideband: r,
                        power: gain.norm2(),
                        exponent: 0.,
                    });
                }
            }
            for band in &mut bands {
                band.white.average(n);
                for v in band.floor.iter_mut().flatten() {
                    *v /= n as f64;
                }
            }
            // Apply the instantaneous gate pole before summing over phase.
            // Each translated input drives both branches coherently.
            for (index, samples) in pairs.into_iter().enumerate() {
                let limit = (n / 2) as i32;
                for r in -limit..=limit {
                    let f = hz + f64::from(r) * orbit.frequency_hz;
                    for (j, band) in bands.iter_mut().enumerate() {
                        let mut gains = [ComplexSum::default(); 2];
                        if 2 * r.unsigned_abs() as usize != n {
                            for (i, sample) in samples.iter().enumerate() {
                                let phase = super::phase(
                                    f64::from(r) * (TAU * i as f64 / n as f64 + offset),
                                ) * (1. / n as f64);
                                for (g, p) in gains.iter_mut().zip(sample[j]) {
                                    g.add_product(p.at(f), phase);
                                }
                            }
                        }
                        let gains = gains.map(ComplexSum::value);
                        band.white.add_mode(gains);
                        band.pair_modes.push(gains);
                        if record && j == 0 {
                            band.parts.push(HbNoisePart {
                                contributor: pair_ids[index].clone(),
                                kind: "drain_gate",
                                sideband: r,
                                power: gains[0].norm2(),
                                exponent: 0.,
                            });
                        }
                    }
                }
            }
            for (index, (mut trace, &(exp, _))) in traces.into_iter().zip(&laws).enumerate() {
                for (j, (bins, band)) in trace.iter_mut().zip(&mut bands).enumerate() {
                    for samples in bins.iter_mut() {
                        fft(samples, false);
                        if let Some(amplitude) = modes.get(&index) {
                            modulate(samples, amplitude, k);
                        }
                    }
                    let start = band.modes.len();
                    band.fold_modes(
                        bins,
                        exp,
                        hz,
                        orbit.frequency_hz,
                        offset,
                        projection == Projection::Baseband,
                    )?;
                    if j == 0 && n == m && projection != Projection::Total {
                        for (bin, gain) in band.modes[start..].iter().enumerate() {
                            band.parts.push(HbNoisePart {
                                contributor: law_ids[index].clone(),
                                kind: "flicker",
                                sideband: bin as i32 - (n / 2) as i32,
                                power: gain[0].norm2(),
                                exponent: exp,
                            });
                        }
                    }
                }
            }
            Ok(bands)
        };
        loop {
            let power = average(m, m, 0.)?;
            let check = average(m, m + 1, FRAC_1_SQRT_2)?;
            if power.iter().zip(&check).all(|(a, b)| a.agrees(b)) {
                return Ok(power);
            }
            if m >= limit {
                return Err(error(format!(
                    "unresolved HB PNoise average on {m} and {} samples",
                    m + 1
                )));
            }
            m *= 2;
        }
    }
}

// Split at the zeros and extrema of the actual shifted HB waveform.
// On each arc use a quartic approach to both ends, so even fractional
// AF has a smooth integrand. Integrate the amplitude before forming power.
fn flicker_integral(v: &[Z], n: usize, power: &dyn Fn(f64) -> f64) -> Result<Vec<Z>> {
    let mut cuts = Vec::new();
    super::tangent::region_phases(v, &[0.], &mut cuts)?;
    cuts.sort_by(f64::total_cmp);
    cuts.dedup();
    let mut modes = vec![ComplexSum::default(); n / 2 + v.len() - 1];
    for pair in cuts.windows(2) {
        let width = pair[1] - pair[0];
        let panels = (2. * width * n as f64 / TAU).ceil() as usize;
        for i in 0..panels {
            for (x, w) in [
                (0.1834346424956498, 0.362683783378362),
                (0.525532409916329, 0.3137066458778873),
                (0.7966664774136267, 0.2223810344533745),
                (0.9602898564975363, 0.1012285362903763),
            ] {
                for t in [-x, x] {
                    let u = (i as f64 + 0.5 * (1. + t)) / panels as f64;
                    // Integrate dx/du = 140 u³ (1-u)³ from 0 to u.
                    let x = detmath::powi(u, 4) * (35. - u * (84. - u * (70. - 20. * u)));
                    let dx = 140. * detmath::powi(u * (1. - u), 3);
                    let root = super::phase(pair[0] + width * x);
                    let ac = v[1..]
                        .iter()
                        .rev()
                        .fold(Z::default(), |sum, &z| (sum + z) * root);
                    let amplitude = detmath::sqrt(power(v[0].re + 2. * ac.re));
                    let weight = w * dx * width / (2. * TAU * panels as f64);
                    let mut term = Z::new(amplitude * weight, 0.);
                    for mode in &mut modes {
                        mode.add(term);
                        term = term * root.conj();
                    }
                }
            }
        }
    }
    Ok(modes.into_iter().map(ComplexSum::value).collect())
}

// Convolve the finite adjoint with the real amplitude's signed harmonics.
// Both quadratures integrate the same |r| < M/2 modes independently.
fn modulate(bins: &mut [Z], amplitude: &[Z], k: usize) {
    let n = bins.len() as i32;
    let k = k as i32;
    let gain = bins.to_vec();
    bins.fill(Z::default());
    for r in 1 - n / 2..n / 2 {
        let mut sum = ComplexSum::default();
        for h in -k..=k {
            let a = amplitude[r.abs_diff(h) as usize];
            sum.add_product(
                gain[h.rem_euclid(n) as usize],
                if r < h { a.conj() } else { a },
            );
        }
        bins[r.rem_euclid(n) as usize] = sum.value();
    }
}

enum Junction<'a> {
    Diode(&'a Diode),
    Bjt(&'a Bjt, usize),
}

impl Junction<'_> {
    fn density(&self, i: f64) -> f64 {
        match self {
            Self::Diode(_) => shot_noise(i),
            Self::Bjt(bjt, _) => bjt.shot_density(i),
        }
    }

    fn current_at(&self, shifted: &[Vec<Z>], theta: f64) -> f64 {
        let rotation = super::phase(theta);
        let row = |v: &[Z], r: Node| if r == GROUND { Z::default() } else { v[r.0] };
        let value = |p, n| {
            let voltage = |v: &[Z]| row(v, p) - row(v, n);
            let ac = shifted[1..]
                .iter()
                .rev()
                .fold(Z::default(), |sum, band| (sum + voltage(band)) * rotation);
            voltage(&shifted[0]).re + 2. * ac.re
        };
        match self {
            Self::Diode(d) => {
                let v = value(d.p, d.n);
                let (v0, i0, g) = d.tangent(v);
                i0 + g * (v - v0)
            }
            Self::Bjt(bjt, j) => {
                let bias: Vec<_> = bjt
                    .nodes()
                    .iter()
                    .map(|&node| value(node, GROUND))
                    .collect();
                let (_, currents) = bjt.noise_bias(&bias);
                currents[*j]
            }
        }
    }
}

// Only apply product integration if the complete sampled junction noise is
// present. The callback can omit silent sources, inject other noise between
// the same terminals, or supply several identical parallel diodes.
struct JunctionShot<'a> {
    source: Junction<'a>,
    current: Vec<f64>,
    matched: Vec<usize>,
    ids: Vec<Arc<str>>,
}

impl<'a> JunctionShot<'a> {
    fn crossing(source: Junction<'a>, current: Vec<f64>) -> Option<Self> {
        if !current.iter().any(|&i| i < 0.) || !current.iter().any(|&i| i > 0.) {
            return None;
        }
        Some(Self {
            source,
            current,
            matched: Vec::new(),
            ids: Vec::new(),
        })
    }

    fn take(&mut self, i: usize, density: f64) -> bool {
        if density == 0.
            || self.matched.last() == Some(&i)
            || self.source.density(self.current[i]) != density
        {
            return false;
        }
        self.matched.push(i);
        true
    }

    // Integrate |I| as sign(I) times the smooth signed current.
    fn weights(&self, shifted: &[Vec<Z>]) -> Vec<f64> {
        let current = &self.current;
        let n = current.len();
        if self.matched.len()
            != current
                .iter()
                .filter(|&&i| self.source.density(i) != 0.)
                .count()
        {
            return vec![1.; n];
        }
        let step = TAU / n as f64;
        let mut sign = vec![Z::default(); n];
        sign[0].re = current[0].signum();
        for i in 0..n {
            let left = current[i].signum();
            let jump = current[(i + 1) % n].signum() - left;
            if jump == 0. {
                continue;
            }
            // Locate the crossing on this grid's shifted HB orbit, including
            // the wraparound cell. A root error enters the integral quadratically.
            let mut lo = i as f64 * step;
            let mut hi = (i + 1) as f64 * step;
            for _ in 0..32 {
                let mid = (lo + hi) * 0.5;
                if self.source.current_at(shifted, mid).signum() == left {
                    lo = mid;
                } else {
                    hi = mid;
                }
            }
            // Exact Fourier coefficients of the step function: its derivative
            // is a train of impulses with mass equal to each signed jump.
            let theta = (lo + hi) * 0.5;
            sign[0].re += jump * (1. - theta / TAU);
            for h in 1..=(n - 1) / 2 {
                sign[h] += super::phase(-(h as f64) * theta) * Z::new(0., -jump / (TAU * h as f64));
                sign[n - h] = sign[h].conj();
            }
        }
        // The grid dot product now integrates the trigonometric interpolant
        // of I times the adjoint product against sign(I). Both grids must
        // still resolve that smooth product independently. Near a jump the
        // truncated sign series can change sign slightly before the true
        // crossing. Keep the quadrature weights nonnegative for covariance.
        fft(&mut sign, true);
        current
            .iter()
            .zip(sign)
            .map(|(i, s)| (s.re * i.signum()).max(0.))
            .collect()
    }
}

type Trace = [[Vec<Z>; 2]; 2];

#[derive(Default)]
struct Band {
    parts: Vec<HbNoisePart>,
    white: Covariance,
    colored: Covariance,
    // Power-law amplitudes in source order, then signed frequency order.
    modes: Vec<[Z; 2]>,
    pair_modes: Vec<[Z; 2]>,
    // Keep cancellation floors separate so white power cannot mask aliased flicker.
    floor: [[f64; 2]; 2],
}

// Independent sources add positive diagonal powers, but their cross
// spectra can cancel in either quadrature. Accumulate only the upper
// triangle and conjugate once, after the final source.
#[derive(Default, Clone, Copy)]
struct Covariance {
    diagonal: [f64; 2],
    absorbed: [f64; 2],
    cross: ComplexSum,
}

impl Covariance {
    fn add_mode(&mut self, [a, b]: [Z; 2]) {
        // Retain powers absorbed entirely by a stronger mode. Otherwise
        // the compensated cross term can exceed both diagonal powers for
        // coherent probes. Keep ordinary phase sums in their original order.
        for (i, power) in [a.norm2(), b.norm2()].into_iter().enumerate() {
            let previous = self.diagonal[i];
            let sum = previous + power;
            if sum == previous {
                self.absorbed[i] += power;
            } else if sum == power {
                self.absorbed[i] += previous;
            }
            self.diagonal[i] = sum;
        }
        self.cross.add_product(a, b.conj());
    }

    fn powers(&self) -> [f64; 2] {
        std::array::from_fn(|i| self.diagonal[i] + self.absorbed[i])
    }

    fn average(&mut self, n: usize) {
        let scale = 1. / n as f64;
        self.diagonal = self.powers().map(|p| p * scale);
        self.absorbed = [0.; 2];
        let sum = std::mem::take(&mut self.cross);
        self.cross.add_scaled(sum, Z::new(scale, 0.));
    }

    fn matrix(self) -> Psd {
        let [a, b] = self.powers().map(|p| Z::new(p, 0.));
        let cross = self.cross.value();
        [[a, cross], [cross.conj(), b]]
    }
}

impl Band {
    fn fold_modes(
        &mut self,
        bins: &[Vec<Z>; 2],
        exp: f64,
        hz: f64,
        f0: f64,
        offset: f64,
        baseband: bool,
    ) -> Result<()> {
        let n = bins[0].len();
        // The coefficients of sqrt(pwr) bᵀ λ give the conjugated transfer
        // from each stationary frequency.
        let limit = (n / 2) as i32;
        for r in -limit..=limit {
            // The even grid omits Nyquist. Pad both ends to align with the
            // distinct ±M/2 modes on the M+1 verification grid.
            if 2 * r.unsigned_abs() as usize == n {
                self.modes.push([Z::default(); 2]);
                continue;
            }
            let f = if baseband && r == 0 {
                1.
            } else {
                (hz + f64::from(r) * f0).abs()
            };
            let law = PowerLaw {
                pwr: 1.,
                exp: exp * 0.5,
            };
            let bin = r.rem_euclid(n as i32) as usize;
            let mut gains = bins.each_ref().map(|b| b[bin].conj());
            match law.density(f) {
                Ok(scale) if scale.is_normal() => gains = gains.map(|z| z * scale),
                _ => {
                    // A unit-amplitude multiplier can overflow even for a
                    // finite projected mode. Include each signed numerator
                    // in the power law, preserving its singular DC check.
                    let scale = |v: f64| {
                        PowerLaw {
                            pwr: v.abs(),
                            ..law
                        }
                        .density(f)
                        .map(|a| a.copysign(v))
                    };
                    for z in &mut gains {
                        *z = Z::new(scale(z.re)?, scale(z.im)?);
                    }
                }
            }
            self.colored.add_mode(gains);
            // The outer product loses common phase. Refer the conjugated
            // coefficients to time zero so an alias retains its phase error.
            self.modes.push(if offset == 0. {
                gains
            } else {
                let rotation = super::phase(f64::from(r) * offset);
                gains.map(|g| g * rotation)
            });
        }
        Ok(())
    }

    fn total(&self) -> Psd {
        let mut sum = self.white;
        for (v, c) in sum.diagonal.iter_mut().zip(self.colored.powers()) {
            *v += c;
        }
        sum.cross.add_scaled(self.colored.cross, Z::new(1., 0.));
        sum.matrix()
    }

    fn agrees(&self, other: &Self) -> bool {
        if self.modes.len() != other.modes.len() || self.pair_modes.len() != other.pair_modes.len()
        {
            return false;
        }
        // Compare the power of the complex residual before independent
        // sources or opposite sidebands can hide each other's errors.
        let mut residual = [[0.; 2]; 2];
        for (row, (left, right)) in residual.iter_mut().zip([
            (&self.pair_modes, &other.pair_modes),
            (&self.modes, &other.modes),
        ]) {
            for (a, b) in left.iter().zip(right) {
                for i in 0..2 {
                    row[i] += (a[i] - b[i]).norm2();
                }
            }
        }
        [(self.white, other.white), (self.colored, other.colored)]
            .into_iter()
            .enumerate()
            .all(|(j, (a, b))| {
                let (a, b) = (a.matrix(), b.matrix());
                let p = [0, 1].map(|i| a[i][i].re.max(b[i][i].re));
                let floor = [0, 1].map(|i| self.floor[j][i] + other.floor[j][i]);
                let cross = 1e-8 * detmath::sqrt(p[0]) * detmath::sqrt(p[1])
                    + detmath::sqrt(floor[0]) * detmath::sqrt(p[1])
                    + detmath::sqrt(floor[1]) * detmath::sqrt(p[0]);
                (0..2).all(|i| {
                    let tolerance = 1e-8 * p[i] + floor[i];
                    floor[i].is_finite()
                        && p[i].is_finite()
                        && (a[i][i].re - b[i][i].re).abs() <= tolerance
                        && residual[j][i] <= tolerance
                }) && (a[0][1] - b[0][1]).abs() <= cross
            })
    }
}

// The adjoint envelope is complex. Negative and positive bins are independent.
fn envelope(
    grid: &mut GridTransform,
    lambda: &[Z],
    dim: usize,
    m: usize,
    limit: usize,
    offset: f64,
) -> Result<Vec<Z>> {
    let k = (lambda.len() / dim) / 2;
    let rotations: Vec<_> = (k - limit..=k + limit)
        .map(|j| (j, super::phase((j as f64 - k as f64) * offset)))
        .collect();
    let mut samples = vec![Z::default(); dim * m];
    // Reuse the HB FFT's cached roots on the odd verification grid too.
    grid.run(
        dim,
        m,
        |row, bins| {
            bins.fill(Z::default());
            for &(j, rotation) in &rotations {
                bins[(j + m - k) % m] = lambda[j * dim + row] * rotation;
            }
            fft(bins, true);
            Ok(())
        },
        |row, bins, ()| {
            samples[row * m..][..m].copy_from_slice(bins);
        },
    )?;
    Ok(samples)
}

#[cfg(test)]
#[path = "pnoise_tests.rs"]
mod tests;

#[path = "qp_noise.rs"]
mod qp_noise;
