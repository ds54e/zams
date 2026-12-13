//! Projection of independent stationary processes onto discrete shooting adjoints.
use super::*;
use crate::{Circuit, HbPhaseNoisePoint, PowerLaw};

#[derive(Clone, Copy)]
enum Drive {
    Constant,
    Tr,
    End,
}

impl Drive {
    // Each source can inject into several residual rows coherently.
    fn gain(self, circuit: &Circuit, source: &NoiseSource, weights: &[DriveWeights]) -> Complex64 {
        let row_gain = self.row_gain(weights);
        let mut gain = Complex64::default();
        for &(node, weight) in &source.rows {
            gain += row_gain(circuit.residual_row(node)) * weight;
        }
        gain
    }

    fn row_gain(self, weights: &[DriveWeights]) -> impl Fn(Node) -> Complex64 + '_ {
        move |row| {
            let component = |w: &DriveWeights| {
                let end = crate::voltage(&w.end, row);
                let tr = w.tr.get(row.0).copied().unwrap_or_default();
                match self {
                    Self::Constant => end + 2. * tr,
                    Self::Tr => tr,
                    Self::End => end,
                }
            };
            Complex64::new(component(&weights[0]), weights.get(1).map_or(0., component))
        }
    }
}

struct Trace {
    nodes: Vec<Node>,
    exp: f64,
    gains: Vec<Complex64>,
}

pub(super) struct Projection<'a> {
    circuit: &'a Circuit,
    period: f64,
    start: f64,
    max_step: f64,
    white: f64,
    times: Vec<f64>,
    traces: Vec<Trace>,
    pairs: Vec<Vec<crate::noise::PairGain>>,
}

impl<'a> Projection<'a> {
    pub(super) fn new(circuit: &'a Circuit, period: f64, start: f64) -> Self {
        Self {
            circuit,
            period,
            start,
            max_step: 0.,
            white: 0.,
            times: Vec::new(),
            traces: Vec::new(),
            pairs: Vec::new(),
        }
    }

    // One real adjoint for timing, real and imaginary adjoints for forced noise.
    pub(super) fn step(
        &mut self,
        step: &Step,
        first: &[f64],
        weights: &[DriveWeights],
        sources: &mut impl FnMut(f64, &[f64]) -> Result<Vec<NoiseSource>>,
    ) -> Result<()> {
        let h = step.end - step.start;
        let middle = step
            .middle
            .as_ref()
            .map_or(step.start + h * 0.5, |m| m.time);
        let dim = first.len();
        let mut initialize = self.max_step == 0.;
        self.max_step = self.max_step.max(h);
        // White noise is an interval average. Spectral drives need the extra
        // evaluations. For BE its sole drive is at the right endpoint.
        let mut sample = |t, bias: &[f64], drive: Option<Drive>, white: bool| -> Result<bool> {
            let mut index = 0;
            let mut pair_index = 0;
            for source in sources(t, bias)? {
                if let Some(pair) = source.pair(dim)? {
                    if initialize {
                        self.pairs.push(Vec::new());
                    }
                    if let Some(drive) = drive {
                        let gains = crate::noise::PairGain::new(pair, |r| {
                            drive.row_gain(weights)(self.circuit.noise_tape_row(r))
                        });
                        self.pairs
                            .get_mut(pair_index)
                            .ok_or_else(|| error("extra shooting drain/gate source"))?
                            .push(gains);
                    }
                    pair_index += 1;
                    continue;
                }
                if let Some(law) = source.power_law(dim)? {
                    if initialize {
                        self.traces.push(Trace {
                            nodes: source.rows.iter().map(|r| r.0).collect(),
                            exp: law.exp,
                            gains: Vec::new(),
                        });
                    }
                    let trace = self
                        .traces
                        .get_mut(index)
                        .filter(|trace| {
                            trace.exp == law.exp
                                && trace
                                    .nodes
                                    .iter()
                                    .copied()
                                    .eq(source.rows.iter().map(|r| r.0))
                        })
                        .ok_or_else(|| error("inconsistent shooting 1/f sources"))?;
                    if let Some(drive) = drive {
                        trace
                            .gains
                            .push(drive.gain(self.circuit, &source, weights) * law.pwr.sqrt());
                    }
                    index += 1;
                } else {
                    let psd = source.white_density(dim)?;
                    if white {
                        let gain = Drive::Constant.gain(self.circuit, &source, weights);
                        self.white += (self.period / h) * psd * gain.norm2();
                    }
                }
            }
            if index != self.traces.len() || pair_index != self.pairs.len() {
                return Err(error("inconsistent shooting spectral source count"));
            }
            index += pair_index;
            if index != 0 && drive.is_some() {
                self.times.push(t - self.start);
            }
            initialize = false;
            Ok(index != 0)
        };
        let tr = step.middle.as_ref().map(|_| Drive::Tr);
        if sample(middle, &step.bias, tr, true)? {
            sample(step.end, &step.state, Some(Drive::End), false)?;
            if tr.is_some() {
                sample(step.start, first, tr, false)?;
            }
        }
        Ok(())
    }

    // The forced adjoint includes output demodulation, so inject at f+k/T.
    // The timing PPV is periodic: Fourier analyze it at k/T alone, but still
    // evaluate the stationary density at |offset+k/T|. The stage solves
    // already include the local integration weights, even on a nonuniform mesh.
    pub(super) fn fold(&self, hz: f64, demod_hz: f64) -> Result<(f64, f64)> {
        let mut thermal = self.white;
        if self.traces.is_empty() && self.pairs.is_empty() {
            return Ok((thermal, 0.));
        }
        if demod_hz * self.max_step >= 0.5 {
            return Err(error("unresolved shooting 1/f frequency at mesh Nyquist"));
        }
        let f0 = self.period.recip();
        let nyquist = 0.5 * self.period / self.max_step;
        let center = -demod_hz * self.period;
        let lo = (center - nyquist).floor() as i64;
        let hi = (center + nyquist).ceil() as i64;
        let mut power = 0.;
        let mut gains = vec![Complex64::default(); self.traces.len()];
        for k in lo..=hi {
            let shift = k as f64 * f0;
            let drive = demod_hz + shift;
            if drive.abs() * self.max_step >= 0.5 {
                continue;
            }
            let f = (hz + shift).abs();
            for pair in &self.pairs {
                let gain = pair
                    .iter()
                    .zip(&self.times)
                    .fold(Complex64::default(), |sum, (p, &t)| {
                        sum + p.at(hz + shift) * phase(drive, t)
                    });
                thermal += gain.norm2();
            }
            if self.traces.is_empty() {
                continue;
            }
            if f == 0. || !f.is_finite() {
                return Err(error("singular shooting 1/f sideband frequency"));
            }
            gains.fill(Complex64::default());
            for (j, &t) in self.times.iter().enumerate() {
                let z = phase(drive, t);
                for (gain, trace) in gains.iter_mut().zip(&self.traces) {
                    *gain += trace.gains[j] * z;
                }
            }
            for (gain, trace) in gains.iter().zip(&self.traces) {
                power += PowerLaw {
                    pwr: gain.norm2(),
                    exp: trace.exp,
                }
                .density(f);
            }
        }
        Ok((thermal, power))
    }
}

impl AutonomousOrbit {
    /// Linearized one-sided phase noise at a positive offset, including device
    /// flicker. A nonzero mean PPV projection of a 1/f source gives a 1/f³
    /// contribution. Unlike [Self::phase_diffusion], this has no linewidth cutoff.
    pub fn phase_noise_at(&self, offset_hz: f64) -> Result<HbPhaseNoisePoint> {
        if !offset_hz.is_finite() || offset_hz <= 0. {
            return Err(error("expected positive phase noise offset"));
        }
        let shot = &self.fine;
        shot.check_transverse_stability(self.probe)?;
        let mut bar = shot.phase_adjoint(self.probe)?;
        let mut work = vec![0.; bar.len()];
        let mut projection = Projection::new(&self.circuit, shot.period, shot.steps[0].start);
        for (step, (_, first)) in shot.steps.iter().zip(&self.samples).rev() {
            let (left, weights) = step.reverse_stages(bar, &mut work, None);
            bar = left;
            projection.step(step, first, &[weights], &mut |t, x| {
                self.circuit.periodic_device_noise(t, x)
            })?;
        }
        // Convert integrated timing to fractional frequency (divide by T),
        // then integrate to phase with amplitude gain f0 / offset.
        let scale = (shot.period.recip().powi(2) / offset_hz).powi(2);
        let (thermal, flicker) = projection.fold(offset_hz, 0.)?;
        let flicker_phase_psd = flicker * scale;
        let phase_psd = thermal * scale + flicker_phase_psd;
        if !phase_psd.is_finite() {
            return Err(error("non-finite shooting phase noise"));
        }
        Ok(HbPhaseNoisePoint {
            phase_psd,
            flicker_phase_psd,
            l_dbc_per_hz: 10. * (phase_psd * 0.5).log10(),
        })
    }
}
