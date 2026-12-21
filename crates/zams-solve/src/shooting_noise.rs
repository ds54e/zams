//! Projection of independent stationary processes onto discrete shooting adjoints.
use super::*;
use crate::complex::ComplexSum;
use crate::{Circuit, HbPhaseNoisePoint, PowerLaw};

#[derive(Clone, Copy)]
enum Drive<'a> {
    Harmonic(&'a [ComplexSum], f64),
    Constant,
    Tr,
    End,
}

impl Drive<'_> {
    // Each source can inject into several residual rows coherently.
    fn gain(self, circuit: &Circuit, source: &NoiseSource, weights: &[DriveWeights]) -> ComplexSum {
        let mut gain = ComplexSum::default();
        for &(node, weight) in &source.rows {
            let g = self.weight(weights, circuit.residual_row(node));
            gain.add_scaled(g, Complex64::new(weight, 0.));
        }
        gain
    }

    fn weight(self, weights: &[DriveWeights], row: Node) -> ComplexSum {
        let select: fn(f64, f64) -> f64 = match self {
            Self::Harmonic(h, _) => return h.get(row.0).copied().unwrap_or_default(),
            Self::Constant => |end, tr| end + 2. * tr,
            Self::Tr => |_, tr| tr,
            Self::End => |end, _| end,
        };
        let component = |w: &DriveWeights| {
            select(
                crate::voltage(&w.end, row),
                w.tr.get(row.0).copied().unwrap_or_default(),
            )
        };
        Complex64::new(component(&weights[0]), weights.get(1).map_or(0., component)).into()
    }
}

// A TR-BDF2 endpoint is also the next step's left evaluation. These
// contributions drive the same sample, including across the period seam.
#[derive(Default)]
struct WhiteNode {
    width: f64,
    gain: Vec<Complex64>,
}

impl WhiteNode {
    fn save(&mut self, width: f64, dim: usize, gain: impl Fn(Node) -> Complex64) {
        self.width = width;
        self.gain.clear();
        self.gain.extend((0..dim).map(|i| gain(Node(i))));
    }
}

struct WhiteSample<'a> {
    drive: Drive<'a>,
    width: f64,
    shared: Option<&'a WhiteNode>,
}

impl WhiteSample<'_> {
    fn power(
        &self,
        circuit: &Circuit,
        source: &NoiseSource,
        weights: &[DriveWeights],
        period: f64,
        psd: f64,
    ) -> f64 {
        let mut gain = self.drive.gain(circuit, source, weights);
        if let Drive::Harmonic(_, fraction) = self.drive {
            return Self::weighted_power(fraction, psd, gain.value());
        }
        let mut width = self.width;
        if let Some(node) = self.shared {
            width += node.width;
            for &(row, weight) in &source.rows {
                if let Some(g) = node.gain.get(circuit.residual_row(row).0) {
                    gain.add_product(*g, Complex64::new(weight, 0.));
                }
            }
        }
        Self::weighted_power(period / width, psd, gain.value())
    }

    fn weighted_power(weight: f64, psd: f64, gain: Complex64) -> f64 {
        let density = weight * psd;
        let square = gain.norm2();
        if density.is_normal() && square.is_normal() {
            return density * square;
        }
        // Avoid losing a representable result to either intermediate.
        let amplitude = (gain * psd.sqrt()) * weight.sqrt();
        amplitude.norm2()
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
    pub(super) harmonic: Option<Vec<ComplexSum>>,
    seam_phase: Option<Complex64>,
    next: WhiteNode,
    seam: WhiteNode,
    // Stage adjoints already include their widths. Harmonic gains use h/T.
    times: Vec<(f64, f64)>,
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
            harmonic: None,
            seam_phase: None,
            next: WhiteNode::default(),
            seam: WhiteNode::default(),
            times: Vec::new(),
            traces: Vec::new(),
            pairs: Vec::new(),
        }
    }

    pub(super) fn share_endpoints(&mut self, hz: f64) {
        self.seam_phase = Some(phase(hz, self.period));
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
        let mut sample = |t,
                          bias: &[f64],
                          drive: Option<Drive>,
                          white: Option<WhiteSample<'_>>|
         -> Result<bool> {
            let mut index = 0;
            let mut pair_index = 0;
            for source in sources(t, bias)? {
                if let Some(pair) = source.pair(dim)? {
                    if initialize {
                        self.pairs.push(Vec::new());
                    }
                    if let Some(drive) = drive {
                        let gains = crate::noise::PairGain::new(pair, |r| {
                            drive.weight(weights, self.circuit.noise_tape_row(r))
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
                        trace.gains.push(
                            drive.gain(self.circuit, &source, weights).value() * law.pwr.sqrt(),
                        );
                    }
                    index += 1;
                } else {
                    let psd = source.white_density(dim)?;
                    if let Some(w) = &white {
                        self.white += w.power(self.circuit, &source, weights, self.period, psd);
                    }
                }
            }
            if index != self.traces.len() || pair_index != self.pairs.len() {
                return Err(error("inconsistent shooting spectral source count"));
            }
            index += pair_index;
            if let Some(drive) = drive.filter(|_| index != 0) {
                let weight = match drive {
                    Drive::Harmonic(_, fraction) => fraction,
                    _ => 1.,
                };
                self.times.push((t - self.start, weight));
            }
            initialize = false;
            Ok(index != 0)
        };
        let w = DenseStep::TR_WEIGHT;
        if let Some(adjoint) = &self.harmonic {
            // The transfer is already demodulated. Each interval contributes
            // its own share of the endpoint width, even across the seam.
            let mut node = |t, bias: &[f64], width| {
                let drive = Drive::Harmonic(adjoint, width / self.period);
                sample(
                    t,
                    bias,
                    Some(drive),
                    Some(WhiteSample {
                        drive,
                        width,
                        shared: None,
                    }),
                )
            };
            if step.middle.is_some() {
                node(middle, &step.bias, w * h)?;
                node(step.end, &step.state, (1. - 2. * w) * h)?;
                node(step.start, first, w * h)?;
            } else {
                node(step.end, &step.state, h)?;
            }
            return Ok(());
        }
        let tr = step.middle.as_ref().map(|_| Drive::Tr);
        let seam_phase = self.seam_phase.filter(|_| tr.is_some());
        let (mid, end, left) = if let Some(z) = seam_phase {
            // Divide each squared adjoint gain by its quadrature width. In
            // reverse order the following step's left gain is already known,
            // except at the seam, where we rotate the last gain to time zero.
            let right = (1. - 2. * w) * h;
            if self.next.gain.is_empty() {
                self.seam.save(right, dim, |row| {
                    z * Drive::End.weight(weights, row).value()
                });
            }
            let mid = WhiteSample {
                drive: Drive::Tr,
                width: w * h,
                shared: None,
            };
            let end = (!self.next.gain.is_empty()).then_some(WhiteSample {
                drive: Drive::End,
                width: right,
                shared: Some(&self.next),
            });
            let left = (step.start == self.start).then_some(WhiteSample {
                drive: Drive::Tr,
                width: w * h,
                shared: Some(&self.seam),
            });
            (mid, end, left)
        } else {
            (
                WhiteSample {
                    drive: Drive::Constant,
                    width: h,
                    shared: None,
                },
                None,
                None,
            )
        };
        let spectral = sample(middle, &step.bias, tr, Some(mid))?;
        if spectral || end.is_some() {
            sample(step.end, &step.state, Some(Drive::End), end)?;
        }
        if (spectral && tr.is_some()) || left.is_some() {
            sample(step.start, first, tr, left)?;
        }
        if seam_phase.is_some() {
            self.next
                .save(w * h, dim, |row| Drive::Tr.weight(weights, row).value());
        }
        Ok(())
    }

    pub(super) fn output_power(&self, hz: f64) -> Result<f64> {
        let (thermal, flicker) = self.fold(hz, hz)?;
        let power = thermal + flicker;
        if !power.is_finite() {
            return Err(error("non-finite PNoise spectrum"));
        }
        Ok(power)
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
        // Harmonic weights are already normalized by T. Accumulate
        // in mesh order, before applying the sideband phase.
        let period_mean = |sample: &dyn Fn(usize) -> Complex64| {
            let mut mean = ComplexSum::default();
            for (j, &(_, weight)) in self.times.iter().enumerate() {
                mean.add_product(sample(j), Complex64::new(weight, 0.));
            }
            mean.value()
        };
        // Trace gains are fixed, while drain/gate gains depend on signed frequency.
        let trace_means = self.harmonic.as_ref().map(|_| {
            self.traces
                .iter()
                .map(|trace| period_mean(&|j| trace.gains[j]))
                .collect::<Vec<_>>()
        });
        let mut power = 0.;
        let mut phases = Vec::with_capacity(self.times.len());
        for k in lo..=hi {
            let shift = k as f64 * f0;
            let drive = demod_hz + shift;
            if drive.abs() * self.max_step >= 0.5 {
                continue;
            }
            // The constant-pencil transfer has no readout phase left.
            let drive = if self.harmonic.is_some() {
                shift
            } else {
                drive
            };
            // The period mean integrates to zero at nonzero harmonics.
            // Subtract it first to prevent leakage on a clipped mesh.
            let remove_dc = self.harmonic.is_some() && k != 0;
            phases.clear();
            phases.extend(
                self.times
                    .iter()
                    .map(|&(t, weight)| phase(drive, t) * weight),
            );
            let project = |sample: &dyn Fn(usize) -> Complex64, mean: Option<Complex64>| {
                let dc = if remove_dc {
                    mean.unwrap_or_else(|| period_mean(sample))
                } else {
                    Complex64::default()
                };
                let mut sum = ComplexSum::default();
                for (j, &z) in phases.iter().enumerate() {
                    sum.add_product(sample(j) - dc, z);
                }
                sum.value()
            };
            let f = (hz + shift).abs();
            for pair in &self.pairs {
                thermal += project(&|j| pair[j].at(hz + shift), None).norm2();
            }
            for (i, trace) in self.traces.iter().enumerate() {
                let gain = if let Some(means) = &trace_means {
                    project(&|j| trace.gains[j], Some(means[i]))
                } else {
                    // Preserve the discrete stage sum and its rounding order.
                    trace
                        .gains
                        .iter()
                        .zip(&phases)
                        .fold(Complex64::default(), |sum, (&g, &z)| sum + g * z)
                };
                let pwr = gain.norm2();
                power += if pwr.is_normal() || gain == Complex64::default() {
                    PowerLaw {
                        pwr,
                        exp: trace.exp,
                    }
                    .density(f)?
                } else {
                    // Scale the amplitude first when its square is out of range.
                    PowerLaw {
                        pwr: gain.abs(),
                        exp: trace.exp * 0.5,
                    }
                    .density(f)?
                    .powi(2)
                };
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
        let (thermal, flicker) = projection.fold(offset_hz, 0.)?;
        shooting_phase_noise(shot.period, offset_hz, thermal, flicker)
    }
}

fn shooting_phase_noise(
    period: f64,
    offset_hz: f64,
    thermal: f64,
    flicker: f64,
) -> Result<HbPhaseNoisePoint> {
    let f0 = period.recip();
    let square = f0.powi(2);
    let gain = if square.is_normal() {
        square / offset_hz
    } else {
        (f0 / offset_hz) * f0
    };
    let colored = HbPhaseNoisePoint::scale_power(flicker, gain);
    HbPhaseNoisePoint::from_psd(
        HbPhaseNoisePoint::scale_power(thermal, gain) + colored,
        colored,
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, Config};

    #[test]
    fn phase_noise_retains_finite_power_at_extreme_offsets() -> Result<()> {
        let point = shooting_phase_noise(1., 1e-200, 1e-300, 2e-300)?;
        assert!((point.phase_psd / 3e100 - 1.).abs() < 1e-14);
        assert!((point.flicker_phase_psd / 2e100 - 1.).abs() < 1e-14);
        let tiny = shooting_phase_noise(1., 1., f64::from_bits(1), 0.)?;
        assert!(tiny.l_dbc_per_hz.is_finite());
        let silent = shooting_phase_noise(1., f64::from_bits(1), 0., 0.)?;
        assert_eq!(silent.phase_psd, 0.);
        assert_eq!(silent.l_dbc_per_hz, f64::NEG_INFINITY);
        Ok(())
    }

    fn clipped_mesh_noise(source: impl Fn(Node, f64) -> NoiseSource) -> Result<f64> {
        let run = |osdi_workers| {
            let mut b = CircuitBuilder::new();
            let out = b.node("out");
            b.resistor(out, GROUND, 1.);
            b.capacitor(out, GROUND, 1. / TAU);
            let sim = Simulator::new(
                b.build()?,
                Config {
                    method: Method::BackwardEuler,
                    osdi_workers,
                    initial_step: 0.375,
                    max_step: 0.375,
                    adaptive: false,
                    ..Default::default()
                },
                vec![],
                true,
            )?;
            let orbit = ForcedOrbit::shoot(
                &sim,
                Shooting {
                    period: 1.,
                    max_newton: 3,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
            )?;
            orbit.pnoise(0.25, out, NoiseReadout::TimeAverage, |t, _| {
                Ok(vec![source(out, if t == 1. { 5. } else { 1. })])
            })
        };
        let power = run(1)?;
        assert_eq!(power.to_bits(), run(20)?.to_bits());
        // Undo the common RC transfer at the output frequency.
        Ok(power * (1. + 0.25_f64.powi(2)))
    }

    #[test]
    fn white_density_and_coherent_gain_can_have_opposite_extreme_scales() -> Result<()> {
        for (weight, psd, expected) in [(1e-180, 1e300, 1e-60), (1e180, 1e-300, 1e60)] {
            let power = clipped_mesh_noise(|out, _| NoiseSource {
                rows: vec![(out, weight)],
                spectrum: NoiseSpectrum::White(psd),
            })?;
            assert!((power / expected - 1.).abs() < 1e-12, "{power:e}");
        }
        Ok(())
    }

    fn sideband_power() -> f64 {
        // Endpoint weights (3/8, 3/8, 1/4) give mean 2, so the centered
        // amplitudes are (-1, -1, 3). Only k = ±1 pass Nyquist besides DC.
        (Complex64::new(0.75, 0.) - (phase(1., 0.375) + phase(1., 0.75)) * 0.375).norm2()
    }

    #[test]
    fn flicker_subtracts_weighted_mean_only_at_nonzero_harmonics() -> Result<()> {
        let actual = clipped_mesh_noise(|out, a| {
            NoiseSource::between(
                out,
                GROUND,
                NoiseSpectrum::Flicker(PowerLaw {
                    pwr: a * a,
                    exp: 1.,
                }),
            )
        })?;
        let expected = 4. / 0.25 + sideband_power() * (1. / 0.75 + 1. / 1.25);
        assert!((actual - expected).abs() < 1e-12, "{actual} vs {expected}");
        Ok(())
    }

    #[test]
    fn drain_gate_subtracts_weighted_mean_at_each_sideband_frequency() -> Result<()> {
        let actual = clipped_mesh_noise(|out, a| NoiseSource {
            rows: vec![],
            spectrum: NoiseSpectrum::DrainGate(zams_osdi::DrainGate {
                drain: out.0 as u32,
                gate: out.0 as u32,
                source: zams_osdi::abi::GROUND,
                drain_amplitude: a,
                gate_amplitude: a,
                tau: 1. / TAU,
            }),
        })?;
        let density = |f: f64| 1. + f * f / (1. + f * f);
        let expected = 4. * density(0.25) + sideband_power() * (density(-0.75) + density(1.25));
        assert!((actual - expected).abs() < 1e-12, "{actual} vs {expected}");
        Ok(())
    }
}
