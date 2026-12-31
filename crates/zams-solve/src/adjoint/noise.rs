//! Small-signal variance from a deterministic initial state on the recorded mesh.
use super::*;
use crate::detmath;
use crate::{
    api::AmsError,
    floquet::NoiseSpectrum,
    noise::{Bank, LOG_STEP, POLES},
    voltage,
};

#[derive(Clone, Copy, Debug, Default)]
pub struct NoiseOptions {
    pub flicker: bool,
    /// Top OU corner. Defaults to half the reciprocal of the longest step.
    pub fmax: Option<f64>,
}

#[derive(Clone, Copy, Debug)]
pub struct TransientNoise {
    pub nominal: f64,
    pub white_variance: f64,
    pub flicker_variance: f64,
    pub sigma: f64,
}

impl AdjointTape {
    /// Record noise about a deterministic initial state. A UIC projection
    /// is held fixed, so this tape cannot give parameter sensitivities
    /// through startup. Use `record` for parameter gradients.
    pub fn record_noise(sim: &mut Simulator, strobe: f64) -> Result<Self> {
        Self::record_noise_with_stops(sim, &[strobe])
    }

    fn record_noise_with_stops(sim: &mut Simulator, stops: &[f64]) -> Result<Self> {
        sim.circuit.check_wire_adjoint()?;
        let steps = AdjointSteps::from_bias(sim, stops[0])?;
        Self::record_with_stops(sim, stops, steps)
    }

    /// Re-record from the same initial state, bisecting every accepted step.
    /// Refine further before a sharp decrease in step size so that the
    /// reverse sweep also resolves the approach to a switching edge.
    /// Restore the simulator to the start of this tape before calling.
    pub fn refine_noise(self, sim: &mut Simulator) -> Result<Self> {
        if sim.time != self.biases[0].t {
            return Err(error("noise refinement requires the original start time"));
        }
        let mut stops = Vec::with_capacity(2 * self.steps.len());
        let mut start = sim.time;
        for (i, step) in self.steps.iter().enumerate() {
            // Only accepted endpoints define the mesh. The interior TR-BDF2
            // stage is neither a separate step nor the midpoint.
            let end = self.biases[step.endpoint].t;
            let next_h = self.steps.get(i + 1).map_or(f64::INFINITY, |s| s.h);
            let mut stop = start.midpoint(end);
            loop {
                let h = stop - start;
                let stage = start + GAMMA * h;
                if h < sim.config.min_step || !(start < stage && stage < stop) {
                    return Err(AmsError::NoiseUnresolved(
                        "half-step mesh below transient time resolution".into(),
                    ));
                }
                stops.push(stop);
                start = stop;
                if stop == end {
                    break;
                }
                // The adjoint travels backwards. A short edge or strobe step
                // can follow a long, settled interval whose last RC time
                // constant dominates the noise. Limit backward step growth
                // to 2x by bisecting the remaining tail towards that boundary.
                stop = if end - start > next_h {
                    start.midpoint(end)
                } else {
                    end
                };
            }
        }
        // Keep only the schedule while recording the larger tape.
        drop(self);
        Self::record_noise_with_stops(sim, &stops)
    }

    pub fn crossing_noise(
        &self,
        target: &CrossingSpec,
        trigger: Option<&CrossingSpec>,
        opts: NoiseOptions,
    ) -> Result<TransientNoise> {
        let measure = |spec, trigger: Option<&CrossingSpec>| {
            let mut rhs = vec![vec![0.; self.injectable.len()]; self.biases.len()];
            let mut jumps = self.jump_adjoints()?;
            let mut seed = |spec, sign| {
                self.seed_crossing(spec, sign, &mut rhs, &mut jumps, false)
                    .map_err(|e| AmsError::NoiseUnresolved(e.to_string()))
            };
            let point = seed(spec, 1.)?;
            if let Some(tr) = trigger {
                let delay = point.time - seed(tr, -1.)?.time;
                return self.noise_variance(rhs, jumps, delay, opts);
            }
            for jump in &point.jumps {
                for (i, &margin) in jump.voltage.iter().enumerate() {
                    let mut voltage = vec![vec![0.; self.injectable.len()]; self.biases.len()];
                    let mut limits = self.jump_adjoints()?;
                    jump.seed(spec, i == 1, &mut voltage, &mut limits)
                        .map_err(|e| AmsError::NoiseUnresolved(e.to_string()))?;
                    if self.noise_variance(voltage, limits, margin, opts)?.sigma >= margin {
                        return Err(AmsError::NoiseUnresolved(
                            "grazing crossing: rms noise reaches a source jump voltage margin"
                                .into(),
                        ));
                    }
                }
            }
            let noise = self.noise_variance(rhs, jumps, point.time, opts)?;
            if point.headroom_s.is_some_and(|s| noise.sigma >= s) {
                return Err(AmsError::NoiseUnresolved(
                    "grazing crossing: rms noise reaches the local extremum".into(),
                ));
            }
            Ok(noise)
        };
        // Common-mode jitter can cancel in a delay even if either crossing
        // can disappear. Check each edge before the signed covariance sweep.
        if let Some(tr) = trigger {
            measure(target, None)?;
            measure(tr, None)?;
        }
        measure(target, trigger)
    }

    pub fn terminal_noise(&self, weights: &[f64], opts: NoiseOptions) -> Result<TransientNoise> {
        let rhs = self.terminal_weights(weights)?;
        let nominal = self.stage_output(&rhs);
        self.noise_variance(rhs, self.jump_adjoints()?, nominal, opts)
    }

    fn noise_variance(
        &self,
        rhs: Vec<Vec<f64>>,
        jumps: JumpAdjoints,
        nominal: f64,
        opts: NoiseOptions,
    ) -> Result<TransientNoise> {
        self.circuit.reject_bjt_ptf("transient noise")?;
        let mut lambda = vec![Vec::new(); rhs.len()];
        self.reverse_with_jumps(rhs, |k, _, v| lambda[k] = v.to_vec(), jumps)?;
        let fmax = opts
            .fmax
            .unwrap_or_else(|| 0.5 / self.steps.iter().map(|s| s.h).fold(0., f64::max));
        if !fmax.is_finite() || fmax <= 0. {
            return Err(error("invalid noise bandwidth"));
        }
        let mut white = 0.;
        let mut colored = 0.;
        let mut previous = None;
        let mut history: Vec<[f64; POLES]> = Vec::new();
        for step in &self.steps {
            if step.method != Method::TrBdf2 {
                return Err(error("transient noise requires TR-BDF2"));
            }
            let k = step.endpoint;
            let bias = &self.biases[k - 1];
            let dt = bias.t - previous.replace(bias.t).unwrap_or(bias.t);
            let mut index = 0;
            for source in self
                .circuit
                .periodic_model_noise(bias.t, &bias.x, opts.flicker)?
            {
                let g = source
                    .rows
                    .iter()
                    .map(|&(row, a)| {
                        a * (2. * voltage(&lambda[k - 1], row) + voltage(&lambda[k], row))
                    })
                    .sum::<f64>();
                match source.spectrum {
                    NoiseSpectrum::DrainGate(_) => {
                        return Err(AmsError::NoiseUnresolved(
                            "TNOIMOD=2 requires a signed frequency projection".into(),
                        ))
                    }
                    NoiseSpectrum::White(p) => white += p * g * g / (2. * step.h),
                    NoiseSpectrum::PowerLaw(law) | NoiseSpectrum::Flicker(law) => {
                        if law.exp == 0. {
                            white += law.pwr * g * g / (2. * step.h);
                            continue;
                        }
                        let bank = Bank::new(law.exp, fmax)?;
                        if index == history.len() {
                            history.push([0.; POLES]);
                        }
                        // Each accumulator holds the exponentially decayed sum of all earlier
                        // signed projections. Count off-diagonal covariance twice.
                        for (j, h) in history[index].iter_mut().enumerate() {
                            let corner = fmax * detmath::exp(-LOG_STEP * j as f64);
                            *h *= detmath::exp(-std::f64::consts::TAU * corner * dt);
                            let a = g * detmath::sqrt(law.pwr) * bank.weights[j];
                            colored += a * (a + 2. * *h);
                            *h += a;
                        }
                        index += 1;
                    }
                }
            }
            if index != history.len() {
                return Err(AmsError::NoiseUnresolved(
                    "changed flicker source set".into(),
                ));
            }
        }
        let sigma = detmath::sqrt(white + colored);
        if !sigma.is_finite() || !nominal.is_finite() {
            return Err(AmsError::NoiseUnresolved("invalid noise integral".into()));
        }
        Ok(TransientNoise {
            nominal,
            white_variance: white,
            flicker_variance: colored,
            sigma,
        })
    }
}

#[test]
fn noise_refinement_bisects_fixed_and_adaptive_steps() -> Result<()> {
    for adaptive in [false, true] {
        let diode = if adaptive { "D1 out 0 1e-14 0.026" } else { "" };
        let c = crate::parse_netlist(&format!(
            "Vin in 0 PWL(0 0 7e-9 1)\nR1 in out 1k\nC1 out 0 1p\n{diode}"
        ))?;
        let config = crate::Config {
            adaptive,
            initial_step: 2e-9,
            max_step: 2e-9,
            ..Default::default()
        };
        let mut sim = Simulator::new(c, config, vec![], true)?;
        let initial = sim.snapshot()?;
        let coarse = AdjointTape::record(&mut sim, 10e-9)?;
        let mut grid = vec![0.];
        grid.extend(coarse.steps.iter().map(|s| coarse.biases[s.endpoint].t));
        assert!(grid.contains(&7e-9));
        if adaptive {
            assert!(coarse.steps.iter().any(|s| s.h < 0.1 * sim.config.max_step));
        }
        sim.restore(&initial)?;
        let fine = coarse.refine_noise(&mut sim)?;
        let mut accepted = fine.steps.iter().map(|s| fine.biases[s.endpoint].t);
        for &[a, b] in grid.array_windows() {
            assert!(accepted.any(|t| t == a.midpoint(b)));
            assert!(accepted.any(|t| t == b));
        }
        assert!(fine.steps.len() <= 3 * (grid.len() - 1));
    }
    Ok(())
}
