//! Small-signal variance from a deterministic initial state on the recorded mesh.
use super::*;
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
    pub fn crossing_noise(
        &self,
        target: &CrossingSpec,
        trigger: Option<&CrossingSpec>,
        opts: NoiseOptions,
    ) -> Result<TransientNoise> {
        let measure = |spec, trigger: Option<&CrossingSpec>| {
            let mut rhs = vec![vec![0.; self.injectable.len()]; self.biases.len()];
            let mut seed = |spec, sign| {
                self.seed_crossing(spec, sign, &mut rhs)
                    .map_err(|e| AmsError::NoiseUnresolved(e.to_string()))
            };
            let point = seed(spec, 1.)?;
            if let Some(tr) = trigger {
                let delay = point.time - seed(tr, -1.)?.time;
                return self.noise_variance(rhs, delay, opts);
            }
            let noise = self.noise_variance(rhs, point.time, opts)?;
            if noise.sigma >= point.headroom_s {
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
        self.noise_variance(rhs, nominal, opts)
    }

    fn noise_variance(
        &self,
        rhs: Vec<Vec<f64>>,
        nominal: f64,
        opts: NoiseOptions,
    ) -> Result<TransientNoise> {
        let mut lambda = vec![Vec::new(); rhs.len()];
        self.reverse(rhs, |k, _, v| lambda[k] = v.to_vec())?;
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
                            let corner = fmax * (-LOG_STEP * j as f64).exp();
                            *h *= (-std::f64::consts::TAU * corner * dt).exp();
                            let a = g * law.pwr.sqrt() * bank.weights[j];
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
        let sigma = (white + colored).sqrt();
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
