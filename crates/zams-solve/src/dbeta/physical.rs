//! Coupled device geometry and input-referred X4 transient noise.
use crate::{error, noise::mix, Method, Result, Simulator};

/// Rectangular shared diffusion stripes, beginning at source. Width is the
/// total channel width across all fingers. Multiplicity belongs to the model
/// instance. Diffusion depth is a process/layout dimension independent of L.
#[derive(Clone, Copy, Debug)]
pub struct MosSizing {
    pub width: f64,
    pub length: f64,
    pub fingers: u32,
    pub diffusion_depth: f64,
}

impl MosSizing {
    /// Return (card name, value, dvalue/dW, dvalue/dL). The derivatives pull
    /// native instance sensitivities back to the continuous sizing variables.
    /// Finger count is fixed during a continuous SQP run.
    pub fn parameters(self) -> Result<[(&'static str, f64, f64, f64); 7]> {
        let Self {
            width,
            length,
            fingers,
            diffusion_depth: depth,
        } = self;
        if fingers == 0
            || ![width, length, depth]
                .iter()
                .all(|v| v.is_finite() && *v > 0.)
        {
            return Err(error("invalid MOS sizing geometry"));
        }
        let nf = f64::from(fingers);
        let stripe = width / nf;
        let sources = f64::from(fingers / 2 + 1);
        let drains = f64::from(fingers.div_ceil(2));
        let params = [
            ("w", width, 1., 0.),
            ("l", length, 0., 1.),
            ("nf", nf, 0., 0.),
            ("as", sources * stripe * depth, (sources / nf) * depth, 0.),
            ("ad", drains * stripe * depth, (drains / nf) * depth, 0.),
            ("ps", sources * 2. * (stripe + depth), 2. * sources / nf, 0.),
            ("pd", drains * 2. * (stripe + depth), 2. * drains / nf, 0.),
        ];
        if params
            .iter()
            .any(|(_, val, _, _)| !val.is_finite() || *val <= 0.)
        {
            return Err(error("unrepresentable MOS sizing geometry"));
        }
        Ok(params)
    }
}

/// Estimate total input-referred sigma from independent X4 SpiceTrap paths
/// starting at the same accepted state. The readout returns volts referred
/// to the input (e.g. terminal differential divided by small-signal gain).
/// Use the same seed and sample count at each design for repeatable comparisons.
/// Noise prior to the supplied start state must be included by the caller if relevant.
pub fn x4_input_sigma(
    sim: &Simulator,
    strobe: f64,
    samples: usize,
    seed: u64,
    mut input_voltage: impl FnMut(&Simulator) -> Result<f64>,
) -> Result<f64> {
    if sim.config.method != Method::SpiceTrap
        || samples < 2
        || !(strobe.is_finite() && strobe > sim.time)
    {
        return Err(error(
            "X4 sigma requires SpiceTrap, a future strobe and at least two paths",
        ));
    }
    let root = sim.checkpoint(&[])?;
    let mut worker = sim.worker_clone(&root)?;
    let mut mean = 0.;
    let mut m2 = 0.;
    for k in 0..samples {
        worker.config.white_noise_seed = sim.config.white_noise_seed;
        worker.resume(&root)?;
        worker.config.white_noise_seed = Some(mix(seed.wrapping_add(k as u64)));
        worker.advance(strobe)?;
        let value = input_voltage(&worker)?;
        let delta = value - mean;
        mean += delta / (k + 1) as f64;
        m2 += delta * (value - mean);
    }
    let sigma = (m2 / (samples - 1) as f64).sqrt();
    if !sigma.is_finite() {
        return Err(error("non-finite X4 noise measurement"));
    }
    Ok(sigma)
}
