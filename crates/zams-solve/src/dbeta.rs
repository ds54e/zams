//! Worst-mode reliability sizing in independent standard-normal mismatch coordinates.
//! Supply one locally solved failure point per surface (corner, decision and path).
//! The callback re-solves those points and measures thermal noise at each trial.
use crate::adjoint::{AdjointTape, ParamSpec};
use crate::{error, Result};

mod physical;
mod qp;
pub use physical::{x4_input_sigma, MosSizing};

/// Chain rule for one physical instance parameter at the failure point. Sparse
/// entries are (coordinate index, derivative) in native units. For a physical
/// shift sigma(d)*z, include sigma in mismatch and z*dsigma/dd in design.
#[derive(Clone, Debug)]
pub struct ParameterMap {
    pub probe: ParamSpec,
    pub mismatch: Vec<(usize, f64)>,
    pub design: Vec<(usize, f64)>,
}

/// Signed FORM distance and its design derivatives on one smooth failure surface.
/// Positive distance means the nominal design is on the passing side.
#[derive(Clone, Debug)]
pub struct Surface {
    beta: f64,
    gradient: Vec<f64>,
}

impl Surface {
    /// Evaluate at a converged closest point `z` on margin(d,z) = 0, with
    /// positive margin on the passing side. The caller checks the boundary
    /// residual in margin units. Both partials are evaluated at this point.
    /// In particular dm/dd holds *standardized* z fixed, including changes
    /// in physical mismatch sigma and junction geometry as dimensions change.
    pub fn envelope(z: &[f64], dm_dz: &[f64], dm_dd: &[f64]) -> Result<Self> {
        let norm = |x: &[f64]| x.iter().fold(0_f64, |r, &v| r.hypot(v));
        let normal = norm(dm_dz);
        let distance = norm(z);
        if z.len() != dm_dz.len()
            || !distance.is_finite()
            || !(normal.is_finite() && normal > 0.)
            || dm_dd.is_empty()
        {
            return Err(error("invalid FORM point or singular margin normal"));
        }
        let projection: f64 = z.iter().zip(dm_dz).map(|(z, g)| z * (g / normal)).sum();
        let tangent = z
            .iter()
            .zip(dm_dz)
            .fold(0_f64, |r, (z, g)| r.hypot(z - projection * (g / normal)));
        if !projection.is_finite() || tangent > 0.002 * distance {
            return Err(error(
                "FORM point is not stationary on this failure surface",
            ));
        }
        // Stationarity makes z normal to the boundary. Differentiating the
        // constraint eliminates dz*/dd in the derivative of the signed norm.
        let gradient: Vec<_> = dm_dd.iter().map(|g| g / normal).collect();
        if !gradient.iter().all(|v| v.is_finite()) {
            return Err(error("non-finite envelope derivative"));
        }
        Ok(Self {
            beta: distance.copysign(-projection),
            gradient,
        })
    }

    /// Contract a deterministic strobe's terminal adjoint with coupled instance
    /// parameters. All probes share one reverse sweep at the solved boundary.
    pub fn from_adjoint(
        tape: &AdjointTape,
        objective: &[f64],
        z: &[f64],
        design_dim: usize,
        params: &[ParameterMap],
        workers: usize,
    ) -> Result<Self> {
        let probes: Vec<_> = params.iter().map(|p| p.probe.clone()).collect();
        let partials = tape.param_gradient(objective, &probes, workers)?;
        let mut dz = vec![0.; z.len()];
        let mut dd = vec![0.; design_dim];
        for (p, partial) in params.iter().zip(partials) {
            for (dest, map) in [(&mut dz, &p.mismatch), (&mut dd, &p.design)] {
                for &(i, weight) in map {
                    *dest
                        .get_mut(i)
                        .ok_or_else(|| error("invalid envelope parameter index"))? +=
                        partial * weight;
                }
            }
        }
        Self::envelope(z, &dz, &dd)
    }

    pub fn beta(&self) -> f64 {
        self.beta
    }
    pub fn gradient(&self) -> &[f64] {
        &self.gradient
    }
}

/// Surfaces in stable caller-defined order. Include every mode at every trial,
/// including those outside the previous active set.
#[derive(Clone, Debug)]
pub struct Evaluation {
    pub surfaces: Vec<Surface>,
    /// Total input-referred thermal standard deviation, in volts, at this design.
    pub sigma_n: f64,
}

impl Evaluation {
    fn validate(&self, n: usize, modes: usize) -> Result<()> {
        if modes == 0
            || self.surfaces.len() != modes
            || self.surfaces.iter().any(|s| s.gradient.len() != n)
            || !(self.sigma_n.is_finite() && self.sigma_n >= 0.)
        {
            return Err(error("incomplete beta-ascent evaluation"));
        }
        Ok(())
    }

    pub fn worst_beta(&self) -> f64 {
        self.surfaces
            .iter()
            .map(Surface::beta)
            .fold(f64::INFINITY, f64::min)
    }
}

#[derive(Debug)]
pub struct AscentResult {
    pub design: Vec<f64>,
    pub evaluation: Evaluation,
    /// Number of nonlinear trial evaluations, including rejected steps.
    pub trials: usize,
    pub accepted: usize,
}

/// Maximize minimum signed beta over continuous box-bounded sizing variables.
/// Each SQP coordinate is scaled by its box width. Start with a trust radius
/// of 10% of each range. The initial design must satisfy the X4 noise guard.
/// Reuse the same noise seeds and declared modes throughout the search.
pub fn ascend(
    initial: &[f64],
    bounds: &[[f64; 2]],
    lsb: f64,
    max_trials: usize,
    mut evaluate: impl FnMut(&[f64]) -> Result<Evaluation>,
) -> Result<AscentResult> {
    if initial.is_empty()
        || initial.len() != bounds.len()
        || !(lsb.is_finite() && lsb > 0.)
        || !initial
            .iter()
            .zip(bounds)
            .all(|(&x, &[lo, hi])| lo < hi && (hi - lo).is_finite() && (lo..=hi).contains(&x))
    {
        return Err(error("invalid beta-ascent bounds, initial design or LSB"));
    }
    let mut design = initial.to_vec();
    let mut current = evaluate(&design)?;
    let modes = current.surfaces.len();
    current.validate(design.len(), modes)?;
    let limit = 0.25 * lsb;
    if current.sigma_n > limit {
        return Err(error("initial thermal noise exceeds 0.25 LSB"));
    }
    let mut trials = 0;
    let mut accepted = 0;
    let mut radius = 0.1_f64;
    while trials < max_trials && radius >= 1e-8 {
        let mut active: Vec<_> = current.surfaces.iter().collect();
        active.sort_by(|a, b| a.beta.total_cmp(&b.beta));
        active.truncate(8);
        let (trial, predicted) = qp::propose(&active, &design, bounds, radius)?;
        if predicted <= 1e-12 * (1. + current.worst_beta().abs()) {
            break;
        }
        let checked = evaluate(&trial)?;
        trials += 1;
        checked.validate(design.len(), modes)?;
        let gain = checked.worst_beta() - current.worst_beta();
        let ratio = gain / predicted;
        if checked.sigma_n <= limit && gain > 0. && ratio >= 0.1 {
            design = trial;
            current = checked;
            accepted += 1;
            if ratio >= 0.75 {
                radius = (2. * radius).min(1.);
            }
        } else {
            radius *= 0.5;
        }
    }
    Ok(AscentResult {
        design,
        evaluation: current,
        trials,
        accepted,
    })
}
