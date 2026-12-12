//! Mismatch of two transfers evaluated on the same physical draws.
use super::ac_mismatch::ac_projection;
use super::dc_mismatch::CorrelationFactor;
use super::{AcMismatchParameter, AcMismatchPoint, Backend, Circuit, Pair, Z};
use crate::{error, Result, XfSource};

/// One linear combination of unit XF sources and a differential readout.
#[derive(Clone, Copy, Debug)]
pub struct XfPath<'a> {
    /// Complex weights in the units of each source. Repeated entries add.
    pub excitation: &'a [(XfSource, Z)],
    pub output: Pair,
}

#[derive(Debug)]
pub struct AcRatioMismatch {
    pub parameters: Vec<(String, f64)>,
    pub points: Vec<AcRatioMismatchPoint>,
}

#[derive(Debug)]
pub struct AcRatioMismatchPoint {
    pub numerator: AcMismatchPoint,
    pub denominator: AcMismatchPoint,
    /// Q = numerator / denominator, including Cartesian covariance at Q = 0.
    pub ratio: AcMismatchPoint,
    /// Linear CMRR or PSRR, |den| / sqrt(|num|² + s_numᴴ R s_num).
    /// None for perfect rejection (zero second moment) or overflow.
    pub rejection_floor: Option<f64>,
    /// Nominal quadrature errors, absent at a null. The corresponding
    /// standard deviations are ratio.polar.db and ratio.polar.phase_deg.
    pub iq: Option<IqImbalance>,
}

#[derive(Debug)]
pub struct IqImbalance {
    pub gain_db: f64,
    /// Signed phase error in [-180, 180) for a numerator leading by 90°.
    /// Reverse the polarity of a lagging quadrature path to use this convention.
    pub phase_error_deg: f64,
}

impl Circuit {
    /// Paired XF mismatch in `[numerator, denominator]` order. Uses the same
    /// parameters, real draws and correlation as [Self::ac_mismatch]. The
    /// excitation weights replace deck AC phasors, so derivatives with respect
    /// to deck AC magnitudes and phases vanish. DC bias derivatives remain.
    ///
    /// For CMRR, use common-mode weights (1, 1) over differential (0.5, -0.5).
    /// For PSRR replace the numerator with a unit supply excitation. A zero
    /// denominator at any requested frequency fails the entire sweep.
    pub fn ac_ratio_mismatch(
        &self,
        frequencies: &[f64],
        [num, den]: [XfPath<'_>; 2],
        parameters: &[AcMismatchParameter],
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
        backend: &Backend,
    ) -> Result<AcRatioMismatch> {
        let factor = ac_projection(parameters, draws, correlation)?;
        let draws: Vec<_> = draws.iter().map(AsRef::as_ref).collect();
        let num = self.ac_experiment(num.output, self.xf_rhs(num.excitation)?)?;
        let den = self.ac_experiment(den.output, self.xf_rhs(den.excitation)?)?;
        let result = self.ac_experiments(
            frequencies,
            backend,
            |c, bias| {
                let mut parts = c.ac_mismatch_partials(parameters, bias)?;
                for stamp in &mut parts.stamps {
                    stamp.drive = Z::default();
                }
                Ok(parts)
            },
            |hz, solve| {
                let project = |point| AcMismatchPoint::project(hz, point, &draws, factor.as_ref());
                let numerator = project(solve(&num)?)?;
                let denominator = project(solve(&den)?)?;
                AcRatioMismatchPoint::new(numerator, denominator, factor.as_ref())
            },
        )?;
        Ok(AcRatioMismatch {
            parameters: result.parameters,
            points: result.points,
        })
    }
}

impl AcRatioMismatchPoint {
    fn new(
        numerator: AcMismatchPoint,
        denominator: AcMismatchPoint,
        factor: Option<&CorrelationFactor>,
    ) -> Result<Self> {
        let hz = denominator.frequency_hz;
        if denominator.output == Z::default() {
            return Err(error(format!("zero transfer denominator at {hz} Hz")));
        }
        // Preserve exact cancellation when the same transfer occurs on both paths.
        let q = if numerator.output == denominator.output {
            Z::new(1., 0.)
        } else {
            numerator.output / denominator.output
        };
        let quotient = |a: &[Z], b: &[Z]| {
            a.iter()
                .zip(b)
                .map(|(&da, &db)| (da - q * db) / denominator.output)
                .collect()
        };
        let derivatives: Vec<Z> = quotient(&numerator.derivatives, &denominator.derivatives);
        let sensitivities = quotient(&numerator.sensitivities, &denominator.sensitivities);
        if !q.is_finite()
            || derivatives
                .iter()
                .chain(&sensitivities)
                .any(|z| !z.is_finite())
        {
            return Err(error("non-finite AC transfer ratio or sensitivity"));
        }
        let ratio = AcMismatchPoint::from_draws(hz, q, derivatives, sensitivities, factor)?;
        let leakage = numerator.output.abs().hypot(numerator.rms);
        let rejection_floor = (leakage > 0.)
            .then(|| denominator.output.abs() / leakage)
            .filter(|v| v.is_finite());
        let scale = q.re.abs().max(q.im.abs());
        let iq = (scale > 0.).then(|| IqImbalance {
            gain_db: 20. * (scale.log10() + (q.re / scale).hypot(q.im / scale).log10()),
            phase_error_deg: (q.im.atan2(q.re).to_degrees() + 90.).rem_euclid(360.) - 180.,
        });
        Ok(AcRatioMismatchPoint {
            numerator,
            denominator,
            ratio,
            rejection_floor,
            iq,
        })
    }
}
