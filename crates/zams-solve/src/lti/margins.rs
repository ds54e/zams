//! Recovery for moving margins when the injection solves lose precision
//! across a stiff link. Retain the original grid and all parameter columns.
use super::{Circuit, Factors, Injection, StabilityPoint, Z};
use crate::circuit::{sens, AcMismatchParameter, StbMetric, StbMismatch, StbMismatchPoint};
use crate::{api::AmsError, error, linear::Backend, Result};
use std::f64::consts::{LN_10, TAU};

fn stalled(e: &AmsError) -> bool {
    matches!(e, AmsError::ProtocolViolation(s) if s == "STB crossing failed to converge")
}

// Split only failed runs. A singleton always returns the fixed-frequency
// derivatives without attempting any off-grid refinement.
fn collect(
    grid: &[f64],
    solve: &impl Fn(&[f64]) -> Result<StbMismatch>,
    points: &mut Vec<StbMismatchPoint>,
) -> Result<()> {
    match solve(grid) {
        Ok(r) => points.extend(r.points),
        Err(e) if grid.len() > 1 && stalled(&e) => {
            let (a, b) = grid.split_at(grid.len() / 2);
            collect(a, solve, points)?;
            collect(b, solve, points)?;
        }
        Err(e) => return Err(e),
    }
    Ok(())
}

// Differentiate a moving margin, including the displacement of its
// crossing. Project each signed draw before applying the correlation.
fn metric(
    p: &StbMismatchPoint,
    value: f64,
    factor: Option<&sens::CorrelationFactor>,
    derivative: impl Fn(Z) -> f64,
) -> Result<StbMetric> {
    let project = |column: &[Z]| {
        column
            .iter()
            .map(|&dt| derivative(dt / p.return_ratio))
            .collect::<Vec<_>>()
    };
    let derivatives = project(&p.derivatives);
    let sensitivities = project(&p.sensitivities);
    let sigma = match factor {
        Some(f) => f.components(&sensitivities).fold(0., f64::hypot),
        None => sensitivities.iter().copied().fold(0., f64::hypot),
    };
    if !value.is_finite()
        || !sigma.is_finite()
        || derivatives
            .iter()
            .chain(&sensitivities)
            .any(|x| !x.is_finite())
    {
        return Err(error("non-finite STB margin derivative"));
    }
    Ok(StbMetric {
        value,
        sigma,
        derivatives,
        sensitivities,
    })
}

impl Circuit {
    /// Refine the first simple Tian crossings with signed draw sensitivities.
    /// Grid points retain nominal ratios and angular slopes. Only the
    /// margins carry parameter columns. Use [Self::stb_mismatch] for
    /// fixed-frequency derivatives across the whole grid.
    /// Empty parameter and draw lists request nominal values only. If Newton
    /// stalls, use the frozen STB sign bracket and re-evaluate the adjoints
    /// at the accepted frequencies, without differentiating an interpolant.
    pub fn stb_refined_margins(
        &self,
        grid: &[f64],
        probe: &str,
        parameters: &[AcMismatchParameter],
        draws: &[Vec<(usize, f64)>],
        correlation: Option<&[Vec<f64>]>,
        backend: &Backend,
    ) -> Result<StbMismatch> {
        let nominal = parameters.is_empty() && draws.is_empty() && correlation.is_none();
        let solve = |hz: &[f64]| {
            if nominal {
                self.stb_values(hz, probe, backend)
            } else {
                self.check_ac_sensitivity_devices()?;
                let factor = sens::ac_projection(parameters, draws, correlation)?;
                let columns: Vec<_> = draws.iter().map(Vec::as_slice).collect();
                self.stb_project::<true>(hz, probe, parameters, &columns, factor, backend)
            }
        };
        let failure = match solve(grid) {
            Err(e) if grid.len() > 1 && stalled(&e) => e,
            result => return result,
        };
        let factor = if nominal {
            None
        } else {
            sens::ac_projection(parameters, draws, correlation)?
        };
        let mut r = solve(&grid[..1])?;
        collect(&grid[1..], &solve, &mut r.points)?;
        let ports = self.dc_stability_probe(probe)?;
        // Release the native transaction before recomputing a singleton.
        let matrix = self.with_lti(backend, |_, _, matrix| Ok(matrix))?;
        let mut lane = matrix.lane(matrix.symbolic.workspace(&matrix.pattern)?);
        let mut rhs = vec![Z::default(); matrix.pattern.n];
        let mut sample = |hz| {
            matrix.factor_at(&mut lane, hz)?;
            StabilityPoint::inject(
                ports,
                Injection::FrozenTian,
                hz,
                &mut rhs,
                Factors::Pivoted(&mut lane),
                &matrix,
            )
        };
        let at = |root: StabilityPoint| -> Result<StbMismatchPoint> {
            let hz = &[root.frequency_hz];
            let mut report = if nominal {
                self.stb_values(hz, probe, backend)?
            } else {
                self.stb_mismatch(hz, probe, parameters, draws, correlation, backend)?
            };
            let p = report.points.remove(0);
            if (p.return_ratio - root.return_ratio).abs()
                > f64::EPSILON.sqrt() * root.return_ratio.abs()
            {
                return Err(failure.clone());
            }
            Ok(p)
        };
        let point = |p: &StbMismatchPoint| StabilityPoint {
            frequency_hz: p.frequency_hz,
            return_ratio: p.return_ratio,
        };
        let mut phase = 0.;
        for pair in r.points.windows(2) {
            let (a, b) = (point(&pair[0]), point(&pair[1]));
            phase = if a.return_ratio == Z::default() {
                0.
            } else {
                a.phase_near(phase)
            };
            if r.unity_gain_hz.is_none() {
                if let Some(root) = a.crossing(b, StabilityPoint::unity_residual, &mut sample)? {
                    let p = at(root)?;
                    let k = p.d_t_d_omega / p.return_ratio;
                    if k.re == 0. || !k.is_finite() {
                        return Err(failure.clone());
                    }
                    // d log(T) splits into log-magnitude and phase.
                    // Along unity, dω = -Re(d log T)/Re(∂ω log T).
                    let direction = -k.re.signum();
                    let pm = 180. + root.phase_near(phase);
                    let pm = if k.re > 0. {
                        super::phase_turn(pm) - pm
                    } else {
                        pm
                    };
                    r.unity_gain_hz = Some(metric(&p, p.frequency_hz, factor.as_ref(), |g| {
                        -g.re / k.re / TAU
                    })?);
                    r.phase_margin_deg = Some(metric(&p, pm, factor.as_ref(), |g| {
                        direction * (g.im - k.im * (g.re / k.re)).to_degrees()
                    })?);
                }
            }
            if r.gain_margin_db.is_none()
                && (a.return_ratio.re < 0. || b.return_ratio.re < 0.)
                && a.return_ratio != Z::default()
                && b.return_ratio != Z::default()
            {
                if let Some(root) = a.crossing(b, StabilityPoint::phase_residual, &mut sample)? {
                    if root.return_ratio.re < 0. {
                        let p = at(root)?;
                        let k = p.d_t_d_omega / p.return_ratio;
                        if k.im == 0. || !k.is_finite() {
                            return Err(failure.clone());
                        }
                        r.phase_crossing_hz = Some(p.frequency_hz);
                        r.gain_margin_db = Some(metric(
                            &p,
                            -20. * p.return_ratio.abs().log10(),
                            factor.as_ref(),
                            |g| -20. / LN_10 * (g.re - k.re * (g.im / k.im)),
                        )?);
                    }
                }
            }
        }
        if r.unity_gain_hz.is_none() && r.gain_margin_db.is_none() {
            return Err(failure);
        }
        Ok(r)
    }
}
