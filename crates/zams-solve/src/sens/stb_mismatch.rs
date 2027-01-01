//! Bidirectional loop-gain derivatives and moving stability margins.
use super::ac_mismatch::{ac_projection, project_draws};
use super::dc_mismatch::CorrelationFactor;
use super::{AcMismatchParameter, AdjointLu, Backend, Circuit, SparseLuBackend, TAU, Z};
use crate::{error, sparse_lu::ComplexGpLu, Result, StabilityPoint};
use std::f64::consts::{LN_10, PI};

#[derive(Debug)]
pub struct StbMismatch {
    pub parameters: Vec<(String, f64)>,
    pub points: Vec<StbMismatchPoint>,
    pub unity_gain_hz: Option<StbMetric>,
    pub phase_margin_deg: Option<StbMetric>,
    pub phase_crossing_hz: Option<f64>,
    pub gain_margin_db: Option<StbMetric>,
}

#[derive(Clone, Debug)]
pub struct StbMismatchPoint {
    pub frequency_hz: f64,
    pub return_ratio: Z,
    /// Per radian/second, at fixed bias and parameters.
    pub d_t_d_omega: Z,
    /// Fixed-frequency derivatives in physical parameter order.
    pub derivatives: Vec<Z>,
    /// Signed changes per standardized draw.
    pub sensitivities: Vec<Z>,
}

#[derive(Debug)]
pub struct StbMetric {
    pub value: f64,
    pub sigma: f64,
    /// Total derivatives including movement of the crossing.
    pub derivatives: Vec<f64>,
    pub sensitivities: Vec<f64>,
}

impl Circuit {
    /// One bidirectional Tian sweep with the same axes, draws, correlation and
    /// worker settings as [Self::ac_mismatch]. Only the probe drives the AC
    /// experiments. Supply increasing Hz samples resolving each crossing and
    /// less than half a turn between samples. The first simple unity and
    /// negative-real crossings are refined independently. Missing metrics are None.
    pub fn stb_mismatch(
        &self,
        frequencies: &[f64],
        probe: &str,
        parameters: &[AcMismatchParameter],
        draws: &[impl AsRef<[(usize, f64)]>],
        correlation: Option<&[Vec<f64>]>,
        backend: &Backend,
    ) -> Result<StbMismatch> {
        self.check_ac_sensitivity_devices()?;
        let correlation = ac_projection(parameters, draws, correlation)?;
        let draws: Vec<_> = draws.iter().map(AsRef::as_ref).collect();
        self.stb_project::<false>(frequencies, probe, parameters, &draws, correlation, backend)
    }

    /// Refine the same moving crossings without requesting any card derivatives.
    pub fn stb_values(
        &self,
        frequencies: &[f64],
        probe: &str,
        backend: &Backend,
    ) -> Result<StbMismatch> {
        self.stb_project::<false>(frequencies, probe, &[], &[], None, backend)
    }

    pub(in crate::circuit) fn stb_project<const MARGINS_ONLY: bool>(
        &self,
        frequencies: &[f64],
        probe: &str,
        parameters: &[AcMismatchParameter],
        draws: &[&[(usize, f64)]],
        correlation: Option<CorrelationFactor>,
        backend: &Backend,
    ) -> Result<StbMismatch> {
        if frequencies.is_empty() || frequencies.windows(2).any(|w| w[0] >= w[1]) {
            return Err(error("STB mismatch requires an increasing frequency grid"));
        }
        let (branch, p, n, source) = self.stability_probe(probe)?;
        if source.value(0.) != 0. {
            return Err(error("STB requires a zero-volt probe"));
        }
        self.sens_selector((p, n))?;
        self.check_channels("stbmatch")?;
        self.with_lti(backend, |c, bias, matrix| {
            let parts = if parameters.is_empty() {
                super::Partials::default()
            } else {
                c.ac_mismatch_partials(parameters, bias)?
            };
            // The bias adjoint contracts only with -∂Fdc/∂p. Pure charge
            // parameters have no such term, even in a nonlinear loop. Avoid
            // differencing device Jacobians for an identically zero product.
            let dc = (c.traits().nonlinear() && parts.stamps.iter().any(|s| !s.dc.is_zero()))
                .then(|| AdjointLu::factor(&c.jacobians(0., bias)?.0))
                .transpose()?;
            let sample =
                |worker: &Circuit, hz: f64, lu: &ComplexGpLu, work: &mut [Z], project: bool| {
                    let mut v = vec![Z::default(); work.len()];
                    let mut i = v.clone();
                    v[branch.0].re = 1.;
                    lu.solve(&mut v, work);
                    i[p.0].re = 1.;
                    lu.solve(&mut i, work);
                    let ip = i[branch.0];
                    i.fill(Z::default());
                    i[n.0].re = 1.;
                    lu.solve(&mut i, work);
                    let (vp, vn, iv) = (v[p.0], v[n.0], v[branch.0]);
                    let (ineg, vs) = (i[branch.0], i[n.0]);
                    let (t, d) = StabilityPoint::tian_parts([vp, vn, iv], [ip, ineg, vs]);

                    // T + 1 = (Vp - Vn)(Ip - In)/D = 1/D. The two shorted
                    // injections differ only by unit branch current, so dIp = dIn.
                    // Likewise dVp = dVn. Differentiate D = Ip Vp + In Vn - 2 Iv Vs.
                    let scale = (Z::new(-1., 0.) / d) / d;
                    let mut hv = vec![Z::default(); work.len()];
                    let mut hi = hv.clone();
                    hv[p.0] = (ip + ineg) * scale;
                    hv[branch.0] = vs * scale * -2.;
                    hi[branch.0] = (vp + vn) * scale;
                    hi[n.0] = iv * scale * -2.;
                    let mut slope = Z::default();
                    let mut derivatives =
                        vec![Z::default(); if project { parameters.len() } else { 0 }];
                    for (x, mut h) in [(&v, hv), (&i, hi)] {
                        lu.solve_transpose(&mut h, work);
                        slope += matrix.charge_product(&h, x);
                        if !project {
                            continue;
                        }
                        let dual = dc
                            .as_ref()
                            .map(|dc| worker.sens_bias_dual(bias, dc, x, &h, hz))
                            .transpose()?;
                        for s in &parts.stamps {
                            derivatives[s.param] += s.ac_matrix(&h, x, hz);
                            if let Some(dual) = &dual {
                                derivatives[s.param] += s.ac_bias(dual);
                            }
                        }
                    }
                    if !t.is_finite()
                        || !slope.is_finite()
                        || derivatives.iter().any(|z| !z.is_finite())
                    {
                        return Err(error(format!("undefined STB sensitivity at {hz} Hz")));
                    }
                    Ok(StbMismatchPoint {
                        frequency_hz: hz,
                        return_ratio: t,
                        d_t_d_omega: Z::new(slope.im, -slope.re),
                        sensitivities: if project {
                            project_draws(&derivatives, draws)?
                        } else {
                            Vec::new()
                        },
                        derivatives,
                    })
                };
            let (workers, init) = c.sens_workers(frequencies.len());
            let points = matrix.sweep_with_workers(
                frequencies,
                workers,
                init,
                |w, _, hz, lu, work, _| sample(w, hz, lu, work, !MARGINS_ONLY),
            )?;
            let mut report = StbMismatch {
                parameters: parts.labels.clone(),
                points,
                unity_gain_hz: None,
                phase_margin_deg: None,
                phase_crossing_hz: None,
                gain_margin_db: None,
            };
            // The search needs only T and its angular slope. A margin
            // request contracts the parameter and bias adjoints at the
            // accepted roots, including exact grid hits. A full sweep
            // already carries those columns on every sample.
            let sample = &sample;
            let matrix = &matrix;
            let sampler = |project| {
                let mut lane = None;
                move |hz| {
                    let next =
                        match &mut lane {
                            Some(next) => next,
                            None => lane.insert(matrix.sampler(move |_, hz, lu, work, _| {
                                sample(c, hz, lu, work, project)
                            })?),
                        };
                    next(hz)
                }
            };
            let mut project = sampler(true);
            report.margins(correlation.as_ref(), sampler(!MARGINS_ONLY), |p| {
                if MARGINS_ONLY {
                    project(p.frequency_hz)
                } else {
                    Ok(p)
                }
            })?;
            Ok(report)
        })
    }
}

impl StbMismatchPoint {
    fn phase(&self) -> f64 {
        self.return_ratio.im.atan2(self.return_ratio.re)
    }

    fn metric(
        &self,
        value: f64,
        correlation: Option<&CorrelationFactor>,
        total: impl Fn(Z) -> f64,
    ) -> Result<StbMetric> {
        // d ln(T) gives d ln|T| and d phase in radians in its two components.
        let project = |row: &[Z]| {
            row.iter()
                .map(|&dt| total(dt / self.return_ratio))
                .collect::<Vec<_>>()
        };
        let derivatives = project(&self.derivatives);
        let sensitivities = project(&self.sensitivities);
        let sigma = match correlation {
            Some(f) => f.components(&sensitivities).fold(0., f64::hypot),
            None => sensitivities.iter().copied().fold(0., f64::hypot),
        };
        if !sigma.is_finite()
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
}

fn wrap(angle: f64) -> f64 {
    (angle + PI).rem_euclid(TAU) - PI
}

impl StbMismatch {
    fn margins(
        &mut self,
        r: Option<&CorrelationFactor>,
        mut sample: impl FnMut(f64) -> Result<StbMismatchPoint>,
        mut at_root: impl FnMut(StbMismatchPoint) -> Result<StbMismatchPoint>,
    ) -> Result<()> {
        let mut previous = None;
        let mut previous_phase = None;
        for b in &self.points {
            // A zero brackets unity on either side, but interrupts phase unwrapping.
            let a = previous.replace(b).unwrap_or(b);
            if self.unity_gain_hz.is_none() {
                let gain = |p: &StbMismatchPoint| p.return_ratio.abs() - 1.;
                if let Some(p) = crossing(
                    a,
                    b,
                    gain,
                    |p| {
                        if p.return_ratio == Z::default() {
                            0. // Fall back to bisection at the magnitude cusp.
                        } else {
                            (p.d_t_d_omega / p.return_ratio).re * p.return_ratio.abs()
                        }
                    },
                    &mut sample,
                )? {
                    let k = p.d_t_d_omega / p.return_ratio;
                    if k.re != 0. {
                        let p = at_root(p)?;
                        self.unity_gain_hz =
                            Some(p.metric(p.frequency_hz, r, |g| -g.re / k.re / TAU)?);
                        let left = previous_phase.unwrap_or_else(|| wrap(p.phase()));
                        let pm = PI + left + wrap(p.phase() - left);
                        let direction = -k.re.signum();
                        let pm = if k.re > 0. { -wrap(pm) } else { pm };
                        self.phase_margin_deg = Some(p.metric(pm.to_degrees(), r, |g| {
                            direction * (g.im - k.im * (g.re / k.re)).to_degrees()
                        })?);
                    }
                }
            }
            if b.return_ratio == Z::default() {
                previous_phase = None;
                continue;
            }
            let a = if previous_phase.is_some() { a } else { b };
            let left = previous_phase.unwrap_or_else(|| wrap(b.phase()));
            let phase = left + wrap(b.phase() - left);
            previous_phase = Some(phase);
            if self.gain_margin_db.is_none() {
                let target = PI + TAU * ((phase.max(left) - PI) / TAU).floor();
                if target >= left.min(phase) {
                    let angle = |p: &StbMismatchPoint| {
                        if p.return_ratio == Z::default() {
                            0.
                        } else {
                            wrap(p.phase() - target)
                        }
                    };
                    if let Some(p) = crossing(
                        a,
                        b,
                        angle,
                        |p| (p.d_t_d_omega / p.return_ratio).im,
                        &mut sample,
                    )?
                    .filter(|p| p.return_ratio.re < 0.)
                    {
                        let k = p.d_t_d_omega / p.return_ratio;
                        if k.im != 0. {
                            let p = at_root(p)?;
                            self.phase_crossing_hz = Some(p.frequency_hz);
                            self.gain_margin_db =
                                Some(p.metric(-20. * p.return_ratio.abs().log10(), r, |g| {
                                    -20. / LN_10 * (g.re - k.re * (g.im / k.im))
                                })?);
                        }
                    }
                }
            }
        }
        Ok(())
    }
}

// Safeguarded Newton only inside a detected bracket. Every trial uses the
// frozen bias and an algebraic angular slope, including at the final root.
fn crossing(
    a: &StbMismatchPoint,
    b: &StbMismatchPoint,
    residual: impl Fn(&StbMismatchPoint) -> f64,
    slope: impl Fn(&StbMismatchPoint) -> f64,
    sample: &mut impl FnMut(f64) -> Result<StbMismatchPoint>,
) -> Result<Option<StbMismatchPoint>> {
    let (fa, fb) = (residual(a), residual(b));
    if fb == 0. {
        return Ok(Some(b.clone()));
    }
    if fa == 0. || fa.signum() == fb.signum() {
        return Ok(None);
    }
    let (mut lo, mut hi) = (a.frequency_hz, b.frequency_hz);
    let (mut left, mut right) = (a.return_ratio, b.return_ratio);
    let relative_span = (hi - lo) / hi;
    let original = (left, right);
    let zero = |l, r| StabilityPoint::brackets_zero(original, relative_span, l, r);
    let mut p = if fa.abs() < fb.abs() { a } else { b }.clone();
    for _ in 0..80 {
        let f = residual(&p);
        if f.abs() <= 8. * f64::EPSILON {
            return Ok((!zero(p.return_ratio, p.return_ratio)).then_some(p));
        }
        if f.signum() == fa.signum() {
            lo = p.frequency_hz;
            left = p.return_ratio;
        } else {
            hi = p.frequency_hz;
            right = p.return_ratio;
        }
        if lo.next_up() >= hi {
            if zero(left, right) {
                return Ok(None);
            }
            break;
        }
        let hz = p.frequency_hz - f / (TAU * slope(&p));
        if hz == p.frequency_hz && f.abs() <= 1e-10 {
            break;
        }
        p = sample(if lo < hz && hz < hi {
            hz
        } else {
            lo.midpoint(hi)
        })?;
    }
    if residual(&p).abs() > 1e-10 {
        return Err(error("STB crossing failed to converge"));
    }
    Ok(Some(p))
}
