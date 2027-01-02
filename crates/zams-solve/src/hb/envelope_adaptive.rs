//! Adaptive slow-time integration. Both phase grids refer to the same accepted time.
use super::*;

/// Slow-time step sizes in seconds and tolerances on raw phase-sampled charge
/// (flux for inductor rows). The relative tolerance uses each sample's magnitude.
#[derive(Clone, Copy, Debug)]
pub struct EnvelopeOptions {
    pub initial_step: f64,
    /// A corner or the stop time can clip a step below this retry floor.
    pub min_step: f64,
    pub max_step: f64,
    pub atol: f64,
    pub rtol: f64,
}

/// Accepted slow-time samples, including the stationary point at zero.
#[derive(Clone, Debug)]
pub struct EnvelopeTrace {
    pub times: Vec<f64>,
    pub points: Vec<HarmonicBalance>,
    pub work: EnvelopeWork,
}

const MAX_TRACE_FRAMES: usize = 100_000;
const MAX_TRACE_BYTES: usize = 256 * 1024 * 1024;

fn trace_frame_limit(k: usize, dim: usize) -> usize {
    let row = size_of::<Vec<Z>>().saturating_add(dim.saturating_mul(size_of::<Z>()));
    let spectrum = k.saturating_add(1).saturating_mul(row);
    // Allow for geometric growth of the two outer vectors.
    let frame = spectrum.saturating_add(2 * (size_of::<HarmonicBalance>() + size_of::<f64>()));
    MAX_TRACE_FRAMES.min(MAX_TRACE_BYTES / frame)
}

fn next_corner(source: &Source, t: f64) -> Option<f64> {
    match source {
        Source::Dc(_) => None,
        Source::Pwl(points) => points
            .get(points.partition_point(|&(s, _)| s <= t))
            .map(|p| p.0),
        Source::Pulse(p) => p.next_break(t),
        Source::RepeatingPwl(p) => p.next_break(t),
        Source::Analytic(w) => w
            .breaks()
            .iter()
            .copied()
            .filter(|&s| s > t)
            .min_by(f64::total_cmp),
    }
}

struct GridHistory {
    charge: ChargeHistory,
    // The additional accepted increment needed for the cubic derivative defect.
    older_difference: Samples,
}

impl GridHistory {
    fn new(system: &System, x: &Spectrum, size: usize) -> Result<Self> {
        let charge = ChargeHistory::stationary(system, x, size)?;
        Ok(Self {
            older_difference: charge.difference.clone(),
            charge,
        })
    }

    fn commit(&mut self, next: Samples) {
        std::mem::swap(&mut self.older_difference, &mut self.charge.difference);
        self.charge.advance(next);
    }
}

// Each stencil returns the endpoint derivative defect divided by the leading
// BDF coefficient, hence an error in charge units. Form differences first so
// a stationary orbit with a large charge offset has exactly zero error.
enum Defect {
    // On the first step of a smooth interval a separate BE midpoint supplies
    // the third sample for a quadratic derivative, without using pre-corner data.
    Midpoint {
        fraction: f64,
        charge: [Samples; 2],
    },
    // Quadratic minus secant derivative (BE, or conservative BDF2 startup).
    Quadratic {
        ratio: f64,
        weight: f64,
    },
    // Cubic minus quadratic derivative on four nonuniform accepted/trial times.
    Cubic {
        ratio: f64,
        older_ratio: f64,
        span_ratio: f64,
        weight: f64,
    },
}

impl Defect {
    fn step_factor(&self, lte: f64) -> f64 {
        let exponent = if matches!(self, Self::Cubic { .. }) {
            -1. / 3.
        } else {
            -0.5
        };
        (0.9 * lte.powf(exponent)).clamp(0.2, 2.)
    }

    fn score(
        &self,
        index: usize,
        grid: &GridHistory,
        trial: &Samples,
        opt: EnvelopeOptions,
    ) -> f64 {
        let mut peak = 0.0_f64;
        for (i, phase) in trial.iter().enumerate() {
            for (j, &q) in phase.iter().enumerate() {
                let previous = grid.charge.previous[i][j];
                let delta = q - previous;
                let old = grid.charge.difference[i][j];
                let defect = match *self {
                    Self::Midpoint {
                        fraction,
                        ref charge,
                    } => {
                        let mid = charge[index][i][j];
                        (q - mid) / (1. - fraction) - (mid - previous) / fraction
                    }
                    Self::Quadratic { ratio, weight } => (delta - old * ratio) * weight,
                    Self::Cubic {
                        ratio,
                        older_ratio,
                        span_ratio,
                        weight,
                    } => {
                        let d1 = old * ratio;
                        let d2 = grid.older_difference[i][j] * older_ratio;
                        ((delta - d1) - (d1 - d2) * span_ratio) * weight
                    }
                };
                let score = defect.abs() / (opt.atol + opt.rtol * q.abs().max(previous.abs()));
                if !score.is_finite() {
                    return f64::INFINITY;
                }
                peak = peak.max(score);
            }
        }
        peak
    }
}

impl Step<'_> {
    fn defect_stencil(
        &self,
        times: &[f64],
        end: f64,
        smooth_steps: usize,
        gain: &Source,
        verify_n: usize,
        blocks: &mut Blocks,
    ) -> Result<Defect> {
        let n = times.len() - 1;
        let t = times[n];
        let h = end - t;
        if smooth_steps == 0 {
            let mid = t + 0.5 * h;
            let (half, mid_gain) = if mid > t && mid < end {
                (mid - t, gain.value(mid))
            } else {
                // Adjacent representable times can both be PWL corners. The HB
                // equation only needs the elapsed time and the interpolated gain.
                (0.5 * h, gain.value(t).midpoint(gain.value(end)))
            };
            let probe = Step {
                alpha: half.recip(),
                ..*self
            };
            let x = probe.newton(self.previous.to_vec(), mid_gain, blocks)?;
            let system = &self.driven.system;
            return Ok(Defect::Midpoint {
                fraction: half / h,
                charge: [
                    charge_samples(system, &x, system.n)?,
                    charge_samples(system, &x, verify_n)?,
                ],
            });
        }
        let ratio = h / (t - times[n - 1]);
        if self.beta == 0. || smooth_steps == 1 {
            return Ok(Defect::Quadratic {
                ratio,
                weight: (ratio / (1. + ratio)) / (self.alpha * h),
            });
        }
        // h*(h+h_prev)*DD3 / alpha, written in terms of charge increments.
        Ok(Defect::Cubic {
            ratio,
            older_ratio: h / (times[n - 1] - times[n - 2]),
            span_ratio: (end - times[n - 1]) / (t - times[n - 2]),
            weight: (h / (end - times[n - 2])) / (self.alpha * h),
        })
    }
}

impl Circuit {
    /// Integrate a driven RF envelope from zero to `stop` (seconds). The slow
    /// waveform multiplies the carrier amplitudes. Pulse and PWL corners are
    /// exact boundaries. The step landing on a corner and the first step out
    /// use backward Euler, as does startup. Other steps use BDF2 with growth
    /// limited to 2x. Set `max_step` to resolve any smooth modulation.
    /// The trace retains at most 100,000 frames within a 256 MiB storage budget.
    /// Each accepted point passes a charge LTE test and a harmonic residual
    /// check on an independent grid, as in the fixed-step envelope.
    pub fn hb_envelope_adaptive(
        &self,
        f0: f64,
        k: usize,
        stop: f64,
        gain: &Source,
        opt: EnvelopeOptions,
    ) -> Result<EnvelopeTrace> {
        self.solve_adaptive_envelope(f0, k, stop, gain, opt, self.hb_transient_control)
    }

    fn solve_adaptive_envelope(
        &self,
        f0: f64,
        k: usize,
        stop: f64,
        gain: &Source,
        opt: EnvelopeOptions,
        unsupported: Option<&str>,
    ) -> Result<EnvelopeTrace> {
        self.validate_lumped_envelope()?;
        if !(stop.is_finite()
            && stop >= 0.
            && gain.valid()
            && opt.min_step > 0.
            && opt.min_step <= opt.initial_step
            && opt.initial_step <= opt.max_step
            && opt.max_step.is_finite()
            && opt.atol.is_finite()
            && opt.atol > 0.
            && opt.rtol.is_finite()
            && opt.rtol >= 0.)
        {
            return Err(error(
                "invalid adaptive HB envelope interval, waveform, step bounds or tolerances",
            ));
        }
        let frame_limit = trace_frame_limit(k, self.core.init.len());
        let budget_error = || error("adaptive HB envelope trace exceeds frame or byte budget");
        if frame_limit == 0 || stop / opt.max_step > (frame_limit - 1) as f64 {
            return Err(budget_error());
        }
        let mut last_active = 0;
        let (driven, initial, solves) =
            self.initial_envelope(f0, k, gain.value(0.), unsupported)?;
        let system = &driven.system;
        // Use the same phases for the midpoint LTE stencil, accepted
        // history and residual. Linear laws only need the charge LTE grid.
        let verify_n = if system.workers[0].traits().nonlinear() {
            verification_size(system.n, self.needs_fine_hb_grid())
        } else {
            2 * system.n + 1
        };
        let mut grids = [
            GridHistory::new(system, &initial.harmonics, system.n)?,
            GridHistory::new(system, &initial.harmonics, verify_n)?,
        ];
        let mut blocks = Blocks::new(&driven.jacobian.0, k + 1)?;
        let mut trace = EnvelopeTrace {
            times: vec![0.],
            points: vec![initial],
            work: EnvelopeWork::default(),
        };
        let mut t = 0.;
        let mut proposed = opt.initial_step;
        let mut smooth_steps = 0;
        while t < stop {
            if trace.times.len() >= frame_limit {
                return Err(budget_error());
            }
            let n = trace.work.outer_steps;
            let previous_h = (smooth_steps > 0).then(|| t - trace.times[n - 1]);
            let limit = previous_h.map_or(proposed, |h| proposed.min(2. * h));
            let corner = next_corner(gain, t);
            let boundary = corner.unwrap_or(stop).min(stop);
            let mut end = boundary.min(t + limit);
            // Rounding the sum upwards could violate the growth bound.
            if end - t > limit {
                end = end.next_down();
            }
            if end < boundary && t + 1.9 * limit > boundary {
                let mid = t.midpoint(boundary);
                if mid > t && mid < end {
                    end = mid;
                }
            }
            let h = end - t;
            let prev_h = previous_h.unwrap_or(h);
            let ratio = h / prev_h;
            if !(h > 0. && ratio > 0. && ratio <= 2. && h.recip().is_finite()) {
                return Err(error("adaptive HB envelope step is not representable"));
            }
            let landing = corner == Some(end);
            let be = smooth_steps == 0 || landing;
            let (alpha, beta) = if be {
                (h.recip(), 0.)
            } else {
                (
                    ((1. + 2. * ratio) / (1. + ratio)) / h,
                    (ratio / (1. + ratio)) / prev_h,
                )
            };
            let previous = &trace.points[n].harmonics;
            let step = Step {
                driven: &driven,
                previous,
                older: &trace.points[n.saturating_sub(1)].harmonics,
                last_carrier: &trace.points[last_active].harmonics[1],
                history: &grids[0].charge,
                alpha,
                beta,
            };
            let value = gain.value(end);
            let trial = step
                .solve_point(value, &mut blocks, &mut HbGmresScratch::default())
                .and_then(|x| {
                    let stencil = step.defect_stencil(
                        &trace.times,
                        end,
                        smooth_steps,
                        gain,
                        verify_n,
                        &mut blocks,
                    )?;
                    Ok((x, stencil))
                });
            let shrink = match trial {
                Ok((x, stencil)) => {
                    let verify = Step {
                        history: &grids[1].charge,
                        ..step
                    };
                    let charge = [
                        charge_samples(system, &x, system.n)?,
                        verify.verified_charge(&x, value, n + 1)?,
                    ];
                    let mut lte = 0_f64;
                    for (i, grid) in grids.iter().enumerate() {
                        lte = lte.max(stencil.score(i, grid, &charge[i], opt));
                    }
                    let factor = stencil.step_factor(lte);
                    if lte <= 1. {
                        let point = driven.envelope_point(self, f0, x)?;
                        for (grid, q) in grids.iter_mut().zip(charge) {
                            grid.commit(q);
                        }
                        trace.times.push(end);
                        trace.points.push(point);
                        trace.work.outer_steps += 1;
                        if value != 0. {
                            last_active = n + 1;
                        }
                        t = end;
                        smooth_steps = if landing { 0 } else { smooth_steps + 1 };
                        proposed = (h * factor).clamp(opt.min_step, opt.max_step);
                        continue;
                    }
                    if h <= opt.min_step {
                        return Err(error(format!(
                            "adaptive HB envelope LTE {lte:e} at minimum step {h:e}"
                        )));
                    }
                    factor
                }
                Err(e) if is_fatal_osdi_error(&e) || h <= opt.min_step => return Err(e),
                Err(_) => 0.5,
            };
            trace.work.rejected_steps += 1;
            proposed = (h * shrink).max(opt.min_step);
            if (t + proposed).min(boundary) >= end {
                return Err(error("adaptive HB envelope retry cannot shorten step"));
            }
        }
        trace.work.hb_linear_solves = solves + blocks.linear_solves;
        Ok(trace)
    }
}

impl Simulator {
    /// Run an adaptive envelope under this simulator's analysis controls.
    pub fn hb_envelope_adaptive(
        &self,
        f0: f64,
        k: usize,
        stop: f64,
        gain: &Source,
        opt: EnvelopeOptions,
    ) -> Result<EnvelopeTrace> {
        if !self.guards.is_empty() {
            return Err(error("HB envelope does not support guards"));
        }
        self.circuit.solve_adaptive_envelope(
            f0,
            k,
            stop,
            gain,
            opt,
            self.config.hb_unsupported_control(),
        )
    }
}
