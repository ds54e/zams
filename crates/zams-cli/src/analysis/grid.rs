//! Visit deck sweep coordinates without storing the generated axis. Use the
//! same indexed formulas and endpoint snapping as the solver's SPICE grids.
use super::*;
use crate::spectre::{FrequencyGrid, Spacing};
use zams_solve::{AcScale, AcSweep};

fn intervals(span: f64) -> Result<(usize, bool)> {
    if !(0.0..((1_u64 << 53) as f64).min(usize::MAX as f64)).contains(&span) {
        return Err("unrepresentable sweep size".into());
    }
    let nearest = span.round();
    let aligned = (span - nearest).abs() <= 4. * f64::EPSILON * span;
    Ok((
        if aligned { nearest } else { span.floor() } as usize,
        aligned,
    ))
}

fn visit(
    count: usize,
    ascending: bool,
    sample: impl Fn(usize) -> f64,
    mut emit: impl FnMut(f64) -> Result<()>,
) -> Result<()> {
    let mut previous = None;
    for index in 0..count {
        let value = sample(index);
        if !value.is_finite()
            || previous.is_some_and(|p| if ascending { value <= p } else { value >= p })
        {
            return Err("unrepresentable sweep increment".into());
        }
        emit(value)?;
        previous = Some(value);
    }
    Ok(())
}

pub(super) fn dc(sweep: &DcSweep, emit: impl FnMut(f64) -> Result<()>) -> Result<()> {
    let DcSweep {
        start, stop, step, ..
    } = *sweep;
    if ![start, stop, step].iter().all(|x| x.is_finite())
        || step == 0.
        || (stop > start && step < 0.)
        || (stop < start && step > 0.)
    {
        return Err("invalid DC sweep".into());
    }
    let delta = stop - start;
    let (n, aligned) = intervals(if delta.is_finite() {
        delta / step
    } else {
        stop / step - start / step
    })?;
    visit(
        n + 1,
        step > 0.,
        |i| {
            if i == 0 {
                start
            } else if i == n && aligned {
                stop
            } else {
                step.mul_add(i as f64, start)
            }
        },
        emit,
    )
}

pub(super) fn frequencies(
    card: AcSweep,
    spec: Option<&FrequencyGrid<f64>>,
    mut emit: impl FnMut(f64) -> Result<()>,
) -> Result<()> {
    let AcSweep {
        start,
        stop,
        points,
        scale,
    } = card;
    let explicit = spec.map_or(&[][..], |s| s.explicit.as_slice());
    if explicit.iter().any(|f| !f.is_finite() || *f < 0.) {
        return Err("invalid explicit frequency".into());
    }
    let mut extra = explicit.iter().copied().peekable();
    if explicit.is_empty() && spec.is_some_and(|s| !s.range) {
        return Err("empty frequency grid".into());
    }
    let mut merged = |hz| {
        while extra.peek().is_some_and(|&f| f <= hz) {
            let f = extra.next().unwrap();
            if f < hz {
                emit(f)?;
            }
        }
        emit(hz)
    };
    if spec.is_none_or(|s| s.range) {
        let spacing = spec.map(|s| &s.spacing);
        let log = matches!(spacing, Some(Spacing::Log))
            || (matches!(spacing, Some(Spacing::Auto)) && start > 0. && stop / start >= 10.);
        if points == 0
            || !start.is_finite()
            || !stop.is_finite()
            || start < 0.
            || stop < start
            || (start == 0. && (log || scale != AcScale::Lin))
        {
            return Err("invalid AC frequency sweep".into());
        }
        if let Some(Spacing::Step(step)) = spacing {
            if *step <= 0. {
                return Err("frequency step must be positive".into());
            }
            dc(
                &DcSweep {
                    source: String::new(),
                    start,
                    stop,
                    step: *step,
                },
                merged,
            )?;
        } else if start == stop || (points == 1 && (log || scale == AcScale::Lin)) {
            merged(start)?;
        } else if log || scale == AcScale::Lin {
            visit(
                points,
                true,
                |i| {
                    if i == 0 {
                        return start;
                    }
                    if i == points - 1 {
                        return stop;
                    }
                    let t = i as f64 / (points - 1) as f64;
                    if log {
                        ((1. - t) * start.ln() + t * stop.ln()).exp()
                    } else {
                        start + (stop - start) * t
                    }
                },
                merged,
            )?;
        } else {
            let base = if scale == AcScale::Dec {
                std::f64::consts::LN_10
            } else {
                std::f64::consts::LN_2
            };
            let relative = (stop - start) / start;
            let span = if relative.is_finite() {
                relative.ln_1p()
            } else {
                stop.ln() - start.ln()
            };
            let (n, aligned) = intervals(span / base * points as f64)?;
            visit(
                n + 1,
                true,
                |i| {
                    if i == 0 {
                        return start;
                    }
                    if i == n && aligned {
                        return stop;
                    }
                    let exponent = base * (i as f64 / points as f64);
                    let ratio = exponent.exp();
                    if ratio.is_finite() {
                        start * ratio
                    } else {
                        (start.ln() + exponent).exp()
                    }
                },
                merged,
            )?;
        }
    }
    for hz in extra {
        emit(hz)?;
    }
    Ok(())
}
