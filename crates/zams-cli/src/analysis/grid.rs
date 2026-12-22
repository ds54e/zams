//! Merge explicit frequencies with the generated sweep in ascending order.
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
    sample: impl Fn(usize) -> f64,
    mut emit: impl FnMut(f64) -> Result<()>,
) -> Result<()> {
    crate::limits::points("frequency sweep", count)?;
    let mut previous = None;
    for index in 0..count {
        let value = sample(index);
        if !value.is_finite() || previous.is_some_and(|p| value <= p) {
            return Err("unrepresentable sweep increment".into());
        }
        emit(value)?;
        previous = Some(value);
    }
    Ok(())
}

pub(super) fn frequencies(
    analysis: &str,
    card: AcSweep,
    spec: Option<&FrequencyGrid<f64>>,
    mut emit: impl FnMut(f64) -> Result<()>,
) -> Result<()> {
    // MC consumes the native AC sweep incrementally. Spectre has its own
    // spacing rules and can merge explicit frequencies into the range.
    if analysis == "ac" && spec.is_none() {
        crate::limits::frequency(card)?;
        for hz in card.frequency_iter()? {
            emit(hz?)?;
        }
        return Ok(());
    }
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
    if spec.is_none_or(|s| s.range) {
        let spacing = spec.map(|s| &s.spacing);
        let log = matches!(spacing, Some(Spacing::Log))
            || (matches!(spacing, Some(Spacing::Auto)) && start > 0. && stop / start >= 10.);
        // Log interpolation and exponentiation can round to either side
        // of an exact requested frequency. Prefer the explicit coordinate.
        let mut merged = |hz: f64| {
            let tolerance = if log || scale != AcScale::Lin {
                32. * f64::EPSILON * hz
            } else {
                0.
            };
            while let Some(f) = extra.next_if(|&f| f < hz) {
                emit(f)?;
                if hz - f <= tolerance {
                    return Ok(());
                }
            }
            // Leave a matching upper neighbor in sorted order for the
            // next iteration (or the explicit tail after the range).
            if extra.peek().is_some_and(|&f| f - hz <= tolerance) {
                return Ok(());
            }
            emit(hz)
        };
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
            crate::limits::points("frequency sweep", crate::limits::linear(start, stop, *step))?;
            DcSweep {
                source: String::new(),
                start,
                stop,
                step: *step,
            }
            .values()?
            .into_iter()
            .try_for_each(merged)?;
        } else if start == stop || (points == 1 && (log || scale == AcScale::Lin)) {
            merged(start)?;
        } else if log || scale == AcScale::Lin {
            visit(
                points,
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
            let span = crate::limits::log_span(start, stop, points as f64, base);
            let (n, aligned) = intervals(span)?;
            visit(
                n + 1,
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
