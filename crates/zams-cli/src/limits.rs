//! Check generated sizes before calling the solver's allocating grid builders.
//! The solver still validates direction, endpoint alignment and representability.
use crate::Result;
use zams_solve::{AcScale, AcSweep, DcSweep};

const MAX_POINTS: usize = 1_000_000;
pub(crate) const MAX_LUT_POINTS: usize = 4_000_000;
const MAX_TRAN_POINTS: usize = 100_000_000;

pub(crate) fn points(kind: &str, count: usize) -> Result<()> {
    if count > MAX_POINTS {
        return Err(format!("{kind} exceeds point limit of {MAX_POINTS}").into());
    }
    Ok(())
}

// Previous .alter cases share the same budget as the current grid.
pub(crate) fn sweep(kind: &str, previous: usize, count: usize) -> Result<()> {
    points(
        if previous == 0 { kind } else { ".alter sweep" },
        previous.saturating_add(count),
    )
}

pub(crate) fn trials(corners: usize, runs: u64) -> Result<()> {
    points(
        "MC --runs across corners",
        corners.saturating_mul(usize::try_from(runs).unwrap_or(usize::MAX)),
    )
}

pub(crate) fn transient(step: f64, stop: f64) -> Result<()> {
    // Decimal endpoints such as 1m / 10p can round one ULP above the cap.
    if stop / step > (MAX_TRAN_POINTS as f64).next_up() {
        return Err(format!(".tran exceeds point limit of {MAX_TRAN_POINTS}").into());
    }
    Ok(())
}

pub(crate) fn linear(start: f64, stop: f64, step: f64) -> usize {
    let delta = stop - start;
    let span = if delta.is_finite() {
        delta / step
    } else {
        stop / step - start / step
    };
    inclusive(span)
}

// Allow for an aligned inclusive stop rounded just below an integer.
fn inclusive(span: f64) -> usize {
    ((span + 4. * f64::EPSILON * span) as usize).saturating_add(1)
}

pub(crate) fn log_span(start: f64, stop: f64, density: f64, base: f64) -> f64 {
    let relative = (stop - start) / start;
    let range = if relative.is_finite() {
        relative.ln_1p()
    } else {
        stop.ln() - start.ln()
    };
    range / base * density
}

pub(crate) fn logarithmic(start: f64, stop: f64, density: f64, base: f64) -> usize {
    inclusive(log_span(start, stop, density, base))
}

pub(crate) fn dc(inner: &DcSweep, outer: Option<&DcSweep>) -> Result<()> {
    let size = |axis: &DcSweep| linear(axis.start, axis.stop, axis.step);
    points(
        "DC sweep",
        size(inner).saturating_mul(outer.map_or(1, size)),
    )
}

pub(crate) fn frequency(card: AcSweep) -> Result<()> {
    let AcSweep {
        start,
        stop,
        points: density,
        scale,
    } = card;
    if start == stop {
        return Ok(());
    }
    let count = match scale {
        AcScale::Lin => density,
        AcScale::Dec | AcScale::Oct => {
            let base = if scale == AcScale::Dec {
                std::f64::consts::LN_10
            } else {
                std::f64::consts::LN_2
            };
            logarithmic(start, stop, density as f64, base)
        }
    };
    points("frequency sweep", count)
}

#[test]
fn transient_allows_fine_steps_through_the_inclusive_limit() -> Result<()> {
    transient(1e-12, 20e-6)?;
    transient(10e-12, 1e-3)?;
    for (step, stop) in [(1., 100_000_001.), (1e-12, 200e-6), (1e-15, 1.)] {
        assert!(transient(step, stop)
            .unwrap_err()
            .to_string()
            .contains("100000000"));
    }
    Ok(())
}
