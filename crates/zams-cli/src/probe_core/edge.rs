//! Threshold arrivals shared by the XWF2 library and CLI waveform paths.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Direction {
    Rise,
    Fall,
}

// Count arrival on a plateau once. A departure is not another edge.
pub(crate) fn arrival(x: f64, y: f64, level: f64) -> Option<Direction> {
    if x < level && y >= level {
        Some(Direction::Rise)
    } else if x > level && y <= level {
        Some(Direction::Fall)
    } else {
        None
    }
}

// The two endpoints can be finite even when their difference overflows.
pub(crate) fn fraction(start: f64, end: f64, at: f64) -> f64 {
    let span = end - start;
    if span.is_finite() {
        (at - start) / span
    } else {
        (0.5 * at - 0.5 * start) / (0.5 * end - 0.5 * start)
    }
}
