//! Threshold arrivals on adjacent samples. The incoming segment owns its
//! right knot, including a touch or the first point of a plateau. Starting
//! on the level, staying there and leaving it are never new arrivals.
#[path = "probe_core/edge.rs"]
mod edge;
pub use edge::{crossing_coordinate, difference, fraction, interpolate, weighted_interpolation};

/// Sign of the incoming slope on an increasing time axis.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Direction {
    Rise,
    Fall,
}

/// Test an ordered chord after the caller validates its domain. AC measurements
/// also use an ordered negative infinity for zero magnitude in dB.
pub fn arrival(x: f64, y: f64, level: f64) -> Option<Direction> {
    if x < level && y >= level {
        Some(Direction::Rise)
    } else if x > level && y <= level {
        Some(Direction::Fall)
    } else {
        None
    }
}

/// Linear crossing coordinate and its sub-ulp residual for an arrival.
/// Measurement chords may have coincident times (an instantaneous jump)
/// or a reversing DC coordinate. The strict sampled time axis below cannot.
pub fn linear_hit(t0: f64, t: f64, x: f64, y: f64, level: f64) -> (f64, f64) {
    if t0 == t || y == level {
        return (t, 0.);
    }
    let hit = crossing_coordinate(t0, t, x, y, level);
    // Recenter the chord at the rounded hit when both translations
    // are exact. The remaining offset can be smaller than one clock
    // ulp and still matter when subtracting two nearby events.
    let (a, da) = difference(t0, hit);
    let (b, db) = difference(t, hit);
    if da == 0. && db == 0. && (a != t0 || b != t) {
        let offset = crossing_coordinate(a, b, x, y, level);
        return difference(hit, -offset);
    }
    (hit, 0.)
}

/// Count only arrivals that passed the direction and window filters. LAST
/// keeps replacing the current selection. Occurrence zero is never a hit.
pub fn select_occurrence(count: &mut u64, requested: Option<u64>) -> bool {
    *count = count.saturating_add(1);
    requested.is_none_or(|n| n == *count)
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Crossing {
    pub t_cross: f64,
    pub direction: Direction,
    pub occurrence: u64,
}

/// A single-valued piecewise-linear time series needs at least one segment.
pub fn validate_axis(times: &[f64]) -> Result<(), &'static str> {
    if times.len() < 2 {
        return Err("need at least two waveform samples");
    }
    if times.iter().any(|t| !t.is_finite()) || times.windows(2).any(|p| p[0] >= p[1]) {
        return Err("waveform times must be finite and strictly increasing");
    }
    Ok(())
}

/// Validate the entire series before yielding any events. A gap would make
/// every subsequent occurrence ambiguous. None selects either slope sign.
/// An empty iterator means no crossing, never a fabricated hit at time zero.
pub fn crossings<'a>(
    times: &'a [f64],
    values: &'a [f64],
    level: f64,
    wanted: Option<Direction>,
) -> Result<impl Iterator<Item = Crossing> + 'a, &'static str> {
    validate_axis(times)?;
    if times.len() != values.len() {
        return Err("waveform times and values have different lengths");
    }
    if !level.is_finite() || values.iter().any(|v| !v.is_finite()) {
        return Err("non-finite crossing threshold or waveform sample");
    }
    let mut occurrence = 0;
    Ok(times
        .windows(2)
        .zip(values.windows(2))
        .filter_map(move |(t, v)| {
            let direction = arrival(v[0], v[1], level)?;
            if wanted.is_some_and(|d| d != direction) {
                return None;
            }
            let (t_cross, _) = linear_hit(t[0], t[1], v[0], v[1], level);
            select_occurrence(&mut occurrence, None);
            Some(Crossing {
                t_cross,
                direction,
                occurrence,
            })
        }))
}

#[cfg(test)]
mod tests {
    use super::{crossings, select_occurrence, Direction::*};

    #[test]
    fn slope_and_occurrence_follow_the_filtered_arrivals() {
        let t = [0., 1., 4., 7., 8.];
        let y = [-1., 3., -1., 1., -1.];
        let hits = |wanted| {
            crossings(&t, &y, 0., wanted)
                .unwrap()
                .map(|c| (c.t_cross, c.direction, c.occurrence))
                .collect::<Vec<_>>()
        };
        assert_eq!(
            hits(None),
            [
                (0.25, Rise, 1),
                (3.25, Fall, 2),
                (5.5, Rise, 3),
                (7.5, Fall, 4)
            ]
        );
        assert_eq!(hits(Some(Rise)), [(0.25, Rise, 1), (5.5, Rise, 2)]);
        assert_eq!(hits(Some(Fall)), [(3.25, Fall, 1), (7.5, Fall, 2)]);
        let mut count = 0;
        assert!(!select_occurrence(&mut count, Some(2)));
        assert!(select_occurrence(&mut count, Some(2)));
        assert!(select_occurrence(&mut count, None));
    }

    #[test]
    fn knot_touch_and_plateau_belong_to_the_incoming_segment() {
        let t = [-1., -0., 1., 2., 3., 4., 5., 6.];
        let y = [-1., 0., -1., 0., -0., 1., 0., 0.];
        let edges: Vec<_> = crossings(&t, &y, 0., None).unwrap().collect();
        assert_eq!(edges[0].t_cross.to_bits(), (-0.0_f64).to_bits());
        assert_eq!(
            edges
                .iter()
                .map(|e| (e.t_cross, e.direction))
                .collect::<Vec<_>>(),
            [(0., Rise), (2., Rise), (5., Fall)]
        );
        for y in [[0., 0., 0.], [0., 0., -1.], [1., 1., 1.]] {
            assert_eq!(crossings(&t[..3], &y, 0., None).unwrap().next(), None);
        }
    }

    #[test]
    fn reject_ambiguous_time_and_nonfinite_series_before_the_first_hit() {
        let t = [0., 1., 2.];
        let y = [-1., 1., 0.];
        for bad in [1., -1., f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(crossings(&[0., 1., bad], &y, 0., None).is_err());
            if !bad.is_finite() {
                assert!(crossings(&t, &[-1., 1., bad], 0., None).is_err());
                assert!(crossings(&t, &y, bad, None).is_err());
            }
        }
        assert!(crossings(&t, &y[..2], 0., None).is_err());
        assert!(crossings(&t[..1], &y[..1], 0., None).is_err());
    }

    #[test]
    fn crossing_bits_are_identical_with_one_and_four_threads() {
        let t = [-1e300, 0., 1e-30, 1., 2., 3.];
        let y = [-1., 1., 0., 0., -f64::MAX, f64::MAX];
        let scan = || {
            crossings(&t, &y, 0., None)
                .unwrap()
                .map(|c| (c.t_cross.to_bits(), c.direction, c.occurrence))
                .collect::<Vec<_>>()
        };
        let serial = scan();
        assert_eq!(serial.len(), 3);
        assert_eq!(serial[2].0, 2.5_f64.to_bits());
        std::thread::scope(|scope| {
            let workers = [(); 4].map(|()| scope.spawn(scan));
            for worker in workers {
                assert_eq!(worker.join().unwrap(), serial);
            }
        });
    }
}
