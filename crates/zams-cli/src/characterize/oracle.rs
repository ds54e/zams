//! All probe distances are signed integer femtoseconds. Smaller distances
//! move from the safe region towards the failure region for setup AND hold.
pub fn boundary<E>(
    safe: i64,
    stride: i64,
    mut pass: impl FnMut(i64) -> Result<bool, E>,
) -> Result<Option<i64>, E> {
    if !pass(safe)? {
        return Ok(None);
    }
    let mut good = safe;
    while good > -safe {
        let mut bad = (good - stride).max(-safe);
        if pass(bad)? {
            good = bad;
            continue;
        }
        while good - bad > 1 {
            let mid = bad + (good - bad) / 2;
            if pass(mid)? {
                good = mid
            } else {
                bad = mid
            }
        }
        return Ok(Some(good));
    }
    Ok(None)
}

pub fn segment_crossing(
    (t, a): (f64, f64),
    (u, b): (f64, f64),
    level: f64,
    rise: bool,
) -> Option<f64> {
    (if rise {
        a < level && b >= level
    } else {
        a > level && b <= level
    })
    .then(|| t + (u - t) * (level - a) / (b - a))
}

pub fn crossing(w: &[(f64, f64)], level: f64, rise: bool) -> Option<f64> {
    w.windows(2)
        .rev()
        .find_map(|p| segment_crossing(p[0], p[1], level, rise))
}

// A valid capture must start at the opposite rail, finish at a decided
// rail and cross the decision threshold exactly once.
pub fn capture(w: &[(f64, f64)], v: f64, rise: bool, clock: f64, reference: f64) -> bool {
    let high = |x: f64| if rise { x / v } else { 1. - x / v };
    high(w[0].1) < 0.1
        && high(w.last().unwrap().1) > 0.9
        && crossing(w, v * 0.5, !rise).is_none()
        && crossing(w, v * 0.5, rise)
            .is_some_and(|t| t - clock <= reference + 0.1 * reference.abs())
}
