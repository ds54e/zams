//! Box-constrained linear maximin step for measured margins.
use super::{finite, prediction, ranked, CenterSurface, Failure};

// Dictionary simplex. RHS is nonnegative at the origin, so the slacks
// provide a feasible basis without a phase I solve. Use Bland's rule for
// degenerate intersections (e.g. repeated corners or a parameter at a rail).
fn maximize(mut rows: Vec<Vec<f64>>, n: usize) -> Result<Vec<f64>, Failure> {
    let m = rows.len();
    let mut basic: Vec<_> = (n..n + m).collect();
    let mut free: Vec<_> = (0..n).collect();
    let mut cost = vec![0.; n + 1];
    cost[n - 1] = 1.;
    rows.push(cost);
    const EPS: f64 = 1e-12;
    for _ in 0..4096 {
        let Some(col) = (0..n)
            .filter(|&j| rows[m][j] > EPS)
            .min_by_key(|&j| free[j])
        else {
            let mut x = vec![0.; n];
            for (row, &i) in rows.iter().zip(&basic) {
                if i < n {
                    x[i] = row[n];
                }
            }
            return Ok(x);
        };
        let ratio = |i: usize| rows[i][n].max(0.) / rows[i][col];
        let pivot = (0..m)
            .filter(|&i| rows[i][col] > EPS)
            .min_by(|&i, &j| ratio(i).total_cmp(&ratio(j)).then(basic[i].cmp(&basic[j])))
            .ok_or(Failure::SolverFailures)?;
        let mut row = rows[pivot].clone();
        let denom = row[col];
        row[col] = 1.;
        for v in &mut row {
            *v = finite(*v / denom)?;
        }
        for (i, other) in rows.iter_mut().enumerate() {
            if i != pivot && other[col] != 0. {
                let factor = other[col];
                other[col] = 0.;
                for (v, p) in other.iter_mut().zip(&row) {
                    *v = finite(*v - factor * p)?;
                }
            }
        }
        rows[pivot] = row;
        std::mem::swap(&mut free[col], &mut basic[pivot]);
    }
    Err(Failure::SolverFailures)
}

// Measured gradients and displacements use fractions of the physical span.
pub(super) fn propose(
    surfaces: &[CenterSurface],
    design: &[f64],
    bounds: &[(f64, f64)],
    radius: f64,
    protect_margins: bool,
) -> Result<(Vec<f64>, f64), Failure> {
    let a = ranked(surfaces, design.len())?;
    step(&a, design, bounds, radius, protect_margins, |lo, hi| {
        hi - lo
    })
}

// Frozen gradients and radii use design units, even for an axis pinned by
// equal bounds. A weighted gradient can descend on a tied surface at every
// radius, so optimize the lower envelope of all the planes.
pub(super) fn surrogate(
    surfaces: &[CenterSurface],
    design: &[f64],
    bounds: &[(f64, f64)],
    radius: f64,
) -> Result<(Vec<f64>, f64), Failure> {
    let a = ranked(surfaces, design.len())?;
    if a.iter().flat_map(|s| &s.gradient).all(|&g| g == 0.) {
        return Err(Failure::NoGradient);
    }
    step(&a, design, bounds, radius, false, |_, _| 1.)
}

// Split each displacement into two nonnegative variables and maximize
// t subject to t <= (margin_i - worst) + g_i . (positive - negative).
// Keep *all* limits here. A distant, steep surface can become the bottleneck.
fn step(
    a: &[&CenterSurface],
    design: &[f64],
    bounds: &[(f64, f64)],
    radius: f64,
    protect_margins: bool,
    unit: impl Fn(f64, f64) -> f64,
) -> Result<(Vec<f64>, f64), Failure> {
    let scale = a[0].gradient.iter().map(|g| g.abs()).fold(0., f64::max);
    if scale == 0. {
        return Ok((design.to_vec(), 0.));
    }
    let n = 2 * design.len() + 1;
    let mut rows = Vec::with_capacity(n + a.len());
    for (i, (&x, &(lo, hi))) in design.iter().zip(bounds).enumerate() {
        let span = unit(lo, hi);
        for (side, slack) in [hi - x, x - lo].into_iter().enumerate() {
            let mut row = vec![0.; n + 1];
            row[2 * i + side] = 1.;
            row[n] = (slack / span).min(radius);
            rows.push(row);
        }
    }
    for s in a {
        let mut row = Vec::with_capacity(n + 1);
        for &g in &s.gradient {
            let g = finite(g / scale)?;
            row.extend([-g, g]);
        }
        if protect_margins && a[0].beta < 0. && s.beta > a[0].beta {
            // On a retry, forbid increasing any existing violation and
            // spend at most half of each satisfied limit's slack. A step
            // aimed exactly at zero can cross it under nonlinear replay.
            let mut guard = row.clone();
            guard.extend([0., finite(0.5 * s.beta.max(0.) / scale)?]);
            rows.push(guard);
        }
        row.extend([1., finite((s.beta - a[0].beta) / scale)?]);
        rows.push(row);
    }
    let solution = maximize(rows, n)?;
    let mut trial = Vec::with_capacity(design.len());
    let mut delta = Vec::with_capacity(design.len());
    for (i, (&x, &(lo, hi))) in design.iter().zip(bounds).enumerate() {
        let step = (solution[2 * i] - solution[2 * i + 1]).clamp(-radius, radius);
        let span = unit(lo, hi);
        let y = if step >= (hi - x) / span {
            hi
        } else if step <= (lo - x) / span {
            lo
        } else {
            step.mul_add(span, x).clamp(lo, hi)
        };
        trial.push(y);
        delta.push((y - x) / span);
    }
    let predicted = prediction(a, &vec![0.; design.len()], &delta)?;
    Ok((trial, predicted))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn row(beta: f64, gradient: &[f64]) -> CenterSurface {
        CenterSurface {
            beta,
            gradient: gradient.to_vec(),
            ..Default::default()
        }
    }

    #[test]
    fn surrogate_follows_the_ridge_in_nanometres() {
        let rows = [row(-1., &[10e9, 1e9]), row(-1., &[-9e9, 1e9])];
        let (x, gain) = surrogate(&rows, &[0.; 2], &[(-3e-9, 3e-9); 2], 0.5e-9).unwrap();
        assert!(x[0].abs() < 1e-23);
        assert!((x[1] - 0.5e-9).abs() < 1e-23);
        assert!((gain - 0.5).abs() < 1e-14);
    }

    #[test]
    fn flat_limiting_surface_caps_the_surrogate_gain() {
        let flat = row(-1., &[0.]);
        let step = |other| surrogate(&[flat.clone(), other], &[0.], &[(-1., 1.)], 0.5);
        assert_eq!(step(row(0., &[1.])), Ok((vec![0.], 0.)));
        assert_eq!(step(row(0., &[0.])), Err(Failure::NoGradient));
    }

    #[test]
    fn steep_ninth_limit_constrains_the_worst_case() {
        let mut rows = vec![row(0., &[1.]); 8];
        rows.push(row(1., &[-9.]));
        let expected = propose(&rows, &[0.], &[(0., 1.)], 0.8, false).unwrap();
        assert_eq!(expected.0, [0.1]);
        assert!((expected.1 - 0.1).abs() < 1e-14);
        rows.reverse();
        assert_eq!(
            expected,
            propose(&rows, &[0.], &[(0., 1.)], 0.8, false).unwrap()
        );
    }

    #[test]
    fn retry_redirects_the_step_to_preserve_slack() {
        let rows = [row(-1., &[1., 1.]), row(0.1, &[-1., 0.])];
        let (x, predicted) = propose(&rows, &[0.; 2], &[(0., 1.); 2], 0.25, true).unwrap();
        assert_eq!(x, [0.05, 0.25]);
        assert_eq!(predicted, 0.3);
    }

    #[test]
    fn independent_axes_meet_on_three_tied_planes() {
        // max min(x, y, 1-x-y) = 1/3 at x = y = 1/3.
        let rows = [row(0., &[1., 0.]), row(0., &[0., 1.]), row(1., &[-1., -1.])];
        let (x, predicted) = propose(&rows, &[0.; 2], &[(0., 1.); 2], 1., false).unwrap();
        for v in x.into_iter().chain([predicted]) {
            assert!((v - 1. / 3.).abs() < 1e-14);
        }
    }
}
