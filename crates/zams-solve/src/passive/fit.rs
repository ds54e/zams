use super::{
    linalg::{eigen, Qr},
    Mode, PassiveModel,
};
use crate::{error, Complex64 as C, Result};
use std::f64::consts::TAU;

// Relative scattering precision used when selecting the delay model.
const DELAY_TOL: f64 = 1e-12;

// A uniform lossless line has prompt reflections and repeated round trips.
// Neither a common delay nor a finite rational core represents both exactly.
// Recover its real junction reflection rho from r = S11 and t = S21:
// r = rho/(1+rho²) * (1+r²-t²). Fit this identity across the training
// band so half-wave reflection nulls carry no weight.
fn lossless_line(hz: &[f64], data: &[C]) -> Option<PassiveModel> {
    const LINE_TOL: f64 = 1e-8;
    let pairs = data.as_chunks::<4>().0;
    let one = C::new(1., 0.);
    let (mut cross, mut power) = (0., 0.);
    for &[r, t, _, _] in pairs {
        let x = one + r * r - t * t;
        cross += (r * x.conj()).re;
        power += x.norm2();
    }
    let a = 2. * cross / power;
    // At |a| = 1 the identity also holds for a lumped shunt (t = 1+r)
    // or series element (t = 1-r). Inverting it amplifies rounding into
    // a fictitious flight of order sqrt(1-|a|). Leave both unresolved
    // mismatches and vanishing reflections to the ordinary rational fit.
    if !(LINE_TOL..1. - LINE_TOL).contains(&a.abs()) {
        return None;
    }
    let rho = a / (1. + (1. - a * a).sqrt());
    // At the native impedance t/(1-rho*r) = exp(-j omega td).
    // Unwrap increments before taking the slope across the band.
    let flight = |s: &[C; 4]| s[1] / (one - s[0] * rho);
    let mut previous = flight(&pairs[0]);
    let mut phase = 0.;
    for s in &pairs[1..] {
        let next = flight(s);
        let step = previous * next.conj();
        phase += step.im.atan2(step.re);
        previous = next;
    }
    let td = phase / (TAU * (hz.last()? - hz[0]));
    if !(td > 0. && (2. * td).is_finite()) {
        return None;
    }
    let line = super::Through {
        td,
        mismatch: rho,
        dc: 1.,
    };
    let model = PassiveModel::realize(
        vec![0.5 * td; 2],
        vec![0., 1., 1., 0.],
        vec![],
        Some(line),
        None,
    )
    .ok()?;
    // Require round-trip agreement on all four entries, including the
    // reverse path. The caller still checks its reserved frequencies.
    hz.iter()
        .flat_map(|&f| model.scattering(f))
        .zip(data)
        .all(|(fit, &sample)| (fit - sample).abs() <= LINE_TOL)
        .then_some(model)
}

fn flight_times(n: usize, w: &[f64], data: &[C], peak: f64) -> Vec<f64> {
    // d(arg S_ij)/dw -> -(tau_i+tau_j) in the high-frequency tail of a
    // proper real rational core. Phase increments must be unambiguous (< pi).
    if peak == 0. {
        return vec![0.; n];
    }
    // Scale before forming products so the phase test and the incidence
    // weights are independent of the absolute scattering amplitude.
    let normalized = |z: C| C::new(z.re / peak, z.im / peak);
    let mut equations = Vec::new();
    let start = (w.len() / 2).max(1);
    let mut full_grid = [None, None, None];
    let (mut x, mut slopes, mut residual) = (Vec::new(), Vec::new(), Vec::new());
    for k in 0..n * n {
        x.clear();
        slopes.clear();
        let mut weight = 0.;
        for j in start..w.len() {
            let a = data[(j - 1) * n * n + k];
            let b = data[j * n * n + k];
            let cross = normalized(b) * normalized(a).conj();
            let magnitude = cross.abs();
            if magnitude > 1e-24 {
                slopes.push(-cross.im.atan2(cross.re) / (w[j] - w[j - 1]));
                x.push((w[w.len() - 1] / (0.5 * w[j] + 0.5 * w[j - 1])).powi(2));
                weight += magnitude;
            }
        }
        if slopes.is_empty() {
            continue;
        }
        let len = slopes.len() as f64;
        // For a real rational core the group-delay tail has even inverse
        // powers of frequency. Extrapolate its intercept. Add curvature only
        // when it explains a substantial part of the remaining phase error.
        let mut target = slopes.iter().sum::<f64>() / len;
        let mut cost = slopes.iter().map(|v| (v - target).powi(2)).sum::<f64>();
        for degree in 1..=3 {
            if x.len() < 2 * degree + 1 {
                break;
            }
            // Only unmasked tails share a Vandermonde matrix. A weak sample
            // can drop a different frequency in each scattering entry.
            let mut local = None;
            let slot = if x.len() == w.len() - start {
                &mut full_grid[degree - 1]
            } else {
                &mut local
            };
            let qr = slot.get_or_insert_with(|| {
                let mut columns = vec![vec![1.; x.len()]];
                for power in 1..=degree {
                    columns.push(x.iter().map(|v| v.powi(power as i32)).collect());
                }
                Qr::new(columns)
            });
            if qr.q.len() != degree + 1 {
                break;
            }
            residual.clone_from(&slopes);
            qr.project_out(&mut residual);
            let next = residual.iter().map(|v| v * v).sum();
            if next >= 0.5 * cost {
                break;
            }
            target = qr.solve(&slopes)[0];
            cost = next;
        }
        equations.push((k / n, k % n, target.max(0.), weight / len));
    }
    // Solve the weighted incidence equations directly: a weak reflection
    // can identify the two individual delays of a much stronger through.
    // A tiny diagonal selects equal delays for an isolated through-only pair.
    let rows = equations.len() + n;
    let mut columns = vec![vec![0.; rows]; n];
    let mut rhs = vec![0.; rows];
    let mut lipschitz = vec![0.; n];
    for (row, &(i, j, t, weight)) in equations.iter().enumerate() {
        let w = weight.sqrt();
        columns[i][row] += w;
        columns[j][row] += w;
        rhs[row] = t * w;
        lipschitz[i] += 2. * weight;
        lipschitz[j] += 2. * weight;
    }
    let mut qr = Qr::new(columns.clone());
    if qr.q.len() < n {
        for (i, col) in columns.iter_mut().enumerate() {
            col[equations.len() + i] = 1e-8 * lipschitz[i].sqrt();
        }
        qr = Qr::new(columns);
    }
    let mut tau = qr.solve(&rhs);
    if tau.iter().any(|v| *v < 0.) {
        // Inconsistent/noisy measurements can put a reference plane outside
        // the network. Minimize the original residual on the nonnegative cone.
        for v in &mut tau {
            *v = v.max(0.);
        }
        let mut grad = vec![0.; n];
        for _ in 0..1024 {
            grad.fill(0.);
            for &(i, j, t, weight) in &equations {
                let r = (tau[i] + tau[j] - t) * weight;
                grad[i] += r;
                grad[j] += r;
            }
            let mut changed = false;
            for (i, v) in tau.iter_mut().enumerate() {
                if lipschitz[i] > 0. {
                    let next = (*v - grad[i] / lipschitz[i]).max(0.);
                    changed |= (next - *v).abs() > 1e-14 * next.abs();
                    *v = next;
                }
            }
            if !changed {
                break;
            }
        }
    }
    // Phase roundoff on a flat response can otherwise set the transient
    // step bound. Drop only inferred delays whose phase shift stays below
    // the fit tolerance across the entire measured band.
    for delay in &mut tau {
        if *delay * w[w.len() - 1] <= DELAY_TOL {
            *delay = 0.;
        }
    }
    tau
}

// Columns represent Re(r), Im(r) of each conjugate residue pair. Each
// frequency contributes two real equations; all coefficients stay real.
fn basis(poles: &[C], w: &[f64]) -> Vec<Vec<f64>> {
    let mut cols = vec![];
    for &p in poles {
        let mut re = Vec::with_capacity(2 * w.len());
        let mut im = Vec::with_capacity(if p.im == 0. { 0 } else { 2 * w.len() });
        for &f in w {
            let s = C::new(0., f);
            let a = C::new(-p.re, 0.) / (s - p);
            let b = if p.im == 0. {
                C::default()
            } else {
                C::new(-p.re, 0.) / (s - p.conj())
            };
            let z = a + b;
            re.extend([z.re, z.im]);
            if p.im != 0. {
                let z = a - b;
                im.extend([-z.im, z.re]);
            }
        }
        cols.push(re);
        if p.im != 0. {
            cols.push(im);
        }
    }
    cols.push((0..2 * w.len()).map(|i| f64::from(i % 2 == 0)).collect());
    cols
}

// Work across four independent columns so the dot products can run in
// parallel without regrouping any sum. Preserve Qr::project_out's row
// order, f64::sum starting value and separate subtraction pass.
fn project_columns(qr: &Qr, columns: &mut [Vec<f64>], rows: &mut Vec<[f64; 4]>) {
    let (groups, rest) = columns.as_chunks_mut::<4>();
    if let Some(first) = groups.first() {
        rows.resize(first[0].len(), [0.; 4]);
    }
    for group in groups {
        let n = rows.len();
        let [a, b, c, d] = group.each_mut().map(|col| &mut col[..n]);
        for i in 0..n {
            rows[i] = [a[i], b[i], c[i], d[i]];
        }
        for v in &qr.q {
            let mut dot = [-0.; 4];
            for (row, &x) in rows.iter().zip(v) {
                for j in 0..4 {
                    dot[j] += x * row[j];
                }
            }
            for (row, &x) in rows.iter_mut().zip(v) {
                for j in 0..4 {
                    row[j] -= dot[j] * x;
                }
            }
        }
        for i in 0..n {
            [a[i], b[i], c[i], d[i]] = rows[i];
        }
    }
    for col in rest {
        qr.project_out(col);
    }
}

fn relocated(poles: &[C], c: &[f64]) -> Result<Vec<C>> {
    // Zeros of sigma = 1 + C(sI-A)^-1 B are eig(A-BC).
    let n = c.len();
    let mut matrix = vec![vec![C::default(); n]; n];
    let mut b = vec![0.; n];
    let mut row = c.to_vec();
    let mut i = 0;
    for &p in poles {
        matrix[i][i].re = p.re;
        b[i] = -p.re;
        if p.im != 0. {
            matrix[i][i + 1].re = -p.im;
            matrix[i + 1][i].re = p.im;
            matrix[i + 1][i + 1].re = p.re;
            row[i] *= 2.;
            row[i + 1] *= -2.;
            i += 1;
        }
        i += 1;
    }
    for (r, b) in matrix.iter_mut().zip(b) {
        for (v, &c) in r.iter_mut().zip(&row) {
            v.re -= b * c;
        }
    }
    let roots = eigen(matrix)?;
    let mut result = vec![];
    for z in roots {
        let re = -z.re.abs().max(1e-12 * (1. + z.im.abs()));
        if z.im.abs() < 1e-8 * (1. + re.abs()) {
            result.push(C::new(re, 0.));
        } else if z.im > 0. {
            result.push(C::new(re, z.im));
        }
    }
    if result
        .iter()
        .map(|p| if p.im == 0. { 1 } else { 2 })
        .sum::<usize>()
        != n
    {
        return Err(error("pole relocation lost a conjugate partner"));
    }
    Ok(result)
}

const DC_TOL: f64 = 0.02; // absolute scattering amplitude

// For a real causal core, Re H(jw) = d + c2 w² + ... and
// Im H(jw) = c1 w + c3 w³ + ... . Work with ratios to keep the
// extrapolation independent of frequency units and bandwidth.
fn extrapolate_dc(w: &[f64], response: &[f64]) -> Option<f64> {
    let intercept = |a: f64, b: f64, ratio: f64| a + (a - b) * (ratio / (1. - ratio));
    let r = w[0] / w[1];
    let dc = intercept(response[0], response[2], r * r);
    let imag = intercept(response[1], response[3], r);
    if w.len() == 2 {
        return ((dc - response[0]).abs() <= DC_TOL && imag.abs() <= DC_TOL).then_some(dc);
    }

    // Compare with the next pair. Eliminating the leading interpolation
    // error gives the quartic even intercept and the intercept of a cubic
    // with zero quadratic term. The latter must approach zero. Require the
    // even intercept to stabilize before using it as the DC constraint.
    let t = w[1] / w[2];
    let next_dc = intercept(response[2], response[4], t * t);
    let next_imag = intercept(response[3], response[5], t);
    let u = w[0] / w[2];
    let refined = intercept(dc, next_dc, u * u);
    let odd_offset = intercept(imag, next_imag, u * t * (1. + r) / (1. + t));
    if (refined - dc).abs() <= DC_TOL && odd_offset.abs() <= DC_TOL {
        Some(refined)
    } else {
        None
    }
}

pub(super) fn fit(
    n: usize,
    hz: &[f64],
    data: &[C],
    order: usize,
    delays: Option<&[f64]>,
    through: Option<super::Through>,
    validation: Option<&dyn Fn(&PassiveModel) -> f64>,
) -> Result<PassiveModel> {
    if !(1..=super::MAX_PORTS).contains(&n)
        || hz.len() < 2
        || order > 2 * hz.len() - 2
        || hz.len().checked_mul(n * n) != Some(data.len())
        || data.iter().any(|z| !z.is_finite())
        || hz
            .iter()
            .any(|v| !v.is_finite() || *v < 0. || !(TAU * v).is_finite())
        || hz.windows(2).any(|v| v[0] >= v[1])
    {
        return Err(error(
            "invalid scattering sample grid, port count or fit order",
        ));
    }
    if hz[0] == 0. {
        for (k, z) in data[..n * n].iter().enumerate() {
            if z.im.abs() > DC_TOL {
                return Err(error(format!(
                    "DC sample for S({},{}) has imaginary part {} exceeding tolerance {DC_TOL} in magnitude",
                    k / n + 1, k % n + 1, z.im
                )));
            }
        }
    }
    if n == 2 && order == 0 && delays.is_none() && through.is_none() && hz.len() >= 4 {
        if let Some(line) = lossless_line(hz, data) {
            return Ok(line);
        }
    }
    let w: Vec<_> = hz.iter().map(|f| f * TAU).collect();
    let peak = data
        .iter()
        .map(|z| z.re.abs().max(z.im.abs()))
        .fold(0., f64::max);
    let training_error = |model: &PassiveModel| {
        let scale = peak.max(f64::MIN_POSITIVE);
        let (mut error, mut signal) = (0., 0.);
        for (fit, sample) in hz.iter().flat_map(|&f| model.scattering(f)).zip(data) {
            error += ((fit - *sample).abs() / scale).powi(2);
            signal += (sample.abs() / scale).powi(2);
        }
        error / signal.max(1e-24)
    };
    let score = validation.unwrap_or(&training_error);
    let candidate = |d: Vec<f64>| {
        if d.len() != n || d.iter().any(|v| !v.is_finite() || *v < 0.) {
            return Err(error("expected a finite nonnegative delay for each port"));
        }
        let balanced =
            n == 4 && through.is_none() && d == [0.; 4] && order > 0 && order.is_multiple_of(4);
        let model = fit_core(&w, data, order, d, through, peak, score);
        if balanced {
            let residual = model.as_ref().map_or(f64::INFINITY, score);
            if residual > 1e-6 {
                if let Some(modal) = fit_balanced(hz, data, order / 4, peak) {
                    if score(&modal) < residual {
                        return Ok(modal);
                    }
                }
            }
        }
        model
    };
    if let Some(d) = delays {
        return candidate(d.to_vec());
    }
    let estimated = flight_times(n, &w, data, peak);
    if estimated.iter().all(|&d| d == 0.) {
        return candidate(estimated);
    }
    // Through phase can suggest a flight time even when both ports have
    // prompt reflections. Advancing those reflections makes the core
    // noncausal. Compare the actual passive realizations on the input grid.
    let error = |model: &PassiveModel| {
        hz.iter()
            .flat_map(|&f| model.scattering(f))
            .zip(data)
            .map(|(fit, &sample)| (fit - sample).abs())
            .fold(0., f64::max)
    };
    let delayed = candidate(estimated);
    let residual = delayed.as_ref().map_or(f64::INFINITY, error);
    if residual > peak * DELAY_TOL {
        if let Ok(local) = candidate(vec![0.; n]) {
            if error(&local) < residual {
                return Ok(local);
            }
        }
    }
    delayed
}

// In an end-symmetric coupled pair the four parity channels can have
// distinct, nearly coincident poles. Fitting a common denominator to weak
// crosstalk and strong through paths can lose those poles. Diagonalize
// with the orthonormal Walsh basis used by modal_bound, then reassemble
// the scalar fits and certify the complete realization in port space.
fn fit_balanced(hz: &[f64], data: &[C], order: usize, peak: f64) -> Option<PassiveModel> {
    let matrices = data.as_chunks::<16>().0;
    let parity = |index: usize| (index / 4) ^ (index % 4);
    if matrices.iter().any(|s| {
        s.iter()
            .enumerate()
            .any(|(i, &z)| (z - s[parity(i)]).abs() > 128. * f64::EPSILON * peak)
    }) {
        return None;
    }
    let mut direct = vec![0.; 16];
    let mut scale = 1_f64;
    let mut modes = Vec::new();
    for k in 0..4 {
        // Outer product of column k with itself. Each entry is +/- 1/4.
        let projector = std::array::from_fn::<_, 16, _>(|i| {
            if (parity(i) & k).count_ones().is_multiple_of(2) {
                0.25
            } else {
                -0.25
            }
        });
        let samples: Vec<_> = matrices
            .iter()
            .map(|s| {
                s.iter()
                    .zip(projector)
                    .fold(C::default(), |sum, (&z, p)| sum + z * p)
            })
            .collect();
        let scalar = PassiveModel::fit(1, hz, &samples, order, Some(&[0.])).ok()?;
        scale = scale.min(scalar.passivity_scale());
        for (d, p) in direct.iter_mut().zip(projector) {
            *d += scalar.direct[0] * p;
        }
        modes.extend(scalar.modes.into_iter().map(|m| Mode {
            pole: m.pole,
            residue: projector.map(|p| m.residue[0] * p).to_vec(),
        }));
    }
    let mut model = PassiveModel::from_modes(vec![0.; 4], direct, modes).ok()?;
    model.scale *= scale;
    Some(model)
}

fn fit_core(
    w: &[f64],
    data: &[C],
    order: usize,
    delays: Vec<f64>,
    through: Option<super::Through>,
    peak: f64,
    score: &dyn Fn(&PassiveModel) -> f64,
) -> Result<PassiveModel> {
    let n = delays.len();
    // A pole-free fit needs only the measured or extrapolated intercept.
    let count = if order > 0 {
        w.len()
    } else if w[0] == 0. {
        1
    } else {
        w.len().min(3)
    };
    let mut responses = vec![vec![0.; 2 * count]; n * n];
    for (k, response) in responses.iter_mut().enumerate() {
        // A matched line exported through a network solve can retain
        // roundoff in Sii. Require the entire measured reflection to be
        // at the numerical floor before treating the path as absent.
        if order == 0
            && k / n == k % n
            && delays.iter().any(|&d| d > 0.)
            && data[k..]
                .iter()
                .step_by(n * n)
                .all(|z| z.abs() <= 64. * f64::EPSILON * peak)
        {
            continue;
        }
        let delay = if through.is_some() && k / n == k % n {
            0.
        } else {
            delays[k / n] + delays[k % n]
        };
        for ((pair, f), &z) in response
            .as_chunks_mut::<2>()
            .0
            .iter_mut()
            .zip(w)
            .zip(data[k..].iter().step_by(n * n))
        {
            let (s, c) = (f * delay).sin_cos();
            let h = z * C::new(c, s);
            if !h.is_finite() {
                return Err(error("non-finite delay-corrected scattering sample"));
            }
            *pair = [h.re, h.im];
        }
    }
    let dc: Vec<_> = responses
        .iter()
        .enumerate()
        .map(|(k, y)| {
            if w[0] == 0. {
                Ok(y[0])
            } else {
                extrapolate_dc(w, y).ok_or_else(|| {
                    error(format!(
                        "DC sample required: low-frequency extrapolation diverges for S({},{})",
                        k / n + 1,
                        k % n + 1
                    ))
                })
            }
        })
        .collect::<Result<_>>()?;
    if order == 0 {
        return PassiveModel::realize(delays, dc.clone(), vec![], through, Some(&dc));
    }
    let unit = *w.last().unwrap();
    let w: Vec<_> = w.iter().map(|f| f / unit).collect();
    let lo = w.iter().copied().find(|&f| f > 0.).unwrap().max(1e-7);
    let mut poles = Vec::new();
    if order % 2 == 1 {
        poles.push(C::new(-lo, 0.));
    }
    let pairs = order / 2;
    for i in 0..pairs {
        // Follow the measurement density on both linear and logarithmic grids.
        let index = ((i as f64 + 0.5) * (w.len() - 1) as f64 / pairs as f64).round() as usize;
        let f = w[index].max(lo);
        poles.push(C::new(-0.1 * f, f));
    }
    // Relaxed VF. Eliminate the free constant with mean Re(sigma)=1.
    // The numerator basis is shared. Projecting it out before the second
    // QR gives the R22 block without storing any per-entry numerator rows.
    let mut y = Vec::new();
    let probes: Vec<_> = responses
        .iter()
        .filter_map(|r| {
            y.clone_from(r);
            for v in y.as_chunks_mut::<2>().0 {
                v[0] -= r[0];
            }
            let scale = y.iter().copied().map(f64::abs).fold(0., f64::max);
            if scale <= peak * 1e-12 {
                return None;
            }
            for v in &mut y {
                *v /= scale;
            }
            Some(std::mem::take(&mut y))
        })
        .collect();
    let mut best = poles.clone();
    let mut best_error = f64::INFINITY;
    let mut block = Vec::new();
    let mut rows = Vec::new();
    let mut stack = Vec::new();
    let tolerance = 1e-22 * probes.len() as f64;
    for iter in 0..10 {
        if probes.is_empty() {
            break;
        }
        let mut cols = basis(&poles, &w);
        let qr = Qr::new(cols.clone());
        let means: Vec<f64> = cols
            .iter_mut()
            .take(order)
            .map(|c| {
                let mean = c.iter().step_by(2).sum::<f64>() / w.len() as f64;
                for x in c.iter_mut().step_by(2) {
                    *x -= mean;
                }
                mean
            })
            .collect();
        let multiply = |col: &[f64], y: &[f64], out: &mut [f64]| {
            let pairs = col.as_chunks::<2>().0.iter().zip(y.as_chunks::<2>().0);
            for ((a, b), z) in pairs.zip(out.as_chunks_mut::<2>().0) {
                *z = [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]];
            }
        };
        stack.resize_with(order + 1, Vec::new);
        for column in &mut stack {
            column.clear();
        }
        block.resize_with(order + 1, || vec![0.; 2 * w.len()]);
        let mut stacked = 0;
        let mut err = 0.;
        for (i, y) in probes.iter().enumerate() {
            // Only the last column contributes to the stopping test. Defer
            // R22 until the running sum rules out convergence, then replay
            // any deferred probes in order. The last iteration needs no R22.
            multiply(&cols[order], y, &mut block[order]);
            qr.project_out(&mut block[order]);
            err += block[order].iter().map(|v| v * v).sum::<f64>();
            if err < tolerance || iter == 9 {
                continue;
            }
            let count = if stacked == i { order } else { order + 1 };
            for probe in &probes[stacked..=i] {
                for (col, out) in cols[..count].iter().zip(&mut block) {
                    multiply(col, probe, out);
                }
                project_columns(&qr, &mut block[..count], &mut rows);
                let reduced = Qr::new(block);
                reduced.stack(&mut stack);
                // Pivot order does not matter here. Each column is overwritten.
                block = reduced.q;
                block.resize_with(order + 1, || vec![0.; 2 * w.len()]);
            }
            stacked = i + 1;
        }
        if err < best_error {
            best_error = err;
            best.clone_from(&poles);
        }
        if err < tolerance || iter == 9 {
            break;
        }
        let rhs = stack.pop().unwrap();
        let denominator = Qr::new(stack);
        let mut c = denominator.solve(&rhs);
        stack = denominator.q;
        stack.push(rhs);
        let constant = 1. + means.iter().zip(&c).map(|(a, b)| a * b).sum::<f64>();
        if constant.abs() < 1e-14 {
            break;
        }
        for x in &mut c {
            *x /= -constant;
        }
        poles = relocated(&poles, &c)?;
    }
    // Release the relocation workspace before the residue and passivity solves.
    drop((y, probes, block, rows, stack));
    // Eliminate the feedthrough using H(0) = D + sum r_j B_j(0).
    // Each free residue now multiplies B_j(w) - B_j(0), so the fit
    // honors the DC constraint even when the measured band is dense.
    let solve = |poles: &[C], regularize: bool| {
        let at_dc = basis(poles, &[0.]);
        let mut cols = basis(poles, &w);
        cols.pop();
        let weight_edge = |values: &mut Vec<f64>| {
            for (z, f) in values.as_chunks_mut::<2>().0.iter_mut().zip(&w) {
                let weight = 1. + f.powi(10);
                z[0] *= weight;
                z[1] *= weight;
            }
            values.resize(2 * w.len() + order, 0.);
        };
        for (i, (col, value)) in cols.iter_mut().zip(&at_dc).enumerate() {
            for z in col.as_chunks_mut::<2>().0 {
                z[0] -= value[0];
            }
            if regularize {
                weight_edge(col);
                col[2 * w.len() + i] = 0.01 * (w.len() as f64).sqrt();
            }
        }
        let qr = Qr::new(cols);
        let mut modes: Vec<_> = poles
            .iter()
            .map(|p| Mode {
                pole: *p * unit,
                residue: Vec::with_capacity(n * n),
            })
            .collect();
        let mut direct = Vec::with_capacity(n * n);
        let mut y = Vec::with_capacity(2 * w.len() + if regularize { order } else { 0 });
        for (response, &offset) in responses.iter().zip(&dc) {
            y.clone_from(response);
            for a in y.as_chunks_mut::<2>().0 {
                a[0] -= offset;
            }
            if regularize {
                weight_edge(&mut y);
            }
            let x = qr.solve(&y);
            let mut i = 0;
            for m in &mut modes {
                let re = x[i];
                i += 1;
                let im = if m.pole.im == 0. {
                    0.
                } else {
                    i += 1;
                    x[i - 1]
                };
                m.residue.push(C::new(re, im));
            }
            direct.push(x.iter().zip(&at_dc).fold(offset, |d, (r, b)| d - r * b[0]));
        }
        PassiveModel::realize(delays.clone(), direct, modes, through, Some(&dc))
    };
    let model = solve(&best, false);
    if through.is_some() && model.is_err() {
        // After flight removal, large cancelling residues can produce
        // excessive out-of-band gain. Retry the same poles with a 1% RMS
        // residue penalty, doubling the weight at the upper band edge to
        // limit roll-off there. DC, passivity and error checks still apply.
        return solve(&best, true);
    }
    // A sparse high-order fit can put a sharp resonance just beyond
    // the band. Broaden only unresolved edge modes, and only if the
    // standard passive realization misses -60 dB relative RMS.
    let sparse = through.is_none() && order > w.len() && best_error > tolerance;
    if !sparse || !best.iter().any(|pole| pole.im > 0.9) {
        return model;
    }
    let residual = model.as_ref().map_or(f64::INFINITY, score);
    if residual <= 1e-6 {
        return model;
    }
    for pole in &mut best {
        if pole.im > 0.9 {
            pole.re *= 1.05;
        }
    }
    if let Ok(relaxed) = solve(&best, false) {
        if score(&relaxed) < residual {
            return Ok(relaxed);
        }
    }
    model
}
