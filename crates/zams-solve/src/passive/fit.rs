use super::{
    linalg::{eigen, Qr},
    Mode, PassiveModel,
};
use crate::{error, Complex64 as C, Result};
use std::f64::consts::TAU;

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
    for k in 0..n * n {
        let mut increments = Vec::new();
        let mut weight = 0.;
        for j in (w.len() / 2).max(1)..w.len() {
            let a = data[(j - 1) * n * n + k];
            let b = data[j * n * n + k];
            let cross = normalized(b) * normalized(a).conj();
            if cross.abs() > 1e-24 {
                let t = -cross.im.atan2(cross.re) / (w[j] - w[j - 1]);
                increments.push(((w[w.len() - 1] / (0.5 * w[j] + 0.5 * w[j - 1])).powi(2), t));
                weight += cross.abs();
            }
        }
        if increments.is_empty() {
            continue;
        }
        let len = increments.len() as f64;
        // For a real rational core the group-delay tail has even inverse
        // powers of frequency. Extrapolate its intercept. Add curvature only
        // when it explains a substantial part of the remaining phase error.
        let mut columns = vec![vec![1.; increments.len()]];
        let slopes: Vec<_> = increments.iter().map(|v| v.1).collect();
        let mut target = slopes.iter().sum::<f64>() / len;
        let mut residual: Vec<_> = slopes.iter().map(|v| v - target).collect();
        let mut cost = residual.iter().map(|v| v * v).sum::<f64>();
        for degree in 1..=3 {
            if increments.len() < 2 * degree + 1 {
                break;
            }
            columns.push(increments.iter().map(|v| v.0.powi(degree as i32)).collect());
            let qr = Qr::new(columns.clone());
            if qr.q.len() != columns.len() {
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
        for _ in 0..1024 {
            let mut grad = vec![0.; n];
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
    tau
}

// Columns represent Re(r), Im(r) of each conjugate residue pair. Each
// frequency contributes two real equations; all coefficients stay real.
fn basis(poles: &[C], w: &[f64]) -> Vec<Vec<f64>> {
    let mut cols = vec![];
    for &p in poles {
        let mut re = Vec::with_capacity(2 * w.len());
        let mut im = Vec::with_capacity(2 * w.len());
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
        fit_core(w.clone(), data, order, d, through, peak, score)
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
    if residual > peak * 1e-12 {
        if let Ok(local) = candidate(vec![0.; n]) {
            if error(&local) < residual {
                return Ok(local);
            }
        }
    }
    delayed
}

fn fit_core(
    mut w: Vec<f64>,
    data: &[C],
    order: usize,
    delays: Vec<f64>,
    through: Option<super::Through>,
    peak: f64,
    score: &dyn Fn(&PassiveModel) -> f64,
) -> Result<PassiveModel> {
    let n = delays.len();
    let mut responses = vec![vec![0.; 2 * w.len()]; n * n];
    for (idx, &z) in data.iter().enumerate() {
        let (f, k) = (idx / (n * n), idx % (n * n));
        let delay = if through.is_some() && k / n == k % n {
            0.
        } else {
            delays[k / n] + delays[k % n]
        };
        let (s, c) = (w[f] * delay).sin_cos();
        let h = z * C::new(c, s);
        responses[k][2 * f] = h.re;
        responses[k][2 * f + 1] = h.im;
    }
    let dc: Vec<_> = responses
        .iter()
        .enumerate()
        .map(|(k, y)| {
            if w[0] == 0. {
                Ok(y[0])
            } else {
                extrapolate_dc(&w, y).ok_or_else(|| {
                    error(format!(
                        "DC sample required: low-frequency extrapolation diverges for S({},{})",
                        k / n + 1,
                        k % n + 1
                    ))
                })
            }
        })
        .collect::<Result<_>>()?;
    let unit = *w.last().unwrap();
    for v in &mut w {
        *v /= unit;
    }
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
    let probes: Vec<_> = responses
        .iter()
        .filter_map(|r| {
            let mut y = r.clone();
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
            Some(y)
        })
        .collect();
    let mut best = poles.clone();
    let mut best_error = f64::INFINITY;
    for iter in 0..10 {
        if order == 0 || probes.is_empty() {
            break;
        }
        let cols = basis(&poles, &w);
        let qr = Qr::new(cols.clone());
        let means: Vec<f64> = cols
            .iter()
            .map(|c| c.iter().step_by(2).sum::<f64>() / w.len() as f64)
            .collect();
        let mut stack = vec![Vec::new(); order + 1];
        let mut err = 0.;
        for y in &probes {
            let mut block = Vec::new();
            for (j, col) in cols.iter().enumerate() {
                let mut product: Vec<_> = col
                    .as_chunks::<2>()
                    .0
                    .iter()
                    .zip(y.as_chunks::<2>().0)
                    .flat_map(|(a, b)| {
                        let x = if j == order { 1. } else { a[0] - means[j] };
                        [x * b[0] - a[1] * b[1], x * b[1] + a[1] * b[0]]
                    })
                    .collect();
                qr.project_out(&mut product);
                if j == order {
                    err += product.iter().map(|v| v * v).sum::<f64>();
                }
                block.push(product);
            }
            Qr::new(block).stack(&mut stack);
        }
        if err < best_error {
            best_error = err;
            best = poles.clone();
        }
        if err < 1e-22 * probes.len() as f64 || iter == 9 {
            break;
        }
        let rhs = stack.pop().unwrap();
        let mut c = Qr::new(stack).solve(&rhs);
        let constant = 1. + means.iter().zip(&c).map(|(a, b)| a * b).sum::<f64>();
        if constant.abs() < 1e-14 {
            break;
        }
        for x in &mut c {
            *x /= -constant;
        }
        poles = relocated(&poles, &c)?;
    }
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
        for (response, &offset) in responses.iter().zip(&dc) {
            let mut y = response.clone();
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
    let sparse = through.is_none() && order > w.len() && best_error > 1e-22 * probes.len() as f64;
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
