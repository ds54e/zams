//! Full-band bounded-real test for one-ports, reciprocal, end-symmetric two-ports and
//! balanced four-ports. The orthogonal even/odd transforms are independent of
//! frequency. In each scalar channel H=P/Q, passivity is polynomial positivity
//! of |Q(jw)|²-|P(jw)|² on w² >= 0. This includes contact with unity at DC,
//! where an upper bound from chord interpolation alone always exceeds one.
use super::PassiveModel;
use crate::Complex64 as C;

fn convolution(a: &[f64], b: &[f64]) -> Vec<f64> {
    let mut result = vec![0.; a.len() + b.len() - 1];
    for (i, &v) in a.iter().enumerate() {
        for (r, &w) in result[i..].iter_mut().zip(b) {
            *r += v * w;
        }
    }
    result
}

fn certified(model: &PassiveModel, mode: usize, unit: f64) -> bool {
    let n = model.ports();
    // The first row is the XOR convolution kernel. Its Walsh transform is
    // the diagonal of the core in the orthonormal parity basis.
    let sign = |j: usize| {
        if (j & mode).count_ones().is_multiple_of(2) {
            1.
        } else {
            -1.
        }
    };
    let mut p = vec![(0..n).map(|j| sign(j) * model.direct[j]).sum::<f64>()];
    let mut q = vec![1.];
    for m in &model.modes {
        let pole = m.pole * (1. / unit);
        let r = (0..n).fold(C::default(), |v, j| v + m.residue[j] * sign(j)) * -pole.re;
        let (den, num) = if pole.im == 0. {
            (vec![-pole.re, 1.], vec![r.re])
        } else {
            (
                vec![pole.norm2(), -2. * pole.re, 1.],
                vec![-2. * (r.re * pole.re + r.im * pole.im), 2. * r.re],
            )
        };
        let add = convolution(&q, &num);
        p = convolution(&p, &den);
        for (v, a) in p.iter_mut().zip(add) {
            *v += a;
        }
        q = convolution(&q, &den);
    }
    let order = q.len() - 1;
    if !q[0].powi(2).is_normal() || p.iter().chain(&q).any(|x| !x.is_finite()) {
        return false;
    }
    // Use the same roundoff allowance as the singular-value test at
    // lossless contacts. Scale Q uniformly to test |P/Q| <= limit.
    for v in &mut q {
        *v *= super::passivity::GAIN_LIMIT;
    }
    let mut coeff = vec![0.; order + 1];
    // Re[(Q-P)(jw) conj((Q+P)(jw))] avoids subtracting squared moduli.
    for (i, (&a, &b)) in q.iter().zip(&p).enumerate() {
        for j in (i % 2..=order).step_by(2) {
            let k = (i + j) / 2;
            let sign = if i.abs_diff(j) % 4 == 0 { 1. } else { -1. };
            coeff[k] += sign * (a - b) * (q[j] + p[j]);
        }
    }
    // x=w²/(1+w²). Multiplying by (1-x)^order yields Bernstein
    // coefficients c[k]/choose(order,k) on the closed unit interval.
    let mut choose = 1.;
    for (k, v) in coeff.iter_mut().enumerate() {
        *v /= choose;
        if !v.is_finite() {
            return false;
        }
        choose *= (order - k) as f64 / (k + 1) as f64;
    }
    positive(&coeff, 0)
}

fn positive(b: &[f64], depth: u32) -> bool {
    if b.iter().all(|v| *v >= 0.) {
        return true;
    }
    if b[0] < 0. || b[b.len() - 1] < 0. || depth == 32 {
        return false;
    }
    // de Casteljau subdivision. Each child lies in the convex hull of
    // its coefficients, including at infinity (the right endpoint).
    let mut row = b.to_vec();
    let mut left = vec![0.; b.len()];
    let mut right = left.clone();
    for (k, first) in left.iter_mut().enumerate() {
        let end = b.len() - 1 - k;
        *first = row[0];
        right[end] = row[end];
        for i in 0..end {
            row[i] = 0.5 * row[i] + 0.5 * row[i + 1];
        }
    }
    positive(&left, depth + 1) && positive(&right, depth + 1)
}

pub(super) fn bounded(model: &PassiveModel, unit: f64) -> bool {
    let n = model.ports();
    if !matches!(n, 1 | 2 | 4) || unit <= 0. || model.pole_count() > 32 {
        return false;
    }
    for i in 1..n {
        for j in 0..n {
            if model.direct[i * n + j] != model.direct[i ^ j]
                || model
                    .modes
                    .iter()
                    .any(|m| m.residue[i * n + j] != m.residue[i ^ j])
            {
                return false;
            }
        }
    }
    (0..n).all(|k| certified(model, k, unit))
}
