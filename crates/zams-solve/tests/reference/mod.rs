//! Independent solution of the linear CDAC during a fixed trial code.
//! Eliminate the floating top plate by charge conservation. The ten bottom
//! voltages and the regulator then obey v' = -C^-1 G (v - v_eq).
const N: usize = 11;
type Matrix = [[f64; N]; N];
fn product(a: &Matrix, b: &Matrix) -> Matrix {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..N).map(|k| a[i][k] * b[k][j]).sum()))
}
fn exponential(mut a: Matrix) -> Matrix {
    let norm = a
        .iter()
        .map(|r| r.iter().map(|v| v.abs()).sum::<f64>())
        .fold(0., f64::max);
    let scales = (norm / 0.25).log2().ceil().max(0.) as i32;
    for v in a.iter_mut().flatten() {
        *v *= 2f64.powi(-scales)
    }
    let mut sum: Matrix = std::array::from_fn(|i| std::array::from_fn(|j| f64::from(i == j)));
    let mut term = sum;
    for k in 1..=18 {
        term = product(&term, &a);
        for i in 0..N {
            for j in 0..N {
                term[i][j] /= f64::from(k);
                sum[i][j] += term[i][j]
            }
        }
    }
    for _ in 0..scales {
        sum = product(&sum, &sum)
    }
    sum
}
pub fn advance(old: [f64; N], code: i32, h: f64, unit: f64, ldo_c: f64, ldo_r: f64) -> [f64; N] {
    let mut g = [[0.; N]; N];
    let mut cinv = [[0.; N]; N];
    let mut eq = [0.; N];
    // Eliminate the algebraic feed voltage from its KCL, retaining both
    // transmission-gate conductances for every code and the 1 ohm feed.
    let feed_g = 1.;
    let up: [f64; 10] = std::array::from_fn(|i| {
        if code & (1 << i) != 0 {
            1. / 50.
        } else {
            1e-14
        }
    });
    let down: [f64; 10] = std::array::from_fn(|i| {
        if code & (1 << i) == 0 {
            1. / 50.
        } else {
            1e-14
        }
    });
    let feed_diag = feed_g + up.iter().sum::<f64>();
    let leakage: f64 = (0..10).map(|i| up[i] * down[i] / (up[i] + down[i])).sum();
    let feed_eq = 1. / (1. + leakage * (ldo_r + 1. / feed_g));
    eq[10] = 1. - ldo_r * leakage * feed_eq;
    g[10][10] = 1. / ldo_r + feed_g - feed_g * feed_g / feed_diag;
    cinv[10][10] = 1. / ldo_c;
    for i in 0..10 {
        eq[i] = feed_eq * up[i] / (up[i] + down[i]);
        for j in 0..10 {
            g[i][j] = -up[i] * up[j] / feed_diag;
        }
        g[i][i] += up[i] + down[i];
        g[i][10] = -feed_g * up[i] / feed_diag;
        g[10][i] = g[i][10];
        // Sherman-Morrison on diag(Ci) - Ci Cj / C_total.
        cinv[i][..10].fill(1. / unit);
        cinv[i][i] += 1. / (unit * f64::from(1 << i));
    }
    let mut rate = product(&cinv, &g);
    for v in rate.iter_mut().flatten() {
        *v *= -h
    }
    let decay = exponential(rate);
    std::array::from_fn(|i| eq[i] + (0..N).map(|j| decay[i][j] * (old[j] - eq[j])).sum::<f64>())
}
pub fn dac_lsb(x: &[f64; N]) -> f64 {
    (0..10).map(|i| f64::from(1 << i) * x[i]).sum()
}
