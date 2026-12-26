//! Two-stage ROS2W for constant mass matrices. The larger L-stable root
//! keeps R(z) = (1 + (1 - 2γ)z)/(1 - γz)² nonnegative for real z <= 0
//! with the exact Jacobian. The second-order terms in W cancel for any
//! bounded ODE linearization held fixed across the two stages.

use crate::adjoint::StageCsc;
use crate::linear::{all_finite, Matrix};
use crate::{error, sparse_lu::HelixLu, OrderingPolicy::AmdDefault, Result};

const GAMMA: f64 = 1. + std::f64::consts::FRAC_1_SQRT_2;

#[derive(Clone, Copy, Debug)]
pub struct Ros2w {
    pub t_end: f64,
    pub atol: f64,
    pub rtol: f64,
    pub h_min: f64,
    pub h_max: f64,
    /// Relative drift limit in [0, 1) per frozen W entry for equal-step
    /// LU reuse. None forces a fresh factor on every trial.
    pub reuse_tol: Option<f64>,
    pub workers: usize,
}

#[derive(Default, Debug, PartialEq, Eq)]
pub struct Stats {
    pub steps_accepted: usize,
    pub steps_rejected: usize,
    pub w_factorizations: usize,
    pub rhs_evals: usize,
}

fn valid(a: &Matrix, n: usize) -> bool {
    a.dim() == n && (0..n).all(|i| a.row(i).iter().all(|&(j, v)| j < n && v.is_finite()))
}

fn reusable(w: &Matrix, j: &Matrix, tolerance: Option<f64>) -> bool {
    let Some(tol) = tolerance else { return false };
    let close = |a: f64, b: f64| (a - b).abs() <= tol * a.abs();
    w.same_pattern(j)
        && (0..w.dim()).all(|i| w.row(i).iter().zip(j.row(i)).all(|(a, b)| close(a.1, b.1)))
}

fn finite(x: &[f64]) -> Result<()> {
    if !all_finite(x) {
        return Err(error("nonfinite ROS2W stage"));
    }
    Ok(())
}

impl Ros2w {
    /// Integrate M x' = f(t,x) from zero to t_end, starting at a consistent
    /// state for index-1 DAEs. Fill every RHS entry. At each trial start,
    /// linearize returns W ≈ df/dx and writes ∂f/∂t into a zeroed slice.
    /// Use accurate constraint derivatives for algebraic rows.
    pub fn integrate(
        self,
        mass: &Matrix,
        initial: &[f64],
        mut rhs: impl FnMut(f64, &[f64], &mut [f64]) -> Result<()>,
        mut linearize: impl FnMut(f64, &[f64], &mut [f64]) -> Result<Matrix>,
    ) -> Result<(Vec<f64>, Stats)> {
        let n = initial.len();
        if [self.t_end, self.atol, self.rtol, self.h_min, self.h_max]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.)
            || self.h_min > self.h_max
            || self.workers == 0
            || self.reuse_tol.is_some_and(|v| !(0.0..1.0).contains(&v))
            || n == 0
            || !valid(mass, n)
        {
            return Err(error("invalid ROS2W controls or mass matrix"));
        }
        finite(initial)?;
        let mut stats = Stats::default();
        let mut cache: Option<(f64, Matrix, HelixLu)> = None;
        let mut stage = StageCsc::new();
        let mut x = initial.to_vec();
        let [mut ft, mut k1, mut k2, mut y, mut work] = std::array::from_fn(|_| vec![0.; n]);
        let (mut t, mut h) = (0., self.h_max);
        while t < self.t_end {
            h = h.min(self.t_end - t);
            let end = (t + h).min(self.t_end);
            if end <= t {
                return Err(error("ROS2W time stagnation"));
            }
            ft.fill(0.);
            let j = linearize(t, &x, &mut ft)?;
            finite(&ft)?;
            if !valid(&j, n) {
                return Err(error("invalid ROS2W Jacobian"));
            }
            let g = GAMMA * h;
            let lu = match &cache {
                Some((step, w, lu)) if *step == h && reusable(w, &j, self.reuse_tol) => lu,
                _ => {
                    let (p, a) = stage.pencil(mass, &j, -g)?;
                    finite(a)?;
                    let lu = HelixLu::factor_with_policy(p, a, self.workers, AmdDefault)?;
                    stats.w_factorizations += 1;
                    &cache.insert((h, j, lu)).2
                }
            };
            // A = M - g W. Shift the second increment by -2 k1 so its
            // coupling is -2 M k1, eliminating the W product even on reuse.
            k1.fill(f64::NAN);
            rhs(t, &x, &mut k1)?;
            for i in 0..n {
                k1[i] = h * (k1[i] + g * ft[i]);
            }
            finite(&k1)?;
            lu.solve(&mut k1, &mut work);
            for i in 0..n {
                y[i] = x[i] + k1[i];
            }
            finite(&y)?;
            k2.fill(f64::NAN);
            rhs(end, &y, &mut k2)?;
            stats.rhs_evals += 2;
            mass.product_into(&k1, &mut work, self.workers)?;
            for i in 0..n {
                k2[i] = h * (k2[i] - g * ft[i]) - 2. * work[i];
            }
            finite(&k2)?;
            lu.solve(&mut k2, &mut work);
            // Embedded first-order solution x + k1. Scale the difference
            // directly, before rounding the second-order solution.
            let mut norm = 0_f64;
            for i in 0..n {
                let delta = 0.5 * (k1[i] + k2[i]);
                y[i] = x[i] + (k1[i] + delta);
                let scale = self.atol + self.rtol * x[i].abs().max(y[i].abs());
                let ratio = delta.abs() / scale;
                finite(&[y[i], scale, ratio])?;
                norm = norm.max(ratio);
            }
            if norm > 1. {
                let reduced = (h * (0.8 / norm.sqrt()).max(0.1)).max(self.h_min);
                if reduced >= h {
                    return Err(error("ROS2W rejection at minimum step"));
                }
                stats.steps_rejected += 1;
                h = reduced;
            } else {
                std::mem::swap(&mut x, &mut y);
                t = end;
                stats.steps_accepted += 1;
                // Keep h (and thus the factors) until doubling is safe.
                if norm < 0.16 {
                    h = (2. * h).min(self.h_max);
                }
            }
        }
        Ok((x, stats))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::detmath::{exp, expm1};

    fn diagonal(n: usize, d: f64) -> Matrix {
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, d);
        }
        a
    }

    fn fixed(h: f64, tol: f64) -> Ros2w {
        Ros2w {
            t_end: 1.,
            h_min: h,
            h_max: h,
            atol: tol,
            rtol: tol,
            reuse_tol: Some(0.),
            workers: 1,
        }
    }

    #[test]
    fn second_order_with_frozen_inexact_w() -> Result<()> {
        // x' = -x². Even the first W differs from J, and it stays at -2.25.
        let mut previous = None;
        for n in [512, 1024, 2048] {
            let mut cfg = fixed(1. / n as f64, 1.);
            cfg.reuse_tol = Some(0.6);
            let (x, s) = cfg.integrate(
                &diagonal(1, 1.),
                &[1.],
                |_, x, f| {
                    f[0] = -x[0] * x[0];
                    Ok(())
                },
                |_, x, _| Ok(diagonal(1, -2.25 * x[0])),
            )?;
            assert_eq!(s.steps_accepted, n);
            assert_eq!(s.w_factorizations, 1);
            let err = (x[0] - 0.5).abs();
            if let Some(coarse) = previous {
                assert!((3.95..4.05).contains(&(coarse / err)));
            }
            previous = Some(err);
        }
        Ok(())
    }

    #[test]
    fn stiff_rc_diode_index_one() -> Result<()> {
        // C v' = drive - v - i, 0 = exp(v) - 1 - i. Choose drive for v = exp(-t).
        const C: f64 = 1e-4;
        let mut m = Matrix::new(2);
        m.add(0, 0, C);
        let mut cfg = fixed(1., 1e-7);
        cfg.h_min = 1e-12;
        cfg.reuse_tol = Some(1e-3);
        let mut calls = 0;
        let (x, s) = cfg.integrate(
            &m,
            &[1., expm1(1.)],
            |t, x, f| {
                calls += 1;
                let q = exp(-t);
                f[0] = (1. - C) * q + expm1(q) - x[0] - x[1];
                f[1] = expm1(x[0]) - x[1];
                Ok(())
            },
            |t, x, ft| {
                let q = exp(-t);
                ft[0] = -(1. - C + exp(q)) * q;
                let mut j = diagonal(2, -1.);
                j.add(0, 1, -1.);
                j.add(1, 0, exp(x[0]));
                Ok(j)
            },
        )?;
        let v = exp(-1.);
        let err = (x[0] - v).abs().max((x[1] - expm1(v)).abs());
        assert!(err < 1e-6, "endpoint error {err:e} with {s:?}");
        assert!((x[1] - expm1(x[0])).abs() < 1e-6);
        assert!(s.steps_rejected > 0 && s.w_factorizations < s.steps_accepted);
        assert_eq!(s.rhs_evals, calls);
        assert_eq!(calls, 2 * (s.steps_accepted + s.steps_rejected));
        Ok(())
    }

    fn linear(cfg: Ros2w, m: &Matrix, j: f64, lambda: f64) -> Result<(Vec<f64>, Stats)> {
        let n = m.dim();
        cfg.integrate(
            m,
            &vec![1.; n],
            |_, x, f| {
                f.iter_mut().zip(x).for_each(|(y, v)| *y = lambda * v);
                Ok(())
            },
            |_, _, _| Ok(diagonal(n, j)),
        )
    }

    #[test]
    fn stiff_decay_without_overshoot() -> Result<()> {
        let mut last = 1.;
        let mut cfg = fixed(1., 1.);
        cfg.reuse_tol = None;
        for t_end in [1., 2., 3., 4.] {
            cfg.t_end = t_end;
            let (x, s) = linear(cfg, &diagonal(1, 1.), -1e6, -1e6)?;
            assert_eq!(s.w_factorizations, t_end as usize);
            assert!((0.0..1e-6 * last).contains(&x[0]));
            last = x[0];
        }
        Ok(())
    }

    #[test]
    fn invalid_inputs_singularity_and_rejection_floor() {
        let c = fixed(1., 1.);
        let m = &diagonal(1, 1.);
        for v in [0., -1., f64::NAN, f64::INFINITY] {
            for cfg in [
                Ros2w { t_end: v, ..c },
                Ros2w { atol: v, ..c },
                Ros2w { rtol: v, ..c },
                Ros2w { h_min: v, ..c },
                Ros2w { h_max: v, ..c },
            ] {
                assert!(linear(cfg, m, -1., -1.).is_err());
            }
        }
        assert!(linear(c, &Matrix::new(1), 0., 0.).is_err());
        assert!(linear(c, &diagonal(1, GAMMA), 1., 1.).is_err());
        assert!(linear(c, &diagonal(1, f64::NAN), -1., -1.).is_err());
        assert!(linear(c, m, f64::NAN, -1.).is_err());
        assert!(linear(c, m, -1., f64::NAN).is_err());
        assert!(linear(fixed(1., 1e-12), m, -1., -1.).is_err());
    }

    #[test]
    fn bit_exact_across_workers() -> Result<()> {
        let n = 65_536;
        let mut m = diagonal(n, 2.);
        for i in 1..n {
            m.add(i, i - 1, -0.5);
        }
        let cfg = fixed(0.25, 1.);
        let run = |workers| linear(Ros2w { workers, ..cfg }, &m, -1., -1.);
        let (x, stats) = run(1)?;
        assert_eq!(stats.w_factorizations, 1);
        for workers in [4, 8] {
            let (y, s) = run(workers)?;
            assert_eq!(s, stats);
            assert!(x.iter().zip(y).all(|(a, b)| a.to_bits() == b.to_bits()));
        }
        Ok(())
    }
}
