//! Cached Woodbury solves for a frozen sparse stamp and additive row updates.
//! On any fallback the caller must factor the live matrix.

use crate::linear::{compensated_row, Matrix};
use std::collections::BTreeMap;
use WoodburyFallback::*;

pub const MAX_RANK: usize = 32;

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum WoodburyFallback {
    RankExceeded,
    IllConditioned,
    ResidualExceeded,
    NonFinite,
}

#[derive(Clone, Copy, Debug)]
pub struct WoodburyConfig {
    pub r_max: usize,
    /// Smallest absolute pivot must exceed this fraction of max(1, |Cᵢⱼ|, |pivots|).
    pub cond_tol: f64,
    /// Maximum certified ‖b − (A₀ + ΔA)x‖∞ / (1 + ‖b‖∞).
    pub residual_tol: f64,
    pub refine: bool,
}

impl Default for WoodburyConfig {
    fn default() -> Self {
        Self {
            r_max: MAX_RANK,
            cond_tol: 1e-12,
            residual_tol: 1e-12,
            refine: true,
        }
    }
}

// Pivot Vᵀ with C so the projected RHS already has the LU row permutation.
struct Row {
    index: usize,
    v: Vec<(usize, f64)>,
    lu: [f64; MAX_RANK],
}

pub struct Woodbury<'a, F> {
    base: &'a Matrix,
    solve_base: F,
    config: WoodburyConfig,
    rows: Vec<Row>,
    z: Vec<Vec<f64>>,
    x: Vec<f64>,
    residual: Vec<f64>,
    correction: Vec<f64>,
}

fn inf_norm(x: &[f64]) -> Result<f64, WoodburyFallback> {
    // Unsigned magnitudes order all NaNs above infinity.
    let m = f64::from_bits(x.iter().map(|v| v.abs().to_bits()).max().unwrap_or(0));
    m.is_finite().then_some(m).ok_or(NonFinite)
}

impl<'a, F: FnMut(&[f64], &mut [f64]) -> crate::Result<()>> Woodbury<'a, F> {
    /// Each distinct nonzero triplet row contributes one unit column of U.
    /// The callback must solve with the same base factor for the cache lifetime.
    pub fn factor(
        base: &'a Matrix,
        delta: &[(usize, usize, f64)],
        config: WoodburyConfig,
        mut solve_base: F,
    ) -> Result<Self, WoodburyFallback> {
        let n = base.dim();
        let mut changes = BTreeMap::<_, Vec<_>>::new();
        for &(i, j, a) in delta {
            if i >= n || j >= n || !a.is_finite() {
                return Err(NonFinite);
            }
            if a != 0. {
                changes.entry(i).or_default().push((j, a));
                if changes.len() > config.r_max.min(MAX_RANK) {
                    return Err(RankExceeded);
                }
            }
        }
        if !(0.0..1.).contains(&config.cond_tol)
            || !(0.0..=f64::MAX).contains(&config.residual_tol)
            || (0..n).any(|i| base.row(i).iter().any(|&(j, a)| j >= n || !a.is_finite()))
        {
            return Err(NonFinite);
        }
        let r = changes.len();
        let mut rows = Vec::with_capacity(r);
        let mut z = Vec::with_capacity(r);
        let mut residual = vec![0.; n];
        for (index, v) in changes {
            let mut col = vec![0.; n];
            residual[index] = 1.;
            solve_base(&residual, &mut col).map_err(|_| IllConditioned)?;
            residual[index] = 0.;
            inf_norm(&col)?;
            z.push(col);
            rows.push(Row {
                index,
                v,
                lu: [0.; MAX_RANK],
            });
        }
        // C = I + Vᵀ Z. Include the identity in the compensated sum and
        // guard tiny pivots even for a scalar cancellation against one.
        let mut largest = 1_f64;
        for (i, row) in rows.iter_mut().enumerate() {
            for (j, col) in z.iter().enumerate() {
                row.lu[j] = -compensated_row(row.v.iter().copied(), col, -f64::from(i == j)).0;
            }
            largest = largest.max(inf_norm(&row.lu[..r])?);
        }
        let mut smallest = f64::INFINITY;
        for k in 0..r {
            let p = (k..r)
                .max_by_key(|&i| rows[i].lu[k].abs().to_bits())
                .unwrap_or(k);
            rows.swap(k, p);
            let pivot = rows[k].lu;
            smallest = smallest.min(pivot[k].abs());
            largest = largest.max(pivot[k].abs());
            if smallest / largest <= config.cond_tol {
                return Err(IllConditioned);
            }
            for row in &mut rows[k + 1..] {
                row.lu[k] /= pivot[k];
                for j in k + 1..r {
                    row.lu[j] -= row.lu[k] * pivot[j];
                }
                inf_norm(&row.lu[k..r])?;
            }
        }
        Ok(Self {
            base,
            solve_base,
            config,
            rows,
            z,
            residual,
            x: vec![0.; n],
            correction: Vec::new(),
        })
    }

    /// Publish only a certified solution. Rank zero uses one direct solve.
    pub fn solve(&mut self, b: &[f64]) -> Result<&[f64], WoodburyFallback> {
        if b.len() != self.base.dim() {
            return Err(ResidualExceeded);
        }
        let scale = inf_norm(b)? + 1.;
        let mut apply = |rhs: &[f64], x: &mut [f64]| {
            (self.solve_base)(rhs, x).map_err(|_| IllConditioned)?;
            if !self.rows.is_empty() {
                correct(&self.rows, &self.z, x);
            }
            inf_norm(x)
        };
        apply(b, &mut self.x)?;
        let mut refine = self.config.refine && !self.rows.is_empty();
        loop {
            let r = &mut self.residual;
            self.base.compensated_residual(&self.x, b, r);
            for row in &self.rows {
                let i = row.index;
                let entries = self.base.row(i).iter().chain(&row.v);
                r[i] = compensated_row(entries.copied(), &self.x, b[i]).0;
            }
            if inf_norm(r)? / scale <= self.config.residual_tol {
                return Ok(&self.x);
            }
            if !refine {
                return Err(ResidualExceeded);
            }
            refine = false;
            self.correction.resize(b.len(), 0.);
            apply(r, &mut self.correction)?;
            for (x, dx) in self.x.iter_mut().zip(&self.correction) {
                *x += dx;
            }
            inf_norm(&self.x)?;
        }
    }
}

// x ← x - Z C⁻¹ Vᵀ x, with x initially the base solution.
fn correct(rows: &[Row], z: &[Vec<f64>], x: &mut [f64]) {
    let mut w = [0.; MAX_RANK];
    for (i, row) in rows.iter().enumerate() {
        let mut y = -compensated_row(row.v.iter().copied(), x, 0.).0;
        for (a, v) in row.lu.iter().zip(&w[..i]) {
            y -= a * v;
        }
        w[i] = y;
    }
    for (i, row) in rows.iter().enumerate().rev() {
        w[i] /= row.lu[i];
        for j in 0..i {
            w[j] -= rows[j].lu[i] * w[i];
        }
    }
    for (col, weight) in z.iter().zip(w) {
        for (v, a) in x.iter_mut().zip(col) {
            *v -= weight * a;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::{Backend, LinearLu};

    fn circuit(workers: usize) -> crate::Result<Vec<u64>> {
        let mut base = Matrix::new(256);
        for i in 0..256 {
            base.add(i, i, 4.);
            base.add(i, (i + 1) % 256, -1.);
            base.add(i, (i + 255) % 256, -0.5);
            base.add(i, (i + 17) % 256, 0.125);
        }
        let mut lu = LinearLu::factor(&base, &Backend::Sparse, workers)?;
        let mut bits = Vec::new();
        for rank in [0, 1, 4, 16, 32] {
            let mut live = base.clone();
            let mut delta = Vec::new();
            for i in (0..rank).rev() {
                for (j, v) in [(i, 0.25), (i + 1, -0.125)] {
                    delta.push((i, j, v));
                    live.add(i, j, v);
                }
            }
            let mut full = LinearLu::factor(&live, &Backend::Sparse, 1)?;
            let mut calls = 0;
            let mut cache = Woodbury::factor(&base, &delta, Default::default(), |b, x| {
                calls += 1;
                x.copy_from_slice(&lu.solve(b)?);
                Ok(())
            })
            .unwrap();
            for k in [3, 17] {
                let b = std::array::from_fn::<_, 256, _>(|i| (i * k % 41) as f64 - 20.);
                let x = cache.solve(&b).unwrap();
                let reference = full.solve(&b)?;
                assert!(x.iter().zip(reference).all(|(a, b)| (a - b).abs() < 1e-13));
                let mut r = [0.; 256];
                live.compensated_residual(x, &b, &mut r);
                assert!(inf_norm(&r).unwrap() / (inf_norm(&b).unwrap() + 1.) < 1e-13);
                bits.extend(x.iter().map(|a| a.to_bits()));
            }
            assert_eq!(calls, rank + 2);
        }
        Ok(bits)
    }

    #[test]
    fn cached_updates_match_refactor_and_worker_bits() -> crate::Result<()> {
        let serial = circuit(1)?;
        for workers in [4, 8] {
            std::thread::scope(|s| {
                for _ in 0..workers {
                    s.spawn(|| assert_eq!(serial, circuit(workers).unwrap()));
                }
            });
        }
        Ok(())
    }

    fn identity(b: &[f64], x: &mut [f64]) -> crate::Result<()> {
        x.copy_from_slice(b);
        Ok(())
    }

    #[test]
    fn pivoting_and_fallbacks() {
        let mut a = Matrix::new(33);
        let diagonal: Vec<_> = (0..33).map(|i| (i, i, 1.)).collect();
        for &(i, j, v) in &diagonal {
            a.add(i, j, v);
        }
        let factor = |d: &[_]| Woodbury::factor(&a, d, Default::default(), identity);
        assert_eq!(factor(&diagonal).err(), Some(RankExceeded));
        for v in [-1., -1. + f64::EPSILON] {
            assert_eq!(factor(&[(0, 0, v)]).err(), Some(IllConditioned));
            let coupled = [(0, 1, 1.), (1, 0, -v)];
            assert_eq!(factor(&coupled).err(), Some(IllConditioned));
        }
        let mut swap = factor(&[(0, 0, -1.), (0, 1, 1.), (1, 0, 1.)]).unwrap();
        assert_eq!(&swap.solve(&[1.; 33]).unwrap()[..2], &[0., 1.]);
        for v in [f64::NAN, f64::INFINITY] {
            assert_eq!(factor(&[(0, 1, v)]).err(), Some(NonFinite));
            assert_eq!(swap.solve(&[v; 33]), Err(NonFinite));
        }
        let mut overflow = factor(&[(0, 0, f64::MAX)]).unwrap();
        assert_eq!(overflow.solve(&[2.; 33]), Err(NonFinite));
    }

    #[test]
    fn one_correction_must_be_recertified() {
        let mut a = Matrix::new(1);
        a.add(0, 0, 1.);
        let solve = |v, refine| {
            let config = WoodburyConfig {
                refine,
                ..Default::default()
            };
            let mut cache = Woodbury::factor(&a, &[(0, 0, v)], config, identity).unwrap();
            cache.solve(&[1.]).map(|x| x[0])
        };
        // Cancellation in 1 - v/(1+v) loses the low bits, then the entire answer.
        let v = 2_f64.powi(30);
        assert_eq!(solve(v, false), Err(ResidualExceeded));
        assert_eq!(solve(v, true), Ok(1. / (1. + v)));
        assert_eq!(solve(1e16, true), Err(ResidualExceeded));
    }
}
