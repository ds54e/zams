//! Finite poles of a small descriptor system. A cutset of inductors
//! constrains winding currents even after all empty charge rows have
//! been removed. In a shifted inverse those constraints form a nilpotent
//! block, whose computed eigenvalues can split to either side of zero.
use crate::{linear::Matrix, passive::eigen, Complex64 as Z};

pub(super) const MAX_ORDER: usize = 128;

struct Row {
    g: Vec<f64>,
    c: Vec<f64>,
    scale: f64,
}

fn eliminate(x: &mut f64, factor: f64, y: f64) -> Option<()> {
    let value = (-factor).mul_add(y, *x);
    if !value.is_finite() {
        return None;
    }
    *x = value;
    Some(())
}

pub(super) fn finite_poles(g: &Matrix, c: &Matrix) -> Option<Vec<Z>> {
    let n = g.dim();
    if n > MAX_ORDER
        || [g, c]
            .iter()
            .any(|m| (0..n).any(|i| m.row(i).iter().any(|(_, v)| !v.is_finite())))
    {
        return None;
    }
    let dense = |m: &Matrix, i| {
        let mut row = vec![0.; n];
        for &(j, v) in m.row(i) {
            row[j] = v;
        }
        row
    };
    let mut rows: Vec<_> = (0..n)
        .map(|i| Row {
            g: dense(g, i),
            c: dense(c, i),
            scale: 0.,
        })
        .collect();
    let storage = rows.iter().filter(|r| r.c.iter().any(|v| *v != 0.)).count();
    loop {
        // A purely algebraic equation determines one variable. Substitute
        // it in both matrices. For a frozen pencil the same relation holds
        // for the derivative, including constraints exposed on later passes.
        while let Some(i) = rows.iter().position(|r| r.c.iter().all(|v| *v == 0.)) {
            let mut equation = rows.swap_remove(i).g;
            let j = (0..equation.len())
                .max_by(|&a, &b| equation[a].abs().total_cmp(&equation[b].abs()))?;
            let pivot = equation.swap_remove(j);
            if pivot == 0. || !pivot.is_finite() {
                return None;
            }
            for r in &mut rows {
                for (charge, row) in [(false, &mut r.g), (true, &mut r.c)] {
                    let entry = row.swap_remove(j);
                    if entry == 0. {
                        continue;
                    }
                    let factor = entry / pivot;
                    if !factor.is_normal() {
                        return None;
                    }
                    for (x, &v) in row.iter_mut().zip(&equation) {
                        let old = *x;
                        eliminate(x, factor, v)?;
                        // Never let an ill-conditioned substitution create
                        // an apparently empty charge row or column.
                        if charge && v != 0. && x.abs() <= 64. * f64::EPSILON * old.abs() {
                            return None;
                        }
                    }
                }
            }
        }
        // Reduce C with complete pivoting. Only row operations are needed,
        // retaining the column permutation for the final ODE coordinates.
        let m = rows.len();
        if m == 0 {
            return None;
        }
        // Track the size of the charge terms mixed into each row.
        // Native state equations and terminal capacitances can differ
        // by fifteen decades. A global pivot threshold loses real modes.
        for row in &mut rows {
            row.scale = row.c.iter().map(|v| v.abs()).fold(0., f64::max);
        }
        // A missing pivot can certify a dependency only when there
        // were no more derivative columns to begin with. Cancellation
        // to an exact floating-point zero is not proof of dependence.
        let derivatives = (0..m)
            .filter(|&j| rows.iter().any(|r| r.c[j] != 0.))
            .count();
        let mut columns: Vec<_> = (0..m).collect();
        for k in 0..m {
            let mut pivot = (k, k, 0.);
            for (i, row) in rows.iter().enumerate().skip(k) {
                for (p, &j) in columns.iter().enumerate().skip(k) {
                    if row.c[j].abs() > pivot.2 {
                        pivot = (i, p, row.c[j].abs());
                    }
                }
            }
            if pivot.2 == 0. {
                if k != derivatives {
                    return None;
                }
                break;
            }
            rows.swap(k, pivot.0);
            columns.swap(k, pivot.1);
            let j = columns[k];
            let (before, rest) = rows.split_at_mut(k);
            let (r, after) = rest.split_first_mut()?;
            let d = r.c[j];
            // A tiny pivot relative to the terms mixed into this equation
            // leaves the rank ambiguous. Refuse the certificate. A tiny
            // independent storage row has its own equally small scale.
            if d.abs() <= 64. * f64::EPSILON * r.scale {
                return None;
            }
            for row in before.iter_mut().chain(after) {
                if row.c[j] != 0. {
                    let f = row.c[j] / d;
                    if !f.is_normal() {
                        return None;
                    }
                    for (x, &v) in row.c.iter_mut().zip(&r.c) {
                        eliminate(x, f, v)?;
                    }
                    row.c[j] = 0.;
                    row.scale += f.abs() * r.scale;
                    if !row.scale.is_finite() {
                        return None;
                    }
                    for (x, &v) in row.g.iter_mut().zip(&r.g) {
                        eliminate(x, f, v)?;
                    }
                }
            }
        }
        if rows.iter().any(|r| r.c.iter().all(|v| *v == 0.)) {
            continue;
        }
        if m >= storage {
            return None;
        }
        let mut a = vec![vec![Z::default(); m]; m];
        for (row, j) in rows.iter().zip(columns) {
            for (x, &v) in a[j].iter_mut().zip(&row.g) {
                *x = Z::new(-v / row.c[j], 0.);
                if !x.is_finite() {
                    return None;
                }
            }
        }
        return eigen(a).ok();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn small_charge_pivot_cannot_hide_fast_growth() {
        // det(G+sC) = (1+s) * (s*2^-48 - 2^-16).
        let mut g = Matrix::new(2);
        let mut c = Matrix::new(2);
        for m in [&mut g, &mut c] {
            m.add(0, 0, 1.);
            m.add(0, 1, -1.);
            m.add(1, 0, -1.);
        }
        c.add(1, 1, 1. + 2_f64.powi(-48));
        g.add(1, 1, 1. - 2_f64.powi(-16));
        if let Some(poles) = finite_poles(&g, &c) {
            assert!(poles.iter().any(|s| s.re > 4e9), "{poles:?}");
        }
    }

    #[test]
    fn cutset_removes_only_the_constrained_winding_combination() {
        // Two equal inductors in series. The middle KCL requires i1=i2.
        // A tiny uncoupled charge with a growing mode must survive too.
        let mut g = Matrix::new(4);
        let mut c = Matrix::new(4);
        for (i, sign) in [(1, 1.), (2, -1.)] {
            g.add(0, i, sign);
            g.add(i, 0, -sign);
            c.add(i, i, 1.);
        }
        g.add(1, 1, 6.);
        g.add(3, 3, -1.);
        c.add(3, 3, 1e-24);
        let poles = finite_poles(&g, &c).unwrap();
        assert_eq!(poles.len(), 2);
        assert!(poles.iter().any(|s| (s.re + 3.).abs() < 1e-12));
        assert!(poles.iter().any(|s| s.re > 9e23));
    }
}
