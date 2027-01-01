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
    let delta = factor * y;
    let value = *x - delta;
    if !value.is_finite() {
        return None;
    }
    // Test cancellation locally. A small isolated plate or a private
    // model state must survive regardless of other rows' units.
    *x = if value.abs() <= 32. * f64::EPSILON * x.abs().max(delta.abs()) {
        0.
    } else {
        value
    };
    Some(())
}

pub(super) fn finite_poles(g: &Matrix, c: &Matrix, groups: &[Vec<usize>]) -> Option<Vec<Z>> {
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
    // A conserved island contributes one algebraic KCL. Sum it before
    // elimination so a small overlap charge cannot inherit cancellation
    // from a much larger coupling capacitor.
    for group in groups {
        let hub = group[0];
        // Native charge connectivity can include internal states that
        // do not participate in terminal charge conservation.
        if !(0..n).all(|j| {
            let residual: f64 = group.iter().map(|&i| rows[i].c[j]).sum();
            let scale: f64 = group.iter().map(|&i| rows[i].c[j].abs()).sum();
            scale.is_finite() && residual.abs() <= 32. * f64::EPSILON * scale
        }) {
            continue;
        }
        for j in 0..n {
            rows[hub].c[j] = 0.;
            rows[hub].g[j] = group.iter().map(|&i| rows[i].g[j]).sum();
        }
    }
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
                for row in [&mut r.g, &mut r.c] {
                    let factor = row.swap_remove(j) / pivot;
                    if factor != 0. {
                        for (x, &v) in row.iter_mut().zip(&equation) {
                            eliminate(x, factor, v)?;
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
                break;
            }
            rows.swap(k, pivot.0);
            columns.swap(k, pivot.1);
            let j = columns[k];
            let (before, rest) = rows.split_at_mut(k);
            let (r, after) = rest.split_first_mut()?;
            let d = r.c[j];
            for row in before.iter_mut().chain(after) {
                let f = row.c[j] / d;
                if f != 0. {
                    for (x, &v) in row.c.iter_mut().zip(&r.c) {
                        eliminate(x, f, v)?;
                    }
                    row.c[j] = 0.;
                    row.scale += f.abs() * r.scale;
                    if !row.scale.is_finite() {
                        return None;
                    }
                    if row
                        .c
                        .iter()
                        .all(|v| v.abs() <= 32. * f64::EPSILON * row.scale)
                    {
                        row.c.fill(0.);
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
        let poles = finite_poles(&g, &c, &[]).unwrap();
        assert_eq!(poles.len(), 2);
        assert!(poles.iter().any(|s| (s.re + 3.).abs() < 1e-12));
        assert!(poles.iter().any(|s| s.re > 9e23));
    }
}
