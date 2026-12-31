#[cfg(test)]
use crate::Complex64;
pub use zams_lin::linear::complex_ldl::*;
#[cfg(test)]
mod tests {
    use super::*;
    use crate::linear::Backend;
    use crate::sparse_lu::{ComplexGpLu, SparseLuBackend};
    use crate::{parse_netlist, Circuit, Result};

    // Eliminating n0 makes the loads a clique. A chain off the last load
    // contributes exactly one more strict L entry per link.
    fn rc_star(loads: usize, links: usize) -> Result<Circuit> {
        let mut deck = String::from("I1 0 n0000 AC 1\n");
        for i in 1..=loads + links {
            let j = if i <= loads { 0 } else { i - 1 };
            deck += &format!("R{i} n{j:04} n{i:04} 1k\nRg{i} n{i:04} 0 10k\nC{i} n{i:04} 0 1p\n");
        }
        parse_netlist(&deck)
    }

    #[test]
    fn ac_fill_cap_is_inclusive_and_leaves_interior_builds_uncapped() -> Result<()> {
        // 4096 vs 4097, then either side of the eight-times-input budget.
        for (loads, links, admitted) in [
            (90, 1, true),
            (90, 2, false),
            (100, 100, false),
            (100, 120, true),
        ] {
            let view = rc_star(loads, links)?.inspect_operating_point(&Backend::Auto)?;
            let (a, _, _) = view.ac_pencil().unwrap();
            // Check the natural reach separately. AMD avoids the clique, so
            // even a star that exceeded the cap can now use the AC plan.
            let column = |j: usize| a.row_idx[a.col_ptr[j]..a.col_ptr[j + 1]].iter().copied();
            let (_, natural) = ComplexSymPlan::counts(a.n, usize::MAX, column).unwrap();
            assert_eq!(
                natural.iter().sum::<usize>(),
                loads * (loads + 1) / 2 + links
            );
            let cap = a.row_idx.len().saturating_mul(8).max(4096);
            assert_eq!(ComplexSymPlan::counts(a.n, cap, column).is_some(), admitted);
            let full = ComplexSymPlan::build_interior(a.n, &a.col_ptr, &a.row_idx).unwrap();
            assert_eq!(full.factor_nnz(), loads + links);
            assert_eq!(
                view.complex_sym_plan().unwrap().factor_nnz(),
                full.factor_nnz()
            );
            let capped = |limit| {
                ComplexSymPlan::build_with_branches(a.n, &a.col_ptr, &a.row_idx, &[], limit)
            };
            assert!(capped(full.factor_nnz()).is_ok());
            assert!(capped(full.factor_nnz() - 1).is_err());
        }
        Ok(())
    }

    #[test]
    fn ac_sweep_matches_lu_on_stars_and_keeps_the_32_node_cutoff() -> Result<()> {
        let grid: &[f64] = &[0., 1e3, 1e6, 1e9];
        let bits = |z: &Complex64| [z.re.to_bits(), z.im.to_bits()];
        for (loads, links, grid) in [
            (1, 30, grid),
            (1, 31, grid),
            (1, 999, &grid[..3]),
            (1, 999, grid),
            (1000, 0, grid),
            (2000, 0, grid),
        ] {
            let c = rc_star(loads, links)?;
            let view = c.inspect_operating_point(&Backend::Auto)?;
            let (a, g, cap) = view.ac_pencil().unwrap();
            assert_eq!(a.n, loads + links + 1);
            assert_eq!(c.inspect_node_index("n0000"), Some(0));
            assert_eq!(view.complex_sym_plan().unwrap().factor_nnz(), a.n - 1);
            // At 1 GHz the long ladder's tail underflows. A failed residual
            // check sends the whole sweep to LU, including its DC point.
            let fallback = links == 999 && grid.contains(&1e9);
            let sweep =
                |workers| c.map_ac_frequencies(grid, None, workers, &Backend::Auto, |p| p.x);
            let one = sweep(1)?;
            let four = sweep(4)?;
            let mut lu = ComplexGpLu::analyze(a)?;
            for (k, &hz) in grid.iter().enumerate() {
                let single = c.ac_solve_symmetric(hz, None, &Backend::Auto)?;
                assert_eq!(single.is_none(), links == 999 && hz == 1e9);
                // The LU stamp rounds C*f before multiplying by tau.
                let values: Vec<_> = g
                    .iter()
                    .zip(cap)
                    .map(|(&g, &c)| Complex64::new(g, c * hz * std::f64::consts::TAU))
                    .collect();
                lu.factor(&values)?;
                let mut x = vec![Complex64::default(); a.n];
                x[0] = Complex64::new(1., 0.);
                lu.solve(&mut x, &mut vec![Complex64::default(); a.n]);
                let expected = if a.n <= 32 || fallback {
                    x
                } else {
                    let single = single.unwrap();
                    for (&v, &reference) in single.x.iter().zip(&x) {
                        assert!((v - reference).abs() <= 1e-12 * reference.abs());
                    }
                    single.x
                };
                for actual in [&one[k], &four[k]] {
                    assert!(
                        actual.iter().map(bits).eq(expected.iter().map(bits)),
                        "{loads} loads, {links} links, {hz} Hz"
                    );
                }
            }
        }
        Ok(())
    }
}

#[test]
fn permuted_upper_triangle_preserves_duplicate_slots_and_rhs_order() -> crate::Result<()> {
    const N: usize = 64;
    let z = Complex64::new;
    let mut cols = vec![0, 1];
    let mut rows = vec![0];
    let mut values = vec![z(N as f64, 0.)];
    for j in 1..N {
        rows.extend([0, 0, j]);
        values.extend([z(-0.25, 0.), z(-0.75, 0.), z(2., j as f64 / N as f64)]);
        cols.push(rows.len());
    }
    let plan = ComplexSymPlan::build_interior(N, &cols, &rows).unwrap();
    assert_eq!(plan.factor_nnz(), N - 1);
    let run = |workers| -> crate::Result<_> {
        let mut results = vec![Vec::new(); 4];
        super::parallel(&mut results, workers, 1, |k, bits| {
            let x = |j: usize| z(j as f64 / N as f64, k as f64);
            let mut rhs = vec![values[0] * x(0)];
            for j in 1..N {
                rhs[0] -= x(j);
                rhs.push(values[3 * j] * x(j) - x(0));
            }
            let mut ws = ComplexLdlWorkspace::new(&plan);
            plan.factor_into(&values, &mut ws).unwrap();
            plan.apply_into(&ws, &mut rhs).unwrap();
            for (j, v) in rhs.into_iter().enumerate() {
                assert!((v - x(j)).abs() < 1e-13);
                bits.push([v.re.to_bits(), v.im.to_bits()]);
            }
            Ok(())
        })?;
        Ok(results)
    };
    assert_eq!(run(1)?, run(4)?);
    Ok(())
}
