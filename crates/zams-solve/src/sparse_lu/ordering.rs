pub use zams_lin::sparse_lu::ordering::*;

#[path = "nested_dissection.rs"]
mod helix_ordering;

#[cfg(test)]
mod tests {
    use super::super::CscPattern;
    use super::*;
    #[test]
    fn passive_grid_order_switches_from_clique_to_quotient_at_1024() {
        for (width, height) in [(13, 5), (15, 7), (32, 16), (33, 31), (32, 32), (64, 32)] {
            let n = width * height;
            let mut graph = vec![Vec::new(); n];
            for j in 0..n {
                for (coordinate, stride) in [(j % width, 1), (j / width, width)] {
                    if coordinate > 0 {
                        graph[j].push(j - stride);
                        graph[j - stride].push(j);
                    }
                }
            }
            // Unit conductances and a unit shunt give a diagonal matching.
            let mut a = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut values = Vec::new();
            for (j, edges) in graph.iter_mut().enumerate() {
                edges.sort_unstable();
                a.row_idx.extend_from_slice(edges);
                values.resize(a.row_idx.len(), -1.);
                a.row_idx.push(j);
                values.push((edges.len() + 1) as f64);
                a.col_ptr.push(values.len());
            }

            let mut reference = AmdScratch {
                graph,
                ..Default::default()
            };
            let mut expected = Vec::new();
            if n < 1024 {
                reference.clique_amd(n, &mut expected);
            } else {
                reference.quotient_amd(n, &mut expected);
            }
            let solve = |workers| {
                let mut lu = crate::sparse_lu::HelixLu::analyze(&a, &values, workers).unwrap();
                assert_eq!(lu.symbolic.perm, expected, "{n} rows, {workers} workers");
                lu.factor(&values).unwrap();
                let mut rhs = vec![-0.; n];
                let mut work = vec![0.; n];
                lu.solve(&mut rhs, &mut work);
                assert!(rhs.iter().all(|x| x.to_bits() == (-0_f64).to_bits()));
                rhs[0] = 1.;
                lu.solve(&mut rhs, &mut work);
                assert!(rhs.iter().all(|x| x.is_finite() && *x > 0.));
                rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            assert_eq!(solve(1), solve(20), "{n} rows: 0 ULP required");
        }
    }

    #[test]
    fn active_mna_hub_uses_clique_order_only_above_both_cutoffs() {
        // A floating voltage source (branch 1) couples supply 0 to tap 2.
        // Matching swaps 0 and 1, making both hubs of the tap ring. Five
        // transconductance stamps bring the deduplicated degree sum to 6n.
        for (n, controls) in [(65, 5), (66, 4), (66, 5), (2048, 4), (2048, 5)] {
            let mut a = CscPattern {
                n,
                col_ptr: vec![0],
                row_idx: Vec::new(),
            };
            let mut values = Vec::new();
            for j in 0..n {
                let mut stamp = |i, x| {
                    a.row_idx.push(i);
                    values.push(x);
                };
                match j {
                    0 => {
                        stamp(0, (n - 2) as f64 / 4096.);
                        stamp(1, 1.);
                        for i in 2..n {
                            stamp(i, -1. / 4096.);
                        }
                    }
                    1 => {
                        stamp(0, 1.);
                        stamp(2, -1.);
                    }
                    _ => {
                        stamp(0, -1. / 4096.);
                        if j == 2 {
                            stamp(1, -1.);
                        }
                        stamp(j, 4.);
                        stamp(if j == 2 { n - 1 } else { j - 1 }, -1.);
                        stamp(if j == n - 1 { 2 } else { j + 1 }, -1.);
                        if j < 2 + controls {
                            stamp(j + 8, 0.25);
                        }
                    }
                }
                a.col_ptr.push(values.len());
            }
            let matched = weighted(&a, &values).unwrap().rows;
            assert!(matched.iter().copied().eq([1, 0].into_iter().chain(2..n)));
            let (active, ends) = btf_amd(&a, &matched);
            assert_eq!(ends, [n]);
            let solve = |workers| {
                let mut lu = crate::sparse_lu::HelixLu::analyze(&a, &values, workers).unwrap();
                lu.factor(&values).unwrap();
                let mut x = vec![-0.; n];
                x[1] = 1.;
                lu.solve(&mut x, &mut vec![0.; n]);
                assert!(x.iter().all(|v| v.is_finite()));
                assert!((x[0] - x[2] - 1.).abs() < 1e-12);
                x.into_iter().map(f64::to_bits).collect::<Vec<_>>()
            };
            assert_eq!(solve(1), solve(20));

            // Applying the matching up front removes the off-diagonal
            // columns. Only a large, sufficiently dense hub changes route.
            for row in &mut a.row_idx {
                *row = matched[*row];
            }
            let (passive, _) = btf_amd(&a, &(0..n).collect::<Vec<_>>());
            if n > 65 && controls == 5 {
                // Historical clique pivots, including the wide-block tie rule.
                assert_eq!(&active[..4], &[7, 9, 15, 17]);
                assert_eq!(active[n - 1], 13);
            }
            if n >= 1024 && controls == 5 {
                assert_ne!(active, passive);
            } else {
                assert_eq!(active, passive);
            }
        }
    }
}
