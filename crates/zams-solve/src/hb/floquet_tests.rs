use super::super::{
    autonomous_multipliers, check_resolved_step, eigen, multipliers, parallel, ChargeBlocks, Node,
};
use super::*;
use crate::adjoint::step_linearize;

fn four_way(run: impl Fn(usize, bool) -> Result<Vec<u64>>) -> Result<()> {
    let baseline = run(1, true)?;
    assert!(!baseline.is_empty());
    for (name, actual) in [
        ("baseline 20T", run(20, true)?),
        ("candidate 1T", run(1, false)?),
        ("candidate 20T", run(20, false)?),
    ] {
        assert_eq!(actual.len(), baseline.len(), "{name}");
        for (i, (a, b)) in baseline.iter().zip(&actual).enumerate() {
            assert_eq!(a, b, "{name} vs baseline 1T, word {i}");
        }
    }
    Ok(())
}

fn bits(z: Z) -> [u64; 2] {
    [z.re.to_bits(), z.im.to_bits()]
}

// Original allocating solve and column-wise products, independent of
// PencilLu, StepScratch and the row-wise propagation loop.
fn fresh((g, c): &Jacobian, rows: &[usize], alpha: f64) -> Result<Vec<Vec<Z>>> {
    let lu = step_linearize(g, c, alpha, &[])?;
    let mut step = vec![vec![Z::default(); rows.len()]; rows.len()];
    for (j, &row) in rows.iter().enumerate() {
        let mut rhs = vec![0.; g.dim()];
        rhs[row] = alpha;
        lu.solve(&mut rhs, &mut vec![0.; g.dim()]);
        for (i, &r) in rows.iter().enumerate() {
            step[i][j].re = c.row(r).iter().map(|&(col, v)| v * rhs[col]).sum();
        }
    }
    Ok(step)
}

fn dot(row: &[Z], col: &[f64]) -> f64 {
    row.iter().zip(col).map(|(a, b)| a.re * b).sum()
}

fn pencil(theta: f64, n: usize) -> Jacobian {
    let mut g = Matrix::new(n);
    let mut c = Matrix::new(n);
    for i in 0..n {
        g.add(i, i, 0.25 + 0.03 * i as f64 + 0.01 * theta.sin());
        c.add(i, i, 1.);
    }
    // Noncommuting steps, including an off-diagonal zero crossing.
    g.add(0, 1, -0.6 + 0.1 * theta.cos());
    g.add(1, 0, 0.7 + 0.1 * theta.sin());
    g.add(1, 2, theta.sin());
    c.add(2, 0, 0.003 * theta.cos());
    (g, c)
}

#[test]
fn shared_and_series_ammeters_have_one_charge_column() -> Result<()> {
    // Vs1 s1 t 0 and Vs2 s2 t 0. Number the shared node t last,
    // then omit its capacitor so it drops out of the charge map.
    for rows in [&[0, 1, 2][..], &[0, 1]] {
        let mut g = Matrix::new(5);
        let mut c = Matrix::new(5);
        for (s, branch) in [(0, 3), (1, 4)] {
            for (node, sign) in [(s, 1.), (2, -1.)] {
                g.add(node, branch, sign);
                g.add(branch, node, sign);
            }
        }
        for &i in rows {
            g.add(i, i, [0.013, 0.021, 0.005][i]);
            c.add(i, i, [1.3e-12, 0.7e-12, 2.1e-12][i]);
        }
        let mut step = StepScratch::new(5, rows.len(), 0);
        let mut pencil = (g, c);
        for alpha in [1e9, 6.4e10, 1e13] {
            step.driven(&pencil, rows, &[], alpha, alpha)?;
            for row in &step.charge {
                assert!(row[0].re > 0.);
                assert!(row.iter().all(|&z| bits(z) == bits(row[0])));
            }
        }
        // A current-controlled load sensing Vs2 breaks the identity.
        pencil.0.add(0, 4, 0.25);
        step.driven(&pencil, rows, &[], 1e9, 1e9)?;
        assert_ne!(step.charge[0][0].re, step.charge[0][1].re);
    }
    Ok(())
}

#[test]
fn driven_spectrum_four_way_zero_ulp() -> Result<()> {
    let n = 9;
    let rows: Vec<_> = (0..n).collect();
    let count = 43; // Two full batches at 20T, followed by a short batch.
    let samples: Vec<_> = (0..count)
        .map(|k| pencil(std::f64::consts::TAU * k as f64 / count as f64, n))
        .collect();
    four_way(|workers, baseline| {
        let (roots, resolved) = if baseline {
            let mut phi = vec![vec![0.; n]; n];
            for (i, col) in phi.iter_mut().enumerate() {
                col[i] = 1.;
            }
            let mut blocks = ChargeBlocks::new(n);
            for batch in samples.chunks(workers) {
                let mut maps = vec![vec![]; batch.len()];
                parallel(&mut maps, workers, 1, |i, map| {
                    *map = fresh(&batch[i], &rows, count as f64)?;
                    check_resolved_step(map, count, crate::Method::BackwardEuler)
                })?;
                for map in maps {
                    blocks.observe(&map);
                    for col in &mut phi {
                        *col = map.iter().map(|row| dot(row, col)).collect();
                    }
                }
            }
            let matrix = (0..n)
                .map(|i| phi.iter().map(|col| Z::new(col[i], 0.)).collect())
                .collect();
            (
                eigen(matrix)?,
                blocks
                    .resolved(&rows, None)
                    .map_err(super::super::Failure::into_error)?,
            )
        } else {
            multipliers(&samples, &rows, 1., &[], None, false, workers)
                .map_err(super::super::Failure::into_error)?
        };
        assert!(resolved && roots.len() == n);
        assert!(roots.iter().any(|z| z.im != 0.));
        Ok(roots.into_iter().flat_map(bits).collect())
    })
}

#[test]
fn autonomous_spectrum_four_way_zero_ulp() -> Result<()> {
    // Autonomous stages are serial. Dispatch independent orbits across workers.
    four_way(|workers, baseline| {
        let mut cases = vec![vec![]; 20];
        parallel(&mut cases, workers, 1, |case, words| {
            let rows = [0, 1, 2];
            let count = 16;
            let f0 = 1. + case as f64 / 32.;
            let sample = |theta| Ok(pencil(theta, 3));
            let (phase, roots) = if baseline {
                let stage = |site: usize, alpha| -> Result<_> {
                    let theta =
                        std::f64::consts::TAU * (site % (4 * count)) as f64 / (4 * count) as f64;
                    let map = fresh(&sample(theta)?, &rows, alpha)?;
                    check_resolved_step(&map, count, crate::Method::TrBdf2)?;
                    Ok(map)
                };
                let mut phi = vec![vec![0.; 3]; 3];
                for (i, col) in phi.iter_mut().enumerate() {
                    col[i] = 1.;
                }
                for i in 0..count {
                    let mid = stage(4 * i + 1, 4. * count as f64 * f0)?;
                    let end = stage(4 * i + 4, 3. * count as f64 * f0)?;
                    for col in &mut phi {
                        let history: Vec<_> = mid
                            .iter()
                            .zip(&*col)
                            .map(|(row, x)| (8. * dot(row, col) - 5. * x) / 3.)
                            .collect();
                        *col = end.iter().map(|row| dot(row, &history)).collect();
                    }
                }
                let mut roots = eigen(
                    phi.into_iter()
                        .map(|col| col.into_iter().map(|x| Z::new(x, 0.)).collect())
                        .collect(),
                )?;
                let distance = |i: usize| (roots[i] - Z::new(1., 0.)).abs();
                let neutral = (0..3)
                    .min_by(|&i, &j| distance(i).total_cmp(&distance(j)))
                    .unwrap();
                (roots.swap_remove(neutral), roots)
            } else {
                autonomous_multipliers(&rows, &[None; 3], count, f0, &sample)?
            };
            words.extend(bits(phase));
            words.extend(roots.into_iter().flat_map(bits));
            Ok(())
        })?;
        Ok(cases.into_iter().flatten().collect())
    })
}

#[test]
fn wave_and_charge_maps_four_way_zero_ulp() -> Result<()> {
    let ports = [
        WavePort {
            input: Node(3),
            launch: vec![(Node(3), 0.05), (Node(4), -0.125)],
            group: 0,
        },
        WavePort {
            input: Node(4),
            launch: vec![],
            group: 1,
        },
    ];
    let rows = [0, 1, 2];
    four_way(|workers, baseline| {
        let mut cases = vec![vec![]; 20];
        parallel(&mut cases, workers, 1, |case, words| {
            let mut scratch = StepScratch::new(5, 3, 2);
            let mut product = vec![vec![f64::NAN; 3]; 3];
            let input = vec![vec![1., 2., 3.], vec![4., 5., 6.], vec![7., 8., 9.]];
            for k in 0..5 {
                let (mut g, mut c) = pencil(0.1 * (case + k + 1) as f64, 5);
                for i in 3..5 {
                    c.replace_row(i, vec![]);
                }
                // A charge row vanishes and returns. The wave block also
                // changes its pivot and then moves a slot at fixed nnz.
                if k == 2 {
                    c.replace_row(2, vec![]);
                }
                g.add(3, 4, 0.1);
                g.add(4, 3, if k % 2 == 0 { 8. } else { 0.1 });
                g.add(3, k / 2, 0.25);
                let sample = (g, c);
                let alpha = 32. + k as f64;
                let (charge, returns) = if baseline {
                    let lu = step_linearize(&sample.0, &sample.1, alpha, &[])?;
                    let mut returns = vec![Z::default(); 4];
                    for (j, port) in ports.iter().enumerate() {
                        let mut rhs = [0.; 5];
                        rhs[port.input.0] = 1.;
                        lu.solve(&mut rhs, &mut [0.; 5]);
                        assert!(sample.1.product(&rhs).iter().all(|&q| q == 0.));
                        for (i, out) in ports.iter().enumerate() {
                            returns[2 * i + j].re =
                                out.launch.iter().map(|(p, v)| rhs[p.0] * v).sum();
                        }
                    }
                    let map = fresh(&sample, &rows, alpha)?;
                    for (out, row) in product.iter_mut().zip(&map) {
                        for (j, value) in out.iter_mut().enumerate() {
                            *value = row.iter().zip(&input).map(|(z, r)| z.re * r[j]).sum();
                        }
                    }
                    (map, returns)
                } else {
                    scratch.driven(&sample, &rows, &ports, alpha, alpha)?;
                    propagate(&scratch.charge, &input, &mut product);
                    (scratch.charge.clone(), scratch.returns.clone())
                };
                if k == 2 {
                    assert_eq!(product[2][0].to_bits(), (-0.0_f64).to_bits());
                }
                assert_eq!(returns[2].re.to_bits(), (-0.0_f64).to_bits());
                words.extend(charge.into_iter().flatten().flat_map(bits));
                words.extend(product.iter().flatten().map(|x| x.to_bits()));
                words.push(crate::passive::sigma(&returns, ports.len()).to_bits());
                words.extend(returns.into_iter().flat_map(bits));
            }
            Ok(())
        })?;
        Ok(cases.into_iter().flatten().collect())
    })
}

#[test]
fn matching_pattern_reuses_numeric_storage_and_recovers_after_singularity() -> Result<()> {
    let mut scratch = StepScratch::new(1, 1, 0);
    let mut g = Matrix::new(1);
    let mut c = Matrix::new(1);
    g.add(0, 0, -1.);
    c.add(0, 0, 1.);
    let pencil = (g, c);
    scratch.autonomous(&pencil, &[0], 2.)?;
    assert!(scratch.autonomous(&pencil, &[0], 1.).is_err());
    scratch.autonomous(&pencil, &[0], 4.)?;
    let stats = scratch.pencil.last().unwrap().stats();
    assert_eq!(stats.factor_calls, 2);
    assert_eq!(stats.refactor_calls, 0);
    assert_eq!(scratch.charge[0][0].re.to_bits(), (4.0_f64 / 3.).to_bits());
    Ok(())
}

#[test]
fn second_omitted_storage_row_launches_despite_transpose_cancellation() -> Result<()> {
    let ports = [WavePort {
        input: Node(4),
        launch: vec![(Node(4), 1.)],
        group: 0,
    }];
    for gain in [1., f64::MAX] {
        let mut g = Matrix::new(5);
        for (i, diag) in [1., 1., 1. / 6., 5., 1.].into_iter().enumerate() {
            g.add(i, i, diag);
        }
        g.add(0, 4, 1.); // Wave drives the retained row.
        g.add(3, 2, gain);
        g.add(4, 2, 0.2 * gain);
        g.add(4, 3, 1.);
        let mut c = Matrix::new(5);
        c.add(0, 0, 1.);
        c.add(1, 1, 1.); // First omitted storage row has no return path.
        let mut pencil = (g, c);
        let mut step = StepScratch::new(5, 1, 1);
        step.driven(&pencil, &[0], &ports, 0., 1.)?;
        pencil.1.add(2, 2, 1.);
        let err = step.driven(&pencil, &[0], &ports, 0., 1.).unwrap_err();
        assert!(err.to_string().contains("dynamic wave feedback"), "{err}");

        // The transpose cancels 0.2*gain exactly. The forward solve gives
        // 6/5 - 0.2*6 or infinity - infinity. Both must count as launches.
        let lu = step.pencil.last().unwrap();
        let mut adjoint = [0., 0., 0., 0., 1.];
        lu.solve_transpose(&mut adjoint, &mut [0.; 5]);
        assert_eq!(adjoint[2], 0.);
        let mut forward = [0., 0., 1., 0., 0.];
        lu.solve(&mut forward, &mut [0.; 5]);
        if gain == 1. {
            assert_eq!(forward[4], -f64::EPSILON);
        } else {
            assert!(forward[4].is_nan());
        }
    }
    Ok(())
}

#[test]
fn charge_launch_can_cancel_in_the_forward_solve() -> Result<()> {
    let ports = [WavePort {
        input: Node(2),
        launch: vec![(Node(0), 1.)],
        group: 0,
    }];
    // The forward solve cancels 1/d against the stored reciprocal.
    // The transpose computes 6/d - 6*(1/d), exposing roundoff for d = 5.
    for d in [4., 5.] {
        let mut g = Matrix::new(3);
        g.add(0, 0, 1. / 6.);
        g.add(0, 1, 1.);
        g.add(0, 2, 1. / d);
        g.add(1, 1, d);
        g.add(1, 2, 1.);
        g.add(2, 2, 1.);
        // A retained row can carry charge even where its current C row vanishes.
        for (rows, cap) in [(&[][..], 1.), (&[2][..], 1.), (&[2][..], 0.)] {
            let mut c = Matrix::new(3);
            c.add(2, 2, cap);
            let mut step = StepScratch::new(3, rows.len(), 1);
            let result = step.driven(&(g.clone(), c), rows, &ports, 0., 1.);
            assert_eq!(step.returns[0].re, 0.);
            assert_eq!(step.charge_drives_wave, d == 5.);
            if d == 4. || cap == 0. {
                result?;
            } else {
                let err = result.unwrap_err();
                assert!(err.to_string().contains("dynamic wave feedback"), "{err}");
            }
        }
    }
    Ok(())
}
