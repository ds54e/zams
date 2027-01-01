use super::*;

#[test]
fn stamp_comparison_checks_every_lane_and_tail_bit() {
    let mut a = [0.; 35];
    a[19] = f64::from_bits(f64::NAN.to_bits() + 1);
    assert!(same_stamp(&a, &a));
    assert!(!same_stamp(&a, &a[..34]));
    for i in 0..a.len() {
        let mut b = a;
        b[i] = if i == 19 { f64::NAN } else { -0. };
        assert!(!same_stamp(&a, &b), "slot {i}");
    }
}

#[test]
fn gp_orders_diagonal_blocks_before_eliminating_their_couplings() -> Result<()> {
    // Column 0 connects two dense blocks. Global AMD eliminates it
    // first, introducing a fill entry at (6, 3). BTF avoids that fill.
    let mut a = CscPattern {
        n: 7,
        col_ptr: vec![0, 2, 5, 8, 12, 15, 18, 21],
        row_idx: vec![
            0, 6, 1, 2, 3, 1, 2, 3, 0, 1, 2, 3, 4, 5, 6, 4, 5, 6, 4, 5, 6,
        ],
    };
    for reverse_rows in [false, true] {
        if reverse_rows {
            for j in 0..a.n {
                let column = a.column(j);
                a.row_idx[column].reverse();
            }
        }
        let mut lu = GpLu::analyze(&a)?;
        assert_eq!(lu.symbolic.col_perm, [4, 5, 6, 0, 1, 2, 3]);
        let mut values = Vec::new();
        let mut rhs = [0.; 7];
        for j in 0..a.n {
            for &i in &a.row_idx[a.column(j)] {
                let v = if i == j { 4. } else { -1. };
                values.push(v);
                rhs[i] += v;
            }
        }
        lu.factor(&values)?;
        assert_eq!(lu.stats.nnz_l + lu.stats.nnz_u - a.n, values.len());
        // Complex frequency solves retain the global elimination order.
        let mut global = ComplexGpLu::analyze(&a)?;
        global.factor(
            &values
                .iter()
                .map(|&v| crate::Complex64::new(v, 0.))
                .collect::<Vec<_>>(),
        )?;
        assert_eq!(
            global.stats.nnz_l + global.stats.nnz_u - a.n,
            values.len() + 1
        );
        lu.solve(&mut rhs, &mut [0.; 7]);
        assert!(rhs.iter().all(|&v| (v - 1.).abs() < 1e-14));

        // Changing just the inter-block coupling changes U but no
        // multiplier in L. Only its own column needs a numeric update.
        let coupling = a.column(0).find(|&s| a.row_idx[s] == 6).unwrap();
        values[coupling] = -8.;
        stage(&mut lu, 0, &values)?;
        assert_eq!(lu.stats.factor_calls, 1);
        assert_eq!(lu.stats.updated_columns, 1);
        assert_fresh(&lu, &a, &values);
    }
    Ok(())
}

#[test]
fn complex_pivots_refactor_and_report_singular_systems() {
    use crate::Complex64 as Z;
    let p = CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    };
    let mut lu = ComplexGpLu::analyze(&p).unwrap();
    // Purely imaginary diagonal pivots must be eligible. Then force a row swap.
    let mut a = [
        Z::new(0., 3.),
        Z::new(1., 0.),
        Z::new(2., -1.),
        Z::new(1., -2.),
    ];
    lu.factor(&a).unwrap();
    let expected = [Z::new(0.5, -1.), Z::new(2., 1.)];
    for repivot in [false, true] {
        if repivot {
            a[0] = Z::default();
            assert_eq!(lu.refactor(&a).unwrap(), RefactorStatus::Repivoted);
        }
        let mut rhs = [Z::default(); 2];
        for i in 0..2 {
            rhs[i] += a[i] * expected[0];
            rhs[i] += a[2 + i] * expected[1];
        }
        lu.solve(&mut rhs, &mut [Z::default(); 2]);
        for (mut z, target) in rhs.into_iter().zip(expected) {
            z -= target;
            assert!(z.abs() < 1e-13);
        }
    }
    assert!(lu.refactor(&[Z::default(); 4]).is_err());
    a[0].im = f64::NAN;
    assert!(lu.factor(&a).is_err());
}

#[test]
fn frequency_workspaces_share_only_symbolic_data() -> Result<()> {
    use crate::Complex64 as Z;
    let pattern = CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    };
    let one = Z::new(1., 0.);
    let zero = Z::default();
    let mut first = ComplexGpLu::analyze(&pattern)?;
    first.factor_frequency(&[zero, one, one, zero])?;
    let mut second = first.new_workspace()?;
    assert!(Arc::ptr_eq(&first.symbolic, &second.symbolic));
    assert!(!second.valid);
    second.factor_frequency(&[one, zero, zero, one])?;
    assert_ne!(first.row_perm, second.row_perm);
    let mut rhs = [one, zero];
    first.solve(&mut rhs, &mut [zero; 2]);
    assert_eq!(rhs, [zero, one]);
    second.solve_transpose(&mut rhs, &mut [zero; 2]);
    assert_eq!(rhs, [zero, one]);
    Ok(())
}

#[test]
fn noise_adjoint_reuses_buffers_when_refinement_switches() -> Result<()> {
    let mut lu = ComplexGpLu::analyze(&CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    })?;
    let zero = Complex64::default();
    let rhs = [Complex64::new(1., 0.), zero];
    let mut work = [zero; 2];
    let mut scratch = NoiseAdjointScratch::new(2);
    let mut buffers = None;
    for w in [1e6, 1., 1e5] {
        let diagonal = Complex64::new(1., w);
        let coupling = Complex64::new(0., -w);
        lu.factor_frequency(&[diagonal, coupling, coupling, diagonal])?;
        scratch.solve(&lu, [zero; 4].into_iter(), &rhs, &mut work)?;
        assert_eq!(scratch.tail.is_empty(), w == 1.);
        let current = (
            scratch.correction.as_ptr(),
            scratch.h.as_ptr(),
            scratch.tail.as_ptr(),
        );
        assert_eq!(*buffers.get_or_insert(current), current);
    }
    Ok(())
}

#[test]
fn growth_prescreen_matches_hypot_at_extremes() -> Result<()> {
    use crate::Complex64 as Z;
    let mut lu = ComplexGpLu::analyze(&CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    })?;
    let zero = Z::default();
    let one = Z::new(1., 0.);
    lu.factor(&[one, zero, one, one])?;
    for input in [
        Z::new(-0., 0.),
        Z::new(3., -4.),
        Z::new(f64::from_bits(1), 0.),
        Z::new(f64::MAX, f64::MAX),
        Z::new(f64::NAN, 1.),
        Z::new(f64::INFINITY, 1.),
    ] {
        lu.values[lu.symbolic.ordered.column(1)].copy_from_slice(&[zero, input]);
        let limit = 0_f64.max(input.abs()) * (crate::linear::BACKWARD_LIMIT / f64::EPSILON);
        for z in [
            zero,
            Z::new(-limit.next_down(), 0.),
            Z::new(0., limit),
            Z::new(limit.next_up(), 0.),
            Z::new(0.8 * limit, 0.8 * limit),
            Z::new(f64::INFINITY, 0.),
            Z::new(f64::NAN, 1.),
        ] {
            for (diag, upper) in [(z, zero), (zero, z)] {
                lu.u_diag[1] = diag;
                lu.u.column_mut(1)[0].1 = upper;
                assert_eq!(lu.excessive_growth(), z.abs() > limit, "{input:?} {z:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn frequency_refactor_repivots_only_on_excessive_growth() -> Result<()> {
    use crate::Complex64 as Z;
    // A cyclic chain whose gain increases with frequency. Every
    // diagonal remains above the local pivot threshold at both points.
    let n = 51;
    let pattern = CscPattern {
        n,
        col_ptr: (0..=n).map(|i| 2 * i).collect(),
        row_idx: (0..n).flat_map(|i| [i, (i + 1) % n]).collect(),
    };
    let mut lu = ComplexGpLu::analyze(&pattern)?;
    for (gain, repivots) in [(1.1, 0), (3., 1)] {
        let a = [Z::new(1., 0.), Z::new(0., gain)].repeat(n);
        lu.factor_frequency(&a)?;
        assert_eq!(lu.stats().repivots, repivots);
        let mut x = vec![Z::new(1., gain); n];
        lu.solve(&mut x, &mut vec![Z::default(); n]);
        assert!(x.iter().all(|&z| (z - Z::new(1., 0.)).abs() < 1e-12));
    }
    Ok(())
}

fn bits(factor: &Columns) -> Vec<(usize, u64)> {
    factor
        .entries
        .iter()
        .map(|&(i, v)| (i, v.to_bits()))
        .collect()
}

fn stage(lu: &mut GpLu, iter: usize, csc: &[f64]) -> Result<()> {
    let source = inverse(&lu.symbolic.scatter);
    lu.update_stage(iter, |slot| csc[source[slot]])
}

fn assert_fresh(lu: &GpLu, pattern: &CscPattern, values: &[f64]) {
    let mut fresh = GpLu::analyze(pattern).unwrap();
    fresh.factor(values).unwrap();
    assert_eq!(lu.row_perm, fresh.row_perm);
    assert_eq!(lu.inv_row_perm, fresh.inv_row_perm);
    assert_eq!(lu.l.ptr, fresh.l.ptr);
    assert_eq!(lu.u.ptr, fresh.u.ptr);
    assert_eq!(bits(&lu.l), bits(&fresh.l));
    assert_eq!(bits(&lu.u), bits(&fresh.u));
    assert!(lu
        .u_diag
        .iter()
        .zip(fresh.u_diag)
        .all(|(a, b)| a.to_bits() == b.to_bits()));
    assert_eq!(lu.stats.min_pivot_ratio, fresh.stats.min_pivot_ratio);
}

#[test]
fn newton_search_reuses_elimination_order_until_first_changed_pivot() -> Result<()> {
    let pattern = CscPattern {
        n: 5,
        col_ptr: vec![0, 2, 4, 7, 10, 13],
        row_idx: vec![0, 1, 0, 1, 2, 3, 4, 2, 3, 4, 2, 3, 4],
    };
    let mut v = [4., -1., 2., 3., 1., 2., -2., 1., 3., 0., 1., 0., 4.];
    let mut lu = GpLu::analyze(&pattern)?;
    stage(&mut lu, 0, &v)?;
    let buffers = |f: &GpLu| {
        (
            f.x.as_ptr(),
            f.stack.as_ptr(),
            f.reach.as_ptr(),
            f.l.entries.as_ptr(),
            f.u.entries.as_ptr(),
        )
    };
    let original = buffers(&lu);
    for (iter, diag, pivot) in [(4, 0.2, 2), (4, -0., 3), (0, 1., 2)] {
        lu.mark.fill(NONE);
        v[0] += 0.75;
        v[4] = diag;
        stage(&mut lu, iter, &v)?;
        assert_fresh(&lu, &pattern, &v);
        assert_eq!(lu.row_perm[2], pivot);
        // No DFS for the independent prefix, or for a certified suffix.
        assert_eq!(lu.mark[..2], [NONE; 2]);
        assert_eq!(lu.mark[2] == NONE, diag == 0.2);
        assert_eq!(buffers(&lu), original);
    }
    assert_eq!(lu.stats.factor_calls, 4);
    assert_eq!(lu.stats.repivots, 1);
    let mut bad = v;
    bad[10..].fill(0.);
    assert!(stage(&mut lu, 4, &bad).is_err());
    assert!(!lu.valid);
    stage(&mut lu, 0, &v)?;
    assert_fresh(&lu, &pattern, &v);
    assert_eq!(buffers(&lu), original);
    Ok(())
}

#[test]
fn partial_update_follows_changed_lower_columns() {
    // Two disconnected tridiagonal blocks. Updating a multiplier in
    // column 0 reaches columns 1 and 2, leaving the other block intact.
    let pattern = CscPattern {
        n: 6,
        col_ptr: vec![0, 2, 5, 7, 9, 12, 14],
        row_idx: vec![0, 1, 0, 1, 2, 1, 2, 3, 4, 3, 4, 5, 4, 5],
    };
    let mut v = [4., 1., 1., 4., 1., 1., 4., 4., 1., 1., 4., 1., 1., 4.];
    let mut lu = GpLu::analyze(&pattern).unwrap();
    stage(&mut lu, 0, &v).unwrap();
    v[1] = -0.;
    stage(&mut lu, 0, &v).unwrap();
    assert_eq!(lu.stats.updated_columns, 3);
    assert_fresh(&lu, &pattern, &v);
    stage(&mut lu, 0, &v).unwrap();
    assert_eq!(lu.stats.updated_columns, 3);
    v[1] = 0.;
    stage(&mut lu, 1, &v).unwrap();
    assert!(lu.stats.updated_columns > 3);
    assert_fresh(&lu, &pattern, &v);
    assert_eq!(lu.stats.factor_calls, 1);
    stage(&mut lu, 4, &v).unwrap();
    assert_eq!(lu.stats.factor_calls, 2);
}

#[test]
fn proportional_column_change_stops_at_unchanged_multipliers() {
    let pattern = CscPattern {
        n: 3,
        col_ptr: vec![0, 2, 5, 7],
        row_idx: vec![0, 1, 0, 1, 2, 1, 2],
    };
    let mut values = [4., 2., 1., 4.5, 1., 1., 4.];
    let mut lu = GpLu::analyze(&pattern).unwrap();
    stage(&mut lu, 0, &values).unwrap();
    // Doubling the first column changes its pivot, but its L multiplier
    // is still 1/2. Downstream triangular updates have identical inputs.
    values[..2].copy_from_slice(&[8., 4.]);
    stage(&mut lu, 0, &values).unwrap();
    assert_eq!(lu.stats.updated_columns, 1);
    assert_eq!(lu.stats.factor_calls, 1);
    assert_fresh(&lu, &pattern, &values);
    let mut rhs = [10., 16., 14.];
    lu.solve(&mut rhs, &mut [0.; 3]);
    assert_eq!(rhs, [1., 2., 3.]);
}

#[test]
fn replay_repivots_on_indirect_change_and_reloads_remaining_columns() {
    let pattern = CscPattern {
        n: 3,
        col_ptr: vec![0, 3, 6, 9],
        row_idx: [0, 1, 2].repeat(3),
    };
    let accepted = [1., 0., 0., 1., 1., 2., 0., 1., 3.];
    let mut lu = GpLu::analyze(&pattern).unwrap();
    stage(&mut lu, 0, &accepted).unwrap();
    // Only the preceding L multiplier changes the candidates in column
    // one. Its diagonal cancels, so the speculative path swaps rows.
    let mut trial = accepted;
    trial[1] = 1.;
    trial[8] = 9.;
    stage(&mut lu, 1, &trial).unwrap();
    assert_eq!(lu.row_perm, [0, 2, 1]);
    assert_fresh(&lu, &pattern, &trial);

    // On replay the cached row-two pivot remains healthy, but the fresh
    // search prefers the restored diagonal. The fallback must load the
    // accepted last column even though the partial pass stopped earlier.
    stage(&mut lu, 0, &accepted).unwrap();
    assert_eq!(lu.stats.repivots, 2);
    assert_eq!(lu.row_perm, [0, 1, 2]);
    assert_fresh(&lu, &pattern, &accepted);
}

#[test]
fn fixed_pivot_matches_scalar_checks_at_extreme_magnitudes() {
    let tiny = f64::from_bits(1);
    for peak in [tiny, 4. * tiny, f64::MIN_POSITIVE, 1., 43., f64::MAX] {
        let limit = 0.1 * peak;
        for diag in [-0., -limit.next_down(), limit, limit.next_up(), -peak] {
            let lower = [-0., tiny, -peak, 0.];
            let max = lower.iter().fold(diag.abs(), |m, x| m.max(x.abs()));
            let expected = (diag != 0. && diag.abs() >= 0.1 * max)
                .then(|| (max.to_bits(), (diag.abs() / max).to_bits()));
            let actual = diag.fixed_pivot(lower.into_iter());
            assert_eq!(actual.map(|(m, r)| (m.to_bits(), r.to_bits())), expected);
        }
    }
    for bad in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN, -f64::NAN] {
        assert!(bad.fixed_pivot([1.].into_iter()).is_none());
        assert!(1_f64.fixed_pivot([bad, 2.].into_iter()).is_none());
    }
}

#[test]
fn subnormal_pivot_threshold_distinguishes_one_bit_from_zero() -> Result<()> {
    let pattern = CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    };
    let t = f64::from_bits(1);
    // In units of t, 0.1 * 14 rounds to 1 while 0.1 * 16 rounds to 2.
    // For a peak of 4 the threshold rounds to zero, but a zero pivot
    // must still lose to the off-diagonal candidate.
    for (peak, rejected, new_peak) in [(14. * t, t, 16. * t), (4. * t, -0., 4. * t)] {
        let mut lu = GpLu::analyze(&pattern)?;
        lu.factor(&[2. * t, peak, t, -0.])?;
        for (diag, lower, status, row) in [
            (t, peak, RefactorStatus::Reused, 0),
            (rejected, new_peak, RefactorStatus::Repivoted, 1),
        ] {
            let a = [diag, lower, t, -0.];
            assert_eq!(lu.refactor(&a)?, status);
            assert_eq!(lu.row_perm[0], row);
            assert_eq!(lu.u_diag[0].to_bits(), a[row].to_bits());
            assert_eq!(lu.stats.min_pivot_ratio, a[row] / lower);
            assert_fresh(&lu, &pattern, &a);

            // A [1, 2] and Aᵀ [2, 1] are exact even at this scale.
            let mut x = [diag + 2. * t, lower];
            let mut y = [2. * diag + lower, t * 2.];
            lu.solve(&mut x, &mut [0.; 2]);
            lu.solve_transpose(&mut y, &mut [0.; 2]);
            assert_eq!(x, [1., 2.]);
            assert_eq!(y, [2., 1.]);
        }
        assert_eq!(lu.stats.repivots, 1);
    }
    Ok(())
}

#[test]
fn partial_refactor_repivots_below_threshold_within_stage() {
    let pattern = CscPattern {
        n: 2,
        col_ptr: vec![0, 2, 4],
        row_idx: vec![0, 1, 0, 1],
    };
    let mut lu = GpLu::analyze(&pattern).unwrap();
    let mut v = [1., 1., 2., 4.];
    stage(&mut lu, 0, &v).unwrap();
    v[0] = 0.1;
    stage(&mut lu, 1, &v).unwrap();
    assert_eq!(lu.stats.min_pivot_ratio, 0.1);
    assert_eq!(lu.stats.repivots, 0);
    v[0] = 0.09;
    stage(&mut lu, 2, &v).unwrap();
    assert_eq!(lu.stats.repivots, 1);
    assert_fresh(&lu, &pattern, &v);
}

#[test]
fn newton_rejection_certifies_the_prefix_before_reusing_it() -> Result<()> {
    let pattern = CscPattern {
        n: 4,
        col_ptr: vec![0, 2, 4, 6, 8],
        row_idx: vec![0, 1, 0, 1, 2, 3, 2, 3],
    };
    for diag in [0.05, 0.1] {
        let mut lu = GpLu::analyze(&pattern)?;
        let mut v = [0., 1., 2., 4., 1., 1., 2., 4.];
        stage(&mut lu, 0, &v)?;
        // The first locked pivot stays healthy. A fresh search switches
        // back to the diagonal exactly at the threshold.
        v[0] = diag;
        stage(&mut lu, 1, &v)?;
        assert_eq!(lu.row_perm[0], 1);
        lu.mark.fill(NONE);
        v[4] = 0.;
        stage(&mut lu, 2, &v)?;
        assert_fresh(&lu, &pattern, &v);
        assert_eq!(lu.mark[0] == NONE, diag < PIVOT_TOL);
    }
    Ok(())
}

#[test]
fn stage_entry_rechecks_healthy_locked_pivot_after_rollback() {
    let pattern = CscPattern {
        n: 3,
        col_ptr: vec![0, 3, 6, 9],
        row_idx: [0, 1, 2].repeat(3),
    };
    let mut lu = GpLu::analyze(&pattern).unwrap();
    let mut v = [0., 1., 2., 1., 3., 0., 1., 0., 4.];
    stage(&mut lu, 0, &v).unwrap();
    assert_eq!(lu.row_perm[0], 2);
    // A locked pivot can stay healthy while a fresh pivot chooses the
    // matched diagonal, or the smaller original row on a tie.
    for (diag, row, expected) in [(0.3, 1., 0), (0., 2., 1)] {
        v[0] = 0.;
        v[1] = 1.;
        lu.factor(&v).unwrap();
        v[0] = diag;
        v[1] = row;
        stage(&mut lu, 1, &v).unwrap();
        assert_eq!(lu.row_perm[0], 2);
        stage(&mut lu, 0, &v).unwrap();
        assert_eq!(lu.row_perm[0], expected);
        assert_fresh(&lu, &pattern, &v);
    }
    // Fail partway through a partial update, then retry the original
    // stage from the invalid cache as a rejected Newton trial would.
    let mut bad = v;
    bad[6..].fill(0.);
    assert!(stage(&mut lu, 0, &bad).is_err());
    stage(&mut lu, 0, &v).unwrap();
    assert_fresh(&lu, &pattern, &v);
}

#[test]
fn refactor_preserves_every_factor_slot_and_diagonal_bit() {
    // Unsorted input rows and a numeric zero on the matched diagonal.
    // The largest candidates tie in column zero; original row one wins.
    let a = CscPattern {
        n: 4,
        col_ptr: vec![0, 4, 8, 12, 16],
        row_idx: [3, 2, 1, 0].repeat(4),
    };
    let values = [
        0.1, -2., 2., -0., 1., 0.2, 5., -1.3, 1., -0., 2.4, 4.3, 2.5, -4.1, 0., 1.,
    ];
    let mut f = GpLu::analyze(&a).unwrap();
    f.factor(&values).unwrap();
    assert_eq!(f.symbolic.col_perm, [0, 1, 2, 3]);
    assert_eq!(f.symbolic.original_row[f.row_perm[0]], 1);
    let previous = (
        bits(&f.l),
        bits(&f.u),
        f.u_diag.iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
    );
    assert_eq!(f.refactor(&values).unwrap(), RefactorStatus::Reused);
    assert_eq!(bits(&f.l), previous.0);
    assert_eq!(bits(&f.u), previous.1);
    assert!(f
        .u_diag
        .iter()
        .zip(previous.2)
        .all(|(v, bits)| v.to_bits() == bits));
}

#[test]
fn packed_runs_resume_at_a_complete_chain_and_obey_the_cache_budget() {
    use panel::{Panel, PanelPattern, Scatter};

    // Two chains with different gaps. The parallel frontier falls three
    // pivots into the second chain, whose updates must all wait for commit.
    let rows: Vec<_> = (0..45).collect();
    let position: Vec<_> = rows.iter().map(|&j| (j, 0)).collect();
    let local: Vec<u16> = (0..45).collect();
    let mut previous = Vec::new();
    let mut products = 0;
    for j in 0..40 {
        let (start, end, tail) = if j < 33 {
            (0, 33, [41, 43])
        } else {
            (33, 40, [42, 43])
        };
        let lower: Vec<_> = (j..end).chain(tail).collect();
        let mut pattern = PanelPattern::default();
        pattern.push(&lower, 0, j, &rows, 45, None, j - start + 1);
        products += lower.len() - 1;
        previous.push(vec![pattern]);
    }
    let mut target = PanelPattern::default();
    target.push(&rows, 40, 40, &rows, 45, None, 1);
    let words = 2 * (2 + 2) + 3 * 40;
    assert_eq!(
        target.cache_runs(&previous, &position, &local, words - 1),
        None
    );
    assert_eq!(target.remove_scatter_cache(), 0);
    assert_eq!(
        target.cache_runs(&previous, &position, &local, words),
        Some((words, products))
    );

    let mut input: Vec<_> = rows.iter().map(|&i| (i as f64 - 17.) / 51.).collect();
    input[40] = 4.;
    input[44] = -0.;
    let mut expected = input.clone();
    let levels: Vec<_> = previous
        .into_iter()
        .enumerate()
        .map(|(j, mut level)| {
            let mut p = Panel::new(&Arc::new(level.pop().unwrap()));
            for (i, v) in p.values.iter_mut().enumerate() {
                *v = ((i + j) % 11) as f64 / 97.;
            }
            let u = expected[j];
            for (r, m) in p.column(0).lower() {
                expected[r] -= m * u;
            }
            vec![p]
        })
        .collect();
    for x in &mut expected[41..] {
        *x /= 4.;
    }
    let mut panel = Panel::new(&Arc::new(target));
    let mut work = Scatter::default();
    for cut in [36, 32, 40] {
        work.prepare(&panel, &levels[..cut], &position, &input, None);
        panel.numeric::<true>(0, &levels, &position, &input, true, Some(&mut work));
        assert!(same_stamp(&panel.values, &expected), "cut {cut}");
    }
}

#[test]
fn pivoted_real_transpose_carries_both_complex_components() -> Result<()> {
    use crate::Complex64 as Z;
    let (pattern, values) = CscPattern::try_from_triplets::<true>(
        3,
        &[
            (0, 0, 0.),
            (0, 1, 7.),
            (0, 2, -2.),
            (1, 0, 5.),
            (1, 1, 2.),
            (1, 2, 1.),
            (2, 0, -3.),
            (2, 1, 1.),
            (2, 2, 4.),
        ],
    )?;
    let mut lu = GpLu::analyze(&pattern)?;
    lu.factor(&values)?;
    let mut b = [Z::new(0.1, 7.), Z::new(-1., 0.3), Z::new(2., -4.)];
    let (mut re, mut im) = (b.map(|z| z.re), b.map(|z| z.im));
    lu.solve_transpose(&mut re, &mut [0.; 3]);
    lu.solve_transpose(&mut im, &mut [0.; 3]);
    lu.solve_transpose_rhs(&mut b, &mut [Z::default(); 3]);
    for i in 0..3 {
        assert_eq!(b[i].re.to_bits(), re[i].to_bits());
        assert_eq!(b[i].im.to_bits(), im[i].to_bits());
    }
    assert_eq!(lu.stats.factor_calls, 1);
    Ok(())
}

#[test]
fn branch_pivots_follow_terminal_scales_and_reject_singular_dc() -> Result<()> {
    // MNA for two grounded conductances joined by a short. Matching
    // interchanges the first KCL and the voltage constraint.
    let a = CscPattern {
        n: 3,
        col_ptr: vec![0, 2, 4, 6],
        row_idx: vec![0, 2, 0, 1, 1, 2],
    };
    let mut lu = GpLu::analyze(&a)?;
    let mut v = [1., 1000., -1., 2000., -1., 1.];
    stage(&mut lu, 0, &v)?;
    assert_eq!(lu.row_perm[0], 0);
    assert_eq!(lu.u_diag[0], 1.);
    assert_eq!(lu.pivot_scale.scale, [512., 1., 1.]);
    let mut x = [0., 3000., 0.];
    lu.solve(&mut x, &mut [0.; 3]);
    assert_eq!(x, [1., 1., -1000.]);
    let mut y = [1000., 2000., 0.];
    lu.solve_transpose(&mut y, &mut [0.; 3]);
    assert_eq!(y, [0., 1., 1.]);

    // Changing only the second column changes the first pivot test.
    for g in [1., 2000.] {
        v[3] = g;
        stage(&mut lu, 0, &v)?;
        assert_fresh(&lu, &a, &v);
        assert_eq!(lu.row_perm[0], if g == 1. { 2 } else { 0 });
    }
    v[3] = -1000.;
    let err = lu.refactor(&v).unwrap_err();
    assert!(err.to_string().contains("singular sparse pivot"), "{err}");
    assert!(!lu.valid);
    Ok(())
}
