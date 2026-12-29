use super::*;

#[test]
fn adjoint_shunt_cannot_mask_an_unresolved_wire_tie() -> Result<()> {
    // #2128. Exercise the entire reciprocal block even if the netlist
    // solver eliminates a passive leaf or promotes a contact to a branch.
    let verify = |tie: f64| {
        let mut a = Matrix::new(6);
        for (i, g) in [2000., 1. / 0.003, 1000., 1., tie].into_iter().enumerate() {
            let j = i + 1;
            a.add(i, i, g);
            a.add(j, j, g);
            a.add(i, j, -g);
            a.add(j, i, -g);
        }
        a.add(4, 4, 1e-12);
        a.add(5, 5, 1.);
        let zero = [0.; 6];
        let refs = [crate::linear::Reference::Ordinary; 6];
        verify_blocks(&a, &zero, &zero, &zero, &refs, true, RankPolicy::Adjoint)
    };
    // The 1 S supply shunt is resolved in both cases. The internal
    // branch must also clear the wire's 91 pS rounding threshold.
    verify(1e-9)?;
    assert!(verify(1e-12).is_err());
    Ok(())
}

#[test]
fn large_verification_reuses_symbolics_but_rechecks_graph_and_pivots() -> Result<()> {
    const N: usize = 7101;
    let stamp = |other, v: f64| {
        let mut a = Matrix::new(N);
        for i in 0..N {
            a.add(i, i, 1.);
        }
        for (i, j) in [(0, other), (42, 43)] {
            a.add(i, j, -v);
            a.add(j, i, -1.);
        }
        a.freeze();
        a
    };
    let zero = vec![0.; N];
    let refs = vec![crate::linear::Reference::Ordinary; N];
    let verify =
        |a: &Matrix| verify_blocks(a, &zero, &zero, &zero, &refs, true, RankPolicy::Strict);
    let plans = || {
        let scratch = VERIFICATION.take().unwrap();
        let result = scratch
            .blocks
            .as_ref()
            .unwrap()
            .iter()
            .map(|block| block.factor.as_ref().unwrap().symbolic.clone())
            .collect::<Vec<_>>();
        VERIFICATION.set(Some(scratch));
        result
    };
    let a = stamp(1, 0.5);
    verify(&a)?;
    let first = plans();
    assert_eq!(first.len(), 2);
    assert!(!reciprocal_rows(&a)[0]);
    let singular = stamp(1, 1.);
    assert!(reciprocal_rows(&singular)[0]);
    assert!(verify(&singular).is_err());
    verify(&stamp(1, 0.75))?;
    assert!(first.iter().zip(plans()).all(|(a, b)| Arc::ptr_eq(a, &b)));
    // Same dimension and nnz, but the first edge now ends at row 2.
    verify(&stamp(2, 0.5))?;
    assert!(first.iter().zip(plans()).all(|(a, b)| !Arc::ptr_eq(a, &b)));
    let mut changed = stamp(2, 0.5);
    changed.add(0, 2, 0.5);
    assert_eq!(changed.get(0, 2), 0.);
    assert!(!reciprocal_rows(&changed)[2]);
    Ok(())
}

#[test]
fn block_certificates_check_every_coefficient_and_revisit_weak_ties() -> Result<()> {
    use crate::linear::Reference;
    let mut a = Matrix::new(2);
    for i in 0..2 {
        a.add(i, i, 2.);
        a.add(i, 1 - i, -1.);
    }
    a.freeze();
    let verify = |a: &Matrix, refs: &[Reference], r: &[f64]| {
        verify_blocks(a, &[1.; 2], &[0.; 2], r, refs, true, RankPolicy::Strict)
    };
    let hits =
        |a: &Matrix| with_verification(a, |s| s.blocks.as_ref().unwrap()[0].certificate.hits);
    let ordinary = [Reference::Ordinary; 2];
    verify(&a, &ordinary, &[0.; 2])?;
    let before = hits(&a);
    verify(&a, &ordinary, &[0.; 2])?;
    assert_eq!(hits(&a), before + 1);
    for (i, j) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
        let value = a.checked_entry_mut(i, j).unwrap();
        *value = value.next_up();
        verify(&a, &ordinary, &[0.; 2])?;
        assert_eq!(hits(&a), before + 1);
    }
    assert!(verify(&a, &[Reference::WeakTie(0); 2], &[0.25, 0.]).is_err());
    assert_eq!(hits(&a), before + 2);
    Ok(())
}

// Two reciprocal pairs, the first optionally tied through one slot.
fn two_pairs(tie: f64) -> Matrix {
    let mut a = Matrix::new(4);
    for (i, j) in [(0, 1), (2, 3)] {
        for (p, q, v) in [(i, i, 3.), (j, j, 3.), (i, j, -1.), (j, i, -1.)] {
            a.add(p, q, v);
        }
    }
    if tie != 0. {
        a.add(0, 2, tie);
    }
    a.freeze();
    a
}

fn check_rank(a: &Matrix) -> Result<()> {
    let refs = vec![crate::linear::Reference::Ordinary; a.dim()];
    let zero = vec![0.; a.dim()];
    verify_blocks(a, &zero, &zero, &zero, &refs, true, RankPolicy::Strict)
}

#[test]
fn fill_limit_drops_only_the_offending_factors() -> Result<()> {
    let a = two_pairs(0.);
    check_rank(&a)?;
    with_verification(&a, |scratch| {
        let fill = scratch.fill;
        let blocks = scratch.blocks.as_ref().unwrap();
        assert_eq!(blocks.len(), 2);
        let first = blocks[0].factor.as_ref().unwrap();
        let first = first.l.entries.capacity() + first.u.entries.capacity();
        assert!(first > 0 && first < fill);
        scratch.trim_factors(fill);
        assert_eq!(scratch.fill, fill);
        scratch.trim_factors(fill - 1);
        assert_eq!(scratch.fill, first);
        let blocks = scratch.blocks.as_ref().unwrap();
        assert!(blocks[0].factor.is_some() && blocks[0].certificate.valid);
        // The certificate refers to the numeric factor, so drop both.
        assert!(blocks[1].factor.is_none() && !blocks[1].certificate.valid);
        assert_eq!(scratch.ends, [4, 8]);
    });
    // The next check keeps the blocks and refactors only the second.
    check_rank(&a)?;
    with_verification(&a, |scratch| {
        let blocks = scratch.blocks.as_ref().unwrap();
        let hits: Vec<_> = blocks.iter().map(|b| b.certificate.hits).collect();
        assert_eq!(hits, [1, 0]);
        assert!(blocks.iter().all(|b| b.factor.is_some()));
    });
    Ok(())
}

#[test]
fn displaced_budget_counts_cleared_storage() {
    let previous = DISPLACED.take();
    let mut old = Box::<VerificationScratch>::default();
    old.reciprocal.reserve(VERIFY_ENTRIES);
    old.bind(&Matrix::new(1));
    let live = displace(old, &Matrix::new(2));
    assert!(live.matches(&Matrix::new(2)));
    assert!(DISPLACED.take().is_empty());
    DISPLACED.set(previous);
}

#[test]
fn zero_flips_return_to_their_own_verification_graph() -> Result<()> {
    let plan = |a: &Matrix| {
        with_verification(a, |scratch| {
            let blocks = scratch.blocks.as_ref().unwrap();
            let lu = blocks[0].factor.as_ref().unwrap();
            (lu.symbolic.clone(), blocks[0].certificate.hits)
        })
    };
    let (open, tied) = (two_pairs(0.), two_pairs(-0.5));
    check_rank(&open)?;
    let first = plan(&open);
    check_rank(&tied)?;
    let second = plan(&tied);
    assert!(!Arc::ptr_eq(&first.0, &second.0));
    for round in 1..=4 {
        for (a, old) in [(&open, &first), (&tied, &second)] {
            check_rank(a)?;
            let now = plan(a);
            assert!(Arc::ptr_eq(&now.0, &old.0));
            assert_eq!(now.1, old.1 + round);
        }
    }
    // Displaced graphs stay bounded and distinct.
    for n in 5..12 {
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, 1.);
        }
        check_rank(&a)?;
        let saved = DISPLACED.take();
        assert!(saved.len() <= DISPLACED_GRAPHS);
        assert!(saved.iter().all(|graph| !graph.matches(&a)));
        DISPLACED.set(saved);
    }
    Ok(())
}

#[test]
fn parallel_verification_keeps_first_btf_failure() -> Result<()> {
    use crate::linear::Reference;
    const N: usize = 2560;
    let mut a = Matrix::new(N);
    for i in 0..N {
        a.add(i, i, 2.);
        a.add(i, i ^ 1, -1.);
    }
    a.freeze();
    let b = vec![1.; N];
    let zero = vec![0.; N];
    let refs = vec![Reference::WeakTie(0); N];
    let verify = |workers, r: &[f64]| {
        verify_blocks_with_workers(&a, &b, &zero, r, &refs, true, RankPolicy::Strict, workers)
    };
    let blocks = dc_blocks(&a)?;
    let mut r = zero.clone();
    r[blocks[0][0].0] = 0.125;
    let first = verify(1, &r).unwrap_err();
    r[blocks.last().unwrap()[0].0] = 0.75;
    for workers in [1, 12, 20] {
        VERIFICATION.take();
        verify(workers, &zero)?;
        assert_eq!(with_verification(&a, |s| s.lanes.len()), workers);
        assert_eq!(verify(workers, &r).unwrap_err(), first);
        verify(workers, &zero)?;
    }
    Ok(())
}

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
fn summed_kcl_hub_keeps_short_matches_and_linear_fill() -> Result<()> {
    for n in [1024, 4096] {
        // Row 1 sums taps along a narrow band. Column 0 can take row 1
        // and displace the whole chain, or swap with the last column.
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        let mut expected: Vec<_> = (0..n).collect();
        expected.swap(0, n - 1);
        let mut values = Vec::new();
        let mut rhs = vec![0.; n];
        for (j, &pivot) in expected.iter().enumerate() {
            let mut stamp = |i| {
                let v = if i == pivot { 8. } else { -0.0625 };
                a.row_idx.push(i);
                values.push(v);
                rhs[i] += v;
            };
            if j == 0 {
                stamp(1);
                stamp(n - 1);
            } else {
                if j >= n - 2 {
                    stamp(0);
                }
                stamp(1);
                for i in j.max(2)..(j + 4).min(n) {
                    stamp(i);
                }
            }
            a.col_ptr.push(values.len());
        }
        assert_eq!(matching(&a)?, expected);
        let mut gp = GpLu::analyze(&a)?;
        assert_eq!(gp.symbolic.col_perm.last(), Some(&1));
        gp.fill_limit = 16 * n;
        gp.factor(&values)?;
        let mut x = rhs.clone();
        gp.solve(&mut x, &mut vec![0.; n]);
        assert!(x.iter().all(|v| (v - 1.).abs() < 1e-12));
        let solve = |threads| -> Result<_> {
            let mut lu = HelixLu::analyze_pattern(&a, None, threads)?;
            lu.factor(&values)?;
            let mut x = rhs.clone();
            lu.solve(&mut x, &mut vec![0.; n]);
            assert!(x.iter().all(|v| (v - 1.).abs() < 1e-12));
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(solve(1)?, solve(4)?);
    }
    Ok(())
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
fn frequency_growth_four_way_bit_parity() -> Result<()> {
    use crate::Complex64 as Z;
    let n = 51;
    let pattern = CscPattern {
        n,
        col_ptr: (0..=n).map(|i| 2 * i).collect(),
        row_idx: (0..n).flat_map(|i| [i, (i + 1) % n]).collect(),
    };
    // Frequency workspaces are independent. Replay each sweep with the
    // original hypot scan, including a growth-triggered repivot.
    let run = |workers, candidate: bool| -> Result<Vec<Vec<u64>>> {
        let mut sweeps = vec![Vec::new(); 20];
        crate::linear::parallel(&mut sweeps, workers, 1, |j, bits| {
            let mut lu = ComplexGpLu::analyze(&pattern)?;
            for gain in [1.1, 3.] {
                let a = [Z::new(1., 0.), Z::new(0., gain)].repeat(n);
                if candidate {
                    lu.factor_frequency(&a)?;
                } else {
                    if lu.valid {
                        lu.refactor(&a)?;
                    } else {
                        lu.factor(&a)?;
                    }
                    let growth = (0..n).any(|k| {
                        let scale = lu.values[lu.symbolic.ordered.column(k)]
                            .iter()
                            .fold(0_f64, |m, a| m.max(a.abs()));
                        let limit = scale * (crate::linear::BACKWARD_LIMIT / f64::EPSILON);
                        lu.u_diag[k].abs() > limit
                            || lu.u.column(k).iter().any(|&(_, u)| u.abs() > limit)
                    });
                    if lu.stats.min_pivot_ratio != 1. && growth {
                        lu.factor_with_pivots::<true>()?;
                        lu.stats.repivots += 1;
                    }
                }
                assert_eq!(lu.stats.repivots, u64::from(gain == 3.));
                bits.push(lu.stats.min_pivot_ratio.to_bits());
                for transpose in [false, true] {
                    let mut rhs = vec![Z::new(1., -0.); n];
                    rhs[j] = Z::new(-0.3, 1.7);
                    let mut work = vec![Z::default(); n];
                    if transpose {
                        lu.solve_transpose(&mut rhs, &mut work);
                    } else {
                        lu.solve(&mut rhs, &mut work);
                    }
                    bits.extend(rhs.iter().flat_map(|z| [z.re.to_bits(), z.im.to_bits()]));
                }
            }
            Ok(())
        })?;
        Ok(sweeps)
    };
    let baseline = run(1, false)?;
    assert_eq!(baseline, run(20, false)?);
    assert_eq!(baseline, run(1, true)?);
    assert_eq!(baseline, run(20, true)?);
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
