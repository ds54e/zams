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
