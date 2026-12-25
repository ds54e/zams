//! End-to-end comparisons with one-pivot compact products and serial substitution.
use super::*;
use crate::sparse_lu::same_stamp;

fn plans(a: &CscPattern) -> [Arc<Symbolic>; 2] {
    let identity: Vec<_> = (0..a.n).collect();
    let mut scalar = Symbolic::build(a, &identity);
    Arc::get_mut(scalar.compact.as_mut().expect("compact scalar plan"))
        .unwrap()
        .use_scalar();
    let tiled = Symbolic::build(a, &identity);
    assert!(tiled.compact.is_some());
    [Arc::new(scalar), Arc::new(tiled)]
}

// A dense lower triangle and the first row suffice to fill each block.
// Complete just enough upper entries to hold the input nnz fixed even when
// the root alone has more *factor* entries than the entire input.
fn boundary(n: usize, root: usize) -> CscPattern {
    let width = match (n, root) {
        (642, 140) => 26,
        (4096, _) => 12,
        _ => 21,
    };
    let blocks: Vec<_> = (0..n - root)
        .step_by(width)
        .map(|j| j..(j + width).min(n - root))
        .chain(std::iter::once(n - root..n))
        .collect();
    let required = blocks
        .iter()
        .map(|b| {
            let w = b.len();
            w * (w + 1) / 2 + w - 1
        })
        .sum::<usize>();
    let nnz = if n == 642 && root <= 128 {
        14_482
    } else {
        required
    };
    let mut extra = nnz - required;
    let mut a = CscPattern {
        n,
        col_ptr: vec![0],
        row_idx: Vec::new(),
    };
    for block in blocks {
        for j in block.clone() {
            for i in block.clone() {
                if i < j && i != block.start {
                    if extra == 0 {
                        continue;
                    }
                    extra -= 1;
                }
                a.row_idx.push(i);
            }
            a.col_ptr.push(a.row_idx.len());
        }
    }
    assert_eq!(a.row_idx.len(), nnz);
    a
}

fn stamp(a: &CscPattern) -> Vec<f64> {
    (0..a.n)
        .flat_map(|j| {
            a.column(j).map(move |s| {
                if a.row_idx[s] == j {
                    7. + (j % 7) as f64
                } else {
                    ((s * 37 % 101) as f64 - 50.) / 3017.
                }
            })
        })
        .collect()
}

fn compare(lu: &HelixLu, reference: &HelixLu, rhs: &[f64]) {
    let n = rhs.len();
    assert_eq!(lu.symbolic.perm, reference.symbolic.perm);
    assert_eq!(lu.symbolic.row_perm, reference.symbolic.row_perm);
    assert_eq!(
        lu.stats.min_pivot_ratio.to_bits(),
        reference.stats.min_pivot_ratio.to_bits()
    );
    assert_eq!(lu.stats.updated_columns, reference.stats.updated_columns);
    assert_eq!(lu.last_failed_col, reference.last_failed_col);
    assert_eq!(lu.fallback, reference.fallback);
    if lu.fallback {
        let a = &lu.pivoted.as_ref().unwrap().0;
        let b = &reference.pivoted.as_ref().unwrap().0;
        assert_eq!(a.row_perm, b.row_perm);
        assert_eq!(a.symbolic.col_perm, b.symbolic.col_perm);
        assert!(same_stamp(&a.u_diag, &b.u_diag));
        for (x, y) in [(&a.l, &b.l), (&a.u, &b.u)] {
            assert_eq!(x.ptr, y.ptr);
            assert!(x
                .entries
                .iter()
                .map(|(i, v)| (i, v.to_bits()))
                .eq(y.entries.iter().map(|(i, v)| (i, v.to_bits()))));
        }
    } else {
        assert_eq!(lu.rank_warning(n), reference.rank_warning(n));
        for k in 0..n {
            let (x, y) = (lu.column(k), reference.column(k));
            assert_eq!((x.rows, x.diagonal), (y.rows, y.diagonal));
            assert!(same_stamp(x.values, y.values), "L/U column {k}");
        }
    }
    let solve = |f: &HelixLu| {
        let mut b = rhs.to_vec();
        f.solve(&mut b, &mut vec![0.; n]);
        b
    };
    assert!(same_stamp(&solve(lu), &solve(reference)));
}

fn check_refactors(a: &CscPattern, root: Option<usize>) -> Result<()> {
    let [scalar, tiled] = plans(a);
    if let Some(width) = root {
        assert_eq!(tiled.root.len(), width);
    }
    for workers in [1, 4, 8, 20] {
        let mut reference = HelixLu::from_newton_plan(scalar.clone(), 1);
        let mut lu = HelixLu::from_newton_plan(tiled.clone(), workers);
        let mut values = stamp(a);
        let b: Vec<_> = (0..a.n)
            .map(|i| {
                if i % 9 == 0 {
                    -0.
                } else {
                    (i % 31) as f64 - 17.
                }
            })
            .collect();
        reference.factor(&values)?;
        lu.factor(&values)?;
        assert!(!lu.fallback);
        compare(&lu, &reference, &b);
        for k in [63, 64, tiled.root.start, a.n - 1] {
            let j = tiled.perm[k];
            let diag = a.column(j).find(|&s| a.row_idx[s] == j).unwrap();
            values[diag] += 0.125;
            for factor in [&mut lu, &mut reference] {
                factor.update(1, Some(&[j]), |s| values[s])?;
            }
            compare(&lu, &reference, &b);
        }
        assert!(lu.stats.refactor_partial > 0);
        // Also check the shared slot compilation against an independent
        // cold factorization that never reads the compact product map.
        let mut cold = HelixLu::from_newton_plan(scalar.clone(), 1);
        cold.compact = None;
        cold.levels = scalar.new_panels();
        cold.factor(&values)?;
        assert!(!cold.fallback);
        for k in 0..a.n {
            assert!(same_stamp(lu.column(k).values, cold.column(k).values));
        }
    }
    Ok(())
}

#[test]
fn compact_dense_roots_and_partial_updates_match_scalar_bits() -> Result<()> {
    for (n, r) in [
        (200, 47),
        (642, 47),
        (642, 96),
        (642, 128),
        (642, 140),
        (4096, 160),
    ] {
        check_refactors(&boundary(n, r), Some(r))?;
    }
    Ok(())
}

#[test]
fn compact_random_sparse_matches_scalar_bits() -> Result<()> {
    let mut seed = 0x4a37_0005_u64;
    for n in [200, 513, 642, 1024] {
        let mut a = CscPattern {
            n,
            col_ptr: vec![0],
            row_idx: Vec::new(),
        };
        for j in 0..n {
            for i in j.saturating_sub(13)..(j + 14).min(n) {
                seed ^= seed << 13;
                seed ^= seed >> 7;
                seed ^= seed << 17;
                if i.abs_diff(j) <= 1 || seed & 7 == 0 {
                    a.row_idx.push(i);
                }
            }
            a.col_ptr.push(a.row_idx.len());
        }
        check_refactors(&a, None)?;
    }
    Ok(())
}

#[test]
fn unit_csc_load_tracks_each_bit_and_nonfinite_in_every_lane() {
    for len in 1..=12 {
        for i in 0..len {
            for value in [
                -0.,
                f64::from_bits(1),
                f64::MAX,
                f64::NEG_INFINITY,
                f64::from_bits(0x7ff0_0000_0000_0037),
            ] {
                let mut old = vec![0.; len];
                let mut new = old.clone();
                new[i] = value;
                let invalid = !value.is_finite();
                assert_eq!(HelixLu::load_csc_unit(&mut old, &new), (true, invalid));
                assert!(same_stamp(&old, &new));
                assert_eq!(HelixLu::load_csc_unit(&mut old, &new), (false, invalid));
            }
        }
    }
}

#[test]
fn full_then_sparse_refresh_matches_serial_across_worker_counts() -> Result<()> {
    // Couple some leading columns of otherwise independent blocks to
    // row zero. These pivots have off-block work even when U is empty.
    let blocks = boundary(4096, 160);
    let mut a = CscPattern {
        n: blocks.n,
        col_ptr: vec![0],
        row_idx: Vec::new(),
    };
    for j in 0..a.n {
        if j != 0 && j % 48 == 0 {
            a.row_idx.push(0);
        }
        a.row_idx
            .extend_from_slice(&blocks.row_idx[blocks.column(j)]);
        a.col_ptr.push(a.row_idx.len());
    }
    let [scalar, tiled] = plans(&a);
    let mut panels = Symbolic::build(&a, &(0..a.n).collect::<Vec<_>>());
    panels.compact = None;
    let initial = stamp(&a);
    let diag = |j| a.column(j).find(|&s| a.row_idx[s] == j).unwrap();
    let mut full = initial.clone();
    for j in 0..a.n {
        full[diag(j)] += 0.125;
    }
    let dense: Vec<_> = (0..a.n).map(|i| (i % 31) as f64 - 17.5).collect();
    let mut sparse = vec![-0.; a.n];
    sparse[48] = 1.;
    sparse[a.n - 1] = f64::from_bits(1);
    for plan in [tiled, Arc::new(panels)] {
        for workers in [1, 4, 8, 12] {
            let mut reference = HelixLu::from_newton_plan(scalar.clone(), 1);
            let mut lu = HelixLu::from_newton_plan(plan.clone(), workers);
            // The serial reference takes the per-slot reader, bypassing
            // the contiguous CSC loader on both calls.
            reference.update(0, None, |s| initial[s])?;
            reference.update(1, None, |s| full[s])?;
            lu.factor(&initial)?;
            assert_eq!(lu.refactor(&full)?, RefactorStatus::Reused);
            assert_eq!(lu.stats.refactor_full, 1);
            compare(&lu, &reference, &dense);
            let mut next = full.clone();
            for k in [63, 64, plan.root.start] {
                let j = plan.perm[k];
                next[diag(j)] -= 0.25;
                for f in [&mut reference, &mut lu] {
                    f.update(1, Some(&[j]), |s| next[s])?;
                }
                compare(&lu, &reference, &sparse);
            }
            assert!(lu.stats.refactor_partial > 0);
            let mut special = sparse.clone();
            special[37] = f64::from_bits(0x7ff0_0000_0000_0037);
            compare(&lu, &reference, &special);
        }
    }
    Ok(())
}

#[test]
fn compact_weak_pivot_swaps_match_scalar_and_recover() -> Result<()> {
    let a = boundary(642, 47);
    let [scalar, tiled] = plans(&a);
    let k = tiled.root.start + 4;
    for workers in [1, 4, 8, 12, 20] {
        let mut reference = HelixLu::from_newton_plan(scalar.clone(), 1);
        let mut lu = HelixLu::from_newton_plan(tiled.clone(), workers);
        let values = stamp(&a);
        let mut weak = values.clone();
        let mut rhs = vec![-0.; a.n];
        rhs[k] = 1.;
        for j in k..=k + 1 {
            for s in a.column(j) {
                weak[s] = match a.row_idx[s] {
                    i if i == k => 2_f64.powi(-50 - (j - k) as i32),
                    i if i == k + 1 => 1.,
                    _ => -0.,
                };
            }
        }
        for f in [&mut lu, &mut reference] {
            f.factor(&values)?;
            assert_eq!(f.refactor(&weak)?, RefactorStatus::Repivoted);
            assert!(f.fallback);
            assert_eq!(f.last_failed_col, Some(k));
            assert_ne!(f.pivoted.as_ref().unwrap().0.row_perm[k], k);
        }
        compare(&lu, &reference, &rhs);
        lu.factor(&values)?;
        reference.factor(&values)?;
        assert!(!lu.fallback);
        compare(&lu, &reference, &rhs);

        let mut singular = values.clone();
        singular[a.column(k)].fill(0.);
        for f in [&mut lu, &mut reference] {
            assert!(f.refactor(&singular).is_err());
            assert!(!f.is_valid());
            f.factor(&values)?;
        }
        assert!(!lu.fallback);
        compare(&lu, &reference, &rhs);
    }
    Ok(())
}

// cargo test --offline --locked --release -p zams-solve --lib compact_throughput -- --ignored --nocapture
#[test]
#[ignore = "isolated release timing; no wall-clock assertions"]
fn compact_throughput() -> Result<()> {
    use std::{hint::black_box, time::Instant};
    for (n, r) in [(200, 47), (642, 47), (642, 96), (642, 128), (4096, 160)] {
        let a = boundary(n, r);
        let [scalar, tiled] = plans(&a);
        assert_eq!(tiled.root.len(), r);
        let mut factors = [scalar, tiled].map(|p| HelixLu::from_newton_plan(p, 1));
        let values = stamp(&a);
        let mut changed = values.clone();
        for j in 0..n {
            let s = a.column(j).find(|&s| a.row_idx[s] == j).unwrap();
            changed[s] += 0.125;
        }
        let b: Vec<_> = (0..n).map(|i| (i % 17) as f64 - 7.5).collect();
        let mut rhs = b.clone();
        let mut work = vec![0.; n];
        for f in &mut factors {
            f.factor(&values)?;
            f.refactor(&changed)?;
            assert_eq!(f.stats.refactor_full, 1);
        }
        compare(&factors[1], &factors[0], &b);
        // Alternate measurement order. Each refactor changes every
        // diagonal and each solve receives the same unmodified dense RHS.
        let mut times = [[[0.; 9]; 2]; 2];
        for sample in 0..9 {
            for lane in [sample % 2, 1 - sample % 2] {
                let f = &mut factors[lane];
                let start = Instant::now();
                for _ in 0..16 {
                    f.refactor(black_box(&values))?;
                    f.refactor(black_box(&changed))?;
                }
                times[0][lane][sample] = start.elapsed().as_secs_f64() * 1e6 / 32.;
                let start = Instant::now();
                for _ in 0..256 {
                    rhs.copy_from_slice(black_box(&b));
                    f.solve(&mut rhs, &mut work);
                    black_box(&rhs);
                }
                times[1][lane][sample] = start.elapsed().as_secs_f64() * 1e6 / 256.;
            }
        }
        compare(&factors[1], &factors[0], &b);
        for (op, samples) in ["refactor", "solve"].into_iter().zip(times) {
            let [old, new] = samples.map(|mut t| {
                t.sort_by(f64::total_cmp);
                t[4]
            });
            eprintln!(
                "n={n} nnz={} root={r} {op} scalar={old:.3} us compact={new:.3} us speedup={:.3}x",
                a.row_idx.len(),
                old / new
            );
        }
    }
    Ok(())
}
