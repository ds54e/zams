use super::*;

#[test]
fn dominant_step_matches_guarded_lu_under_row_permutation() -> Result<()> {
    for n in 1..=8 {
        let mut a = Matrix::new(n);
        for i in 0..n {
            let col = n - i - 1;
            a.add(i, col, if i % 2 == 0 { 2. } else { -0.5 });
            if n > 1 {
                a.add(i, (col + 1) % n, -0.03125);
            }
        }
        a.freeze();
        let dense = Dense::factor(&a, false)?;
        for b in [vec![-0.; n], (1..=n).map(|i| i as f64).collect()] {
            let mut x = Vec::new();
            let metrics = a.dominant_step(&b, &mut x).unwrap();
            assert_eq!(
                metrics.factor_nnz,
                dense.lu.iter().filter(|&&v| v != 0.).count()
            );
            let expected = dense.solve_into(&b, vec![]);
            assert!(x
                .iter()
                .zip(expected)
                .all(|(v, w)| v.to_bits() == w.to_bits()));
        }
    }
    Ok(())
}

#[test]
fn dominant_step_defers_uncertain_rank_and_pivot_order() {
    let mut x = vec![42.];
    // Dependent and nearly dependent rows, repeated dominant
    // column, tied unscaled pivot, singular row, invalid input.
    for rows in [
        [[1., -1.], [-1., 1.]],
        [[1., -1.], [-1., 1_f64.next_up()]],
        [[1., 0.], [1., 0.125]],
        [[1., 0.], [1., 8.]],
        [[1., 0.], [0., 0.]],
        [[1., f64::NAN], [0., 1.]],
    ] {
        let mut a = Matrix::new(2);
        for (i, row) in rows.into_iter().enumerate() {
            for (j, value) in row.into_iter().enumerate() {
                a.add(i, j, value);
            }
        }
        assert!(a.dominant_step(&[0., 0.], &mut x).is_none());
        assert_eq!(x, [42.]);
    }
}

#[test]
fn dense_tied_last_pivot_replays_after_scratch_reuse() -> Result<()> {
    let n = DENSE_MAX;
    let mut a = Matrix::new(n);
    for i in 0..n {
        a.add(i, i, 1.);
    }
    a.add(1, 0, -1.);
    a.add(2, 0, 1.);
    a.add(0, 1, 1.);
    a.add(0, 2, -1.);
    let mut b = vec![-0.; n];
    b[0] = 1.;
    let apply = |f: &Dense| {
        assert_eq!(f.piv[0], 2);
        f.solve_into(&b, vec![])
            .into_iter()
            .map(f64::to_bits)
            .collect::<Vec<_>>()
    };
    let mut f = Dense::factor(&a, false)?;
    let expected = apply(&f);
    f.refactor(&a, DenseOrder::Guarded)?;
    assert_eq!(apply(&f), expected);
    let fresh = f.factor_ordered(&a, DenseOrder::Guarded)?;
    assert_eq!(apply(&fresh), expected);
    Ok(())
}

fn constrained_solution_markowitz(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    columns: usize,
    required: std::ops::Range<usize>,
    verify: bool,
) -> Result<Vec<f64>> {
    let x = solve_constraints(
        equations,
        columns,
        required.clone(),
        verify,
        None,
        eliminate_markowitz,
    )?;
    Ok(x[required].to_vec())
}

// Keep the original map-based solver as a bitwise reference.
fn reference_constrained_solution(
    mut equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    columns: usize,
    required: std::ops::Range<usize>,
    verify: bool,
) -> Result<Vec<f64>> {
    // Structural zeros must not hide one-variable equations.
    for (row, _, _) in &mut equations {
        row.retain(|_, v| *v != 0.);
    }
    // Redundant nonlinear constraints need only agree at the root. Intermediate
    // Newton tangents can intersect different right-hand sides.
    let original = verify.then(|| equations.clone());
    // Allow one epsilon per cancelling term. A wider band can erase
    // a resolved unit difference between coefficients near 2^50.
    const ROUND_OFF: f64 = f64::EPSILON;
    let mut pivots = vec![];
    let mut free = vec![Vec::<(usize, f64)>::new(); columns];
    for (j, dependencies) in free.iter_mut().enumerate() {
        let start = pivots.len();
        let p = equations[start..]
            .iter()
            .enumerate()
            .filter_map(|(i, (r, _, _))| {
                // A one-variable constraint fixes this state exactly. Pivot
                // it before a larger KCL coefficient, or back substitution
                // can recover a zero charge by cancelling noisy currents.
                r.get(&j).map(|v| (start + i, r.len() == 1, v.abs()))
            })
            .max_by(|a, b| a.1.cmp(&b.1).then_with(|| a.2.total_cmp(&b.2)));
        let Some((p, _, _)) = p else {
            dependencies.push((j, 1.));
            continue;
        };
        equations.swap(start, p);
        let (head, rest) = equations.split_at_mut(start + 1);
        let (r, b, _) = &head[start];
        let d = r[&j];
        pivot(d)?;
        for (other, rhs, _) in rest {
            if let Some(v) = other.remove(&j) {
                let m = v / d;
                *rhs -= m * b;
                for (&k, &a) in r.range(j + 1..) {
                    let old = other.get(&k).copied().unwrap_or(0.);
                    let z = old - m * a;
                    if z.abs() <= 2. * ROUND_OFF * old.abs() {
                        other.remove(&k);
                    } else {
                        other.insert(k, z);
                    }
                }
            }
        }
        pivots.push(j);
    }
    let mut x = vec![0.; columns];
    // Track the coefficient of each free variable. A state may depend on
    // several slopes whose free parts cancel (e.g. the shared flux rate
    // of perfectly coupled windings), even though neither slope is unique.
    for (i, &j) in pivots.iter().enumerate().rev() {
        let (r, b, _) = &equations[i];
        let mut coefficients = BTreeMap::new();
        for (&k, &v) in r.range(j + 1..) {
            for &(gauge, weight) in &free[k] {
                let (sum, scale) = coefficients.entry(gauge).or_insert((0., 0.));
                *sum -= v * weight;
                *scale += (v * weight).abs();
            }
        }
        for (gauge, (sum, scale)) in coefficients {
            if !scale.is_finite() {
                return Err(error("non-finite constraint coefficient"));
            }
            if sum.abs() > ROUND_OFF * scale {
                free[j].push((gauge, sum / r[&j]));
            }
        }
        x[j] = (b - r.range(j + 1..).map(|(&k, v)| x[k] * v).sum::<f64>()) / r[&j];
    }
    if free[required.clone()].iter().any(|f| !f.is_empty()) {
        return Err(error("underdetermined jump state"));
    }
    for (r, b, absolute_floor) in original.into_iter().flatten() {
        let residual = r.iter().map(|(&i, v)| v * x[i]).sum::<f64>() - b;
        let scale = b.abs() + r.iter().map(|(&i, v)| (v * x[i]).abs()).sum::<f64>();
        if !residual.is_finite() || residual.abs() > absolute_floor + 1e-10 * scale.max(1e-30) {
            return Err(error("incompatible charge and algebraic constraints"));
        }
    }
    x.copy_within(required.clone(), 0);
    x.truncate(required.len());
    Ok(x)
}

fn check_constraints(
    equations: Vec<(BTreeMap<usize, f64>, f64, f64)>,
    columns: usize,
    required: std::ops::Range<usize>,
    verify: bool,
) -> Result<Vec<f64>> {
    let expected =
        reference_constrained_solution(equations.clone(), columns, required.clone(), verify);
    let bits = |x: Vec<f64>| x.into_iter().map(f64::to_bits).collect::<Vec<_>>();
    let markowitz =
        || constrained_solution_markowitz(equations.clone(), columns, required.clone(), verify);
    let first = markowitz();
    assert_eq!(first.clone().map(bits), markowitz().map(bits));
    match (&first, &expected) {
        (Ok(x), Ok(reference)) => {
            assert_eq!(x.len(), reference.len());
            for (a, b) in x.iter().zip(reference) {
                assert!((a - b).abs() < 1e-12, "{a} vs {b}");
            }
        }
        _ => assert_eq!(first, expected),
    }
    let actual = constrained_solution(equations, columns, required, verify);
    assert_eq!(actual.clone().map(bits), expected.map(bits));
    actual
}

#[test]
fn jump_rechecks_only_designated_kcl_rows_after_strict_verification() -> Result<()> {
    // The zero row has a tiny residual, independent of the pivot order.
    let equations = vec![
        (BTreeMap::from([(0, 1.)]), 1., 1e-26),
        (BTreeMap::new(), 1.6e-20, 1e-26),
    ];
    for (rows, abstol) in [(&[][..], 1e-12), (&[0], 1e-12), (&[1], 1e-21)] {
        assert!(jump_state_and_rates(
            equations.clone(),
            1,
            true,
            rows,
            abstol,
            1e-6,
            JumpSolve::Strict
        )
        .is_err());
    }
    let x = jump_state_and_rates(
        equations.clone(),
        1,
        true,
        &[1],
        1e-12,
        1e-6,
        JumpSolve::Strict,
    )?;
    assert_eq!(x, [1., 0.]);
    assert!(constrained_state_and_rates(equations, 1, true).is_err());
    Ok(())
}

#[test]
fn jump_rejects_high_impedance_kcl_conflicts() {
    // The first row fixes x = 0, but the weak shunt requires x = sep.
    // Both conflicts produce only 1 pA of residual current.
    for (g, sep) in [(1e-12, 1.), (1e-9, 1e-3)] {
        let equations = vec![
            (BTreeMap::from([(0, 1.)]), 0., 1e-26),
            (BTreeMap::from([(0, g)]), g * sep, 1e-26),
        ];
        assert!(
            jump_state_and_rates(equations, 1, true, &[1], 1e-12, 1e-6, JumpSolve::Strict).is_err(),
            "g={g}, sep={sep}"
        );
    }
}

#[test]
fn jump_kcl_cap_uses_voltage_tolerance_and_only_state_columns() {
    let solve = |g: f64, residual, vntol, mode| {
        let equations = vec![
            (BTreeMap::from([(0, 1.)]), 0., 1e-26),
            (BTreeMap::from([(1, 1.)]), 0., 1e-26),
            (BTreeMap::from([(0, -g), (1, 1e-3)]), residual, 1e-26),
        ];
        jump_state_and_rates(equations, 1, true, &[2], 1e-12, vntol, mode)
    };
    for mode in [JumpSolve::Strict, JumpSolve::Refined] {
        assert!(solve(1e-12, 1.6e-20, 1e-6, mode).is_ok());
        assert!(solve(1e-12, 2e-18, 1e-6, mode).is_err());
        assert!(solve(1e-12, 2e-18, 3e-6, mode).is_ok());
    }
    // With two conflicting singleton rate equations, the ordered
    // pivot fixes the rate at zero and leaves the residual on KCL.
    assert!(solve(0., 1e-13, 1e-6, JumpSolve::Strict).is_ok());
}

#[test]
fn jump_current_floor_never_displaces_a_strict_retry() -> Result<()> {
    // The first pass finds y = 1. Its residual would fit the KCL floor,
    // but the alternate pivot order finds y = 2 within strict tolerances.
    let equations = vec![
        (BTreeMap::from([(0, 1.)]), 1., 0.),
        (BTreeMap::from([(0, 1.), (1, 1.)]), 2., 1.),
        (BTreeMap::from([(1, 2.), (2, 1.)]), 4., 0.),
        (BTreeMap::from([(1, 4.), (2, 1.)]), 8., 0.),
    ];
    for verify in [false, true] {
        let strict = constrained_state_and_rates(equations.clone(), 3, verify)?;
        assert_eq!(strict[1], 2.);
        let jump = jump_state_and_rates(
            equations.clone(),
            3,
            verify,
            &[2, 3],
            10.,
            10.,
            JumpSolve::Strict,
        )?;
        assert_eq!(jump, strict);
    }
    Ok(())
}

#[test]
fn refined_jump_recovers_a_dropped_rate_after_strict_success() -> Result<()> {
    // x0 = 0 leaves a 1 fF coefficient next to a 1 S conductance.
    // Another rate can absorb the error, so the state remains unique.
    let n = 33;
    let mut equations: Vec<_> = (0..n)
        .map(|i| (BTreeMap::from([(i, 1.)]), 0., 0.))
        .collect();
    equations.push((BTreeMap::from([(0, 1.), (n, 1e-15)]), 2e-15, 0.));
    equations.push((BTreeMap::from([(n, 1.), (n + 1, 1.)]), 3., 0.));
    let strict = jump_state_and_rates(
        equations.clone(),
        n,
        false,
        &[],
        1e-12,
        1e-6,
        JumpSolve::Strict,
    )?;
    assert_ne!(strict[n], 2.);
    let refined = jump_state_and_rates(equations, n, true, &[], 1e-12, 1e-6, JumpSolve::Refined)?;
    assert_eq!((refined[n], refined[n + 1]), (2., 1.));
    Ok(())
}

#[test]
fn jump_recovers_small_capacitance_and_restores_rate_units() -> Result<()> {
    // Fix x0, leaving only 1e-16 * x0' in the second row. The third
    // row prevents ordinary column scaling from protecting that pivot.
    let n = 33;
    let mut equations = vec![
        (BTreeMap::from([(0, 1.)]), 0., 0.),
        (BTreeMap::from([(0, 1e3), (n, 1e-16)]), 2e-16, 0.),
        (BTreeMap::from([(1, 1.), (n, 1.)]), 3., 0.),
    ];
    equations.extend((2..n).map(|i| (BTreeMap::from([(i, 1.)]), 0., 0.)));
    assert_eq!(
        constrained_state_and_rates(equations.clone(), n, true).unwrap_err(),
        error("underdetermined jump state")
    );
    for verify in [false, true] {
        let x = jump_state_and_rates(
            equations.clone(),
            n,
            verify,
            &[],
            1e-12,
            1e-6,
            JumpSolve::Strict,
        )?;
        assert_eq!((x[1], x[n]), (1., 2.));
    }
    Ok(())
}

#[test]
fn constraint_rejects_out_of_bounds_columns_before_elimination() {
    for columns in [64, 65] {
        for verify in [false, true] {
            let equations = vec![(BTreeMap::from([(0, 1.), (columns, -1.)]), 0., 0.)];
            assert_eq!(
                constrained_solution(equations, columns, 0..1, verify).unwrap_err(),
                error("constraint column out of bounds")
            );
        }
    }
}

#[test]
fn constraint_newton_retry_minimizes_worst_normalized_residual() -> Result<()> {
    // Eliminating x creates y = 1. The retry instead solves the last
    // two rows for y = 2. Both answers violate at least one equation.
    for columns in [64, 65] {
        for (floor_y, floor_z, expected) in [(0.01, 0., 2.), (0., 0.01, 1.)] {
            let equations = vec![
                (BTreeMap::from([(0, 1.)]), 1., 0.),
                (BTreeMap::from([(0, 1.), (1, 1.)]), 2., floor_y),
                (BTreeMap::from([(1, 2.), (2, 1.)]), 4., floor_z),
                (BTreeMap::from([(1, 4.), (2, 1.)]), 8., floor_z),
            ];
            assert_eq!(
                constrained_solution(equations.clone(), columns, 1..2, false)?,
                [expected]
            );
            assert_eq!(
                constrained_solution(equations, columns, 1..2, true).unwrap_err(),
                error("incompatible charge and algebraic constraints")
            );
        }
    }
    Ok(())
}

#[test]
fn constraint_pivots_preserve_singletons_signed_zero_and_slot_ties() -> Result<()> {
    let equations = vec![
        (BTreeMap::from([(0, 1e4), (1, -1.)]), 1., 0.),
        (BTreeMap::from([(0, 1.), (1, -0.), (2, 0.)]), 1e-20, 0.),
        (BTreeMap::from([(2, -2.)]), 0., 0.),
    ];
    for x in [
        check_constraints(equations.clone(), 3, 0..3, true)?,
        constrained_solution_markowitz(equations, 3, 0..3, true)?,
    ] {
        assert_eq!(x[0].to_bits(), 1e-20_f64.to_bits());
        assert_eq!(x[2].to_bits(), (-0.0_f64).to_bits());
    }

    // The column 0 swap puts row 0 last. Pivoting row 1 instead
    // would recover x[1] as 7 * 0.2 - 1, with different low bits.
    let equations = vec![
        (BTreeMap::from([(1, 1.), (2, 3.)]), 1., 0.),
        (BTreeMap::from([(1, -1.), (2, 7.)]), 1., 0.),
        (BTreeMap::from([(0, 1.)]), 4., 0.),
    ];
    for columns in [3, 64] {
        let x = check_constraints(equations.clone(), columns, 1..3, true)?;
        assert_eq!(x[0].to_bits(), (1.0_f64 - 3. * 0.2).to_bits());
    }
    let x = constrained_solution(equations.clone(), 65, 1..3, true)?;
    assert_eq!(
        x,
        constrained_solution_markowitz(equations, 65, 1..3, true)?
    );
    Ok(())
}

#[test]
fn constraint_fill_and_reinsertion_eliminate_each_row_once() -> Result<()> {
    // In row 0, pivot 0 cancels column 2, then pivot 1 restores it
    // and introduces column 3. The singleton pivot 2 must update row
    // 0 only once, leaving the only remaining entry in column 3.
    let equations = vec![
        (BTreeMap::from([(0, 1.), (1, 1.), (2, 1.)]), 6., 0.),
        (BTreeMap::from([(0, 2.), (2, 2.)]), 8., 0.),
        (BTreeMap::from([(1, 2.), (2, 2.), (3, 2.)]), 18., 0.),
        (BTreeMap::from([(2, 1.)]), 3., 0.),
        // This cancellation leaves a stale entry for an empty row.
        (BTreeMap::from([(0, 1.), (2, 1.)]), 4., 0.),
    ];
    for verify in [false, true] {
        let x = check_constraints(equations.clone(), 4, 0..4, verify)?;
        assert_eq!(x, [1., 2., 3., 4.]);
    }
    Ok(())
}

#[test]
fn constraint_markowitz_reinserts_cancelled_entry() -> Result<()> {
    // With no initial singletons, the first two pivots cancel and
    // reinsert (3, 2). The third pivot must visit row 3 exactly once.
    let equations = vec![
        (BTreeMap::from([(0, 1.), (2, 1.)]), 4., 0.),
        (BTreeMap::from([(1, 1.), (2, 1.)]), 5., 0.),
        (BTreeMap::from([(2, 1.), (3, 1.)]), 7., 0.),
        (
            BTreeMap::from([(0, 1.), (1, 1.), (2, 1.), (3, 1.)]),
            10.,
            0.,
        ),
    ];
    let (mut rows, col_rows) = compact_constraints(equations.clone(), 4);
    let mut state = Markowitz::new(&rows, col_rows);
    let pivots = state.eliminate(&mut rows)?;
    assert_eq!(&pivots[..3], &[(0, 0, 1.), (1, 1, 1.), (2, 2, 1.)]);
    assert_eq!(state.col_deg, [0; 4]);
    assert_eq!(
        check_constraints(equations, 4, 0..4, true)?,
        [1., 2., 3., 4.]
    );
    Ok(())
}

#[test]
fn constraint_markowitz_preserves_unit_differences_in_large_slopes() {
    let m = 2_f64.powi(50);
    // In both systems the unit difference leaves x dependent on a free slope.
    for equations in [
        vec![
            (BTreeMap::from([(0, 8.), (1, m), (2, m + 1.)]), 8., 0.),
            (BTreeMap::from([(1, m), (2, m)]), 0., 0.),
        ],
        vec![
            (BTreeMap::from([(0, 1024.), (1, 1.), (2, m)]), 3., 0.),
            (BTreeMap::from([(0, 2048.), (1, 1.), (2, m + 1.)]), 5., 0.),
        ],
    ] {
        assert_eq!(
            check_constraints(equations, 80, 0..1, true).unwrap_err(),
            error("underdetermined jump state")
        );
    }
}

#[test]
fn constraint_markowitz_rejects_roundoff_pivot_in_dependent_block() {
    let equations = [[3., -1., -2.], [4., -1., -3.], [3., -2., -1.]]
        .into_iter()
        .map(|row| (row.into_iter().enumerate().collect(), 0., 0.))
        .collect();
    // The common offset is free. Only the three block columns are required.
    assert_eq!(
        check_constraints(equations, 80, 0..3, true).unwrap_err(),
        error("underdetermined jump state")
    );
}

#[test]
fn constraint_markowitz_retires_a_cancelled_row_before_its_singleton_pivot() -> Result<()> {
    // This difference survives the entry cutoff but the whole row
    // has fallen below the threshold relative to its initial norm.
    let equations = vec![
        (BTreeMap::from([(0, 1.), (1, 1.)]), 0., 0.),
        (BTreeMap::from([(0, 1.), (1, 1. + 8. * ROUND_OFF)]), 0., 0.),
    ];
    let (mut rows, col_rows) = compact_constraints(equations, 2);
    let mut state = Markowitz::new(&rows, col_rows);
    assert_eq!(state.eliminate(&mut rows)?, [(0, 0, 1.)]);
    assert_eq!(state.active_row, [false, false]);
    assert_eq!(state.active_col, [false, true]);
    assert_eq!(state.col_deg, [0, 0]);
    Ok(())
}

#[test]
fn constraint_markowitz_rejects_weak_leaves_and_pivots() -> Result<()> {
    let tiny = 2_f64.powi(-44);
    let mut equations = vec![(BTreeMap::from([(0, tiny), (1, 1.)]), 2. + tiny, 0.)];
    // The only singleton column is too weak to peel.
    equations.push((BTreeMap::from([(1, 1.), (2, 1.)]), 5., 0.));
    equations.push((BTreeMap::from([(1, 1.), (2, -1.)]), -1., 0.));
    let (rows, col_rows) = compact_constraints(equations.clone(), 3);
    assert_eq!(
        Markowitz::new(&rows, col_rows).select(&rows),
        Some((1, 2, 1.))
    );
    assert_eq!(check_constraints(equations, 3, 0..3, true)?, [1., 2., 3.]);

    // Near-singular block with equal structural scores. Pivot on
    // column 1 first and recover the small difference exactly.
    let equations = vec![
        (BTreeMap::from([(0, tiny), (1, 1.)]), 2. + tiny, 0.),
        (
            BTreeMap::from([(0, 2. * tiny), (1, 1.)]),
            2. + 2. * tiny,
            0.,
        ),
    ];
    let (rows, col_rows) = compact_constraints(equations.clone(), 2);
    assert_eq!(
        Markowitz::new(&rows, col_rows).select(&rows),
        Some((0, 1, 1.))
    );
    assert_eq!(check_constraints(equations, 2, 0..2, true)?, [1., 2.]);
    Ok(())
}

#[test]
fn constraint_gauges_and_verification_match_reference() -> Result<()> {
    // Two free gauges cancel in x[0], but x[1] still depends on both.
    let gauges = vec![
        (
            BTreeMap::from([(0, 1.), (1, -1.), (2, -2.), (3, 3.)]),
            0.,
            0.,
        ),
        (BTreeMap::from([(1, 1.), (2, 2.), (3, -3.)]), 5., 0.),
    ];
    assert_eq!(check_constraints(gauges.clone(), 4, 0..1, true)?, [5.]);
    assert_eq!(
        check_constraints(gauges, 4, 1..2, false).unwrap_err(),
        error("underdetermined jump state")
    );
    let mut conflicting = vec![
        (BTreeMap::from([(0, 1.)]), 1., 0.),
        (BTreeMap::from([(0, 1.)]), 2., 0.),
    ];
    assert_eq!(
        check_constraints(conflicting.clone(), 1, 0..1, true).unwrap_err(),
        error("incompatible charge and algebraic constraints")
    );
    assert_eq!(
        check_constraints(conflicting.clone(), 1, 0..1, false)?,
        [2.]
    );
    conflicting[0].2 = 1.;
    assert_eq!(check_constraints(conflicting, 1, 0..1, true)?, [2.]);
    Ok(())
}

#[test]
fn constraint_independent_solves_match_reference_at_one_and_twenty_workers() -> Result<()> {
    // Dispatch independent systems through the worker pool. Rotate
    // the rows to exercise different pivot swaps with the same sparsity.
    let run = |workers| -> Result<_> {
        let mut results = vec![Vec::new(); 40];
        parallel(&mut results, workers, 1, |i, bits| {
            let n = 23;
            let mut equations = Vec::new();
            for j in 0..n {
                let row = BTreeMap::from([
                    (j, 4.5),
                    ((j + 1) % n, -1.1),
                    ((j + 7) % n, 0.3),
                    ((j + 13) % n, -0.5),
                ]);
                equations.push((row, (i + j + 1) as f64 / 7., 0.));
            }
            equations.rotate_left(i % n);
            let x = check_constraints(equations, n, 0..n, true)?;
            *bits = x.into_iter().map(f64::to_bits).collect();
            Ok(())
        })?;
        Ok(results)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn constraint_sparse_rectangular_8000_columns() -> Result<()> {
    // Each column has just three incident rows, even though a full
    // scan would visit thousands of unrelated equations per pivot.
    let columns = 8000;
    let half = columns / 2;
    let mut equations = Vec::with_capacity(3 * half);
    for j in 0..half {
        let k = j + half;
        equations.push((BTreeMap::from([(j, 2.), (k, 1.)]), 4., 0.));
        equations.push((BTreeMap::from([(j, 1.), (k, -1.)]), -1., 0.));
        equations.push((BTreeMap::from([(j, 1.), (k, 0.5)]), 2., 0.));
    }
    let x = constrained_solution(equations, columns, 0..columns, true)?;
    assert_eq!(x.len(), columns);
    assert!(x[..half].iter().all(|&v| v == 1.));
    assert!(x[half..].iter().all(|&v| v == 2.));
    Ok(())
}

#[test]
fn constraint_markowitz_capacitive_dac_hubs() -> Result<()> {
    let columns = 20_000;
    let mut cap = Matrix::new(columns);
    for j in 0..columns {
        cap.add(j, j, 2.);
    }
    let mut couple = |a, b, c: f64| {
        cap.add(a, a, c);
        cap.add(b, b, c);
        cap.add(a, b, -c);
        cap.add(b, a, -c);
    };
    couple(0, 1, 0.5);
    // Each hub drives 1000 leaf pairs. Cross-couple the two banks
    // and extend the leaves with short chains of parasitic nodes.
    for i in 0..1000 {
        let a = 2 + 4 * i;
        couple(0, a, 1.);
        couple(a, a + 1, 0.5);
        couple(1, a + 2, 1.);
        couple(a + 2, a + 3, 0.5);
        couple(a + 1, a + 3, 0.25);
    }
    for j in 4002..columns {
        couple(j - 4000, j, 0.25);
    }
    let expected: Vec<_> = (0..columns).map(|j| (j % 31) as f64 / 16. - 1.).collect();
    let equations: Vec<_> = cap
        .rows()
        .zip(cap.product(&expected))
        .map(|(row, b)| (row.iter().copied().collect(), b, 1e-12))
        .collect();
    let (mut rows, col_rows) = compact_constraints(equations.clone(), columns);
    assert!(col_rows[0].len() > 1000 && col_rows[1].len() > 1000);
    let pivots = Markowitz::new(&rows, col_rows).eliminate(&mut rows)?;
    assert_eq!(pivots.len(), columns);
    let total_entries_remaining: usize = rows.iter().map(|r| r.0.len()).sum();
    assert!(
        total_entries_remaining < 200_000,
        "{total_entries_remaining}"
    );
    let retained_slots: usize = rows.iter().map(|r| r.0.capacity()).sum();
    assert!(retained_slots < 400_000, "{retained_slots}");
    let x = constrained_solution(equations, columns, 0..columns, true)?;
    assert_eq!(x.len(), columns);
    let max_abs_err = x
        .iter()
        .zip(expected)
        .map(|(a, b)| (a - b).abs())
        .fold(0_f64, f64::max);
    assert!(max_abs_err < 1e-10, "{max_abs_err}");
    Ok(())
}

#[test]
fn jump_requires_unique_states_but_allows_free_slopes() -> Result<()> {
    // x = u + 2v and u + 2v = 3 fix x without fixing u or v.
    let solve = |weight: f64| {
        check_constraints(
            vec![
                (BTreeMap::from([(0, 1.), (1, -1.), (2, -weight)]), 0., 0.),
                (BTreeMap::from([(1, 1.), (2, 2.)]), 3., 0.),
            ],
            3,
            0..1,
            true,
        )
    };
    assert_eq!(solve(2.)?, [3.]);
    assert!(solve(2.001).is_err());
    Ok(())
}

#[test]
fn jump_keeps_unit_dependence_next_to_large_slope_coefficients() -> Result<()> {
    let m = 2_f64.powi(50);
    for delta in [0., 1.] {
        // Both systems leave x = 3 + delta*v with v free. The first
        // subtracts the large terms in back substitution, the second
        // during elimination of u.
        let back = check_constraints(
            vec![
                (BTreeMap::from([(0, 1.), (1, -1.), (2, -m - delta)]), 0., 0.),
                (BTreeMap::from([(1, 1.), (2, m)]), 3., 0.),
            ],
            3,
            0..1,
            true,
        );
        let forward = check_constraints(
            vec![
                (BTreeMap::from([(0, 1.), (1, 1.), (2, m)]), 3., 0.),
                (BTreeMap::from([(0, 1.), (2, m + delta)]), 0., 0.),
            ],
            3,
            1..2,
            true,
        );
        for result in [back, forward] {
            if delta == 0. {
                assert_eq!(result?, [3.]);
            } else {
                assert!(result.unwrap_err().to_string().contains("underdetermined"));
            }
        }
    }
    Ok(())
}

fn assert_inconsistent<const N: usize>(rows: [[f64; N]; N], b: [f64; N]) {
    let mut a = Matrix::new(N);
    for (i, row) in rows.iter().enumerate() {
        for (j, &v) in row.iter().enumerate() {
            a.add(i, j, v);
        }
    }
    a.freeze();
    let csc = Csc::from(&a);
    use crate::sparse_lu::{GpLu, SparseLuBackend};
    let pattern = CscPattern::from_matrix(&a).unwrap().pattern;
    let mut lu = GpLu::analyze(&pattern).unwrap();
    if lu.factor(&csc.values).is_ok() {
        let eta = lu.solve_with_refinement(
            &pattern,
            &csc.values,
            &b,
            &mut [0.; N],
            &mut [0.; N],
            &mut [0.; N],
        );
        assert!(eta.is_infinite());
    }
    for workers in [1, 20] {
        for (backend, scaled) in [
            (Backend::Auto, false),
            (Backend::Auto, true),
            (Backend::Sparse, true),
        ] {
            let err = Factorization::with_pivoting(&a, &backend, workers, scaled)
                .and_then(|mut f| f.solve(&a, &b))
                .unwrap_err();
            assert!(err.to_string().contains("singular"), "{backend:?}: {err}");
        }
        let mut f = SparseFactor::analyze(&a).unwrap();
        let err = f
            .factor_csc(&csc.values)
            .and_then(|()| f.solve_csc(&a, &csc.values, &b, workers))
            .unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");
    }
}

#[test]
fn many_opposite_leaf_updates_trigger_both_star_checks() -> Result<()> {
    let mut a = Matrix::new(33);
    let tiny = 2_f64.powi(-39);
    a.add(0, 0, tiny);
    for i in 1..33 {
        a.add(i, i, 1.);
        a.add(0, i, 1.);
        a.add(i, 0, if i <= 16 { 1. } else { -1. });
    }
    assert!(tiny > rank_threshold(a.dim()));
    let direct = Lu::new(&a, true)?;
    assert!(matches!(direct, Lu::Star(_)) && direct.rank_warning(a.dim()));
    for num_workers in [1, 20] {
        let f = Factorization::new(
            &a,
            &Backend::Schur {
                border: vec![0],
                num_workers,
            },
        )?;
        let Factors::Star(star) = f.factors else {
            panic!("expected a Schur star")
        };
        assert!(star.pivot.abs() <= rank_threshold(a.dim()) * star.rail_scale);
    }
    Ok(())
}

#[test]
fn star_tracks_cancellation_inside_a_port() -> Result<()> {
    let mut a = Matrix::new(3);
    a.add(0, 0, f64::EPSILON);
    a.add(0, 1, 1.);
    for j in 0..3 {
        a.add(1, j, 1.);
    }
    a.add(2, 0, 1.);
    a.add(2, 2, 1.);
    let f = Factorization::new(
        &a,
        &Backend::Schur {
            border: vec![0],
            num_workers: 20,
        },
    )?;
    let Factors::Star(star) = f.factors else {
        panic!("expected a Schur star");
    };
    assert_eq!(star.aggregates[0].value, 0.);
    assert!(star.rail_scale >= 2.);
    Ok(())
}

#[test]
fn bordered_detects_cancelled_column_with_intact_rows() -> Result<()> {
    // Eliminating node 2 leaves [[tiny, 1], [0, 2]]. Both rows and
    // the small interface LU clear their individual rank screens.
    let mut a = Matrix::new(64);
    let tiny = 2_f64.powi(-41);
    a.add(0, 0, 1. + tiny);
    a.add(0, 1, 1.);
    a.add(1, 0, 1.);
    a.add(1, 1, 2.);
    a.add(0, 2, 1.);
    a.add(1, 2, 1.);
    a.add(2, 0, 1.);
    for i in 2..a.dim() {
        a.add(i, i, 1.);
    }
    for num_workers in [1, 20] {
        let f = Factorization::new(
            &a,
            &Backend::Schur {
                border: vec![0, 1],
                num_workers,
            },
        )?;
        let Factors::Bordered(f) = f.factors else {
            panic!("expected a bordered factor")
        };
        assert!(!f.interface.rank_warning(f.border.len()));
        assert!(f.rank_warning);
    }
    Ok(())
}

fn weakly_grounded_pair_with_load() -> Matrix {
    let mut a = Matrix::new(3);
    a.add(0, 0, 3.);
    a.add(0, 1, -3.);
    a.add(1, 0, -3.);
    a.add(1, 1, 3. + 2_f64.powi(-51));
    a.add(2, 0, -1.);
    a.add(2, 2, 1.);
    a.freeze();
    a
}

#[test]
fn one_way_load_prevents_weak_reference_exemption() -> Result<()> {
    let a = weakly_grounded_pair_with_load();
    let b = [1., -1., 0.];
    // A common shift can satisfy the load and still pass the residual check.
    let mut shifted = [0.5, 1. / 6., 0.5];
    assert!(a.backward_error(&shifted, &b) <= f64::EPSILON);
    let err = verify_live(&a, &b, &mut shifted).unwrap_err();
    assert!(err.to_string().contains("singular"), "{err}");

    let run = |workers| -> Result<_> {
        let mut errors = Vec::new();
        let schur = (0..a.dim()).map(|i| Backend::Schur {
            border: vec![i],
            num_workers: workers,
        });
        for backend in [Backend::Auto, Backend::Sparse].into_iter().chain(schur) {
            let mut f = Factorization::with_workers(&a, &backend, workers)?;
            let err = f.solve(&a, &b).unwrap_err();
            assert!(err.to_string().contains("singular"), "{backend:?}: {err}");
            errors.push(err.to_string());
        }
        Ok(errors)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn reference_restoration_tracks_live_csc_couplings() -> Result<()> {
    let a = weakly_grounded_pair_with_load();
    let b = [1., -1., 0.];
    let run = |workers| -> Result<_> {
        let mut f = SparseFactor::analyze(&a)?;
        let mut values = Csc::from(&a).values;
        let load = f.csr_to_csc()[a.slot(2, 0)];
        values[load] = 0.;
        f.factor_csc(&values)?;
        let isolated = f.solve_csc(&a, &values, &b, workers)?;
        assert!((isolated[0] - 1. / 3.).abs() <= f64::EPSILON);
        assert_eq!(isolated[1..], [0., 0.]);

        values[load] = -1.;
        f.refactor_csc(&values)?;
        let err = f.solve_csc(&a, &values, &b, workers).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");

        // With a strong shunt the same load needs no rank exemption.
        values[f.csr_to_csc()[a.slot(1, 1)]] = 4.;
        f.refactor_csc(&values)?;
        let loaded = f.solve_csc(&a, &values, &b, workers)?;
        for (&v, expected) in loaded.iter().zip([1. / 3., 0., 1. / 3.]) {
            assert!((v - expected).abs() <= f64::EPSILON, "{loaded:?}");
        }
        Ok(isolated
            .into_iter()
            .chain(loaded)
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

fn weak_pair_with_padding(n: usize, connect: bool) -> (Matrix, Vec<f64>) {
    let mut a = Matrix::new(n);
    let mut b = vec![1.; n];
    b[..3].copy_from_slice(&[0.7, -0.7, 0.3]);
    let t = 1e-9;
    a.add(0, 0, 3. + t);
    a.add(0, 1, -3.);
    a.add(1, 0, -3.);
    a.add(1, 1, 3.);
    a.add(0, 2, -t);
    a.add(2, 0, -t);
    a.add(2, 2, 1. + t);
    for i in 3..n {
        a.add(i, i, 1.);
        if connect {
            // Keep the 1 V loads in the same BTF block at fixed bias.
            a.add(i, i, 0.125);
            a.add(i, 2, -0.125);
            a.add(2, i, -0.125);
            a.add(2, 2, 0.125);
            b[i] += 0.125 * 0.7;
            b[2] -= 0.125 * 0.7;
        }
    }
    a.freeze();
    (a, b)
}

#[test]
fn weak_tie_rank_is_independent_of_disconnected_padding() -> Result<()> {
    let (a, b) = weak_pair_with_padding(4096, false);
    let run = |workers| -> Result<_> {
        let mut f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
        let x = f.solve_checked(&a, &b)?.0;
        for (&v, expected) in x.iter().zip([0.3, 1. / 15., 0.3]) {
            assert!((v - expected).abs() < 1e-7, "{v}");
        }
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

fn permuted_weak_tie(p: [usize; 4], t: f64, s: f64) -> Matrix {
    let original = weak_tie_matrix(t, s);
    let mut a = Matrix::new(4);
    for (i, &row) in p.iter().enumerate() {
        for (j, &col) in p.iter().enumerate() {
            a.add(i, j, original.get(row, col));
        }
    }
    a.freeze();
    a
}

fn all_orders() -> impl Iterator<Item = [usize; 4]> {
    (0..4).flat_map(|i| {
        (0..4).filter(move |&j| j != i).flat_map(move |j| {
            (0..4)
                .filter(move |&k| k != i && k != j)
                .map(move |k| [i, j, k, 6 - i - j - k])
        })
    })
}

#[test]
fn quiescent_weak_tie_is_independent_of_node_order() -> Result<()> {
    use crate::sparse_lu::{GpLu, SparseLuBackend};
    for p in all_orders() {
        let anchor = p.iter().position(|&i| i == 2).unwrap();
        for (t, s, drive) in [
            (1e-9, 1e-6, 0.7),
            (1e-9, 1e-7, 1.),
            (1e-9, 1e-7, 0.7),
            (1e-9, 1e-9, 1.),
            (1e-9, 1e-8, 0.7),
            (2_f64.powi(-30), 2_f64.powi(-23), 0.7),
            (2_f64.powi(-30), 2_f64.powi(-30), 0.7),
            (1e-9, 1e-9, 0.7),
        ] {
            let a = permuted_weak_tie(p, t, s);
            let b = p.map(|i| [0., 0., drive, -drive][i]);
            let expected = p.map(|i| [0., 0., 0., -drive / 3.][i]);
            let pattern = CscPattern::from_matrix(&a)?.pattern;
            let values = Csc::from(&a).values;
            let run = |num_workers| -> Result<_> {
                let mut bits = Vec::new();
                let mut check = |x: Vec<f64>| {
                    for (&actual, target) in x.iter().zip(expected) {
                        assert!((actual - target).abs() < 1e-12, "{p:?} {t:e} {s:e} {x:?}");
                    }
                    bits.extend(x.iter().map(|v| v.to_bits()));
                };
                for backend in [
                    Backend::Auto,
                    Backend::Sparse,
                    Backend::Schur {
                        border: vec![anchor],
                        num_workers,
                    },
                ] {
                    let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                    check(
                        f.solve_checked(&a, &b)
                            .unwrap_or_else(|e| panic!("{p:?} {t:e} {s:e} {backend:?} {e}"))
                            .0,
                    );
                }
                let mut lu = SparseFactor::analyze(&a)?;
                lu.factor_csc(&values)?;
                check(lu.solve_csc(&a, &values, &b, num_workers)?);
                let mut gp = GpLu::analyze(&pattern)?;
                gp.factor(&values)?;
                let mut x = vec![0.; 4];
                let eta = gp.solve_with_refinement(
                    &pattern,
                    &values,
                    &b,
                    &mut x,
                    &mut [0.; 4],
                    &mut [0.; 4],
                );
                assert!(eta <= BACKWARD_LIMIT, "{p:?} {t:e} {s:e} GP {x:?}");
                check(x);
                Ok(bits)
            };
            assert_eq!(run(1)?, run(20)?);
        }
    }
    Ok(())
}

#[test]
fn panel_bdf_workspace_matches_fresh_solves_at_one_and_twenty_threads() -> Result<()> {
    // Enough independent two-column blocks for parallel panel updates.
    // Vary G + kC in one column, including two successive stamps that
    // need weighted matching and a return to independent column maxima.
    let n = 33 * 1024;
    let mut base = Matrix::new(n);
    for j in (0..n).step_by(2) {
        base.add(j, j, 4.);
        base.add(j + 1, j, 2.);
        base.add(j, j + 1, 1.);
        base.add(j + 1, j + 1, 4.);
    }
    base.freeze();
    let run = |workers, reuse| -> Result<Vec<u64>> {
        let mut a = base.clone();
        let mut f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
        let lu = f.sparse_numeric().unwrap();
        assert!(!lu.is_compact());
        let buffers = (
            lu.values.as_ptr(),
            lu.changed_columns.as_ptr(),
            lu.work.as_ptr(),
        );
        let mut rhs = vec![0.7; n];
        let mut x = Vec::new();
        let mut trace = Vec::new();
        for k in [3., 3.5, 1., 1.5, 4., 3.75] {
            *a.checked_entry_mut(0, 0).unwrap() = k;
            rhs[1] = -0.3 * k;
            if reuse {
                let lu = f.sparse_numeric().unwrap();
                let partial = lu.backend.can_refresh_columns();
                assert!(lu.update_linear(&a)?);
                assert_eq!(lu.backend.can_refresh_columns(), k >= 2.);
                if partial {
                    assert_eq!(lu.changed_columns, [0]);
                }
                assert_eq!(
                    buffers,
                    (
                        lu.values.as_ptr(),
                        lu.changed_columns.as_ptr(),
                        lu.work.as_ptr()
                    )
                );
            } else {
                f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
            }
            x = f.solve_checked_into(&a, &rhs, x)?.0;
            trace.push(
                f.sparse_numeric()
                    .unwrap()
                    .stats()
                    .min_pivot_ratio
                    .to_bits(),
            );
            trace.push(a.backward_error(&x, &rhs).to_bits());
            trace.extend(x.iter().map(|x| x.to_bits()));
        }
        Ok(trace)
    };
    let expected = run(1, false)?;
    assert_eq!(expected, run(20, false)?);
    assert_eq!(expected, run(1, true)?);
    assert_eq!(expected, run(20, true)?);
    Ok(())
}

#[test]
fn block_slot_checks_structure_and_matching_but_refreshes_scales() -> Result<()> {
    let mut slot = PlanSlot::default();
    for (columns, values, hit) in [
        ([0, 1, 0, 1], [4., 1., 1., 5.], false),
        ([0, 1, 0, 1], [9., 2., 1., 3.], true),
        ([0, 1, 0, 1], [1., 9., 4., 1.], false),
        ([0, 1, 0, 0], [1., 9., 4., 0.], false),
        ([1, 1, 0, 1], [0., 9., 4., 1.], false),
    ] {
        let mut a = Matrix::new(2);
        for (s, (j, v)) in columns.into_iter().zip(values).enumerate() {
            a.add(s / 2, j, v);
        }
        let previous = slot.symbolic.clone();
        let mut cached = SparseFactor::analyze_with(&a, &mut slot)?;
        assert_eq!(
            hit,
            previous.is_some_and(|p| Arc::ptr_eq(&p, slot.symbolic.as_ref().unwrap()))
        );
        let solve = |lu: &mut SparseFactor| -> Result<_> {
            lu.factor(&a)?;
            let mut x = [0.7, -0.3];
            lu.solve(&mut x, &mut [0.; 2]);
            Ok(x.map(f64::to_bits))
        };
        assert_eq!(solve(&mut cached)?, solve(&mut SparseFactor::analyze(&a)?)?);
    }
    Ok(())
}

#[test]
fn compact_linear_refresh_rechecks_matching_and_reloads_after_failure() -> Result<()> {
    // The leading block is [[k, 1], [2, 4]]. Below k=2 the
    // independent column maxima no longer certify the diagonal.
    for n in [64, 65] {
        let mut a = Matrix::new(n);
        for i in 0..n {
            a.add(i, i, 4.);
        }
        a.add(0, 1, 1.);
        a.add(1, 0, 2.);
        a.freeze();
        let mut f = SparseFactor::analyze(&a)?;
        f.set_workers(20);
        assert!(f.is_compact());
        f.factor(&a)?;
        for k in [3., 3.5, 1., 4., 5.] {
            *a.checked_entry_mut(0, 0).unwrap() = k;
            let partial = f.backend.can_refresh_columns();
            assert!(f.update_linear(&a)?);
            if partial {
                assert_eq!(f.changed_columns, [0]);
            }
            assert_eq!(f.backend.can_refresh_columns(), k >= 2.);
            let mut rhs = vec![1.; n];
            let (fresh, _) = solve(&a, &rhs, &Backend::Sparse)?;
            f.solve(&mut rhs, &mut vec![0.; n]);
            assert!(rhs
                .iter()
                .zip(fresh)
                .all(|(x, y)| x.to_bits() == y.to_bits()));
        }
        // The optimal assignment swaps at k < 0.5. A rejected
        // rematch cannot hit, even with an identical raw stamp.
        *a.checked_entry_mut(0, 0).unwrap() = 0.25;
        assert!(!f.update_linear(&a)?);
        assert!(!f.same_values(&a));
        *a.checked_entry_mut(0, 0).unwrap() = 5.;
        assert!(f.update_linear(&a)?);
        assert_eq!(f.stats().factor_calls, 2);
        assert!(f.same_values(&a));
        f.invalidate_numeric();
        assert!(!f.same_values(&a));
    }
    Ok(())
}

#[test]
fn linear_refactor_rechecks_weak_ties_after_a_strong_stamp() -> Result<()> {
    let strong = weak_tie_matrix(1., 1.);
    let weak = weak_tie_matrix(2_f64.powi(-30), 2_f64.powi(-23));
    let rhs = [0., 0., 0.7, -0.7];
    let mut f = Factorization::with_workers(&strong, &Backend::Sparse, 20)?;
    f.solve_checked(&strong, &rhs)?;
    for a in [&weak, &strong, &weak] {
        let sparse = f.sparse_numeric().unwrap();
        assert!(sparse.update_linear(a)?);
        let (x, _) = f.solve_checked(a, &rhs)?;
        let (fresh, _) = solve(a, &rhs, &Backend::Sparse)?;
        assert!(x.iter().zip(fresh).all(|(v, w)| v.to_bits() == w.to_bits()));
    }
    Ok(())
}

#[test]
fn weak_tie_rejects_active_drift_and_floating_blocks_in_every_order() {
    let t = 2_f64.powi(-30);
    let s = 2_f64.powi(-23);
    let net = 2_f64.powi(-43);
    let wrong = (net / s) * (4. / 3.);
    for p in all_orders() {
        let a = permuted_weak_tie(p, t, s);
        let b = p.map(|i| [0., 0., -1024. + net, 1024.][i]);
        let mut x = p.map(|i| [wrong, wrong, wrong, wrong + 1024. / 3.][i]);
        assert!(verify_live(&a, &b, &mut x).is_err(), "{p:?}");
        for backend in [Backend::Auto, Backend::Sparse] {
            let (v, _) =
                solve(&a, &b, &backend).unwrap_or_else(|e| panic!("{p:?} {backend:?} {e}"));
            for (i, &node) in p.iter().enumerate() {
                if node != 3 {
                    assert!((v[i] - net / s).abs() < 1e-6 * net / s, "{p:?} {v:?}");
                }
            }
        }
        let floating = permuted_weak_tie(p, t, 0.);
        assert!(
            verify_live(&floating, &[0.; 4], &mut [0.; 4]).is_err(),
            "{p:?}"
        );
        for backend in [Backend::Auto, Backend::Sparse] {
            assert!(solve(&floating, &[0.; 4], &backend).is_err(), "{p:?}");
        }
    }
}

#[test]
fn weak_tie_follows_active_pair() -> Result<()> {
    let t = 2_f64.powi(-30);
    let s = 2_f64.powi(-23);
    let a = weak_tie_matrix(t, s);
    let net = 2_f64.powi(-43);
    // Summing KCL leaves s*x[2] = net. No current crosses the tie.
    let target = net / s;
    let b = [0., 0., -1024. + net, 1024.];
    let wrong = target * (4. / 3.);
    let mut x = [wrong, wrong, wrong, wrong + b[3] / 3.];
    let mut r = [0.; 4];
    assert!(a.residual_check(&x, &b, Some(&mut r), |_, v| v, 1).eta < REFINEMENT_GATE);
    assert_eq!(&r[..2], &[0., 0.]);
    assert_ne!(r[2] + r[3], 0.);
    assert!(verify_live(&a, &b, &mut x).is_err());

    use crate::sparse_lu::{GpLu, SparseLuBackend};
    let pattern = CscPattern::from_matrix(&a)?.pattern;
    let values = Csc::from(&a).values;
    let mut gp = GpLu::analyze(&pattern)?;
    gp.factor(&values)?;
    let run = |workers| -> Result<_> {
        let mut bits = Vec::new();
        // Moving the small net current between the two driven rows
        // changes whether refinement improves the backward error.
        for b in [
            b,
            [0., 0., 1024., -1024. + net],
            [0., 0., 1000., -1000. + net],
        ] {
            let mut check = |x: Vec<f64>| {
                for v in &x[..3] {
                    assert!((v - target).abs() < 1e-6 * target, "{b:?} {x:?}");
                }
                bits.extend(x.into_iter().map(f64::to_bits));
            };
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![2],
                    num_workers: workers,
                },
            ] {
                let mut f = Factorization::with_workers(&a, &backend, workers)?;
                check(f.solve_checked(&a, &b)?.0);
            }
            let mut lu = SparseFactor::analyze(&a)?;
            lu.factor_csc(&values)?;
            check(lu.solve_csc(&a, &values, &b, workers)?);
            let mut x = vec![0.; 4];
            let eta =
                gp.solve_with_refinement(&pattern, &values, &b, &mut x, &mut [0.; 4], &mut [0.; 4]);
            assert!(eta <= BACKWARD_LIMIT);
            check(x);
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn weak_tie_distinguishes_net_current_from_active_pair_roundoff() -> Result<()> {
    // Two islands follow opposite ends of a driven resistor. The
    // 256 V island must not set the relative tolerance of the 0 V one.
    let t = 2_f64.powi(-30);
    let s = 2_f64.powi(-23);
    let mut a = Matrix::new(6);
    for (i, j, g) in [(0, 1, 3.), (0, 2, t), (2, 3, 3.), (3, 4, t), (4, 5, 3.)] {
        a.add(i, i, g);
        a.add(j, j, g);
        a.add(i, j, -g);
        a.add(j, i, -g);
    }
    a.add(2, 2, s);
    a.freeze();
    // Only the first island sits at virtual ground. The second
    // must retain the full drop after a non-binary drive.
    for backend in [Backend::Auto, Backend::Sparse] {
        let (v, _) = solve(&a, &[0., 0., -0.7, 0.7, 0., 0.], &backend)?;
        for (&actual, target) in v.iter().zip([0., 0., 0., 0.7 / 3., 0.7 / 3., 0.7 / 3.]) {
            assert!((actual - target).abs() < 1e-12, "{backend:?} {v:?}");
        }
    }
    let mut x = [0., 0., 0., 256., 256., 256.];
    let ulp = 2_f64.powi(-43);
    // Equal and opposite residuals change only the resistor drop.
    let mut b = [0., 0., -768. - ulp, 768. + ulp, 0., 0.];
    verify_live(&a, &b, &mut x)?;
    // Leaving only row 3 in error shifts both references by ulp/s.
    // Neither the small island nor its immediate neighbor has a residual.
    b[2] = -768.;
    let mut residual = [0.; 6];
    a.residual_check(&x, &b, Some(&mut residual), |_, v| v, 1);
    assert_eq!(residual, [0., 0., 0., ulp, 0., 0.]);
    assert!(verify_live(&a, &b, &mut x).is_err());
    Ok(())
}

#[test]
fn weak_tie_at_virtual_ground_survives_active_block_roundoff() -> Result<()> {
    let a = weak_tie_matrix(1e-9, 1.);
    let b = [0., 0., 0.7, -0.7];
    let expected = [0., 0., 0., -0.7 / 3.];
    let run = |num_workers| -> Result<_> {
        let mut bits = Vec::new();
        for backend in [
            Backend::Auto,
            Backend::Sparse,
            Backend::Schur {
                border: vec![2],
                num_workers,
            },
        ] {
            let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
            let x = f.solve_checked(&a, &b)?.0;
            for (&v, target) in x.iter().zip(expected) {
                assert!((v - target).abs() < 1e-14, "{x:?}");
            }
            bits.extend(x.into_iter().map(f64::to_bits));
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    // A tiny reference offset needs an absolute drift floor even
    // when propagating roundoff through the active pair.
    let mut near_zero = [1e-13, 1e-13, 1.2e-13, expected[3]];
    verify_live(&a, &b, &mut near_zero)?;
    Ok(())
}

#[test]
fn weak_tie_drift_is_local_to_the_island() -> Result<()> {
    let (a, b) = weak_pair_with_padding(64, true);
    let mut x = vec![1.; a.dim()];
    x[..3].copy_from_slice(&[0.3, 1. / 15., 0.3]);
    verify_live(&a, &b, &mut x)?;
    x[0] += 0.01;
    x[1] += 0.01;
    assert!(a.backward_error(&x, &b) < BACKWARD_LIMIT);
    assert!(verify_live(&a, &b, &mut x).is_err());
    Ok(())
}

#[test]
fn resolved_resistor_ties_survive_schur_warning() -> Result<()> {
    for t in [1e-7, 1e-8, 1e-9] {
        let mut a = Matrix::new(3);
        for (i, row) in [[3. + t, -3., -t], [-3., 3., 0.], [-t, 0., 1. + t]]
            .iter()
            .enumerate()
        {
            for (j, &v) in row.iter().enumerate() {
                a.add(i, j, v);
            }
        }
        a.freeze();
        let b = [0.7, -0.7, 0.3];
        let run = |num_workers| -> Result<_> {
            let mut results = Vec::new();
            for backend in [
                Backend::Auto,
                Backend::Sparse,
                Backend::Schur {
                    border: vec![2],
                    num_workers,
                },
            ] {
                let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                results.push(f.solve_checked(&a, &b)?.0);
            }
            let mut sparse = SparseFactor::analyze(&a)?;
            let values = Csc::from(&a).values;
            sparse.factor_csc(&values)?;
            results.push(sparse.solve_csc(&a, &values, &b, num_workers)?);
            for x in &results {
                for (&v, expected) in x.iter().zip([0.3, 1. / 15., 0.3]) {
                    assert!((v - expected).abs() < (1e-16 / t).max(2e-9), "{t:e} {x:?}");
                }
            }
            Ok(results
                .into_iter()
                .flatten()
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        if t == 1e-9 {
            // Backward error alone misses a 10 mV common offset.
            let mut drifted = [0.31, 1. / 15. + 0.01, 0.3];
            assert!(a.backward_error(&drifted, &b) < BACKWARD_LIMIT);
            assert!(verify_live(&a, &b, &mut drifted).is_err());
        }
    }
    Ok(())
}

#[test]
fn weak_tie_between_resistor_pairs_cannot_hide_local_offset() -> Result<()> {
    for power in [-47, -41, -40, -39] {
        let t = 2_f64.powi(power);
        check_weak_tie(t, t, 1.)?;
    }
    Ok(())
}

#[test]
fn grounded_border_cannot_hide_a_weak_interior_reference() -> Result<()> {
    check_weak_tie(2_f64.powi(-41), 1., 1000.)?;
    check_weak_tie(2_f64.powi(-40), 1., 1000.)
}

#[test]
fn sparse_schur_interface_checks_condition_above_pivot_cutoff() -> Result<()> {
    let n = DENSE_MAX + 2;
    let mut a = Matrix::new(n);
    // A well-grounded interior and a border containing a weak pair.
    // Neither interface row loses scale when forming the complement.
    for i in 0..n - 2 {
        a.add(i, i, 1.);
    }
    a.add(n - 2, n - 2, 3. + 2_f64.powi(-30));
    a.add(n - 2, n - 1, -3.);
    a.add(n - 1, n - 2, -3.);
    a.add(n - 1, n - 1, 3.);
    let mut b = vec![1.; n];
    b[n - 1] = -1.;
    let run = |num_workers| -> Result<_> {
        let backend = Backend::Schur {
            border: (1..n).collect(),
            num_workers,
        };
        let mut f = Factorization::new(&a, &backend)?;
        let Factors::Bordered(border) = &f.factors else {
            panic!("expected a Schur interface");
        };
        assert!(matches!(border.interface, Lu::Sparse(_)));
        assert!(!border.interface.rank_warning(n));
        assert!(border.rank_warning);
        let (x, _) = f.solve_checked(&a, &b)?;
        assert_eq!(x[n - 2], 0.);
        assert!((x[n - 1] + 1. / 3.).abs() < 1e-14);
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

fn weak_tie_matrix(t: f64, shunt: f64) -> Matrix {
    let mut a = Matrix::new(4);
    for (i, j, g) in [(0, 1, 3.), (2, 3, 3.), (0, 2, t)] {
        a.add(i, i, g);
        a.add(j, j, g);
        a.add(i, j, -g);
        a.add(j, i, -g);
    }
    a.add(2, 2, shunt);
    a.freeze();
    a
}

fn check_weak_tie(t: f64, shunt: f64, drive: f64) -> Result<()> {
    let a = weak_tie_matrix(t, shunt);
    let run = |num_workers| -> Result<_> {
        let mut errors = vec![];
        for border in [vec![2], vec![0, 1]] {
            let backend = Backend::Schur {
                border,
                num_workers,
            };
            let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
            // The weak pair can be either an interior block or the interface.
            assert!(matches!(&f.factors, Factors::Bordered(b) if b.rank_warning));
            let err = f.solve(&a, &[drive, -drive, 1., -1.]).unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
            errors.push(err.to_string());
        }
        Ok(errors)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn grounded_resistor_at_binary64_frontier() -> Result<()> {
    for power in [-45, -51] {
        check_grounded_resistor(1, power)?;
    }
    assert_inconsistent([[3., -3.], [-3., 3.]], [1., -1. + f64::EPSILON]);
    Ok(())
}

#[test]
fn resolved_shunt_above_rank_threshold_in_either_node_order() -> Result<()> {
    for ground in [0, 1] {
        check_grounded_resistor(ground, -43)?;
        check_grounded_resistor(ground, -42)?;
        check_grounded_resistor(ground, -41)?;
        check_grounded_resistor(ground, -30)?;
    }
    Ok(())
}

fn check_grounded_resistor(ground: usize, power: i32) -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 3.);
    a.add(0, 1, -3.);
    a.add(1, 0, -3.);
    a.add(1, 1, 3.);
    a.add(ground, ground, 2_f64.powi(power));
    a.freeze();
    let rhs = [1., -1.];
    let run = |workers| -> Result<_> {
        let mut results = vec![];
        for backend in [
            Backend::Auto,
            Backend::Sparse,
            Backend::Schur {
                border: vec![0],
                num_workers: workers,
            },
            Backend::Schur {
                border: vec![1],
                num_workers: workers,
            },
        ] {
            let mut f = Factorization::with_workers(&a, &backend, workers)?;
            // A fallback pivot order can hide a false rank rejection.
            results.push(f.solve_checked(&a, &rhs)?.0);
            results.push(f.solve(&a, &rhs)?.0);
        }
        let mut f = SparseFactor::analyze(&a)?;
        let csc = Csc::from(&a);
        f.factor_csc(&csc.values)?;
        results.push(f.solve_csc(&a, &csc.values, &rhs, workers)?);
        use crate::sparse_lu::{GpLu, SparseLuBackend};
        let pattern = CscPattern::from_matrix(&a)?.pattern;
        let mut gp = GpLu::analyze(&pattern)?;
        gp.factor(&csc.values)?;
        let mut x = vec![0.; 2];
        let eta = gp.solve_with_refinement(
            &pattern,
            &csc.values,
            &rhs,
            &mut x,
            &mut [0.; 2],
            &mut [0.; 2],
        );
        assert!(eta <= f64::EPSILON);
        results.push(x);
        for x in &results {
            assert!(
                (x[0] - x[1] - 1. / 3.).abs() < 1e-12 && x[ground].abs() < 1e-12,
                "{ground} {power} {x:?}"
            );
        }
        Ok(results
            .into_iter()
            .flatten()
            .map(f64::to_bits)
            .collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn strong_path_to_a_voltage_constraint_is_not_a_weak_tie() {
    let mut a = Matrix::new(4);
    for i in 0..2 {
        a.add(i, i, 3.);
        a.add(i, i + 1, -3.);
        a.add(i + 1, i, -3.);
        a.add(i + 1, i + 1, 3.);
    }
    a.add(2, 3, 1.);
    a.add(3, 2, 1.);
    let referenced = restore_reference(&a, &[0.; 4], &mut [0.; 4]);
    assert!(referenced.iter().all(|&r| r == Reference::Ordinary));
}

#[test]
fn unrelated_shunt_or_mna_row_does_not_hide_weak_reference() -> Result<()> {
    use crate::sparse_lu::{GpLu, SparseLuBackend};
    for mna in [false, true] {
        let mut a = Matrix::new(if mna { 4 } else { 3 });
        a.add(0, 0, 3. + 1e-12);
        a.add(0, 1, -3.);
        a.add(1, 0, -3.);
        a.add(1, 1, 3.);
        a.add(2, 2, 1.);
        if mna {
            a.add(2, 3, 1.);
            a.add(3, 2, 1.);
        }
        a.freeze();
        let b = &[1., -1., 2., 3.][..a.dim()];
        let run = |workers| -> Result<_> {
            let mut results = vec![];
            for backend in [Backend::Auto, Backend::Sparse] {
                let mut f = Factorization::with_workers(&a, &backend, workers)?;
                results.push(f.solve_checked(&a, b)?.0);
            }
            let mut f = SparseFactor::analyze(&a)?;
            let values = Csc::from(&a).values;
            assert!(f
                .map
                .plan
                .pattern
                .weak_reference_warning(&values, &mut f.work, &mut [0.; 4]));
            f.factor_csc(&values)?;
            results.push(f.solve_csc(&a, &values, b, workers)?);
            let pattern = &f.map.plan.pattern;
            let mut gp = GpLu::analyze(pattern)?;
            gp.factor(&values)?;
            let mut x = vec![0.; a.dim()];
            let eta = gp.solve_with_refinement(
                pattern,
                &values,
                b,
                &mut x,
                &mut f.work,
                &mut vec![0.; a.dim()],
            );
            assert!(eta <= f64::EPSILON);
            results.push(x);
            for x in &results {
                assert_eq!(x[0], 0., "{x:?}");
                assert!((x[1] + 1. / 3.).abs() < 1e-14, "{x:?}");
                assert_eq!(x[2], if mna { 3. } else { 2. });
            }
            Ok(results
                .into_iter()
                .flatten()
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
    }
    Ok(())
}

#[test]
fn independent_weak_shunts_have_separate_references() -> Result<()> {
    let mut a = Matrix::new(5);
    for (i, g) in [(0, 3.), (2, 7.)] {
        a.add(i, i, g);
        a.add(i, i + 1, -g);
        a.add(i + 1, i, -g);
        a.add(i + 1, i + 1, g + 2_f64.powi(-45));
    }
    a.add(4, 4, 1.);
    for num_workers in [1, 20] {
        let backend = Backend::Schur {
            border: vec![0, 2],
            num_workers,
        };
        let (x, _) = solve(&a, &[1., -1., 1., -1., 42.], &backend)?;
        for (&v, target) in x.iter().zip([1. / 3., 0., 1. / 7., 0., 42.]) {
            assert!((v - target).abs() < 1e-12, "{x:?}");
        }
    }
    Ok(())
}

#[test]
fn balanced_current_splits_between_equal_weak_shunts() -> Result<()> {
    for power in [-45, -43] {
        let mut a = Matrix::new(2);
        for i in 0..2 {
            a.add(i, i, 3. + 2_f64.powi(power));
            a.add(i, 1 - i, -3.);
        }
        for backend in [Backend::Auto, Backend::Sparse] {
            let (x, _) = solve(&a, &[1., -1.], &backend)?;
            let expected = 1. / (6. + 2_f64.powi(power));
            assert!((x[0] - expected).abs() < 1e-14, "{backend:?} {x:?}");
            assert_eq!(x[0], -x[1]);
        }
    }
    Ok(())
}

#[test]
fn weakly_grounded_chain_keeps_the_reference_voltage() -> Result<()> {
    let mut a = Matrix::new(3);
    for (i, g) in [(0, 3.), (1, 5.)] {
        a.add(i, i, g);
        a.add(i + 1, i + 1, g);
        a.add(i, i + 1, -g);
        a.add(i + 1, i, -g);
    }
    let rhs = [1., 0., -1.];
    for (ground, shunt) in [(2, 2_f64.powi(-45)), (1, 2_f64.powi(-49))] {
        let mut a = a.clone();
        a.add(ground, ground, shunt);
        for backend in [
            Backend::Auto,
            Backend::Sparse,
            Backend::Schur {
                border: vec![1],
                num_workers: 20,
            },
            Backend::Schur {
                border: vec![0, 2],
                num_workers: 20,
            },
        ] {
            let (x, _) = solve(&a, &rhs, &backend)
                .map_err(|e| error(format!("{ground} {backend:?}: {e}")))?;
            let expected = [1. / 3. + 0.2, 0.2, 0.];
            for (&v, expected) in x.iter().zip(expected.map(|v| v - expected[ground])) {
                assert!((v - expected).abs() < 1e-12, "{backend:?}: {x:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn grounded_chain_with_unequal_branches() -> Result<()> {
    let mut a = Matrix::new(3);
    let g = 2_f64.powi(-20);
    for (i, j, v) in [(0, 1, 3.), (1, 2, g)] {
        a.add(i, i, v);
        a.add(j, j, v);
        a.add(i, j, -v);
        a.add(j, i, -v);
    }
    a.add(2, 2, 2_f64.powi(-43));
    a.freeze();
    let run = |num_workers| -> Result<_> {
        let mut bits = vec![];
        for backend in [
            Backend::Auto,
            Backend::Sparse,
            Backend::Schur {
                border: vec![0],
                num_workers,
            },
            Backend::Schur {
                border: vec![1],
                num_workers,
            },
            Backend::Schur {
                border: vec![2],
                num_workers,
            },
        ] {
            for (rhs, expected) in [
                ([1., -1., 0.], [1. / 3., 0., 0.]),
                ([1., 0., -1.], [1. / g + 1. / 3., 1. / g, 0.]),
            ] {
                let mut f = Factorization::with_workers(&a, &backend, num_workers)?;
                let (x, _) = f
                    .solve(&a, &rhs)
                    .map_err(|e| error(format!("{backend:?} {rhs:?}: {e}")))?;
                for (&v, target) in x.iter().zip(expected) {
                    assert!(
                        (v - target).abs() < 1e-12 * target.abs().max(1.),
                        "{backend:?} {x:?}"
                    );
                    bits.push(v.to_bits());
                }
            }
        }
        Ok(bits)
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

fn asymmetric_access_block() -> (Matrix, [f64; 2]) {
    // A milliohm access path with an asymmetric controlled current
    // and a 4 pS shunt. Reciprocal reference restoration cannot apply.
    let mut a = Matrix::new(2);
    a.replace_row(0, vec![(0, 1000. + 4e-12), (1, -1000.)]);
    a.replace_row(1, vec![(0, -1001.), (1, 1001.)]);
    a.freeze();
    (a, [1., -1.001])
}

#[test]
fn certify_csc_existing_preserves_candidate_and_skips_repeat_substitution() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 2.);
    a.add(1, 1, -4.);
    a.freeze();
    let mut f = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
    let lu = f.sparse_numeric().unwrap();
    let values = [2., -4.];
    let b = [2., 0.];
    lu.factor_csc(&values)?;
    // A one-ULP perturbation within the gate proves this checks the
    // supplied vector rather than replacing it with a fresh solution.
    let mut x = vec![1_f64.next_up(), -0.];
    lu.certify_csc_existing(&a, &values, &b, 1, &mut x, RankPolicy::Strict)?;
    assert!(crate::sparse_lu::same_stamp(&x, &[1_f64.next_up(), -0.]));
    x[0] = f64::NAN;
    assert!(lu
        .certify_csc_existing(&a, &values, &b, 1, &mut x, RankPolicy::Strict)
        .is_err());

    lu.solve_csc_into(&a, &values, &b, 1, &mut x, RankPolicy::InteriorNewton)?;
    lu.work.fill(f64::NAN);
    let strict = lu.solve_csc(&a, &values, &b, 20)?;
    assert!(crate::sparse_lu::same_stamp(&strict, &x));
    // A second substitution would have overwritten the solve workspace.
    assert!(lu.work.iter().all(|v| v.is_nan()));
    lu.solve_csc_into(&a, &values, &b, 1, &mut x, RankPolicy::InteriorNewton)?;
    let changed = lu.solve_csc(&a, &values, &[2., -0.], 1)?;
    assert!(crate::sparse_lu::same_stamp(&changed, &[1., 0.]));
    Ok(())
}

#[test]
fn packed_live_rows_reuse_storage_and_filter_only_signed_zeros() {
    let mut a = Matrix::new(3);
    for i in 0..3 {
        for j in 0..3 {
            a.add(i, j, 1.);
        }
    }
    a.freeze();
    let values = [0., -0., 2., 1., 0., -3., f64::INFINITY, -0., f64::NAN];
    let live = live_matrix(&a, |s, _| values[s]);
    assert_eq!(live.row(0), &[(2, 2.)]);
    assert_eq!(live.row(1), &[(0, 1.), (2, -3.)]);
    assert!(live.get(2, 0).is_infinite() && live.get(2, 2).is_nan());
    let storage = live.row(0).as_ptr();
    drop(live);
    let live = live_matrix(&a, |s, _| values[8 - s]);
    assert_eq!(storage, live.row(0).as_ptr());
    assert_eq!(live.row(2), &[(0, 2.)]);
    assert!(live.get(0, 0).is_nan());
}

#[test]
fn csc_rank_certificate_requires_exact_mapped_stamp() -> Result<()> {
    let mut a = Matrix::new(2);
    for i in 0..2 {
        for j in 0..2 {
            a.add(i, j, 1.);
        }
    }
    a.freeze();
    CSC_RANK.set(None);
    let before = CSC_RANK_CHECKS.get();
    let slots = [0, 2, 1, 3];
    let mut values = [1., 2., 0., 4.];
    verify_csc_rank(&a, &slots, &values)?;
    verify_csc_rank(&a, &slots, &values)?;
    assert_eq!(CSC_RANK_CHECKS.get(), before + 1);
    values[2] = -0.;
    verify_csc_rank(&a, &slots, &values)?;
    assert_eq!(CSC_RANK_CHECKS.get(), before + 2);
    values[2] = 2.;
    let failure = verify_csc_rank(&a, &slots, &values).unwrap_err();
    assert_eq!(verify_csc_rank(&a, &slots, &values), Err(failure));
    assert_eq!(CSC_RANK_CHECKS.get(), before + 3);
    verify_csc_rank(&a, &[0, 3, 1, 2], &values)?;
    assert_eq!(CSC_RANK_CHECKS.get(), before + 4);

    // Same flattened columns and values, different row boundaries.
    let mut b = Matrix::new(3);
    for i in 0..3 {
        b.add(i, i, 1.);
    }
    verify_csc_rank(&b, &[0, 1, 2], &[1.; 3])?;
    b.replace_row(0, vec![(0, 1.), (1, 1.)]);
    b.replace_row(1, vec![]);
    assert!(verify_csc_rank(&b, &[0, 1, 2], &[1.; 3]).is_err());
    Ok(())
}

#[test]
fn csc_factor_generation_requires_fresh_validation_and_current_matrix() -> Result<()> {
    let mut a = Matrix::new(2);
    for i in 0..2 {
        for j in 0..2 {
            a.add(i, j, 1.);
        }
    }
    a.freeze();
    let mut f = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
    let lu = f.sparse_numeric().unwrap();
    let mut values = [4., 1., 1., 4.];
    CSC_RANK.set(None);
    let before = CSC_RANK_CHECKS.get();
    lu.factor_csc(&values)?;
    let generation = lu.backend.factor_gen().unwrap();
    verify_csc_rank(&a, lu.csr_to_csc(), &values)?;
    lu.refactor_csc(&values)?;
    verify_csc_rank(&a, lu.csr_to_csc(), &values)?;
    lu.record_stage(1., &values);
    assert!(lu.reuse_stage(1., &values, 1));
    verify_csc_rank(&a, lu.csr_to_csc(), &values)?;
    assert_eq!(CSC_RANK_CHECKS.get(), before + 1);
    assert!(CSC_RANK.take().is_none());

    // The same buffer without a new validation requires the exact path.
    values.fill(1.);
    assert!(verify_csc_rank(&a, lu.csr_to_csc(), &values).is_err());
    values[0] = 3.;
    lu.update_jacobian(1., &values, 1)?;
    assert_ne!(lu.backend.factor_gen(), Some(generation));
    verify_csc_rank(&a, lu.csr_to_csc(), &values)?;
    let mut changed = a.clone();
    changed.entries_mut()[0].0 = 1;
    changed.entries_mut()[2].0 = 1;
    lu.refactor_csc(&values)?;
    assert!(verify_csc_rank(&changed, lu.csr_to_csc(), &values).is_err());

    // A zero static pivot forces GP. Neither the pivoted solve nor a
    // failed refresh may inherit the fixed-order certificate.
    values = [0., 1., 1., 0.];
    lu.refactor_csc(&values)?;
    assert!(lu.backend.factor_gen().is_none());
    assert!(lu.map.rank.get().is_none());
    values.fill(0.);
    assert!(lu.refactor_csc(&values).is_err());
    assert!(lu.map.factor_gen.is_none());
    assert!(verify_csc_rank(&a, lu.csr_to_csc(), &values).is_err());
    Ok(())
}

#[test]
fn schur_margin_checks_amplification_even_with_unit_pivots() -> Result<()> {
    for workers in [1, 12, 20] {
        for gain in [0.25, 4.] {
            let n = 24;
            let mut a = Matrix::new(n);
            for i in 0..n {
                a.add(i, i, 1.);
                if i > 0 {
                    a.add(i - 1, i, -gain);
                }
            }
            a.freeze();
            let mut f = Factorization::symbolic_sparse(&a, workers, &OnceLock::new())?;
            let lu = f.sparse_numeric().unwrap();
            lu.factor_csc(&Csc::from(&a).values)?;
            assert!(!lu.backend.rank_warning(n));
            assert_eq!(lu.schur_rank_warning(&[1.; 24], n), gain > 1.);
            assert_eq!(lu.schur_inverse.is_some(), gain > 1.);
        }
    }
    Ok(())
}

#[test]
fn small_sparse_products_do_not_dispatch_even_across_row_chunks() -> Result<()> {
    let n = 16_383;
    let mut a = Matrix::new(n);
    for i in 0..n {
        a.add(i, i, 1.);
    }
    a.freeze();
    let x = vec![-0.; n];
    let mut y = vec![1.; n];
    let epoch = || WORKERS.with_borrow(|pool| pool.shared.epoch.load(Ordering::Relaxed));
    let before = epoch();
    for workers in [1, 12, 20] {
        a.product_into(&x, &mut y, workers)?;
        assert!(crate::sparse_lu::same_stamp(&x, &y));
        assert_eq!(epoch(), before);
    }
    Ok(())
}

#[test]
fn schur_inverse_reuses_only_current_factor_and_scale_bits() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 1.);
    a.add(1, 1, 1.);
    a.freeze();
    let mut f = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
    let lu = f.sparse_numeric().unwrap();
    lu.factor_csc(&[1., 1.])?;
    let scales = [4e7, 4e7];
    assert!(!lu.schur_rank_warning(&scales, 2));
    lu.work.fill(f64::NAN);
    lu.refactor_csc(&[1., 1.])?;
    assert!(lu.schur_rank_warning(&scales, 2_000_000));
    assert!(lu.work.iter().all(|v| v.is_nan()));
    assert!(lu.schur_rank_warning(&[1e8; 2], 2));
    assert!(lu.work.iter().all(|v| v.is_finite()));
    lu.refactor_csc(&[4., 4.])?;
    assert!(lu.schur_inverse.is_none());
    assert!(!lu.schur_rank_warning(&[1e8; 2], 2));
    assert!(lu.refactor_csc(&[0., 4.]).is_err());
    assert!(lu.schur_inverse.is_none());
    Ok(())
}

#[test]
fn csc_warning_survives_identical_refactors_but_not_dirty_or_failed_updates() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 2.);
    a.add(1, 0, -1.);
    a.add(1, 1, 4.);
    a.freeze();
    let mut f = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
    let lu = f.sparse_numeric().unwrap();
    let mut values = [2., 0., 4.];
    let b = [2., 8.];
    lu.factor_csc(&values)?;
    let mut x = Vec::new();
    lu.solve_csc_into(&a, &values, &b, 1, &mut x, RankPolicy::InteriorNewton)?;
    assert_eq!(lu.csc_warning, Some(false));
    lu.refactor_csc(&values)?;
    assert_eq!(lu.csc_warning, Some(false));
    assert!(lu.csc_candidate.is_empty());
    lu.update_stage(&a, Some(&values), 1, Some(&[]))?;
    assert_eq!(lu.csc_warning, Some(false));
    values[1] = -0.;
    lu.update_stage(&a, Some(&values), 2, Some(&[0]))?;
    assert_eq!(lu.csc_warning, None);
    lu.solve_csc_into(&a, &values, &b, 1, &mut x, RankPolicy::InteriorNewton)?;
    values[0] = 4.;
    lu.refactor_csc(&values)?;
    assert_eq!(lu.csc_warning, None);
    assert_eq!(lu.solve_csc(&a, &values, &b, 1)?, [0.5, 2.]);
    values[0] = 0.;
    assert!(lu.refactor_csc(&values).is_err());
    assert_eq!(lu.csc_warning, None);
    assert!(lu
        .certify_csc_existing(&a, &values, &b, 1, &mut x, RankPolicy::Strict)
        .is_err());
    Ok(())
}

#[test]
fn interior_csc_rechecks_open_edges_and_rejects_nonfinite_results() -> Result<()> {
    // Column zero reaches the weak pair in one direction only. Opening
    // that slot isolates it without tripping the LU pivot threshold.
    let mut a = Matrix::new(3);
    a.add(0, 0, 2.);
    a.add(1, 0, -1.);
    a.add(1, 1, 1. + 2_f64.powi(-30));
    a.add(2, 1, -1.);
    a.add(1, 2, -1.);
    a.add(2, 2, 1.);
    a.freeze();
    for workers in [1, 20] {
        let mut f = Factorization::symbolic_sparse(&a, workers, &OnceLock::new())?;
        let lu = f.sparse_numeric().unwrap();
        let mut values = Csc::from(&a).values;
        let mut x = Vec::new();
        for (i, edge) in [-1., -0., -1.].into_iter().enumerate() {
            values[1] = edge;
            lu.update_stage(&a, Some(&values), i, None)?;
            assert!(!lu.backend.rank_warning(3));
            lu.refinement.residual.clear();
            lu.solve_csc_into(
                &a,
                &values,
                &[0.; 3],
                workers,
                &mut x,
                RankPolicy::InteriorNewton,
            )?;
            assert_eq!(lu.csc_rank_warning(), edge == 0.);
            // Even an exact homogeneous solution must go through
            // compensated verification on the weak stamp.
            assert_eq!(lu.refinement.residual.is_empty(), edge != 0.);
        }
        // A finite RHS can still overflow during substitution.
        let err = lu
            .solve_csc_into(
                &a,
                &values,
                &[0., f64::MAX, 0.],
                workers,
                &mut x,
                RankPolicy::InteriorNewton,
            )
            .unwrap_err();
        assert!(err.to_string().contains("non-finite CSC residual"), "{err}");
        values[1] = 0.;
        values[2] = 1.;
        assert!(lu.refactor_csc(&values).is_err());
    }
    Ok(())
}

#[test]
fn gp_and_csc_refinement_apply_rank_policy_per_solve() -> Result<()> {
    use crate::sparse_lu::{GpLu, SparseLuBackend};
    let (a, b) = asymmetric_access_block();
    let pattern = CscPattern::from_matrix(&a)?.pattern;
    let values = Csc::from(&a).values;
    let mut gp = GpLu::analyze(&pattern)?;
    gp.factor(&values)?;
    let mut x = [0.; 2];
    let eta = gp.solve_refined(
        &pattern,
        &values,
        &b,
        &mut x,
        &mut [0.; 2],
        &mut [0.; 2],
        RankPolicy::NonlinearNewton,
    );
    assert!(eta <= BACKWARD_LIMIT);
    assert!(gp
        .solve_with_refinement(&pattern, &values, &b, &mut x, &mut [0.; 2], &mut [0.; 2],)
        .is_infinite());

    let run = |workers| -> Result<_> {
        let mut lu = SparseFactor::analyze(&a)?;
        lu.factor_csc(&values)?;
        let mut x = Vec::new();
        lu.solve_csc_into(
            &a,
            &values,
            &b,
            workers,
            &mut x,
            RankPolicy::NonlinearNewton,
        )?;
        assert_eq!(lu.csc_warning, Some(true));
        assert!(a.backward_error(&x, &b) <= BACKWARD_LIMIT);
        let err = lu.solve_csc(&a, &values, &b, workers).unwrap_err();
        assert!(err.to_string().contains("singular matrix block"), "{err}");
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn newton_accepts_an_accurate_asymmetric_access_block() -> Result<()> {
    let (a, b) = asymmetric_access_block();
    let rcond = Dense::factor(&a, true)?.rcond;
    assert!((5e-16..2e-15).contains(&rcond), "{rcond:e}");

    for backend in [Backend::Auto, Backend::Sparse] {
        let run = |workers| -> Result<_> {
            let mut f = Factorization::with_workers(&a, &backend, workers)?;
            let (x, _) = f.solve_with_policy(&a, &b, RankPolicy::NonlinearNewton)?;
            let check = a.residual_check(&x, &b, None, |_, v| v, 1);
            assert!(check.eta <= BACKWARD_LIMIT);
            assert!(check.relative() < 1e-3);
            // The policy belongs to the solve, even on a reused factor.
            let err = f.solve(&a, &b).unwrap_err();
            assert!(err.to_string().contains("singular matrix block"), "{err}");
            Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
    }

    // Small backward error alone cannot certify a cancelling RHS.
    let tiny = [1e-9, -1e-9];
    let mut wrong = [1., 1.];
    assert!(a.backward_error(&wrong, &tiny) <= BACKWARD_LIMIT);
    assert!(
        verify_live_with_policy(&a, &tiny, &mut wrong, RankPolicy::NonlinearNewton, 1).is_err()
    );
    Ok(())
}

#[test]
fn newton_rejects_zero_rcond_and_unresolved_weak_ties() {
    let mut singular = Matrix::new(2);
    singular.replace_row(0, vec![(0, 1.), (1, -1.)]);
    singular.replace_row(1, vec![(0, -2.), (1, 2.)]);
    assert!(solve(&singular, &[1., 0.], &Backend::Auto).is_err());
    // An exact homogeneous residual must not bypass Newton's rank check.
    let policy = RankPolicy::NonlinearNewton;
    let err = verify_live_with_policy(&singular, &[0.; 2], &mut [0.; 2], policy, 1).unwrap_err();
    assert!(err.to_string().contains("rcond=0e0"), "{err}");

    let a = weak_tie_matrix(2_f64.powi(-44), 2_f64.powi(-23));
    let mut x = [0.; 4];
    let refs = restore_reference(&a, &[0.; 4], &mut x);
    assert!(matches!(refs[0], Reference::WeakTie(_)));
    let err = verify_live_with_policy(&a, &[0.; 4], &mut x, policy, 1).unwrap_err();
    assert!(err.to_string().contains("singular matrix block"), "{err}");
    assert!(!err.to_string().contains("rcond=0e0"), "{err}");
}

#[test]
fn inconsistent_sum_of_rows_is_singular() {
    assert_inconsistent(
        [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]],
        [1., 0., 0.],
    );
}

#[test]
fn large_rhs_does_not_mask_dependent_rows() {
    let a = [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]];
    assert_inconsistent(a, [1000., 0., 1001.]);
    assert_inconsistent(a, [16000001., 16000000., 32000000.]);
}

#[test]
fn nearly_consistent_rhs_does_not_mask_rank_loss() {
    let a = [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]];
    assert_inconsistent(a, [10000000001., 10000000000., 20000000000.]);
    assert_inconsistent(a, [1.00000000005, 1., 2.]);
}

#[test]
fn direct_star_rejects_cancelled_rail_in_spice_op() -> Result<()> {
    let mut deck = String::from("* cancelled rail\nRpos rail 0 0.1\n");
    for i in 1..=32 {
        deck.push_str(&format!("R{i} rail n{i} 5\n"));
    }
    deck.push_str("Gneg rail 0 rail 0 -10\nI0 0 rail 1m\nI1 0 n1 100m\n.end");
    let c = crate::parse_netlist(&deck)?;
    let (a, _) = c.jacobians(0., &c.initial())?;
    assert!(matches!(
        Factorization::new(&a, &Backend::Auto)?.factors,
        Factors::Direct(Lu::Star(_))
    ));
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let err = c.dc(0., &Backend::Auto).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");
    }
    Ok(())
}

#[test]
fn schur_star_rejects_cancelled_rail() -> Result<()> {
    let mut a = Matrix::new(4);
    a.add(0, 0, 10. + 0.1 + 0.2 + 0.7 - 10.);
    for (i, g) in [(1, 0.1), (2, 0.2), (3, 0.7)] {
        a.add(i, i, g);
        a.add(0, i, -g);
        a.add(i, 0, -g);
    }
    for num_workers in [1, 20] {
        let mut f = Factorization::new(
            &a,
            &Backend::Schur {
                border: vec![0],
                num_workers,
            },
        )?;
        assert!(matches!(f.factors, Factors::Star(_)));
        let err = f.solve(&a, &[1e-3, 0.5, -0.5, 0.]).unwrap_err();
        assert!(err.to_string().contains("singular"), "{err}");
    }
    Ok(())
}

#[test]
fn bordered_rejects_rank_loss_in_local_block() -> Result<()> {
    let mut a = Matrix::new(4);
    for (i, row) in [[1., 1., 16.], [17., 16., 16.], [18., 17., 32.]]
        .into_iter()
        .enumerate()
    {
        for (j, v) in row.into_iter().enumerate() {
            a.add(i, j, v);
        }
    }
    a.add(3, 3, 1.);
    for num_workers in [1, 20] {
        for border in [vec![3], vec![0, 3]] {
            let mut f = Factorization::new(
                &a,
                &Backend::Schur {
                    border,
                    num_workers,
                },
            )?;
            assert!(matches!(f.factors, Factors::Bordered(_)));
            let err = f
                .solve(&a, &[16000001., 16000000., 32000000., 1e10])
                .unwrap_err();
            assert!(err.to_string().contains("singular"), "{err}");
        }
    }
    Ok(())
}

#[test]
fn independent_load_does_not_mask_singular_block() {
    assert_inconsistent(
        [
            [1., 1., 16., 0.],
            [17., 16., 16., 0.],
            [18., 17., 32., 0.],
            [0., 0., 0., 1.],
        ],
        [1., 0., 0., 1024.],
    );
}

#[test]
fn zero_state_ladders_step_through_subnormal_attenuation() -> Result<()> {
    use crate::{CircuitBuilder, Config, Method, Simulator, Source, GROUND};
    for (stages, dt) in [(45, 1e-14), (500, 1e-7)] {
        for lr in [false, true] {
            let run = |osdi_workers| -> Result<_> {
                let mut b = CircuitBuilder::new();
                let mut previous = b.private_node();
                b.voltage(previous, GROUND, Source::Pwl(vec![(0., 0.), (dt, 1.)]));
                let mut nodes = Vec::new();
                for _ in 0..stages {
                    let node = b.private_node();
                    if lr {
                        b.inductor(previous, node, 1e-6);
                        b.resistor(node, GROUND, 1.);
                    } else {
                        b.resistor(previous, node, 64.);
                        b.capacitor(node, GROUND, 1e-6 / 64.);
                    }
                    nodes.push(node);
                    previous = node;
                }
                let config = Config {
                    method: Method::BackwardEuler,
                    initial_step: dt,
                    max_step: dt,
                    adaptive: false,
                    osdi_workers,
                    ..Config::default()
                };
                let mut sim = Simulator::new(b.build()?, config, vec![], false)?;
                let (step, _) = sim.step(dt)?;
                assert_eq!(step.end, dt);
                assert!(step.first.iter().all(|&v| v == 0.));
                let x = &step.last;
                // Both ladders have a 1 us time constant per stage.
                // The remote end is below the representable range.
                let d = 2. + 1e-6 / dt;
                let ratio = 2. / (d + (d * d - 4.).sqrt());
                assert!((x[nodes[0].0] / ratio - 1.).abs() < 1e-12);
                assert!(nodes.iter().any(|n| x[n.0].is_subnormal()));
                assert_eq!(x[previous.0], 0.);
                Ok(x.iter().map(|v| v.to_bits()).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
    }
    Ok(())
}

#[test]
fn high_resistance_tied_dc_islands() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    for n in [3, 4] {
        for power in 7..=13 {
            let mut b = CircuitBuilder::new();
            let nodes: Vec<_> = (0..n).map(|_| b.private_node()).collect();
            for pair in nodes.windows(2) {
                b.resistor(pair[0], pair[1], 0.1);
            }
            // The left branch carries no current. Both its endpoints
            // should be at zero after restoring the common voltage.
            b.current(nodes[2], nodes[1], Source::Dc(1e-3));
            let tie = if n == 3 { nodes[1] } else { nodes[0] };
            b.resistor(tie, GROUND, 10_f64.powi(power));
            let circuit = b.build()?;
            let run = |workers| -> Result<_> {
                circuit.set_osdi_workers(workers);
                let x = circuit.dc(0., &Backend::Sparse)?;
                for (i, node) in nodes.iter().enumerate() {
                    let expected = if i < 2 { 0. } else { -1e-4 };
                    assert!((x[node.0] - expected).abs() < 1e-18, "{x:?}");
                }
                Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
    }
    Ok(())
}

#[test]
fn shift_allowance_is_capped_by_the_restored_island() {
    let mut a = Matrix::new(4);
    a.replace_row(0, vec![(0, 1.), (1, -1.)]);
    a.replace_row(1, vec![(0, -1.), (1, 2. + 2_f64.powi(-30)), (2, -1.)]);
    a.replace_row(2, vec![(1, -1.), (2, 1.)]);
    a.add(3, 3, 1.);
    let b = [0., 1., -1., 1e9];
    // One ulp at this offset exceeds the island's error budget.
    // The independent large load must not increase it.
    let offset = 2_f64.powi(22);
    let mut x = [offset.next_up(), offset, offset - 1., b[3]];
    let err = verify_live(&a, &b, &mut x).unwrap_err();
    assert_eq!(x[1], 0.);
    assert!(err.to_string().contains("backward error"));
}

#[test]
fn subnormal_lift_checks_returned_solution() {
    let mut a = Matrix::new(1);
    a.add(0, 0, 10000.);
    let b = [3e-320];
    assert!(fresh_solve(&a, &b, RankPolicy::Strict, 1, |_, v| v).is_err());
    for backend in [Backend::Auto, Backend::Sparse] {
        assert!(solve(&a, &b, &backend).is_err());
    }
}

#[test]
fn feedback_with_small_series_resistance_is_well_scaled() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let p = b.node("n1");
    let i = b.node("in");
    let o = b.node("out");
    let buf = b.node("buf");
    b.current(GROUND, p, Source::Dc(1.1e-6));
    b.resistor(p, i, 1e-10);
    b.resistor(i, o, 1e6);
    b.vcvs(o, GROUND, GROUND, i, 1e6);
    b.vcvs(buf, GROUND, o, GROUND, 1.3);
    b.resistor(buf, GROUND, 1000.);
    let c = b.build()?;
    for backend in [Backend::Auto, Backend::Sparse] {
        let x = c.dc_op(0., &c.initial(), &backend)?;
        // The assembled input diagonal rounds the 1 uS feedback to one ulp.
        let expected = -1.1 / (1. + ((1e10_f64 + 1e-6) - 1e10));
        assert!((x[o.0] - expected).abs() < 1e-10, "{x:?}");
        assert!((x[buf.0] - 1.3 * x[o.0]).abs() < 1e-12);
    }
    Ok(())
}

#[test]
fn inconsistent_five_by_five_is_singular() {
    assert_inconsistent(
        [
            [-26., 30., 29., -22., 11.],
            [33., 37., -43., -27., 0.],
            [48., -23., 24., -30., 19.],
            [40., 22., -42., -12., 8.],
            [22., 4., 9., -20., 15.],
        ],
        [0., 0., 0., 0., 1.],
    );
}

#[test]
fn inconsistent_proportional_columns_are_singular() {
    assert_inconsistent(
        [[36., 896., 672.], [0., 1152., 864.], [28., 36., 27.]],
        [0., 0., 1.],
    );
}

#[test]
fn large_transconductance_preserves_voltage_constraints() -> Result<()> {
    use crate::{CircuitBuilder, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let p = b.node("1");
    let q = b.node("2");
    let branch = b.voltage(p, GROUND, Source::Dc(1.));
    b.resistor(p, GROUND, 0.5);
    b.vccs(p, GROUND, q, GROUND, 1e16);
    b.resistor(q, GROUND, 1.);
    let c = b.build()?;
    for workers in [1, 20] {
        c.set_osdi_workers(workers);
        let x = c.dc_op(0., &c.initial(), &Backend::Auto)?;
        assert_eq!([x[p.0], x[q.0], x[branch.0]], [1., 0., -2.]);
    }
    Ok(())
}

#[test]
fn mos_drain_with_one_ulp_shunt_has_full_rank() -> Result<()> {
    off_state_leakage(2_f64.powi(-39), None, 1e-12)
}

#[test]
fn off_state_mos_preserves_fractional_ulp_leakage() -> Result<()> {
    off_state_leakage(1.25e-12, None, 1e-6)
}

#[test]
fn off_state_mos_keeps_sub_ulp_leak_resistor() -> Result<()> {
    off_state_leakage(1.25e-12, Some(2e12), 1e-12)
}

#[test]
fn off_state_mos_converges_with_one_teraohm_leak() -> Result<()> {
    off_state_leakage(1.25e-12, Some(1e12), 1e-12)
}

fn off_state_leakage(gmin: f64, leak: Option<f64>, tol: f64) -> Result<()> {
    use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let p = b.node("p");
    let mut mos = Mos1::new(MosType::Nmos, d, GROUND, GROUND, GROUND);
    // Off channel, leakage comparable to an ulp of resistor conductance.
    mos.isat = 0.;
    mos.gmin = gmin;
    b.current(GROUND, p, Source::Dc(mos.gmin));
    b.resistor(p, d, 0.0001220703125);
    if let Some(r) = leak {
        b.resistor(d, GROUND, r);
    }
    let expected = gmin / (gmin + leak.map_or(0., f64::recip));
    b.mos1(mos);
    let c = b.build()?;
    let solve = |workers| -> Result<_> {
        let c = c.worker_clone()?;
        c.set_osdi_workers(workers);
        let x = c.dc_op(0., &c.initial(), &Backend::Auto)?;
        assert_eq!(c.dc_stats().portfolio_index, None);
        assert!(
            (x[d.0] - expected).abs() < tol && (x[p.0] - expected).abs() < tol,
            "{x:?}"
        );
        Ok([x[d.0].to_bits(), x[p.0].to_bits()])
    };
    assert_eq!(solve(1)?, solve(20)?);
    Ok(())
}

#[test]
fn original_units_cannot_select_a_vanishing_scaled_pivot() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 2.);
    a.add(0, 1, 8192.);
    a.add(1, 0, 1.);
    let lu = Dense::factor(&a, false)?;
    assert_eq!(lu.piv, [1, 0]);
    assert_eq!(lu.solve_into(&[8194., 1.], Vec::new()), [1., 1.]);
    Ok(())
}

#[test]
fn bridge_replay_requires_an_accurate_original_order_solution() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 1.7);
    a.add(0, 1, 0.3 * 32768.);
    a.add(1, 0, 1.);
    let mut f = Factorization::with_pivoting(&a, &Backend::Auto, 1, false)?;
    let mut replay = f.bridge_replay(&a).unwrap();
    assert_eq!(replay.solve_checked(&a, &[1.7, 1.])?.0, [1., 0.]);
    // Original-order back substitution loses the prescribed voltage
    // to cancellation. The guarded factor keeps the constraint intact.
    let b = [1., 0.];
    assert!(replay.solve_checked(&a, &b).is_err());
    let (x, metrics) = replay.solve(&a, &b)?;
    assert!(metrics.sparse_fallback);
    assert_eq!(x[0], 0.);
    assert_eq!(f.solve(&a, &b)?.0[0], 0.);
    Ok(())
}

#[test]
fn condition_warning_retries_a_full_rank_matrix_above_the_pivot_cutoff() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 1.);
    a.add(0, 1, 1.);
    a.add(1, 0, 1.);
    a.add(1, 1, 1. + 3. * f64::EPSILON);
    assert!(matches!(Dense::factor(&a, true), Err(e) if e.to_string().contains("ill-conditioned")));
    let run = |workers| -> Result<_> {
        let mut f = Factorization::with_workers(&a, &Backend::Auto, workers)?;
        let (x, metrics) = f.solve(&a, &[0., 3. * f64::EPSILON])?;
        assert!(metrics.sparse_fallback);
        assert_eq!(x[0], -x[1]);
        assert!((x[1] - 1.).abs() <= 4. * f64::EPSILON);
        Ok(x[1].to_bits())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn dense_rejects_roundoff_pivot_on_dependent_rows() {
    let mut a = Matrix::new(2);
    for (i, [u, v]) in [[28., 21.], [36., 27.]].into_iter().enumerate() {
        a.add(i, 0, u);
        a.add(i, 1, v);
    }
    let err = solve(&a, &[0., 1.], &Backend::Auto).unwrap_err();
    assert!(err.to_string().contains("singular"), "{err}");
    assert!(Dense::factor(&a, false).is_err());
}

#[test]
fn dense_keeps_weak_mos_drain_conductance() -> Result<()> {
    use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
    let mut b = CircuitBuilder::new();
    let d = b.node("d");
    let g = b.node("g");
    let mut m = Mos1::new(MosType::Nmos, d, g, GROUND, GROUND);
    m.lambda = 0.;
    m.gmin = 1e-15;
    b.mos1(m);
    b.voltage(g, GROUND, Source::Dc(1.));
    let c = b.build()?;
    let (a, _) = c.jacobians(0., &[1., 1., 0.])?;
    assert_eq!(a.get(d.0, d.0), 1e-15);
    assert!(a.get(d.0, g.0) > 1e-4);
    let expected = [0.75, 0., 1e-9];
    let rhs = a.product(&expected);
    for workers in [1, 20] {
        let mut f = Factorization::with_workers(&a, &Backend::Auto, workers)?;
        assert!(f.is_dense());
        let (x, _) = f.solve_checked(&a, &rhs)?;
        assert_eq!(x, expected);
        assert!(a.backward_error(&x, &rhs) <= f64::EPSILON);
    }
    Ok(())
}

#[test]
fn row_scaling_matches_division_bit_for_bit() {
    let tiny = f64::from_bits(1);
    let check = |divisor: f64, multiply: bool| {
        let scaling = RowScale::new(divisor);
        assert_eq!(matches!(scaling, RowScale::Multiply(_)), multiply);
        for v in [
            0.,
            -0.,
            tiny,
            -tiny,
            3. * tiny,
            f64::MIN_POSITIVE.next_down(),
            f64::MIN_POSITIVE,
            -1.25,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::from_bits(0x7ff8_0000_0000_0042),
        ] {
            assert_eq!(
                scaling.apply(v).to_bits(),
                (v / divisor).to_bits(),
                "{v:e} / {divisor:e}"
            );
        }
    };
    for exp in 1..=2045 {
        check(f64::from_bits(exp << 52), true);
    }
    for divisor in [
        0.,
        -0.,
        tiny,
        f64::from_bits(1 << 51),
        f64::from_bits(2046 << 52),
        1.5,
        -2.,
        f64::INFINITY,
        f64::NAN,
    ] {
        check(divisor, false);
    }
}

#[test]
fn dense_elimination_applies_zero_multipliers_to_signed_zero() -> Result<()> {
    let mut a = Matrix::new(3);
    a.replace_row(1, vec![(1, 2.), (2, -0.)]);
    a.add(2, 2, 2.);
    for upper in [-1., 1.] {
        a.replace_row(0, vec![(0, 2.), (2, upper)]);
        let f = Dense::factor(&a, true)?;
        let expected = -0.0_f64 - 0. * (upper / 2.);
        assert_eq!(f.lu[5].to_bits(), expected.to_bits());
    }
    Ok(())
}

#[test]
fn dense_zero_coefficients_preserve_ieee_bits() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 2.);
    a.add(1, 1, 4.);
    let mut lu = Lu::Dense(Dense::factor(&a, true)?);
    let mut x = Vec::new();
    let zero = std::hint::black_box(0.);
    for b in [
        [-0., -4.],
        [-2., -0.],
        [-0., 4.],
        [f64::from_bits(3), -f64::from_bits(5)],
        [f64::INFINITY, 4.],
        [2., f64::NEG_INFINITY],
        [f64::from_bits(0x7ff8_0000_0000_0042), 0.],
    ] {
        // Both triangular passes must evaluate the off-diagonal product.
        let first = b[0] / 2.;
        let second = b[1] / 4. - zero * first;
        let expected = [first - zero * second, second].map(f64::to_bits);
        let Lu::Dense(f) = &lu else { unreachable!() };
        x = f.solve_into(&b, x);
        assert_eq!([x[0], x[1]].map(f64::to_bits), expected);
        let mut probe = [first, b[1] / 4.];
        f.solve_scaled(&mut probe, true, &mut [f64::NAN; 2]);
        assert_eq!(probe.map(f64::to_bits), expected);
        let mut in_place = b;
        lu.solve_in_place(&mut in_place);
        assert_eq!(in_place.map(f64::to_bits), expected);
    }
    Ok(())
}

#[test]
fn dense_refinement_reuses_residual_and_correction() -> Result<()> {
    // Back substitution rounds the first unknown to zero before refinement.
    let tiny = 2_f64.powi(-60);
    let mut a = Matrix::new(2);
    a.add(0, 0, 1.5);
    a.add(0, 1, 1.);
    a.add(1, 0, 1.);
    a.add(1, 1, tiny);
    let mut f = Factorization::new(&a, &Backend::Auto)?;
    assert!(f.is_dense());
    let mut x = Vec::new();
    let mut buffers = None;
    for (drive, refactor) in [(1., false), (-2., false), (0.5, true)] {
        if refactor {
            f = f.refactor_dense_dc(&a, true).unwrap();
        }
        x = f.solve_checked_into(&a, &[drive, 0.], x)?.0;
        assert_eq!(x[0].to_bits(), (-tiny * drive).to_bits());
        assert_eq!(x[1].to_bits(), drive.to_bits());
        let work = f.refinement().unwrap();
        assert_eq!((work.residual.len(), work.candidate.len()), (2, 2));
        // An accepted correction swaps the candidate and output.
        let mut pair = [x.as_ptr(), work.candidate.as_ptr()];
        pair.sort_unstable();
        let current = (work.residual.as_ptr(), pair);
        assert_eq!(*buffers.get_or_insert(current), current);
    }
    Ok(())
}

#[test]
fn dense_radix_two_rows_scale_each_rhs_before_pivoting() -> Result<()> {
    let tiny = f64::from_bits(1);
    let mut a = Matrix::new(3);
    a.add(0, 0, 1.25);
    a.add(0, 1, -1.);
    a.add(1, 0, 1.75 * 2_f64.powi(900));
    a.add(2, 2, 3. * tiny);
    let f = Dense::factor(&a, true)?;
    assert_eq!(f.row_divisors, [1., 2_f64.powi(900), 2. * tiny]);
    assert_eq!(f.piv[0], 1);
    assert_eq!(f.lu[0], 1.75);
    assert_eq!(f.lu[8], 1.5);
    for x in [[1., 2., 1.], [-2., 0.5, -1.]] {
        assert_eq!(f.solve_into(&a.product(&x), Vec::new()), x);
    }
    Ok(())
}

#[test]
fn homogeneous_newton_correction_uses_live_terms_and_preserves_cancellation() -> Result<()> {
    // The frozen pattern includes an inactive coupling to a driven
    // terminal. The next numeric stamp turns it back on.
    let mut a = Matrix::new(3);
    for (i, j, v) in [(0, 0, 1.), (0, 2, -1.), (1, 1, 1.), (1, 2, -1.), (2, 2, 1.)] {
        a.add(i, j, v);
    }
    a.freeze();
    let rhs = [0., 0., 1.];
    let run = |workers| -> Result<_> {
        let mut f = SparseFactor::analyze(&a)?;
        f.set_workers(workers);
        let map = f.csr_to_csc().to_vec();
        let mut values = Csc::from(&a).values;
        values[map[1]] = 0.;
        let mut trial = [1e-29, 1., 1.];
        let value = |s: usize, _| values[map[s]];
        assert_eq!(a.residual_check(&trial, &rhs, None, value, 1).eta, 1.);
        project_homogeneous(a.flat.as_ref().unwrap(), &map, &values, &rhs, &mut trial);
        assert_eq!(trial, [0., 1., 1.]);
        assert_eq!(a.residual_check(&trial, &rhs, None, value, 1).eta, 0.);
        f.factor_csc(&values)?;
        let mut x = f.solve_csc(&a, &values, &rhs, workers)?;
        assert_eq!(x, trial);
        values[map[1]] = -1.;
        f.refactor_csc(&values)?;
        let next = f.solve_csc(&a, &values, &rhs, workers)?;
        assert_eq!(next, [1.; 3]);
        x.extend(next);
        Ok(x.into_iter().map(f64::to_bits).collect::<Vec<_>>())
    };
    assert_eq!(run(1)?, run(20)?);
    Ok(())
}

#[test]
fn symbolic_csc_reuse_checks_every_bit_and_forced_pivot() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 2.);
    a.add(1, 0, 1.);
    a.add(1, 1, 4.);
    a.freeze();
    let mut lu = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
    let f = lu.sparse_numeric().unwrap();
    let stamp = [2., 0., 4.];
    let k = 3_f64;
    assert!(!f.reuse_stage(k, &stamp, 0));
    f.factor_csc(&stamp)?;
    f.record_stage(k, &stamp);
    assert_eq!(f.solve_csc(&a, &stamp, &[2., 8.], 1)?, [1., 2.]);
    assert!(f.reuse_stage(k, &stamp, 0));
    assert!(!f.reuse_stage(k.next_up(), &stamp, 0));
    assert_eq!(f.solve_csc(&a, &stamp, &[4., -4.], 20)?, [2., -1.]);
    assert!(!f.reuse_stage(k, &stamp, 4));
    assert!(!f.reuse_stage(k, &[2., -0., 4.], 1));
    assert!(!f.reuse_stage(k, &[2., 0., 4_f64.next_up()], 0));
    assert!(f.factor_csc(&[0., 0., 4.]).is_err());
    assert!(!f.reuse_stage(k, &stamp, 0));
    Ok(())
}

#[test]
fn subnormal_newton_rhs_uses_current_csc_values() -> Result<()> {
    let mut a = Matrix::new(2);
    a.add(0, 0, 1.);
    a.add(1, 0, 2.);
    a.add(1, 1, 1.);
    a.freeze();
    let mut f = SparseFactor::analyze(&a)?;
    let csc = [1., 2., 37.];
    let rhs = [0., 1e-316];
    f.factor_csc(&csc)?;
    let correction = f.solve_csc(&a, &csc, &rhs, 20)?;
    assert_eq!(correction, [0., rhs[1] / 37.]);
    assert!(fresh_solve(&a, &rhs, RankPolicy::Strict, 1, |_, _| 0.).is_err());
    Ok(())
}

#[test]
fn small_segmented_solve_matches_serial_bits_without_dispatch() -> Result<()> {
    // A 3072-row source level feeds a 1024-row level. Four long
    // rows give both the solve and residual enough segments to fan out.
    let mut a = Matrix::new(4096);
    for i in 0..4096 {
        a.add(i, i, 3.);
    }
    for i in 0..1024 {
        a.add(i, 1024 + i, -0.25);
    }
    for i in 0..4 {
        for j in 1024..4096 {
            a.add(i, j, -0.0001);
        }
    }
    a.freeze();
    let mut factor = SparseFactor::analyze(&a)?;
    let csc = factor.values.clone();
    factor.factor_csc(&csc)?;
    let rhs = [0.7, -0., 1.1, -0.2].repeat(1024);
    let expected = factor.solve_csc(&a, &csc, &rhs, 1)?;
    let epoch = || WORKERS.with_borrow(|pool| pool.shared.epoch.load(Ordering::Relaxed));
    let before = epoch();
    factor.set_workers(20);
    let actual = factor.solve_csc(&a, &csc, &rhs, 20)?;
    assert!(all_rows(8192, 20, |i| i < 8192)?);
    assert_eq!(epoch(), before);
    assert!(actual
        .iter()
        .zip(expected)
        .all(|(x, y)| x.to_bits() == y.to_bits()));
    Ok(())
}

#[test]
fn small_sparse_solve_keeps_batches_and_permutation_on_caller() -> Result<()> {
    // Enough rows for both passes to dispatch without the solve work gate.
    let n = 16_384;
    let pattern = CscPattern {
        n,
        col_ptr: (0..=n).collect(),
        row_idx: (0..n).collect(),
    };
    let values = vec![3.; n];
    let mut lu = HelixLu::analyze(&pattern, &values, 1)?;
    lu.factor(&values)?;
    let rhs = [0.7, -0., 1.1, -0.2].repeat(n / 4);
    let mut work = vec![0.; n];
    let mut expected = rhs.clone();
    lu.solve(&mut expected, &mut work);
    let epoch = || WORKERS.with_borrow(|pool| pool.shared.epoch.load(Ordering::Relaxed));
    let before = epoch();
    for workers in [6, 12, 20] {
        lu.set_workers(workers);
        let mut actual = rhs.clone();
        lu.solve(&mut actual, &mut work);
        assert_eq!(epoch(), before);
        assert!(actual
            .iter()
            .zip(&expected)
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
    Ok(())
}

#[test]
fn balance_scan_uses_helpers_and_matches_serial_at_chunk_boundaries() -> Result<()> {
    let caller = std::thread::current().id();
    for rows in [2 * CHUNK_ROWS, 7_743, 8192, 16_383, 16_384, 16_385] {
        let helper_ran = AtomicBool::new(false);
        assert!(all_rows(rows, 20, |i| {
            if std::thread::current().id() != caller {
                helper_ran.store(true, Ordering::Relaxed);
            }
            i < rows
        })?);
        assert_eq!(helper_ran.into_inner(), rows >= 16_384);
        for failed in [0, CHUNK_ROWS - 1, CHUNK_ROWS, 8191, 8192, rows - 1, rows] {
            let failed = failed.min(rows);
            let balanced = |i| i != failed;
            let serial = all_rows(rows, 1, balanced)?;
            assert_eq!(serial, failed == rows);
            assert_eq!(all_rows(rows, 20, balanced)?, serial);
        }
    }
    Ok(())
}

#[test]
fn reduced_residual_slots_match_ordered_scalar_terms() -> Result<()> {
    let mut a = Matrix::new(7);
    for i in 0..7 {
        for j in 0..i {
            a.add(i, j, 1.);
        }
    }
    a.freeze();
    let plan = ReducedPlan::analyze(&a)?;
    let ResidualSlots::U16(pairs) = &plan.slots.residual_slots else {
        panic!("expected narrow reduced slots");
    };
    let x = [1e16, -1e16, 0.3, -0., -0.7, 1e-22, 1.];
    let values: Vec<_> = (0..a.nnz())
        .map(|s| 1. + (s % 3) as f64 * f64::EPSILON)
        .collect();
    for i in 0..a.dim() {
        let row = &pairs[a.row_slots(i)];
        let actual = csc_row_sum(
            row.iter().map(|&[s, j]| (s as usize, j as usize)),
            &values,
            &x,
            0.125,
        );
        let mut expected = [0., 0.125, 0_f64];
        for (s, &(j, _)) in a.row_slots(i).zip(a.row(i)) {
            let a = values[plan.slots.csr_to_csc[s]];
            let term = a * x[j];
            expected[0] += term;
            expected[1] += term.abs();
            expected[2] = expected[2].max(a.abs());
        }
        assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
    }
    Ok(())
}

#[test]
fn full_mna_residual_slots_and_zero_copy_certify_are_bit_exact() -> Result<()> {
    // At 256 columns the last slot is exactly u16::MAX. Explicit zeros
    // are still structural slots and take the next case over that limit.
    for n in [256, 257] {
        let mut a = Matrix::new(n);
        for i in 0..n {
            for j in 0..n {
                a.add(i, j, if i == j { 2. } else { 1. });
                if i != j {
                    a.add(i, j, -1.);
                }
            }
        }
        a.freeze();
        let mut factor = Factorization::symbolic_sparse(&a, 1, &OnceLock::new())?;
        let lu = factor.sparse_numeric().unwrap();
        let plan = &lu.map.plan;
        assert!(matches!(
            (n, &plan.residual_slots),
            (256, ResidualSlots::U16(_)) | (257, ResidualSlots::U32(_))
        ));
        let values: Vec<_> = (0..a.nnz())
            .map(|s| 1. + (s % 13) as f64 * f64::EPSILON)
            .collect();
        let x: Vec<_> = (0..n)
            .map(|i| [1e16, -1e16, 0.3, -0., -0.7][i % 5])
            .collect();
        for i in 0..n {
            let actual = plan
                .residual_slots
                .row_sum(a.row_slots(i), &values, &x, 0.125)
                .unwrap();
            let mut expected = [0., 0.125, 0_f64];
            for (s, &(j, _)) in a.row_slots(i).zip(a.row(i)) {
                let v = values[plan.csr_to_csc[s]];
                let term = v * x[j];
                expected[0] += term;
                expected[1] += term.abs();
                expected[2] = expected[2].max(v.abs());
            }
            assert_eq!(actual.map(f64::to_bits), expected.map(f64::to_bits));
        }
        let stamp = Csc::from(&a).values;
        lu.factor_csc(&stamp)?;
        assert!(lu.backend.unscaled_input().is_some());
        lu.values.fill(-7.);
        // Signed zero may change during elimination of structural zeros.
        let mut reference = x.clone();
        lu.solve(&mut reference, &mut vec![0.; n]);
        let mut solution = Vec::new();
        for workers in [1, 4, 8] {
            lu.set_workers(workers);
            lu.solve_csc_deferred(&a, &stamp, &x, workers, &mut solution)?;
            assert!(lu.has_pending());
            let scans = lu.map.plan.residual_scans.load(Ordering::Relaxed);
            assert!(lu.certify_pending(&a, workers, RankPolicy::NonlinearNewton)?);
            assert_eq!(
                lu.map.plan.residual_scans.load(Ordering::Relaxed),
                scans + 1
            );
            assert!(lu.values.iter().all(|&v| v == -7.));
            assert!(lu.pending_x.is_empty());
            assert!(lu.same_values(&a));
            assert!(crate::sparse_lu::same_stamp(&solution, &reference));
        }
    }

    // Exercise both ways to require refinement. Compare the decision and
    // the final correction with immediate certification, including errors.
    for workers in [1, 4, 8] {
        for warning in [false, true] {
            let (a, stamp) = directed_weak_pair(if warning { -0. } else { -1. });
            let mut factor = Factorization::symbolic_sparse(&a, workers, &OnceLock::new())?;
            let lu = factor.sparse_numeric().unwrap();
            lu.factor_csc(&stamp)?;
            let b = [2., if warning { 1. } else { 0. }, 0.];
            let mut raw = Vec::new();
            lu.solve_csc_deferred(&a, &stamp, &b, workers, &mut raw)?;
            assert!(lu.has_pending());
            if !warning {
                raw[0] += 1e-3;
                lu.csc_candidate[b.len()] = raw[0];
            }
            let policy = RankPolicy::NonlinearNewton;
            let decision = lu.certify_pending(&a, workers, policy);
            assert_eq!(lu.csc_warning, Some(warning));
            assert_eq!(lu.map.plan.residual_scans.load(Ordering::Relaxed), 1);
            assert!(!lu.has_pending());
            let mut expected = raw.clone();
            let reference = lu
                .certify_csc_existing(&a, &stamp, &b, workers, &mut expected, policy)
                .map(|()| crate::sparse_lu::same_stamp(&expected, &raw));
            assert_eq!(
                decision.map_err(|e| e.to_string()),
                reference.map_err(|e| e.to_string())
            );
            assert!(crate::sparse_lu::same_stamp(&lu.pending_x, &expected));
            if !warning {
                assert!(!crate::sparse_lu::same_stamp(&expected, &raw));
            }
        }
    }
    Ok(())
}

#[test]
fn residual_division_guard_matches_rounded_quotient() {
    for eta in [
        0.,
        f64::from_bits(1),
        f64::MIN_POSITIVE,
        f64::EPSILON,
        0.1,
        1.,
        f64::MAX,
    ] {
        for scale in [ETA_FLOOR.next_up(), 0.3, 1., 1.7, 3., f64::MAX] {
            let p = eta * scale;
            for r in [-0., p.next_down(), p, p.next_up(), f64::MAX] {
                if r.is_finite() {
                    let mut check = ResidualCheck {
                        eta,
                        ..Default::default()
                    };
                    check.row(1., r, scale, 1., 1);
                    assert_eq!(check.eta.to_bits(), eta.max(r.abs() / scale).to_bits());
                }
            }
        }
    }
}

#[test]
fn residual_retains_product_and_sum_roundoff() {
    let delta = 2_f64.powi(-27);
    let mut a = Matrix::new(3);
    a.add(0, 0, 1. + delta);
    a.add(1, 0, 1.);
    a.add(1, 1, 1e16);
    a.add(1, 2, -1e16);
    let mut residual = [0.; 3];
    a.residual_check(
        &[1. - delta, 1., 1.],
        &[1., 1., 0.],
        Some(&mut residual),
        |_, v| v,
        1,
    );
    assert_eq!(residual, [delta * delta, delta, 0.]);
}

#[test]
fn sparse_prescreen_and_compensated_rows_match_serial_bits() -> Result<()> {
    let n = 4099;
    let mut a = Matrix::new(n);
    for i in 0..n {
        a.add(i, i, 2.);
        if i != 0 {
            a.add(0, i, 0.125);
        }
    }
    let x = vec![1.; n];
    let b = a.product(&x);
    for packed in [false, true] {
        if packed {
            a.freeze();
        }
        let mut bad = x.clone();
        bad[2048] = 1.01;
        let measure = |workers| {
            let mut r = vec![0.; n];
            let check = a.measure_rows::<false>(
                &bad,
                &b,
                Some(&mut r),
                |i, v| v + (i % 3) as f64 * f64::EPSILON,
                workers,
            );
            r.extend([check.eta, check.scaled_residual, check.scaled_rhs]);
            r.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        };
        let serial = measure(1);
        for workers in [1, 12, 20] {
            assert!(a.residual_passes(&x, &b, workers));
            assert!(!a.residual_passes(&bad, &b, workers));
            assert_eq!(serial, measure(workers));
            let mut f = Factorization::with_workers(&a, &Backend::Sparse, workers)?;
            let reference = f
                .solve_checked_impl::<false>(&a, &b, Vec::new(), RankPolicy::Strict)?
                .0;
            assert!(crate::sparse_lu::same_stamp(
                &reference,
                &f.solve_checked(&a, &b)?.0
            ));
        }
    }
    Ok(())
}

#[test]
fn dense_prescreen_defers_uncertain_and_nonfinite_rows() {
    let mut a = Matrix::new(2);
    a.replace_row(0, vec![(0, 1.), (1, -1.)]);
    // The high sum loses the entire RHS. Only the relative gate fires.
    let b = [2_f64.powi(-60), 0.];
    let x = [1., 1.];
    let check = a.residual_check(&x, &b, Some(&mut [0.; 2]), |_, v| v, 1);
    assert!(check.eta < REFINEMENT_GATE && check.relative() > RELATIVE_LIMIT);
    assert!(!a.dense_residual_passes(&x, &b));

    // Dividing by the row scale rounds a nonzero RHS to zero.
    let huge = 2_f64.powi(1023);
    a.replace_row(0, vec![(0, huge), (1, -huge)]);
    let tiny = f64::from_bits(1);
    assert!(!a.dense_residual_passes(&[2_f64.powi(-1000); 2], &[tiny, 0.]));

    for zero in [0., -0.] {
        a.replace_row(0, vec![(0, 1.), (1, zero)]);
        assert!(a.dense_residual_passes(&[1., -0.], &[1., 0.]));
        for v in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            assert!(!a.dense_residual_passes(&[1., v], &[1., 0.]));
        }
    }
    // The rounded gate product is one minsub. At this scale only the
    // scaled residual matters, so a one-minsub error is acceptable.
    let rhs = 4e12 * tiny;
    let x = [rhs - tiny, 0.];
    assert_eq!(REFINEMENT_GATE * (rhs + x[0]), tiny);
    assert_eq!(a.backward_error(&x, &[rhs, 0.]), 0.);
    assert!(a.dense_residual_passes(&x, &[rhs, 0.]));
    assert!(!a.dense_residual_passes(&[f64::MAX, 0.], &[f64::MAX, 0.]));
}

#[test]
fn eta_floor_is_inclusive_and_preserves_the_scaled_residual() {
    let mut a = Matrix::new(2);
    a.add(0, 0, 1.);
    a.add(1, 1, 1.);
    let floor = f64::MIN_POSITIVE / f64::EPSILON;
    let x = [0., 1.];
    assert_eq!(a.backward_error(&x, &[floor, 1.]), 0.);
    assert!(a.dense_residual_passes(&x, &[floor, 1.]));
    assert_eq!(a.backward_error(&x, &[floor.next_up(), 1.]), 1.);
    assert!(!a.dense_residual_passes(&x, &[floor.next_up(), 1.]));
    let b = [floor, 0.];
    let check = a.residual_check(&[0.; 2], &b, Some(&mut [0.; 2]), |_, v| v, 1);
    assert_eq!(check.eta, 0.);
    assert_eq!(check.relative(), 1.);
    assert!(!a.dense_residual_passes(&[0.; 2], &b));
}

// A dense factor is serial. Dispatch independent systems so the 20T
// runs actually use twenty workers. The baseline always computes the
// original compensated residual, including on the easy systems.
fn dense_four_way_parity(cases: &[(Matrix, Vec<f64>)]) -> Result<Vec<Vec<u64>>> {
    assert!(cases.len() >= 20);
    let run = |workers, prescreen| -> Result<_> {
        let mut bits = vec![Vec::new(); cases.len()];
        parallel(&mut bits, workers, 1, |i, result| {
            let (a, b) = &cases[i];
            let mut f = Factorization::with_workers(a, &Backend::Auto, workers)?;
            assert!(f.is_dense());
            let (x, _) = if prescreen {
                f.solve_checked(a, b)?
            } else {
                f.solve_checked_impl::<false>(a, b, Vec::new(), RankPolicy::Strict)?
            };
            *result = x.into_iter().map(f64::to_bits).collect();
            Ok(())
        })?;
        Ok(bits)
    };
    let baseline = run(1, false)?;
    assert_eq!(baseline, run(20, false)?, "baseline 20T");
    assert_eq!(baseline, run(1, true)?, "candidate 1T");
    assert_eq!(baseline, run(20, true)?, "candidate 20T");
    Ok(baseline)
}

#[test]
fn dense_prescreen_four_way_scaled_solutions() -> Result<()> {
    let mut cases = Vec::new();
    for n in 1..=DENSE_MAX {
        let mut a = Matrix::new(n);
        for i in 0..n {
            let scale = 2_f64.powi(60 * i as i32 - 900);
            let row = (0..n)
                .map(|j| {
                    let v = if i == j {
                        3.7
                    } else {
                        ((i + 3 * j) % 7) as f64 / 64. - 3. / 64.
                    };
                    (j, scale * v)
                })
                .collect();
            a.replace_row(i, row);
        }
        if n % 2 == 0 {
            a.freeze();
        }
        let x: Vec<_> = (0..n).map(|j| (j as f64 + 1.) / 7.).collect();
        let b = a.product(&x);
        let trial = Dense::factor(&a, true)?.solve_into(&b, Vec::new());
        assert!(a.dense_residual_passes(&trial, &b));
        cases.push((a, b));
    }
    dense_four_way_parity(&cases)?;
    Ok(())
}

#[test]
fn dense_prescreen_four_way_signed_zero_subnormals_and_refinement() -> Result<()> {
    let mut diagonal = Matrix::new(1);
    diagonal.add(0, 0, 3.);
    let mut cases = vec![(diagonal.clone(), vec![-0.])];
    for k in 1..=10 {
        let tiny = f64::from_bits(3 * k);
        cases.push((diagonal.clone(), vec![tiny]));
        cases.push((diagonal.clone(), vec![-tiny]));
    }
    // This initial solve rounds x[0] to zero and requires correction.
    let mut a = Matrix::new(2);
    let small = 2_f64.powi(-60);
    a.replace_row(0, vec![(0, 1.5), (1, 1.)]);
    a.replace_row(1, vec![(0, 1.), (1, small)]);
    cases.push((a, vec![1., 0.]));
    // A weak reference still requires verification with a tiny residual.
    let mut weak = Matrix::new(2);
    weak.replace_row(0, vec![(0, 3. + 2_f64.powi(-30)), (1, -3.)]);
    weak.replace_row(1, vec![(0, -3.), (1, 3.)]);
    cases.push((weak, vec![1., -1.]));
    let bits = dense_four_way_parity(&cases)?;
    assert_eq!(bits[0], [(-0.0_f64).to_bits()]);
    assert_eq!(bits[1], [1]);
    assert_eq!(bits[bits.len() - 2], [(-small).to_bits(), 1_f64.to_bits()]);
    Ok(())
}

#[test]
fn dense_signed_zero_and_binary64_boundaries_are_bit_exact() -> Result<()> {
    let min = f64::MIN_POSITIVE;
    let tiny = f64::from_bits(1);
    let mut cases = Vec::new();
    let mut expected = Vec::new();
    for diagonal in [1., -1.] {
        let mut a = Matrix::new(1);
        a.add(0, 0, diagonal);
        for magnitude in [
            0.,
            tiny,
            tiny.next_up(),
            min.next_down(),
            min,
            min.next_up(),
        ] {
            for rhs in [magnitude, -magnitude] {
                cases.push((a.clone(), vec![rhs]));
                expected.push(vec![(rhs * diagonal).to_bits()]);
            }
        }
    }
    assert_eq!(dense_four_way_parity(&cases)?, expected);
    Ok(())
}

#[test]
fn dense_overflow_rejection_and_factor_reuse_are_bit_exact() -> Result<()> {
    let mut a = Matrix::new(1);
    a.add(0, 0, 0.5);
    // One RHS ULP separates a solution of MAX from 2^1024.
    let limit = f64::MAX / 2.;
    for workers in [1, 20] {
        let mut results = [0; 20];
        parallel(&mut results, workers, 1, |i, bits| {
            let sign = if i % 2 == 0 { 1. } else { -1. };
            let mut f = Factorization::with_workers(&a, &Backend::Auto, workers)?;
            let (x, _) = f.solve_checked(&a, &[sign * limit])?;
            assert_eq!(x[0].to_bits(), (sign * f64::MAX).to_bits());
            let err = f.solve_checked(&a, &[sign * limit.next_up()]).unwrap_err();
            assert!(
                err.to_string().contains("non-finite linear solution"),
                "{err}"
            );
            let (x, _) = f.solve_checked(&a, &[-0.])?;
            *bits = x[0].to_bits();
            Ok(())
        })?;
        assert_eq!(results, [(-0.0_f64).to_bits(); 20]);
    }
    Ok(())
}

#[test]
fn refine_only_when_the_unscaled_backward_error_requires_it() {
    // Wilkinson growth in the last U column spoils the first dense solve.
    let n = 31;
    let mut a = Matrix::new(n);
    for i in 0..n {
        for j in 0..i {
            a.add(i, j, -0.99);
        }
        if i < n - 1 {
            a.add(i, i, 1.);
        }
        a.add(i, n - 1, 1.);
    }
    let b: Vec<_> = (0..n).map(|i| (i + 1) as f64 / 7.).collect();
    let mut f = Factorization::new(&a, &Backend::Auto).unwrap();
    let initial = f.apply(&a, &b).unwrap();
    assert!(a.backward_error(&initial, &b) > REFINEMENT_GATE);
    let (refined, _) = f.solve_checked(&a, &b).unwrap();
    assert!(a.backward_error(&refined, &b) <= REFINEMENT_GATE);

    let exact: Vec<_> = (0..n).map(|i| a.get(i, n - 1)).collect();
    let initial = f.apply(&a, &exact).unwrap();
    assert!(a.backward_error(&initial, &exact) <= REFINEMENT_GATE);
    let (accepted, _) = f.solve_checked(&a, &exact).unwrap();
    assert!(accepted
        .iter()
        .zip(initial)
        .all(|(v, w)| v.to_bits() == w.to_bits()));
}

#[test]
fn large_schur_interface_retains_independent_local_blocks() {
    let n = 128;
    let mut a = Matrix::new(n);
    for i in 0..n / 2 {
        a.add(i, i, 3.);
        a.add(i, i + n / 2, 0.5);
        a.add(i + n / 2, i, 1.);
        a.add(i + n / 2, i + n / 2, 4.);
    }
    for num_workers in [1, 20] {
        let (x, m) = solve(
            &a,
            &vec![1.; n],
            &Backend::Schur {
                border: (n / 2..n).collect(),
                num_workers,
            },
        )
        .unwrap();
        assert!(!m.sparse_fallback);
        assert!(a.backward_error(&x, &vec![1.; n]) < 1e-15);
    }
}
#[test]
fn partition_currents_use_star_factors_and_satisfy_every_kcl_row() {
    let rail = 3;
    let mut a = Matrix::new(7);
    a.add(rail, rail, 4.);
    for (port, pads, sign) in [(1, [0, 5], 1.), (4, [2, 6], -1.)] {
        a.add(rail, port, sign);
        a.add(port, port, 1.);
        a.add(port, rail, -0.25);
        for i in pads {
            a.add(i, i, 2.);
            a.add(i, rail, -0.5);
            a.add(port, i, 0.125);
        }
    }
    let solution = [1., 2., -1., 4., 3., 2., 0.5];
    let rhs = a.product(&solution);
    for num_workers in [1, 2, 4] {
        let backend = Backend::Schur {
            border: vec![rail],
            num_workers,
        };
        let mut f = Factorization::new(&a, &backend).unwrap();
        assert!(matches!(&f.factors, Factors::Star(star) if star.aggregates.len()==2));
        assert_eq!(f.solve(&a, &rhs).unwrap().0, solution);
    }
}

#[test]
fn packed_capacitance_copies_support_device_and_contact_stamps() {
    let mut cap = Matrix::new(3);
    cap.add(0, 0, 2.);
    cap.add(0, 2, -1.);
    cap.add(2, 2, 1.);
    cap.freeze();

    let mut jac = cap.clone();
    jac.add(0, 0, 0.25);
    assert!(jac.flat.is_some());
    jac.add(0, 1, -0.25);
    assert_eq!(jac.row(0), &[(0, 2.25), (1, -0.25), (2, -1.)]);
    assert!(jac.row(1).is_empty());
    assert_eq!(jac.row(2), &[(2, 1.)]);

    let mut merged = cap.clone();
    merged.replace_row(2, vec![]);
    merged.add_scaled(&cap, -1.);
    assert_eq!(merged.row(0), &[(0, 0.), (2, 0.)]);
    assert_eq!(merged.row(2), &[(2, -1.)]);
    assert_eq!(cap.row(0), &[(0, 2.), (2, -1.)]);
    assert_eq!(cap.row(2), &[(2, 1.)]);
}

#[test]
fn chunked_product_rounds_subnormal_ties_and_overflow_bit_exactly() -> Result<()> {
    let tiny = f64::from_bits(1);
    let half_max = f64::MAX / 2.;
    // Halfway products round to the even significand, including signed zero.
    let cases = [
        (0.5, -tiny, -0.),
        (0.5, tiny, 0.),
        (0.5, 3. * tiny, f64::from_bits(2)),
        (0.5, -3. * tiny, -f64::from_bits(2)),
        (2., half_max, f64::MAX),
        (2., half_max.next_up(), f64::INFINITY),
        (2., -half_max.next_up(), f64::NEG_INFINITY),
        (1., -0., -0.),
    ];
    // Exercise every worker and a short tail in both row layouts.
    let chunk = 4 * CHUNK_ROWS;
    let n = 20 * chunk + cases.len();
    let mut a = Matrix::new(n);
    let mut x = vec![0.; n];
    for (j, &(coefficient, input, _)) in cases.iter().enumerate() {
        x[j] = input;
        for start in (0..n).step_by(chunk) {
            a.add(start + j, j, coefficient);
        }
    }
    let mut out = vec![0.; n];
    for frozen in [false, true] {
        if frozen {
            a.freeze();
        }
        for workers in [1, 20] {
            out.fill(f64::NAN);
            a.product_into(&x, &mut out, workers)?;
            for (i, &value) in out.iter().enumerate() {
                let expected = cases.get(i % chunk).map_or(-0., |case| case.2);
                assert_eq!(
                    value.to_bits(),
                    expected.to_bits(),
                    "row {i}, {workers} workers, frozen={frozen}"
                );
            }
        }
    }
    Ok(())
}

#[test]
fn chunked_product_preserves_row_order_and_empty_rows() -> Result<()> {
    let n = 8 * CHUNK_ROWS + 1;
    let mut a = Matrix::new(n);
    for j in 0..n {
        a.add(CHUNK_ROWS, j, [1e16, 1., -1e16][j % 3]);
    }
    a.add(n - 1, 0, -1.);
    let x = vec![1.; n];
    let reference = a.product(&x);
    let mut out = vec![f64::NAN; n];
    let check = |a: &Matrix, out: &mut [f64]| -> Result<()> {
        for workers in [1, 3, 7, 13, 20] {
            a.product_into(&x, out, workers)?;
            assert!(reference
                .iter()
                .zip(&*out)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
        }
        Ok(())
    };
    check(&a, &mut out)?;
    a.freeze();
    check(&a, &mut out)
}

#[test]
fn epoch_pool_joins_panics_and_reuses_helpers_after_errors() {
    let mut touched = [false; 8];
    let payload = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        let _scope = wide_spin_scope(true);
        parallel(&mut touched, 8, 1, |i, flag| {
            *flag = true;
            match i {
                0 => std::panic::panic_any(73usize),
                1 => panic!("helper panic"),
                2 => Err(error("later error")),
                _ => Ok(()),
            }
        })
    }))
    .unwrap_err();
    assert_eq!(payload.downcast_ref::<usize>(), Some(&73));
    assert!(touched.iter().all(|&v| v));
    assert!(!WIDE_SPIN.get());

    for first in [1, 0, 2] {
        touched.fill(false);
        let result = parallel(&mut touched, 8, 1, |i, flag| {
            *flag = true;
            if i == 1 && first == 1 {
                panic!("helper panic");
            }
            if i >= first {
                return Err(error(format!("offset {i}")));
            }
            Ok(())
        });
        let expected = if first == 1 {
            error("local block worker panicked")
        } else {
            error(format!("offset {first}"))
        };
        assert_eq!(result, Err(expected));
        assert!(touched.iter().all(|&v| v));
    }
}

#[test]
fn epoch_pool_joins_and_reuses_helper_when_panic_payload_drop_panics() {
    struct Payload(Arc<AtomicUsize>);
    impl Drop for Payload {
        fn drop(&mut self) {
            self.0.fetch_add(1, Ordering::Relaxed);
            std::panic::panic_any(Payload(self.0.clone()));
        }
    }

    // Bound both joins so a lost completion or a dead helper fails the test.
    let (done, joined) = std::sync::mpsc::channel();
    let caller = std::thread::spawn(move || {
        let drops = Arc::new(AtomicUsize::new(0));
        let mut ids = [None; 2];
        let result = parallel(&mut ids, 2, 1, |i, id| {
            *id = Some(std::thread::current().id());
            if i == 1 {
                std::panic::panic_any(Payload(drops.clone()));
            }
            Ok(())
        });
        assert_eq!(result, Err(error("local block worker panicked")));
        assert_eq!(drops.load(Ordering::Relaxed), 1);
        let mut reused = [None; 2];
        parallel(&mut reused, 2, 1, |_, id| {
            *id = Some(std::thread::current().id());
            Ok(())
        })
        .unwrap();
        assert_eq!(ids, reused);
        done.send(()).unwrap();
    });
    joined.recv_timeout(Duration::from_secs(10)).unwrap();
    caller.join().unwrap();
}

#[test]
fn epoch_pool_rolls_over_before_stop_and_rebuilds_helpers() -> Result<()> {
    // Seed a fresh pool just before its last usable generation.
    let last = u64::from(u32::MAX - 1) * GENERATION;
    let old = WORKERS.with_borrow_mut(|pool| {
        *pool = WorkerPool::default();
        pool.shared
            .epoch
            .store(last - GENERATION, Ordering::Relaxed);
        pool.shared.clone()
    });
    let mut visits = [0; 20];
    for (workers, generation) in [(20, last), (2, GENERATION), (20, 2 * GENERATION)] {
        parallel(&mut visits, workers, 1, |_, n| {
            *n += 1;
            Ok(())
        })?;
        WORKERS.with_borrow(|pool| {
            assert_eq!(
                pool.shared.epoch.load(Ordering::Acquire),
                generation + (workers - 1) as u64
            );
            assert_eq!(Arc::ptr_eq(&old, &pool.shared), generation == last);
        });
    }
    assert_eq!(old.epoch.load(Ordering::Acquire), STOP);
    assert_eq!(visits, [3; 20]);
    Ok(())
}

#[test]
fn hot_spin_covers_serial_work_and_cancels_on_scope_exit() {
    // The old hot scope now changes only the caller's join policy.
    assert!(!WIDE_SPIN.get());
    let scope = wide_spin_scope(true);
    assert!(WIDE_SPIN.get());
    assert_eq!(HELPER_SPIN, Duration::from_micros(20));
    // Work done on the caller consumes the budget before the join.
    parallel(&mut [(); 2], 2, 1, |i, _| {
        if i == 0 {
            std::thread::sleep(BURST_GAP * 2);
        }
        Ok(())
    })
    .unwrap();
    assert!(WORKERS.with_borrow(|pool| pool.last_wide_join.is_none()));
    {
        let _nested = wide_spin_scope(false);
        assert!(!WIDE_SPIN.get());
    }
    assert!(WIDE_SPIN.get());
    drop(scope);
    assert!(!WIDE_SPIN.get());
}

fn wait_for_parked_helpers(count: usize) {
    WORKERS.with_borrow(|pool| {
        assert_eq!(pool.helpers.len(), count);
        while !pool.helpers.iter().all(|h| h.parked.load(Ordering::SeqCst)) {
            std::thread::sleep(BURST_GAP);
        }
    });
}

#[test]
fn epoch_pool_hot_helper_parks_resumes_and_stops() {
    let (done, joined) = std::sync::mpsc::channel();
    let caller = std::thread::spawn(move || {
        let shared = WORKERS.with_borrow(|pool| pool.shared.clone());
        let run = || {
            let mut ids = [None; 2];
            parallel(&mut ids, 2, 1, |_, id| {
                *id = Some(std::thread::current().id());
                Ok(())
            })
            .unwrap();
            ids[1].unwrap()
        };
        let scope = wide_spin_scope(true);
        let helper = run();
        // Long gaps still park, even within a transient stage.
        wait_for_parked_helpers(1);
        assert_eq!(run(), helper);
        drop(scope);
        wait_for_parked_helpers(1);
        let _scope = wide_spin_scope(true);
        assert_eq!(run(), helper);
        // STOP must also reach a helper that may still be spinning.
        WORKERS.with_borrow_mut(|pool| *pool = WorkerPool::default());
        while Arc::strong_count(&shared) != 1 {
            std::thread::sleep(BURST_GAP);
        }
        assert_eq!(shared.epoch.load(Ordering::Acquire), STOP);
        done.send(()).unwrap();
    });
    joined.recv_timeout(Duration::from_secs(10)).unwrap();
    caller.join().unwrap();
}

#[test]
fn epoch_pool_parks_after_burst_resumes_and_stops() {
    let (done, joined) = std::sync::mpsc::channel();
    let caller = std::thread::spawn(move || {
        let shared = WORKERS.with_borrow(|pool| pool.shared.clone());
        let mut visits = [0; 20];
        for _ in 0..2 {
            for _ in 0..32 {
                parallel_indexed_jobs(visits.iter_mut(), 20, |_, n| {
                    *n += 1;
                    Ok(())
                })
                .unwrap();
            }
            wait_for_parked_helpers(19);
        }
        assert_eq!(visits, [64; 20]);
        // Drop the pool with helpers parked. Each helper releases its
        // reference only after leaving the worker loop.
        WORKERS.with_borrow_mut(|pool| *pool = WorkerPool::default());
        while Arc::strong_count(&shared) != 1 {
            std::thread::sleep(BURST_GAP);
        }
        done.send(()).unwrap();
    });
    joined.recv_timeout(Duration::from_secs(10)).unwrap();
    caller.join().unwrap();
}

#[test]
fn epoch_pool_repeated_mixed_width_dispatches_match_serial_bits() -> Result<()> {
    let mut expected = [-0_f64; 103];
    let mut actual = expected;
    for step in 0..96 {
        let workers = [1, 4, 8, 20, 6, 12, 2, 20][step % 8];
        let _scope = wide_spin_scope(step % 2 == 0);
        let update = |i: usize, value: &mut f64| {
            if !i.is_multiple_of(11) {
                *value = *value * -0.71 + (i + step) as f64 / 13.;
            }
            Ok(())
        };
        parallel(&mut expected, 1, 1, update)?;
        parallel(&mut actual, workers, 1, update)?;
        assert_eq!(
            actual.map(f64::to_bits),
            expected.map(f64::to_bits),
            "step {step}"
        );
    }
    Ok(())
}

#[test]
fn sticky_jobs_keep_contiguous_homes_and_steal_past_a_stalled_failure() -> Result<()> {
    for workers in [12, 20, 4] {
        // Lockstep lanes cannot steal. Each persistent thread should
        // receive the same contiguous home on consecutive passes.
        let barrier = std::sync::Barrier::new(workers);
        let mut owners = vec![None; 3 * workers];
        let mut previous = None;
        for _ in 0..2 {
            sticky_jobs(owners.iter_mut(), workers, |owner| {
                *owner = Some(std::thread::current().id());
                barrier.wait();
                Ok(())
            })?;
            for home in owners.as_chunks::<3>().0 {
                assert!(home.iter().all(|id| *id == home[0]));
            }
            assert_eq!(previous.get_or_insert_with(|| owners.clone()), &owners);
        }

        let (release, stalled) = std::sync::mpsc::channel();
        let mut gate = Some(stalled);
        let jobs = (0..3 * workers).map(|i| (i, if i == 0 { gate.take() } else { None }));
        let result = sticky_jobs(jobs, workers, |(i, gate)| {
            if i % 3 == 0 {
                barrier.wait();
            }
            if let Some(gate) = gate {
                gate.recv_timeout(Duration::from_secs(10)).unwrap();
                return Err(error("first"));
            }
            if i == 1 {
                release.send(()).unwrap();
                panic!("later stolen job");
            }
            Ok(())
        });
        assert_eq!(result, Err(error("first")));
    }
    Ok(())
}

#[test]
fn indexed_jobs_skewed_work_matches_serial_slots_and_reduction_bits() -> Result<()> {
    fn run(len: usize, workers: usize) -> Result<(Vec<u64>, u64)> {
        let mut out = vec![f64::NAN; len];
        parallel_indexed_jobs(out.iter_mut().enumerate(), workers, |job_id, (i, slot)| {
            assert_eq!(i, job_id);
            // Concentrate expensive work on a few indices. Cancellation
            // makes the final sum sensitive to the order of the merge.
            let steps = if i % 20 == 0 { 8192 } else { i % 7 + 1 };
            let mut value = (i + 1) as f64 / 13.;
            for k in 0..steps {
                value = value * -0.71 + k as f64 / 17.;
            }
            *slot = match i % 4 {
                1 => 1e16,
                3 => -1e16,
                _ => value,
            };
            Ok(())
        })?;
        let total = out.iter().fold(0., |sum, &value| sum + value);
        Ok((out.into_iter().map(f64::to_bits).collect(), total.to_bits()))
    }

    let _scope = wide_spin_scope(true);
    for len in [97, 401] {
        let serial = run(len, 1)?;
        for workers in [4, 7, 20] {
            assert_eq!(run(len, workers)?, serial, "{len} jobs, {workers} workers");
        }
    }
    Ok(())
}

#[test]
fn indexed_jobs_steal_past_a_stalled_failure_and_report_lowest_id() {
    for workers in [1, 4, 7, 20] {
        let (release, stalled) = std::sync::mpsc::channel();
        let mut gate = Some(stalled);
        // Under round-robin assignment job 3 + workers would be stuck
        // behind job 3. Pass the receiver only to the stalled job.
        let jobs = (0..64).map(|i| if i == 3 { gate.take() } else { None });
        let result = parallel_indexed_jobs(jobs, workers, |job_id, gate| {
            if let Some(gate) = gate {
                if workers > 1 {
                    gate.recv_timeout(Duration::from_secs(10)).unwrap();
                }
            } else if job_id == 3 + workers {
                release.send(()).unwrap();
            } else {
                return Ok(());
            }
            Err(error(format!("failure {job_id}")))
        });
        assert_eq!(result, Err(error("failure 3")), "{workers} workers");
    }
}

#[test]
fn indexed_jobs_choose_the_lowest_id_across_errors_and_panics() {
    let caller = std::thread::current().id();
    for workers in [1, 7, 20] {
        for panic_first in [false, true] {
            let barrier = std::sync::Barrier::new(workers);
            let mut failed = vec![false; workers + 1];
            let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                parallel_indexed_jobs(failed.iter_mut(), workers, |job_id, flag| {
                    // Give every lane one claim. Only the caller succeeds
                    // in the first wave, so it must take the last job.
                    if workers > 1 && job_id < workers {
                        barrier.wait();
                        if std::thread::current().id() == caller {
                            return Ok(());
                        }
                    }
                    *flag = true;
                    if (job_id < workers) == panic_first {
                        std::panic::panic_any(job_id);
                    }
                    Err(error(format!("failure {job_id}")))
                })
            }));
            assert_eq!(failed[workers], workers > 1);
            let first = failed.iter().position(|&v| v).unwrap();
            assert!(first < workers);
            if panic_first {
                assert_eq!(outcome.unwrap_err().downcast_ref::<usize>(), Some(&first));
            } else {
                assert_eq!(outcome.unwrap(), Err(error(format!("failure {first}"))));
            }
        }
    }
}

#[test]
fn epoch_pool_selects_the_earliest_failing_claim_after_resizing() {
    for workers in [4, 20, 8, 4] {
        let barrier = std::sync::Barrier::new(workers);
        // Give every lane a failing claim after a successful prefix.
        let result = parallel_indexed_jobs(0..160, workers, |i, _| {
            if i < 131 {
                return Ok(());
            }
            barrier.wait();
            Err(error(format!("claim {i}")))
        });
        assert_eq!(result, Err(error("claim 131")));
    }
}

#[test]
fn parallel_jobs_select_errors_by_claim_index_even_when_the_caller_fails() {
    let caller = std::thread::current().id();
    let barrier = std::sync::Barrier::new(20);
    let mut failed = [false; 21];
    let result = parallel_jobs(failed.iter_mut().enumerate(), 20, |(i, flag)| {
        // Each helper fails on its first claim. Only the caller can
        // reach job 20, so its failure must lose to an earlier one.
        if i < 20 {
            barrier.wait();
            if std::thread::current().id() == caller {
                return Ok(());
            }
        }
        *flag = true;
        Err(error(format!("job {i}")))
    });
    assert!(failed[20]);
    let first = failed.iter().position(|&v| v).unwrap();
    assert_eq!(result, Err(error(format!("job {first}"))));
}

#[test]
fn indexed_jobs_preserve_filtered_indices_for_send_only_items() -> Result<()> {
    use std::cell::Cell;

    // Exercise empty and partially filled inline slices, then heap storage
    // for both jobs and lanes. Cell is Send but cannot be shared.
    for (len, stride) in [(30, 31), (128, 19), (128, 3), (401, 2)] {
        let run = |workers| -> Result<Vec<u64>> {
            let mut values = vec![Cell::new(-0.0_f64); len];
            let jobs = values
                .iter_mut()
                .enumerate()
                .filter(|(i, _)| (i + 1) % stride == 0);
            parallel_indexed_jobs(jobs, workers, |i, (original, value)| {
                assert_eq!(original + 1, (i + 1) * stride);
                value.set(value.get() + (i + 1) as f64 / 13.);
                Ok(())
            })?;
            Ok(values.iter().map(|v| v.get().to_bits()).collect())
        };
        let serial = run(1)?;
        assert_eq!(run(20)?, serial);
        assert_eq!(run(33)?, serial);
    }
    Ok(())
}

#[test]
fn parallel_chunks_ldl_solves_match_serial_bits() -> Result<()> {
    use ldl_railless::{LdlWorkspace, Plan};

    let n = 67;
    let mut a = Matrix::new(n);
    for i in 0..n {
        a.add(i, i, 4.);
        for step in [1, 7] {
            if i >= step {
                a.add(i, i - step, -0.5);
                a.add(i - step, i, -0.5);
            }
        }
    }
    // The symmetric stamp has identical CSR and CSC value order.
    let pattern = CscPattern::from_matrix(&a)?.pattern;
    let values: Vec<_> = a.rows().flatten().map(|&(_, v)| v).collect();
    let plan = Plan::build_interior(n, &pattern.col_ptr, &pattern.row_idx).unwrap();
    let mut ws = LdlWorkspace::new(&plan);
    plan.factor_into(&values, &mut ws).unwrap();

    let rhs: Vec<_> = (0..21 * n).map(|i| (i % 31) as f64 - 15.).collect();
    let mut serial = rhs.clone();
    for (x, b) in serial.chunks_mut(n).zip(rhs.chunks(n)) {
        plan.apply_into(&ws, x).unwrap();
        assert!(a.backward_error(x, b) < 1e-14);
    }
    for workers in [1, 4, 8, 20] {
        let mut actual = vec![0.; rhs.len()];
        parallel_chunks(&mut actual, n, workers, |start, x| {
            x.copy_from_slice(&rhs[start..start + n]);
            plan.apply_into(&ws, x).unwrap();
        })?;
        assert!(crate::sparse_lu::same_stamp(&actual, &serial));
    }
    Ok(())
}

#[test]
fn small_chunks_stay_on_caller_without_changing_signed_zero_bits() -> Result<()> {
    let caller = std::thread::current().id();
    let run = |workers, n| -> Result<Vec<u64>> {
        let mut values = vec![-0.; n];
        parallel_chunks(&mut values, CHUNK_ROWS, workers, |start, rows| {
            if n < 2 * CHUNK_ROWS {
                assert_eq!(std::thread::current().id(), caller);
            }
            for (i, v) in rows.iter_mut().enumerate() {
                if (start + i) % 5 != 0 {
                    *v -= (start + i) as f64 / 13.;
                }
            }
        })?;
        Ok(values.into_iter().map(f64::to_bits).collect())
    };
    for n in [2 * CHUNK_ROWS - 1, 2 * CHUNK_ROWS, 20 * CHUNK_ROWS + 1] {
        let expected = run(1, n)?;
        assert_eq!(expected[0], (-0_f64).to_bits());
        assert_eq!(run(20, n)?, expected);
    }
    Ok(())
}

#[test]
fn parallel_tiles_drain_while_the_caller_is_stalled() -> Result<()> {
    for workers in [2, 12, 20] {
        let (release, stalled) = std::sync::mpsc::channel();
        let len = 4 * workers * 3 + 1;
        let mut slots: Vec<_> = (0..len).map(|_| (None, None)).collect();
        slots[0].0 = Some(stalled);
        parallel(&mut slots, workers, 3, |i, (gate, result)| {
            if let Some(rx) = gate {
                for _ in 0..2 {
                    rx.recv_timeout(Duration::from_secs(10)).unwrap();
                }
            }
            // Index 7 would be stuck behind 0 in a static slice. With
            // two lanes it also starts the first unseeded tile, so a
            // round-robin assignment would block here too.
            if i == 7 || i == len - 1 {
                release.send(()).unwrap();
            }
            assert!(result.replace(i).is_none());
            Ok(())
        })?;
        assert!(slots.iter().enumerate().all(|(i, s)| s.1 == Some(i)));
    }
    Ok(())
}

#[test]
fn workers_keep_their_partitions_and_threads_between_dispatches() {
    let run = |workers| {
        let mut ids = [None; 20];
        parallel(&mut ids, workers, 1, |_, id| {
            *id = Some(std::thread::current().id());
            Ok(())
        })
        .unwrap();
        ids
    };
    let all = run(20);
    for workers in [1, 4, 8, 20] {
        // Initial tiles stay on their lanes across dispatches. Later
        // tiles can migrate as a unit among the same helper threads.
        let tiles = if workers == 1 {
            1
        } else {
            (4 * workers).min(20)
        };
        for ids in [run(workers), run(workers)] {
            let mut offset = 0;
            for tile in 0..tiles {
                let len = 20 / tiles + usize::from(tile < 20 % tiles);
                let owner = ids[offset];
                if tile < workers {
                    assert_eq!(owner, all[tile]);
                }
                assert!(all[..workers].contains(&owner));
                assert!(ids[offset..offset + len].iter().all(|&id| id == owner));
                offset += len;
            }
            assert_eq!(offset, ids.len());
        }
    }
    assert_eq!(
        all.into_iter()
            .collect::<std::collections::HashSet<_>>()
            .len(),
        20
    );
    let mut touched = [false; 20];
    assert!(parallel(&mut touched, 20, 1, |i, flag| {
        *flag = true;
        if i == 1 {
            return Err(error("worker failure"));
        }
        Ok(())
    })
    .is_err());
    assert!(touched.into_iter().all(|v| v));
    assert_eq!(all, run(20));
}

// Columns 1 and 2 form a weak pair, driven by column 0 through one edge.
// Opening that edge isolates the pair without tripping the pivot screen.
fn directed_weak_pair(edge: f64) -> (Matrix, Vec<f64>) {
    let mut a = Matrix::new(3);
    a.add(0, 0, 2.);
    a.add(1, 0, -1.);
    a.add(1, 1, 1. + 2_f64.powi(-30));
    a.add(2, 1, -1.);
    a.add(1, 2, -1.);
    a.add(2, 2, 1.);
    a.freeze();
    let mut values = Csc::from(&a).values;
    values[1] = edge;
    (a, values)
}

#[test]
fn deferred_interior_solve_skips_the_component_walk() -> Result<()> {
    for workers in [1, 20] {
        for edge in [-1., -0.] {
            let (a, values) = directed_weak_pair(edge);
            let mut f = Factorization::symbolic_sparse(&a, workers, &OnceLock::new())?;
            let lu = f.sparse_numeric().unwrap();
            lu.factor_csc(&values)?;
            assert!(!lu.backend.rank_warning(3));
            let (b, mut x) = ([2., 0., 0.], Vec::new());
            let pivots = InteriorScreen::Pivots;
            assert!(lu.solve_csc_trial(&a, &values, &b, workers, &mut x, pivots)?);
            // The flag stays unknown. It must not read as a passed check.
            assert_eq!(lu.csc_warning, None);
            let raw = x.clone();
            // The Schur callers still need the walk before the next solve.
            let full = lu.solve_csc_trial(&a, &values, &b, workers, &mut x, InteriorScreen::Full);
            assert_eq!(lu.csc_warning, Some(edge == 0.));
            if edge != 0. {
                assert!(full?);
                assert!(crate::sparse_lu::same_stamp(&x, &raw));
            }
        }
    }
    Ok(())
}

#[test]
fn certify_pending_rejects_deferred_failures_at_convergence() -> Result<()> {
    let newton = RankPolicy::NonlinearNewton;
    for workers in [1, 20] {
        // A sound correction passes unchanged, and only once.
        let (a, values) = directed_weak_pair(-1.);
        let mut f = Factorization::symbolic_sparse(&a, workers, &OnceLock::new())?;
        let lu = f.sparse_numeric().unwrap();
        lu.factor_csc(&values)?;
        let mut x = Vec::new();
        lu.solve_csc_deferred(&a, &values, &[2., 0., 0.], workers, &mut x)?;
        assert!(lu.certify_pending(&a, workers, newton)?);
        assert_eq!(lu.csc_warning, Some(false));
        assert!(lu.csc_candidate.is_empty());
        assert!(lu.certify_pending(&a, workers, newton)?);

        // Retiring the factor must not turn an owed check into a pass.
        lu.solve_csc_deferred(&a, &values, &[2., 0., 0.], workers, &mut x)?;
        lu.invalidate_numeric();
        assert!(!lu.certify_pending(&a, workers, newton)?);

        // A perturbed correction is repaired internally, hence rejected.
        lu.factor_csc(&values)?;
        lu.solve_csc_deferred(&a, &values, &[2., 0., 0.], workers, &mut x)?;
        lu.csc_candidate[3] += 1e-3;
        assert!(!lu.certify_pending(&a, workers, newton)?);

        // The isolated pair solves cleanly but has no resolved reference.
        let (a, values) = directed_weak_pair(-0.);
        for policy in [RankPolicy::Strict, newton] {
            let mut f = Factorization::symbolic_sparse(&a, workers, &OnceLock::new())?;
            let lu = f.sparse_numeric().unwrap();
            lu.factor_csc(&values)?;
            lu.solve_csc_deferred(&a, &values, &[2., 1., 0.], workers, &mut x)?;
            assert_eq!(lu.csc_warning, None);
            let result = lu.certify_pending(&a, workers, policy);
            assert_eq!(lu.csc_warning, Some(true));
            assert!(!matches!(result, Ok(true)), "{policy:?}: {result:?}");
            assert!(lu.csc_candidate.is_empty());
        }
    }
    Ok(())
}
