use super::super::{visit_components, Matrix};
use super::*;
use crate::Result;

fn plan(n: usize, entries: &[(usize, usize, f64)]) -> Result<(Arc<SparseSlots>, Vec<f64>)> {
    let mut a = Matrix::new(n);
    for &(i, j, v) in entries {
        a.add(i, j, v);
    }
    a.freeze();
    let plan = SparseSlots::analyze(&a, false)?;
    let mut csc = vec![0.; a.nnz()];
    assert!(plan.gather(&a, &mut csc, 1));
    Ok((plan, csc))
}

fn slot(plan: &SparseSlots, i: usize, j: usize) -> usize {
    (plan.pattern.col_ptr[j]..plan.pattern.col_ptr[j + 1])
        .find(|&s| plan.pattern.row_idx[s] == i)
        .unwrap()
}

fn diagonal(plan: &SparseSlots, csc: &[f64]) -> Vec<f64> {
    plan.diagonal
        .iter()
        .map(|&s| csc.get(s).copied().unwrap_or(0.))
        .collect()
}

fn walk(plan: &SparseSlots, csc: &[f64]) -> bool {
    let p = &plan.pattern;
    let mut d = diagonal(plan, csc);
    let mut queue = vec![0.; d.len()];
    visit_components(
        |j| (p.col_ptr[j]..p.col_ptr[j + 1]).map(|s| (p.row_idx[s], csc[s])),
        &mut d,
        &mut queue,
        |_| true,
    )
}

// Two resistor chains 0-1-2 and 3-4 joined by a weak tie 2-3, and
// a voltage constraint row without a stored diagonal.
fn chains() -> Vec<(usize, usize, f64)> {
    let mut a = Vec::new();
    for (i, j, g) in [(0, 1, 1.), (1, 2, 2.), (3, 4, 1.), (2, 3, 1e-12)] {
        a.extend([(i, i, g), (j, j, g), (i, j, -g), (j, i, -g)]);
    }
    a.extend([(0, 0, 1e-3), (4, 4, 1e-3), (0, 5, 1.), (5, 0, 1.)]);
    a
}

#[test]
fn partition_hit_reproduces_the_walk_on_changed_values() -> Result<()> {
    let (plan, mut csc) = plan(6, &chains())?;
    let mut cache = ComponentPartition::default();
    assert_eq!(
        cache.partition_holds(&plan, &csc, &diagonal(&plan, &csc), 1),
        None
    );
    let d = diagonal(&plan, &csc);
    assert_eq!(cache.record(&plan, &csc, &d), Some(walk(&plan, &csc)));
    assert_eq!(cache.comp, [1, 1, 1, 2, 2, NONE]);
    assert_eq!(cache.members, [0, 1, 2, 3, 4]);
    assert_eq!(cache.comp_ends, [3, 5]);
    // Resolve or lose the ground of the second chain alone. The
    // components stay fixed, so only the verdict may change.
    for (shunt, weak) in [(1e-3, false), (0., true), (1e-11, true), (0.5, false)] {
        csc[slot(&plan, 4, 4)] = 1. + shunt;
        let d = diagonal(&plan, &csc);
        assert_eq!(walk(&plan, &csc), weak);
        assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), Some(weak));
    }
    // A positive coupling rules out reference restoration.
    csc[slot(&plan, 4, 4)] = 1.;
    csc[slot(&plan, 2, 3)] = 1e-30;
    let d = diagonal(&plan, &csc);
    assert!(!walk(&plan, &csc));
    assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), Some(false));
    Ok(())
}

#[test]
fn partition_misses_when_a_discovery_edge_opens() -> Result<()> {
    let (plan, mut csc) = plan(6, &chains())?;
    let mut cache = ComponentPartition::default();
    cache.record(&plan, &csc, &diagonal(&plan, &csc));
    // Column 1 discovered row 2. The reverse edge alone is not enough.
    csc[slot(&plan, 2, 1)] = -1e-12;
    let d = diagonal(&plan, &csc);
    assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), None);
    assert_eq!(cache.record(&plan, &csc, &d), Some(walk(&plan, &csc)));
    assert_eq!(cache.comp, [1, 1, 2, 3, 3, NONE]);
    assert_eq!(
        cache.partition_holds(&plan, &csc, &d, 1),
        Some(walk(&plan, &csc))
    );
    Ok(())
}

#[test]
fn partition_misses_on_non_finite_or_sign_changed_diagonals() -> Result<()> {
    let (plan, base) = plan(6, &chains())?;
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, 0., -0., -1.] {
        let mut cache = ComponentPartition::default();
        cache.record(&plan, &base, &diagonal(&plan, &base));
        let mut csc = base.clone();
        csc[slot(&plan, 3, 3)] = value;
        let d = diagonal(&plan, &csc);
        assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), None, "{value}");
        let recorded = cache.record(&plan, &csc, &d);
        if value.is_finite() {
            assert_eq!(recorded, Some(walk(&plan, &csc)), "{value}");
            assert_eq!(cache.comp[3], NONE);
        } else {
            // Never retain labels from an undefined positive graph.
            assert_eq!(recorded, None, "{value}");
            let d = diagonal(&plan, &base);
            assert_eq!(cache.partition_holds(&plan, &base, &d, 1), None);
        }
    }
    Ok(())
}

#[test]
fn partition_misses_when_a_strong_edge_reaches_a_later_component() -> Result<()> {
    let (plan, base) = plan(6, &chains())?;
    let mut cache = ComponentPartition::default();
    cache.record(&plan, &base, &diagonal(&plan, &base));
    // An edge back to an earlier component finds a visited column.
    let mut csc = base.clone();
    csc[slot(&plan, 2, 3)] = -1.;
    let d = diagonal(&plan, &csc);
    assert_eq!(
        cache.partition_holds(&plan, &csc, &d, 1),
        Some(walk(&plan, &csc))
    );
    // The forward edge would merge both chains.
    let mut csc = base;
    csc[slot(&plan, 3, 2)] = -1.;
    let d = diagonal(&plan, &csc);
    assert_eq!(cache.partition_holds(&plan, &csc, &d, 1), None);
    assert_eq!(cache.record(&plan, &csc, &d), Some(walk(&plan, &csc)));
    assert_eq!(cache.comp, [1, 1, 1, 1, 1, NONE]);
    Ok(())
}

#[test]
fn partition_belongs_to_one_structure() -> Result<()> {
    let (first, csc) = plan(6, &chains())?;
    let (second, _) = plan(6, &chains())?;
    let d = diagonal(&first, &csc);
    let mut cache = ComponentPartition::default();
    cache.record(&first, &csc, &d);
    assert!(cache.partition_holds(&first, &csc, &d, 1).is_some());
    assert_eq!(cache.partition_holds(&second, &csc, &d, 1), None);
    Ok(())
}

#[test]
fn parallel_partition_checks_match_the_serial_walk() -> Result<()> {
    // One chain across many chunks. Move the only shunt, a positive
    // coupling or an opened edge through chunk boundaries and the tail.
    let n = 41 * CHUNK + 7;
    let mut entries = Vec::new();
    for i in 1..n {
        entries.extend([(i, i, 1.), (i - 1, i - 1, 1.)]);
        entries.extend([(i, i - 1, -1.), (i - 1, i, -1.)]);
    }
    let (plan, base) = plan(n, &entries)?;
    let mut cache = ComponentPartition::default();
    assert_eq!(
        cache.record(&plan, &base, &diagonal(&plan, &base)),
        Some(true)
    );
    for at in [1, CHUNK - 1, CHUNK, 20 * CHUNK, n - 1] {
        for case in 0..3 {
            let mut csc = base.clone();
            match case {
                0 => csc[slot(&plan, at, at)] += 1e-3,
                1 => csc[slot(&plan, at - 1, at)] = 1e-30,
                _ => csc[slot(&plan, at, at - 1)] = -1e-12,
            }
            let d = diagonal(&plan, &csc);
            let expected = (case != 2).then(|| walk(&plan, &csc));
            for workers in [1, 4, 12, 20] {
                assert_eq!(
                    cache.partition_holds(&plan, &csc, &d, workers),
                    expected,
                    "at={at} case={case} workers={workers}"
                );
            }
        }
    }
    Ok(())
}
