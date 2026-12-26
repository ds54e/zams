//! Run in release mode with --nocapture for cold analysis and full factor times.
use std::thread;
use std::time::{Duration, Instant};
use zams_solve::linear::{Csc, Matrix};
use zams_solve::sparse_lu::{CscPattern, HelixLu, NdEliminationSummary};

// Backward-Euler conductances in mS (one ps step, capacitances in fF).
// Resistors along the traces, vias through the stack, plus grounding and
// lateral, fringe and interlayer coupling capacitances.
fn mesh(w: usize, layers: usize, hubs: usize) -> (CscPattern, Vec<f64>) {
    let plane = w * w;
    let sites = plane * layers;
    let n = sites + hubs;
    let mut m = Matrix::new(n);
    for j in 0..n {
        m.add(j, j, 0.5 + (j % 7) as f64 / 32.);
    }
    for j in 0..sites {
        let x = j % w;
        let y = j / w % w;
        let mut link = |i, g: f64| {
            m.add(j, j, g);
            m.add(i, i, g);
            m.add(i, j, -g);
            m.add(j, i, -g);
        };
        if x > 0 {
            link(j - 1, 1. + (j % 5) as f64 / 16.);
        }
        if y > 0 {
            link(j - w, 0.25);
            if x > 0 {
                link(j - w - 1, 0.0625);
            }
            if x + 1 < w {
                link(j - w + 1, 0.0625);
            }
        }
        if layers == 1 && y > 1 {
            link(j - 2 * w, 0.03125);
        }
        if j >= plane {
            let below = j - plane;
            link(below, if j % 11 == 0 { 2. } else { 0.25 });
            if x > 0 {
                link(below - 1, 0.0625);
            }
            if x + 1 < w {
                link(below + 1, 0.0625);
            }
            if y > 0 {
                link(below - w, 0.0625);
            }
            if y + 1 < w {
                link(below + w, 0.0625);
            }
        }
        if hubs != 0 {
            link(sites + j % hubs, 0.125);
        }
    }
    let c = Csc::from(&m);
    (
        CscPattern {
            n,
            col_ptr: c.offsets,
            row_idx: c.row_indices,
        },
        c.values,
    )
}

fn check_tree(a: &CscPattern, nd: &NdEliminationSummary) {
    assert_eq!(nd.perm.len(), a.n);
    assert_eq!(nd.inv_perm.len(), a.n);
    for (k, &v) in nd.perm.iter().enumerate() {
        assert_eq!(nd.inv_perm[v], k);
    }
    let root = nd.tree.last().unwrap();
    assert_eq!(root.range, 0..a.n);
    assert!(root.separator.start <= nd.hubs.start);
    assert_eq!(nd.hubs.end, a.n);
    let mut parents = vec![0; nd.tree.len()];
    for (i, node) in nd.tree.iter().enumerate() {
        assert_eq!(node.separator.end, node.range.end);
        assert!(node.range.start <= node.separator.start && node.separator.start <= node.range.end);
        let Some([l, r]) = node.children else {
            assert!(node.separator.start - node.range.start <= 64);
            continue;
        };
        assert!(l < r && r < i);
        parents[l] += 1;
        parents[r] += 1;
        let left = &nd.tree[l].range;
        let right = &nd.tree[r].range;
        assert_eq!(left.start, node.range.start);
        assert_eq!(left.end, right.start);
        assert_eq!(right.end, node.separator.start);
        assert!(!left.is_empty() && !right.is_empty());
        assert!(2 * left.len().max(right.len()) <= 3 * left.len().min(right.len()));
        // Check both directions even for one-sided CSC stamps.
        for k in left.start..right.end {
            let j = nd.perm[k];
            let other = if left.contains(&k) { right } else { left };
            for &v in &a.row_idx[a.col_ptr[j]..a.col_ptr[j + 1]] {
                assert!(
                    !other.contains(&nd.inv_perm[v]),
                    "edge {j} to {v} spans fork {i}"
                );
            }
        }
    }
    assert_eq!(parents.pop(), Some(0));
    assert!(parents.into_iter().all(|count| count == 1));
}

fn check_forks(a: &CscPattern, nd: &NdEliminationSummary) {
    for workers in [1, 4, 8] {
        let jobs = nd.fork_blocks(workers);
        assert_eq!(jobs.len(), workers);
        assert!(jobs.windows(2).all(|r| r[0].end <= r[1].start));
        assert!(jobs.iter().map(|r| r.len()).sum::<usize>() > a.n / 2);
        let mut job = vec![None; a.n];
        for (i, pivots) in jobs.into_iter().enumerate() {
            for &v in &nd.perm[pivots] {
                job[v] = Some(i);
            }
        }
        for j in 0..a.n {
            for &v in &a.row_idx[a.col_ptr[j]..a.col_ptr[j + 1]] {
                if let (Some(left), Some(right)) = (job[j], job[v]) {
                    assert_eq!(left, right, "edge {j} to {v} spans independent jobs");
                }
            }
        }
    }
}

// Independent symmetric symbolic count. For each new row, walk the
// elimination tree from every earlier neighbor to the first visited pivot.
fn expected_fill(a: &CscPattern, nd: &NdEliminationSummary) -> usize {
    let mut parent = vec![a.n; a.n];
    let mut seen = vec![a.n; a.n];
    let mut slots = a.n;
    for (k, &j) in nd.perm.iter().enumerate() {
        for &v in &a.row_idx[a.col_ptr[j]..a.col_ptr[j + 1]] {
            let mut p = nd.inv_perm[v];
            while p < k && seen[p] != k {
                seen[p] = k;
                slots += 2;
                if parent[p] == a.n {
                    parent[p] = k;
                }
                p = parent[p];
            }
        }
    }
    slots
}

fn product(a: &CscPattern, values: &[f64], x: &[f64]) -> Vec<f64> {
    let mut y = vec![0.; a.n];
    for (j, &v) in x.iter().enumerate() {
        for s in a.col_ptr[j]..a.col_ptr[j + 1] {
            y[a.row_idx[s]] += values[s] * v;
        }
    }
    y
}

fn solve(lu: &HelixLu, a: &CscPattern, values: &[f64]) -> (f64, Vec<u64>) {
    let exact: Vec<_> = (0..a.n)
        .map(|j| ((j * 37) % 4093) as f64 / 2048. - 1.)
        .collect();
    let rhs = product(a, values, &exact);
    let mut x = rhs.clone();
    lu.solve(&mut x, &mut vec![0.; a.n]);
    let scale = rhs.iter().map(|b| b.abs()).fold(0., f64::max);
    for (actual, b) in product(a, values, &x).into_iter().zip(rhs) {
        assert!((actual - b).abs() < 1e-13 * scale);
    }
    let mut worst = 0_f64;
    for (&actual, target) in x.iter().zip(exact) {
        let error = (actual - target).abs();
        assert!(error < 1e-13, "absolute error {error:e}");
        worst = worst.max(error);
    }
    (worst, x.into_iter().map(f64::to_bits).collect())
}

fn fill(lu: &HelixLu, n: usize) -> usize {
    let stats = lu.stats();
    assert_eq!(stats.repivots, 0);
    assert_eq!(stats.nnz_off_block, 0);
    // Each reported factor includes the diagonal.
    stats.nnz_l + stats.nnz_u - n
}

fn time_factor(lu: &mut HelixLu, values: &[f64]) -> Duration {
    let start = Instant::now();
    lu.factor(values).unwrap();
    start.elapsed()
}

fn compare(a: &CscPattern, values: &[f64]) {
    let start = Instant::now();
    let mut amd = HelixLu::analyze(a, values, 1).unwrap();
    let amd_analysis = start.elapsed();
    let amd_first = time_factor(&mut amd, values);
    let start = Instant::now();
    let (mut nd, schedule) = HelixLu::analyze_nested_dissection(a, values, 1).unwrap();
    let nd_analysis = start.elapsed();
    let nd_first = time_factor(&mut nd, values);

    // Time full factors in alternating order on the same thread. Include
    // the cold factor in the end-to-end time and the median of three.
    let mut amd_times = [amd_first; 3];
    let mut nd_times = [nd_first; 3];
    if !cfg!(debug_assertions) {
        nd_times[1] = time_factor(&mut nd, values);
        amd_times[1] = time_factor(&mut amd, values);
        amd_times[2] = time_factor(&mut amd, values);
        nd_times[2] = time_factor(&mut nd, values);
    }
    amd_times.sort_unstable();
    nd_times.sort_unstable();
    for (name, lu, analysis, first, median) in [
        ("AMD", &amd, amd_analysis, amd_first, amd_times[1]),
        ("ND", &nd, nd_analysis, nd_first, nd_times[1]),
    ] {
        let nnz = fill(lu, a.n);
        let (error, _) = solve(lu, a, values);
        assert_eq!(
            lu.stats().factor_calls,
            if cfg!(debug_assertions) { 1 } else { 3 }
        );
        eprintln!("{} {name} nnz(L+U)={nnz} analysis={analysis:.3?} first={first:.3?} combined={:.3?} median factor={median:.3?} max error={error:e}", a.n, analysis+first);
    }
    assert_eq!(a.nested_dissection().unwrap(), schedule);
    check_tree(a, &schedule);
    check_forks(a, &schedule);
    assert_eq!(fill(&nd, a.n), expected_fill(a, &schedule));
    assert!(fill(&nd, a.n) * 10 < fill(&amd, a.n) * 9);
    if !cfg!(debug_assertions) {
        assert!(
            nd_times[1] < amd_times[1].mul_f64(0.9),
            "ND {nd_times:?}, AMD {amd_times:?}"
        );
    }
}

#[test]
fn coupled_pex_fill_and_full_helix_factorization() {
    for (width, layers) in [(100, 1), (20, 20)] {
        let (a, v) = mesh(width, layers, 0);
        // A fresh caller avoids a hit in the default symbolic cache.
        thread::scope(|s| s.spawn(|| compare(&a, &v)).join().unwrap());
    }
}

#[test]
fn four_global_hubs_leave_the_64_by_64_interior_intact() {
    let (plain, _) = mesh(64, 1, 0);
    let (a, v) = mesh(64, 1, 4);
    let (mut lu, nd) = HelixLu::analyze_nested_dissection(&a, &v, 1).unwrap();
    check_tree(&a, &nd);
    check_forks(&a, &nd);
    let base = plain.nested_dissection().unwrap();
    assert_eq!(nd.perm[..plain.n], base.perm);
    assert_eq!(nd.hubs, plain.n..a.n);
    assert!(nd.perm[nd.hubs.clone()].iter().copied().eq(plain.n..a.n));
    for h in plain.n..a.n {
        assert!(a.col_ptr[h + 1] - a.col_ptr[h] > 500);
    }
    lu.factor(&v).unwrap();
    solve(&lu, &a, &v);
    let nnz = fill(&lu, a.n);
    let interior = expected_fill(&plain, &base);
    assert_eq!(nnz, expected_fill(&a, &nd));
    // Only the four border rows and columns may add fill.
    assert!(nnz <= interior + 8 * plain.n + 16);
    let mut amd = HelixLu::analyze(&a, &v, 1).unwrap();
    amd.factor(&v).unwrap();
    eprintln!(
        "four hubs AMD={} ND={nnz} interior={interior}",
        fill(&amd, a.n)
    );
    assert!(nnz <= fill(&amd, a.n));
}

fn pattern(n: usize, mut column: impl FnMut(usize) -> Vec<usize>) -> CscPattern {
    let mut a = CscPattern {
        n,
        col_ptr: vec![0],
        row_idx: Vec::new(),
    };
    for j in 0..n {
        a.row_idx.extend(column(j));
        a.col_ptr.push(a.row_idx.len());
    }
    a
}

#[test]
fn empty_isolated_disconnected_dense_star_and_asymmetric_patterns() {
    for n in [0, 1, 2, 64, 65, 128, 129, 513] {
        let a = pattern(n, |_| vec![]);
        let tree = a.nested_dissection().unwrap();
        check_tree(&a, &tree);
        assert!(tree.tree.iter().all(|block| block.separator.is_empty()));
    }
    for n in [2, 32, 90, 128] {
        let clique = pattern(n, |_| (0..n).collect());
        check_tree(&clique, &clique.nested_dissection().unwrap());
    }
    // Count distinct neighbors across both triangles, ignoring duplicates.
    for degree in [96, 97] {
        let a = pattern(degree + 1, |j| {
            if j == 0 {
                (1..=degree / 2).collect()
            } else {
                vec![0, j, 0]
            }
        });
        let nd = a.nested_dissection().unwrap();
        check_tree(&a, &nd);
        assert_eq!(nd.hubs.len(), usize::from(degree > 96));
    }
    let star = pattern(512, |j| vec![0, j]);
    let nd = star.nested_dissection().unwrap();
    check_tree(&star, &nd);
    assert_eq!(nd.hubs, 511..512);
    assert_eq!(nd.perm[511], 0);
    let islands = pattern(400, |j| if j % 40 == 0 { vec![j] } else { vec![j, j - 1] });
    let nd = islands.nested_dissection().unwrap();
    check_tree(&islands, &nd);
    assert!(nd.tree.last().unwrap().separator.is_empty());
    let n = 2049;
    let path = pattern(n, |j| (j + 1..n).take(1).collect());
    let transposed = pattern(n, |j| if j == 0 { vec![] } else { vec![j - 1] });
    let nd = path.nested_dissection().unwrap();
    check_tree(&path, &nd);
    check_tree(&transposed, &nd);
    assert_eq!(nd, transposed.nested_dissection().unwrap());
    assert_eq!(nd.tree.last().unwrap().separator.len(), 1);
    let (a, _) = mesh(30, 1, 0);
    let triangular = pattern(a.n, |j| {
        let mut row = vec![j, j];
        for &i in a.row_idx[a.col_ptr[j]..a.col_ptr[j + 1]].iter().rev() {
            if i < j {
                row.extend([i, i]);
            }
        }
        row
    });
    let nd = triangular.nested_dissection().unwrap();
    check_tree(&triangular, &nd);
    assert_eq!(nd, a.nested_dissection().unwrap());
    assert!(pattern(2, |_| vec![2]).nested_dissection().is_err());
    let mut invalid = path;
    invalid.col_ptr.pop();
    assert!(invalid.nested_dissection().is_err());
}

#[test]
fn concurrent_dissection_and_helix_workers_agree_bit_for_bit() {
    for (width, layers) in [(64, 1), (100, 1), (20, 20)] {
        let (a, v) = mesh(width, layers, 0);
        let reference = a.nested_dissection().unwrap();
        let mut bits = None;
        for workers in [1, 4, 8] {
            thread::scope(|s| {
                for _ in 0..workers {
                    s.spawn(|| assert_eq!(a.nested_dissection().unwrap(), reference));
                }
            });
            let (mut lu, tree) = HelixLu::analyze_nested_dissection(&a, &v, workers).unwrap();
            assert_eq!(tree, reference);
            lu.factor(&v).unwrap();
            let (_, actual) = solve(&lu, &a, &v);
            if let Some(expected) = &bits {
                assert_eq!(&actual, expected);
            } else {
                bits = Some(actual);
            }
        }
    }
}

#[test]
fn matched_rows_and_concurrent_default_plans_stay_independent() {
    let (a, v) = mesh(32, 1, 0);
    let mut shifted = a.clone();
    for row in &mut shifted.row_idx {
        *row = (*row + 1) % a.n;
    }
    let reference = a.nested_dissection().unwrap();
    let run = |nd| {
        let mut lu = if nd {
            let (lu, summary) = HelixLu::analyze_nested_dissection(&shifted, &v, 1).unwrap();
            assert_eq!(summary, reference);
            lu
        } else {
            HelixLu::analyze(&shifted, &v, 1).unwrap()
        };
        lu.factor(&v).unwrap();
        (fill(&lu, a.n), solve(&lu, &shifted, &v).1)
    };
    let default = run(false);
    let nested = run(true);
    assert_ne!(default.0, nested.0);
    assert_eq!(run(false), default);
    let check = |first_nd| {
        assert!(HelixLu::analyze_nested_dissection(&shifted, &[], 1).is_err());
        if first_nd {
            assert_eq!(run(true), nested);
        }
        assert_eq!(run(false), default);
        assert_eq!(run(true), nested);
        assert_eq!(run(false), default);
    };
    thread::scope(|s| {
        for first_nd in [true, false, true, false] {
            s.spawn(move || check(first_nd));
        }
    });
}
