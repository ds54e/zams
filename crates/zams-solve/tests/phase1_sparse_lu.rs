use std::alloc::{GlobalAlloc, Layout, System};
use std::cell::Cell;
use std::hint::black_box;
use std::time::{Duration, Instant};
use zams_solve::linear::{Csc, Matrix, SparseFactor};
use zams_solve::sparse_lu::{
    scatter_csr_values, CscPattern, GpLu, RefactorStatus, SparseLuBackend,
};

struct CountingAllocator;
thread_local! { static COUNT: Cell<Option<usize>> = const { Cell::new(None) }; }
#[global_allocator]
static ALLOCATOR: CountingAllocator = CountingAllocator;

unsafe impl GlobalAlloc for CountingAllocator {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let _ = COUNT.try_with(|count| {
            if let Some(n) = count.get() {
                count.set(Some(n + 1));
            }
        });
        // SAFETY: layout comes directly from the caller of GlobalAlloc.
        unsafe { System.alloc(layout) }
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        // SAFETY: all allocations and their original layouts are forwarded to System.
        unsafe { System.dealloc(ptr, layout) }
    }
}

fn allocations(f: impl FnOnce()) -> usize {
    COUNT.set(Some(0));
    f();
    COUNT.replace(None).unwrap()
}

#[test]
fn ordering_allocations_on_repeated_blocks() {
    let count = |n| {
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).map(|j| 2 * j).collect(),
            row_idx: (0..n).flat_map(|j| [j & !1, j | 1]).collect(),
        };
        allocations(|| {
            black_box(GpLu::analyze(&pattern).unwrap());
        })
    };
    // Allow geometric growth of the block ends and CSC offsets. Each
    // additional two-column block should fit in the same ordering scratch.
    let small = count(512);
    let large = count(4096);
    assert!(
        large <= small + 16,
        "allocations grew from {small} to {large}"
    );
}

fn csc(a: &Matrix) -> (CscPattern, Vec<f64>) {
    let c = Csc::from(a);
    (
        CscPattern {
            n: a.dim(),
            col_ptr: c.offsets,
            row_idx: c.row_indices,
        },
        c.values,
    )
}

fn conductance(a: &mut Matrix, p: usize, n: usize, g: f64) {
    a.add(p, p, g);
    a.add(p, n, -g);
    a.add(n, p, -g);
    a.add(n, n, g);
}

fn vccs(a: &mut Matrix, p: usize, n: usize, cp: usize, cn: usize, gm: f64) {
    a.add(p, cp, gm);
    a.add(p, cn, -gm);
    a.add(n, cp, -gm);
    a.add(n, cn, gm);
}

// Resistively loaded NMOS inverters. Each drain drives the next gate.
// Each transistor contributes gds, gm, and a transient Cgd companion.
fn inverter_chain(stages: usize, ring: bool, bias: f64) -> Matrix {
    let (vdd, vss, input, supply_branch, drive_branch) =
        (stages, stages + 1, stages + 2, stages + 3, stages + 4);
    let mut a = Matrix::new(stages + 5);
    a.add(vss, vss, 10.);
    for (node, branch) in [(vdd, supply_branch), (input, drive_branch)] {
        a.add(node, branch, 1.);
        a.add(branch, node, 1.);
        a.add(vss, branch, -1.);
        a.add(branch, vss, -1.);
    }
    for drain in 0..stages {
        let gate = if drain > 0 {
            drain - 1
        } else if ring {
            stages - 1
        } else {
            input
        };
        let width = 0.8 + (drain % 13) as f64 / 20.;
        conductance(&mut a, drain, vdd, 2e-3);
        conductance(&mut a, drain, vss, width * 5e-4);
        vccs(&mut a, drain, vss, gate, vss, width * bias);
        conductance(&mut a, drain, gate, width * 3e-4);
    }
    a
}

// Deterministic stamp locations and magnitudes, independent of the solver.
struct Random(u64);
impl Random {
    fn index(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((self.0 >> 32) as usize) % n
    }
}

fn sample(case: usize) -> Matrix {
    let mut rng = Random(case as u64 + 1);
    let nodes = 5 + rng.index(28);
    if case % 5 >= 3 {
        return inverter_chain(nodes, case % 5 == 4, 0.0004 + rng.index(150) as f64 * 1e-5);
    }
    let branches = if case % 5 == 1 { 3 } else { 0 };
    let mut a = Matrix::new(nodes + branches);
    for i in 0..nodes {
        a.add(i, i, 1. + rng.index(40) as f64 / 20.);
        conductance(&mut a, i, (i + 1) % nodes, 0.37);
        let j = rng.index(nodes);
        let k = rng.index(nodes);
        vccs(
            &mut a,
            i,
            j,
            k,
            (k + 1) % nodes,
            0.011 * rng.index(30) as f64,
        );
    }
    for b in 0..branches {
        // Grounded voltage source, floating ideal inductor at DC, and VCVS.
        let branch = nodes + b;
        a.add(b, branch, 1.);
        a.add(branch, b, 1.);
        if b > 0 {
            a.add(b + 1, branch, -1.);
            a.add(branch, b + 1, -1.);
        }
        if b == 2 {
            a.add(branch, 0, -0.31);
            a.add(branch, 4, 0.31);
        }
    }
    if case % 5 == 2 {
        // Independently scale KCL rows across sixteen decades to stress pivots.
        let mut scaled = Matrix::new(nodes);
        for i in 0..nodes {
            let exponent = match i {
                0 => -14,
                1 => 2,
                _ => rng.index(17) as i32 - 14,
            };
            for &(j, v) in a.row(i) {
                scaled.add(i, j, 10_f64.powi(exponent) * v);
            }
        }
        scaled
    } else {
        a
    }
}

fn rhs(a: &Matrix) -> Vec<f64> {
    a.product(
        &(0..a.dim())
            .map(|i| ((i * 23 + 3) % 127) as f64 / 67. - 0.91)
            .collect::<Vec<_>>(),
    )
}

#[test]
fn diverse_mna_backward_errors() {
    let mut worst = 0_f64;
    let mut improved = 0;
    for case in 0..250 {
        let a = sample(case);
        let (p, v) = csc(&a);
        let mut f = GpLu::analyze(&p).unwrap();
        f.factor(&v).unwrap();
        let b = rhs(&a);
        let mut x = vec![0.; p.n];
        let mut work = x.clone();
        let mut residual = x.clone();
        x.copy_from_slice(&b);
        f.solve(&mut x, &mut work);
        let before = a.backward_error(&x, &b);
        let eta = f.solve_with_refinement(&p, &v, &b, &mut x, &mut work, &mut residual);
        if before > 1e-12 && eta <= 1e-12 {
            improved += 1;
        }
        let external = a.backward_error(&x, &b);
        assert!(
            eta <= 1e-12 && external <= 1e-12,
            "case {case}: {eta:e}, {external:e}"
        );
        worst = worst.max(external);
    }
    assert!(improved > 0);
    println!("250 MNA matrices, worst componentwise backward error {worst:e}");
}

#[test]
fn identical_refactor_and_fresh_factor_solution_bits() {
    for a in [sample(12), inverter_chain(1000, false, 0.001)] {
        let (p, mut values) = csc(&a);
        let mut reused = GpLu::analyze(&p).unwrap();
        reused.factor(&values).unwrap();
        let b = rhs(&a);
        let mut work = vec![0.; p.n];
        for step in 0..2 {
            if step == 1 {
                // Changed Newton coefficients, same pivot sequence.
                for v in &mut values {
                    *v *= 1.03125;
                }
            }
            let mut fresh = GpLu::analyze(&p).unwrap();
            fresh.factor(&values).unwrap();
            assert_eq!(reused.refactor(&values).unwrap(), RefactorStatus::Reused);
            let mut x = b.clone();
            let mut y = b.clone();
            reused.solve(&mut x, &mut work);
            fresh.solve(&mut y, &mut work);
            assert!(x.iter().zip(y).all(|(&x, y)| x.to_bits() == y.to_bits()));
            assert_eq!(
                reused.stats().min_pivot_ratio,
                fresh.stats().min_pivot_ratio
            );
        }
    }
}

#[test]
fn repivot_when_threshold_fails_and_recover_from_singularity() {
    let mut a = Matrix::new(3);
    for (i, j, v) in [
        (0, 0, 1.),
        (1, 0, 2.),
        (0, 1, 1.),
        (1, 1, 4.),
        (1, 2, 3.),
        (2, 1, 1.),
        (2, 2, 5.),
    ] {
        a.add(i, j, v);
    }
    let (p, v) = csc(&a);
    let mut f = GpLu::analyze(&p).unwrap();
    f.factor(&v).unwrap();
    let s = f.stats();
    a.add(0, 0, -1.);
    let (_, collapsed) = csc(&a);
    let b = rhs(&a);
    let mut x = b.clone();
    let mut work = vec![0.; p.n];
    let count = allocations(|| {
        assert_eq!(f.refactor(&collapsed).unwrap(), RefactorStatus::Repivoted);
        f.solve(&mut x, &mut work);
    });
    assert_eq!(count, 0);
    assert!(f.stats().nnz_u > s.nnz_u); // new pivot introduces a fill slot
    assert_eq!(f.stats().repivots, 1);
    assert_eq!(f.stats().factor_calls, 2);
    assert!(a.backward_error(&x, &b) <= 1e-12);
    assert_eq!(allocations(|| assert!(f.refactor(&[0.; 7]).is_err())), 0);
    assert!(f.refactor(&v).is_err());
    f.factor(&v).unwrap();
    assert_eq!(f.refactor(&v).unwrap(), RefactorStatus::Reused);
}

#[test]
fn structural_slots_matching_and_validation() {
    let map = CscPattern::from_csr(3, &[0, 3, 4, 5], &[2, 0, 1, 0, 1]).unwrap();
    assert_eq!(map.pattern.col_ptr, [0, 2, 4, 5]);
    assert_eq!(map.pattern.row_idx, [0, 1, 0, 2, 0]);
    let mut vals = [0.; 5];
    scatter_csr_values(&[2., 0., 0., 3., 4.], &map.csr_to_csc, &mut vals);
    let mut f = GpLu::analyze(&map.pattern).unwrap();
    f.factor(&vals).unwrap();
    let mut b = [6., 3., 8.];
    f.solve(&mut b, &mut [0.; 3]);
    assert_eq!(b, [1., 2., 3.]);
    // Matching requires an alternating path from col 2 through col 0.
    assert!(CscPattern::from_csr(2, &[0, 2, 1], &[1]).is_err());
    assert!(CscPattern::from_csr(2, &[0, 2, 2], &[1, 1]).is_err());
    assert!(CscPattern::from_csr(1, &[0, 1], &[1]).is_err());
    let singular = CscPattern::from_csr(3, &[0, 3, 3, 5], &[0, 1, 2, 0, 2]).unwrap();
    assert!(GpLu::analyze(&singular.pattern).is_err());
    for invalid in [
        CscPattern {
            n: 1,
            col_ptr: vec![1, 1],
            row_idx: vec![0],
        },
        CscPattern {
            n: 1,
            col_ptr: vec![0, 1],
            row_idx: vec![1],
        },
    ] {
        assert!(GpLu::analyze(&invalid).is_err());
    }
    assert!(f.factor(&[f64::NAN; 5]).is_err());
}

#[test]
fn matrix_reuse_rejects_structure_changes_and_keeps_declared_zeros() {
    let mut a = Matrix::new(3);
    for i in 0..3 {
        a.add(i, i, 4.);
    }
    a.add(1, 0, 1.);
    a.add(1, 0, -1.);
    let mut f = SparseFactor::analyze(&a).unwrap();
    f.factor(&a).unwrap();
    a.add(1, 0, 2.);
    let mut b = [4., 10., 12.];
    assert_eq!(
        allocations(|| {
            assert_eq!(f.refactor(&a).unwrap(), RefactorStatus::Reused);
            f.solve(&mut b, &mut [0.; 3]);
        }),
        0
    );
    assert_eq!(b, [1., 2., 3.]);
    let mut changed = Matrix::new(3);
    for i in 0..3 {
        changed.add(i, i, 4.);
    }
    changed.add(1, 2, 1.);
    assert!(f.refactor(&changed).is_err());
}

#[test]
fn repeated_refactor_solve_and_refinement_allocate_nothing() {
    let a = inverter_chain(1000, false, 0.001);
    let (p, v) = csc(&a);
    let mut f = GpLu::analyze(&p).unwrap();
    f.factor(&v).unwrap();
    let b = rhs(&a);
    let mut x = b.clone();
    let mut work = b.clone();
    let mut residual = b.clone();
    let count = allocations(|| {
        for _ in 0..100 {
            assert_eq!(f.refactor(&v).unwrap(), RefactorStatus::Reused);
            x.copy_from_slice(&b);
            f.solve(&mut x, &mut work);
            black_box(&x);
            x.copy_from_slice(&b);
            f.solve_transpose(&mut x, &mut work);
            black_box(&x);
        }
        assert!(f.solve_with_refinement(&p, &v, &b, &mut x, &mut work, &mut residual) <= 1e-12);
    });
    assert_eq!(count, 0);
    assert_eq!(f.stats().refactor_calls, 100);
}

fn median<const N: usize>(mut sample: impl FnMut() -> Duration) -> f64 {
    let mut times = [Duration::ZERO; N];
    for t in &mut times {
        *t = sample();
    }
    times.sort_unstable();
    (times[N / 2 - 1].as_secs_f64() + times[N / 2].as_secs_f64()) * 5e5
}

#[test]
fn benchmark_1k_mos() {
    let a = inverter_chain(1000, false, 0.001);
    let (p, v) = csc(&a);
    let b = rhs(&a);
    let mut x = b.clone();
    let mut work = b.clone();
    let start = Instant::now();
    let mut f = GpLu::analyze(&p).unwrap();
    let analyze_us = start.elapsed().as_secs_f64() * 1e6;
    let factor_us = median::<20>(|| {
        let start = Instant::now();
        f.factor(black_box(&v)).unwrap();
        start.elapsed()
    });
    let refactor_us = median::<100>(|| {
        let start = Instant::now();
        let status = f.refactor(black_box(&v)).unwrap();
        let time = start.elapsed();
        assert_eq!(status, RefactorStatus::Reused);
        time
    });
    let solve_us = median::<100>(|| {
        x.copy_from_slice(&b);
        let start = Instant::now();
        f.solve(black_box(&mut x), &mut work);
        let time = start.elapsed();
        black_box(&x);
        time
    });
    let eta = a.backward_error(&x, &b);
    assert!(eta <= 1e-12, "{eta:e}");
    let stats = f.stats();
    let fill_ratio = (stats.nnz_l + stats.nnz_u - p.n) as f64 / v.len() as f64;
    println!("1k-MOS n={} analyze_us={analyze_us:.4} factor_us={factor_us:.4} refactor_us={refactor_us:.4} solve_us={solve_us:.4} nnz_a={} nnz_l={} nnz_u={} fill_ratio={fill_ratio:.6} speedup={:.4} eta={eta:e}",
        p.n,v.len(),stats.nnz_l,stats.nnz_u,factor_us/refactor_us);
}

#[test]
fn transpose_normwise_backward_errors() {
    let mut worst = 0_f64;
    for (case, a) in (0..250)
        .map(sample)
        .chain([inverter_chain(1000, false, 0.001)])
        .enumerate()
    {
        let (pattern, values) = csc(&a);
        let mut f = GpLu::analyze(&pattern).unwrap();
        f.factor(&values).unwrap();
        let b: Vec<_> = (0..pattern.n)
            .map(|i| ((i * 23 + 3) % 127) as f64 / 67. - 0.91)
            .collect();
        let mut y = b.clone();
        let mut work = vec![0.; pattern.n];
        assert_eq!(allocations(|| f.solve_transpose(&mut y, &mut work)), 0);

        let mut residual = 0_f64;
        let mut norm_at = 0_f64;
        for (j, &bj) in b.iter().enumerate() {
            let mut sum_abs = 0.;
            let mut r = -bj;
            for k in pattern.col_ptr[j]..pattern.col_ptr[j + 1] {
                let value = values[k];
                r += value * y[pattern.row_idx[k]];
                sum_abs += value.abs();
            }
            assert!(r.is_finite());
            residual = residual.max(r.abs());
            norm_at = norm_at.max(sum_abs);
        }
        let inf = |x: &[f64]| x.iter().fold(0_f64, |norm, v| norm.max(v.abs()));
        let error = residual / (norm_at * inf(&y) + inf(&b));
        assert!(error <= 1e-12, "case {case}: {error:e}");
        worst = worst.max(error);
    }
    println!("251 transpose systems, maximum normwise backward error {worst:e}, 0 allocations");
}
