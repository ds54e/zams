//! PEX P0 isolated-leaf property tests for the rail-less LDLᵀ solver.
//!
//! Cross-checks the sparse factorisation against a dense Gauss-elimination
//! oracle on small SPD inputs, exercises realistic 2-D RC-mesh Laplacians
//! at n = 500 and n = 2000 (including refactor reuse across `a0` values),
//! verifies 0-ULP multi-RHS and multi-thread determinism, and confirms the
//! fail-closed error paths on indefinite / non-finite / dim-mismatch input.

use std::sync::Arc;
use std::thread;

use zams_solve::linear::factor_trait::{FactorError, NumericFactor, SymbolicFactor};
use zams_solve::linear::ldl_railless::{self, LdlFactor, LdlWorkspace, Plan};

// ---------- small utilities -------------------------------------------------

/// Dense SPD matrix as row-major flat Vec<f64>.
#[derive(Clone)]
struct Dense {
    n: usize,
    data: Vec<f64>,
}

impl Dense {
    fn new(n: usize) -> Self {
        Self {
            n,
            data: vec![0.0; n * n],
        }
    }
    fn get(&self, i: usize, j: usize) -> f64 {
        self.data[i * self.n + j]
    }
    fn set(&mut self, i: usize, j: usize, v: f64) {
        self.data[i * self.n + j] = v;
    }
    fn add(&mut self, i: usize, j: usize, v: f64) {
        self.data[i * self.n + j] += v;
    }
    /// Convert full symmetric dense into CSC pattern + values.
    fn to_csc(&self) -> (Vec<usize>, Vec<usize>, Vec<f64>) {
        let n = self.n;
        let mut col_ptr = vec![0usize; n + 1];
        let mut row_idx: Vec<usize> = Vec::new();
        let mut vals: Vec<f64> = Vec::new();
        for j in 0..n {
            for i in 0..n {
                let v = self.get(i, j);
                if v != 0.0 || i == j {
                    row_idx.push(i);
                    vals.push(v);
                }
            }
            col_ptr[j + 1] = row_idx.len();
        }
        (col_ptr, row_idx, vals)
    }
    /// Dense Gauss elimination oracle (partial pivoting).
    fn solve(&self, b: &[f64]) -> Vec<f64> {
        let n = self.n;
        let mut a = self.data.clone();
        let mut x = b.to_vec();
        for k in 0..n {
            // partial pivot
            let mut piv_row = k;
            let mut piv_mag = a[k * n + k].abs();
            for r in (k + 1)..n {
                let m = a[r * n + k].abs();
                if m > piv_mag {
                    piv_mag = m;
                    piv_row = r;
                }
            }
            if piv_row != k {
                for c in 0..n {
                    a.swap(k * n + c, piv_row * n + c);
                }
                x.swap(k, piv_row);
            }
            let pk = a[k * n + k];
            assert!(pk.abs() > 0.0, "dense oracle singular");
            for r in (k + 1)..n {
                let m = a[r * n + k] / pk;
                a[r * n + k] = 0.0;
                for c in (k + 1)..n {
                    a[r * n + c] -= m * a[k * n + c];
                }
                x[r] -= m * x[k];
            }
        }
        let mut y = vec![0.0; n];
        for i in (0..n).rev() {
            let mut s = x[i];
            for c in (i + 1)..n {
                s -= a[i * n + c] * y[c];
            }
            y[i] = s / a[i * n + i];
        }
        y
    }
}

fn inf_norm(v: &[f64]) -> f64 {
    v.iter().fold(0.0f64, |m, x| m.max(x.abs()))
}

/// Residual ||A x - b||_inf / ||b||_inf for a dense SPD `A`.
fn residual_dense(a: &Dense, x: &[f64], b: &[f64]) -> f64 {
    let n = a.n;
    let mut r = vec![0.0; n];
    for (i, ri) in r.iter_mut().enumerate() {
        let mut s = 0.0;
        for (j, xj) in x.iter().enumerate() {
            s += a.get(i, j) * *xj;
        }
        *ri = s - b[i];
    }
    let nb = inf_norm(b).max(1.0);
    inf_norm(&r) / nb
}

/// Simple deterministic SPD builder: diagonally dominant random-ish matrix.
fn spd_small(n: usize, seed: u64) -> Dense {
    let mut a = Dense::new(n);
    let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let mut rand01 = || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((s >> 33) as u32 as f64) / (u32::MAX as f64)
    };
    for i in 0..n {
        for j in i..n {
            let v = if i == j {
                1.0 + rand01() * 2.0
            } else if rand01() < 0.35 {
                (rand01() - 0.5) * 0.4
            } else {
                0.0
            };
            a.set(i, j, v);
            a.set(j, i, v);
        }
    }
    // Make strictly diagonally dominant.
    for i in 0..n {
        let mut row_sum = 0.0;
        for j in 0..n {
            if j != i {
                row_sum += a.get(i, j).abs();
            }
        }
        a.set(i, i, a.get(i, i).abs() + row_sum + 1.0);
    }
    a
}

/// Realistic PEX-style 2D RC mesh Laplacian: `A = G + a0 * C`.
/// Grid is `w` x `h`; node (ix, iy) has id = iy * w + ix. Each node has
/// a resistor to ground, a cap to ground, and resistors / coupling caps
/// to its east and south neighbours.
struct RcMesh {
    w: usize,
    h: usize,
}

impl RcMesh {
    fn n(&self) -> usize {
        self.w * self.h
    }
    fn assemble(&self, a0: f64) -> Dense {
        let w = self.w;
        let h = self.h;
        let n = self.n();
        let g_grd = 1.0;
        let c_grd = 1e-12;
        let g_res = 1.0;
        let c_cpl = 1e-13;
        let mut a = Dense::new(n);
        let idx = |ix: usize, iy: usize| iy * w + ix;
        for iy in 0..h {
            for ix in 0..w {
                let p = idx(ix, iy);
                a.add(p, p, g_grd + a0 * c_grd);
                if ix + 1 < w {
                    let q = idx(ix + 1, iy);
                    let yk = g_res + a0 * c_cpl;
                    a.add(p, p, yk);
                    a.add(q, q, yk);
                    a.add(p, q, -yk);
                    a.add(q, p, -yk);
                }
                if iy + 1 < h {
                    let q = idx(ix, iy + 1);
                    let yk = g_res + a0 * c_cpl;
                    a.add(p, p, yk);
                    a.add(q, q, yk);
                    a.add(p, q, -yk);
                    a.add(q, p, -yk);
                }
            }
        }
        a
    }
}

// ---------- tests -----------------------------------------------------------

#[test]
fn fingerprint_tag_locked() {
    assert_eq!(ldl_railless::FINGERPRINT, 0x4c44_4c02);
}

#[test]
fn dense_oracle_small_medium_spd() {
    for &n in &[1usize, 2, 8, 32, 128] {
        let a = spd_small(n, 0xC0FFEE_u64 ^ n as u64);
        let (col_ptr, row_idx, vals) = a.to_csc();
        let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
        assert_eq!(<Plan as SymbolicFactor<f64>>::dim(&plan), n);
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(&vals, &mut ws).expect("factor");
        let mut b: Vec<f64> = (0..n).map(|k| 1.0 + (k as f64) * 0.37).collect();
        let b_ref = b.clone();
        plan.apply_into(&ws, &mut b).expect("solve");
        let res = residual_dense(&a, &b, &b_ref);
        assert!(res < 1e-13, "n={n} residual={res:e}");
        let x_oracle = a.solve(&b_ref);
        let mut max_diff = 0.0f64;
        for i in 0..n {
            max_diff = max_diff.max((b[i] - x_oracle[i]).abs());
        }
        assert!(max_diff < 1e-10, "n={n} vs oracle diff={max_diff:e}");
    }
}

fn mesh_dims(n: usize) -> (usize, usize) {
    let w = (n as f64).sqrt().round() as usize;
    let h = n.div_ceil(w);
    (w, h)
}

#[test]
fn rc_mesh_500_accuracy_and_refactor_reuse() {
    let (w, h) = mesh_dims(500);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let t0 = std::time::Instant::now();
    let a = mesh.assemble(1.0e9);
    let (col_ptr, row_idx, _) = a.to_csc();
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let t_sym = t0.elapsed();
    let mut ws = LdlWorkspace::new(&plan);
    let a0_values = [
        1.0e8, 2.5e8, 5.0e8, 1.0e9, 2.0e9, 4.0e9, 8.0e9, 1.6e10, 3.2e10, 6.4e10,
    ];
    let mut factor_total = std::time::Duration::ZERO;
    let mut solve_total = std::time::Duration::ZERO;
    for &a0 in &a0_values {
        let ak = mesh.assemble(a0);
        let (_, _, vals) = ak.to_csc();
        let t_f = std::time::Instant::now();
        plan.factor_into(&vals, &mut ws).expect("factor");
        factor_total += t_f.elapsed();
        let mut b: Vec<f64> = (0..n)
            .map(|k| ((k * 2654435761) as u32 as f64) / 1e9)
            .collect();
        let b_ref = b.clone();
        let t_s = std::time::Instant::now();
        plan.apply_into(&ws, &mut b).expect("solve");
        solve_total += t_s.elapsed();
        let res = residual_dense(&ak, &b, &b_ref);
        assert!(res < 1e-12, "a0={a0} residual={res:e}");
    }
    eprintln!(
        "[pex_p0_ldl] n=500 sym={:?} factor_avg={:?} solve_avg={:?}",
        t_sym,
        factor_total / a0_values.len() as u32,
        solve_total / a0_values.len() as u32,
    );
}

#[test]
fn rc_mesh_2000_accuracy_timing() {
    let (w, h) = mesh_dims(2000);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let a = mesh.assemble(1.0e9);
    let (col_ptr, row_idx, vals) = a.to_csc();
    let t_sym = std::time::Instant::now();
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let sym_dur = t_sym.elapsed();
    let mut ws = LdlWorkspace::new(&plan);
    let t_f = std::time::Instant::now();
    plan.factor_into(&vals, &mut ws).expect("factor");
    let factor_dur = t_f.elapsed();
    let mut b: Vec<f64> = (0..n).map(|k| 1.0 + (k as f64) * 1e-3).collect();
    let b_ref = b.clone();
    let t_s = std::time::Instant::now();
    plan.apply_into(&ws, &mut b).expect("solve");
    let solve_dur = t_s.elapsed();
    let res = residual_dense(&a, &b, &b_ref);
    assert!(res < 1e-12, "n={n} residual={res:e}");
    eprintln!(
        "[pex_p0_ldl] n={n} nnzL={} sym={:?} factor={:?} solve={:?}",
        <Plan as SymbolicFactor<f64>>::factor_nnz(&plan),
        sym_dur,
        factor_dur,
        solve_dur,
    );
}

#[test]
fn multi_rhs_bit_exact_vs_single() {
    let (w, h) = (24, 24);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let a = mesh.assemble(5.0e8);
    let (col_ptr, row_idx, vals) = a.to_csc();
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = LdlWorkspace::new(&plan);
    plan.factor_into(&vals, &mut ws).expect("factor");

    for &k in &[1usize, 3, 8, 17] {
        let mut singles: Vec<Vec<f64>> = (0..k)
            .map(|j| (0..n).map(|i| ((i + j * 97) as f64).sin()).collect())
            .collect();
        let mut multis = singles.clone();

        for s in singles.iter_mut() {
            plan.apply_into(&ws, s).expect("single");
        }

        let mut refs: Vec<&mut [f64]> = multis.iter_mut().map(|v| v.as_mut_slice()).collect();
        plan.apply_multi(&ws, &mut refs).expect("multi");

        for j in 0..k {
            for i in 0..n {
                assert_eq!(
                    singles[j][i].to_bits(),
                    multis[j][i].to_bits(),
                    "k={k} rhs={j} i={i}"
                );
            }
        }
    }
}

#[test]
fn threaded_bit_exact_determinism() {
    let (w, h) = (20, 20);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let a = mesh.assemble(2.5e9);
    let (col_ptr, row_idx, vals) = a.to_csc();
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let plan: Arc<Plan> = plan;

    // Reference solution (single thread).
    let mut ws_ref = LdlWorkspace::new(&plan);
    plan.factor_into(&vals, &mut ws_ref).expect("ref factor");
    let b0: Vec<f64> = (0..n).map(|i| 1.0 / (1.0 + i as f64)).collect();
    let mut x_ref = b0.clone();
    plan.apply_into(&ws_ref, &mut x_ref).expect("ref solve");

    for &t in &[1usize, 4, 8, 20] {
        let plan_arc = Arc::clone(&plan);
        let vals_ref = &vals;
        let b_ref = &b0;
        let x_ref_bits: Vec<u64> = x_ref.iter().map(|v| v.to_bits()).collect();
        thread::scope(|scope| {
            let mut handles = Vec::with_capacity(t);
            for _ in 0..t {
                let p = Arc::clone(&plan_arc);
                let expect = &x_ref_bits;
                handles.push(scope.spawn(move || {
                    let mut ws = LdlWorkspace::new(&p);
                    p.factor_into(vals_ref, &mut ws).expect("factor");
                    let mut x = b_ref.clone();
                    p.apply_into(&ws, &mut x).expect("solve");
                    for i in 0..x.len() {
                        assert_eq!(x[i].to_bits(), expect[i], "thread-{t} mismatch at i={i}");
                    }
                }));
            }
            for h in handles {
                h.join().expect("worker panicked");
            }
        });
    }
}

#[test]
fn fail_closed_indefinite() {
    // [[1, 0], [0, -2]] — SPD check should reject at col 1.
    let n = 2;
    let col_ptr = vec![0, 1, 2];
    let row_idx = vec![0, 1];
    let vals = vec![1.0, -2.0];
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = LdlWorkspace::new(&plan);
    match plan.factor_into(&vals, &mut ws) {
        Err(FactorError::SingularPivot { col, pivot }) => {
            assert_eq!(col, 1);
            assert!(pivot <= 0.0);
        }
        other => panic!("expected SingularPivot, got {other:?}"),
    }
}

#[test]
fn fail_closed_zero_diagonal() {
    let n = 3;
    // Diagonal = [1, 0, 1], no off-diagonals.
    let col_ptr = vec![0, 1, 2, 3];
    let row_idx = vec![0, 1, 2];
    let vals = vec![1.0, 0.0, 1.0];
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = LdlWorkspace::new(&plan);
    assert!(matches!(
        plan.factor_into(&vals, &mut ws),
        Err(FactorError::SingularPivot { col: 1, .. })
    ));
}

#[test]
fn fail_closed_rank_deficient() {
    // 2x2 rank-1: [[1, 1], [1, 1]] — second pivot is 0.
    let n = 2;
    let col_ptr = vec![0, 2, 4];
    let row_idx = vec![0, 1, 0, 1];
    let vals = vec![1.0, 1.0, 1.0, 1.0];
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = LdlWorkspace::new(&plan);
    assert!(matches!(
        plan.factor_into(&vals, &mut ws),
        Err(FactorError::SingularPivot { col: 1, .. })
    ));
}

#[test]
fn fail_closed_non_finite() {
    let n = 2;
    let col_ptr = vec![0, 1, 2];
    let row_idx = vec![0, 1];
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let vals = vec![1.0, bad];
        let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
        let mut ws = LdlWorkspace::new(&plan);
        let r = plan.factor_into(&vals, &mut ws);
        assert!(
            matches!(
                r,
                Err(FactorError::NonFinite { .. }) | Err(FactorError::SingularPivot { .. })
            ),
            "got {r:?} for bad={bad}"
        );
    }
}

#[test]
fn fail_closed_dim_mismatch() {
    let n = 3;
    let col_ptr = vec![0, 1, 2, 3];
    let row_idx = vec![0, 1, 2];
    let vals = vec![1.0, 1.0, 1.0];
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = LdlWorkspace::new(&plan);
    plan.factor_into(&vals, &mut ws).expect("factor");

    // Short RHS.
    let mut rhs_short = vec![1.0; 2];
    assert!(matches!(
        plan.apply_into(&ws, &mut rhs_short),
        Err(FactorError::DimMismatch)
    ));

    // Wrong-length value vector.
    let bad_vals = vec![1.0; 4];
    let mut ws2 = LdlWorkspace::new(&plan);
    assert!(matches!(
        plan.factor_into(&bad_vals, &mut ws2),
        Err(FactorError::DimMismatch)
    ));

    // Plan row-index out of range → SymbolicMismatch.
    let bad_rows = vec![0, 5, 2];
    assert!(matches!(
        Plan::build_interior(n, &col_ptr, &bad_rows),
        Err(FactorError::SymbolicMismatch)
    ));
}

#[test]
fn numeric_factor_trait_surface() {
    let (w, h) = (8, 8);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let a = mesh.assemble(1.0e9);
    let (col_ptr, row_idx, vals) = a.to_csc();
    let plan = Plan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    assert_eq!(
        <Plan as SymbolicFactor<f64>>::fingerprint(&plan),
        ldl_railless::FINGERPRINT
    );

    let mut f = LdlFactor::new(plan);
    NumericFactor::<f64>::refactor(&mut f, &vals).expect("refactor");
    let mut rhs: Vec<f64> = (0..n).map(|i| (i as f64).cos()).collect();
    NumericFactor::<f64>::solve_in_place(&f, &mut rhs).expect("solve");
    let mut a = vec![0.1; n];
    let mut b = vec![0.2; n];
    let mut refs: Vec<&mut [f64]> = vec![a.as_mut_slice(), b.as_mut_slice()];
    NumericFactor::<f64>::solve_multi(&f, &mut refs).expect("solve_multi");
}

#[test]
fn amd_reduces_grid_fill_and_preserves_upper_only_inputs() {
    let w = 32;
    let a = RcMesh { w, h: w }.assemble(1e9);
    let (ptr, rows, values) = a.to_csc();
    let mut upper_ptr = vec![0];
    let mut upper_rows = Vec::new();
    let mut upper_values = Vec::new();
    for j in 0..a.n {
        for p in ptr[j]..ptr[j + 1] {
            if rows[p] <= j {
                upper_rows.push(rows[p]);
                upper_values.push(values[p]);
            }
        }
        upper_ptr.push(upper_rows.len());
    }
    let full = Plan::build_interior(a.n, &ptr, &rows).unwrap();
    let upper = Plan::build_interior(a.n, &upper_ptr, &upper_rows).unwrap();
    // Row-major elimination fills the entire width after the first row.
    let natural = (a.n - w) * w + w - 1;
    eprintln!("grid natural={natural} amd={}", full.factor_nnz());
    assert!(full.factor_nnz() < natural / 2);
    assert_eq!(full.factor_nnz(), upper.factor_nnz());
    let solve = |plan: Arc<Plan>, v: &[f64]| {
        let mut ws = LdlWorkspace::new(&plan);
        plan.factor_into(v, &mut ws).unwrap();
        let mut rhs: Vec<_> = (0..a.n).map(|i| i as f64).collect();
        plan.apply_into(&ws, &mut rhs).unwrap();
        rhs.into_iter().map(f64::to_bits).collect::<Vec<_>>()
    };
    assert_eq!(solve(full, &values), solve(upper, &upper_values));
}

#[test]
fn multi4_matches_scalar_bits_across_orderings_and_tails() {
    let ladder = RcMesh { w: 37, h: 1 }.assemble(1e9);
    let grid = RcMesh { w: 13, h: 11 }.assemble(5e8);
    // Congruence by a diagonal matrix preserves SPD while stretching
    // the diagonal (and hence the condition number) by roughly 2^40.
    let mut scaled = grid.clone();
    for i in 0..scaled.n {
        for j in 0..scaled.n {
            let exponent = (i % 21 + j % 21) as i32 - 20;
            scaled.set(i, j, grid.get(i, j) * 2f64.powi(exponent));
        }
    }
    for (name, a) in [("natural", ladder), ("amd", grid), ("scaled", scaled)] {
        let (ptr, rows, values) = a.to_csc();
        let plan = Plan::build_interior(a.n, &ptr, &rows).unwrap();
        let mut ws = LdlWorkspace::new(&plan);
        assert!(matches!(
            plan.apply_multi4(&mut ws),
            Err(FactorError::SymbolicMismatch)
        ));
        plan.factor_into(&values, &mut ws).unwrap();
        for count in [1, 2, 3, 4, 5, 7, 8, 9] {
            let mut actual: Vec<Vec<f64>> = (0..count)
                .map(|j| {
                    (0..a.n)
                        .map(|i| match j % 4 {
                            0 => {
                                if i == j {
                                    1.
                                } else {
                                    0.
                                }
                            }
                            1 => -0.,
                            _ => ((i + 97 * j) as f64).sin(),
                        })
                        .collect()
                })
                .collect();
            let mut expected = actual.clone();
            for col in &mut expected {
                plan.apply_into(&ws, col).unwrap();
            }
            let (batches, tail) = actual.as_chunks_mut::<4>();
            for batch in batches {
                for (i, row) in ws.rhs4_mut().iter_mut().enumerate() {
                    *row = std::array::from_fn(|lane| batch[lane][i]);
                }
                plan.apply_multi4(&mut ws).unwrap();
                for (i, row) in ws.rhs4_mut().iter().enumerate() {
                    for lane in 0..4 {
                        batch[lane][i] = row[lane];
                    }
                }
            }
            for col in tail {
                plan.apply_into(&ws, col).unwrap();
            }
            for (j, (got, want)) in actual.iter().zip(expected).enumerate() {
                for (i, (&x, y)) in got.iter().zip(want).enumerate() {
                    assert!(x.is_finite());
                    assert_eq!(
                        x.to_bits(),
                        y.to_bits(),
                        "{name} count={count} rhs={j} row={i}"
                    );
                }
            }
        }
        assert!(plan.factor_into(&[], &mut ws).is_err());
        assert!(matches!(
            plan.apply_multi4(&mut ws),
            Err(FactorError::SymbolicMismatch)
        ));
    }
}

#[test]
fn reduced_multi4_schur_columns_match_scalar_with_cancelled_edges() {
    use zams_solve::linear::Matrix;
    use zams_solve::PassiveSchur;

    let a = RcMesh { w: 7, h: 5 }.assemble(1e9);
    let (ptr, rows, values) = a.to_csc();
    let plan = Plan::build_interior(a.n, &ptr, &rows).unwrap();
    let mut ws = LdlWorkspace::new(&plan);
    plan.factor_into(&values, &mut ws).unwrap();
    for count in [1, 2, 3, 4, 5, 7, 8, 9] {
        let n = a.n;
        let mut g = Matrix::new(2 * n);
        let mut c = Matrix::new(2 * n);
        // A_bb = 0 and A_bi = -I expose the full solution in each Schur column.
        for i in 0..n {
            g.add(i, n + i, -1.);
            for j in 0..n {
                g.add(n + i, n + j, a.get(i, j));
            }
        }
        let mut expected = vec![vec![0.; n]; n];
        for j in 0..count {
            let b = &mut expected[2 * j];
            b[j] = j as f64 + 0.125;
            b[n - 1] = -0.375;
            g.add(n + j, 2 * j, b[j]);
            g.add(2 * n - 1, 2 * j, b[n - 1]);
            // Interleaved odd columns disappear at k = 1.
            g.add(n + j, 2 * j + 1, 1.);
            c.add(n + j, 2 * j + 1, -1.);
            plan.apply_into(&ws, b).unwrap();
        }
        let mut schur = PassiveSchur::new(g, c, n, 1).unwrap();
        let h = schur.prepare_for_k(1.).unwrap();
        for (j, col) in expected.iter().enumerate() {
            for (i, &v) in col.iter().enumerate() {
                assert_eq!(
                    h.get(i, j).to_bits(),
                    v.to_bits(),
                    "count={count} ({i},{j})"
                );
            }
        }
    }
}
