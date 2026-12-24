//! PEX P1 isolated-leaf property tests for the non-conjugate complex
//! symmetric LDLᵀ solver.

use std::sync::Arc;
use std::thread;

use zams_solve::linear::complex_ldl::{
    self, apply_batch_4freq, ComplexLdlWorkspace, ComplexSymLdlFactor, ComplexSymPlan,
};
use zams_solve::linear::factor_trait::{FactorError, NumericFactor, SymbolicFactor};
use zams_solve::Complex64;

// ---------- small utilities -------------------------------------------------

#[inline]
fn c(re: f64, im: f64) -> Complex64 {
    Complex64::new(re, im)
}

fn cabs(z: Complex64) -> f64 {
    z.abs()
}

/// Dense complex-symmetric matrix as row-major flat Vec<Complex64>.
#[derive(Clone)]
struct CDense {
    n: usize,
    data: Vec<Complex64>,
}

impl CDense {
    fn new(n: usize) -> Self {
        Self {
            n,
            data: vec![Complex64::default(); n * n],
        }
    }
    fn get(&self, i: usize, j: usize) -> Complex64 {
        self.data[i * self.n + j]
    }
    fn set(&mut self, i: usize, j: usize, v: Complex64) {
        self.data[i * self.n + j] = v;
    }
    fn add(&mut self, i: usize, j: usize, v: Complex64) {
        self.data[i * self.n + j] += v;
    }
    fn to_csc(&self) -> (Vec<usize>, Vec<usize>, Vec<Complex64>) {
        let n = self.n;
        let mut col_ptr = vec![0usize; n + 1];
        let mut row_idx: Vec<usize> = Vec::new();
        let mut vals: Vec<Complex64> = Vec::new();
        for j in 0..n {
            for i in 0..n {
                let v = self.get(i, j);
                if v != Complex64::default() || i == j {
                    row_idx.push(i);
                    vals.push(v);
                }
            }
            col_ptr[j + 1] = row_idx.len();
        }
        (col_ptr, row_idx, vals)
    }
    /// Dense complex Gauss-elimination oracle with partial pivoting.
    fn solve(&self, b: &[Complex64]) -> Vec<Complex64> {
        let n = self.n;
        let mut a = self.data.clone();
        let mut x = b.to_vec();
        for k in 0..n {
            let mut piv_row = k;
            let mut piv_mag = cabs(a[k * n + k]);
            for r in (k + 1)..n {
                let m = cabs(a[r * n + k]);
                if m > piv_mag {
                    piv_mag = m;
                    piv_row = r;
                }
            }
            if piv_row != k {
                for col in 0..n {
                    a.swap(k * n + col, piv_row * n + col);
                }
                x.swap(k, piv_row);
            }
            let pk = a[k * n + k];
            assert!(cabs(pk) > 0.0, "dense oracle singular at k={k}");
            for r in (k + 1)..n {
                let m = a[r * n + k] / pk;
                a[r * n + k] = Complex64::default();
                for col in (k + 1)..n {
                    let akc = a[k * n + col];
                    a[r * n + col] -= m * akc;
                }
                let xk = x[k];
                x[r] -= m * xk;
            }
        }
        let mut y = vec![Complex64::default(); n];
        for i in (0..n).rev() {
            let mut s = x[i];
            for col in (i + 1)..n {
                s -= a[i * n + col] * y[col];
            }
            y[i] = s / a[i * n + i];
        }
        y
    }
}

fn inf_norm(v: &[Complex64]) -> f64 {
    v.iter().fold(0.0f64, |m, z| m.max(cabs(*z)))
}

fn residual(a: &CDense, x: &[Complex64], b: &[Complex64]) -> f64 {
    let n = a.n;
    let mut r = vec![Complex64::default(); n];
    for (i, ri) in r.iter_mut().enumerate() {
        let mut s = Complex64::default();
        for (j, xj) in x.iter().enumerate() {
            s += a.get(i, j) * *xj;
        }
        *ri = s - b[i];
    }
    let nb = inf_norm(b).max(1.0);
    inf_norm(&r) / nb
}

/// Deterministic complex-symmetric SPD-ish matrix.
fn complex_sym_small(n: usize, seed: u64, w: f64) -> CDense {
    let mut a = CDense::new(n);
    let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    let mut rand01 = || {
        s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((s >> 33) as u32 as f64) / (u32::MAX as f64)
    };
    for i in 0..n {
        for j in i..n {
            if i == j {
                a.set(i, j, c(1.0 + rand01() * 2.0, (0.5 + rand01()) * w));
            } else if rand01() < 0.35 {
                let gij = (rand01() - 0.5) * 0.4;
                let cij = (rand01() - 0.5) * 0.3 * w;
                let v = c(gij, cij);
                a.set(i, j, v);
                a.set(j, i, v);
            }
        }
    }
    for i in 0..n {
        let mut row_re = 0.0f64;
        let mut row_im = 0.0f64;
        for j in 0..n {
            if j != i {
                row_re += a.get(i, j).re.abs();
                row_im += a.get(i, j).im.abs();
            }
        }
        let d = a.get(i, i);
        a.set(i, i, c(d.re.abs() + row_re + 1.0, d.im + row_im + w));
    }
    a
}

/// 2-D PEX-style RC mesh Laplacian: `A(w) = G + j·w·C`.
struct RcMesh {
    w: usize,
    h: usize,
}

impl RcMesh {
    fn n(&self) -> usize {
        self.w * self.h
    }
    fn assemble(&self, omega: f64) -> CDense {
        let w = self.w;
        let h = self.h;
        let n = self.n();
        let g_grd = 1.0;
        let c_grd = 1e-12;
        let g_res = 1.0;
        let c_cpl = 1e-13;
        let mut a = CDense::new(n);
        let idx = |ix: usize, iy: usize| iy * w + ix;
        for iy in 0..h {
            for ix in 0..w {
                let p = idx(ix, iy);
                a.add(p, p, c(g_grd, omega * c_grd));
                if ix + 1 < w {
                    let q = idx(ix + 1, iy);
                    let yk = c(g_res, omega * c_cpl);
                    a.add(p, p, yk);
                    a.add(q, q, yk);
                    let nk = c(-yk.re, -yk.im);
                    a.add(p, q, nk);
                    a.add(q, p, nk);
                }
                if iy + 1 < h {
                    let q = idx(ix, iy + 1);
                    let yk = c(g_res, omega * c_cpl);
                    a.add(p, p, yk);
                    a.add(q, q, yk);
                    let nk = c(-yk.re, -yk.im);
                    a.add(p, q, nk);
                    a.add(q, p, nk);
                }
            }
        }
        a
    }
}

fn mesh_dims(n: usize) -> (usize, usize) {
    let w = (n as f64).sqrt().round() as usize;
    let h = n.div_ceil(w);
    (w, h)
}

// ---------- tests -----------------------------------------------------------

#[test]
fn complex_fingerprint_tag_locked() {
    assert_eq!(complex_ldl::COMPLEX_FINGERPRINT, 0x434c_444c);
}

#[test]
fn dense_oracle_complex_symmetric() {
    for &n in &[1usize, 2, 8, 32, 64] {
        let a = complex_sym_small(n, 0xC0FF_EE42 ^ n as u64, 1.0e9);
        let (col_ptr, row_idx, vals) = a.to_csc();
        let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
        assert_eq!(<ComplexSymPlan as SymbolicFactor<Complex64>>::dim(&plan), n);
        let mut ws = ComplexLdlWorkspace::new(&plan);
        plan.factor_into(&vals, &mut ws).expect("factor");
        let mut b: Vec<Complex64> = (0..n)
            .map(|k| c(1.0 + (k as f64) * 0.37, 0.5 - (k as f64) * 0.11))
            .collect();
        let b_ref = b.clone();
        plan.apply_into(&ws, &mut b).expect("solve");
        let res = residual(&a, &b, &b_ref);
        assert!(res < 1e-12, "n={n} residual={res:e}");
        let x_oracle = a.solve(&b_ref);
        let mut max_diff = 0.0f64;
        for i in 0..n {
            max_diff = max_diff.max(cabs(b[i] - x_oracle[i]));
        }
        assert!(max_diff < 1e-9, "n={n} vs oracle diff={max_diff:e}");
    }
}

#[test]
fn pex_rc_mesh_500_frequency_sweep_single_symbolic() {
    let (w, h) = mesh_dims(500);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let t0 = std::time::Instant::now();
    let a0 = mesh.assemble(1.0e9);
    let (col_ptr, row_idx, _) = a0.to_csc();
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let t_sym = t0.elapsed();
    let mut ws = ComplexLdlWorkspace::new(&plan);

    const FREQS: usize = 20;
    let mut factor_total = std::time::Duration::ZERO;
    let mut solve_total = std::time::Duration::ZERO;
    for k in 0..FREQS {
        let log_hz = 6.0 + (k as f64) * (11.0 - 6.0) / (FREQS as f64 - 1.0);
        let omega = 2.0 * std::f64::consts::PI * 10f64.powf(log_hz);
        let ak = mesh.assemble(omega);
        let (_, _, vals) = ak.to_csc();
        let t_f = std::time::Instant::now();
        plan.factor_into(&vals, &mut ws).expect("factor");
        factor_total += t_f.elapsed();
        let mut b: Vec<Complex64> = (0..n)
            .map(|i| {
                c(
                    ((i * 2654435761) as u32 as f64) / 1e9,
                    ((i as f64) * 0.001).sin(),
                )
            })
            .collect();
        let b_ref = b.clone();
        let t_s = std::time::Instant::now();
        plan.apply_into(&ws, &mut b).expect("solve");
        solve_total += t_s.elapsed();
        let res = residual(&ak, &b, &b_ref);
        assert!(res < 1e-12, "omega={omega:e} residual={res:e}");
    }
    eprintln!(
        "[pex_p1_cldl] n=500 freqs={FREQS} sym={:?} factor_avg={:?} solve_avg={:?}",
        t_sym,
        factor_total / FREQS as u32,
        solve_total / FREQS as u32,
    );
}

#[test]
fn pex_rc_mesh_1024_frequency_sweep_single_symbolic() {
    let (w, h) = mesh_dims(1024);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let t_sym = std::time::Instant::now();
    let a0 = mesh.assemble(1.0e9);
    let (col_ptr, row_idx, _) = a0.to_csc();
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let sym_dur = t_sym.elapsed();
    let mut ws = ComplexLdlWorkspace::new(&plan);

    const FREQS: usize = 20;
    let mut factor_total = std::time::Duration::ZERO;
    let mut solve_total = std::time::Duration::ZERO;
    let mut max_res = 0.0f64;
    for k in 0..FREQS {
        let log_hz = 6.0 + (k as f64) * (11.0 - 6.0) / (FREQS as f64 - 1.0);
        let omega = 2.0 * std::f64::consts::PI * 10f64.powf(log_hz);
        let ak = mesh.assemble(omega);
        let (_, _, vals) = ak.to_csc();
        let t_f = std::time::Instant::now();
        plan.factor_into(&vals, &mut ws).expect("factor");
        factor_total += t_f.elapsed();
        let mut b: Vec<Complex64> = (0..n)
            .map(|i| c(1.0 + (i as f64) * 1e-4, ((i as f64) * 1e-3).cos()))
            .collect();
        let b_ref = b.clone();
        let t_s = std::time::Instant::now();
        plan.apply_into(&ws, &mut b).expect("solve");
        solve_total += t_s.elapsed();
        let res = residual(&ak, &b, &b_ref);
        assert!(res < 1e-12, "omega={omega:e} residual={res:e}");
        if res > max_res {
            max_res = res;
        }
    }
    eprintln!(
        "[pex_p1_cldl] n={n} freqs={FREQS} nnzL={} sym={:?} factor_avg={:?} solve_avg={:?} max_res={:e}",
        <ComplexSymPlan as SymbolicFactor<Complex64>>::factor_nnz(&plan),
        sym_dur,
        factor_total / FREQS as u32,
        solve_total / FREQS as u32,
        max_res,
    );
}

#[test]
fn multi_rhs_bit_exact_vs_single() {
    let (w, h) = (24, 24);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let a = mesh.assemble(5.0e8);
    let (col_ptr, row_idx, vals) = a.to_csc();
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = ComplexLdlWorkspace::new(&plan);
    plan.factor_into(&vals, &mut ws).expect("factor");

    for &k in &[1usize, 4, 8, 13] {
        let mut singles: Vec<Vec<Complex64>> = (0..k)
            .map(|j| {
                (0..n)
                    .map(|i| c(((i + j * 97) as f64).sin(), ((i + j * 37) as f64).cos()))
                    .collect()
            })
            .collect();
        let mut multis = singles.clone();

        for s in singles.iter_mut() {
            plan.apply_into(&ws, s).expect("single");
        }

        let mut refs: Vec<&mut [Complex64]> = multis.iter_mut().map(|v| v.as_mut_slice()).collect();
        plan.apply_multi(&ws, &mut refs).expect("multi");

        for j in 0..k {
            for i in 0..n {
                assert_eq!(
                    singles[j][i].re.to_bits(),
                    multis[j][i].re.to_bits(),
                    "k={k} rhs={j} i={i} re"
                );
                assert_eq!(
                    singles[j][i].im.to_bits(),
                    multis[j][i].im.to_bits(),
                    "k={k} rhs={j} i={i} im"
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
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let plan: Arc<ComplexSymPlan> = plan;

    let mut ws_ref = ComplexLdlWorkspace::new(&plan);
    plan.factor_into(&vals, &mut ws_ref).expect("ref factor");
    let b0: Vec<Complex64> = (0..n)
        .map(|i| c(1.0 / (1.0 + i as f64), (i as f64) * 1e-4))
        .collect();
    let mut x_ref = b0.clone();
    plan.apply_into(&ws_ref, &mut x_ref).expect("ref solve");
    let x_ref_bits: Vec<(u64, u64)> = x_ref
        .iter()
        .map(|z| (z.re.to_bits(), z.im.to_bits()))
        .collect();

    for &t in &[1usize, 4, 8, 20] {
        let plan_arc = Arc::clone(&plan);
        let vals_ref = &vals;
        let b_ref = &b0;
        thread::scope(|scope| {
            let mut handles = Vec::with_capacity(t);
            for _ in 0..t {
                let p = Arc::clone(&plan_arc);
                let expect = &x_ref_bits;
                handles.push(scope.spawn(move || {
                    let mut ws = ComplexLdlWorkspace::new(&p);
                    p.factor_into(vals_ref, &mut ws).expect("factor");
                    let mut x = b_ref.clone();
                    p.apply_into(&ws, &mut x).expect("solve");
                    for i in 0..x.len() {
                        assert_eq!(x[i].re.to_bits(), expect[i].0, "thr={t} i={i} re");
                        assert_eq!(x[i].im.to_bits(), expect[i].1, "thr={t} i={i} im");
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
fn apply_batch_4freq_smoke() {
    let (w, h) = (16, 16);
    let mesh = RcMesh { w, h };
    let n = mesh.n();
    let a0 = mesh.assemble(1.0e9);
    let (col_ptr, row_idx, _) = a0.to_csc();
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");

    let omegas = [1.0e8, 5.0e8, 2.5e9, 1.0e10];
    let ak: Vec<CDense> = omegas.iter().map(|&w| mesh.assemble(w)).collect();
    let vals: Vec<Vec<Complex64>> = ak.iter().map(|m| m.to_csc().2).collect();

    let rhs_base: Vec<Complex64> = (0..n)
        .map(|i| c(1.0 + (i as f64) * 0.001, 0.25 - (i as f64) * 1e-4))
        .collect();
    let mut rhss = [
        rhs_base.clone(),
        rhs_base.clone(),
        rhs_base.clone(),
        rhs_base.clone(),
    ];
    let [r0, r1, r2, r3] = &mut rhss;
    apply_batch_4freq(
        &plan,
        [&vals[0], &vals[1], &vals[2], &vals[3]],
        [
            r0.as_mut_slice(),
            r1.as_mut_slice(),
            r2.as_mut_slice(),
            r3.as_mut_slice(),
        ],
    )
    .expect("batch_4freq");

    for (k, out) in rhss.iter().enumerate() {
        let res = residual(&ak[k], out, &rhs_base);
        assert!(res < 1e-12, "omega={} residual={res:e}", omegas[k]);
    }
}

#[test]
fn fail_closed_isotropic_zero_pivot() {
    let n = 2;
    let col_ptr = vec![0, 2, 4];
    let row_idx = vec![0, 1, 0, 1];
    let vals = vec![c(1.0, 0.0), c(0.0, 1.0), c(0.0, 1.0), c(-1.0, 0.0)];
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = ComplexLdlWorkspace::new(&plan);
    match plan.factor_into(&vals, &mut ws) {
        Err(FactorError::SingularPivot { col, pivot }) => {
            assert_eq!(col, 1);
            assert!(pivot < 1e-12, "pivot={pivot:e}");
        }
        other => panic!("expected SingularPivot, got {other:?}"),
    }
}

#[test]
fn fail_closed_zero_diagonal() {
    let n = 3;
    let col_ptr = vec![0, 1, 2, 3];
    let row_idx = vec![0, 1, 2];
    let vals = vec![c(1.0, 0.0), c(0.0, 0.0), c(1.0, 0.0)];
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = ComplexLdlWorkspace::new(&plan);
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
        for which in 0..2 {
            let mut vals = vec![c(1.0, 0.0), c(2.0, 0.5)];
            if which == 0 {
                vals[1] = c(bad, 0.0);
            } else {
                vals[1] = c(0.0, bad);
            }
            let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
            let mut ws = ComplexLdlWorkspace::new(&plan);
            let r = plan.factor_into(&vals, &mut ws);
            assert!(
                matches!(
                    r,
                    Err(FactorError::NonFinite { .. }) | Err(FactorError::SingularPivot { .. })
                ),
                "got {r:?} for bad={bad} which={which}"
            );
        }
    }
}

#[test]
fn fail_closed_dim_mismatch() {
    let n = 3;
    let col_ptr = vec![0, 1, 2, 3];
    let row_idx = vec![0, 1, 2];
    let vals = vec![c(1.0, 0.0), c(1.0, 0.0), c(1.0, 0.0)];
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    let mut ws = ComplexLdlWorkspace::new(&plan);
    plan.factor_into(&vals, &mut ws).expect("factor");

    let mut rhs_short = vec![c(1.0, 0.0); 2];
    assert!(matches!(
        plan.apply_into(&ws, &mut rhs_short),
        Err(FactorError::DimMismatch)
    ));

    let bad_vals = vec![c(1.0, 0.0); 4];
    let mut ws2 = ComplexLdlWorkspace::new(&plan);
    assert!(matches!(
        plan.factor_into(&bad_vals, &mut ws2),
        Err(FactorError::DimMismatch)
    ));

    let bad_rows = vec![0, 5, 2];
    assert!(matches!(
        ComplexSymPlan::build_interior(n, &col_ptr, &bad_rows),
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
    let plan = ComplexSymPlan::build_interior(n, &col_ptr, &row_idx).expect("plan");
    assert_eq!(
        <ComplexSymPlan as SymbolicFactor<Complex64>>::fingerprint(&plan),
        complex_ldl::COMPLEX_FINGERPRINT
    );

    let mut f = ComplexSymLdlFactor::new(plan);
    <ComplexSymLdlFactor as NumericFactor<Complex64>>::refactor(&mut f, &vals).expect("refactor");
    let mut rhs: Vec<Complex64> = (0..n)
        .map(|i| c((i as f64).cos(), (i as f64).sin()))
        .collect();
    <ComplexSymLdlFactor as NumericFactor<Complex64>>::solve_in_place(&f, &mut rhs).expect("solve");
    let mut a_rhs = vec![c(0.1, 0.1); n];
    let mut b_rhs = vec![c(0.2, -0.2); n];
    let mut refs: Vec<&mut [Complex64]> = vec![a_rhs.as_mut_slice(), b_rhs.as_mut_slice()];
    <ComplexSymLdlFactor as NumericFactor<Complex64>>::solve_multi(&f, &mut refs)
        .expect("solve_multi");
}

// ---------- fail-closed regressions ----------------------------------------

fn dense_2x2() -> (Vec<usize>, Vec<usize>) {
    (vec![0, 2, 4], vec![0, 1, 0, 1])
}

#[test]
fn tiny_first_pivot_is_rejected_against_its_column() {
    // Eliminating with d = 2^-60 loses the second row entirely: the factor
    // stayed finite but returned x = [0, 1] instead of [1, 1 - 2^-60].
    let (col_ptr, row_idx) = dense_2x2();
    let vals = vec![
        c(2f64.powi(-60), 0.0),
        c(1.0, 0.0),
        c(1.0, 0.0),
        c(0.0, 0.0),
    ];
    let plan = ComplexSymPlan::build_interior(2, &col_ptr, &row_idx).expect("plan");
    let mut ws = ComplexLdlWorkspace::new(&plan);
    assert!(matches!(
        plan.factor_into(&vals, &mut ws),
        Err(FactorError::SingularPivot { col: 0, .. })
    ));
    assert!(!ws.is_factored());

    // The same rejection must hold when only the upper triangle is stored.
    let plan = ComplexSymPlan::build_interior(2, &[0, 1, 3], &[0, 0, 1]).expect("plan");
    let mut ws = ComplexLdlWorkspace::new(&plan);
    assert!(matches!(
        plan.factor_into(&[vals[0], vals[2], vals[3]], &mut ws),
        Err(FactorError::SingularPivot { col: 0, .. })
    ));
}

#[test]
fn badly_scaled_but_decoupled_pivots_stay_accepted() {
    // The reference is local to the column. A small conductance that is
    // large within its own column is a sound pivot.
    let plan = ComplexSymPlan::build_interior(2, &[0, 1, 2], &[0, 1]).expect("plan");
    let mut ws = ComplexLdlWorkspace::new(&plan);
    plan.factor_into(&[c(1e-20, 0.0), c(1.0, 0.0)], &mut ws)
        .expect("factor");
    let mut x = [c(1e-20, 0.0), c(2.0, 0.0)];
    plan.apply_into(&ws, &mut x).expect("solve");
    assert!((x[0].re - 1.0).abs() < 1e-15 && x[1] == c(2.0, 0.0));
}

#[test]
fn malformed_column_pointers_are_rejected() {
    // Each input satisfies the length and total-count checks alone.
    for (n, col_ptr, row_idx) in [
        (3, vec![0, 3, 1, 3], vec![0, 1, 2]), // decreasing
        (2, vec![0, 9, 2], vec![0, 1]),       // past the end, then back
        (2, vec![1, 1, 2], vec![0, 1]),       // orphaned leading entry
    ] {
        assert!(
            matches!(
                ComplexSymPlan::build_interior(n, &col_ptr, &row_idx),
                Err(FactorError::SymbolicMismatch)
            ),
            "accepted {col_ptr:?}"
        );
    }
}

#[test]
fn failed_refactor_invalidates_the_previous_factors() {
    let (col_ptr, row_idx) = dense_2x2();
    let good = vec![c(2.0, 0.0), c(1.0, 0.0), c(1.0, 0.0), c(2.0, 0.0)];
    let plan = ComplexSymPlan::build_interior(2, &col_ptr, &row_idx).expect("plan");
    let other = ComplexSymPlan::build_interior(1, &[0, 1], &[0]).expect("plan");
    let mut singular = good.clone();
    singular[0] = c(0.0, 0.0);

    let mut ws = ComplexLdlWorkspace::new(&plan);
    // Wrong value count, wrong plan, and a numeric failure in turn.
    let failures: [(&Arc<ComplexSymPlan>, &[Complex64]); 3] = [
        (&plan, &good[..3]),
        (&other, &good[..1]),
        (&plan, &singular),
    ];
    for (bad_plan, values) in failures {
        plan.factor_into(&good, &mut ws).expect("factor");
        assert!(ws.is_factored());
        assert!(bad_plan.factor_into(values, &mut ws).is_err());
        assert!(!ws.is_factored());
        let mut rhs = [c(1.0, 0.0), c(1.0, 0.0)];
        assert!(plan.apply_into(&ws, &mut rhs).is_err());
    }
}

#[test]
fn overflowing_reciprocal_is_rejected() {
    // The pivot is finite and nonzero, but 1 / 1e-320 is not representable.
    let plan = ComplexSymPlan::build_interior(1, &[0, 1], &[0]).expect("plan");
    let mut ws = ComplexLdlWorkspace::new(&plan);
    assert!(matches!(
        plan.factor_into(&[c(1e-320, 0.0)], &mut ws),
        Err(FactorError::NonFinite { col: 0 })
    ));
    assert!(!ws.is_factored());
}
