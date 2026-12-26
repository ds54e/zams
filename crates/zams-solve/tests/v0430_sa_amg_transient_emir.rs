//! Backward Euler on unreduced multilayer grids. The unknown is V - VDD,
//! so bump resistors terminate at zero and switching loads are negative.
use std::time::Instant;
use zams_solve::emir::amg::{wire_currents, AmgError, Options, SaAmg, Solution};
use zams_solve::linear::Matrix;
use zams_solve::sparse_lu::{CscPattern, HelixLu};
use zams_solve::ticer::{Branch, Edge};
use zams_solve::{CircuitBuilder, Source, GROUND};

const STEPS: [f64; 5] = [1e-9, 1e-11, 1e-12, 1e-10, 1e-9];

struct Grid {
    n: usize,
    edges: Vec<Edge>,
}

impl Grid {
    fn new(side: usize, layers: usize) -> Self {
        let plane = side * side;
        let n = plane * layers;
        let mut edges = Vec::new();
        let mut add = |u, v, g, c| edges.push((u as u32, v as u32, Branch { g, c }));
        for i in 0..n {
            let (x, y, z) = (i % side, i / side % side, i / plane);
            let (gx, gy) = if z % 2 == 0 { (10., 5.) } else { (5., 10.) };
            if x > 0 {
                add(i, i - 1, gx, 25e-15);
            }
            if y > 0 {
                add(i, i - side, gy, 20e-15);
            }
            if z > 0 {
                let via_r = 0.18 + 0.01 * ((7 * x + 3 * y + z) % 17) as f64;
                add(i, i - plane, via_r.recip(), 10e-15);
            }
            if z + 1 == layers && x % 8 == 3 && y % 8 == 3 {
                add(i, n, 25., 0.);
            }
            // Distributed decoupling to the AC reference, in parallel at pads.
            add(i, n, 0., (0.8 + 0.04 * (i % 11) as f64) * 1e-12);
        }
        Self { n, edges }
    }

    fn load(&self, k: usize) -> Vec<f64> {
        (0..self.n)
            .map(|i| {
                let leakage = 2. + ((29 * i + i / 13) % 17) as f64;
                let pulse = if (i / 9 + k) % 5 < 2 { 90. } else { 0. };
                -(leakage + pulse) * 1e-6
            })
            .collect()
    }
}

fn history(v: &[f64], alpha: f64) -> Vec<f64> {
    v.iter().map(|&x| -alpha * x).collect()
}

fn run(grid: &Grid, workers: usize, options: Options) -> Vec<Solution> {
    let mut solver = SaAmg::build(grid.n, &grid.edges, STEPS[0].recip(), workers).unwrap();
    let shapes: Vec<_> = solver
        .operators()
        .enumerate()
        .map(|(i, a)| {
            (
                a.dim(),
                a.nnz(),
                solver.prolongator(i).map_or(0, Matrix::nnz),
            )
        })
        .collect();
    eprintln!("{}T (rows, nnz(A), nnz(P)) {shapes:?}", workers);
    assert!(shapes.last().unwrap().0 <= 256);
    assert!(shapes.iter().any(|&(n, _, p)| p > n));
    let mut last = vec![0.; grid.n];
    let mut result = Vec::new();
    for (k, h) in STEPS.into_iter().enumerate() {
        let alpha = h.recip();
        solver.update_alpha(alpha).unwrap();
        let x = solver
            .solve(&grid.load(k), &history(&last, alpha), options)
            .unwrap();
        eprintln!(
            "n={} h={h:e} cycles={} residual={:e} kcl={:e}",
            grid.n, x.iterations, x.relative_residual, x.relative_kcl
        );
        assert!(x.relative_residual <= options.tol_r && x.relative_kcl <= options.tol_i);
        last.copy_from_slice(&x.voltage);
        result.push(x);
    }
    result
}

#[test]
fn bounded_cycles_through_fifty_thousand_nodes() {
    let mut peaks = Vec::new();
    for side in [16, 32, 64, 112] {
        let grid = Grid::new(side, 4);
        let trajectory = run(&grid, 1, Options::default());
        peaks.push(trajectory.iter().map(|x| x.iterations).max().unwrap());
    }
    assert!(peaks.iter().all(|&count| count < 25), "{peaks:?}");
    assert!(peaks[3] <= peaks[0] + 5, "{peaks:?}");
}

#[test]
fn worker_independent_voltages_and_original_currents() {
    let grid = Grid::new(50, 4);
    let reference = run(&grid, 1, Options::default());
    for workers in [4, 8] {
        for (x, y) in run(&grid, workers, Options::default())
            .iter()
            .zip(&reference)
        {
            assert_eq!(x.iterations, y.iterations);
            assert_eq!(x.relative_residual.to_bits(), y.relative_residual.to_bits());
            assert_eq!(x.relative_kcl.to_bits(), y.relative_kcl.to_bits());
            for (a, b) in [(&x.voltage, &y.voltage), (&x.currents, &y.currents)] {
                assert_eq!(a.len(), b.len());
                for (u, v) in a.iter().zip(b) {
                    assert_eq!(u.to_bits(), v.to_bits());
                }
            }
        }
    }
}

// Independent nodal stamps. Keep the symbolic factorization and refresh all
// numeric values at a timestep change, just as for the AMG trajectory.
struct Direct {
    pattern: CscPattern,
    terms: Vec<Branch>,
    values: Vec<f64>,
    work: Vec<f64>,
    lu: Option<HelixLu>,
}

impl Direct {
    fn new(grid: &Grid) -> Self {
        let n = grid.n;
        let mut g = Matrix::new(n);
        let mut c = Matrix::new(n);
        for &(u, v, b) in &grid.edges {
            for (i, j) in [(u as usize, v as usize), (v as usize, u as usize)] {
                if i < n {
                    g.add(i, i, b.g);
                    c.add(i, i, b.c);
                    if j < n {
                        g.add(i, j, -b.g);
                        c.add(i, j, -b.c);
                    }
                }
            }
        }
        // In these grids every coupling capacitor has a parallel wire.
        let pattern = CscPattern::from_matrix(&g).unwrap().pattern;
        let mut terms = Vec::new();
        for j in 0..n {
            for &i in &pattern.row_idx[pattern.col_ptr[j]..pattern.col_ptr[j + 1]] {
                terms.push(Branch {
                    g: g.get(i, j),
                    c: c.get(i, j),
                });
            }
        }
        Self {
            pattern,
            values: vec![0.; terms.len()],
            terms,
            work: vec![0.; n],
            lu: None,
        }
    }

    fn solve(&mut self, alpha: f64, mut b: Vec<f64>, last: &[f64]) -> Vec<f64> {
        for j in 0..self.pattern.n {
            for k in self.pattern.col_ptr[j]..self.pattern.col_ptr[j + 1] {
                let t = self.terms[k];
                self.values[k] = t.g + alpha * t.c;
                b[self.pattern.row_idx[k]] += alpha * t.c * last[j];
            }
        }
        if let Some(lu) = &mut self.lu {
            lu.refactor(&self.values).unwrap();
        } else {
            let mut lu = HelixLu::analyze(&self.pattern, &self.values, 1).unwrap();
            lu.factor(&self.values).unwrap();
            self.lu = Some(lu);
        }
        self.lu.as_ref().unwrap().solve(&mut b, &mut self.work);
        b
    }
}

// Use differences of present and previous branch drops, independently of
// the solver's nodal derivatives. Include every via, decap and pad current.
fn direct_currents(grid: &Grid, x: &[f64], last: &[f64], alpha: f64) -> Vec<f64> {
    grid.edges
        .iter()
        .map(|&(u, v, t)| {
            let drop = |a: &[f64]| {
                a[u as usize]
                    - if v as usize == grid.n {
                        0.
                    } else {
                        a[v as usize]
                    }
            };
            t.g * drop(x) + alpha * t.c * (drop(x) - drop(last))
        })
        .collect()
}

fn max_diff(a: &[f64], b: &[f64]) -> f64 {
    assert_eq!(a.len(), b.len());
    a.iter()
        .zip(b)
        .map(|(x, y)| {
            assert!(x.is_finite() && y.is_finite());
            (x - y).abs()
        })
        .fold(0., f64::max)
}

#[test]
fn original_mesh_matches_helix_lu_for_4096_nodes() {
    let grid = Grid::new(32, 4);
    let mut lu = Direct::new(&grid);
    let trajectory = run(&grid, 1, Options::default());
    let mut last = vec![0.; grid.n];
    let mut voltage = 0_f64;
    let mut current = 0_f64;
    for (k, (step, h)) in trajectory.iter().zip(STEPS).enumerate() {
        let alpha = h.recip();
        let direct = lu.solve(alpha, grid.load(k), &last);
        voltage = voltage.max(max_diff(&step.voltage, &direct));
        let currents = direct_currents(&grid, &direct, &last, alpha);
        assert_eq!(step.currents.len(), currents.len());
        for (&actual, expected) in step.currents.iter().zip(currents) {
            assert!(actual.is_finite() && expected.is_finite());
            if expected == 0. {
                assert_eq!(actual, 0.);
            } else {
                current = current.max(((actual - expected) / expected).abs());
            }
        }
        last = direct;
    }
    eprintln!("4096-node transient max voltage={voltage:e} V, max relative current={current:e}");
    assert!(voltage < 1e-6 && current < 1e-4);
}

fn check_galerkin(solver: &SaAmg<'_>) {
    let a: Vec<_> = solver.operators().collect();
    for (level, pair) in a.windows(2).enumerate() {
        let p = solver.prolongator(level).unwrap();
        let fine = pair[0];
        let coarse = pair[1];
        assert_eq!(p.dim(), fine.dim());
        assert!(coarse.dim() < fine.dim());
        let y: Vec<_> = (0..coarse.dim())
            .map(|i| (i * 37 % 47) as f64 / 47.)
            .collect();
        let apy = fine.product(&p.product(&y));
        let mut reference = vec![0.; coarse.dim()];
        for (i, &v) in apy.iter().enumerate() {
            for &(j, w) in p.row(i) {
                reference[j] += w * v;
            }
        }
        let error = max_diff(&reference, &coarse.product(&y));
        assert!(error < 1e-12, "level {level} Galerkin error {error:e}");
        for i in 0..coarse.dim() {
            assert!(coarse.row(i).windows(2).all(|p| p[0].0 < p[1].0));
            for &(j, v) in coarse.row(i) {
                assert_eq!(v.to_bits(), coarse.get(j, i).to_bits());
            }
        }
    }
}

fn check_reuse(mut grid: Grid) {
    // This slot is zero at setup and active for all subsequent steps.
    grid.edges.push((0, 7, Branch { g: 0., c: 1e-13 }));
    let mut solver = SaAmg::build(grid.n, &grid.edges, 0., 1).unwrap();
    let transfers: Vec<_> = (0..)
        .map_while(|i| solver.prolongator(i).cloned())
        .collect();
    assert!(transfers[0].nnz() > grid.n);
    check_galerkin(&solver);
    let mut last = vec![0.; grid.n];
    for (k, h) in STEPS.into_iter().enumerate() {
        let alpha = h.recip();
        solver.update_alpha(alpha).unwrap();
        check_galerkin(&solver);
        for (level, original) in transfers.iter().enumerate() {
            let p = solver.prolongator(level).unwrap();
            assert_eq!(p.dim(), original.dim());
            for i in 0..original.dim() {
                assert_eq!(p.row(i), original.row(i));
            }
        }
        let mut fresh = SaAmg::build(grid.n, &grid.edges, alpha, 1).unwrap();
        let a = solver.operators().next().unwrap();
        let expected = fresh.operators().next().unwrap();
        for i in 0..grid.n {
            assert_eq!(a.row(i), expected.row(i));
        }
        let load = grid.load(k);
        let hist = history(&last, alpha);
        let x = solver.solve(&load, &hist, Options::default()).unwrap();
        let y = fresh.solve(&load, &hist, Options::default()).unwrap();
        let error = max_diff(&x.voltage, &y.voltage);
        eprintln!(
            "h={h:e}, reused={} fresh={} delta={error:e} V",
            x.iterations, y.iterations
        );
        assert!(error < 1e-12);
        assert!(x.iterations < 20 && y.iterations < 20);
        last = x.voltage;
    }
}

#[test]
fn fixed_transfers_and_affine_refresh_match_fresh_over_three_decades() {
    check_reuse(Grid::new(64, 1));
    check_reuse(Grid::new(32, 4));
}

#[test]
fn jacobi_smoothed_constants_contract_energy() {
    let grid = Grid::new(16, 4);
    let solver = SaAmg::build(grid.n, &grid.edges, 0., 1).unwrap();
    let mut operators = solver.operators();
    let fine = operators.next().unwrap();
    let coarse = operators.next().unwrap();
    for i in 0..coarse.dim() {
        assert!(coarse.row(i).iter().all(|&(j, v)| j == i || v <= 0.));
    }
    let p = solver.prolongator(0).unwrap();
    let y: Vec<_> = (0..coarse.dim()).map(|i| (i % 7) as f64).collect();
    // At omega = 1/3 the seed has weight >= 2/3 and so is unambiguous.
    let p0y: Vec<_> = (0..grid.n)
        .map(|i| {
            let seed = p.row(i).iter().find(|e| e.1 > 0.5).unwrap();
            y[seed.0]
        })
        .collect();
    let ap0y = fine.product(&p0y);
    let py = p.product(&y);
    for i in 0..grid.n {
        let expected = p0y[i] - ap0y[i] / (3. * fine.get(i, i));
        assert!((py[i] - expected).abs() < 1e-14);
    }
    let energy = |x: &[f64]| {
        x.iter()
            .zip(fine.product(x))
            .map(|(v, w)| v * w)
            .sum::<f64>()
    };
    assert!(energy(&py) < energy(&p0y));
}

#[test]
fn invalid_islands_timestep_and_iteration_limit_fail_closed() {
    use AmgError::*;
    let r = Branch { g: 2., c: 0. };
    let island = [(0, 1, r), (1, 4, r), (2, 3, r)];
    assert!(matches!(SaAmg::build(4, &island, 0., 1), Err(Disconnected)));
    assert!(matches!(
        SaAmg::build(2, &island[..1], 0., 1),
        Err(NotPositiveDefinite)
    ));
    for bad in [-1., f64::NAN, f64::INFINITY] {
        let invalid = [(0, 1, Branch { g: bad, c: 0. })];
        assert!(matches!(
            SaAmg::build(1, &invalid, 0., 1),
            Err(InvalidInput)
        ));
    }
    let edges = [(0, 2, r), (1, 2, Branch { g: 0., c: 2. })];
    let mut s = SaAmg::build(2, &edges, 1., 1).unwrap();
    let solve = |s: &mut SaAmg<'_>| s.solve(&[1., 2.], &[0.; 2], Options::default());
    assert_eq!(s.update_alpha(0.), Err(NotPositiveDefinite));
    assert!(solve(&mut s).is_err());
    assert_eq!(s.update_alpha(f64::MAX), Err(NonFinite));
    assert!(solve(&mut s).is_err());
    for bad in [-1., f64::NAN, f64::INFINITY] {
        assert_eq!(s.update_alpha(bad), Err(InvalidInput));
        assert!(solve(&mut s).is_err());
    }
    s.update_alpha(1.).unwrap();
    assert_eq!(solve(&mut s).unwrap().iterations, 1);
    let grid = Grid::new(24, 2);
    let mut s = SaAmg::build(grid.n, &grid.edges, 1e9, 4).unwrap();
    let zero = vec![0.; grid.n];
    assert_eq!(
        s.solve(&zero, &zero, Options::default())
            .unwrap()
            .iterations,
        0
    );
    let mut load = grid.load(0);
    let limited = Options {
        max_iters: 1,
        ..Options::default()
    };
    assert!(matches!(
        s.solve(&load, &zero, limited),
        Err(IterationLimit)
    ));
    load[0] = f64::NAN;
    assert!(matches!(s.solve(&load, &zero, limited), Err(NonFinite)));
}

#[test]
fn original_parallel_wires_have_separate_signed_dynamic_currents() {
    let edges = [
        (0, 1, Branch { g: 1., c: 0.25 }),
        (1, 0, Branch { g: 2., c: 1. }),
        (1, 2, Branch { g: 3., c: 0. }),
    ];
    let i = wire_currents(&edges, &[5., 3.], &[1., 5.]).unwrap();
    assert_eq!(i, [1., 0., 9.]);
    let mut solver = SaAmg::build(2, &edges, 2., 1).unwrap();
    let step = solver
        .solve(&[1., 8.], &[-9., -1.], Options::default())
        .unwrap();
    assert!(max_diff(&step.currents, &i) < 1e-13);
    assert!(max_diff(&step.voltage, &[5., 3.]) < 1e-13);
}

#[test]
fn current_gate_can_reject_a_residual_qualified_iterate() {
    let grid = Grid::new(32, 2);
    let mut solver = SaAmg::build(grid.n, &grid.edges, 1e9, 1).unwrap();
    let load = grid.load(1);
    let history = vec![0.; grid.n];
    let mut options = Options {
        tol_r: 1e-3,
        tol_i: 0.9,
        ..Options::default()
    };
    let loose = solver.solve(&load, &history, options).unwrap();
    options.tol_i = Options::default().tol_i;
    assert!(loose.relative_residual <= options.tol_r && loose.relative_kcl > options.tol_i);
    options.max_iters = loose.iterations;
    assert!(matches!(
        solver.solve(&load, &history, options),
        Err(AmgError::IterationLimit)
    ));
    options.max_iters = 64;
    let accepted = solver.solve(&load, &history, options).unwrap();
    assert!(accepted.iterations > loose.iterations);
    assert!(accepted.relative_kcl <= options.tol_i);
}

#[test]
fn dense_hub_falls_back_to_constant_interpolation_without_dropping_edges() {
    let n = 513;
    let edges: Vec<_> = (1..=n)
        .map(|j| (0, j as u32, Branch { g: 1., c: 0. }))
        .collect();
    let solver = SaAmg::build(n, &edges, 0., 1).unwrap();
    let p = solver.prolongator(0).unwrap();
    assert_eq!(p.nnz(), n);
    for i in 0..n {
        assert_eq!(p.row(i)[0].1, 1.);
    }
    check_galerkin(&solver);
}

#[test]
fn circuit_sources_and_wire_traces_use_the_original_nodes() {
    let mut b = CircuitBuilder::new();
    let pad = b.node("pad");
    let tap = b.node("tap");
    let wires = [(pad, GROUND, 0.25), (tap, pad, 1.), (tap, pad, 0.5)];
    for &(p, n, r) in &wires {
        b.resistor(p, n, r);
    }
    b.capacitor(tap, GROUND, 2e-12);
    b.current(tap, GROUND, Source::Pwl(vec![(0., 0.), (2e-12, 0.002)]));
    let c = b.build().unwrap();
    let mut solver = c.emir_amg(1e12, 1).unwrap();
    let injection = c.emir_injection(1e-12).unwrap();
    assert_eq!(injection[tap.0], -0.001);
    let step = solver
        .solve(&injection, &[0.; 2], Options::default())
        .unwrap();
    assert_eq!(step.currents.len(), wires.len() + 1);
    for (i, trace) in c.wire_traces(&wires).iter().enumerate() {
        let (current, _) = trace.dc(&step.voltage, GROUND);
        assert_eq!(step.currents[i], current);
    }
    assert!((step.currents[0] + step.currents[3] + 0.001).abs() < 1e-16);

    let mut mna = CircuitBuilder::new();
    let rail = mna.node("vdd");
    mna.voltage(rail, GROUND, Source::Dc(1.));
    let c = mna.build().unwrap();
    assert!(matches!(c.emir_amg(0., 1), Err(AmgError::InvalidInput)));
    assert_eq!(c.emir_injection(0.), Err(AmgError::InvalidInput));
}

// Run each ignored measurement in its own process for peak RSS. No machine-
// specific time, memory, or speedup thresholds belong in portable tests.
fn benchmark(side: usize, direct: bool) {
    let grid = Grid::new(side, 4);
    let mut last = vec![0.; grid.n];
    let start = Instant::now();
    if direct {
        let mut lu = Direct::new(&grid);
        for (k, h) in STEPS.into_iter().enumerate() {
            let alpha = h.recip();
            let x = lu.solve(alpha, grid.load(k), &last);
            let currents = direct_currents(&grid, &x, &last, alpha);
            assert!(currents.iter().all(|i| i.is_finite()));
            last = x;
        }
    } else {
        let mut solver = SaAmg::build(grid.n, &grid.edges, STEPS[0].recip(), 1).unwrap();
        for (k, h) in STEPS.into_iter().enumerate() {
            let alpha = h.recip();
            solver.update_alpha(alpha).unwrap();
            let x = solver
                .solve(&grid.load(k), &history(&last, alpha), Options::default())
                .unwrap();
            assert!(x.iterations < 25);
            last = x.voltage;
        }
    }
    let elapsed = start.elapsed();
    let method = if direct { "HelixLu" } else { "SA-AMG" };
    eprintln!(
        "{method} 1T n={} steps={} elapsed={elapsed:?} final corner={:e} V",
        grid.n,
        STEPS.len(),
        last[0]
    );
    #[cfg(target_os = "linux")]
    if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
        if let Some(peak) = status.lines().find(|s| s.starts_with("VmHWM:")) {
            eprintln!("{peak}");
        }
    }
}

#[test]
#[ignore = "isolated transient timing and peak memory"]
fn amg_16k() {
    benchmark(64, false);
}
#[test]
#[ignore = "isolated transient timing and peak memory"]
fn lu_16k() {
    benchmark(64, true);
}
#[test]
#[ignore = "isolated transient timing and peak memory"]
fn amg_50k() {
    benchmark(112, false);
}
#[test]
#[ignore = "isolated transient timing and peak memory"]
fn lu_50k() {
    benchmark(112, true);
}
