//! Schur reduction of the signed harmonic ladder to time-varying columns.
//! D is the existing DC-mean block LU, P selects active inputs, K contains
//! the off-diagonal Fourier stamps. Solve (D + K P)x = r via
//! (I + P D^-1 K)y = P D^-1 r, then x = D^-1(r - K y).
use super::*;

struct Stamp {
    row: usize,
    col: usize,
    offset: isize,
    g: Z,
    c: Z,
}

pub(super) struct Coupled {
    active: Vec<usize>,
    stamps: Vec<Stamp>,
    omega: f64,
    lu: Vec<Vec<Z>>,
    y: Vec<Z>,
}

impl Coupled {
    pub(super) fn new(
        blocks: &Blocks,
        samples: &[Jacobian],
        omega: f64,
        band: usize,
    ) -> Result<Self> {
        let n = blocks.pattern.n;
        let mut stamps = Vec::new();
        let mut active = Vec::new();
        let mut cols = Vec::new();
        let mut g = vec![Z::default(); samples.len()];
        let mut c = g.clone();
        let rows = if band == 0 { 0 } else { n };
        for row in 0..rows {
            let (g0, c0) = &samples[0];
            if samples
                .iter()
                .all(|(f, q)| f.row(row) == g0.row(row) && q.row(row) == c0.row(row))
            {
                continue;
            }
            // The sparse stamp pattern can change between phases.
            cols.clear();
            for (f, q) in samples {
                cols.extend(f.row(row).iter().chain(q.row(row)).map(|e| e.0));
            }
            cols.sort_unstable();
            cols.dedup();
            for &col in &cols {
                for (i, (f, q)) in samples.iter().enumerate() {
                    g[i] = Z::new(f.get(row, col), 0.);
                    c[i] = Z::new(q.get(row, col), 0.);
                }
                fft(&mut g, false);
                fft(&mut c, false);
                for d in 1..=band {
                    if g[d] == Z::default() && c[d] == Z::default() {
                        continue;
                    }
                    active.push(col);
                    for offset in [d as isize, -(d as isize)] {
                        let j = offset.rem_euclid(samples.len() as isize) as usize;
                        stamps.push(Stamp {
                            row,
                            col,
                            offset,
                            g: g[j],
                            c: c[j],
                        });
                    }
                }
            }
        }
        active.sort_unstable();
        active.dedup();
        for s in &mut stamps {
            s.col = active.binary_search(&s.col).unwrap();
        }
        let a = active.len();
        let k = blocks.factors.len() - 1;
        let size = (2 * k + 1) * a;
        let w = ((band + 1) * a).saturating_sub(1);
        // Bound storage for a dense active set independently of MNA size.
        if size.saturating_mul(2 * w + 1) > 4 * 1024 * 1024 {
            return Err(error("HB active harmonic band exceeds 64 MiB"));
        }
        let mut lu = vec![vec![Z::default(); 2 * w + 1]; size];
        let mut row = vec![Z::default(); n];
        let mut work = row.clone();
        for (h, block) in blocks.factors.iter().enumerate() {
            for (i, &node) in active.iter().enumerate() {
                let r = (k + h) * a + i;
                row.fill(Z::default());
                row[node].re = 1.;
                block.lu.solve_transpose(&mut row, &mut work);
                for s in &stamps {
                    let l = (k + h) as isize - s.offset;
                    if (0..=(2 * k) as isize).contains(&l) {
                        let j = l as usize * a + s.col;
                        let v = row[s.row] * (s.g + Z::new(0., h as f64 * omega) * s.c);
                        lu[r][w + j - r] += v;
                        if h != 0 {
                            let mirror = (k - h) * a + i;
                            let col = (2 * k - l as usize) * a + s.col;
                            lu[mirror][w + col - mirror] += v.conj();
                        }
                    }
                }
            }
        }
        // Fixed-order band elimination. A small pivot receives a local
        // diagonal shift only in the inverse, never in the true product.
        for j in 0..size {
            let (top, rest) = lu.split_at_mut(j + 1);
            let pivot = &mut top[j];
            pivot[w].re += 1.;
            let floor = f64::EPSILON.sqrt() * pivot[w..].iter().map(|z| z.abs()).fold(1., f64::max);
            if pivot[w].abs() < floor {
                pivot[w].re += floor.copysign(pivot[w].re);
            }
            if !pivot[w].is_finite() || !floor.is_finite() {
                return Err(error("nonfinite harmonic Schur pivot"));
            }
            pivot[w] = Z::new(1., 0.) / pivot[w];
            for (i, row) in rest.iter_mut().take(w).enumerate() {
                let p = w - 1 - i;
                let t = row[p] * pivot[w];
                row[p] = t;
                for l in 1..=w {
                    row[p + l] -= t * pivot[w + l];
                }
            }
        }
        Ok(Self {
            active,
            stamps,
            omega,
            lu,
            y: vec![Z::default(); size],
        })
    }

    pub(super) fn apply(
        &mut self,
        blocks: &Blocks,
        rhs: &[f64],
        x: &mut Spectrum,
        work: &mut Vec<Z>,
    ) {
        unpack_into(rhs, blocks.pattern.n, x);
        blocks.solve_into(x, work);
        let k = x.len() - 1;
        let a = self.active.len();
        if a == 0 {
            return;
        }
        let y = &mut self.y;
        for (h, band) in x.iter().enumerate() {
            for (i, &node) in self.active.iter().enumerate() {
                y[(k - h) * a + i] = band[node].conj();
                y[(k + h) * a + i] = band[node];
            }
        }
        let w = self.lu[0].len() / 2;
        for (j, row) in self.lu.iter().enumerate() {
            let mut r = y[j];
            for i in 1..=w.min(j) {
                r -= row[w - i] * y[j - i];
            }
            y[j] = r;
        }
        for (j, row) in self.lu.iter().enumerate().rev() {
            let mut r = y[j];
            for i in 1..=w.min(y.len() - j - 1) {
                r -= row[w + i] * y[j + i];
            }
            y[j] = r * row[w];
        }
        unpack_into(rhs, blocks.pattern.n, x);
        for (h, band) in x.iter_mut().enumerate() {
            for s in &self.stamps {
                let l = (k + h) as isize - s.offset;
                if (0..=(2 * k) as isize).contains(&l) {
                    band[s.row] -=
                        (s.g + Z::new(0., h as f64 * self.omega) * s.c) * y[l as usize * a + s.col];
                }
            }
        }
        blocks.solve_into(x, work);
        for z in &mut x[0] {
            z.im = 0.;
        }
    }
}

/// Driven Newton linear solver. Standard uses the unchanged default path.
/// For GCRO-DR set bandwidth to 0 (diagonal), 1 or 2, and recycle to
/// zero to measure restarted GMRES with the same right preconditioner.
#[derive(Clone, Copy, Debug)]
pub enum HbKrylov {
    Standard,
    GcroDr {
        bandwidth: usize,
        restart: usize,
        recycle: usize,
    },
}

impl Circuit {
    /// Solve and verify the orbit, reporting Krylov work per attempted
    /// correction in continuation order. Linear direct solves have no entries.
    pub fn harmonic_balance_krylov(
        &self,
        f0: f64,
        k: usize,
        method: HbKrylov,
    ) -> Result<(HarmonicBalance, Vec<KrylovWork>)> {
        if let HbKrylov::GcroDr {
            bandwidth,
            restart,
            recycle,
        } = method
        {
            if bandwidth > 2 || recycle >= restart || restart > NEWTON_RESTART {
                return Err(error("invalid HB Krylov bandwidth or restart dimensions"));
            }
        }
        let (driven, seed) =
            self.driven_hb_with_oversampling(f0, k, 1, self.hb_transient_control)?;
        let (x, _, history) = driven.stationary(seed, Some(method))?;
        Ok((driven.checked_orbit(self, f0, x)?, history))
    }
}

#[test]
fn signed_bands_invert_sampled_flow_and_charge() -> Result<()> {
    // Two active columns coupled through a linear third unknown. Changing
    // sparsity, sine quadratures and DC exercise both ends of each band.
    let (k, omega) = (15, 2.);
    let rhs: Vec<_> = (0..3 * (2 * k + 1)).map(|j| (j as f64).cos()).collect();
    let mut bits = Vec::new();
    for band in [1, 2] {
        let samples: Vec<_> = (0..64)
            .map(|p| {
                let t = TAU * p as f64 / 64.;
                let u = (t * band as f64).sin();
                let mut g = Matrix::new(3);
                let mut c = Matrix::new(3);
                for i in 0..3 {
                    g.add(i, i, 2.);
                }
                g.add(0, 0, t.sin());
                g.add(0, 1, 0.2 * u);
                g.add(1, 2, -0.5);
                g.add(2, 0, -0.5);
                c.add(1, 0, 0.01 * u);
                c.add(1, 1, 0.1 + 0.02 * (band as f64 * t).cos());
                (g, c)
            })
            .collect();
        bits.clear();
        for workers in [1, 4, 8] {
            let mut blocks = Blocks::new(&samples[1].0, k + 1)?;
            blocks.factor(workers, &samples, &vec![vec![]; k + 1], |h| {
                h as f64 * omega
            })?;
            let mut p = Coupled::new(&blocks, &samples, omega, band)?;
            assert_eq!(p.active, [0, 1]);
            let mut x = Vec::new();
            p.apply(&blocks, &rhs, &mut x, &mut Vec::new());
            let ax = pack(&tangent_product(&synthesize(&x, 64), &samples, k, omega));
            for (a, b) in ax.iter().zip(&rhs) {
                assert!((a - b).abs() < 2e-13);
            }
            let words: Vec<_> = pack(&x).into_iter().map(f64::to_bits).collect();
            if workers == 1 {
                bits = words;
            } else {
                assert_eq!(bits, words);
            }
        }
    }
    Ok(())
}
