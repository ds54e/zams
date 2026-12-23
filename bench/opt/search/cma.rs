//! Full covariance CMA-ES using Cholesky sampling and cumulative step adaptation.
use super::*;

struct Random(u64);
impl Random {
    fn uniform(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        ((self.0 >> 11) as f64 + 0.5) / 9007199254740992.
    }
    fn normal(&mut self) -> f64 {
        (-2. * self.uniform().ln()).sqrt() * (std::f64::consts::TAU * self.uniform()).cos()
    }
}
fn cholesky(c: &[VecF]) -> Vec<VecF> {
    let mut l = vec![vec![0.; c.len()]; c.len()];
    for i in 0..c.len() {
        for j in 0..=i {
            let d = c[i][j] - dot(&l[i][..j], &l[j][..j]);
            l[i][j] = if i == j {
                d.max(1e-16).sqrt()
            } else {
                d / l[j][j]
            };
        }
    }
    l
}
impl Evaluation<'_> {
    pub(super) fn cma(&mut self, mut best: Point, seed: u64) -> Point {
        let n = self.case.n();
        let dim = n as f64;
        let size = 4 + (3. * dim.ln()) as usize;
        let mu = size / 2;
        let mut weights: Vec<_> = (1..=mu)
            .map(|k| ((mu as f64 + 0.5) / k as f64).ln())
            .collect();
        let sum: f64 = weights.iter().sum();
        for w in &mut weights {
            *w /= sum
        }
        let eff = 1. / dot(&weights, &weights);
        let cc = (4. + eff / dim) / (dim + 4. + 2. * eff / dim);
        let cs = (eff + 2.) / (dim + eff + 5.);
        let c1 = 2. / ((dim + 1.3).powi(2) + eff);
        let cmu = (1. - c1).min(2. * (eff - 2. + 1. / eff) / ((dim + 2.).powi(2) + eff));
        let damping = 1. + cs + 2. * (((eff - 1.) / (dim + 1.)).sqrt() - 1.).max(0.);
        let chi = dim.sqrt() * (1. - 1. / (4. * dim) + 1. / (21. * dim * dim));
        let mut pc = vec![0.; n];
        let mut ps = pc.clone();
        let mut cov = vec![vec![0.; n]; n];
        for (i, row) in cov.iter_mut().enumerate() {
            row[i] = 1.
        }
        let mut mean = best.x.clone();
        let mut sigma = 0.2;
        let mut rng = Random(seed);
        for generation in 1..=200 {
            if best.closed() || !self.budget() {
                break;
            }
            let l = cholesky(&cov);
            let mut pop = vec![];
            for _ in 0..size {
                if !self.budget() {
                    break;
                }
                let z: Vec<_> = (0..n).map(|_| rng.normal()).collect();
                let mut x = mean.clone();
                for (v, row) in x.iter_mut().zip(&l) {
                    *v = (*v + sigma * dot(row, &z)).clamp(0., 1.);
                }
                let clipped = self.clip(&best, &x);
                for target in clipped.iter().chain(std::iter::once(&x)) {
                    if !self.budget() {
                        break;
                    }
                    let Some(p) = self.forward(target, Phase::Trial) else {
                        continue;
                    };
                    if p.closed() {
                        return p;
                    }
                    if p.loss() < best.loss() {
                        best = p.clone()
                    }
                    pop.push(p);
                }
            }
            if pop.len() < mu {
                break;
            }
            pop.sort_by(|a, b| a.loss().total_cmp(&b.loss()));
            let mut y = vec![0.; n];
            let mut steps = Vec::new();
            for (p, w) in pop.iter().zip(&weights) {
                let d: Vec<_> = delta(&p.x[..n], &mean).iter().map(|d| d / sigma).collect();
                axpy(&mut y, *w, &d);
                steps.push(d);
            }
            axpy(&mut mean, sigma, &y);
            let mut z = y.clone();
            for i in 0..n {
                z[i] = (y[i] - dot(&z[..i], &l[i][..i])) / l[i][i];
            }
            for p in &mut ps {
                *p *= 1. - cs
            }
            axpy(&mut ps, (cs * (2. - cs) * eff).sqrt(), &z);
            let norm = dot(&ps, &ps).sqrt();
            let good =
                norm / (1. - (1. - cs).powi(2 * generation)).sqrt() < (1.4 + 2. / (dim + 1.)) * chi;
            for p in &mut pc {
                *p *= 1. - cc
            }
            if good {
                axpy(&mut pc, (cc * (2. - cc) * eff).sqrt(), &y)
            }
            let decay = 1. - c1 - cmu + if good { 0. } else { c1 * cc * (2. - cc) };
            for (i, row) in cov.iter_mut().enumerate() {
                for (j, a) in row.iter_mut().enumerate() {
                    *a = decay * *a
                        + c1 * pc[i] * pc[j]
                        + cmu
                            * steps
                                .iter()
                                .zip(&weights)
                                .map(|(d, w)| w * d[i] * d[j])
                                .sum::<f64>();
                }
            }
            sigma *= (cs / damping * (norm / chi - 1.)).exp();
        }
        best
    }
}
