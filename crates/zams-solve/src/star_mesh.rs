//! Exact Schur complements for independent, positive capacitor stars.
//! Keep physical MNA numbering outside the solve. In particular no reduced
//! coordinates are visible to history, device callbacks or waveform readers.
use super::{condense, AcPoint, Circuit, Matrix, Node, GROUND};
use crate::Complex64;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::{Arc, OnceLock};

const K_MAX: usize = 3;

#[derive(Debug)]
pub(super) struct Star {
    pub row: usize,
    pub legs: Vec<(Node, f64)>,
    total: f64,
}

#[derive(Debug)]
pub(super) struct Mesh {
    pub stars: Vec<Star>,
    pub transient: OnceLock<Option<Arc<condense::Plan>>>,
    pub kept: Vec<usize>,
    pub local: Vec<usize>,
}

impl Circuit {
    /// Opt in only on the worker for a non-UIC transient or AC sweep.
    /// Calling plan_floats again invalidates this numerical plan.
    pub fn enable_star_mesh(&mut self) -> usize {
        let Some(plan) = &self.charge_closure else {
            return 0;
        };
        let mut stars = Vec::new();
        let centers: BTreeSet<_> = plan
            .components
            .iter()
            .flat_map(|g| g.nodes.iter().copied())
            .collect();
        for group in &plan.components {
            let [center] = group.nodes.as_slice() else {
                continue;
            };
            if !group.gates.is_empty()
                || group
                    .cuts
                    .iter()
                    .any(|&(_, p, c)| c <= 0. || centers.contains(&p))
            {
                continue;
            }
            // Parallel capacitors count as one neighbor. Ground participates
            // in the degree and the denominator, never in the output vector.
            let mut merged = BTreeMap::new();
            for &(_, p, c) in &group.cuts {
                *merged.entry(p).or_insert(0.) += c;
            }
            if !(2..=K_MAX).contains(&merged.len()) {
                continue;
            }
            let total: f64 = merged.values().sum();
            if !total.is_finite() || merged.values().any(|&c| c / total == 0.) {
                continue;
            }
            stars.push(Star {
                row: center.0,
                legs: merged.into_iter().collect(),
                total,
            });
        }
        let count = stars.len();
        if count > 0 {
            stars.sort_unstable_by_key(|s| s.row);
            let mut local = vec![0; self.core.init.len()];
            for s in &stars {
                local[s.row] = usize::MAX;
            }
            let mut kept = Vec::with_capacity(local.len() - count);
            for (i, j) in local.iter_mut().enumerate() {
                if *j != usize::MAX {
                    *j = kept.len();
                    kept.push(i);
                }
            }
            self.star_mesh = Some(Arc::new(Mesh {
                stars,
                kept,
                local,
                transient: OnceLock::new(),
            }));
        }
        count
    }
}

impl Mesh {
    pub fn restrict<T: Copy>(&self, x: &[T]) -> Vec<T> {
        self.kept.iter().map(|&i| x[i]).collect()
    }

    fn restrict_matrix(&self, a: &Matrix) -> Matrix {
        let mut reduced = Matrix::new(self.kept.len());
        for (i, &r) in self.kept.iter().enumerate() {
            let row = a
                .row(r)
                .iter()
                .filter_map(|&(j, v)| {
                    let col = self.local[j];
                    (col != usize::MAX).then_some((col, v))
                })
                .collect();
            reduced.replace_row(i, row);
        }
        reduced
    }

    pub fn pencil(&self, g: &Matrix, c: &Matrix) -> (Matrix, Matrix) {
        let mut g = self.restrict_matrix(g);
        let mut c = self.restrict_matrix(c);
        for star in &self.stars {
            // The retained diagonals already include the original legs.
            // Subtract C_i C_j / sum(C) once per symmetric pair.
            for (k, &(p, a)) in star.legs.iter().enumerate() {
                if p == GROUND {
                    continue;
                }
                let i = self.local[p.0];
                for &(n, b) in &star.legs[k..] {
                    if n == GROUND {
                        continue;
                    }
                    let j = self.local[n.0];
                    let delta = -a * (b / star.total);
                    c.add(i, j, delta);
                    if i != j {
                        c.add(j, i, delta);
                        // Preserve the union of G and C, including zero G slots.
                        for (r, col) in [(i, j), (j, i)] {
                            if let Err(k) = g.row(r).binary_search_by_key(&col, |p| p.0) {
                                let mut row = g.row(r).to_vec();
                                row.insert(k, (col, 0.));
                                g.replace_row(r, row);
                            }
                        }
                    }
                }
            }
        }
        (g, c)
    }

    pub fn expand(&self, point: &mut AcPoint) {
        point.x.resize(self.local.len(), Complex64::default());
        for (i, &r) in self.kept.iter().enumerate().rev() {
            point.x[r] = point.x[i];
        }
        for star in &self.stars {
            let mut v = Complex64::default();
            for &(n, c) in &star.legs {
                if n != GROUND {
                    v += point.x[n.0] * (c / star.total);
                }
            }
            point.x[star.row] = v;
        }
    }
}

#[cfg(test)]
mod tests {
    use crate::{linear::Backend, parse_netlist, Config, FloatPolicy, Result, Simulator};

    #[test]
    fn bounded_stars_reconstruct_every_column_in_transient_and_ac() -> Result<()> {
        let c = parse_netlist(
            "V1 in 0 DC 1 AC 1 PWL(0 1 1n 2 2n 1)
R1 in out 1k
R2 out load 500
C1 in a 2p
C2 a 0 1p
C3 b in 1p
C4 b out 3p
C5 b 0 2p
C6 out load 1p
C7 wide 0 1p
C8 wide in 1p
C9 wide load 1p
C10 wide out 1p
C11 lone out 2p
C12 load 0 2p",
        )?;
        let [a, b] = ["a", "b"].map(|s| c.node(s).unwrap().0);
        let run = |fold, workers| -> Result<Vec<f64>> {
            let mut worker = c.worker_clone()?;
            worker.plan_floats(FloatPolicy::PassiveChargeClosure, &[])?;
            if fold {
                assert_eq!(worker.enable_star_mesh(), 2);
                let stars = &worker.star_mesh.as_ref().unwrap().stars;
                assert_eq!([stars[0].row, stars[1].row], [a, b]);
            }
            let mut samples = Vec::new();
            let freqs: Vec<_> = (1..=64).map(|k| k as f64 * 1e6).collect();
            for point in worker.map_ac_frequencies(&freqs, None, workers, &Backend::Auto, |p| p)? {
                assert_eq!(point.x.len(), c.core.init.len());
                for z in point.x {
                    samples.extend([z.re, z.im]);
                }
            }
            let mut sim = Simulator::new(
                worker,
                Config {
                    adaptive: false,
                    initial_step: 2e-11,
                    max_step: 2e-11,
                    osdi_workers: workers,
                    ..Config::default()
                },
                vec![],
                true,
            )?;
            for _ in 0..80 {
                let (step, _) = sim.step(2e-9)?;
                samples.extend_from_slice(&step.last);
            }
            if fold {
                let mesh = sim.circuit.star_mesh.as_ref().unwrap();
                assert!(mesh.transient.get().is_some_and(Option::is_some));
                assert_eq!(sim.circuit.newton_timing().condense_fallbacks, 0);
            }
            Ok(samples)
        };
        let reference = run(false, 1)?;
        let folded = run(true, 1)?;
        assert_eq!(reference.len(), folded.len());
        for (x, y) in reference.iter().zip(&folded) {
            assert!((x - y).abs() < 1e-10, "{x} vs {y}");
        }
        for workers in [4, 8] {
            for (enabled, expected) in [(true, &folded), (false, &reference)] {
                let actual = run(enabled, workers)?;
                assert_eq!(actual.len(), expected.len());
                assert!(actual
                    .iter()
                    .zip(expected)
                    .all(|(x, y)| x.to_bits() == y.to_bits()));
            }
        }
        assert!(c.star_mesh.is_none());
        Ok(())
    }
}
