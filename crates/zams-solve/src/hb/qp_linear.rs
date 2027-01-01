//! One shared MNA stencil. A slot gets a phase trace only when it first
//! differs from its bias value. A worker can discover variation late, so
//! merging also fills the preceding or trailing constant phases.
use super::super::{
    continue_from, newton, pack_into, project_zeros, unpack_into, GmresWorkspace, Matrix,
    NewtonGuard, NEWTON_RESTART,
};
use super::{Blocks, Jacobian, PhaseGrid, QpSystem, SampleMode, Spectrum};
use crate::{error, linear::parallel_jobs, Result};

#[derive(Clone)]
struct Entry {
    col: usize,
    bias: f64,
    values: Vec<f64>,
}

impl Entry {
    fn push(&mut self, count: usize, v: f64) {
        if !self.values.is_empty() || self.bias.to_bits() != v.to_bits() {
            self.values.resize(count, self.bias);
            self.values.push(v);
        }
    }

    fn at(&self, phase: usize) -> f64 {
        if self.values.is_empty() {
            self.bias
        } else {
            self.values[phase]
        }
    }
}

#[derive(Clone, Default)]
pub(super) struct Stamps {
    matrices: [Vec<Vec<Entry>>; 2],
    count: usize,
}

impl Stamps {
    pub(super) fn new((g, c): &Jacobian) -> Self {
        // The frozen assembly pattern includes the charge stencil, even
        // when individual charge entries disappear at a particular bias.
        let matrices = [g, c].map(|matrix| {
            (0..g.dim())
                .map(|i| {
                    g.row(i)
                        .iter()
                        .map(|&(col, _)| Entry {
                            col,
                            bias: matrix.get(i, col),
                            values: Vec::new(),
                        })
                        .collect()
                })
                .collect()
        });
        Self { matrices, count: 0 }
    }

    pub(super) fn push(&mut self, g: &Matrix, c: &Matrix) -> Result<()> {
        for (rows, matrix) in self.matrices.iter_mut().zip([g, c]) {
            for (i, row) in rows.iter_mut().enumerate() {
                let mut entries = matrix.row(i);
                for slot in row {
                    let value = if let Some(&(j, v)) = entries.first().filter(|e| e.0 == slot.col) {
                        debug_assert_eq!(j, slot.col);
                        entries = &entries[1..];
                        v
                    } else {
                        0.
                    };
                    slot.push(self.count, value);
                }
                if !entries.is_empty() {
                    return Err(error("QP Jacobian outside assembly stencil"));
                }
            }
        }
        self.count += 1;
        Ok(())
    }

    pub(super) fn reset(&mut self, bias: &Jacobian) {
        if self.matrices[0].is_empty() {
            *self = Self::new(bias);
        }
        self.count = 0;
        for entry in self.matrices.iter_mut().flatten().flatten() {
            entry.values.clear();
        }
    }

    pub(super) fn append(&mut self, mut other: Self) {
        self.merge(&mut other);
    }

    pub(super) fn merge(&mut self, other: &mut Self) {
        for (a, b) in self
            .matrices
            .iter_mut()
            .flatten()
            .flatten()
            .zip(other.matrices.iter_mut().flatten().flatten())
        {
            if !b.values.is_empty() {
                a.values.resize(self.count, a.bias);
                a.values.append(&mut b.values);
            } else if !a.values.is_empty() {
                a.values.resize(self.count + other.count, a.bias);
            }
        }
        self.count += other.count;
    }

    pub(super) fn gather(&self, row: usize, col: usize, g: &mut [super::Z], c: &mut [super::Z]) {
        for (out, rows) in [g, c].into_iter().zip(&self.matrices) {
            let slot = rows[row].binary_search_by_key(&col, |e| e.col).unwrap();
            let entry = &rows[row][slot];
            for (i, z) in out.iter_mut().enumerate() {
                *z = super::Z::new(entry.at(i), 0.);
            }
        }
    }

    fn mean(&self) -> Jacobian {
        let [g, c] = self.matrices.each_ref().map(|rows| {
            let mut matrix = Matrix::new(rows.len());
            for (i, row) in rows.iter().enumerate() {
                for e in row {
                    let mean = if e.values.is_empty() {
                        e.bias
                    } else {
                        e.values.iter().fold(0., |a, b| a + b) / self.count as f64
                    };
                    matrix.add(i, e.col, mean);
                }
            }
            matrix
        });
        (g, c)
    }

    pub(super) fn multiply(&self, grid: &mut PhaseGrid, workers: usize) {
        grid.flow.resize_with(self.count, Vec::new);
        grid.charge.resize_with(self.count, Vec::new);
        let chunk = self.count.div_ceil(workers);
        let jobs = grid
            .flow
            .chunks_mut(chunk)
            .zip(grid.charge.chunks_mut(chunk))
            .enumerate();
        parallel_jobs(jobs, workers, |(part, (flows, charges))| {
            for (i, (flow, charge)) in flows.iter_mut().zip(charges).enumerate() {
                let phase = part * chunk + i;
                let x = &grid.states[phase];
                for (out, rows) in [flow, charge].into_iter().zip(&self.matrices) {
                    out.clear();
                    out.extend(
                        rows.iter()
                            .map(|row| row.iter().map(|e| e.at(phase) * x[e.col]).sum::<f64>()),
                    );
                }
            }
            Ok(())
        })
        .expect("infallible QP sample products");
    }
}

// D starts with the infinity norm of each row of each diagonal block.
// Solve (D⁻¹ A)(M⁻¹ D)y = D⁻¹ b, then test physical convergence separately.
fn row_norms(system: &QpSystem, stamps: &Stamps, blocks: &Blocks, scales: &mut Vec<f64>) {
    let n = blocks.pattern.n;
    // z = q(v), y = dz/dt have unit diagonals even for picofarad
    // loads. Scale both private coordinates by the argument sensitivity
    // so the Krylov norm measures their errors in input units. Use the
    // peak over phases, since a nonlinear slope can average to zero.
    let mut weights = Vec::new();
    for pair in &system.workers[0].core.q.derivatives {
        let z = pair.state.0;
        let slope = stamps.matrices[0][z]
            .iter()
            .filter(|e| e.col != z)
            .flat_map(|e| std::iter::once(&e.bias).chain(&e.values))
            .map(|v| v.abs())
            .fold(0., f64::max);
        if slope.is_normal() && slope < 1. {
            weights.push((z, pair.rate.0, slope));
        }
    }
    scales.clear();
    for (h, block) in blocks.factors.iter().enumerate() {
        let start = scales.len();
        scales.resize(start + n, 0.);
        for (&i, z) in blocks.pattern.row_idx.iter().zip(&block.values) {
            scales[start + i] = scales[start + i].max(z.abs());
        }
        for &(z, y, slope) in &weights {
            scales[start + z] *= slope;
            // Keep the unit coefficient of y, especially at DC where
            // there is no derivative contribution to the rate equation.
            scales[start + y] = (scales[start + y] * slope).max(1.);
        }
        if h != 0 {
            scales.extend_from_within(start..);
        }
    }
}

pub(super) const VARYING_INVERSE: bool = false;

impl QpSystem {
    pub(super) fn factor(&self, blocks: &mut Blocks, stamps: &Stamps) -> Result<()> {
        self.preconditioner
            .factor(blocks, self.workers.len(), &self.grid, &[stamps.mean()])
    }

    pub(super) fn continue_drive(
        &self,
        mut x: Spectrum,
        blocks: &mut Blocks,
        gain: impl Fn(f64) -> [f64; 2],
    ) -> Result<Spectrum> {
        let mut grid = PhaseGrid::default();
        let mut krylov = GmresWorkspace::default();
        let rails = self.devices.fixed_ac_zeros(
            &self.workers[0],
            &self.dc_jacobian,
            &self.drive[1..],
            &self.preconditioner.waves,
            |_| false,
        );
        let open = self.devices.open_currents(
            &self.workers[0],
            &self.dc_jacobian,
            &self.preconditioner.waves,
            |row| self.drive.iter().any(|b| b[row] != super::Z::default()),
        );
        project_zeros(&mut x[1..], &rails);
        project_zeros(&mut x, &open);
        let dim = x[0].len();
        let mut samples = super::SampleScratch::default();
        let mut trial = Spectrum::new();
        let mut rhs = vec![0.; (2 * x.len() - 1) * dim];
        let mut scales = Vec::with_capacity(rhs.len());
        let (mut input, mut product, mut preconditioned, mut work) =
            (Vec::new(), Vec::new(), Vec::new(), Vec::new());
        continue_from(x, "source amplitude", |mut x, target| {
            let mut guard = NewtonGuard::default();
            let gain = gain(target);
            loop {
                let sample =
                    self.newton_sample(&x, gain, SampleMode::Newton, &mut grid, &mut samples)?;
                if sample.converged {
                    samples.batches[0].jacobians = sample.jacobians;
                    samples.residual = sample.residual;
                    return Ok(x);
                }
                // Right preconditioning leaves the unscaled residual intact
                // for a retry. Row norms change only when the factors do.
                let next =
                    guard.fixed_frequency_step(&sample.residual, |guard, residual, reuse| {
                        if !reuse {
                            self.factor(blocks, &sample.jacobians)?;
                            row_norms(self, &sample.jacobians, blocks, &mut scales);
                        }
                        let scale = |v: &mut [f64]| {
                            for (v, d) in v.iter_mut().zip(&scales) {
                                *v /= d;
                            }
                        };
                        pack_into(residual, &mut rhs);
                        scale(&mut rhs);
                        guard.begin(&rhs)?;
                        blocks.linear_solves += 1;
                        let dx = krylov
                            .solve_flexible(
                                &rhs,
                                NEWTON_RESTART,
                                VARYING_INVERSE,
                                |v, out| {
                                    for ((o, v), d) in out.iter_mut().zip(v).zip(&scales) {
                                        *o = v * d;
                                    }
                                    unpack_into(out, dim, &mut preconditioned);
                                    blocks.solve_into(&mut preconditioned, &mut work);
                                    pack_into(&preconditioned, out);
                                },
                                |v, out| {
                                    unpack_into(v, dim, &mut input);
                                    self.product_into(
                                        &input,
                                        &sample.jacobians,
                                        &mut grid,
                                        &mut product,
                                    );
                                    pack_into(&product, out);
                                    scale(out);
                                },
                            )
                            .map_err(|e| guard.linear_failure(e))?;
                        unpack_into(&dx, dim, &mut input);
                        // The DC seed has no sidebands. Preserve that exact
                        // constraint at a pinned rail through every update.
                        project_zeros(&mut input[1..], &rails);
                        project_zeros(&mut input, &open);
                        guard.backtrack_into(&x, &input, &mut trial, |trial| {
                            samples.residual = std::mem::take(&mut product);
                            let trial = self.newton_sample(
                                trial,
                                gain,
                                SampleMode::LineSearch,
                                &mut grid,
                                &mut samples,
                            )?;
                            pack_into(&trial.residual, &mut rhs);
                            product = trial.residual;
                            scale(&mut rhs);
                            Ok(newton::norm(&rhs))
                        })
                    });
                samples.batches[0].jacobians = sample.jacobians;
                samples.residual = sample.residual;
                trial = std::mem::replace(&mut x, next?);
            }
        })
    }
}
