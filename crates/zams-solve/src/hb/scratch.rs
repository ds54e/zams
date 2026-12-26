//! Solve-local storage. Phase sampling and Krylov products alternate, so
//! they can overwrite the same time grid without retaining two copies.
use super::*;
use crate::circuit::finite_sample;

#[derive(Default)]
pub(super) struct HbGmresScratch {
    krylov: GmresWorkspace,
    pub(super) trial: Spectrum,
    pub(super) rhs: Vec<f64>,
    pub(super) matvec: HbMatvec,
}

#[derive(Default)]
pub(super) struct HbMatvec {
    pub(super) input: Spectrum,
    product: Spectrum,
    work: Vec<Z>,
    pub(super) grid: PhaseGrid,
}

impl HbMatvec {
    pub(super) fn apply_into(
        &mut self,
        v: &[f64],
        out: &mut [f64],
        blocks: &Blocks,
        multiply: impl FnOnce(&mut Spectrum, &mut PhaseGrid, &mut Spectrum),
    ) {
        let dim = blocks.pattern.n;
        unpack_into(v, dim, &mut self.input);
        multiply(&mut self.input, &mut self.grid, &mut self.product);
        blocks.solve_into(&mut self.product, &mut self.work);
        pack_into(&self.product, out);
    }
}

impl HbGmresScratch {
    pub(super) fn precondition(&mut self, blocks: &Blocks, mut residual: Spectrum) {
        let dim = blocks.pattern.n;
        blocks.solve_into(&mut residual, &mut self.matvec.work);
        self.rhs.resize((2 * residual.len() - 1) * dim, 0.);
        pack_into(&residual, &mut self.rhs);
    }

    // A retry still needs the unpreconditioned residual. The product
    // buffer is dead between the last GMRES call and the next direction.
    pub(super) fn precondition_newton(&mut self, blocks: &Blocks, residual: &Spectrum) {
        self.matvec.product.clone_from(residual);
        blocks.solve_into(&mut self.matvec.product, &mut self.matvec.work);
        self.rhs
            .resize((2 * residual.len() - 1) * blocks.pattern.n, 0.);
        pack_into(&self.matvec.product, &mut self.rhs);
    }

    // The last input direction is dead once GMRES finishes. Reuse its
    // spectrum for the Newton correction throughout the line search.
    pub(super) fn solve(
        &mut self,
        blocks: &Blocks,
        rtol: f64,
        restart: usize,
        mut multiply: impl FnMut(&mut Spectrum, &mut PhaseGrid, &mut Spectrum),
    ) -> Result<()> {
        let dim = blocks.pattern.n;
        let dx = self
            .krylov
            .solve(&self.rhs, 1e-14, rtol, restart, |v, out| {
                self.matvec.apply_into(v, out, blocks, &mut multiply);
            })?;
        unpack_into(dx, dim, &mut self.matvec.input);
        Ok(())
    }

    pub(super) fn solve_newton(
        &mut self,
        blocks: &mut Blocks,
        solver: Option<&mut GcroDr>,
        residual: &[Vec<Z>],
        jacobians: &[Jacobian],
        mut multiply: impl FnMut(&mut Spectrum, &mut PhaseGrid, &mut Spectrum),
    ) -> Result<()> {
        if let (Some(solver), Some((HbKrylov::GcroDr { bandwidth, .. }, omega))) =
            (solver, blocks.krylov)
        {
            let mut inverse = coupled_precond::Coupled::new(blocks, jacobians, omega, bandwidth)?;
            let HbMatvec {
                input,
                work,
                product,
                grid,
            } = &mut self.matvec;
            // Right preconditioning keeps the stopping test in physical
            // residual coordinates. The line search retains its block norm.
            let dx = solver.solve_hb(&pack(residual), |v, out| {
                inverse.apply(blocks, v, input, work);
                multiply(input, grid, product);
                pack_into(product, out);
            });
            blocks.history.push(solver.work());
            let dx = dx.map_err(|e| error(format!("HB GCRO-DR {e:?}")))?;
            inverse.apply(blocks, &dx, input, work);
            return Ok(());
        }
        let mut matvecs = 0;
        // Even a stalled direction must remove four orders of magnitude
        // of the linear defect. Backtracking and the full HB residual
        // still decide acceptance and convergence, respectively.
        let dx = self.krylov.solve_with_stall_limit(
            &self.rhs,
            1e-14,
            1e-10,
            NEWTON_RESTART,
            1e-4,
            |v, out| {
                matvecs += 1;
                self.matvec.apply_into(v, out, blocks, &mut multiply)
            },
        );
        let status = dx.map(|v| unpack_into(v, blocks.pattern.n, &mut self.matvec.input));
        if blocks.krylov.is_some() {
            let iterations = self.krylov.iterations;
            blocks.history.push(KrylovWork {
                iterations,
                matvecs,
                restarts: matvecs.saturating_sub(iterations + 1),
                recycled: 0,
                fallback: false,
            });
        }
        status
    }

    pub(super) fn backtrack(
        &mut self,
        guard: &mut NewtonGuard,
        blocks: &Blocks,
        x: &[Vec<Z>],
        mut sample: impl FnMut(&[Vec<Z>], &mut PhaseGrid) -> Result<Spectrum>,
    ) -> Result<Spectrum> {
        guard.backtrack_into(x, &self.matvec.input, &mut self.trial, |trial| {
            self.matvec.grid.residual = std::mem::take(&mut self.matvec.product);
            self.matvec.product = sample(trial, &mut self.matvec.grid)?;
            blocks.solve_into(&mut self.matvec.product, &mut self.matvec.work);
            pack_into(&self.matvec.product, &mut self.rhs);
            Ok(newton::norm(&self.rhs))
        })
    }
}

#[derive(Default)]
pub(super) struct PhaseGrid {
    pub(super) states: Vec<Vec<f64>>,
    pub(super) flow: Vec<Vec<f64>>,
    pub(super) charge: Vec<Vec<f64>>,
    pub(super) bins: TransformBuffers,
    pub(super) ac_magnitudes: Vec<f64>,
    pub(super) batches: Vec<PhaseSamples>,
    pub(super) spare: PhaseSamples,
    pub(super) forcing: Forcing,
    pub(super) residual: Spectrum,
}

#[derive(Default)]
pub(super) struct TransformBuffers {
    pub(super) f: Vec<Z>,
    pub(super) q: Vec<Z>,
    pub(super) column: Vec<Z>,
    pub(super) tile: Option<pac::GridTransform>,
}

pub(super) fn resize_rows<T: Default + Copy>(rows: &mut Vec<Vec<T>>, n: usize, dim: usize) {
    rows.resize_with(n, Vec::new);
    for row in rows {
        row.resize(dim, T::default());
    }
}

impl PhaseGrid {
    pub(super) fn synthesize(&mut self, x: &[Vec<Z>], n: usize, dim: usize) {
        resize_rows(&mut self.states, n, dim);
        self.bins.f.resize(n, Z::default());
        synthesize_into(x, &mut self.states, &mut self.bins.f);
    }

    // Each worker owns a contiguous phase range and the corresponding
    // output rows. No concatenation or repartition of a sum is needed.
    pub(super) fn visit<'a, B: Send + 'a>(
        &mut self,
        workers: &[Circuit],
        batches: impl Iterator<Item = &'a mut B>,
        sample: impl Fn(&Circuit, &mut B, &[f64], &mut Vec<f64>, &mut Vec<f64>) -> Result<()> + Sync,
    ) -> Result<()> {
        let n = self.states.len();
        self.flow.resize_with(n, Vec::new);
        self.charge.resize_with(n, Vec::new);
        let mut flow = self.flow.as_mut_slice();
        let mut charge = self.charge.as_mut_slice();
        let jobs = batches.enumerate().map(|(i, batch)| {
            let first = i * n / workers.len();
            let end = (i + 1) * n / workers.len();
            let (f, f_tail) = std::mem::take(&mut flow).split_at_mut(end - first);
            let (q, q_tail) = std::mem::take(&mut charge).split_at_mut(end - first);
            flow = f_tail;
            charge = q_tail;
            (&workers[i], batch, &self.states[first..end], f, q)
        });
        crate::linear::parallel_jobs(jobs, workers.len(), |(worker, batch, states, f, q)| {
            for ((s, flow), charge) in states.iter().zip(f).zip(q) {
                sample(worker, batch, s, flow, charge)?;
            }
            Ok(())
        })
    }

    pub(super) fn multiply(&mut self, jacobians: &[Jacobian]) {
        let n = self.states.len();
        debug_assert_eq!(jacobians.len(), n);
        self.flow.resize_with(n, Vec::new);
        self.charge.resize_with(n, Vec::new);
        for (i, (g, c)) in jacobians.iter().enumerate() {
            for (matrix, out) in [(g, &mut self.flow[i]), (c, &mut self.charge[i])] {
                // product_rows uses the same ordered sum as Matrix::product,
                // including its negative zero for an empty row.
                out.clear();
                out.extend(matrix.product_rows(&self.states[i]));
            }
        }
    }
}

impl Circuit {
    // Same unlimited flow, then charge, as terminal_balance and charges.
    // Keep the worker's scale and device scratch in place across phases.
    pub(super) fn hb_sample_phase(
        &self,
        state: &[f64],
        flow: &mut Vec<f64>,
        charge: &mut Vec<f64>,
        peaks: &mut [f64],
    ) -> Result<()> {
        let mut workspace = self.workspace.lock().unwrap();
        let w = &mut *workspace;
        let scratch = &mut w.newton_scratch.flow;
        // A full built-in terminal evaluation already produces Q as well
        // as F. Accumulate each in its original device and terminal order.
        // MOS flow-only kernels and native charge evaluation stay separate.
        if w.native.is_none() && self.core.mos1_group.is_empty() && self.core.traits.nl_charge {
            self.core.q.linear_into(state, w.workers, charge)?;
            std::mem::swap(flow, &mut scratch.r);
            self.physical_flow_into(
                0.,
                state,
                DcTerms::CLEAN,
                true,
                None,
                Some(crate::circuit::FlowRequest::Charge(charge, None, 1)),
                scratch,
            );
            std::mem::swap(flow, &mut scratch.r);
        } else {
            std::mem::swap(flow, &mut scratch.r);
            let result = self.terminal_balance_locked(
                0.,
                state,
                DcTerms::CLEAN,
                true,
                w.native.as_mut(),
                scratch,
            );
            std::mem::swap(flow, &mut scratch.r);
            result?;
            self.builtin_charge_into(0., state, w.workers, charge, scratch)?;
            self.add_native_charge(0., state, &mut w.native, charge)?;
        }
        for (peak, &value) in peaks.iter_mut().zip(&scratch.scale) {
            *peak = peak.max(value);
        }
        finite_sample(charge)?;
        Ok(())
    }
}

// Preserve entry order within each harmonic, including the signed identity
// of f64::sum on empty rows. A stored zero still participates in the sum.
pub(super) fn row_ac(row: &[(usize, f64)], ac_magnitudes: &[f64], sums: &mut [f64]) {
    let k = sums.len();
    sums.fill(-0.0);
    for &(j, gain) in row {
        let inputs = &ac_magnitudes[j * k..][..k];
        for (sum, &v) in sums.iter_mut().zip(inputs) {
            *sum += (gain * v).abs();
        }
    }
}
