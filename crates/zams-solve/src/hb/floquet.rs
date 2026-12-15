//! Per-worker storage for the variational pencil and its charge map.
use super::{error, CscPattern, Jacobian, Matrix, Result, WavePort, Z};
use crate::{
    adjoint::StageCsc,
    sparse_lu::{GpLu, SparseLuBackend},
};

struct PencilLu {
    stage: StageCsc,
    cached: Option<(CscPattern, GpLu)>,
}

impl PencilLu {
    fn factor(&mut self, g: &Matrix, c: &Matrix, alpha: f64) -> Result<&GpLu> {
        let (pattern, values) = self.stage.pencil(g, c, alpha)?;
        // Zero crossings (including underflow in alpha*C) can change the
        // actual pattern even if the Jacobian stencils are frozen.
        if self.cached.as_ref().is_none_or(|(p, _)| {
            p.n != pattern.n || p.col_ptr != pattern.col_ptr || p.row_idx != pattern.row_idx
        }) {
            // Release the previous fill storage before allocating its replacement.
            self.cached = None;
            self.cached = Some((pattern.clone(), GpLu::analyze(pattern)?));
        }
        let (_, lu) = self.cached.as_mut().unwrap();
        // Reuse the numeric buffers, but search for fresh pivots at every phase.
        lu.factor(values)?;
        Ok(lu)
    }
}

pub(super) struct StepScratch {
    pencil: PencilLu,
    rhs: Vec<f64>,
    work: Vec<f64>,
    pub(super) charge: Vec<Vec<Z>>,
    pub(super) returns: Vec<Z>,
}

impl StepScratch {
    pub(super) fn new(dim: usize, n: usize, ports: usize) -> Self {
        Self {
            pencil: PencilLu {
                stage: StageCsc::new(),
                cached: None,
            },
            rhs: vec![0.; dim],
            work: vec![0.; dim],
            charge: vec![vec![Z::default(); n]; n],
            returns: vec![Z::default(); ports.pow(2)],
        }
    }

    pub(super) fn autonomous(
        &mut self,
        (g, c): &Jacobian,
        rows: &[usize],
        alpha: f64,
    ) -> Result<()> {
        let lu = self.pencil.factor(g, c, alpha)?;
        charge_step(
            c,
            lu,
            rows,
            alpha,
            &mut self.rhs,
            &mut self.work,
            &mut self.charge,
        )
    }

    pub(super) fn driven(
        &mut self,
        (g, c): &Jacobian,
        rows: &[usize],
        ports: &[WavePort],
        alpha: f64,
        scale: f64,
    ) -> Result<()> {
        let lu = self.pencil.factor(g, c, alpha).map_err(|err| {
            error(format!(
                "HB PNoise Floquet stability undecidable for singular variational pencil: {err}"
            ))
        })?;
        // Delays have unit gain and the passive channels are contractive.
        // Closing these loops requires no charge excitation and a contractive return.
        let rhs = &mut self.rhs;
        for (j, port) in ports.iter().enumerate() {
            rhs.fill(0.);
            rhs[port.input.0] = 1.;
            lu.solve(rhs, &mut self.work);
            if c.product_rows(rhs).any(|q| q != 0.) {
                return Err(error(
                    "HB PNoise Floquet stability undecidable for dynamic wave feedback",
                ));
            }
            for (i, output) in ports.iter().enumerate() {
                self.returns[i * ports.len() + j].re =
                    output.launch.iter().map(|(p, gain)| rhs[p.0] * gain).sum();
            }
        }
        if self.returns.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite HB PNoise wave response"));
        }
        charge_step(c, lu, rows, scale, rhs, &mut self.work, &mut self.charge)
    }
}

fn charge_step(
    c: &Matrix,
    lu: &GpLu,
    rows: &[usize],
    scale: f64,
    rhs: &mut [f64],
    work: &mut [f64],
    step: &mut [Vec<Z>],
) -> Result<()> {
    for (j, &row) in rows.iter().enumerate() {
        rhs.fill(0.);
        rhs[row] = scale;
        lu.solve(rhs, work);
        for (out, &r) in step.iter_mut().zip(rows) {
            out[j].re = c.row(r).iter().map(|&(col, v)| v * rhs[col]).sum();
        }
    }
    if step.iter().flatten().any(|z| !z.is_finite()) {
        return Err(error("non-finite HB PNoise variational step"));
    }
    Ok(())
}

// Store phi by rows so each coefficient updates contiguous independent
// columns. Each dot product retains f64::sum's -0.0 seed and term order.
// Even zero coefficients participate, including for non-finite inputs.
pub(super) fn propagate(step: &[Vec<Z>], phi: &[Vec<f64>], next: &mut [Vec<f64>]) {
    for (row, out) in step.iter().zip(next) {
        out.fill(-0.0);
        for (a, input) in row.iter().zip(phi) {
            for (sum, &x) in out.iter_mut().zip(input) {
                *sum += a.re * x;
            }
        }
    }
}

#[cfg(test)]
#[path = "floquet_tests.rs"]
mod tests;
