//! Per-worker storage for the variational pencil and its charge map.
use super::super::super::circuit_components::Components;
use super::{error, Jacobian, Matrix, Result, WavePort, Z};
use crate::{
    adjoint::PencilLu,
    sparse_lu::{GpLu, SparseLuBackend},
};

#[derive(Clone, Copy)]
enum Incidence {
    Empty,
    Pin(usize, f64),
    Pair(usize, usize),
    Other,
}

pub(super) struct StepScratch {
    components: Components,
    incidence: Vec<Incidence>,
    representative: Vec<Option<usize>>,
    pencil: PencilLu,
    rhs: Vec<f64>,
    work: Vec<f64>,
    pub(super) charge: Vec<Vec<Z>>,
    pub(super) returns: Vec<Z>,
    wave_drives_charge: bool,
    charge_drives_wave: bool,
}

impl StepScratch {
    pub(super) fn new(dim: usize, n: usize, ports: usize) -> Self {
        Self {
            components: Components::new(0),
            incidence: Vec::new(),
            representative: Vec::new(),
            pencil: PencilLu::new(),
            rhs: vec![0.; dim],
            work: vec![0.; dim],
            charge: vec![vec![Z::default(); n]; n],
            returns: vec![Z::default(); ports.pow(2)],
            wave_drives_charge: false,
            charge_drives_wave: false,
        }
    }

    // Only the charge map is dense. The pivoted LU plan counts the
    // actual fill at this shift, including structural zeros.
    pub(super) fn shift_work(&self, dense: u128) -> u128 {
        let Some(plan) = self.pencil.last().and_then(|lu| lu.plan_metadata()) else {
            return dense;
        };
        let n = self.charge.len() as u128;
        dense.min(plan.cost.refactor_flops as u128 + n * plan.cost.solve_flops as u128 + n.pow(3))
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
            (&mut self.rhs, &mut self.work),
            &mut self.charge,
            &[],
        )
        .map(|_| ())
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
                "HB Floquet stability undecidable for singular variational pencil: {err}"
            ))
        })?;
        // The wave and charge systems are triangular if either cross
        // transfer vanishes. Wave meshes are streamed in one scratch:
        // excitation and return on different phases still form a loop.
        let rhs = &mut self.rhs;
        for (j, port) in ports.iter().enumerate() {
            rhs.fill(0.);
            rhs[port.input.0] = 1.;
            lu.solve(rhs, &mut self.work);
            for q in c.product_rows(rhs) {
                if !q.is_finite() {
                    return Err(error("non-finite HB wave charge response"));
                }
                self.wave_drives_charge |= q != 0.;
            }
            for (i, output) in ports.iter().enumerate() {
                self.returns[i * ports.len() + j].re =
                    output.launch.iter().map(|(p, gain)| rhs[p.0] * gain).sum();
            }
        }
        if self.returns.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite HB PNoise wave response"));
        }
        self.charge_drives_wave |= charge_step(
            c,
            lu,
            rows,
            scale,
            (rhs, &mut self.work),
            &mut self.charge,
            ports,
        )?;
        if rows.len() > 1 {
            self.match_charge_columns(g, c, rows);
        }
        if self.wave_drives_charge && self.charge_drives_wave {
            return Err(error(
                "HB Floquet stability undecidable for dynamic wave feedback",
            ));
        }
        Ok(())
    }

    // An unsensed ideal voltage branch k has G e_k = ±(e_p - e_n)
    // and C e_k = 0. Thus columns p and n of C (G + alpha C)^-1
    // are identical. Independent solves can turn this exact null
    // mode into a small negative root, mimicking a fast growing pole.
    fn match_charge_columns(&mut self, g: &Matrix, c: &Matrix, rows: &[usize]) {
        use Incidence::*;
        // Inspect the entire pencil, including current controls and nodes
        // omitted from the charge map between two series ammeters.
        self.incidence.clear();
        self.incidence.resize(g.dim(), Empty);
        for i in 0..g.dim() {
            for &(k, v) in g.row(i) {
                if v != 0. {
                    self.incidence[k] = match self.incidence[k] {
                        Empty if v.abs() == 1. => Pin(i, v),
                        Pin(p, sign) if v == -sign => Pair(p, i),
                        _ => Other,
                    };
                }
            }
            for &(k, v) in c.row(i) {
                if v != 0. {
                    self.incidence[k] = Other;
                }
            }
        }
        self.components.reset(g.dim());
        for &column in &self.incidence {
            if let Pair(p, n) = column {
                self.components.join(p, n);
            }
        }
        self.representative.clear();
        self.representative.resize(g.dim(), None);
        for (j, &node) in rows.iter().enumerate() {
            let root = self.components.root(node);
            if let Some(i) = self.representative[root] {
                for row in &mut self.charge {
                    row[j] = row[i];
                }
            } else {
                self.representative[root] = Some(j);
            }
        }
    }
}

fn charge_step(
    c: &Matrix,
    lu: &GpLu,
    rows: &[usize],
    scale: f64,
    (rhs, work): (&mut [f64], &mut [f64]),
    step: &mut [Vec<Z>],
    ports: &[WavePort],
) -> Result<bool> {
    let mut solve = |row: usize, rhs: &mut [f64]| {
        rhs.fill(0.);
        rhs[row] = scale;
        lu.solve(rhs, work);
        ports
            .iter()
            .any(|port| port.launch.iter().any(|(node, _)| rhs[node.0] != 0.))
    };
    let mut launches = false;
    for (j, &row) in rows.iter().enumerate() {
        launches |= solve(row, rhs);
        for (out, &r) in step.iter_mut().zip(rows) {
            out[j].re = c.row(r).iter().map(|&(col, v)| v * rhs[col]).sum();
        }
    }
    // A fixed capacitor outside a reduced charge map can still launch a wave.
    if !ports.is_empty() && !launches {
        let stores_charge = |i| c.row(i).iter().any(|&(_, v)| v != 0.);
        launches = (0..c.dim()).any(|i| stores_charge(i) && !rows.contains(&i) && solve(i, rhs));
        // Forward and transpose solves round differently. Count a nonzero
        // or NaN in either direction, probing each launch node separately.
        // A transfer that rounds to zero in both solves remains invisible.
        if !launches && (!rows.is_empty() || (0..c.dim()).any(stores_charge)) {
            launches = ports.iter().flat_map(|p| &p.launch).any(|(node, _)| {
                rhs.fill(0.);
                rhs[node.0] = 1.;
                lu.solve_transpose(rhs, work);
                rows.iter().any(|&i| rhs[i] != 0.)
                    || (0..c.dim()).any(|i| rhs[i] != 0. && stores_charge(i))
            });
        }
    }
    if step.iter().flatten().any(|z| !z.is_finite()) {
        return Err(error("non-finite HB PNoise variational step"));
    }
    Ok(launches)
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
