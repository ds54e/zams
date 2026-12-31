use super::{
    verification_size, Circuit, HbInputDiagnostic, Jacobian, QpLattice, Samples, WaveTerm, Z,
};
use crate::circuit::{Core, Workspace};
use crate::sparse_lu::ComplexGpLu;
use crate::{error, Result};
use std::collections::BTreeMap;

pub(super) const MAX_SAMPLES: usize = 8192;
const MAX_BYTES: usize = 512 * 1024 * 1024;
const MAX_ODD_DFT_OPS: usize = 200_000_000;

/// Resource limits for an opt-in two-tone harmonic balance solve.
/// Defaults to 4096 collocation points and 512 MiB. The odd-grid transforms
/// have a separate fixed limit of 200 million complex multiply-accumulate terms.
#[derive(Debug, Clone, Copy)]
pub struct QpOptions {
    /// Maximum product of the two collocation dimensions, in 4096..=8192.
    /// The independently shifted verification grid is accounted separately.
    pub max_samples: usize,
    /// Budget in bytes for estimated incremental torus storage, in 1..=512 MiB.
    /// Covers private circuit copies, source bias, sample arrays, Jacobians,
    /// frequency blocks, transform scratch and Newton work. Existing circuit storage,
    /// opaque device/model memory and allocator overhead are outside this estimate.
    pub max_bytes: usize,
}

impl Default for QpOptions {
    fn default() -> Self {
        Self {
            max_samples: 4096,
            max_bytes: MAX_BYTES,
        }
    }
}

// Charge each array before constructing any grid or running DC. A copy of
// the common budget lets verification and Newton reuse the same headroom.
#[derive(Clone, Copy)]
struct Budget {
    used: usize,
    limit: usize,
}

impl Budget {
    fn charge<T>(&mut self, counts: &[usize]) -> Result<()> {
        self.used = counts
            .iter()
            .copied()
            .try_fold(size_of::<T>(), usize::checked_mul)
            .and_then(|bytes| self.used.checked_add(bytes))
            .ok_or_else(|| error("QP HB memory estimate overflow"))?;
        if self.used > self.limit {
            return Err(error(format!(
                "QP HB incremental memory estimate {} bytes exceeds max_bytes {}",
                self.used, self.limit
            )));
        }
        Ok(())
    }

    fn samples(&mut self, points: usize, dim: usize) -> Result<()> {
        // State, flow and charge. Worker batches grow their outer arrays
        // geometrically and temporarily overlap the concatenated result.
        self.charge::<f64>(&[3, points, dim])?;
        self.charge::<Vec<f64>>(&[12, points])
    }

    fn jacobians(&mut self, count: usize, dim: usize, slots: usize) -> Result<()> {
        // The assembly pattern includes the charge/device stencils even
        // where a derivative vanishes at DC. Allow spare row capacity for
        // the unfrozen charge matrix and outer batch growth during merging.
        self.charge::<Jacobian>(&[4, count])?;
        self.charge::<Vec<(usize, f64)>>(&[2, count, dim])?;
        self.charge::<(usize, f64)>(&[4, count, slots])?;
        self.charge::<(usize, f64)>(&[4, count, dim])
    }

    fn private_core(&mut self, core: &Core, copies: usize) -> Result<()> {
        // Arc-backed topology and device payloads stay shared. Vec::clone
        // allocates for its length, including parallel elements in one slot.
        self.charge::<Core>(&[copies])?;
        macro_rules! owned_vectors {
            ($($vec:expr),+ $(,)?) => {$(
                self.charge::<u8>(&[copies, std::mem::size_of_val($vec.as_slice())])?;
            )+};
        }
        owned_vectors!(
            core.tlines,
            core.delay_taps,
            core.wave_rows,
            core.norton_ports,
            core.rf_ports,
            core.current_rows,
            core.kvl,
            core.thermal,
            core.storage_rows,
            core.temperature_rows,
            core.dc_voltage_rows,
            core.gmin_nodes,
            core.ic_nodes,
            core.caps,
            core.shorts,
            core.init,
            core.sens_devices,
            core.resistors,
            core.inductors,
            core.capacitors,
            core.linear_branches,
            core.q.atol,
            core.sources,
            core.diodes,
            core.diode_instances,
            core.bjts,
            core.bjt_phase,
            core.devices,
            core.smooth,
            core.breaks,
            core.groups,
            core.ports,
        );
        for rows in &core.groups {
            owned_vectors!(rows);
        }
        for port in &core.ports {
            owned_vectors!(port.drivers);
        }
        if let Some(crate::linear::Backend::Schur { border, .. }) = &core.port_backend {
            owned_vectors!(border);
        }
        for matrix in [&core.g, &core.q.lin, &core.q.pat] {
            self.charge::<Vec<(usize, f64)>>(&[copies, matrix.dim()])?;
            self.charge::<(usize, f64)>(&[copies, matrix.nnz()])?;
        }
        self.map(&core.origins.unknowns, copies)?;
        self.map(&core.origins.initial, copies)?;
        self.map(&core.switch_branches, copies)?;
        self.map(&core.branches, copies)?;
        self.charge::<(String, usize, usize)>(&[copies, 3, core.names.iter().len()])?;
        for (name, _) in core.names.iter() {
            self.charge::<u8>(&[copies, name.len()])?;
        }
        self.map(&core.named_sources, copies)?;
        for name in core
            .branches
            .keys()
            .chain(core.named_sources.keys())
            .chain(core.sens_devices.iter().map(|(name, _)| name))
        {
            self.charge::<u8>(&[copies, name.len()])?;
        }
        Ok(())
    }

    fn map<K, V>(&mut self, map: &BTreeMap<K, V>, copies: usize) -> Result<()> {
        // Allow spare key/value slots and child pointers in B-tree nodes,
        // including a partially filled root on small circuits.
        if !map.is_empty() {
            self.charge::<(K, V, usize)>(&[copies, 3, map.len().max(4)])?;
        }
        Ok(())
    }

    fn common(
        circuit: &Circuit,
        coarse: usize,
        bands: usize,
        limit: usize,
    ) -> Result<(Self, usize, usize)> {
        let dim = circuit.core.init.len();
        let (slots, workers) = {
            let w = circuit.workspace.lock().unwrap();
            (w.matrix.nnz(), w.workers.min(coarse))
        };
        let mut common = Budget { used: 0, limit };
        // hb_drives reserves one bias value per independent source.
        common.charge::<f64>(&[circuit.core.sources.len()])?;
        // Ordinary workers share their Core. A changed native purity
        // report can require each worker to clone it.
        if !circuit.core.recipes.is_empty() {
            common.private_core(&circuit.core, workers)?;
        }
        // Grid indices/frequencies, drive and solution, and per-band wave storage.
        common.charge::<((i32, i32), f64)>(&[bands])?;
        common.charge::<Z>(&[2, bands, dim])?;
        common.charge::<Vec<Z>>(&[3, bands])?;
        circuit
            .core
            .for_each_delay_stamp(|_, terms| common.charge::<WaveTerm>(&[2, bands, terms.len()]))?;
        common.charge::<WaveTerm>(&[2, bands, 3, circuit.core.bjt_phase.len()])?;
        for channel in circuit.channels.iter() {
            let ports = channel.waves.len();
            common.charge::<WaveTerm>(&[2, bands, ports, ports])?;
        }
        // Per-band complex LU. Bound pivot-dependent L/U fill by dense
        // storage, including geometric growth for dynamically filled columns.
        common.charge::<ComplexGpLu>(&[bands])?;
        common.charge::<(usize, Z)>(&[2, bands, dim, dim])?;
        common.charge::<(usize, Z)>(&[2, bands, slots])?;
        common.charge::<usize>(&[24, bands, dim])?;
        common.charge::<u8>(&[128, bands])?; // diagnostic and column sentinels
        common.charge::<Samples>(&[workers])?;
        common.charge::<f64>(&[12, workers, dim])?; // batch peaks and row scratch
        common.charge::<Circuit>(&[workers])?;
        common.charge::<Workspace>(&[workers])?;
        // Private assembly and projection matrices, their slot maps and base
        // values, plus the terminal-local Jacobian stamps of each worker.
        common.charge::<(usize, f64)>(&[8, workers, slots])?;
        for device in &circuit.core.devices {
            let terminals = device.0.nodes().len();
            common.charge::<f64>(&[4, workers, terminals, terminals])?;
            common.charge::<Option<usize>>(&[3, workers, terminals, terminals])?;
        }
        common.jacobians(workers + 1, dim, slots)?; // bias and in-flight samples

        Ok((common, workers, slots))
    }
}

impl QpOptions {
    pub(super) fn check_grid(
        self,
        circuit: &Circuit,
        lattice: QpLattice,
    ) -> Result<([usize; 2], usize)> {
        if !(4096..=MAX_SAMPLES).contains(&self.max_samples) {
            return Err(HbInputDiagnostic::SampleLimit.error(format!(
                "QP HB max_samples must be in 4096..={MAX_SAMPLES}, got {}",
                self.max_samples
            )));
        }
        if !(1..=MAX_BYTES).contains(&self.max_bytes) {
            return Err(error(
                "QP HB max_bytes must be positive and at most 512 MiB",
            ));
        }
        let size = lattice.grid_size(self.max_samples)?;
        self.check_size(circuit, lattice, size, false)
    }

    pub(super) fn check_size(
        self,
        circuit: &Circuit,
        lattice: QpLattice,
        size: [usize; 2],
        refined: bool,
    ) -> Result<([usize; 2], usize)> {
        let coarse = size[0] * size[1];
        if coarse > self.max_samples {
            return Err(HbInputDiagnostic::SampleLimit.error("QP refinement exceeds sample budget"));
        }
        let ([n1, n2], mixed) = verification_size(size, refined, circuit.needs_fine_hb_grid());
        let fine = n1 * n2;
        let dim = circuit.core.init.len();
        // Each unknown needs one synthesis and two analyses (F and Q).
        // The direct separable DFT sums n1+n2 complex products per point.
        let cost = |mut n: usize| {
            if !mixed {
                return n;
            }
            let mut work = 0;
            for r in [3, 5] {
                while n.is_multiple_of(r) {
                    work += r;
                    n /= r;
                }
            }
            work
        };
        let ops = [fine, cost(n1) + cost(n2), dim, 3]
            .into_iter()
            .try_fold(1usize, usize::checked_mul)
            .ok_or_else(|| error("QP HB odd-DFT operation count overflow"))?;
        if ops > MAX_ODD_DFT_OPS {
            return Err(error(format!(
                "QP HB verification requires {ops} odd-DFT operations, limit {MAX_ODD_DFT_OPS}"
            )));
        }

        let bands = lattice.retained_count();
        let (mut common, workers, slots) = Budget::common(circuit, coarse, bands, self.max_bytes)?;
        // HB keeps one assembly buffer per harmonic and a shared mean
        // Jacobian. Conversion uses bare sideband factors instead.
        common.charge::<Vec<Z>>(&[2, bands])?;
        common.charge::<Z>(&[bands + 1, slots])?;
        // Row offsets, scatter slots and one pair of phase sums per entry.
        common.charge::<usize>(&[dim + 1])?;
        common.charge::<(usize, f64, f64)>(&[slots])?;
        // At most one substitution buffer per worker and retained band.
        common.charge::<Z>(&[workers.min(bands), dim])?;
        // One shared CSC destination per wave term, including repeated slots.
        circuit
            .core
            .for_each_delay_stamp(|_, terms| common.charge::<usize>(&[terms.len()]))?;
        common.charge::<usize>(&[3, circuit.core.bjt_phase.len()])?;
        for channel in circuit.channels.iter() {
            let ports = channel.waves.len();
            common.charge::<usize>(&[ports, ports])?;
        }
        // hb_bias replaces the sources in a private copy before running DC.
        common.private_core(&circuit.core, 1)?;
        let mut verify = common;
        verify.samples(fine, dim)?;
        verify.charge::<Z>(&[fine, dim.min(256)])?;
        verify.charge::<Z>(&[workers, 6, n1.max(n2)])?;
        verify.charge::<Z>(&[3, fine])?; // F, Q and expected forcing
        verify.charge::<Z>(&[3, n1.max(n2)])?; // column, odd roots and input
        verify.charge::<Z>(&[bands])?; // rotations
        verify.charge::<((i32, i32), f64)>(&[bands])?;
        verify.charge::<Vec<Z>>(&[2, bands])?;
        verify.charge::<(Z, Z, f64)>(&[bands, dim])?; // shifted solution and forcing
        if circuit.traits().nonlinear() {
            // Verification can reconstruct coarse inputs while fine samples live.
            verify.charge::<f64>(&[coarse, dim])?;
            verify.charge::<Vec<f64>>(&[coarse])?;
            let mut newton = common;
            newton.samples(coarse, dim)?;
            // Per-worker stencil, plus phase values (including merge slack).
            newton.charge::<(usize, f64, Vec<f64>)>(&[2, workers, slots])?;
            newton.charge::<Vec<usize>>(&[2, workers, dim])?;
            newton.charge::<f64>(&[6, coarse, slots])?;
            newton.charge::<Z>(&[2, coarse, dim.min(256)])?;
            newton.charge::<Z>(&[2, coarse])?;
            // Budget for the widest GMRES restart. Include packed vectors, continuation seeds,
            // trial/residual spectra and the small Hessenberg system.
            let coords = (2 * bands - 1)
                .checked_mul(dim)
                .ok_or_else(|| error("QP HB coordinate count overflow"))?;
            let restart = coords.min(super::super::NEWTON_RESTART);
            let z = if super::linear::VARYING_INVERSE {
                restart
            } else {
                0
            };
            newton.charge::<f64>(&[restart + z + 10, coords])?;
            newton.charge::<f64>(&[restart + 4, restart + 1])?;
            newton.charge::<Z>(&[10, bands, dim])?;
            newton.charge::<Vec<Z>>(&[10, bands])?;
        }
        // Keep the checked ceiling even if the caller changes its worker
        // setting while a private DC/bias circuit is being prepared.
        Ok((size, workers))
    }
}

// Conversion has its own peak after the orbit solve. Fine Jacobians stay
// live during coarse sampling and while extracting the mixing coefficients.
pub(super) fn check_conversion(
    circuit: &Circuit,
    size: [usize; 2],
    retained: usize,
    xf_sources: usize,
) -> Result<usize> {
    let coarse = size.iter().product();
    let fine: usize = verification_size(size, false, false).0.iter().product();
    let signed = 2 * retained - 1;
    let dim = circuit.core.init.len();
    let (mut budget, workers, slots) = Budget::common(circuit, coarse, signed, MAX_BYTES)?;
    // One positive difference per pair, with space for Vec growth.
    budget.charge::<(usize, usize)>(&[signed, signed - 1])?;
    // Each nonzero difference occupies a distinct coarse Fourier bin.
    budget.charge::<(usize, usize, Z, Z)>(&[coarse, slots])?;
    let mut sampling = budget;
    sampling.jacobians(fine + coarse, dim, slots)?;
    sampling.charge::<f64>(&[fine, dim])?; // synthesized states on the larger grid
    sampling.charge::<Vec<f64>>(&[fine])?;
    sampling.charge::<Z>(&[3, fine + coarse])?; // conductance, charge and transform scratch
    budget.charge::<Z>(&[signed, dim])?; // sideband substitution buffers
    budget.charge::<Z>(&[40, signed, dim])?; // restarted GMRES and response
    budget.charge::<Z>(&[signed, xf_sources])?; // one QPXF gain per source and sideband
    if xf_sources > 0 {
        budget.charge::<(crate::XfSource, crate::circuit::lti::XfDrive)>(&[2, xf_sources])?;
        for name in circuit.core.named_sources.keys() {
            budget.charge::<u8>(&[name.len()])?;
        }
    }
    Ok(workers)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn budget_rejects_multiplication_and_addition_overflow() {
        let mut budget = Budget {
            used: 0,
            limit: usize::MAX,
        };
        assert!(budget.charge::<Z>(&[usize::MAX, 2]).is_err());
        budget.charge::<u8>(&[usize::MAX]).unwrap();
        assert!(budget.charge::<u8>(&[1]).is_err());
    }
}
