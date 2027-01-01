//! Two independent source phases on a rectangular collocation torus.
use super::{
    add_waves, fft, is_fatal_osdi_error, phase, policy::AcPeaks, resize_rows, sample_grid, Blocks,
    Circuit, DcTerms, HbDevices, HbInputDiagnostic, Jacobian, Matrix, NewtonSample, PhaseGrid,
    SampleMode, Simulator, Spectrum, TransformBuffers, WaveTerm, Z,
};
use crate::circuit::{finite_sample, Equation, EvalMode, FlowRequest};
#[cfg(test)]
use crate::sparse_lu::SparseLuBackend;
use crate::{error, Node, Result};
use std::f64::consts::TAU;

#[path = "qp_certificate.rs"]
mod certificate;
#[path = "qp_fft.rs"]
mod mixed;
pub use certificate::{qp_zero_drive_iip3, CertifiedQp};
#[path = "qp_linear.rs"]
mod linear;
use linear::Stamps;
#[path = "qp_conversion.rs"]
mod conversion;
#[path = "qp_limits.rs"]
mod limits;
pub use limits::QpOptions;

const LEGACY_SAMPLES: usize = 1024;

// A bad bin or refinement must survive every subsequent finite sample
// until the IMD3 residual check. f64::max would discard a lone NaN.
fn worst_residual(worst: f64, value: f64) -> f64 {
    if !value.is_finite() || !worst.is_finite() {
        f64::NAN
    } else if value > worst {
        value
    } else {
        worst
    }
}

/// Truncation in the integer Fourier indices of the two source phases.
#[derive(Debug, Clone, Copy)]
pub enum QpLattice {
    /// Keep |k1| + |k2| <= order.
    Diamond { order: usize },
    /// Keep |k1| <= k1_max and |k2| <= k2_max.
    Box { k1_max: usize, k2_max: usize },
}

impl QpLattice {
    fn orders(self) -> [usize; 2] {
        match self {
            Self::Diamond { order } => [order; 2],
            Self::Box { k1_max, k2_max } => [k1_max, k2_max],
        }
    }

    fn grid_size(self, max_samples: usize) -> Result<[usize; 2]> {
        let orders = self.orders();
        // Bound both axes before arithmetic. More than 4*K points keeps
        // cubic products through 3*K off the retained endpoints.
        if orders.iter().any(|k| !(1..=1024).contains(k)) {
            return Err(HbInputDiagnostic::InvalidHarmonics.error(format!(
                "QP HB requires positive bounded lattice orders in 1..=1024, got {orders:?}"
            )));
        }
        let size = orders.map(|k| (4 * k + 1).next_power_of_two());
        if size[0] * size[1] > max_samples {
            return Err(HbInputDiagnostic::SampleLimit.error(format!(
                "QP HB initial torus exceeds {max_samples} samples for orders {orders:?}"
            )));
        }
        Ok(size)
    }

    // DC and one representative of each conjugate pair. grid_size has
    // already bounded both orders when sizing storage or enumerating bins.
    fn retained_count(self) -> usize {
        let [a, b] = self.orders();
        match self {
            Self::Diamond { .. } => 1 + a * (a + 1),
            Self::Box { .. } => 1 + a + b + 2 * a * b,
        }
    }
}

// A behavioral law can be active only near a joint peak, with zero
// tangent everywhere on the Newton grid. Check both phases independently
// at >128 points per turn (covering radius <0.035 radians on the torus).
// Use the odd mixed-radix transform for the larger grid. The workspace
// and transform budgets must use exactly the same shape as verification.
fn verification_size(size: [usize; 2], refined: bool, behavioral: bool) -> ([usize; 2], bool) {
    if behavioral || refined {
        let minimum = if behavioral { 64 } else { 0 };
        (mixed::smooth_size(size.map(|n| n.max(minimum))), true)
    } else {
        (size.map(|n| 2 * n + 1), false)
    }
}

/// Normalized Fourier coefficients referred to the sources' time origin.
#[derive(Debug, Clone)]
pub struct QpHarmonicBalance {
    pub frequencies_hz: [f64; 2],
    pub fft_size: [usize; 2],
    /// Largest normalized residual over all rows and bins of the independently
    /// shifted odd verification grid, after allowing for sampling roundoff. DC uses
    /// the row's bias scale. AC uses its retained signal and drive scales.
    pub truncation_defect: f64,
    /// DC first, then lexicographic (k1, k2) with k1 > 0 or k1 = 0, k2 > 0.
    /// The physical frequency k1*f1 + k2*f2 of a stored bin can be negative.
    pub indices: Vec<(i32, i32)>,
    /// Indexed by position in `indices`, then MNA unknown. A real sinusoid
    /// with peak amplitude A has coefficient magnitude A/2.
    pub harmonics: Vec<Vec<Z>>,
}

impl QpHarmonicBalance {
    /// Look up either member of a conjugate pair in the retained lattice.
    pub fn coefficient(&self, k1: i32, k2: i32, node: Node) -> Option<Z> {
        let conjugate = (k1, k2) < (0, 0);
        let key = if conjugate {
            (k1.checked_neg()?, k2.checked_neg()?)
        } else {
            (k1, k2)
        };
        let i = self.indices.binary_search(&key).ok()?;
        let z = *self.harmonics.get(i)?.get(node.0)?;
        Some(if conjugate { z.conj() } else { z })
    }
}

#[derive(Clone)]
pub(super) struct Torus {
    workers: usize,
    refined: bool,
    pub(super) size: [usize; 2],
    indices: Vec<(i32, i32)>,
    omega: Vec<f64>,
}

impl Torus {
    fn new(f1: f64, f2: f64, lattice: QpLattice) -> Result<Self> {
        Self::from_size(f1, f2, lattice, lattice.grid_size(LEGACY_SAMPLES)?)
    }

    fn from_size(f1: f64, f2: f64, lattice: QpLattice, size: [usize; 2]) -> Result<Self> {
        if [f1, f2].iter().any(|f| !f.is_finite() || *f <= 0.) {
            return Err(HbInputDiagnostic::InvalidFrequency.error(format!(
                "QP HB requires two finite positive frequencies, got f1={f1} Hz and f2={f2} Hz"
            )));
        }
        // The odd verification grid covers signed indices through +/-N on
        // each axis. Its positive corner bounds every frequency we use.
        if !(TAU * (size[0] as f64).mul_add(f1, size[1] as f64 * f2)).is_finite() {
            return Err(HbInputDiagnostic::InvalidFrequency.error(format!(
                "QP HB frequency grid overflow at f1={f1:e} Hz and f2={f2:e} Hz"
            )));
        }
        let [k1, k2] = lattice.orders().map(|k| k as i32);
        // A collision in the full signed lattice has a nonzero difference
        // vector in L-L. Check the box or diamond of differences, including
        // aliases between a stored bin and the conjugate of another.
        for a in 0..=2 * k1 {
            for b in 0..=2 * k2 {
                if (a, b) == (0, 0)
                    || matches!(lattice, QpLattice::Diamond { .. }) && a + b > 2 * k1
                {
                    continue;
                }
                let (u, v) = (f64::from(a) * f1, f64::from(b) * f2);
                if (u - v).abs() <= 64. * f64::EPSILON * u.max(v).max(f1).max(f2) {
                    return Err(error(format!(
                        "commensurate QP HB tones: {a}*f1 and {b}*f2 overlap"
                    )));
                }
            }
        }
        let bands = lattice.retained_count();
        let mut indices = Vec::with_capacity(bands);
        let mut omega = Vec::with_capacity(bands);
        for a in 0..=k1 {
            for b in (if a == 0 { 0 } else { -k2 })..=k2 {
                if matches!(lattice, QpLattice::Diamond { .. }) && a + b.abs() > k1 {
                    continue;
                }
                indices.push((a, b));
                let w = TAU * f64::from(a).mul_add(f1, f64::from(b) * f2);
                omega.push(w);
            }
        }
        Ok(Self {
            size,
            workers: 1,
            refined: false,
            indices,
            omega,
        })
    }

    fn verification_grid(&self, behavioral: bool) -> Self {
        let mut grid = self.clone();
        (grid.size, grid.refined) = verification_size(self.size, self.refined, behavioral);
        grid
    }

    pub(super) fn rotation(&self, (a, b): (i32, i32)) -> Z {
        let [n1, n2] = self.size;
        phase(
            TAU * (f64::from(a) * std::f64::consts::FRAC_1_SQRT_2 / n1 as f64
                + f64::from(b) / (3_f64.sqrt() * n2 as f64)),
        )
    }

    // The second phase is contiguous. Transform complete rows followed by
    // complete columns in a fixed order for both synthesis and analysis.
    pub(super) fn transform(&self, bins: &mut [Z], synthesis: bool) {
        self.transform_into(bins, synthesis, &mut Vec::new(), &mut self.plans(synthesis));
    }

    fn plans(&self, synthesis: bool) -> [Option<mixed::OddFft>; 2] {
        self.size.map(|n| {
            (self.refined && !n.is_power_of_two()).then(|| mixed::OddFft::new(n, synthesis))
        })
    }

    fn transform_into(
        &self,
        bins: &mut [Z],
        synthesis: bool,
        col: &mut Vec<Z>,
        [cols, rows]: &mut [Option<mixed::OddFft>; 2],
    ) {
        let [n1, n2] = self.size;
        // The direct odd DFT starts every sum at +0, even for signed zero
        // input. Radix-two and mixed-radix butterflies must still run.
        let direct = !self.refined && !n2.is_power_of_two();
        if direct && bins.iter().all(|&v| v == Z::default()) {
            bins.fill(Z::default());
            return;
        }
        for row in bins.chunks_exact_mut(n2) {
            if let Some(plan) = rows {
                plan.apply(row);
            } else if direct && synthesis && row.iter().all(|&v| v == Z::default()) {
                row.fill(Z::default());
            } else {
                fft(row, synthesis);
            }
        }
        if n1.is_power_of_two() && super::fft::columns(bins, n2, synthesis) {
            return;
        }
        col.resize(n1, Z::default());
        for j in 0..n2 {
            for (v, row) in col.iter_mut().zip(bins.chunks_exact(n2)) {
                *v = row[j];
            }
            if let Some(plan) = cols {
                plan.apply(col);
            } else {
                fft(col, synthesis);
            }
            for (row, &v) in bins.chunks_exact_mut(n2).zip(col.iter()) {
                row[j] = v;
            }
        }
    }

    pub(super) fn slot(&self, a: i32, b: i32) -> usize {
        let [n1, n2] = self.size;
        a.rem_euclid(n1 as i32) as usize * n2 + b.rem_euclid(n2 as i32) as usize
    }

    pub(super) fn synthesize(&self, x: &[Vec<Z>]) -> Vec<Vec<f64>> {
        let mut states = self.synthesize_ac(x);
        Self::add_bias(&mut states, &x[0]);
        states
    }

    fn add_bias(states: &mut [Vec<f64>], dc: &[Z]) {
        for state in states {
            for (v, bias) in state.iter_mut().zip(dc) {
                *v += bias.re;
            }
        }
    }

    fn synthesize_ac(&self, x: &[Vec<Z>]) -> Vec<Vec<f64>> {
        let mut grid = PhaseGrid::default();
        self.synthesize_ac_into(x, &mut grid);
        grid.states
    }

    fn synthesize_ac_into(&self, x: &[Vec<Z>], grid: &mut PhaseGrid) {
        let count = self.size.iter().product();
        resize_rows(&mut grid.states, count, x[0].len());
        let tile = grid.bins.tile.get_or_insert_with(|| {
            if self.workers == 1 {
                super::pac::GridTransform::single()
            } else {
                super::pac::GridTransform::new(self.workers)
            }
        });
        tile.run(
            x[0].len(),
            count,
            |row, bins| {
                bins.fill(Z::default());
                for (&(a, b), block) in self.indices[1..].iter().zip(&x[1..]) {
                    bins[self.slot(a, b)] = block[row];
                    bins[self.slot(-a, -b)] = block[row].conj();
                }
                self.transform(bins, true);
                Ok(())
            },
            |row, bins, ()| {
                for (sample, v) in grid.states.iter_mut().zip(bins) {
                    sample[row] = v.re;
                }
            },
        )
        .expect("bounded QP synthesis tile");
    }

    // Hold the other phase fixed. A mixed sideband is also a resolved
    // response to the tone, even when its fundamental is zero by symmetry.
    fn check_inputs(
        &self,
        x: &[Vec<Z>],
        states: &[Vec<f64>],
        inputs: &[usize],
        tones: &[(usize, usize)],
        system: &QpSystem,
    ) -> Result<()> {
        let n2 = self.size[1];
        // Compare the missed device current with the same bands of each row.
        // A weak tone can need resolution beside a strong one.
        let negligible = |row, bands: std::ops::Range<usize>| {
            let bands = bands.map(|i| (self.omega[i], x[i].as_slice()));
            system.workers[0]
                .hb_input_negligible(row, states, bands, |row| {
                    tones
                        .iter()
                        .any(|&(_, i)| system.drive[i][row] != Z::default())
                })
                .unwrap_or(false)
        };
        for &row in inputs {
            if x[1..].iter().any(|band| band[row] != Z::default())
                && states.iter().all(|s| s[row] == states[0][row])
                && !negligible(row, 1..x.len())
            {
                return Err(error(format!(
                    "QP HB retained AC rounds to a constant at nonlinear device input {row}"
                )));
            }
            for &(axis, i) in tones {
                if x[i][row] != Z::default()
                    && states.iter().enumerate().all(|(k, s)| {
                        let reference = if axis == 0 { k % n2 } else { k - k % n2 };
                        s[row] == states[reference][row]
                    })
                    && !negligible(row, i..i + 1)
                {
                    return Err(error(format!("QP HB retained AC rounds away at nonlinear device input {row} for tone {:?}", self.indices[i])));
                }
            }
        }
        Ok(())
    }

    fn row_spectra(
        &self,
        row: usize,
        flow: &[Vec<f64>],
        charge: &[Vec<f64>],
        bins: &mut TransformBuffers,
        plans: &mut [Option<mixed::OddFft>; 2],
    ) {
        bins.f.clear();
        bins.f.extend(flow.iter().map(|s| Z::new(s[row], 0.)));
        bins.q.clear();
        bins.q
            .extend(charge.iter().map(|s| Z::new(s[row] - charge[0][row], 0.)));
        self.transform_into(&mut bins.f, false, &mut bins.column, plans);
        self.transform_into(&mut bins.q, false, &mut bins.column, plans);
    }

    // Linear AC rows are overwritten by the exact frequency-domain stamp.
    // Follow only the DC path of the bit-reversed FFT, including its -0
    // twiddle and the separate scaling at the end of each axis.
    fn dc_only(&self, bins: &mut [Z]) {
        fn dc(values: &mut [Z]) -> Z {
            debug_assert!(values.len().is_power_of_two());
            let mut half = values.len() / 2;
            while half != 0 {
                let (lo, hi) = values.split_at_mut(half);
                for (a, &b) in lo.iter_mut().zip(hi.iter()) {
                    *a += Z::new(1., -0.) * b;
                }
                half /= 2;
            }
            values[0] * (1. / values.len() as f64)
        }
        let [n1, n2] = self.size;
        for i in 0..n1 {
            bins[i] = dc(&mut bins[i * n2..][..n2]);
        }
        bins[0] = dc(&mut bins[..n1]);
    }

    fn balance_into(
        &self,
        flow: &[Vec<f64>],
        charge: &[Vec<f64>],
        linear: &[bool],
        bins: &mut TransformBuffers,
        r: &mut Spectrum,
    ) {
        resize_rows(r, self.indices.len(), flow[0].len());
        let count = flow.len();
        let tile = bins
            .tile
            .get_or_insert_with(|| super::pac::GridTransform::new(self.workers));
        tile.run(
            flow[0].len(),
            2 * count,
            |row, storage| {
                let (f, q) = storage.split_at_mut(count);
                for (z, s) in f.iter_mut().zip(flow) {
                    *z = Z::new(s[row], 0.);
                }
                for (z, s) in q.iter_mut().zip(charge) {
                    *z = Z::new(s[row] - charge[0][row], 0.);
                }
                for field in [f, q] {
                    if linear[row] {
                        self.dc_only(field);
                    } else {
                        self.transform(field, false);
                    }
                }
                Ok(())
            },
            |row, storage, ()| {
                let (f, q) = storage.split_at(count);
                if linear[row] {
                    r[0][row] = f[0] + Z::new(0., self.omega[0]) * q[0];
                    return;
                }
                for ((block, &(a, b)), &w) in r.iter_mut().zip(&self.indices).zip(&self.omega) {
                    let slot = self.slot(a, b);
                    block[row] = f[slot] + Z::new(0., w) * q[slot];
                }
            },
        )
        .expect("bounded QP analysis tile");
    }
}

// All retained bins share the MNA pattern and ordered wave coordinates.
// Only the gains depend on frequency. Resolve the CSC positions once per
// solve, keeping duplicate stamps separate to preserve addition order.
struct QpPreconditioner {
    waves: Vec<Vec<WaveTerm>>,
    wave_slots: Vec<usize>,
}

impl QpPreconditioner {
    fn prepare(blocks: &Blocks, waves: Vec<Vec<WaveTerm>>) -> Result<Self> {
        if waves.is_empty() || waves.len() != blocks.factors.len() {
            return Err(error("QP HB preconditioner band count mismatch"));
        }
        let dc = &waves[0];
        let mut wave_slots = Vec::with_capacity(dc.len());
        for &(row, col, _) in dc {
            wave_slots.push(super::wave_slot(&blocks.pattern, row, col)?);
        }
        for band in &waves[1..] {
            let coordinates = |&(row, col, _): &WaveTerm| (row, col);
            if band.iter().map(coordinates).ne(dc.iter().map(coordinates)) {
                return Err(error("QP HB preconditioner wave pattern mismatch"));
            }
        }
        Ok(Self { waves, wave_slots })
    }

    fn factor(
        &self,
        blocks: &mut Blocks,
        workers: usize,
        grid: &Torus,
        jacobians: &[Jacobian],
    ) -> Result<()> {
        // Use the signed mixing frequency, including for negative-frequency
        // representatives of conjugate pairs and zero charge entries.
        blocks.factor_with(
            workers,
            jacobians,
            |i| grid.omega[i],
            |_, i, values| {
                for (&slot, &(_, _, gain)) in self.wave_slots.iter().zip(&self.waves[i]) {
                    values[slot] += gain;
                }
                Ok(())
            },
        )
    }
}

struct QpSystem {
    dc_jacobian: Jacobian,
    offset: Vec<f64>,
    devices: HbDevices,
    workers: Vec<Circuit>,
    grid: Torus,
    drive: Spectrum,
    preconditioner: QpPreconditioner,
}

// A worker owns its native arenas and evaluates a contiguous range of phase
// pairs. Only maxima are reduced across workers. FFTs and Jacobian averages
// always consume samples in the same lexicographic order.
#[derive(Default)]
struct Samples {
    state: Vec<f64>,
    bias: Vec<f64>,
    jacobians: Stamps,
    peak_f: Vec<f64>,
    peak_q: Vec<f64>,
    ac_scale: Vec<f64>,
    reference: Vec<f64>,
}

impl Samples {
    fn push(
        &mut self,
        circuit: &Circuit,
        signal: &[f64],
        mode: SampleMode,
        ac: Option<&[(f64, f64)]>,
        dc: &Jacobian,
        (f, q): (&mut Vec<f64>, &mut Vec<f64>),
    ) -> Result<()> {
        if signal.iter().any(|x| !x.is_finite()) {
            return Err(error("non-finite HB phase state"));
        }
        // Form C_lin*(s - dc) before adding the bias to device inputs.
        // Subtracting it afterwards cannot recover a sub-ulp sideband.
        self.state.clear();
        self.state
            .extend(signal.iter().zip(&self.bias).map(|(v, dc)| v + dc));
        let s = self.state.as_slice();
        if s.iter().any(|x| !x.is_finite()) {
            return Err(error("non-finite QP HB bias"));
        }
        q.clear();
        q.extend(circuit.core.q.lin.product_rows(signal));
        let mut workspace = circuit.workspace.lock().unwrap();
        let w = &mut *workspace;
        {
            if let Some(native) = &mut w.native {
                native.eval(0., s, EvalMode::SAMPLE, circuit.core.gmin, false)?;
            }
            let scratch = &mut w.newton_scratch.flow;
            let request = Some(FlowRequest::QpAc(signal, q));
            if scratch.scale.is_empty() {
                // Seed a fresh phase worker with the two owned output rows.
                (*f, scratch.scale, _) =
                    circuit.physical_flow(0., s, DcTerms::CLEAN, true, w.native.as_ref(), request);
            } else {
                std::mem::swap(f, &mut scratch.r);
                circuit.physical_flow_into(
                    0.,
                    s,
                    DcTerms::CLEAN,
                    true,
                    w.native.as_ref(),
                    request,
                    scratch,
                );
                std::mem::swap(f, &mut scratch.r);
            }
            if let Some(native) = &w.native {
                for (value, device) in q.iter_mut().zip(&native.q) {
                    *value += device;
                }
            }
            finite_sample(&*q)?;
            for (i, &value) in scratch.scale.iter().enumerate() {
                self.peak_f[i] = self.peak_f[i].max(value);
                self.peak_q[i] = self.peak_q[i].max(q[i].abs());
            }
        }
        if mode != SampleMode::LineSearch {
            // Same raw transient stamp as transient_jacobians. Consume G
            // under the worker lock and borrow C when charge is linear.
            let charge;
            let (g, c) = if circuit.traits().nonlinear() {
                w.mode = EvalMode::SAMPLE;
                w.stamp(circuit, 0., s, Equation::Dc(DcTerms::CLEAN));
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                let c = if w.native.is_none() && !circuit.traits().nl_charge {
                    &circuit.transient_charge().lin
                } else {
                    charge = circuit.total_capacitance(
                        0.,
                        s,
                        w.native.as_mut(),
                        Some(&w.prepared),
                        &[],
                        &mut w.newton_scratch.flow,
                    );
                    &charge
                };
                (&w.matrix, c)
            } else {
                (&dc.0, &dc.1)
            };
            // Bound sample roundoff using the same split. In particular
            // |C_lin * dc| must not set the Newton floor for mixing products.
            let magnitude = |i, entries: &[(usize, f64)], linear: &super::Matrix| {
                entries
                    .iter()
                    .map(|&(j, v)| {
                        let a = linear.get(i, j);
                        (a * signal[j]).abs() + ((v - a) * s[j]).abs()
                    })
                    .sum::<f64>()
            };
            for i in 0..s.len() {
                self.peak_f[i] = self.peak_f[i].max(magnitude(i, g.row(i), &circuit.core.g));
                self.peak_q[i] = self.peak_q[i].max(magnitude(i, c.row(i), &circuit.core.q.lin));
                if let Some(&reference) = self.reference.get(i).filter(|&&v| v > 0.) {
                    // One epsilon of the model's internal charge, in units
                    // of the 32 epsilon that multiply every peak.
                    let lin = &circuit.core.q.lin;
                    let norm: f64 = c
                        .row(i)
                        .iter()
                        .map(|&(j, v)| (v - lin.get(i, j)).abs())
                        .sum();
                    self.peak_q[i] = self.peak_q[i].max(norm * reference / 32.);
                }
                if let Some(ac) = ac {
                    let flow: f64 = g.row(i).iter().map(|&(j, v)| v.abs() * ac[j].0).sum();
                    let charge: f64 = c.row(i).iter().map(|&(j, v)| v.abs() * ac[j].1).sum();
                    self.ac_scale[i] = self.ac_scale[i].max(flow + charge);
                }
            }
            if mode == SampleMode::Newton {
                self.jacobians.push(g, c)?;
            }
        }
        Ok(())
    }
}

#[derive(Default)]
struct SampleScratch {
    batches: Vec<Samples>,
    forcing: Vec<(Z, f64)>,
    branches: Vec<f64>,
    residual: Spectrum,
}

impl QpSystem {
    fn sample<'a>(
        &self,
        grid: &mut PhaseGrid,
        dc: &[Z],
        mode: SampleMode,
        ac: Option<&[(f64, f64)]>,
        batches: &'a mut Vec<Samples>,
    ) -> Result<&'a mut Samples> {
        batches.resize_with(self.workers.len(), Samples::default);
        let reference = self.workers[0].hb_charge_references();
        for batch in &mut *batches {
            batch.reference.clone_from(&reference);
            for peaks in [&mut batch.peak_f, &mut batch.peak_q, &mut batch.ac_scale] {
                peaks.clear();
                peaks.resize(dc.len(), 0.);
            }
            batch.bias.clear();
            batch
                .bias
                .extend(dc.iter().zip(&self.offset).map(|(z, offset)| z.re - offset));
            if mode == SampleMode::Newton {
                batch.jacobians.reset(&self.dc_jacobian);
            }
        }
        grid.visit(
            &self.workers,
            batches.iter_mut(),
            |worker, batch, state, f, q| {
                batch.push(worker, state, mode, ac, &self.dc_jacobian, (f, q))
            },
        )?;
        let (samples, rest) = batches.split_first_mut().unwrap();
        for other in rest {
            if mode == SampleMode::Newton {
                samples.jacobians.merge(&mut other.jacobians);
            }
            for (a, b) in [
                (&mut samples.peak_f, &other.peak_f),
                (&mut samples.peak_q, &other.peak_q),
                (&mut samples.ac_scale, &other.ac_scale),
            ] {
                for (x, &y) in a.iter_mut().zip(b) {
                    *x = x.max(y);
                }
            }
        }
        Ok(samples)
    }

    fn forcing(&self, i: usize, x: &[Z], gain: f64, rhs: &mut Vec<(Z, f64)>) {
        super::harmonic_rhs(&self.drive[i], &self.preconditioner.waves[i], x, gain, rhs);
        if i == 0 {
            for (row, (value, scale)) in rhs.iter_mut().enumerate() {
                // Retain the DC roundoff scale even when large terms cancel.
                let mut flow = 0.;
                for &(j, g) in self.dc_jacobian.0.row(row) {
                    let term = g * self.offset[j];
                    flow += term;
                    *scale += term.abs();
                }
                value.re -= flow;
            }
            // Linear branches also omit the remaining bias at nonlinear
            // terminals. Restore it only at DC, without device tangents.
            let circuit = &self.workers[0];
            for row in 0..x.len() {
                if let Some((value, scale)) = rhs.get_mut(circuit.residual_row(Node(row)).0) {
                    for &(j, g) in circuit.core.g.row(row) {
                        let term = g * (x[j].re - self.offset[j]);
                        value.re -= term;
                        *scale += term.abs();
                    }
                }
            }
        }
    }

    fn is_tone(&self, i: usize) -> bool {
        matches!(self.grid.indices[i], (1, 0) | (0, 1))
    }

    fn check_ac_row(&self, i: usize, row: usize) -> bool {
        i != 0 && (self.devices.linear_rows[row] || self.drive[i][row] != Z::default())
    }

    // Roundoff from other bands in this row's own Jacobian products.
    fn coupled_norms(&self, x: &[Vec<Z>]) -> Vec<(f64, f64)> {
        let peaks = AcPeaks::new(&x[1..]);
        let norm = |m: &Matrix, row| peaks.row_norm(m.row(row));
        let (g, c) = &self.dc_jacobian;
        self.devices
            .linear_rows
            .iter()
            .enumerate()
            .map(|(row, &linear)| {
                if linear {
                    (norm(g, row), norm(c, row))
                } else {
                    (0., 0.)
                }
            })
            .collect()
    }

    // A sampled sum of DC and AC may have lost the entire drive to rounding.
    // For a structurally linear row evaluate its local F + jwQ directly.
    // Nonlinear rows must resolve the forced coefficient on the sample grid.
    // A matched termination cancels its port conductance in the assembled
    // matrix and leaves only a zero wave, so scale by the branch currents.
    fn ac_balance(
        &self,
        i: usize,
        row: usize,
        x: &[Z],
        local: Z,
        rhs: (Z, f64),
        branches: f64,
    ) -> Result<(Z, f64)> {
        let (residual, scale) = if self.devices.linear_rows[row] {
            let (residual, scale) =
                super::linear_harmonic_balance(&self.dc_jacobian, row, self.grid.omega[i], x, rhs);
            (residual, scale.max(branches))
        } else {
            (local - rhs.0, rhs.1 + local.abs())
        };
        if !residual.is_finite() || !scale.is_finite() {
            return Err(error("non-finite QP HB forced residual"));
        }
        Ok((residual, scale))
    }

    fn solve_nonlinear(&self, dc: Spectrum, blocks: &mut Blocks) -> Result<Spectrum> {
        match self.continue_drive(dc.clone(), blocks, |a| [a, a]) {
            Ok(x) => Ok(x),
            Err(e) if is_fatal_osdi_error(&e) => Err(e),
            Err(_) => {
                let pump = self.continue_drive(dc, blocks, |a| [a, 0.])?;
                self.continue_drive(pump, blocks, |a| [1., a])
            }
        }
    }

    fn verify(&self, x: &[Vec<Z>], hz: [f64; 2]) -> Result<(f64, f64)> {
        let behavioral = self.workers[0].needs_fine_hb_grid();
        let fine = self.grid.verification_grid(behavioral);
        let [n1, n2] = fine.size;
        let mut shifted = x.to_vec();
        let forcing: Vec<_> = x
            .iter()
            .enumerate()
            .map(|(i, block)| {
                let mut rhs = Vec::new();
                self.forcing(i, block, 1., &mut rhs);
                rhs
            })
            .collect();
        let branches: Vec<_> = x
            .iter()
            .map(|block| {
                let mut scale = vec![0.; block.len()];
                self.workers[0].add_linear_branch_magnitudes(block, &mut scale);
                scale
            })
            .collect();
        let coupled = self.coupled_norms(x);
        let mut ac = vec![(0_f64, 0_f64); x[0].len()];
        let mut wave_scale = vec![0_f64; ac.len()];
        let rotations: Vec<_> = fine.indices.iter().map(|&key| fine.rotation(key)).collect();
        for (i, &rotation) in rotations.iter().enumerate() {
            for j in 0..ac.len() {
                shifted[i][j] = x[i][j] * rotation;
                if i != 0 {
                    let mag = x[i][j].abs();
                    ac[j].0 = ac[j].0.max(mag);
                    ac[j].1 = ac[j].1.max(fine.omega[i].abs() * mag);
                    wave_scale[j] = wave_scale[j].max(forcing[i][j].1);
                }
            }
        }
        let mut grid = PhaseGrid::default();
        fine.synthesize_ac_into(&shifted, &mut grid);
        // Release the synthesis tile before streaming the verification spectra.
        grid.bins.tile = None;
        let mut batches = Vec::new();
        let s = self.sample(
            &mut grid,
            &shifted[0],
            SampleMode::Verify,
            Some(&ac),
            &mut batches,
        )?;
        let states = &mut grid.states;
        let signed = |j: usize, n: usize| {
            if j <= n / 2 {
                j as i32
            } else {
                j as i32 - n as i32
            }
        };
        let circuit = &self.workers[0];
        let rtol = circuit.hb_truncation_rtol();
        let mut peak = 0_f64;
        let mut checked_peak = 0_f64;
        let mut residual_inf = 0_f64;
        let mut worst = (0, 0, 0);
        // Reuse the released synthesis tile's allowance (one spectrum per
        // unknown, capped at 256) plus the original pair of streaming buffers
        // for independent F/Q pairs and a shared real frequency table.
        let lanes = fine.workers.min(ac.len().clamp(1, 256).div_ceil(2));
        let omega: Vec<_> = (0..n1 * n2)
            .map(|slot| {
                let (a, b) = (signed(slot / n2, n1), signed(slot % n2, n2));
                TAU * f64::from(a).mul_add(hz[0], f64::from(b) * hz[1])
            })
            .collect();
        let mut spectra: Vec<_> = (0..lanes)
            .map(|_| (TransformBuffers::default(), fine.plans(false)))
            .collect();
        let mut expected = vec![Z::default(); n1 * n2];
        for row in 0..ac.len() {
            if row % lanes == 0 {
                let batch = &mut spectra[..lanes.min(ac.len() - row)];
                crate::linear::parallel(batch, lanes, 1, |i, (bins, plans)| {
                    fine.row_spectra(row + i, &grid.flow, &grid.charge, bins, plans);
                    Ok(())
                })?;
            }
            let bins = &spectra[row % lanes].0;
            let (f, q) = (&bins.f, &bins.q);
            // A matched row has no assembled conductance to set its scale.
            let branch_scale = branches[1..].iter().map(|b| b[row]).fold(0., f64::max);
            let ac_scale = s.ac_scale[row].max(branch_scale) + wave_scale[row];
            let ac_budget = circuit.hb_ac_truncation_scale(row, ac_scale);
            for (i, &(a, b)) in fine.indices.iter().enumerate() {
                let slot = fine.slot(a, b);
                let rhs = forcing[i][row].0 * rotations[i];
                expected[slot] = rhs;
                expected[fine.slot(-a, -b)] = rhs.conj();
                // Measure the retained equations on the independent phase
                // grid before scaling or subtracting the roundoff floor.
                let local = f[slot] + Z::new(0., fine.omega[i]) * q[slot];
                residual_inf = worst_residual(residual_inf, (local - rhs).abs());
                if !self.check_ac_row(i, row) {
                    continue;
                }
                let (r, scale) = self.ac_balance(
                    i,
                    row,
                    &x[i],
                    local * rotations[i].conj(),
                    forcing[i][row],
                    branches[i][row],
                )?;
                // Unforced bins can vanish by symmetry. Normalize those
                // against the same AC row scale as the shifted-grid check.
                let scale = if self.is_tone(i) || self.drive[i][row] != Z::default() {
                    scale
                } else {
                    ac_scale
                };
                let (flow, charge) = coupled[row];
                let floor = 32. * f64::EPSILON * (flow + self.grid.omega[i].abs() * charge);
                let defect = if scale == 0. {
                    0.
                } else {
                    (r.abs() - floor).max(0.) / scale
                };
                peak = peak.max(defect);
                if defect > checked_peak {
                    checked_peak = defect;
                    worst = (a, b, row);
                }
            }
            let mut ac_energy = 0.;
            for (slot, (&rhs, &w)) in expected.iter().zip(&omega).enumerate() {
                let residual = (f[slot] + Z::new(0., w) * q[slot] - rhs).abs();
                // The AC normalization is independent of DC bias and of the
                // omitted bin's frequency. Only the arithmetic floor grows
                // with |w| when differentiating sampled charge.
                let scale = if slot == 0 {
                    s.peak_f[row] + forcing[0][row].1
                } else {
                    ac_scale
                };
                let floor = 32.
                    * f64::EPSILON
                    * if slot == 0 {
                        scale
                    } else {
                        (s.peak_f[row] + w.abs() * s.peak_q[row] + rhs.abs())
                            .max(coupled[row].0 + w.abs() * coupled[row].1)
                    };
                if !residual.is_finite() || !scale.is_finite() || !floor.is_finite() {
                    return Err(error("non-finite QP HB verification"));
                }
                // Report the measured defect independently of the deck's
                // absolute allowance. DC keeps its original bias scale.
                let excess = (residual - floor).max(0.);
                peak = peak.max(excess / scale.max(f64::MIN_POSITIVE));
                let budget = if slot == 0 { scale } else { ac_budget };
                let defect = excess / budget.max(f64::MIN_POSITIVE);
                if behavioral && slot != 0 && !self.devices.linear_rows[row] {
                    ac_energy += defect * defect;
                }
                if defect > checked_peak {
                    checked_peak = defect;
                    worst = (signed(slot / n2, n1), signed(slot % n2, n2), row);
                }
            }
            // A steep, short pulse raises the peak Jacobian scale while
            // spreading its error over many individually small coefficients.
            // Parseval gives the RMS residual from the signed AC bins, after
            // subtracting the same per-bin roundoff floor as the peak test.
            if ac_energy > rtol * rtol && checked_peak <= rtol {
                return Err(error(format!(
                    "QP HB truncation defect {:e} exceeds {rtol:e} (AC RMS in row {row}), {}",
                    ac_energy.sqrt(),
                    circuit.hb_truncation_hint()
                )));
            }
        }
        if checked_peak > rtol {
            return Err(error(format!(
                "QP HB truncation defect {checked_peak:e} exceeds {rtol:e} at (k1,k2,row)={worst:?}, {}",
                circuit.hb_truncation_hint()
            )));
        }
        if !self.devices.nonlinear_inputs.is_empty() {
            let driven: Vec<_> = [(1, 0), (0, 1)]
                .map(|key| self.grid.indices.binary_search(&key).unwrap())
                .into_iter()
                .enumerate()
                .filter(|&(_, i)| self.drive[i].iter().any(|&z| z != Z::default()))
                .collect();
            let inputs = &self.devices.nonlinear_inputs;
            Torus::add_bias(states, &shifted[0]);
            fine.check_inputs(&shifted, states, inputs, &driven, self)?;
            self.grid
                .check_inputs(x, &self.grid.synthesize(x), inputs, &driven, self)?;
        }
        Ok((peak, residual_inf))
    }
}

impl QpSystem {
    fn newton_sample(
        &self,
        x: &[Vec<Z>],
        gain: [f64; 2],
        mode: SampleMode,
        grid: &mut PhaseGrid,
        scratch: &mut SampleScratch,
    ) -> Result<NewtonSample<Stamps>> {
        self.grid.synthesize_ac_into(x, grid);
        let samples = self.sample(grid, &x[0], mode, None, &mut scratch.batches)?;
        let mut residual = std::mem::take(&mut scratch.residual);
        self.grid.balance_into(
            &grid.flow,
            &grid.charge,
            &self.devices.linear_rows,
            &mut grid.bins,
            &mut residual,
        );
        let mut converged = true;
        let circuit = &self.workers[0];
        let coupled = self.coupled_norms(x);
        for (i, block) in residual.iter_mut().enumerate() {
            let gain = match self.grid.indices[i] {
                (1.., 0) => gain[0],
                (0, 1..) => gain[1],
                _ => 1.,
            };
            let rhs = &mut scratch.forcing;
            self.forcing(i, &x[i], gain, rhs);
            let branches = &mut scratch.branches;
            branches.clear();
            branches.resize(block.len(), 0.);
            circuit.add_linear_branch_magnitudes(&x[i], branches);
            for (row, r) in block.iter_mut().enumerate() {
                let sample_scale = samples.peak_f[row]
                    + self.grid.omega[i].abs() * samples.peak_q[row]
                    + rhs[row].1;
                if !sample_scale.is_finite() {
                    return Err(error("non-finite QP HB residual scale"));
                }
                let (flow, charge) = coupled[row];
                let coupled = flow + self.grid.omega[i].abs() * charge;
                let roundoff = 32. * f64::EPSILON * sample_scale.max(coupled);
                if self.check_ac_row(i, row) {
                    let (value, scale) =
                        self.ac_balance(i, row, &x[i], *r, rhs[row], branches[row])?;
                    *r = value;
                    // A mixing bin may be zero by symmetry. Keep the row
                    // roundoff floor there and enforce relative accuracy
                    // separately for each source tone.
                    let tolerance = if !self.is_tone(i) && self.drive[i][row] == Z::default() {
                        roundoff
                    } else if self.devices.linear_rows[row] {
                        (1e-11 * scale).max(32. * f64::EPSILON * coupled)
                    } else {
                        (1e-11 * scale + roundoff).min(super::VERIFY_RTOL * scale)
                    };
                    converged &= r.abs() <= tolerance;
                    continue;
                }
                *r -= rhs[row].0;
                if !r.is_finite() {
                    return Err(error("non-finite QP HB residual"));
                }
                converged &= r.abs() <= roundoff;
            }
        }
        Ok(NewtonSample {
            residual,
            jacobians: std::mem::take(&mut samples.jacobians),
            converged,
        })
    }

    fn product_into(
        &self,
        x: &[Vec<Z>],
        jacobians: &Stamps,
        grid: &mut PhaseGrid,
        r: &mut Spectrum,
    ) {
        self.grid.synthesize_ac_into(x, grid);
        Torus::add_bias(&mut grid.states, &x[0]);
        jacobians.multiply(grid, self.workers.len());
        self.grid.balance_into(
            &grid.flow,
            &grid.charge,
            &self.devices.linear_rows,
            &mut grid.bins,
            r,
        );
        for (i, block) in r.iter_mut().enumerate().skip(1) {
            for (row, value) in block.iter_mut().enumerate() {
                if self.devices.linear_rows[row] {
                    *value = super::linear_harmonic_balance(
                        &self.dc_jacobian,
                        row,
                        self.grid.omega[i],
                        &x[i],
                        (Z::default(), 0.),
                    )
                    .0;
                }
            }
        }
        add_waves(&self.preconditioner.waves, r, x);
    }
}

impl Circuit {
    fn check_qp_band(&self, grid: &Torus, [f1, f2]: [f64; 2]) -> Result<()> {
        self.check_qp_bins(
            grid.indices
                .iter()
                .map(|&(a, b)| ((a, b), f64::from(a).mul_add(f1, f64::from(b) * f2))),
        )
    }

    pub(super) fn check_qp_bins(
        &self,
        bins: impl Iterator<Item = ((i32, i32), f64)>,
    ) -> Result<()> {
        if let Some(band) = self
            .channels
            .iter()
            .filter_map(|channel| channel.measured_through())
            .reduce(f64::min)
        {
            for ((a, b), frequency) in bins {
                let hz = frequency.abs();
                if hz > band {
                    return Err(HbInputDiagnostic::OutsideFitBand.error(format!(
                        "QP bin ({a},{b}) at {hz} Hz exceeds fitted Touchstone band {band} Hz"
                    )));
                }
            }
        }
        Ok(())
    }

    /// Solve projected F + dQ/dt = 0 on two independent source phases.
    /// SIN and periodic PULSE sources may drive either axis. The pulse
    /// spectrum is projected through the retained order on that axis.
    /// Both frequencies are in Hz. Reject frequency collisions within the
    /// retained signed lattice and initial grids larger than 1024 samples.
    /// If joint source continuation stalls, ramp the first tone alone, then
    /// hold it at full amplitude while ramping the second. Verify all bins
    /// on a shifted odd torus of at least (2N1+1) by (2N2+1) points.
    /// Behavioral laws use at least 135 points per axis and an additional
    /// AC RMS check. Reject a normalized defect above RELTOL / 10, clamped
    /// to 1e-6 through 1e-4 (default 1e-5). The AC grid check uses the same
    /// bounded absolute allowance as [Self::harmonic_balance].
    pub fn harmonic_balance_qp(
        &self,
        f1: f64,
        f2: f64,
        lattice: QpLattice,
    ) -> Result<QpHarmonicBalance> {
        self.solve_qp(f1, f2, lattice, None)
    }

    /// Solve the same two-phase equations with explicit collocation and
    /// workspace budgets and the same shifted odd-grid defect tolerance.
    pub fn harmonic_balance_qp_with_options(
        &self,
        f1: f64,
        f2: f64,
        lattice: QpLattice,
        options: QpOptions,
    ) -> Result<QpHarmonicBalance> {
        self.solve_qp(f1, f2, lattice, Some(options))
    }

    fn solve_qp(
        &self,
        f1: f64,
        f2: f64,
        lattice: QpLattice,
        options: Option<QpOptions>,
    ) -> Result<QpHarmonicBalance> {
        let orbit = self.project_qp(f1, f2, lattice, options)?;
        super::stability::driven_qp(self, &orbit)?;
        Ok(orbit)
    }

    // Projection and publication are distinct. A finite set of Fourier
    // coefficients may exist even when no stable orbit can be certified.
    pub(super) fn project_qp(
        &self,
        f1: f64,
        f2: f64,
        lattice: QpLattice,
        options: Option<QpOptions>,
    ) -> Result<QpHarmonicBalance> {
        if let Some(control) = self.hb_transient_control {
            return Err(error(format!("QP HB does not support {control}")));
        }
        let (grid, worker_limit) = match options {
            Some(opts) => {
                let (size, workers) = opts.check_grid(self, lattice)?;
                (Torus::from_size(f1, f2, lattice, size)?, workers)
            }
            None => {
                let grid = Torus::new(f1, f2, lattice)?;
                let samples = grid.size.iter().product();
                (grid, samples)
            }
        };
        self.solve_on_grid([f1, f2], lattice, grid, worker_limit)
            .map(|(orbit, _)| orbit)
    }

    fn solve_on_grid(
        &self,
        [f1, f2]: [f64; 2],
        lattice: QpLattice,
        mut grid: Torus,
        worker_limit: usize,
    ) -> Result<(QpHarmonicBalance, f64)> {
        self.check_qp_band(&grid, [f1, f2])?;
        let (bias, tones) = self.hb_drives([f1, f2], lattice.orders())?;
        let mut local = self.clone();
        let open = local.separate_open_resistors()?;
        let (circuit, dc, dc_drive) = local.hb_bias(bias)?;
        circuit.hb_check_osdi_time(f1.min(f2), |i| dc[i])?;
        let mut drive = vec![Vec::new(); grid.indices.len()];
        drive[0] = dc_drive.into_iter().map(|r| Z::new(r, 0.)).collect();
        for (axis, harmonics) in tones.into_iter().enumerate() {
            for (j, tone) in harmonics.into_iter().enumerate() {
                let h = (j + 1) as i32;
                let key = if axis == 0 { (h, 0) } else { (0, h) };
                drive[grid.indices.binary_search(&key).unwrap()] = tone;
            }
        }
        for block in &mut drive {
            block.resize(dc.len(), Z::default());
        }
        let waves = grid
            .indices
            .iter()
            .map(|&(a, b)| self.hb_wave_terms(f64::from(a).mul_add(f1, f64::from(b) * f2)))
            .collect::<Result<_>>()?;
        let jacobian = circuit.transient_jacobians(0., &dc)?;
        let mut blocks = Blocks::new(&jacobian.0, grid.indices.len())?;
        let preconditioner = QpPreconditioner::prepare(&blocks, waves)?;
        let nonlinear = circuit.traits().nonlinear();
        let devices = HbDevices::new(&circuit);
        // Device samples retain the full bias at every nonlinear terminal.
        // Linear branches and capacitors use the AC waveform separately.
        // Only the flow needs a DC correction in forcing().
        let mut x = vec![vec![Z::default(); dc.len()]; grid.indices.len()];
        x[0] = dc.iter().map(|&v| Z::new(v, 0.)).collect();
        let mut offset = dc;
        for &i in &devices.nonlinear_inputs {
            offset[i] = 0.;
        }
        let workers = circuit.into_phase_workers(worker_limit)?;
        grid.workers = workers.len();
        let system = QpSystem {
            offset,
            dc_jacobian: jacobian,
            devices,
            workers,
            grid,
            drive,
            preconditioner,
        };
        if nonlinear {
            x = system.solve_nonlinear(x, &mut blocks)?;
        } else {
            system.preconditioner.factor(
                &mut blocks,
                system.workers.len(),
                &system.grid,
                std::slice::from_ref(&system.dc_jacobian),
            )?;
            // DC is already solved at bias. Leave its signed coordinates intact.
            x[1..].clone_from_slice(&system.drive[1..]);
            blocks.solve_bands(1, &mut x[1..], &mut Vec::new(), super::Operator::Forward);
        }
        let (truncation_defect, residual_inf) = system.verify(&x, [f1, f2])?;
        for band in &mut x {
            open.restore(band);
        }
        let orbit = QpHarmonicBalance {
            frequencies_hz: [f1, f2],
            fft_size: system.grid.size,
            truncation_defect,
            indices: system.grid.indices,
            harmonics: x,
        };
        Ok((orbit, residual_inf))
    }
}

impl Simulator {
    /// Apply two-tone harmonic balance with this simulator's analysis controls.
    pub fn harmonic_balance_qp(
        &self,
        f1: f64,
        f2: f64,
        lattice: QpLattice,
    ) -> Result<QpHarmonicBalance> {
        self.check_qp_controls()?;
        self.circuit.harmonic_balance_qp(f1, f2, lattice)
    }

    /// Apply budgeted two-tone harmonic balance with this simulator's controls.
    pub fn harmonic_balance_qp_with_options(
        &self,
        f1: f64,
        f2: f64,
        lattice: QpLattice,
        options: QpOptions,
    ) -> Result<QpHarmonicBalance> {
        self.check_qp_controls()?;
        self.circuit
            .harmonic_balance_qp_with_options(f1, f2, lattice, options)
    }

    fn check_qp_controls(&self) -> Result<()> {
        if !self.guards.is_empty() {
            return Err(error("QP HB does not support guards"));
        }
        if let Some(control) = self.config.hb_unsupported_control() {
            return Err(error(format!("QP HB does not support {control}")));
        }
        Ok(())
    }
}

#[test]
fn pruned_dc_matches_full_fft_bits() -> Result<()> {
    let mut grid = Torus::new(1., 1.1, QpLattice::Diamond { order: 1 })?;
    for size in [[8, 32], [32, 8], [16, 16], [32, 32]] {
        grid.size = size;
        for scale in [0., f64::MIN_POSITIVE, 1.] {
            let mut bins: Vec<_> = (0..size[0] * size[1])
                .map(|i| Z::new(scale * (i as f64).cos(), 0.))
                .collect();
            let mut full = bins.clone();
            grid.transform(&mut full, false);
            grid.dc_only(&mut bins);
            assert_eq!(bins[0].re.to_bits(), full[0].re.to_bits());
            assert_eq!(bins[0].im.to_bits(), full[0].im.to_bits());
        }
    }
    Ok(())
}

#[cfg(test)]
#[path = "qp_tests.rs"]
mod tests;
