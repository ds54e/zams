//! Real periodic small-signal operator about a driven HB orbit.
use super::{pac::conversion_grid, *};
use std::sync::{Mutex, OnceLock};

pub(super) fn resolution_hint(needed: usize) -> String {
    if needed <= MAX_HARMONICS {
        format!("retry HB with --harmonics {needed} or higher")
    } else {
        format!("required order {needed} exceeds the --harmonics limit {MAX_HARMONICS}")
    }
}

const UNRESOLVED_SWITCH: &str = "unresolved HB tangent at a switching transition";

/// Whether a refused linearization can be retried by differencing verified
/// orbits. Both difference orders can miss a switching interval detected
/// only by the tangent's shifted phase or crossing checks.
pub fn hb_tangent_unresolved(err: &crate::api::AmsError) -> bool {
    matches!(err, crate::api::AmsError::ProtocolViolation(s)
        if (s.starts_with("unresolved HB tangent ") && s != UNRESOLVED_SWITCH)
            || s.starts_with("HB tangent harmonic truncation at "))
}

pub(super) struct Tangent {
    system: System,
    open: drive::OpenResistors,
    samples: Vec<Jacobian>,
    blocks: Blocks,
    check: Vec<Jacobian>,
    shift: f64,
    // Hot ports and sensitivity readouts solve columns concurrently.
    // Each solve owns its workspace and runs outside the pool lock.
    idle: Mutex<Vec<HbGmresScratch>>,
}

pub(super) fn verification_count(n: usize) -> usize {
    (2 * n).max(64) + 1
}

// A diode's incremental capacitance follows its forward tangent past
// FC*VJ. Its curvature changes there, so C and the moving-knee charge
// partial have algebraic Fourier tails. Only the affected charge entries
// may use their retained AC peak to bound folding into weak sidebands.
#[derive(Default)]
pub(super) struct ChargeKnees(std::collections::BTreeSet<(usize, usize)>);

impl ChargeKnees {
    pub(super) fn new(circuit: &Circuit, x: &[Vec<Z>]) -> Self {
        let mut entries = Self::default();
        let Some((bias, ac)) = x.split_first() else {
            return entries;
        };
        let mut knots = Vec::new();
        for d in &circuit.core.diodes {
            let Some(index) = d.charge_device else {
                continue;
            };
            knots.clear();
            circuit.core.devices[index].0.hb_voltage_regions(&mut knots);
            // Bound the differential swing, including crossings between
            // phase samples. The same bound holds on a two-tone torus.
            let voltage = |band: &[Z]| {
                let v = |node: crate::Node| band.get(node.0).copied().unwrap_or_default();
                v(d.p) - v(d.n)
            };
            let dc = voltage(bias).re;
            let swing = 2. * ac.iter().map(|b| voltage(b).abs()).sum::<f64>();
            // The depletion knee is nonnegative. Reverse-bias knots from
            // transit time or breakdown keep the ordinary checks.
            if knots.iter().any(|&v| v >= 0. && (v - dc).abs() < swing) {
                for row in [d.p, d.n].map(|p| circuit.residual_row(p)) {
                    for col in [d.p, d.n] {
                        if row != GROUND && col != GROUND {
                            entries.0.insert((row.0, col.0));
                        }
                    }
                }
            }
        }
        entries
    }

    pub(super) fn contains(&self, row: usize, col: usize) -> bool {
        self.0.contains(&(row, col))
    }

    pub(super) fn grid(&self, k: usize) -> usize {
        if self.0.is_empty() {
            conversion_grid(k)
        } else {
            // Four times the largest ordinary conversion grid. Keep the
            // independent odd mesh and device interpolation check.
            4 * MAX_COLLOCATION
        }
    }

    pub(super) fn checked_grid(
        &self,
        local: &Circuit,
        orbit: &HarmonicBalance,
        k: usize,
    ) -> Result<usize> {
        let n = self.grid(k);
        if !self.0.is_empty() {
            let bias = orbit.harmonics[0].iter().map(|z| z.re).collect::<Vec<_>>();
            stability::check_mesh(
                &local.transient_jacobians(0., &bias)?,
                n + verification_count(n),
            )?;
        }
        Ok(n)
    }

    pub(super) fn projection_grid(&self, k: usize) -> [usize; 2] {
        let n = self.grid(k);
        if self.0.is_empty() {
            [n, verification_count(n)]
        } else {
            // Moving the knee also differentiates the charge law. Resolve
            // these smaller partials on two denser FFT grids. The second
            // keeps the tangent's irrational shift to expose folded terms.
            [8 * n, 16 * n]
        }
    }

    pub(super) fn adjoint_order(&self, k: usize) -> usize {
        // The adjoint can need the sum bands even when the pump is resolved.
        if self.0.is_empty() {
            k
        } else {
            (2 * k).min(MAX_HARMONICS)
        }
    }
}

impl Tangent {
    pub(super) fn new(circuit: &Circuit, orbit: &HarmonicBalance) -> Result<Self> {
        Self::with_order(
            circuit,
            orbit,
            orbit.harmonics.len().saturating_sub(1),
            &ChargeKnees::new(circuit, &orbit.harmonics),
        )
    }

    pub(super) fn bands(&self) -> usize {
        self.system.waves.len()
    }

    pub(super) fn with_order(
        circuit: &Circuit,
        orbit: &HarmonicBalance,
        k: usize,
        knees: &ChargeKnees,
    ) -> Result<Self> {
        let dim = circuit.core.init.len();
        if let Some(control) = circuit.hb_transient_control {
            return Err(error(format!("HB tangent does not support {control}")));
        }
        circuit.hb_forcing(orbit.frequency_hz, k)?;
        if dim == 0
            || orbit.harmonics.is_empty()
            || orbit.harmonics.len() > k + 1
            || orbit
                .harmonics
                .iter()
                .any(|block| block.len() != dim || block.iter().any(|v| !v.is_finite()))
            || orbit.harmonics[0].iter().any(|v| v.im != 0.)
        {
            return Err(error("invalid real HB tangent orbit"));
        }

        let mut local = circuit.worker_clone()?;
        if !local.osdi_periodic_memoryless() {
            return Err(error("HB tangent requires memoryless OSDI instances"));
        }
        local.hb_check_osdi_time(orbit.frequency_hz, |i| orbit.harmonics[0][i].re)?;
        let open = local.separate_open_resistors()?;
        local.hb_instantaneous();
        let n = knees.checked_grid(&local, orbit, k)?;
        let system = System {
            drive_bin: 1,
            load: None,
            workers: local.into_phase_workers(n)?,
            n,
            omega: TAU * orbit.frequency_hz,
            dc_drive: vec![0.; dim],
            drive: vec![vec![Z::default(); dim]],
            waves: (0..=k)
                .map(|h| circuit.hb_wave_terms(h as f64 * orbit.frequency_hz))
                .collect::<Result<_>>()?,
        };
        let mut linear = None;
        let mut sample = |harmonics: &[Vec<Z>], count| -> Result<Vec<Jacobian>> {
            let states = synthesize(harmonics, count);
            if !circuit.traits().nonlinear() {
                if states.iter().flatten().any(|v| !v.is_finite()) {
                    return Err(error("non-finite HB phase state"));
                }
                let stamp = match &linear {
                    Some(stamp) => stamp,
                    None => linear.insert(system.workers[0].transient_jacobians(0., &states[0])?),
                };
                // Retain every phase in the original ordered mean.
                return Ok(vec![stamp.clone(); count]);
            }
            let batches = sample_grid(&system.workers, &states, Vec::new(), |worker, x, batch| {
                batch.push(worker.transient_jacobians(0., x)?);
                Ok(())
            })?;
            Ok(batches.into_iter().flatten().collect())
        };
        let samples = sample(&orbit.harmonics, n)?;
        // A coprime grid and an irrational time shift expose harmonics that
        // would fold to the same coefficient on two aligned radix-two grids.
        let shift = TAU * std::f64::consts::FRAC_1_SQRT_2 / n as f64;
        let shifted = shifted_harmonics(&orbit.harmonics, shift);
        let check = sample(&shifted, verification_count(n))?;
        // A switch on this grid rules out fallback. For retryable errors
        // keep the more specific Jacobian harmonic diagnostic when available.
        match verify_regions(circuit, &shifted, check.len()) {
            Err(e) if !hb_tangent_unresolved(&e) => return Err(e),
            regions => {
                check_jacobians(&samples, &check, k, shift, knees)?;
                regions?;
            }
        }
        let mut blocks = Blocks::new(&samples[0].0, k + 1)?;
        system.factor(&mut blocks, &samples)?;
        Ok(Self {
            system,
            open,
            samples,
            blocks,
            check,
            shift,
            idle: Mutex::default(),
        })
    }

    pub(super) fn verification_grid(&self) -> (usize, usize, f64) {
        (self.system.n, self.check.len(), self.shift)
    }

    pub(super) fn solve(&self, mut rhs: Spectrum) -> Result<Spectrum> {
        for band in &mut rhs {
            self.open.rhs(band);
        }
        let mut scratch = self.idle.lock().unwrap().pop().unwrap_or_default();
        scratch.precondition(&self.blocks, rhs);
        scratch.solve(&self.blocks, 1e-10, 32, |direction, grid, result| {
            self.system
                .product_into(direction, &self.samples, grid, result);
        })?;
        let mut x = std::mem::take(&mut scratch.matvec.input);
        self.idle.lock().unwrap().push(scratch);
        self.check_tail(&x)?;
        for band in &mut x {
            self.open.restore(band);
        }
        Ok(x)
    }

    /// Adjoint for the real waveform inner product (DC weight 1, AC weight 2).
    /// The readout is already expressed in this metric.
    pub(super) fn solve_adjoint(&self, mut rhs: Spectrum) -> Result<Spectrum> {
        let dim = self.blocks.pattern.n;
        let mut work = Vec::new();
        let mut precondition = |columns: &mut Spectrum| {
            self.blocks
                .solve_bands(0, columns, &mut work, Operator::Adjoint);
        };
        for band in &mut rhs {
            self.open.rhs(band);
        }
        precondition(&mut rhs);
        let mut x = Spectrum::new();
        let mut scratch = self.idle.lock().unwrap().pop().unwrap_or_default();
        let dx = gmres(&pack(&rhs), 1e-14, 1e-10, |v, out| {
            unpack_into(v, dim, &mut x);
            Self::adjoint_spectrum(
                self.system.omega,
                &x,
                &self.samples,
                None,
                &mut scratch.matvec.grid,
                &mut rhs,
            );
            for ((block, weights), terms) in rhs.iter_mut().zip(&x).zip(&self.system.waves) {
                for &(i, j, gain) in terms {
                    block[j] += gain.conj() * weights[i];
                }
            }
            precondition(&mut rhs);
            pack_into(&rhs, out);
        })?;
        self.idle.lock().unwrap().push(scratch);
        unpack_into(&dx, dim, &mut x);
        self.check_adjoint_tail(&x)?;
        for band in &mut x {
            self.open.restore(band);
        }
        Ok(x)
    }

    // J* lambda = G^T lambda - C^T lambda_dot. Differentiate before
    // multiplying by the time-varying charge Jacobian.
    pub(super) fn adjoint_spectrum(
        omega: f64,
        x: &Spectrum,
        jacobians: &[Jacobian],
        mut scale: Option<&mut [f64]>,
        grid: &mut PhaseGrid,
        result: &mut Spectrum,
    ) {
        let n = jacobians.len();
        let dim = x[0].len();
        grid.synthesize(x, n, dim);
        let lambda = &grid.states;
        let rate = &mut grid.charge;
        let samples = &mut grid.flow;
        resize_rows(rate, n, dim);
        resize_rows(samples, n, dim);
        // Use the output bands temporarily for the derivative spectrum.
        time_derivative_into(x, omega, result);
        synthesize_into(&result[..x.len()], rate, &mut grid.bins.f);
        let max_rate = omega * (x.len() - 1) as f64;
        let mut magnitudes = scale.as_ref().map(|_| vec![[0.; 3]; dim]);
        for (i, (g, c)) in jacobians.iter().enumerate() {
            samples[i].fill(0.);
            if let Some(m) = &mut magnitudes {
                m.fill([0.; 3]);
            }
            for row in 0..dim {
                for &(col, gain) in g.row(row) {
                    let term = gain * lambda[i][row];
                    samples[i][col] += term;
                    if let Some(m) = &mut magnitudes {
                        m[col][0] += term.abs();
                    }
                }
                for &(col, gain) in c.row(row) {
                    let term = gain * rate[i][row];
                    samples[i][col] -= term;
                    if let Some(m) = &mut magnitudes {
                        m[col][1] += term.abs();
                        m[col][2] += (gain * lambda[i][row]).abs();
                    }
                }
            }
            if let (Some(peak), Some(m)) = (scale.as_deref_mut(), &magnitudes) {
                for (s, &[flow, displacement, charge]) in peak.iter_mut().zip(m) {
                    *s = s.max(flow + displacement.max(max_rate * charge));
                }
            }
        }
        let bins = &mut grid.bins.f;
        for col in 0..dim {
            for (bin, sample) in bins.iter_mut().zip(&*samples) {
                *bin = Z::new(sample[col], 0.);
            }
            fft(bins, false);
            for (block, &z) in result.iter_mut().zip(&*bins) {
                block[col] = z;
            }
        }
    }

    fn check_adjoint_tail(&self, x: &Spectrum) -> Result<()> {
        let k = x.len() - 1;
        let shifted = shifted_harmonics(x, self.shift);
        let mut scale = vec![0.; self.blocks.pattern.n];
        let mut r = vec![vec![Z::default(); scale.len()]; self.check.len() / 2 + 1];
        Self::adjoint_spectrum(
            self.system.omega,
            &shifted,
            &self.check,
            Some(&mut scale),
            &mut PhaseGrid::default(),
            &mut r,
        );
        for (h, band) in r.iter().enumerate().skip(k + 1) {
            for (col, (&v, &s)) in band.iter().zip(&scale).enumerate() {
                if !v.is_finite() || !s.is_finite() || v.abs() > 1e-8 * s {
                    return Err(error(format!("HB tangent adjoint harmonic truncation at K={k}, unresolved harmonic {h} in column {col}, {}", resolution_hint(h))));
                }
            }
        }
        Ok(())
    }

    fn check_tail(&self, x: &Spectrum) -> Result<()> {
        let k = x.len() - 1;
        let states = synthesize(&shifted_harmonics(x, self.shift), self.check.len());
        let omega = self.system.omega;
        let mut scale = self.system.workers[0].local_current_scale(x, &self.open);
        let (flow, charge): (Vec<_>, Vec<_>) = states
            .iter()
            .zip(&self.check)
            .map(|(v, jac)| hot_tail_sample(jac, &self.check[0], v, x, omega, &mut scale))
            .unzip();
        let r = balance(&flow, &charge, states.len() / 2, omega);
        // Outside K there is no applied drive or linear wave stamp.
        for (row, scale) in scale.into_iter().enumerate() {
            for (h, block) in r.iter().enumerate().skip(k + 1) {
                if !block[row].is_finite() || !scale.is_finite() || block[row].abs() > 1e-8 * scale
                {
                    return Err(error(format!("HB tangent harmonic truncation at K={k}, unresolved harmonic {h} in row {row}")));
                }
            }
        }
        Ok(())
    }
}

impl Circuit {
    // At an unforced port the device can balance the termination exactly.
    // Use the differential port current as a reference, independent of how
    // the rest of the circuit splits its linear and nonlinear stamps.
    fn local_current_scale(&self, dx: &[Vec<Z>], open: &drive::OpenResistors) -> Vec<f64> {
        let mut scale = vec![0_f64; self.core.init.len()];
        if self.core.rf_ports.is_empty() {
            return scale;
        }
        let mut port_row = vec![false; scale.len()];
        for port in &self.core.rf_ports {
            let current = |band: &[Z]| {
                let v = |pin: crate::Node| band.get(pin.0).copied().unwrap_or_default();
                (v(port.p) - v(port.n)).abs() / port.z0
            };
            let peak = current(&dx[0]) + 2. * dx[1..].iter().map(|b| current(b)).sum::<f64>();
            for pin in [port.p, port.n] {
                let row = self.residual_row(pin).0;
                if let Some(s) = scale.get_mut(row) {
                    port_row[row] = true;
                    *s = s.max(peak);
                }
            }
        }
        // An internal stage can balance its own resistive load. Sum signed
        // passive currents per harmonic before taking the magnitude. The
        // assembled Jacobian also contains controlled sources.
        let mut voltage = vec![Z::default(); scale.len()];
        let mut load = vec![Z::default(); self.physical_unknowns()];
        for (h, band) in dx.iter().enumerate() {
            voltage.copy_from_slice(band);
            open.restore(&mut voltage);
            let v = |pin: crate::Node| voltage.get(pin.0).copied().unwrap_or_default();
            load.fill(Z::default());
            for (i, &(p, n, r)) in self.core.resistors.iter().enumerate() {
                if r <= 0. {
                    continue;
                }
                let current = match self.core.resistor_branches.get(&i) {
                    Some(branch) => band[branch.0],
                    None => (v(p) - v(n)) / r,
                };
                if let Some(s) = load.get_mut(self.residual_row(p).0) {
                    *s += current;
                }
                if let Some(s) = load.get_mut(self.residual_row(n).0) {
                    *s -= current;
                }
            }
            for (row, current) in load.iter().enumerate() {
                if !port_row[row]
                    && !self.source_branch(row)
                    && !self.core.thermal[row]
                    && !self.core.is_auxiliary_row(row)
                {
                    scale[row] += if h == 0 { 1. } else { 2. } * current.abs();
                }
            }
        }
        scale
    }

    /// Check the omitted KCL spectrum of a central difference of two HB
    /// states driven by opposite incident wave increments of size `step`.
    pub fn check_hb_hot_difference(
        &self,
        pump: &HarmonicBalance,
        plus: &HarmonicBalance,
        minus: &HarmonicBalance,
        step: f64,
    ) -> Result<()> {
        let k = pump.harmonics.len().saturating_sub(1);
        let f0 = pump.frequency_hz;
        let fine = self.needs_fine_hb_grid();
        let base = driven_grid(fine, f0, k, 1)?;
        if !(step > 0. && step.is_finite())
            || [pump, plus, minus].iter().any(|orbit| {
                orbit.frequency_hz != f0
                    || orbit.harmonics.len() != k + 1
                    || orbit.harmonics[0].iter().any(|z| z.im != 0.)
                    || orbit
                        .harmonics
                        .iter()
                        .any(|band| band.len() != self.core.init.len())
            })
        {
            return Err(error("invalid Hot-S difference"));
        }

        // Difference before synthesis so the pump cannot set the residual
        // scale. A modulation above both comparison orders still contributes
        // to G(t) dx + d(C(t) dx)/dt on the independent phase grids.
        let mut dx = plus.harmonics.clone();
        for (v, &m) in dx
            .iter_mut()
            .flatten()
            .zip(minus.harmonics.iter().flatten())
        {
            *v = (*v - m) * (0.5 / step);
        }
        let mut local = self.worker_clone()?;
        local.hb_instantaneous();
        let omega = TAU * f0;
        let rtol = self.hb_truncation_rtol();
        for n in [verification_size(base, fine), verification_count(base)] {
            let states = synthesize(&pump.harmonics, n);
            let delta = synthesize(&dx, n);
            let mut scale = self.local_current_scale(&dx, &drive::OpenResistors::default());
            let mut flow = Vec::with_capacity(n);
            let mut charge = Vec::with_capacity(n);
            let mut fixed = None;
            for (state, v) in states.iter().zip(&delta) {
                if state.iter().chain(v).any(|x| !x.is_finite()) {
                    return Err(error("non-finite Hot-S phase state"));
                }
                let jac = local.transient_jacobians(0., state)?;
                let reference = fixed.get_or_insert_with(|| jac.clone());
                let (f, q) = hot_tail_sample(&jac, reference, v, &dx, omega, &mut scale);
                flow.push(f);
                charge.push(q);
            }
            // Outside K there is no applied drive or linear wave stamp.
            let residual = balance(&flow, &charge, n / 2, omega);
            for (h, band) in residual.iter().enumerate().skip(k + 1) {
                for (row, (r, &s)) in band.iter().zip(&scale).enumerate() {
                    if !r.is_finite() || !s.is_finite() || r.abs() > rtol * s {
                        return Err(error(format!(
                            "unresolved Hot-S harmonic order at K={k}, harmonic {h} in row {row}"
                        )));
                    }
                }
            }
        }
        Ok(())
    }
}

// A frozen Jacobian maps the perturbation entirely into retained bands.
// Subtract its product before the FFT so balanced constant rows have an
// exact zero tail. Only the complete signed response sets the tolerance.
fn hot_tail_sample(
    (g, c): &Jacobian,
    (g0, c0): &Jacobian,
    v: &[f64],
    dx: &[Vec<Z>],
    omega: f64,
    scale: &mut [f64],
) -> (Vec<f64>, Vec<f64>) {
    let mut f = g.product(v);
    let mut q = c.product(v);
    for (row, bound) in scale.iter_mut().enumerate() {
        f[row] -= g0.boundary_product(row, v);
        q[row] -= c0.boundary_product(row, v);
        *bound = bound.max(hot_row_bound(
            g.row(row),
            c.row(row),
            c0.row(row),
            dx,
            omega,
        ));
    }
    (f, q)
}

// At each perturbation harmonic, combine flow and displacement currents
// before taking the magnitude. Bound DC plus the peak-to-peak AC swing.
fn hot_row_bound(
    g: &[(usize, f64)],
    c: &[(usize, f64)],
    c0: &[(usize, f64)],
    dx: &[Vec<Z>],
    omega: f64,
) -> f64 {
    let max_rate = omega * (dx.len() - 1) as f64;
    let response = |h: usize| {
        let product = |row: &[(usize, f64)]| {
            row.iter()
                .fold(Z::default(), |sum, &(j, gain)| sum + dx[h][j] * gain)
        };
        let charge = product(c);
        let net = product(g) + Z::new(0., omega * h as f64) * charge;
        // d(C dx)/dt also contains (dC/dt) dx. Apply the retained
        // bandwidth only to the variation from the frozen charge law.
        net.abs() + max_rate * (charge - product(c0)).abs()
    };
    response(0) + 4. * (1..dx.len()).map(response).sum::<f64>()
}

// Product between signed harmonics -K..K sees differences through 2K.
// Check G and C separately, since their entries have different units.
fn check_jacobians(
    base: &[Jacobian],
    shifted: &[Jacobian],
    k: usize,
    shift: f64,
    knees: &ChargeKnees,
) -> Result<()> {
    let rotations: Vec<_> = (0..=2 * k).map(|h| phase(-(h as f64) * shift)).collect();
    let pattern = &base[0].0;
    let mut a = vec![Z::default(); base.len()];
    let mut b = vec![Z::default(); shifted.len()];
    for row in 0..pattern.dim() {
        for &(col, _) in pattern.row(row) {
            for charge in [false, true] {
                for (bins, samples) in [(&mut a, base), (&mut b, shifted)] {
                    for (v, (g, c)) in bins.iter_mut().zip(samples) {
                        let matrix = if charge { c } else { g };
                        *v = Z::new(matrix.get(row, col), 0.);
                    }
                }
                if a[0].is_finite() && a.iter().chain(&b).all(|v| *v == a[0]) {
                    continue;
                }
                let peak = a.iter().chain(&b).map(|v| v.re.abs()).fold(0., f64::max);
                fft(&mut a, false);
                fft(&mut b, false);
                let bins = rotations
                    .iter()
                    .enumerate()
                    .map(|(h, &rotation)| (b[h] * rotation, a[h]));
                if let Some(h) =
                    pac::unresolved_tangent(peak, charge && knees.contains(row, col), &a, bins)
                {
                    let kind = if charge { "charge" } else { "flow" };
                    return Err(error(format!(
                        "unresolved HB tangent {kind} Jacobian harmonic {h} at ({row}, {col}) for K={k}, {}",
                        resolution_hint(k + 1)
                    )));
                }
            }
        }
    }
    Ok(())
}

fn value(coeff: &[Z], theta: f64) -> f64 {
    coeff[0].re
        + 2. * coeff
            .iter()
            .enumerate()
            .skip(1)
            .map(|(h, &z)| (z * phase(h as f64 * theta)).re)
            .sum::<f64>()
}

pub(super) fn bisect(lo: f64, hi: f64, f: impl Fn(f64) -> f64) -> f64 {
    let (mut a, mut b) = (lo, hi);
    let fa = f(a);
    if fa == 0. {
        return a;
    }
    if f(b) == 0. {
        return b;
    }
    for _ in 0..56 {
        let mid = (a + b) * 0.5;
        if mid == a || mid == b {
            break;
        }
        if f(mid).is_sign_positive() == fa.is_sign_positive() {
            a = mid;
        } else {
            b = mid;
        }
    }
    (a + b) * 0.5
}

// Isolate extrema of the reconstructed control. A bound on the next
// derivative proves either that a cell has no root or that it is monotone.
pub(super) fn region_phases(coeff: &[Z], knots: &[f64], phases: &mut Vec<f64>) -> Result<()> {
    if coeff[1..].iter().all(|&z| z == Z::default()) {
        return Ok(());
    }
    let derivative = |v: &[Z]| {
        v.iter()
            .enumerate()
            .map(|(h, z)| *z * Z::new(0., h as f64))
            .collect::<Vec<_>>()
    };
    let slope = derivative(coeff);
    let curvature = derivative(&slope);
    let bound = |c: &[Z]| 2. * c.iter().map(|z| z.abs()).sum::<f64>();
    let third = derivative(&curvature);
    let fourth_bound = bound(&derivative(&third));
    let roundoff = 64. * f64::EPSILON * bound(coeff);

    let mut cells = vec![(0., TAU)];
    let mut extrema = vec![0., TAU];
    let mut work = 0;
    while let Some((a, b)) = cells.pop() {
        work += 1;
        let mid = (a + b) * 0.5;
        let radius = (b - a) * 0.5;
        if work > 16384 || mid == a || mid == b {
            return Err(error("unresolved HB tangent control extrema"));
        }
        let s = value(&slope, mid);
        let c = value(&curvature, mid);
        let d3 = value(&third, mid).abs() + fourth_bound * radius;
        let d2 = c.abs() + d3 * radius;
        if s.abs() > d2 * radius {
            continue;
        }
        if c.abs() > d3 * radius {
            let (lo, hi) = (value(&slope, a), value(&slope, b));
            if lo == 0. || hi == 0. || lo.is_sign_positive() != hi.is_sign_positive() {
                extrema.push(bisect(a, b, |t| value(&slope, t)));
            }
        } else if (s.abs() + d2 * radius) * radius <= roundoff {
            // A multiple stationary root can be flat to evaluation precision
            // across this cell. Keep a representative unless a law can switch.
            let v = value(coeff, mid);
            if knots.iter().any(|k| (k - v).abs() <= 2. * roundoff) {
                return Err(error("unresolved HB tangent knot at a flat extremum"));
            }
            extrema.push(mid);
        } else {
            cells.extend([(a, mid), (mid, b)]);
        }
    }
    extrema.sort_by(f64::total_cmp);
    extrema.dedup();
    if extrema.len().saturating_mul(knots.len()) > 1 << 25 {
        return Err(error("unresolved HB tangent crossing work limit"));
    }
    let mut boundaries = extrema.clone();
    for ends in extrema.windows(2) {
        let (a, b) = (value(coeff, ends[0]), value(coeff, ends[1]));
        for &knot in knots {
            if a.min(b) < knot && knot < a.max(b) {
                if boundaries.len() >= 16384 {
                    return Err(error("unresolved HB tangent crossing work limit"));
                }
                boundaries.push(bisect(ends[0], ends[1], |t| value(coeff, t) - knot));
            }
        }
    }
    boundaries.sort_by(f64::total_cmp);
    boundaries.dedup();
    // The value at a knot may select either one-sided derivative. Test the
    // interior of each region too, including pockets between adjacent knots.
    phases.extend(boundaries.windows(2).map(|w| (w[0] + w[1]) * 0.5));
    phases.extend(boundaries);
    Ok(())
}

// The dense check exceeds the cached FFT size by one stage. Transform
// even and odd input bins as two columns, then apply the original final
// butterflies. Only the real terminal samples are needed.
fn dense_inverse(bins: &mut [Z]) -> Vec<f64> {
    const N: usize = 16384;
    static ROOTS: OnceLock<Vec<Z>> = OnceLock::new();
    if bins.len() != N || !fft::columns(bins, 2, true) {
        fft(bins, true);
        return bins.iter().map(|z| z.re).collect();
    }
    let roots = ROOTS.get_or_init(|| {
        (0..N / 2)
            .map(|j| phase(TAU * j as f64 / N as f64))
            .collect()
    });
    let mut result = vec![0.; N];
    let (lo, hi) = result.split_at_mut(N / 2);
    let (pairs, _) = bins.as_chunks::<2>();
    for (((a, b), pair), &w) in lo.iter_mut().zip(hi).zip(pairs).zip(roots) {
        let t = (w * pair[1]).re;
        *a = pair[0].re + t;
        *b = pair[0].re - t;
    }
    result
}

#[test]
fn dense_check_matches_original_butterflies() {
    let mut bins: Vec<_> = (0..16384)
        .map(|j| Z::new((j as f64).sin(), -((j % 7) as f64)))
        .collect();
    let actual = dense_inverse(&mut bins.clone());
    fft(&mut bins, true);
    for (a, z) in actual.iter().zip(bins) {
        assert_eq!(a.to_bits(), z.re.to_bits());
    }
}

pub(super) fn verify_regions(circuit: &Circuit, spectrum: &[Vec<Z>], n: usize) -> Result<()> {
    let coefficient = |band: &[Z], node: crate::Node| band.get(node.0).copied().unwrap_or_default();
    // A retryable interpolation error on a smooth device must not hide a switch.
    let devices = circuit.core.devices.iter().enumerate();
    let switching = devices.clone().filter(|(_, d)| d.0.has_dc_discontinuity());
    let smooth = devices.filter(|(_, d)| !d.0.has_dc_discontinuity());
    for (index, dev) in switching.chain(smooth) {
        // At the private MOS order the conversion plan splits each
        // channel's quadrature at its region crossings instead.
        if spectrum.len() > MAX_HARMONICS + 1
            && circuit
                .core
                .mos1_group
                .binary_search_by_key(&index, |m| m.0)
                .is_ok()
        {
            continue;
        }
        let dev = &*dev.0;
        if !(dev.has_nonlinear_resist() || dev.has_nonlinear_charge()) {
            continue;
        }
        let nodes = dev.nodes();
        let mut knots = Vec::new();
        let control = dev.hb_voltage_regions(&mut knots);
        if knots.iter().any(|v| !v.is_finite())
            || control.is_some_and(|pair| {
                pair.iter()
                    .any(|&n| n != GROUND && n.0 >= spectrum[0].len())
            })
        {
            return Err(error("invalid HB tangent voltage regions"));
        }
        let mut phases = Vec::new();
        let mut probe = |[p, q]: [crate::Node; 2]| {
            let coeff: Vec<_> = spectrum
                .iter()
                .map(|h| coefficient(h, p) - coefficient(h, q))
                .collect();
            region_phases(&coeff, &knots, &mut phases)
        };
        if let Some(pair) = control {
            probe(pair)?;
        } else {
            for &p in nodes {
                probe([p, GROUND])?;
            }
        }
        if phases.is_empty() {
            continue;
        }
        phases.sort_by(f64::total_cmp);
        phases.dedup();
        if 2 * nodes.len() as u128 * nodes.len() as u128 * n as u128 * phases.len() as u128
            > 1 << 25
        {
            return Err(error(
                "unresolved HB tangent device verification work limit",
            ));
        }
        let harmonics: Spectrum = spectrum
            .iter()
            .map(|h| nodes.iter().map(|&node| coefficient(h, node)).collect())
            .collect();
        let mut stamp = crate::LocalStamp::default();
        let unresolved = |reason| {
            error(if dev.has_dc_discontinuity() {
                UNRESOLVED_SWITCH
            } else {
                reason
            })
        };
        let tangent = |x: &[f64], stamp: &mut crate::LocalStamp| {
            stamp.clear(nodes.len());
            dev.evaluate(
                &crate::EvalPoint {
                    x,
                    time: 0.,
                    init_lim: false,
                    enable_lim: false,
                    tran: true,
                },
                stamp,
            );
            stamp.validate(nodes.len(), dev.charge_conserving_terminals())
        };
        let grid: Vec<Vec<f64>> = synthesize(&harmonics, n)
            .iter()
            .map(|x| {
                tangent(x, &mut stamp)?;
                Ok(stamp.jf.iter().chain(&stamp.jq).copied().collect())
            })
            .collect::<Result<_>>()?;
        let mut x = Vec::with_capacity(nodes.len());
        let mut weights = Vec::with_capacity(n);
        for theta in phases {
            x.clear();
            x.extend(harmonics[0].iter().map(|z| z.re));
            for (h, band) in harmonics.iter().enumerate().skip(1) {
                let rotation = phase(h as f64 * theta);
                for (v, z) in x.iter_mut().zip(band) {
                    *v += 2. * (rotation * *z).re;
                }
            }
            // Cardinal trigonometric interpolation on the odd verification mesh.
            weights.clear();
            weights.extend((0..n).map(|i| {
                let half = 0.5 * (theta - TAU * i as f64 / n as f64);
                if half.sin().abs() < 8. * f64::EPSILON {
                    1.
                } else {
                    (n as f64 * half).sin() / (n as f64 * half.sin())
                }
            }));
            tangent(&x, &mut stamp)?;
            for (j, &actual) in stamp.jf.iter().chain(&stamp.jq).enumerate() {
                let base = grid[0][j];
                let mut estimate = base;
                let mut peak = actual.abs();
                for (row, &w) in grid.iter().zip(&weights) {
                    estimate += w * (row[j] - base);
                    peak = peak.max(row[j].abs());
                }
                if !actual.is_finite()
                    || !estimate.is_finite()
                    || (estimate - actual).abs() > 1e-8 * peak
                {
                    return Err(unresolved(
                        "unresolved HB tangent at a device crossing or extremum",
                    ));
                }
            }
        }
        if control.is_none() {
            // Without declared knots we can only bound the phase gap. Keep
            // it below 0.4 mrad even at K=1, independent of the orbit phase.
            // A smooth contribution can mask a missed switch in the same
            // Jacobian entry, so also verify nonconstant interpolants.
            let count = (4 * n).next_power_of_two().max(16384);
            if 2 * nodes.len() as u128 * nodes.len() as u128 * count as u128 > 1 << 25 {
                return Err(error(
                    "unresolved HB tangent device verification work limit",
                ));
            }
            let mut expected = Vec::with_capacity(grid[0].len());
            let mut bins = Vec::with_capacity(count);
            for (j, &base) in grid[0].iter().enumerate() {
                if grid.iter().all(|row| row[j] == base) {
                    expected.push((base.abs(), Vec::new()));
                    continue;
                }
                // Zero-pad between positive and negative frequencies of the
                // odd grid to evaluate its trigonometric interpolant by FFT.
                let peak = grid.iter().map(|row| row[j].abs()).fold(0., f64::max);
                bins.clear();
                bins.extend(grid.iter().map(|row| Z::new(row[j], 0.)));
                fft(&mut bins, false);
                let split = n.div_ceil(2);
                bins.resize(count, Z::default());
                bins[split..].rotate_right(count - n);
                expected.push((peak, dense_inverse(&mut bins)));
            }
            // Keep one contiguous waveform per terminal instead of
            // allocating a state and a Jacobian vector per phase.
            bins.resize(count, Z::default());
            let mut states = Vec::with_capacity(nodes.len());
            for j in 0..nodes.len() {
                bins.fill(Z::default());
                bins[0] = harmonics[0][j];
                for (h, band) in harmonics.iter().enumerate().skip(1) {
                    bins[h] = band[j];
                    bins[count - h] = band[j].conj();
                }
                states.push(dense_inverse(&mut bins));
            }
            for i in 0..count {
                x.clear();
                x.extend(states.iter().map(|column| column[i]));
                tangent(&x, &mut stamp)?;
                for (j, &actual) in stamp.jf.iter().chain(&stamp.jq).enumerate() {
                    let (peak, values) = &expected[j];
                    let estimate = values.get(i).copied().unwrap_or(grid[0][j]);
                    if !estimate.is_finite()
                        || (actual - estimate).abs() > 1e-8 * peak.max(actual.abs())
                    {
                        return Err(unresolved(
                            "unresolved HB tangent between verification samples",
                        ));
                    }
                }
            }
        }
    }
    Ok(())
}
