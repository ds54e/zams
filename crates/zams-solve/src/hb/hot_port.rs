//! Phase-sensitive power-wave scattering about a driven orbit.
use super::super::RfPort;
use super::pac::{Conversion, HbPacStats, PreparedConversion, SidebandAnalysis};
use super::{parallel, phase, tangent::Tangent, Circuit, HarmonicBalance, Z};
use crate::{error, Node, Result, GROUND};

/// Scattering from harmonic `k` to harmonic `h`. All matrices use registered
/// port order `[output][input]` and dimensionless power-wave ratios.
#[derive(Clone, Debug)]
pub struct HotPortPoint {
    pub input_harmonic: usize,
    pub output_harmonic: usize,
    /// Coefficient of the incident wave in the orbit's time coordinates.
    pub s: Vec<Vec<Z>>,
    /// Coefficient of the conjugate incident wave in the orbit's time coordinates.
    pub t: Vec<Vec<Z>>,
    /// Pump-referenced direct coefficient, S times P^(k-h).
    pub s0: Vec<Vec<Z>>,
    /// Pump-referenced conjugate coefficient, T times P^(-(h+k)).
    pub t0: Vec<Vec<Z>>,
}

/// Power-wave scattering at two distinct positive frequencies about the pump.
#[derive(Clone, Debug)]
pub struct HbSpPoint {
    /// Upper sideband, f0 + offset, in Hz.
    pub signal_hz: f64,
    /// Lower sideband, f0 - offset, in Hz.
    pub image_hz: f64,
    /// Maps `[a_signal, conj(a_image)]` to `[b_signal, conj(b_image)]`.
    /// Both axes list all signal ports followed by all image ports, each in
    /// registration order. Entries are indexed `[output][input]`.
    pub s: Vec<Vec<Z>>,
}

/// A conversion-matrix block at signed frequency `m * f0 + offset_hz`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct HbSpBand {
    pub m: i32,
    /// Physical frequency is `signed_hz.abs()`. A negative value denotes
    /// conjugated incident and outgoing waves at that physical frequency.
    pub signed_hz: f64,
}

/// Power-wave conversion between selected sidebands of a driven HB orbit.
#[derive(Clone, Debug)]
pub struct HbSpFullPoint {
    pub stats: HbPacStats,
    /// Block order on both matrix axes, as requested by the caller.
    pub bands: Vec<HbSpBand>,
    /// Maps incident to outgoing waves in the orbit's time coordinates.
    /// Both axes are band-major with RF ports in registration order within
    /// each band. Entries are indexed `[output][input]`.
    pub s: Vec<Vec<Z>>,
}

/// Reusable finite-offset scattering analysis about one driven HB orbit.
///
/// Construct with [Circuit::hb_sp_plan]. The plan retains the checked Fourier
/// coefficients and the samples needed to check omitted bands. Sideband
/// factors are built for each offset and released before the next offset.
pub struct HbSpPlan<'a> {
    circuit: &'a Circuit,
    f0: f64,
    k: usize,
    prepared: PreparedConversion,
}

fn signal_image(point: HbSpFullPoint) -> HbSpPoint {
    HbSpPoint {
        signal_hz: point.bands[0].signed_hz,
        image_hz: -point.bands[1].signed_hz,
        s: point.s,
    }
}

impl RfPort {
    // Half-unit incident power wave, using the same convention as port_sweep.
    fn hb_excite(self, circuit: &Circuit, rhs: &mut [Z], incident: Z) {
        for (terminal, sign) in [(self.p, 1.), (self.n, -1.)] {
            let row = circuit.residual_row(terminal);
            if row != GROUND {
                rhs[row.0] += incident * (sign * self.inv_root());
            }
        }
    }

    fn hb_wave_sum(self, block: &[Z]) -> Z {
        let value = |n: Node| block.get(n.0).copied().unwrap_or_default();
        (value(self.p) - value(self.n)) * self.inv_root() * 2.
    }
}

impl HotPortPoint {
    /// Differential reflection at port 2 for a probe at the same harmonic.
    /// `phi` is its phase in radians relative to k times the pump phase.
    pub fn hot_s22(&self, phi: f64) -> Result<Z> {
        if self.input_harmonic != self.output_harmonic || !phi.is_finite() {
            return Err(error(
                "Hot-S22 requires equal harmonics and a finite probe phase",
            ));
        }
        let entry = |m: &[Vec<Z>]| {
            m.get(1)
                .and_then(|row| row.get(1))
                .copied()
                .ok_or_else(|| error("Hot-S22 requires a second RF port"))
        };
        let rotation = phase(-phi);
        Ok(entry(&self.s0)? + entry(&self.t0)? * (rotation * rotation))
    }
}

// Account for each output point and its separately allocated matrix rows.
fn check_output<T>(k: usize, ports: usize, matrices: usize, bands: usize) -> Result<()> {
    check_rectangular::<T>(k, ports, ports, matrices, bands)
}

fn check_rectangular<T>(
    k: usize,
    ports: usize,
    rows: usize,
    matrices: usize,
    bands: usize,
) -> Result<()> {
    const LIMIT: usize = 128 * 1024 * 1024;
    let bytes = ports
        .checked_mul(size_of::<Z>())
        .and_then(|n| n.checked_add(size_of::<Vec<Z>>()))
        .and_then(|n| n.checked_mul(rows))
        .and_then(|n| n.checked_mul(matrices))
        .and_then(|n| n.checked_add(size_of::<T>()))
        .and_then(|n| n.checked_add(bands.checked_mul(size_of::<HbSpBand>())?))
        .and_then(|n| n.checked_mul(k));
    if bytes.is_none_or(|n| n > LIMIT) {
        return Err(error("HB hot port output exceeds memory limit"));
    }
    Ok(())
}

impl Circuit {
    // Keep parallelism at one level. Even a dense pattern here fits one
    // 1024-entry BandSolves grain. Larger solves own the pool themselves.
    fn hb_port_workers(&self, bands: usize) -> usize {
        if self.core.init.len().saturating_pow(2) <= 1024 / bands {
            self.workspace.lock().unwrap().workers.clamp(1, bands)
        } else {
            1
        }
    }

    /// Finite-offset HBSP at matched RF ports for `0 < offset_hz < f0/2`.
    /// The PAC grid is centered at the offset. Its +1 and -1 blocks carry
    /// the signal and conjugated image in the orbit's time coordinates.
    /// All incident columns use the same sampled Jacobian and sideband factors.
    /// PAC's roundoff check rejects overlapping probe grids. For a probe
    /// exactly at the pump, use [Self::hb_hot_ports].
    pub fn hb_sp(&self, orbit: &HarmonicBalance, offset_hz: f64) -> Result<HbSpPoint> {
        self.hb_sp_full(orbit, offset_hz, &[1, -1])
            .map(signal_image)
    }

    /// Finite-offset conversion matrix for an ordered, nonempty selection of
    /// distinct sideband indices in `-K..=K`, where `0 < offset_hz < f0/2`.
    /// Index zero is the unconjugated complex baseband IF at `offset_hz`.
    /// For `m >= 0` the coordinates are ordinary power waves at
    /// `m*f0 + offset_hz`. For `m < 0` they are the complex conjugates
    /// of the waves at `-(m*f0 + offset_hz)`.
    ///
    /// Each selected port and band drives one column. All columns share the
    /// full PAC system, so unselected bands still participate in conversion.
    /// An unresolved response outside the retained grid returns a harmonic
    /// truncation error. Increase the orbit's K to retain more bands.
    pub fn hb_sp_full(
        &self,
        orbit: &HarmonicBalance,
        offset_hz: f64,
        sidebands: &[i32],
    ) -> Result<HbSpFullPoint> {
        check_offset(orbit.frequency_hz, offset_hz)?;
        let bands = self.hb_sp_bands(sidebands, orbit.harmonics.len(), 1, None)?;
        let system = self.hb_sideband_system(orbit, offset_hz, SidebandAnalysis::Scattering)?;
        self.hb_sp_readout(&system, orbit.frequency_hz, sidebands, &bands)
    }

    /// Prepare scattering for multiple offsets about the verified orbit
    /// returned by [Self::harmonic_balance] for this circuit.
    pub fn hb_sp_plan(&self, orbit: &HarmonicBalance) -> Result<HbSpPlan<'_>> {
        if self.core.rf_ports.is_empty() {
            return Err(error("HBSP requires registered RF ports"));
        }
        let prepared = self.prepare_hb_conversion(orbit, SidebandAnalysis::Scattering)?;
        Ok(HbSpPlan {
            circuit: self,
            f0: orbit.frequency_hz,
            k: orbit.harmonics.len() - 1,
            prepared,
        })
    }

    fn hb_sp_bands(
        &self,
        sidebands: &[i32],
        harmonics: usize,
        points: usize,
        rows: Option<usize>,
    ) -> Result<Vec<usize>> {
        let ports = self.core.rf_ports.len();
        if ports == 0 {
            return Err(error("HBSP requires registered RF ports"));
        }
        let size = sidebands
            .len()
            .checked_mul(ports)
            .ok_or_else(|| error("HB hot port output exceeds memory limit"))?;
        check_rectangular::<HbSpFullPoint>(points, size, rows.unwrap_or(size), 1, sidebands.len())?;
        if sidebands.is_empty() {
            return Err(error("HBSP requires at least one sideband"));
        }
        for (i, &m) in sidebands.iter().enumerate() {
            if m.unsigned_abs() as usize >= harmonics {
                return Err(error(format!("HBSP sideband {m} outside retained range")));
            }
            if sidebands[..i].contains(&m) {
                return Err(error(format!("duplicate HBSP sideband {m}")));
            }
        }
        Ok(sidebands
            .iter()
            .map(|&m| ((harmonics - 1) as isize + m as isize) as usize)
            .collect())
    }

    fn hb_sp_readout(
        &self,
        system: &Conversion,
        f0: f64,
        sidebands: &[i32],
        bands: &[usize],
    ) -> Result<HbSpFullPoint> {
        let ports = &self.core.rf_ports;
        let size = bands.len() * ports.len();
        let dim = self.core.init.len();
        let mut stats = HbPacStats::default();
        let mut s = vec![vec![Z::default(); size]; size];
        let workers = self.hb_port_workers(system.frequencies().count()).min(size);
        let mut batch = vec![(Vec::new(), HbPacStats::default()); workers];
        for start in (0..size).step_by(workers) {
            let columns = &mut batch[..workers.min(size - start)];
            parallel(columns, workers, 1, |i, (x, work)| {
                let col = start + i;
                *x = system.forward_at(bands[col / ports.len()], work, |rhs| {
                    ports[col % ports.len()].hb_excite(self, rhs, Z::new(1., 0.));
                })?;
                system.check_tail(x, f0)
            })?;
            for (i, (x, _)) in columns.iter_mut().enumerate() {
                let x = std::mem::take(x);
                let col = start + i;
                for (output_side, &band) in bands.iter().enumerate() {
                    let block = &x[band * dim..(band + 1) * dim];
                    for (p, out) in ports.iter().enumerate() {
                        let row = output_side * ports.len() + p;
                        let mut wave = out.hb_wave_sum(block);
                        wave.re -= f64::from(row == col);
                        if !wave.is_finite() {
                            return Err(error("non-finite HBSP response"));
                        }
                        s[row][col] = wave;
                    }
                }
            }
        }
        for (_, work) in batch {
            stats.products += work.products;
            stats.iterations += work.iterations;
            stats.factor_nnz = work.factor_nnz;
        }
        let frequencies = band_frequencies(system);
        Ok(HbSpFullPoint {
            stats,
            bands: sidebands
                .iter()
                .zip(bands)
                .map(|(&m, &band)| HbSpBand {
                    m,
                    signed_hz: frequencies[band],
                })
                .collect(),
            s,
        })
    }

    /// Linearize the matched RF ports about this circuit's driven HB solution.
    /// Excite each port at positive harmonic `input_harmonic` (1..=K). The
    /// returned points run from output harmonic 1 through K in ascending order.
    /// The raw response obeys db = S da + T conj(da). For the phase-normalized
    /// matrices P is the unit phasor of the caller's nonzero fundamental
    /// `pump_reference`, expressed in the same time coordinates as the orbit.
    pub fn hb_hot_ports(
        &self,
        orbit: &HarmonicBalance,
        input_harmonic: usize,
        pump_reference: Z,
    ) -> Result<Vec<HotPortPoint>> {
        let ports = &self.core.rf_ports;
        if ports.is_empty() || !(1..orbit.harmonics.len()).contains(&input_harmonic) {
            return Err(error(
                "HB hot ports require registered ports and a retained positive input harmonic",
            ));
        }
        if !pump_reference.is_finite() || pump_reference == Z::default() {
            return Err(error(
                "HB hot ports require a nonzero finite pump phase reference",
            ));
        }
        check_output::<HotPortPoint>(orbit.harmonics.len() - 1, ports.len(), 4, 0)?;
        let tangent = Tangent::new(self, orbit)?;
        let angle = pump_reference.im.atan2(pump_reference.re);
        let matrix = || vec![vec![Z::default(); ports.len()]; ports.len()];
        let mut points: Vec<_> = (1..orbit.harmonics.len())
            .map(|h| HotPortPoint {
                input_harmonic,
                output_harmonic: h,
                s: matrix(),
                t: matrix(),
                s0: matrix(),
                t0: matrix(),
            })
            .collect();
        let j = Z::new(0., 1.);
        let phases: Vec<_> = (1..orbit.harmonics.len())
            .map(|h| {
                (
                    phase((input_harmonic as f64 - h as f64) * angle),
                    phase(-((h + input_harmonic) as f64) * angle),
                )
            })
            .collect();
        // A quadrature pair shares the tangent, but each solve owns its RHS.
        let workers = self
            .hb_port_workers(orbit.harmonics.len())
            .min(2 * ports.len());
        let width = workers.div_ceil(2);
        let mut solutions = vec![super::Spectrum::new(); 2 * width];
        for start in (0..ports.len()).step_by(width) {
            let batch = &mut solutions[..2 * width.min(ports.len() - start)];
            parallel(batch, workers, 1, |i, result| {
                let port = ports[start + i / 2];
                let incident = if i % 2 == 0 { Z::new(1., 0.) } else { j };
                let mut rhs = std::mem::take(result);
                for band in &mut rhs {
                    band.fill(Z::default());
                }
                super::resize_rows(&mut rhs, orbit.harmonics.len(), self.core.init.len());
                port.hb_excite(self, &mut rhs[input_harmonic], incident);
                *result = tangent.solve(rhs)?;
                Ok(())
            })?;
            for (i, [u, v]) in batch.as_chunks::<2>().0.iter().enumerate() {
                let q = start + i;
                for (point, &(direct_phase, conjugate_phase)) in points.iter_mut().zip(&phases) {
                    let h = point.output_harmonic;
                    for (p, out) in ports.iter().enumerate() {
                        let incident = f64::from(p == q && h == input_harmonic);
                        let u = out.hb_wave_sum(&u[h]) - Z::new(incident, 0.);
                        let v = out.hb_wave_sum(&v[h]) - j * incident;
                        let s = (u - j * v) * 0.5;
                        let t = (u + j * v) * 0.5;
                        point.s[p][q] = s;
                        point.t[p][q] = t;
                        point.s0[p][q] = s * direct_phase;
                        point.t0[p][q] = t * conjugate_phase;
                        if !point.s0[p][q].is_finite() || !point.t0[p][q].is_finite() {
                            return Err(error("non-finite HB hot port response"));
                        }
                    }
                }
            }
        }
        Ok(points)
    }
}

fn check_offset(f0: f64, hz: f64) -> Result<()> {
    if !(f0.is_finite() && hz > 0. && hz < f0 * 0.5) {
        return Err(error("HBSP requires 0 < offset_hz < f0/2"));
    }
    Ok(())
}

fn band_frequencies(system: &Conversion) -> [f64; 2 * super::MAX_HARMONICS + 1] {
    let mut frequencies = [0.; 2 * super::MAX_HARMONICS + 1];
    for (out, hz) in frequencies.iter_mut().zip(system.frequencies()) {
        *out = hz;
    }
    frequencies
}

// Keep only indices into the already budgeted output. Repeated frequencies
// need owned rows but no new factors, Krylov solves or tail checks.
fn sweep_offsets<T: Clone>(offsets: &[f64], solve: impl Fn(f64) -> Result<T>) -> Result<Vec<T>> {
    if offsets.windows(2).all(|w| w[0] < w[1]) {
        return offsets.iter().copied().map(solve).collect();
    }
    let mut seen = std::collections::BTreeMap::new();
    let mut points: Vec<T> = Vec::with_capacity(offsets.len());
    for &hz in offsets {
        let i = *seen.entry(hz.to_bits()).or_insert(points.len());
        points.push(if i == points.len() {
            solve(hz)?
        } else {
            points[i].clone()
        });
    }
    Ok(points)
}

impl HbSpPlan<'_> {
    /// Evaluate [Circuit::hb_sp] at each offset in Hz, preserving order and duplicates.
    pub fn sweep(&self, offsets: &[f64]) -> Result<Vec<HbSpPoint>> {
        self.sweep_points(offsets, &[1, -1], signal_image)
    }

    /// Evaluate [Circuit::hb_sp_full] at each offset with the same ordered
    /// sideband selection. An empty offset slice returns an empty result.
    pub fn sweep_full(&self, offsets: &[f64], sidebands: &[i32]) -> Result<Vec<HbSpFullPoint>> {
        self.sweep_points(offsets, sidebands, std::convert::identity)
    }

    /// Select band-major output row indices of sweep_full. Sparse readouts
    /// use one adjoint each. Full columns retain the omitted-band tail test.
    pub fn sweep_rows(
        &self,
        offsets: &[f64],
        sidebands: &[i32],
        rows: &[usize],
    ) -> Result<Vec<HbSpFullPoint>> {
        let ports = &self.circuit.core.rf_ports;
        let bands =
            self.circuit
                .hb_sp_bands(sidebands, self.k + 1, offsets.len(), Some(rows.len()))?;
        let size = bands.len() * ports.len();
        if rows
            .iter()
            .enumerate()
            .any(|(i, &r)| r >= size || rows[..i].contains(&r))
        {
            return Err(error("invalid HBSP output rows"));
        }
        if rows.len() == size {
            let mut points = self.sweep_full(offsets, sidebands)?;
            for p in &mut points {
                p.s = rows.iter().map(|&r| std::mem::take(&mut p.s[r])).collect();
            }
            Ok(points)
        } else {
            sweep_offsets(offsets, |hz| {
                check_offset(self.f0, hz)?;
                SidebandAnalysis::Scattering.check_center(self.f0, hz, self.k)?;
                let system = self.prepared.at_center(self.circuit, self.f0, self.k, hz)?;
                let mut stats = HbPacStats::default();
                let mut s = vec![vec![Z::default(); size]; rows.len()];
                for (&row, out) in rows.iter().zip(&mut s) {
                    let port = ports[row % ports.len()];
                    let selector = self.circuit.output_selector((port.p, port.n))?;
                    let lambda =
                        system.adjoint_at(bands[row / ports.len()], &selector, &mut stats)?;
                    for (col, wave) in out.iter_mut().enumerate() {
                        let input = ports[col % ports.len()];
                        let start = bands[col / ports.len()] * selector.len();
                        let at = |node| {
                            let r = self.circuit.residual_row(node);
                            if r == GROUND {
                                Z::default()
                            } else {
                                lambda[start + r.0]
                            }
                        };
                        *wave = (at(input.p) - at(input.n)).conj()
                            * input.inv_root()
                            * port.inv_root()
                            * 2.;
                        wave.re -= f64::from(row == col);
                        if !wave.is_finite() {
                            return Err(error("non-finite HBSP response"));
                        }
                    }
                }
                let frequencies = band_frequencies(&system);
                Ok(HbSpFullPoint {
                    stats,
                    s,
                    bands: sidebands
                        .iter()
                        .zip(&bands)
                        .map(|(&m, &i)| HbSpBand {
                            m,
                            signed_hz: frequencies[i],
                        })
                        .collect(),
                })
            })
        }
    }

    fn sweep_points<T: Clone>(
        &self,
        offsets: &[f64],
        sidebands: &[i32],
        point: impl Fn(HbSpFullPoint) -> T,
    ) -> Result<Vec<T>> {
        let bands = self
            .circuit
            .hb_sp_bands(sidebands, self.k + 1, offsets.len(), None)?;
        for &hz in offsets {
            check_offset(self.f0, hz)?;
            SidebandAnalysis::Scattering.check_center(self.f0, hz, self.k)?;
        }
        sweep_offsets(offsets, |hz| {
            let system = self.prepared.at_center(self.circuit, self.f0, self.k, hz)?;
            self.circuit
                .hb_sp_readout(&system, self.f0, sidebands, &bands)
                .map(&point)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn hot_output_preflight_accounts_for_all_harmonics_and_matrices() {
        assert!(check_output::<HotPortPoint>(1, 1024, 4, 0).is_ok());
        assert!(check_output::<HotPortPoint>(31, 1024, 4, 0).is_err());
        assert!(check_output::<HotPortPoint>(1, usize::MAX, 4, 0).is_err());
    }
    #[test]
    fn offset_scattering_preflights_signal_and_image_ports_before_conversion() -> Result<()> {
        assert!(check_output::<HbSpPoint>(1, 2048, 1, 0).is_ok());
        let mut builder = crate::CircuitBuilder::new();
        let node = builder.node("port");
        for _ in 0..1450 {
            builder.rf_port(node, GROUND, 50., 0.)?;
        }
        let circuit = builder.build()?;
        let orbit = HarmonicBalance {
            frequency_hz: 1.,
            harmonics: vec![],
            fft_size: 0,
        };
        let err = circuit.hb_sp(&orbit, 0.25).unwrap_err();
        assert!(
            err.to_string().contains("output exceeds memory limit"),
            "{err}"
        );
        Ok(())
    }
}
