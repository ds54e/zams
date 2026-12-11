//! Linear conversion about a forced HB orbit. Only the orbit and its real
//! device Jacobians have conjugate symmetry. The probe envelope is complex.
use super::super::lti::XfDrive;
use super::{fft, synthesize, Circuit, HarmonicBalance, Jacobian, GROUND, Z};
use crate::floquet::gmres;
use crate::linear::parallel;
use crate::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};
use crate::{error, Node, Result, XfPoint, XfTable};
use std::f64::consts::TAU;

struct Sideband {
    frequency_hz: f64,
    jw: Z,
    lu: ComplexGpLu,
}

struct Coupling {
    row: usize,
    col: usize,
    g: Z,
    c: Z,
}

#[derive(Clone, Copy)]
enum Operator {
    Forward,
    Adjoint,
}

pub(super) struct Conversion {
    dim: usize,
    bands: Vec<Sideband>,
    // Sparse Fourier coefficients for positive h-l. Negative differences
    // use their conjugates, since the time-domain Jacobians are real.
    shifts: Vec<Vec<Coupling>>,
}

fn overlapping_grids(f0: f64, f_in: f64, k: usize) -> bool {
    (0..=2 * k).any(|m| {
        (2. * f_in.abs() - m as f64 * f0).abs() <= 16. * f64::EPSILON * (m.max(1) as f64 * f0)
    })
}

// Resolve all retained harmonic differences through ±2K with distinct bins.
pub(super) fn conversion_grid(k: usize) -> usize {
    (4 * k + 1).next_power_of_two().max(16)
}

impl Circuit {
    /// Linearize about this circuit's single-tone HB solution. `rhs` gives the
    /// complex additive MNA drive at `f_in` in Hz, referred to time zero.
    /// Returns independent complex MNA vectors in increasing frequency order:
    /// block `h + K` is at `f_in + h * orbit.frequency_hz`, for `h = -K..=K`
    /// and `K = orbit.harmonics.len() - 1`.
    ///
    /// For a weak real cosine of peak amplitude A, inject A/2 at +f2.
    /// For `K >= 2` and `0 < f2 < 2*f0`, the IM3 coefficient at `2*f0 - f2`
    /// is the conjugate of block `K - 2`. A single solve gives both quadratures.
    /// Overlapping positive- and negative-drive grids (`2*f_in = m*f0` with
    /// `|m| <= 2K`) are rejected within frequency roundoff. Returns an
    /// unresolved Jacobian error if independent sampling grids disagree on a
    /// retained conductance or charge coefficient beyond tolerance.
    pub fn hb_pac(&self, orbit: &HarmonicBalance, f_in: f64, rhs: &[Z]) -> Result<Vec<Vec<Z>>> {
        let dim = self.core.init.len();
        if rhs.len() != dim || rhs.iter().any(|z| !z.is_finite()) {
            return Err(error("invalid HB PAC drive"));
        }
        let system = self.hb_conversion(orbit, f_in)?;
        let k = orbit.harmonics.len() - 1;
        let mut drive = vec![Z::default(); (2 * k + 1) * dim];
        for (i, &v) in rhs.iter().enumerate() {
            let row = self.residual_row(Node(i));
            if row != GROUND {
                drive[k * dim + row.0] += v;
            }
        }
        let x = system.solve(drive, Operator::Forward)?;
        Ok(x.chunks_exact(dim).map(<[_]>::to_vec).collect())
    }

    /// Transfer to V(output.0) - V(output.1) at `f_out` Hz about a forced HB orbit.
    /// Row `l + K` of the returned table corresponds to unit complex drives at the
    /// signed input frequency `f_out + l * orbit.frequency_hz`, for `-K <= l <= K`.
    /// Source order, polarity and RF port normalization follow [Self::xf_sweep].
    /// One Hermitian adjoint solve with the readout in the center block (index K)
    /// gives all gains as `λᴴ b` for the unit source columns in each input block.
    /// The orbit resolution and non-overlap requirements are those of [Self::hb_pac].
    pub fn hb_pxf(
        &self,
        orbit: &HarmonicBalance,
        f_out: f64,
        output: (Node, Node),
    ) -> Result<XfTable> {
        let selector = self.output_selector(output)?;
        let system = self.hb_conversion(orbit, f_out)?;
        let (sources, drives) = self.xf_drives();
        let points = system.pxf(&selector, &drives)?;
        Ok(XfTable { sources, points })
    }

    fn hb_conversion(&self, orbit: &HarmonicBalance, hz: f64) -> Result<Conversion> {
        self.hb_sideband_system(orbit, hz, true)
    }

    pub(super) fn hb_sideband_system(
        &self,
        orbit: &HarmonicBalance,
        center_hz: f64,
        isolated_probe: bool,
    ) -> Result<Conversion> {
        let dim = self.core.init.len();
        let k = orbit.harmonics.len().saturating_sub(1);
        let f0 = orbit.frequency_hz;
        if let Some(control) = self.hb_transient_control {
            return Err(error(format!("HB conversion does not support {control}")));
        }
        if !(1..=31).contains(&k)
            || !center_hz.is_finite()
            || orbit
                .harmonics
                .iter()
                .any(|b| b.len() != dim || b.iter().any(|z| !z.is_finite()))
        {
            return Err(error("invalid HB conversion orbit or frequency"));
        }
        self.hb_forcing(f0, k)?;
        // PAC/PXF distinguish a real probe from its conjugate. Time-average
        // noise uses the covariance on one signed grid, even at DC or f0/2.
        if isolated_probe && overlapping_grids(f0, center_hz, k) {
            return Err(error(
                "HB conversion half-integer aliasing: 2*center_hz = m*f0 with |m| <= 2K",
            ));
        }
        if !isolated_probe {
            let mut bias: Vec<_> = orbit.harmonics[0].iter().map(|z| z.re).collect();
            for band in &orbit.harmonics[1..] {
                for (v, z) in bias.iter_mut().zip(band) {
                    *v += 2. * z.re;
                }
            }
            zams_api::noise::with_white_noise_requirement("HB PNoise", || {
                self.require_white_device_noise(&bias, "HB PNoise")
            })?;
        }
        let n = conversion_grid(k);
        let mut local = self.worker_clone()?;
        if !local.osdi_periodic_memoryless() {
            return Err(error("HB conversion requires memoryless OSDI instances"));
        }
        local.hb_instantaneous();
        // Offset by an irrational fraction of the coarse spacing. Aliasing
        // a pump harmonic into DC now changes its sampled phase.
        let offset = TAU * std::f64::consts::FRAC_1_SQRT_2 / n as f64;
        let mut shifted = orbit.harmonics.clone();
        for (h, column) in shifted.iter_mut().enumerate().skip(1) {
            let rotation = super::phase(h as f64 * offset);
            for v in column {
                *v = *v * rotation;
            }
        }
        let sample = |harmonics: &[Vec<Z>], count| {
            synthesize(harmonics, count)
                .into_iter()
                .map(|x| local.transient_jacobians(0., &x))
                .collect::<Result<Vec<_>>>()
        };
        // The odd verification size is coprime to the shifted radix-two grid.
        // A multiple of the coarse grid need not be DC on the fine grid.
        let samples = sample(&orbit.harmonics, (2 * n).max(64) + 1)?;
        let check = sample(&shifted, n)?;
        if !isolated_probe {
            super::stability::check(self, &samples, &check, f0)?;
        }
        Conversion::new(self, samples, check, offset, k, f0, center_hz)
    }
}

// Compare each retained coefficient, allowing relative error and the roundoff
// of transforming this particular matrix entry (in its own physical units).
fn checked_fft(fine: &mut [Z], coarse: &mut [Z], rotations: &[Z]) -> Result<()> {
    let peak = fine
        .iter()
        .chain(coarse.iter())
        .map(|z| z.re.abs())
        .fold(0., f64::max);
    fft(coarse, false);
    fft(fine, false);
    let floor = 32. * f64::EPSILON * peak;
    for (h, &rotation) in rotations.iter().enumerate() {
        if !fine[h].is_finite()
            || !coarse[h].is_finite()
            || (fine[h] - coarse[h] * rotation).abs() > floor + 1e-8 * fine[h].abs()
        {
            return Err(error(format!(
                "unresolved HB PAC Jacobian harmonic {h} on {} and {} samples",
                coarse.len(),
                fine.len()
            )));
        }
    }
    Ok(())
}

impl Conversion {
    fn new(
        circuit: &Circuit,
        samples: Vec<Jacobian>,
        check: Vec<Jacobian>,
        offset: f64,
        k: usize,
        f0: f64,
        center_hz: f64,
    ) -> Result<Self> {
        // The stamped MNA pattern reserves all device and remote-wave slots.
        let pattern = CscPattern::from_matrix(&samples[0].0)?.pattern;
        let mut means = Vec::with_capacity(pattern.row_idx.len());
        let mut shifts: Vec<Vec<Coupling>> = (0..2 * k).map(|_| Vec::new()).collect();
        let mut g = vec![Z::default(); samples.len()];
        let mut c = g.clone();
        let mut check_g = vec![Z::default(); check.len()];
        let mut check_c = check_g.clone();
        let rotations: Vec<_> = (0..=2 * k)
            .map(|h| super::phase(-(h as f64) * offset))
            .collect();
        for (col, range) in pattern.col_ptr.windows(2).enumerate() {
            for &row in &pattern.row_idx[range[0]..range[1]] {
                for (i, (jf, jq)) in samples.iter().enumerate() {
                    g[i] = Z::new(jf.get(row, col), 0.);
                    c[i] = Z::new(jq.get(row, col), 0.);
                }
                for (i, (jf, jq)) in check.iter().enumerate() {
                    check_g[i] = Z::new(jf.get(row, col), 0.);
                    check_c[i] = Z::new(jq.get(row, col), 0.);
                }
                // Separate transforms preserve the precision of small charges.
                checked_fft(&mut g, &mut check_g, &rotations)?;
                checked_fft(&mut c, &mut check_c, &rotations)?;
                means.push((g[0].re, c[0].re));
                for (d, terms) in shifts.iter_mut().enumerate() {
                    let (g, c) = (g[d + 1], c[d + 1]);
                    if g != Z::default() || c != Z::default() {
                        terms.push(Coupling { row, col, g, c });
                    }
                }
            }
        }
        drop(samples);
        drop(check);

        let mut bands = Vec::with_capacity(2 * k + 1);
        let mut waves = Vec::with_capacity(2 * k + 1);
        for h in -(k as i32)..=k as i32 {
            let hz = f64::from(h).mul_add(f0, center_hz);
            let omega = TAU * hz;
            if !omega.is_finite() {
                return Err(error("HB conversion sideband frequency overflow"));
            }
            waves.push(circuit.hb_wave_terms(hz)?);
            bands.push(Sideband {
                frequency_hz: hz,
                jw: Z::new(0., omega),
                lu: ComplexGpLu::analyze(&pattern)?,
            });
        }
        let workers = circuit.workspace.lock().unwrap().workers;
        parallel(&mut bands, workers, 1, |index, band| {
            let mut diagonal: Vec<_> = means
                .iter()
                .map(|&(g, c)| Z::new(g, band.jw.im * c))
                .collect();
            for &(row, col, gain) in &waves[index] {
                let start = pattern.col_ptr[col];
                let offset = pattern.row_idx[start..pattern.col_ptr[col + 1]]
                    .binary_search(&row)
                    .map_err(|_| error("missing HB conversion wave stamp slot"))?;
                diagonal[start + offset] += gain;
            }
            band.lu.factor(&diagonal).map_err(|e| {
                error(format!(
                    "HB conversion sideband {} preconditioner: {e}",
                    index as i32 - k as i32
                ))
            })
        })?;
        Ok(Self {
            dim: pattern.n,
            bands,
            shifts,
        })
    }

    pub(super) fn frequencies(&self) -> impl Iterator<Item = f64> + '_ {
        self.bands.iter().map(|band| band.frequency_hz)
    }

    pub(super) fn readout_adjoint(&self, selector: &[Z]) -> Result<Vec<Z>> {
        let k = self.bands.len() / 2;
        let mut c = vec![Z::default(); self.bands.len() * self.dim];
        c[k * self.dim..(k + 1) * self.dim].copy_from_slice(selector);
        self.solve(c, Operator::Adjoint)
    }

    fn pxf(&self, selector: &[Z], drives: &[XfDrive]) -> Result<Vec<XfPoint>> {
        let lambda = self.readout_adjoint(selector)?;
        let mut points = Vec::with_capacity(self.bands.len());
        for (band, weights) in self.bands.iter().zip(lambda.chunks_exact(self.dim)) {
            // The unit MNA source columns b are real, so λᴴ b = conj(bᵀ λ).
            let gains: Vec<_> = drives
                .iter()
                .map(|drive| drive.project(weights).conj())
                .collect();
            if gains.iter().any(|z| !z.is_finite()) {
                return Err(error("non-finite HB PXF gain"));
            }
            points.push(XfPoint {
                frequency_hz: band.frequency_hz,
                gains,
            });
        }
        Ok(points)
    }

    fn mixing_product(&self, x: &[Z], op: Operator) -> Vec<Z> {
        let n = self.dim;
        let mut y = vec![Z::default(); x.len()];
        for (index, terms) in self.shifts.iter().enumerate() {
            let shift = index + 1;
            for term in terms {
                for lo in 0..self.bands.len() - shift {
                    let hi = lo + shift;
                    let up = term.g + self.bands[hi].jw * term.c;
                    let down = term.g.conj() + self.bands[lo].jw * term.c.conj();
                    match op {
                        Operator::Forward => {
                            y[hi * n + term.row] += up * x[lo * n + term.col];
                            y[lo * n + term.row] += down * x[hi * n + term.col];
                        }
                        Operator::Adjoint => {
                            // Aᴴ[l,h] = G[h-l]ᴴ - j ω_h C[h-l]ᴴ uses the
                            // primal row frequency h even after swapping indices.
                            y[lo * n + term.col] += up.conj() * x[hi * n + term.row];
                            y[hi * n + term.col] += down.conj() * x[lo * n + term.row];
                        }
                    }
                }
            }
        }
        y
    }

    fn precondition(&self, v: &mut [Z], op: Operator) {
        let mut work = vec![Z::default(); self.dim];
        for (band, block) in self.bands.iter().zip(v.chunks_exact_mut(self.dim)) {
            match op {
                Operator::Forward => band.lu.solve(block, &mut work),
                Operator::Adjoint => {
                    // D⁻ᴴ v = conj(D⁻ᵀ conj(v)), including all wave stamps.
                    for z in block.iter_mut() {
                        *z = z.conj();
                    }
                    band.lu.solve_transpose(block, &mut work);
                    for z in block {
                        *z = z.conj();
                    }
                }
            }
        }
    }

    fn solve(&self, mut x: Vec<Z>, op: Operator) -> Result<Vec<Z>> {
        // Write J = D + E. The diagonal solution x0 = D^-1 b leaves only
        // -E x0 as the residual. This resolves even weak conversion relative
        // to the sidebands themselves rather than the much larger carrier.
        self.precondition(&mut x, op);
        let mut residual = self.mixing_product(&x, op);
        self.precondition(&mut residual, op);
        let rhs: Vec<_> = residual.iter().flat_map(|z| [-z.re, -z.im]).collect();
        // In real GMRES coordinates each unknown has both quadratures,
        // including h=0. Apply D^-1 J = I + D^-1 E without assembling J.
        let dx = gmres(&rhs, 1e-14, |v| {
            let z: Vec<_> = v
                .as_chunks::<2>()
                .0
                .iter()
                .map(|&[re, im]| Z::new(re, im))
                .collect();
            let mut ez = self.mixing_product(&z, op);
            self.precondition(&mut ez, op);
            z.iter()
                .zip(ez)
                .flat_map(|(a, b)| [a.re + b.re, a.im + b.im])
                .collect()
        })?;
        for (v, &[re, im]) in x.iter_mut().zip(dx.as_chunks::<2>().0) {
            *v += Z::new(re, im);
        }
        if x.iter().any(|z| !z.is_finite()) {
            return Err(error("non-finite HB conversion solution"));
        }
        Ok(x)
    }
}

#[cfg(test)]
#[path = "pxf_tests.rs"]
mod pxf_tests;

#[cfg(test)]
mod tests {
    use super::overlapping_grids;

    #[test]
    fn decimal_half_harmonics_allow_for_frequency_roundoff() {
        let f0 = 0.1;
        for alias in [0.15_f64, 0.3] {
            for sign in [-1., 1.] {
                for f in [alias, alias.next_up(), alias.next_down().next_down()] {
                    assert!(overlapping_grids(f0, sign * f, 3));
                }
                for offset in [-1e-13, 1e-13] {
                    assert!(!overlapping_grids(f0, sign * alias + offset * f0, 3));
                }
            }
        }
        assert!(overlapping_grids(f0, f64::EPSILON * f0, 3));
        assert!(!overlapping_grids(f0, 1e-13 * f0, 3));
    }
}
