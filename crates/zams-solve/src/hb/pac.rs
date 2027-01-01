//! Linear conversion about a forced HB orbit. Only the orbit and its real
//! device Jacobians have conjugate symmetry. The probe envelope is complex.
use super::super::lti::XfDrive;
use super::tangent::ChargeKnees;
use super::{fft, BandSolves, Circuit, HarmonicBalance, Jacobian, Operator, GROUND, Z};
use crate::floquet::GmresWorkspace;
use crate::linear::parallel;
use crate::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};
use crate::{api::AmsError, error, Node, Result, XfPoint, XfSource, XfTable};
use std::f64::consts::TAU;
use std::sync::{Arc, OnceLock};

#[path = "pac_grid.rs"]
mod grid;
use grid::CsrToCscSlots;
pub(super) use grid::GridTransform;

struct Sideband {
    frequency_hz: f64,
    jw: Z,
    lu: ComplexGpLu,
    waves: Vec<super::WaveTerm>,
}

struct Coupling {
    row: usize,
    col: usize,
    g: Z,
    c: Z,
}

// In both one and two dimensions, real time-domain Jacobians supply the
// conjugate coefficient for the opposite shift. Store each pair only once.
struct MixingShift {
    // Empty on the uniform single-tone grid, where hi = lo + shift.
    pairs: Vec<(usize, usize)>,
    terms: Vec<Coupling>,
}

pub(super) struct FourierBin {
    pub fine: usize,
    pub coarse: usize,
    pub derotate: Z,
}

pub(super) struct ConversionLayout {
    pub knees: ChargeKnees,
    // First bin is DC. Each subsequent bin is the difference hi - lo for
    // every (lo, hi) pair at the corresponding position in pairs.
    pub bins: Vec<FourierBin>,
    pub pairs: Vec<Vec<(usize, usize)>>,
}

impl ConversionLayout {
    fn single_tone(k: usize, offset: f64, knees: ChargeKnees) -> Self {
        Self {
            knees,
            bins: (0..=2 * k)
                .map(|h| FourierBin {
                    fine: h,
                    coarse: h,
                    derotate: super::phase(-(h as f64) * offset),
                })
                .collect(),
            pairs: vec![Vec::new(); 2 * k],
        }
    }
}

#[derive(Clone, Copy)]
pub(super) enum SidebandAnalysis {
    Probe,
    Noise,
    Scattering,
    Autonomous,
}

pub(super) struct PreparedConversion {
    pattern: CscPattern,
    // Offset sweeps reuse the same analysis across calls to factor().
    prototype: OnceLock<Result<ComplexGpLu>>,
    terms: Arc<ConversionTerms>,
}

// Only broadband disagreement in AC bins can request more samples. Keep
// this separate from a failed check, which must abort even on a coarse grid.
#[derive(Debug)]
pub(super) enum GridError {
    Failed(AmsError),
    Refine(AmsError),
}

impl From<AmsError> for GridError {
    fn from(err: AmsError) -> Self {
        Self::Failed(err)
    }
}

impl GridError {
    pub(super) fn into_error(self) -> AmsError {
        match self {
            Self::Failed(e) | Self::Refine(e) => e,
        }
    }
}

type GridResult<T> = std::result::Result<T, GridError>;

impl std::fmt::Debug for PreparedConversion {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.debug_struct("PreparedConversion")
            .field("order", &(self.terms.shifts.len() / 2))
            .finish_non_exhaustive()
    }
}

struct ConversionTerms {
    open: super::drive::OpenResistors,
    means: Vec<(f64, f64)>,
    // For constant tangents the sampled G and C are exact means. Keep them
    // for the noise residual without changing the PAC Fourier coefficients.
    constant: Option<Vec<(f64, f64)>>,
    // Fine, unshifted Jacobians for the HBSP omitted-band residual.
    tail_samples: Vec<Jacobian>,
    // Sparse Fourier coefficients for positive h-l. Negative differences
    // use their conjugates, since the time-domain Jacobians are real.
    shifts: Vec<MixingShift>,
}

pub(super) struct Conversion {
    solves: BandSolves,
    dim: usize,
    bands: Vec<Sideband>,
    phase: Option<PhasePreconditioner>,
    terms: Arc<ConversionTerms>,
    diagonals: Vec<Vec<Z>>,
    scratch: std::sync::Mutex<SolveScratch>,
}

#[derive(Default)]
struct SolveScratch {
    workspace: GmresWorkspace,
    work: Vec<Z>,
    mixed: Vec<Z>,
    z: Vec<Z>,
    rhs: Vec<f64>,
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

/// Fourier coefficients and symbolic analysis for repeated PAC/PXF solves.
pub struct HbPacPlan<'a> {
    circuit: &'a Circuit,
    prepared: PreparedConversion,
    f0: f64,
    k: usize,
}

/// Work on a conversion grid. Iterations and mixing products accumulate
/// over all solves. The diagonal LU entry count includes both diagonals once.
#[derive(Clone, Copy, Debug, Default)]
pub struct HbPacStats {
    pub iterations: usize,
    pub products: usize,
    pub factor_nnz: usize,
}

impl HbPacPlan<'_> {
    fn at_center(&self, hz: f64) -> Result<Conversion> {
        SidebandAnalysis::Probe.check_center(self.f0, hz, self.k)?;
        self.prepared.at_center(self.circuit, self.f0, self.k, hz)
    }
    /// Return offsets in order. Refresh all numeric pivots at each center.
    pub fn sweep(&self, centers: &[f64], rhs: &[Z]) -> Result<Vec<Vec<Vec<Z>>>> {
        if centers.is_empty() {
            return Ok(Vec::new());
        }
        self.check_drive(0, rhs)?;
        for &hz in centers {
            SidebandAnalysis::Probe.check_center(self.f0, hz, self.k)?;
        }
        self.prepared
            .sweep(self.circuit, self.f0, self.k, centers, |system, _| {
                system.pac(self.circuit, rhs)
            })
    }
    pub fn pac(&self, hz: f64, rhs: &[Z]) -> Result<Vec<Vec<Z>>> {
        self.pac_at_band(hz, 0, rhs).map(|p| p.0)
    }
    /// Excite a signed band without recentering the finite conversion grid.
    pub fn pac_at_band(&self, hz: f64, l: i32, rhs: &[Z]) -> Result<(Vec<Vec<Z>>, HbPacStats)> {
        self.check_drive(l, rhs)?;
        let system = self.at_center(hz)?;
        system.pac_band(self.circuit, (self.k as i32 + l) as usize, rhs)
    }
    fn check_drive(&self, l: i32, rhs: &[Z]) -> Result<()> {
        // PXF and incremental HB verification also prepare this plan.
        self.circuit.reject_bjt_ptf("HB PAC")?;
        if l.unsigned_abs() as usize > self.k
            || rhs.len() != self.prepared.pattern.n
            || rhs.iter().any(|z| !z.is_finite())
        {
            return Err(error("invalid HB PAC band or drive"));
        }
        Ok(())
    }
    pub fn pxf(&self, hz: f64, output: (Node, Node)) -> Result<XfTable> {
        self.pxf_with_stats(hz, output).map(|p| p.0)
    }
    pub fn pxf_with_stats(&self, hz: f64, output: (Node, Node)) -> Result<(XfTable, HbPacStats)> {
        let selector = self.circuit.output_selector(output)?;
        let system = self.at_center(hz)?;
        let (sources, drives) = self.circuit.xf_drives();
        let mut stats = HbPacStats::default();
        let points = system.pxf_counted(&selector, &drives, &mut stats)?;
        Ok((XfTable { sources, points }, stats))
    }
}

impl Circuit {
    pub fn hb_pac_plan(&self, orbit: &HarmonicBalance) -> Result<HbPacPlan<'_>> {
        Ok(HbPacPlan {
            circuit: self,
            prepared: self.prepare_hb_conversion(orbit, SidebandAnalysis::Probe)?,
            f0: orbit.frequency_hz,
            k: orbit.harmonics.len() - 1,
        })
    }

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
        self.reject_bjt_ptf("HB PAC")?;
        let dim = self.core.init.len();
        if rhs.len() != dim || rhs.iter().any(|z| !z.is_finite()) {
            return Err(error("invalid HB PAC drive"));
        }
        let system = self.hb_conversion(orbit, f_in)?;
        system.pac(self, rhs)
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
        self.hb_transfers(orbit, f_out, output, SidebandAnalysis::Probe, &[])
    }

    /// Signed transfer table as in hb_pxf, with the orbit certified
    /// against a single neutral phase mode instead of a periodic drive.
    pub fn hb_auto_pxf(
        &self,
        orbit: &HarmonicBalance,
        f_out: f64,
        output: (Node, Node),
    ) -> Result<XfTable> {
        let mut table =
            self.hb_transfers(orbit, f_out, output, SidebandAnalysis::Autonomous, &[])?;
        // Solve on the same basis as the timing adjoint, then report -K..K.
        let skip = table.points.len() / 2 - (orbit.harmonics.len() - 1);
        table.points.truncate(table.points.len() - skip);
        table.points.drain(..skip);
        Ok(table)
    }

    /// Fractional AM and phase (radians) per unit source at a positive offset.
    /// On the grid centered at the drive, bands +1 and -1 are the upper
    /// sideband and the conjugate of the lower sideband. Combine the readouts
    /// before solving so the phase pole cancels in the AM right-hand side.
    pub fn hb_auto_modulation(
        &self,
        orbit: &HarmonicBalance,
        offset_hz: f64,
        output: (Node, Node),
    ) -> Result<Vec<(XfSource, Z, Z)>> {
        if !(offset_hz > 0. && offset_hz < orbit.frequency_hz / 2.) {
            return Err(super::HbInputDiagnostic::InvalidFrequency
                .error("autonomous PXF requires 0 < offset < f0/2"));
        }
        let selector = self.output_selector(output)?;
        let system = self.hb_sideband_system(orbit, offset_hz, SidebandAnalysis::Autonomous)?;
        let y = orbit
            .resolved_carrier(output)
            .ok_or_else(|| error("unresolved PXF carrier"))?;
        let k = system.bands.len() / 2;
        let n = system.dim;
        let (sources, drives) = self.xf_drives();
        let readout = |weight: Z| -> Result<Vec<Z>> {
            let mut rhs = vec![Z::default(); system.bands.len() * n];
            for (i, &v) in selector.iter().enumerate() {
                let upper = (v * weight / y).conj();
                rhs[(k + 1) * n + i] = upper;
                rhs[(k - 1) * n + i] = upper.conj();
            }
            let h = system.solve_counted(rhs, Operator::Adjoint, &mut HbPacStats::default())?;
            let input = &h[k * n..(k + 1) * n];
            Ok(drives.iter().map(|d| d.project(input).conj()).collect())
        };
        let am = readout(Z::new(0.5, 0.))?;
        let pm = readout(Z::new(0., -0.5))?;
        Ok(sources
            .into_iter()
            .zip(am)
            .zip(pm)
            .map(|((s, a), p)| (s, a, p))
            .collect())
    }

    /// Signed source gains for attribution of time-averaged HB noise. Unlike
    /// [Self::hb_pxf], these act on a single covariance grid, so conjugate
    /// overlap at DC and multiples of half the pump frequency is valid.
    /// Gains within roundoff of zero relative to that source's strongest
    /// sideband are returned as zero so they cannot serve as noise references.
    pub fn hb_noise_transfers(
        &self,
        orbit: &HarmonicBalance,
        f_out: f64,
        output: (Node, Node),
    ) -> Result<XfTable> {
        self.hb_noise_transfers_with_rows(orbit, f_out, output, &[])
    }

    /// Include unit RHS drives in assembled row order for noise attribution.
    /// These columns need no physical source or modification of the orbit.
    pub fn hb_noise_transfers_with_rows(
        &self,
        orbit: &HarmonicBalance,
        f_out: f64,
        output: (Node, Node),
        row_names: &[String],
    ) -> Result<XfTable> {
        let mut table =
            self.hb_transfers(orbit, f_out, output, SidebandAnalysis::Noise, row_names)?;
        // A balanced mixer can leave roundoff in a cancelled band. Noise
        // referral divides by |gain|². Scale each source separately so a
        // weak source remains usable alongside a much stronger one.
        for i in 0..table.sources.len() {
            let peak = table
                .points
                .iter()
                .map(|p| p.gains[i].re.abs().max(p.gains[i].im.abs()))
                .fold(0., f64::max);
            for p in &mut table.points {
                if p.gains[i].abs() <= 8. * f64::EPSILON * peak {
                    p.gains[i] = Z::default();
                }
            }
        }
        Ok(table)
    }

    fn hb_transfers(
        &self,
        orbit: &HarmonicBalance,
        f_out: f64,
        output: (Node, Node),
        analysis: SidebandAnalysis,
        row_names: &[String],
    ) -> Result<XfTable> {
        let selector = self.output_selector(output)?;
        if !row_names.is_empty() && row_names.len() != selector.len() {
            return Err(error("HB noise drive count does not match assembled rows"));
        }
        let system = self.hb_sideband_system(orbit, f_out, analysis)?;
        let (mut sources, mut drives) = self.xf_drives();
        for (i, name) in row_names.iter().enumerate() {
            sources.push(XfSource::Current(name.clone()));
            drives.push(self.xf_row_drive(Node(i)));
        }
        // Attribution must use the same refined transfer as the PSD,
        // including the low words on differential drive rows.
        let center = match analysis {
            SidebandAnalysis::Noise => system.uncoupled_center(),
            _ => None,
        };
        let points = if let Some(adjoint) = center {
            let h = adjoint(&selector)?;
            let gains: Vec<_> = drives.iter().map(|drive| drive.project_noise(&h)).collect();
            if gains.iter().any(|z| !z.is_finite()) {
                return Err(error("non-finite HB noise gain"));
            }
            let mut points: Vec<_> = system
                .frequencies()
                .map(|frequency_hz| XfPoint {
                    frequency_hz,
                    gains: vec![Z::default(); drives.len()],
                })
                .collect();
            points[orbit.harmonics.len() - 1].gains = gains;
            points
        } else {
            system.pxf(&selector, &drives)?
        };
        Ok(XfTable { sources, points })
    }

    pub(super) fn hb_conversion(&self, orbit: &HarmonicBalance, hz: f64) -> Result<Conversion> {
        self.hb_sideband_system(orbit, hz, SidebandAnalysis::Probe)
    }

    pub(super) fn hb_sideband_system(
        &self,
        orbit: &HarmonicBalance,
        center_hz: f64,
        analysis: SidebandAnalysis,
    ) -> Result<Conversion> {
        let k = orbit.harmonics.len().saturating_sub(1);
        analysis.check_center(orbit.frequency_hz, center_hz, k)?;
        let adjoint = matches!(analysis, SidebandAnalysis::Autonomous)
            .then(|| self.cached_adjoint(orbit))
            .transpose()?;
        let mut system = if let Some(plan) = adjoint.as_ref().and_then(|a| a.conversion.as_ref()) {
            let order = plan.terms.shifts.len() / 2;
            if overlapping_grids(orbit.frequency_hz, center_hz, order) {
                return Err(error("overlapping autonomous HB conversion sidebands"));
            }
            plan.at_center(self, orbit.frequency_hz, order, center_hz)?
        } else {
            self.prepare_hb_conversion(orbit, analysis)?.at_center(
                self,
                orbit.frequency_hz,
                k,
                center_hz,
            )?
        };
        if let Some(a) = adjoint {
            // Locate the baseband on both drive- and carrier-centered grids.
            if let Some(dc) = system
                .bands
                .iter()
                .position(|b| b.frequency_hz.abs() < 0.5 * orbit.frequency_hz)
            {
                system.phase = Some(PhasePreconditioner::new(&system, &a.harmonics, dc)?);
            }
        }
        Ok(system)
    }

    pub(super) fn prepare_hb_conversion(
        &self,
        orbit: &HarmonicBalance,
        analysis: SidebandAnalysis,
    ) -> Result<PreparedConversion> {
        if matches!(analysis, SidebandAnalysis::Noise) {
            self.reject_bjt_ptf("HB PNoise")?;
        }
        let dim = self.core.init.len();
        let k = orbit.harmonics.len().saturating_sub(1);
        let f0 = orbit.frequency_hz;
        if let Some(control) = self.hb_transient_control {
            return Err(error(format!("HB conversion does not support {control}")));
        }
        if !(1..=super::MAX_HARMONICS).contains(&k)
            || orbit.harmonics[0].iter().any(|z| z.im != 0.)
            || orbit
                .harmonics
                .iter()
                .any(|b| b.len() != dim || b.iter().any(|z| !z.is_finite()))
        {
            return Err(error("invalid HB conversion orbit or frequency"));
        }
        let mut local = if matches!(analysis, SidebandAnalysis::Autonomous) {
            self.hb_biased_worker(self.autonomous_bias()?)?
        } else {
            self.hb_forcing(f0, k)?;
            self.worker_clone()?
        };
        let mut knees = if matches!(analysis, SidebandAnalysis::Autonomous) {
            ChargeKnees::default()
        } else {
            ChargeKnees::new(self, &orbit.harmonics)
        };
        if !local.osdi_periodic_memoryless() {
            return Err(error("HB conversion requires memoryless OSDI instances"));
        }
        local.hb_check_osdi_time(f0, |i| orbit.harmonics[0][i].re)?;
        local.hb_instantaneous();
        let n = knees.checked_grid(&local, orbit, k)?;
        if matches!(
            analysis,
            SidebandAnalysis::Probe | SidebandAnalysis::Scattering
        ) {
            // Callers can supply or edit Fourier coefficients directly.
            // Autonomous PXF checks the neutral phase mode in hb_sideband_system.
            super::stability::driven(self, orbit, &local)?;
        }
        // Quadrupling the density halves the typical Fourier error from
        // uncorrelated sample noise. Bound both work and mesh storage.
        const MAX_GRID: usize = 16 * super::MAX_COLLOCATION;
        let can_refine = matches!(analysis, SidebandAnalysis::Probe | SidebandAnalysis::Noise)
            && n == conversion_grid(k);
        let mut size = n;
        let open = if matches!(analysis, SidebandAnalysis::Probe | SidebandAnalysis::Noise) {
            local.separate_open_resistors()?
        } else {
            Default::default()
        };
        let mut system = loop {
            match self.conversion_on_grid(orbit, analysis, &local, size, knees) {
                Err(GridError::Refine(_)) if can_refine && size < MAX_GRID => {
                    size = (4 * size).min(MAX_GRID);
                    // Only the ordinary, knee-free grid can reach this path.
                    knees = ChargeKnees::default();
                }
                result => break result.map_err(GridError::into_error)?,
            }
        };
        // Keep the independent device interpolation check at the original K.
        super::tangent::verify_regions(
            self,
            &orbit.harmonics,
            super::tangent::verification_count(n),
        )?;
        system.set_open_resistors(open);
        Ok(system)
    }

    fn conversion_on_grid(
        &self,
        orbit: &HarmonicBalance,
        analysis: SidebandAnalysis,
        local: &Circuit,
        n: usize,
        knees: ChargeKnees,
    ) -> GridResult<PreparedConversion> {
        let k = orbit.harmonics.len() - 1;
        let count = super::tangent::verification_count(n);
        let refining = n > knees.grid(k);
        if refining {
            let bias = orbit.harmonics[0].iter().map(|z| z.re).collect::<Vec<_>>();
            super::stability::check_mesh(&local.transient_jacobians(0., &bias)?, n + count)?;
        }
        // Offset by an irrational fraction of the coarse spacing. Aliasing
        // a pump harmonic into DC now changes its sampled phase.
        let offset = TAU * std::f64::consts::FRAC_1_SQRT_2 / n as f64;
        let shifted = super::shifted_harmonics(&orbit.harmonics, offset);
        let workers = self.workspace.lock().unwrap().workers;
        // The stability refinement takes an Fn callback. All passes are
        // sequential and can share one transform allocation.
        let grid = std::cell::RefCell::new(GridTransform::new(workers));
        let sample = |harmonics: &[Vec<Z>], count| {
            grid.borrow_mut()
                .synthesize(harmonics, count)?
                .into_iter()
                .map(|x| local.transient_jacobians(0., &x))
                .collect::<Result<Vec<_>>>()
        };
        // The odd verification size is coprime to the shifted radix-two grid.
        // A multiple of the coarse grid need not be DC on the fine grid.
        let roots: Vec<_> = (0..count)
            .map(|j| super::phase(-TAU * j as f64 / count as f64))
            .collect();
        let samples = if refining {
            refined_jacobians(local, &orbit.harmonics, &roots)?
        } else {
            sample(&orbit.harmonics, count)?
        };
        let check = sample(&shifted, n)?;
        if matches!(analysis, SidebandAnalysis::Noise) {
            super::stability::check(self, orbit, &samples, &check, |count| {
                sample(&orbit.harmonics, count)
            })?;
        }
        let check_tail =
            matches!(analysis, SidebandAnalysis::Scattering) && self.traits().nonlinear();
        // The fine grid is odd. Only retained bins enter the conversion.
        PreparedConversion::from_grid(
            samples,
            check,
            ConversionLayout::single_tone(k, offset, knees),
            check_tail,
            grid.into_inner(),
            |fine, coarse| {
                fft(coarse, false);
                let mut output = [Z::default(); 2 * super::MAX_HARMONICS + 1];
                let retained = &mut output[..2 * k + 1];
                grid::direct(fine, retained, &roots, false);
                fine[..retained.len()].copy_from_slice(retained);
            },
        )
    }
}

// On the dense odd grid, sum only the K conjugate pairs and add the bias
// once. Repeatedly rounding small AC terms into the DC voltage can swamp
// a device's terminal difference. This also avoids a quadratic padded DFT.
fn refined_jacobians(local: &Circuit, x: &[Vec<Z>], roots: &[Z]) -> Result<Vec<Jacobian>> {
    let mut state = vec![0.; x[0].len()];
    (0..roots.len())
        .map(|i| {
            state.fill(0.);
            for (h, band) in x.iter().enumerate().skip(1) {
                let w = roots[i * h % roots.len()].conj();
                for (v, &z) in state.iter_mut().zip(band) {
                    *v += (w * z).re;
                }
            }
            for (v, dc) in state.iter_mut().zip(&x[0]) {
                *v = dc.re + 2. * *v;
                if !v.is_finite() {
                    return Err(error("non-finite HB conversion bias"));
                }
            }
            local.transient_jacobians(0., &state)
        })
        .collect()
}

impl SidebandAnalysis {
    pub(super) fn check_center(self, f0: f64, center_hz: f64, k: usize) -> Result<()> {
        if !f0.is_finite()
            || f0 <= 0.
            || !center_hz.is_finite()
            || !(1..=super::MAX_HARMONICS).contains(&k)
        {
            return Err(error("invalid HB conversion orbit or frequency"));
        }
        // PAC/PXF distinguish a real probe from its conjugate. Time-average
        // noise uses the covariance on one signed grid, even at DC or f0/2.
        if !matches!(self, SidebandAnalysis::Noise) && overlapping_grids(f0, center_hz, k) {
            return Err(super::HbInputDiagnostic::InvalidFrequency
                .error("HB conversion half-integer aliasing: 2*center_hz = m*f0 with |m| <= 2K"));
        }
        Ok(())
    }
}

// Keep DC independent. For a crossing charge law, cap the AC allowance
// at both the retained signal tolerance and 1e-8 of this entry's peak.
pub(super) fn unresolved(
    peak: f64,
    knee: bool,
    bins: impl Iterator<Item = (Z, Z)> + Clone,
) -> Option<usize> {
    let ac = if knee {
        let retained = bins
            .clone()
            .skip(1)
            .map(|(a, _)| a.abs())
            .fold(0., f64::max);
        (1e-8 * peak).min(super::VERIFY_RTOL * retained)
    } else {
        0.
    };
    check_bins(peak, ac, bins)
}

fn check_bins(peak: f64, ac: f64, bins: impl Iterator<Item = (Z, Z)>) -> Option<usize> {
    let floor = 32. * f64::EPSILON * peak;
    bins.enumerate().position(|(h, (a, b))| {
        let allowance = (1e-8 * a.abs()).max(if h == 0 { 0. } else { ac });
        !a.is_finite() || !b.is_finite() || (a - b).abs() > floor + allowance
    })
}

// Subtraction of nearly equal terminal voltages can lose digits before
// the device derivative is evaluated. Estimate that entry's broadband
// floor from the median above K on the radix-two grid. The independent
// odd grid also accumulates a direct DFT. Cap the allowance by both the
// retained AC signal and the peak of this entry.
fn ac_roundoff(
    peak: f64,
    coarse: &[Z],
    dft_terms: usize,
    bins: impl Iterator<Item = (Z, Z)>,
) -> Option<f64> {
    let n = coarse.len();
    let mut tail: Vec<_> = coarse[n / 4..=n / 2].iter().map(|z| z.abs()).collect();
    let mid = tail.len() / 2;
    let median = *tail.select_nth_unstable_by(mid, f64::total_cmp).1;
    let retained = bins.skip(1).map(|(a, _)| a.abs()).fold(0., f64::max);
    let dft = 2. * dft_terms as f64 * f64::EPSILON * peak;
    median.is_finite().then_some(
        (dft + 8. * median)
            .min(super::VERIFY_RTOL * retained)
            .min(1e-10 * peak),
    )
}

// Use the lower median so even at K=1 a single folded tone cannot set it.
fn discrepancy(bins: impl Iterator<Item = (Z, Z)>) -> f64 {
    let mut differences: Vec<_> = bins.skip(1).map(|(a, b)| (a - b).abs()).collect();
    let mid = (differences.len() - 1) / 2;
    *differences.select_nth_unstable_by(mid, f64::total_cmp).1
}

pub(super) fn unresolved_tangent(
    peak: f64,
    knee: bool,
    coarse: &[Z],
    bins: impl Iterator<Item = (Z, Z)> + Clone,
) -> Option<usize> {
    let h = unresolved(peak, knee, bins.clone())?;
    if h != 0 && !knee {
        let n = super::tangent::verification_count(coarse.len());
        if let Some(ac) = ac_roundoff(peak, coarse, n, bins.clone()) {
            // The tangent keeps its original grids. Require both noise
            // estimates to cover the disagreement on every AC bin.
            let spread = discrepancy(bins.clone());
            if spread.is_finite() && check_bins(peak, ac.min(8. * spread), bins).is_none() {
                return None;
            }
        }
    }
    Some(h)
}

// Some(h) requests a new grid pair. Only None certifies the coefficients.
fn checked_spectrum(
    fine: &mut [Z],
    coarse: &mut [Z],
    layout: &ConversionLayout,
    knee: bool,
    transform: &impl Fn(&mut [Z], &mut [Z]),
) -> Result<Option<usize>> {
    let bins = &layout.bins;
    let peak = fine
        .iter()
        .chain(coarse.iter())
        .map(|z| z.re.abs())
        .fold(0., f64::max);
    transform(fine, coarse);
    let coefficients = bins
        .iter()
        .map(|bin| (fine[bin.fine], coarse[bin.coarse] * bin.derotate));
    if let Some(h) = unresolved(peak, knee, coefficients.clone()) {
        let n = coarse.len();
        if h != 0
            && !knee
            && n.is_power_of_two()
            && fine.len() == super::tangent::verification_count(n)
        {
            // Refinement must not increase the original DFT allowance.
            let base = super::tangent::verification_count(layout.knees.grid(bins.len() / 2));
            if let Some(ac) = ac_roundoff(peak, coarse, fine.len().min(base), coefficients.clone())
            {
                if check_bins(peak, ac, coefficients.clone()).is_none() {
                    return Ok(None);
                }
                // A large FFT tail alone can be real signal. Require the
                // differences to be broadband too before requesting new samples.
                let spread = discrepancy(coefficients.clone());
                let retry = (8. * spread).min(1e-8 * peak);
                if spread.is_finite() && check_bins(peak, retry, coefficients).is_none() {
                    return Ok(Some(h));
                }
            }
        }
        return Err(unresolved_harmonic(h, coarse.len(), fine.len()));
    }
    Ok(None)
}

fn unresolved_harmonic(h: usize, coarse: usize, fine: usize) -> AmsError {
    error(format!(
        "unresolved HB PAC Jacobian harmonic {h} on {coarse} and {fine} samples"
    ))
}

// The MOS current is continuous through cutoff and pinch-off, but its
// tangent has corners. Integrate between crossings, so those corners do
// not alias into the neutral mode or the carrier sidebands.
struct MosGrid {
    samples: Vec<Jacobian>,
    nodes: Vec<(Z, f64)>,
}

impl MosGrid {
    fn new(c: &Circuit, x: &[Vec<Z>], panels: usize, retained: usize) -> Result<Self> {
        use crate::{DeviceEval, Mos1};
        let state = |theta: f64| {
            let mut s: Vec<_> = x[0].iter().map(|z| z.re).collect();
            for (h, band) in x.iter().enumerate().skip(1) {
                let w = super::phase(h as f64 * theta);
                for (v, &z) in s.iter_mut().zip(band) {
                    *v += 2. * (w * z).re;
                }
            }
            s
        };
        let mut cuts: Vec<_> = (0..=panels).map(|i| i as f64 / panels as f64).collect();
        let states = super::synthesize(x, panels);
        for (_, mos) in &c.core.mos1_group {
            // The body diode leaves its reverse plateau over only 0.002 VT.
            // Both edges can fall between consecutive quadrature nodes.
            let mut junctions = Vec::new();
            mos.dc_junctions(&mut |p, n, isat, vt| {
                if isat > 0. && p != n {
                    junctions.push((p, n, Mos1::junction_transition(vt)));
                }
            });
            for (p, n, knots) in junctions {
                let coeff: Vec<_> = x
                    .iter()
                    .map(|band| {
                        let v = |pin: Node| band.get(pin.0).copied().unwrap_or_default();
                        v(p) - v(n)
                    })
                    .collect();
                let swing = 2. * coeff[1..].iter().map(|z| z.abs()).sum::<f64>();
                if knots.iter().any(|k| (k - coeff[0].re).abs() <= swing) {
                    let mut phases = Vec::new();
                    super::tangent::region_phases(&coeff, &knots, &mut phases)?;
                    cuts.extend(phases.into_iter().map(|theta| theta / TAU));
                }
            }
            let regions = |s: &[f64]| {
                let v = mos.terminals.map(|node| crate::voltage(s, node));
                let (_, _, u, vds) = mos.op_bias(&v);
                [u, u - vds, v[0] - v[2]]
            };
            for i in 0..panels {
                let a = regions(&states[i]);
                let b = regions(&states[(i + 1) % panels]);
                for j in 0..3 {
                    if a[j].is_sign_positive() != b[j].is_sign_positive() {
                        cuts.push(super::tangent::bisect(cuts[i], cuts[i + 1], |t| {
                            regions(&state(TAU * t))[j]
                        }));
                    }
                }
            }
        }
        cuts.sort_by(f64::total_cmp);
        cuts.dedup();
        let count = 8 * (cuts.len() - 1);
        super::stability::check_mesh(&c.transient_jacobians(0., &states[0])?, count + retained)?;
        let mut samples = Vec::with_capacity(count);
        let mut nodes = Vec::with_capacity(count);
        for ab in cuts.windows(2) {
            let mid = 0.5 * (ab[0] + ab[1]);
            let half = 0.5 * (ab[1] - ab[0]);
            // Positive abscissae and weights of the eight-point Gauss rule.
            for (t, w) in [
                (0.1834346424956498, 0.362683783378362),
                (0.525532409916329, 0.3137066458778873),
                (0.7966664774136267, 0.2223810344533745),
                (0.9602898564975363, 0.1012285362903763),
            ] {
                for d in [-t * half, t * half] {
                    // Opposite half cycles need exactly opposite roots,
                    // even when a tiny odd coefficient cancels at high h.
                    let root = super::phase(-TAU * ((mid % 0.5) + d));
                    nodes.push((if mid >= 0.5 { root * (-1.) } else { root }, w * half));
                    samples.push(c.transient_jacobians(0., &state(TAU * (mid + d)))?);
                }
            }
        }
        Ok(Self { samples, nodes })
    }

    fn transform(nodes: &[(Z, f64)], samples: &mut [Z], k: usize) {
        // Remove the midrange before taking powers of each root. Constant
        // stamps then have exactly zero AC coefficients.
        let lo = samples.iter().map(|z| z.re).fold(f64::INFINITY, f64::min);
        let hi = samples
            .iter()
            .map(|z| z.re)
            .fold(f64::NEG_INFINITY, f64::max);
        let dc = Z::new(lo.midpoint(hi), 0.);
        let mut bins = vec![Z::default(); 2 * k + 1];
        for (&(w, weight), &s) in nodes.iter().zip(samples.iter()) {
            if s != dc {
                let mut v = (s - dc) * weight;
                for out in &mut bins {
                    *out += v;
                    v = v * w;
                }
            }
        }
        bins[0] += dc;
        samples[..bins.len()].copy_from_slice(&bins);
    }
}

impl PreparedConversion {
    pub(super) fn refined(c: &Circuit, orbit: &HarmonicBalance) -> Result<Self> {
        let k = orbit.harmonics.len() - 1;
        let panels = conversion_grid(k);
        super::tangent::verify_regions(c, &orbit.harmonics, 2 * panels + 1)?;
        let fine = MosGrid::new(c, &orbit.harmonics, 2 * panels, 0)?;
        let coarse = MosGrid::new(c, &orbit.harmonics, panels, fine.samples.len())?;
        let workers = c.workspace.lock().unwrap().workers;
        Self::from_grid(
            fine.samples,
            coarse.samples,
            ConversionLayout::single_tone(k, 0., ChargeKnees::default()),
            false,
            GridTransform::new(workers),
            |a, b| {
                MosGrid::transform(&fine.nodes, a, k);
                MosGrid::transform(&coarse.nodes, b, k);
            },
        )
        .map_err(GridError::into_error)
    }

    // Only the differences -2K..2K enter the bordered transpose. Sample
    // this band-limited tangent on its uniform FFT mesh.
    pub(super) fn resample(&self, jac: &mut [Jacobian]) {
        let n = jac.len();
        let mut bins = vec![Z::default(); n];
        for col in 0..self.pattern.n {
            for j in self.pattern.col_ptr[col]..self.pattern.col_ptr[col + 1] {
                let row = self.pattern.row_idx[j];
                let (g, c) = self.terms.means[j];
                for charge in [false, true] {
                    bins.fill(Z::default());
                    bins[0] = Z::new(if charge { c } else { g }, 0.);
                    for (h, shift) in self.terms.shifts.iter().enumerate() {
                        if let Ok(i) = shift
                            .terms
                            .binary_search_by_key(&(col, row), |t| (t.col, t.row))
                        {
                            let t = &shift.terms[i];
                            bins[h + 1] = if charge { t.c } else { t.g };
                            bins[n - h - 1] = bins[h + 1].conj();
                        }
                    }
                    fft(&mut bins, true);
                    for ((g, c), &z) in jac.iter_mut().zip(&bins) {
                        let m = if charge { c } else { g };
                        m.add(row, col, z.re - m.get(row, col));
                    }
                }
            }
        }
    }

    fn from_grid(
        samples: Vec<Jacobian>,
        check: Vec<Jacobian>,
        layout: ConversionLayout,
        check_tail: bool,
        grid: GridTransform,
        transform: impl Fn(&mut [Z], &mut [Z]) + Sync,
    ) -> GridResult<Self> {
        let pattern = CscPattern::from_matrix(&samples[0].0)?.pattern;
        let mut plan = Self::from_slots(
            pattern,
            [samples.len(), check.len()],
            layout,
            grid,
            |row, col, g, c| {
                let mut slots = CsrToCscSlots::default();
                for (i, sample) in samples.iter().chain(&check).enumerate() {
                    (g[i], c[i]) = slots.gather(row, col, sample);
                }
            },
            transform,
        )?;
        if check_tail {
            Arc::get_mut(&mut plan.terms).unwrap().tail_samples = samples;
        }
        Ok(plan)
    }

    pub(super) fn from_slots(
        pattern: CscPattern,
        [fine, coarse]: [usize; 2],
        mut layout: ConversionLayout,
        mut grid: GridTransform,
        gather: impl Fn(usize, usize, &mut [Z], &mut [Z]) + Sync,
        transform: impl Fn(&mut [Z], &mut [Z]) + Sync,
    ) -> GridResult<Self> {
        let mut means = Vec::with_capacity(pattern.row_idx.len());
        let mut constant = Some(Vec::with_capacity(pattern.row_idx.len()));
        let mut shifts: Vec<_> = std::mem::take(&mut layout.pairs)
            .into_iter()
            .map(|pairs| MixingShift {
                pairs,
                terms: Vec::new(),
            })
            .collect();
        let width = fine + coarse;
        let mut refine = None;
        grid.run(
            pattern.row_idx.len(),
            2 * width,
            |slot, bins| {
                let col = pattern.col_ptr.partition_point(|&start| start <= slot) - 1;
                let row = pattern.row_idx[slot];
                let (g, c) = bins.split_at_mut(width);
                gather(row, col, g, c);
                if g.iter().chain(c.iter()).any(|z| !z.is_finite()) {
                    return Err(error("non-finite HB conversion Jacobian"));
                }
                let exact = (g.iter().all(|&x| x == g[0]) && c.iter().all(|&x| x == c[0]))
                    .then_some((g[0].re, c[0].re));
                // Separate transforms preserve the precision of small charges.
                let mut retry = None;
                for (values, knee) in [(g, false), (c, layout.knees.contains(row, col))] {
                    let (a, b) = values.split_at_mut(fine);
                    retry = retry.or(checked_spectrum(a, b, &layout, knee, &transform)?);
                }
                Ok((col, exact, retry))
            },
            |slot, bins, &(col, exact, retry)| {
                // Check every slot before retrying. An alias in another
                // entry must still fail on this mesh, in any thread count.
                refine = refine.or(retry);
                // Commit in CSC order, including the first sample's zero sign.
                let row = pattern.row_idx[slot];
                if let Some(pair) = exact {
                    if let Some(entries) = &mut constant {
                        entries.push(pair);
                    }
                } else {
                    constant = None;
                }
                let (g, c) = bins.split_at(width);
                means.push((g[0].re, c[0].re));
                for (shift, bin) in shifts.iter_mut().zip(&layout.bins[1..]) {
                    let (g, c) = (g[bin.fine], c[bin.fine]);
                    if g != Z::default() || c != Z::default() {
                        shift.terms.push(Coupling { row, col, g, c });
                    }
                }
            },
        )?;

        if let Some(h) = refine {
            return Err(GridError::Refine(unresolved_harmonic(h, coarse, fine)));
        }
        Ok(Self {
            pattern,
            prototype: OnceLock::new(),
            terms: Arc::new(ConversionTerms {
                open: Default::default(),
                means,
                constant,
                shifts,
                tail_samples: Vec::new(),
            }),
        })
    }

    pub(super) fn set_open_resistors(&mut self, open: super::drive::OpenResistors) {
        Arc::get_mut(&mut self.terms).unwrap().open = open;
    }

    pub(super) fn at_center(
        &self,
        circuit: &Circuit,
        f0: f64,
        k: usize,
        hz: f64,
    ) -> Result<Conversion> {
        let workers = circuit.workspace.lock().unwrap().workers;
        let mut system = self.workspace(workers, 2 * k + 1);
        self.set_center(circuit, f0, k, hz, &mut system)?;
        Ok(system)
    }

    // Keep one set of numeric buffers per partition. Small conversions run
    // entirely inside one job, so inner products never re-enter the pool.
    pub(super) fn sweep<T: Send>(
        &self,
        circuit: &Circuit,
        f0: f64,
        k: usize,
        centers: &[f64],
        point: impl Fn(&Conversion, f64) -> Result<T> + Sync,
    ) -> Result<Vec<T>> {
        let workers = circuit.workspace.lock().unwrap().workers;
        let count = 2 * k + 1;
        let lanes = if BandSolves::new(workers, &self.pattern, count).workers == 1 {
            workers
                .min(centers.len())
                .clamp(1, super::super::lti::SWEEP_CHUNKS)
        } else {
            1
        };
        let start = |i: usize| i * (centers.len() / lanes) + i.min(centers.len() % lanes);
        let mut batches: Vec<_> = (0..lanes)
            .map(|i| Vec::with_capacity(start(i + 1) - start(i)))
            .collect();
        parallel(&mut batches, lanes, 1, |i, batch| {
            let mut system = self.workspace(if lanes == 1 { workers } else { 1 }, count);
            for &hz in &centers[start(i)..start(i + 1)] {
                self.set_center(circuit, f0, k, hz, &mut system)?;
                batch.push(point(&system, hz)?);
            }
            Ok(())
        })?;
        Ok(batches.into_iter().flatten().collect())
    }

    fn workspace(&self, workers: usize, count: usize) -> Conversion {
        let solves = BandSolves::new(workers, &self.pattern, count);
        Conversion {
            diagonals: vec![Vec::new(); solves.workers],
            solves,
            terms: Arc::clone(&self.terms),
            dim: self.pattern.n,
            bands: Vec::with_capacity(count),
            phase: None,
            scratch: Default::default(),
        }
    }

    fn set_center(
        &self,
        circuit: &Circuit,
        f0: f64,
        k: usize,
        hz: f64,
        system: &mut Conversion,
    ) -> Result<()> {
        let frequencies = (-(k as i32)..=k as i32).map(|h| f64::from(h).mul_add(f0, hz));
        // Even disjoint conjugate grids can collapse within one signed
        // grid if the center is too large to resolve a pump increment.
        if frequencies
            .clone()
            .zip(frequencies.clone().skip(1))
            .any(|(a, b)| a == b)
        {
            return Err(error(
                "overlapping HB conversion sidebands after adding the center",
            ));
        }
        self.factor_into(circuit, frequencies, system)
    }

    pub(super) fn factor(
        &self,
        circuit: &Circuit,
        frequencies: impl Iterator<Item = f64>,
    ) -> Result<Conversion> {
        let workers = circuit.workspace.lock().unwrap().workers;
        let mut system = self.workspace(workers, frequencies.size_hint().1.unwrap_or(0));
        self.factor_into(circuit, frequencies, &mut system)?;
        Ok(system)
    }

    fn factor_into(
        &self,
        circuit: &Circuit,
        frequencies: impl Iterator<Item = f64>,
        system: &mut Conversion,
    ) -> Result<()> {
        let pattern = &self.pattern;
        let bands = &mut system.bands;
        for (index, hz) in frequencies.enumerate() {
            let omega = TAU * hz;
            if !omega.is_finite() {
                return Err(error("HB conversion sideband frequency overflow"));
            }
            let waves = circuit.hb_wave_terms(hz)?;
            if let Some(band) = bands.get_mut(index) {
                band.frequency_hz = hz;
                band.jw.im = omega;
                band.waves = waves;
                continue;
            }
            bands.push(Sideband {
                frequency_hz: hz,
                jw: Z::new(0., omega),
                waves,
                lu: self
                    .prototype
                    .get_or_init(|| ComplexGpLu::analyze(pattern))
                    .as_ref()
                    .map_err(Clone::clone)?
                    .new_workspace()?,
            });
        }
        let factor = |band: &mut Sideband, diagonal: &mut Vec<Z>| {
            diagonal.clear();
            diagonal.extend(
                self.terms
                    .means
                    .iter()
                    .map(|&(g, c)| Z::new(g, band.jw.im * c)),
            );
            for (row, col, gain) in std::mem::take(&mut band.waves) {
                let start = pattern.col_ptr[col];
                let offset = pattern.row_idx[start..pattern.col_ptr[col + 1]]
                    .binary_search(&row)
                    .map_err(|_| error("missing HB conversion wave stamp slot"))?;
                diagonal[start + offset] += gain;
            }
            band.lu.factor(diagonal).map_err(|e| {
                error(format!(
                    "HB conversion sideband at {} Hz preconditioner: {e}",
                    band.frequency_hz
                ))
            })
        };
        let workers = system.solves.workers;
        let width = bands.len().div_ceil(workers).max(1);
        let jobs = bands.chunks_mut(width).zip(&mut system.diagonals);
        crate::linear::parallel_jobs(jobs, workers, |(part, diagonal)| {
            part.iter_mut().try_for_each(|band| factor(band, diagonal))
        })
    }
}

// Near the carrier the timing adjoint p is almost a null vector of
// A = I + D^-H E^H. Right precondition by I + p p^H / (||p|| ||Ap||).
// Compute Ap once, before the large phase gain can cause cancellation in
// every product. Keep the actual offset matrix, even on a refined grid.
struct PhasePreconditioner {
    direction: Vec<Z>,
    image: Vec<Z>,
    scale: f64,
}

impl PhasePreconditioner {
    fn norm(v: &[Z]) -> f64 {
        v.iter().fold(0_f64, |r, z| r.hypot(z.abs()))
    }

    fn new(system: &Conversion, ppv: &[Vec<Z>], dc: usize) -> Result<Self> {
        let mut direction = vec![Z::default(); system.dim * system.bands.len()];
        for (i, block) in direction.chunks_exact_mut(system.dim).enumerate() {
            if let Some(p) = ppv.get(i.abs_diff(dc)) {
                for (z, &v) in block.iter_mut().zip(p) {
                    *z = if i < dc { v.conj() } else { v };
                }
            }
        }
        let mut image = vec![Z::default(); direction.len()];
        system.mixing_into(&direction, Operator::Adjoint, &mut image);
        system.precondition_into(&mut image, Operator::Adjoint, &mut Vec::new());
        for (a, &v) in image.iter_mut().zip(&direction) {
            *a += v;
        }
        let scale = (Self::norm(&direction) * Self::norm(&image)).recip();
        if !scale.is_finite() {
            return Err(error("singular autonomous HB phase direction"));
        }
        Ok(Self {
            direction,
            image,
            scale,
        })
    }

    fn project(&self, v: &[f64]) -> Z {
        self.direction
            .iter()
            .zip(v.as_chunks::<2>().0)
            .fold(Z::default(), |a, (q, &[re, im])| {
                a + q.conj() * Z::new(re, im)
            })
            * self.scale
    }
}

impl Conversion {
    /// Apply the sampled tangent to the complex probe envelope. Outside ±K
    /// the drive and the frequency-diagonal wave stamps are both zero.
    pub(super) fn check_tail(&self, x: &[Z], f0: f64) -> Result<()> {
        let samples = &self.terms.tail_samples;
        if samples.is_empty() {
            return Ok(());
        }
        let n = samples.len();
        let k = self.bands.len() / 2;
        let center = self.bands[k].frequency_hz;
        let max_omega = TAU * (center.abs() + k as f64 * f0);
        let mut states = vec![vec![Z::default(); self.dim]; n];
        let mut bins = vec![Z::default(); n];
        for col in 0..self.dim {
            bins.fill(Z::default());
            for (band, block) in x.chunks_exact(self.dim).enumerate() {
                bins[(n + band - k) % n] = block[col];
            }
            fft(&mut bins, true);
            for (state, &value) in states.iter_mut().zip(&bins) {
                state[col] = value;
            }
        }
        let mut flow = bins;
        let mut charge = vec![Z::default(); n];
        for row in 0..self.dim {
            let mut scale = 0_f64;
            for (i, ((g, c), state)) in samples.iter().zip(&states).enumerate() {
                let product = |matrix: &crate::linear::Matrix| {
                    let mut sum = Z::default();
                    let mut magnitude = 0.;
                    for &(col, gain) in matrix.row(row) {
                        let term = state[col] * gain;
                        sum += term;
                        magnitude += term.abs();
                    }
                    (sum, magnitude)
                };
                let (f, f_scale) = product(g);
                let (q, q_scale) = product(c);
                flow[i] = f;
                charge[i] = q;
                scale = scale.max(f_scale + max_omega * q_scale);
            }
            fft(&mut flow, false);
            fft(&mut charge, false);
            for bin in k + 1..n - k {
                let h = if bin <= n / 2 {
                    bin as i32
                } else {
                    bin as i32 - n as i32
                };
                let omega = TAU * f64::from(h).mul_add(f0, center);
                let residual = flow[bin] + Z::new(0., omega) * charge[bin];
                if !residual.is_finite() || !scale.is_finite() || residual.abs() > 1e-8 * scale {
                    return Err(error(format!("HB tangent harmonic truncation at K={k}, unresolved harmonic {h} in row {row}")));
                }
            }
        }
        Ok(())
    }

    pub(super) fn frequencies(&self) -> impl Iterator<Item = f64> + '_ {
        self.bands.iter().map(|band| band.frequency_hz)
    }

    pub(super) fn uncoupled_center(
        &self,
    ) -> Option<impl Fn(&[Z]) -> Result<Vec<crate::complex::ComplexSum>> + '_> {
        let entries = self.terms.constant.as_ref()?;
        let band = &self.bands[self.bands.len() / 2];
        let tails = entries
            .iter()
            .zip(&self.terms.means)
            .map(|(&(g, c), &(gm, cm))| {
                let w = band.jw.im;
                let tail = crate::complex::product_tail(TAU, band.frequency_hz, c);
                Z::new(g - gm, (w * c - w * cm) + tail)
            });
        let factor = band.lu.noise_factor(tails);
        if !factor.needs_refinement() {
            return None;
        }
        Some(move |selector: &[Z]| {
            let mut rhs = selector.to_vec();
            self.terms.open.rhs(&mut rhs);
            let mut work = vec![Z::default(); self.dim];
            let mut h = factor.refined_adjoint(&rhs, &mut work)?;
            self.terms.open.restore_refined(&mut h);
            Ok(h)
        })
    }

    pub(super) fn readout_adjoint(&self, selector: &[Z], stats: &mut HbPacStats) -> Result<Vec<Z>> {
        self.adjoint_at(self.bands.len() / 2, selector, stats)
    }

    pub(super) fn adjoint_at(
        &self,
        k: usize,
        selector: &[Z],
        stats: &mut HbPacStats,
    ) -> Result<Vec<Z>> {
        let mut c = vec![Z::default(); self.bands.len() * self.dim];
        c[k * self.dim..(k + 1) * self.dim].copy_from_slice(selector);
        self.solve_counted(c, Operator::Adjoint, stats)
    }

    pub(super) fn pac(&self, circuit: &Circuit, rhs: &[Z]) -> Result<Vec<Vec<Z>>> {
        self.pac_band(circuit, self.bands.len() / 2, rhs)
            .map(|p| p.0)
    }

    fn pac_band(
        &self,
        circuit: &Circuit,
        band: usize,
        rhs: &[Z],
    ) -> Result<(Vec<Vec<Z>>, HbPacStats)> {
        let mut stats = HbPacStats::default();
        let x = self.forward_at(band, &mut stats, |drive| {
            for (i, &v) in rhs.iter().enumerate() {
                let row = circuit.residual_row(Node(i));
                if row != GROUND {
                    drive[row.0] += v;
                }
            }
        })?;
        Ok((x.chunks_exact(self.dim).map(<[_]>::to_vec).collect(), stats))
    }

    /// Stamp one input band in residual coordinates and solve on this signed grid.
    pub(super) fn forward_at(
        &self,
        band: usize,
        stats: &mut HbPacStats,
        stamp: impl FnOnce(&mut [Z]),
    ) -> Result<Vec<Z>> {
        let mut drive = vec![Z::default(); self.bands.len() * self.dim];
        stamp(&mut drive[band * self.dim..(band + 1) * self.dim]);
        self.solve_counted(drive, Operator::Forward, stats)
    }

    pub(super) fn pxf(&self, selector: &[Z], drives: &[XfDrive]) -> Result<Vec<XfPoint>> {
        self.pxf_counted(selector, drives, &mut HbPacStats::default())
    }
    fn pxf_counted(
        &self,
        selector: &[Z],
        drives: &[XfDrive],
        stats: &mut HbPacStats,
    ) -> Result<Vec<XfPoint>> {
        let lambda = self.readout_adjoint(selector, stats)?;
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

    #[cfg(test)]
    fn mixing_product(&self, x: &[Z], op: Operator) -> Vec<Z> {
        let mut y = vec![Z::default(); x.len()];
        self.mixing_into(x, op, &mut y);
        y
    }

    fn mixing_into(&self, x: &[Z], op: Operator, y: &mut [Z]) {
        let n = self.dim;
        // A worker owns an entire destination. Filtering pairs before
        // the term loop preserves the original sum order for every slot.
        crate::linear::parallel_chunks(y, n, self.solves.workers, |start, dst| {
            let band = start / n;
            dst.fill(Z::default());
            let mut irregular = Vec::new();
            for (index, shift) in self.terms.shifts.iter().enumerate() {
                if shift.terms.is_empty() {
                    continue;
                }
                // A single tone has at most two incident pairs per shift,
                // in increasing hi order. QP uses its actual lattice pairs.
                let d = index + 1;
                let neighbors = [(band.saturating_sub(d), band), (band, band + d)];
                let pairs = if shift.pairs.is_empty() {
                    &neighbors[usize::from(band < d)..1 + usize::from(band + d < self.bands.len())]
                } else {
                    irregular.clear();
                    irregular.extend(
                        shift
                            .pairs
                            .iter()
                            .copied()
                            .filter(|&(lo, hi)| lo == band || hi == band),
                    );
                    &irregular[..]
                };
                if pairs.is_empty() {
                    continue;
                }
                for term in &shift.terms {
                    for &(lo, hi) in pairs {
                        let up = term.g + self.bands[hi].jw * term.c;
                        let down = term.g.conj() + self.bands[lo].jw * term.c.conj();
                        match op {
                            Operator::Forward if band == hi => {
                                dst[term.row] += up * x[lo * n + term.col]
                            }
                            Operator::Forward => dst[term.row] += down * x[hi * n + term.col],
                            Operator::Adjoint if band == lo => {
                                dst[term.col] += up.conj() * x[hi * n + term.row]
                            }
                            Operator::Adjoint => {
                                dst[term.col] += down.conj() * x[lo * n + term.row]
                            }
                        }
                    }
                }
            }
        })
        .expect("independent sideband products");
    }

    #[cfg(test)]
    fn precondition(&self, v: &mut [Z], op: Operator) {
        self.precondition_into(v, op, &mut Vec::new());
    }

    fn precondition_into(&self, v: &mut [Z], op: Operator, work: &mut Vec<Z>) {
        self.solves.apply(v, self.dim, work, |i, block, scratch| {
            op.solve(&self.bands[i].lu, block, scratch);
        });
    }

    #[cfg(test)]
    fn solve(&self, x: Vec<Z>, op: Operator) -> Result<Vec<Z>> {
        self.solve_counted(x, op, &mut HbPacStats::default())
    }
    fn solve_counted(&self, mut x: Vec<Z>, op: Operator, stats: &mut HbPacStats) -> Result<Vec<Z>> {
        stats.factor_nnz = self
            .bands
            .iter()
            .map(|b| {
                let s = b.lu.stats();
                s.nnz_l + s.nnz_u
            })
            .sum();
        stats.products += 1;
        // Write J = D + E. The diagonal solution x0 = D^-1 b leaves only
        // -E x0 as the residual. This resolves even weak conversion relative
        // to the sidebands themselves rather than the much larger carrier.
        let SolveScratch {
            workspace,
            work,
            mixed,
            z,
            rhs,
        } = &mut *self.scratch.lock().unwrap();
        // A congruence uses the same maps for forward and adjoint solves.
        for band in x.chunks_exact_mut(self.dim) {
            self.terms.open.rhs(band);
        }
        mixed.resize(x.len(), Z::default());
        self.precondition_into(&mut x, op, work);
        self.mixing_into(&x, op, mixed);
        self.precondition_into(mixed, op, work);
        rhs.clear();
        rhs.extend(mixed.iter().flat_map(|z| [-z.re, -z.im]));
        let phase = self
            .phase
            .as_ref()
            .filter(|_| matches!(op, Operator::Adjoint));
        // In real GMRES coordinates each unknown has both quadratures,
        // including h=0. Apply D^-1 J = I + D^-1 E without assembling J.
        workspace.workers = self.solves.workers;
        let dx = workspace.solve(rhs, 1e-14, 1e-12, 32, |v, out| {
            stats.products += 1;
            z.clear();
            z.extend(v.as_chunks::<2>().0.iter().map(|&[re, im]| Z::new(re, im)));
            self.mixing_into(z, op, mixed);
            self.precondition_into(mixed, op, work);
            for ((a, b), dst) in z.iter().zip(mixed.iter()).zip(out.as_chunks_mut::<2>().0) {
                *dst = [a.re + b.re, a.im + b.im];
            }
            if let Some(phase) = phase {
                let gain = phase.project(v);
                for (&a, dst) in phase.image.iter().zip(out.as_chunks_mut::<2>().0) {
                    let delta = a * gain;
                    dst[0] += delta.re;
                    dst[1] += delta.im;
                }
            }
        })?;
        if phase.is_some() {
            z.clone_from(&x);
        }
        for (v, &[re, im]) in x.iter_mut().zip(dx.as_chunks::<2>().0) {
            *v += Z::new(re, im);
        }
        if let Some(phase) = phase {
            let gain = phase.project(dx);
            for (v, &a) in x.iter_mut().zip(&phase.direction) {
                *v += a * gain;
            }
            // GMRES sees the cached Ap. Reapply the original operator to the
            // full solution and check (I + D^-H E^H)x against x0 = D^-H b.
            stats.products += 1;
            self.mixing_into(&x, op, mixed);
            self.precondition_into(mixed, op, work);
            for ((m, &v), &x0) in mixed.iter_mut().zip(&x).zip(z.iter()) {
                *m = (*m + v) - x0;
            }
            let defect = PhasePreconditioner::norm(mixed);
            if !defect.is_finite()
                || defect > super::HB_MAX_TRUNCATION_RTOL * PhasePreconditioner::norm(z)
            {
                return Err(error("unresolved autonomous HB conversion residual"));
            }
        }
        stats.iterations += workspace.iterations;
        for band in x.chunks_exact_mut(self.dim) {
            self.terms.open.restore(band);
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
    use super::*;

    #[test]
    fn isolated_weak_alias_is_not_a_jacobian_noise_floor() {
        // A 62nd harmonic folds into h=2 on the 64-point grid only.
        let samples = |n| {
            (0..n)
                .map(|j| {
                    let t = TAU * j as f64 / n as f64;
                    Z::new(1. + 0.25 * t.cos() + 1e-11 * (62. * t).cos(), 0.)
                })
                .collect::<Vec<_>>()
        };
        let layout = ConversionLayout::single_tone(9, 0., ChargeKnees::default());
        let err = checked_spectrum(
            &mut samples(129),
            &mut samples(64),
            &layout,
            false,
            &|a, b| {
                fft(a, false);
                fft(b, false);
            },
        )
        .unwrap_err();
        assert!(err.to_string().contains("Jacobian harmonic 2"), "{err}");
    }

    #[test]
    fn resolved_high_harmonics_cannot_trigger_a_retry_for_an_isolated_fold() {
        // Through 2K the retained harmonics can occupy most of the FFT
        // tail. Only h=2 disagrees, even though the tail median is large.
        let samples = |n| {
            (0..n)
                .map(|j| {
                    let t = TAU * j as f64 / n as f64;
                    let high = (16..=30).map(|h| (f64::from(h) * t).cos()).sum::<f64>();
                    Z::new(1. + 0.001 * high + 1e-9 * (62. * t).cos(), 0.)
                })
                .collect::<Vec<_>>()
        };
        let err = checked_spectrum(
            &mut samples(129),
            &mut samples(64),
            &ConversionLayout::single_tone(15, 0., ChargeKnees::default()),
            false,
            &|a, b| {
                fft(a, false);
                fft(b, false);
            },
        )
        .unwrap_err();
        assert!(err.to_string().contains("Jacobian harmonic 2"), "{err}");
    }

    #[test]
    fn broadband_flow_disagreement_cannot_mask_a_charge_alias() {
        let run = |alias: f64| {
            let samples = |n| {
                (0..n)
                    .map(|j| {
                        let t = TAU * j as f64 / n as f64;
                        let mut g = crate::linear::Matrix::new(1);
                        let mut c = crate::linear::Matrix::new(1);
                        // A single sample error spreads uniformly across bins.
                        // It exceeds the AC cap and cannot certify this grid.
                        g.add(0, 0, if n == 64 && j == 0 { 1. + 1e-8 } else { 1. });
                        c.add(0, 0, 1. + 0.25 * t.cos() + alias * (62. * t).cos());
                        (g, c)
                    })
                    .collect()
            };
            PreparedConversion::from_grid(
                samples(129),
                samples(64),
                ConversionLayout::single_tone(9, 0., ChargeKnees::default()),
                false,
                GridTransform::new(1),
                |a, b| {
                    fft(a, false);
                    fft(b, false);
                },
            )
            .unwrap_err()
        };
        assert!(matches!(run(0.), GridError::Refine(_)));
        assert!(
            matches!(run(1e-11), GridError::Failed(err) if err.to_string().contains("Jacobian harmonic 2"))
        );
    }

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

#[cfg(test)]
#[path = "qp_conversion_tests.rs"]
mod qp_conversion_tests;

#[cfg(test)]
#[path = "pac_parity.rs"]
pub(super) mod parity;
