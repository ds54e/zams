//! Recycled right-preconditioned GMRES for the affine AC pencil G + jωC.
//! Supply the two real matrices from [`crate::Circuit::ac_jacobians`] or
//! aligned CSC stamps. Frequency-dependent overlays such as propagation
//! delays are outside this pencil. All angular frequencies are in rad/s.
//!
//! Each band starts with its own pivoted LU. Large fixed-drive Hz sweeps
//! share an Arnoldi basis across shifts. General forward and plain-transpose
//! solves share the factor and keep separate harmonic Ritz spaces. Only
//! a fresh residual in the original MNA equations can accept a solution.
//! Paired responses must agree to 1e-11 relative to their larger magnitude
//! or unity, whichever is greater.

use crate::complex::ComplexSum;
use crate::linear::{two_sum, Backend, Matrix};
use crate::sparse_lu::{ComplexGpLu, CscPattern, SparseLuBackend};
use crate::{
    error, AcPoint, BranchPool, Circuit, CircuitBuilder, Complex64 as Z, Node, Result, Source,
    XfSource, GROUND,
};
use std::collections::BTreeMap;
use std::f64::consts::TAU;

#[expect(clippy::duplicate_mod, reason = "power_fsm keeps portable_sha private")]
#[path = "../../zams-cli/src/portable_sha.rs"]
mod portable_sha;

type Vector = Vec<Z>;
const BASIS: usize = 64;
const SHIFT_FAILURE_LIMIT: usize = 2;

/// A forward drive bound to the independent sources in a circuit builder.
/// The check uses the circuit's AC assembly at the same operating point as
/// the sweep. Named unit drives only need the signed source rows.
pub struct AcExcitation {
    sources: BTreeMap<String, (Node, Node)>,
    rows: BTreeMap<Node, Z>,
    check_sum: bool,
}

impl AcExcitation {
    /// Supply every independent source by lowercase name, including inactive
    /// ones, with its positive and negative injection rows and total phasor.
    /// Use a dedicated builder for the sweep. For deck phasors this installs
    /// opposing AC currents for the null check in [Self::checked_rhs].
    pub fn bind(
        builder: &mut CircuitBuilder,
        drives: BTreeMap<String, ((Node, Node), Z)>,
        source: Option<&str>,
    ) -> Result<Self> {
        let mut sources = BTreeMap::new();
        let mut sums = BTreeMap::<Node, (Z, Z)>::new();
        let canonical = builder.has_netlist_instances();
        let mut active = false;
        for (name, ((p, n), ac)) in drives {
            let value = match source {
                Some(s) if s.eq_ignore_ascii_case(&name) => Z::new(1., 0.),
                Some(_) => Z::default(),
                None => ac,
            };
            sources.insert(name, (p, n));
            if value == Z::default() {
                continue;
            }
            active = true;
            for (row, z) in [(p, value), (n, value * -1.)] {
                if row != GROUND {
                    let (hi, lo) = sums.entry(row).or_default();
                    // Mirror ac_rhs, including roundoff, so the opposing
                    // injections test the exact RHS of this circuit.
                    if canonical {
                        *hi += z;
                        continue;
                    }
                    let (re, dr) = two_sum(hi.re, z.re);
                    let (im, di) = two_sum(hi.im, z.im);
                    *hi = Z::new(re, im);
                    *lo += Z::new(dr, di);
                }
            }
        }
        let Some((last, _)) = sources.last_key_value().filter(|_| active) else {
            return Err(error(match source {
                Some(s) => format!("unknown independent source {s}"),
                None => "AC sweep requires a nonzero AC excitation or a named unit source".into(),
            }));
        };

        // Test the difference *before* solving, so a tiny missing drive is
        // never masked by roundoff in Y x. The circuit sums in name order.
        // Append -hi, then -lo for builders with compensated phasors.
        // These zero-DC injections
        // add no unknowns, conductance, charge or load to the operating point.
        let last = last.clone();
        let mut rows = BTreeMap::new();
        for (row, (hi, lo)) in sums {
            let b = hi + lo;
            if !b.is_finite() {
                return Err(error("non-finite sum of AC excitations"));
            }
            rows.insert(row, b);
            if source.is_none() {
                for (i, z) in [hi, lo].into_iter().enumerate() {
                    if z != Z::default() {
                        let name = format!("{last}#check-{}-{i}", row.0);
                        builder.named_current(&name, row, GROUND, Source::Dc(0.), z)?;
                        sources.insert(name, (GROUND, row));
                    }
                }
            }
        }
        Ok(Self {
            sources,
            rows,
            check_sum: source.is_none(),
        })
    }

    /// Return the checked RHS and the number of independent factorizations
    /// used by the check. Reject a missing carrier even if its net effect
    /// would have cancelled with another source.
    pub fn checked_rhs(self, circuit: &Circuit, bias: &[f64], hz: f64) -> Result<(Vec<Z>, usize)> {
        if bias.len() != circuit.initial().len() {
            return Err(error("invalid AC excitation bias dimension"));
        }
        let (carriers, stamps) = circuit.xf_drives();
        let mut expected = self.sources;
        // AC and XF share the same signed unit injections. Distinct nonzero
        // row labels identify an unexpected return (ground has label zero).
        // Mark the proposed endpoints in the other quadrature for polarity.
        let mut probe: Vector = (1..=bias.len()).map(|i| Z::new(i as f64, 0.)).collect();
        for (carrier, stamp) in carriers.iter().zip(stamps) {
            let name = match carrier {
                XfSource::Voltage(name) | XfSource::Current(name) => name,
                XfSource::RfPort(_) => continue,
            };
            let (p, n) = expected
                .remove(name)
                .ok_or_else(|| error(format!("missing AC excitation for circuit source {name}")))?;
            for (row, sign) in [(p, 1.), (n, -1.)] {
                if row != GROUND {
                    probe
                        .get_mut(row.0)
                        .ok_or_else(|| error("invalid AC source row"))?
                        .im += sign;
                }
            }
            let at = |row: Node| probe.get(row.0).copied().unwrap_or_default();
            if stamp.project(&probe) != at(p) - at(n) {
                return Err(error(format!("AC excitation row mismatch for {name}")));
            }
            for row in [p, n] {
                if row != GROUND {
                    probe[row.0].im = 0.;
                }
            }
        }
        if let Some((name, _)) = expected.first_key_value() {
            return Err(error(format!("AC excitation {name} missing from circuit")));
        }
        if self.check_sum {
            let zero = circuit.map_ac_frequencies_at_state(
                &[hz],
                (0., bias),
                1,
                &Backend::Auto,
                |point| point.x.iter().all(|&x| x == Z::default()),
            )?;
            if zero != [true] {
                return Err(error("AC excitation mismatch against circuit RHS"));
            }
        }
        let mut rhs = probe;
        rhs.fill(Z::default());
        for (row, b) in self.rows {
            rhs[row.0] = b;
        }
        Ok((rhs, usize::from(self.check_sum)))
    }
}

/// A single point in input order. Supply at least one right-hand side.
/// A fixed excitation can borrow the same slice throughout the sweep.
#[derive(Clone, Copy, Debug)]
pub struct Frequency<'a> {
    pub omega: f64,
    pub forward: Option<&'a [Z]>,
    pub transpose: Option<&'a [Z]>,
}

#[derive(Clone, Copy, Debug)]
pub struct SweepConfig<'a> {
    /// Tolerance in (0, 1) for the relative Euclidean residual before final
    /// rounding and the rowwise backward error of the returned phasors.
    pub tol: f64,
    /// Number of contiguous points per independent band.
    pub band_size: usize,
    /// Maximum concurrent bands. The default runs the same bands serially.
    pub workers: usize,
    /// Refresh at the current frequency if either solve exceeds this many steps.
    pub refresh_iters: usize,
    /// Hard Arnoldi budget per direction, including restarts.
    pub max_iters: usize,
    /// Recycled columns retained across frequencies (0 to 63). This caps
    /// the shifted basis or the harmonic Ritz space across GMRES restarts.
    /// Zero keeps the same previous-solution seed for ordinary GMRES.
    pub recycle: usize,
    /// For tabulated forward responses, check both quadratures separately
    /// and refactor when cancellation obscures a requested MNA component.
    pub readouts: Option<&'a [usize]>,
}

impl Default for SweepConfig<'_> {
    fn default() -> Self {
        Self {
            tol: 1e-12,
            band_size: 25,
            workers: 1,
            refresh_iters: 80,
            max_iters: 96,
            recycle: 18,
            readouts: None,
        }
    }
}

#[derive(Debug, PartialEq)]
pub struct Solution {
    pub x: Vec<Z>,
    /// ||b - Ax||₂ / ||b||₂ on the returned FP64 phasors. Final rounding
    /// can raise this above [`SweepConfig::tol`]. A zero drive reports zero.
    pub relative_residual: f64,
    /// Largest |r_i| / (||A_i||₁ ||x||∞ + |b_i|) in the live equations.
    pub backward_error: f64,
}

#[derive(Debug, PartialEq)]
pub struct SweepPoint {
    pub omega: f64,
    pub forward: Option<Solution>,
    pub transpose: Option<Solution>,
    /// Successful numeric LU builds, including refactors and any growth retry.
    pub lu_factorizations: usize,
    /// Includes work discarded by a refresh or fallback.
    pub krylov_iters: usize,
    /// Certified directions that used a subspace from a prior frequency.
    /// A refresh discards both directions' hits, but retains Krylov work.
    pub recycled_subspace_hits: usize,
}

#[derive(Debug, PartialEq)]
pub struct SweepReport {
    pub points: Vec<SweepPoint>,
    pub total_frequencies: usize,
    pub lu_factorizations: usize,
    pub total_krylov_iters: usize,
    /// For a nonzero shifted drive, each frequency is either a direct LU
    /// point, the first successful basis build at its anchor, or one hit.
    /// Growth retries count as extra LU factorizations.
    pub recycled_subspace_hits: usize,
    pub max_relative_residual: f64,
    pub max_backward_error: f64,
    /// Canonical SHA-256 over ordered frequencies, work, residuals and phasors.
    pub sha256: String,
}

/// Projected forward responses and certification statistics for one band.
pub struct ProjectedBand<T> {
    pub points: Vec<T>,
    pub lu_factorizations: usize,
    pub recycled_subspace_hits: usize,
    pub max_backward_error: f64,
}

/// A fixed sparse pattern and symbolic analysis shared by all bands.
pub struct AcPencil {
    pattern: CscPattern,
    g: Vec<f64>,
    c: Vec<f64>,
    prototype: ComplexGpLu,
}

impl AcPencil {
    /// Merge the sparsity patterns once, including charge-only coordinates.
    pub fn new(g: &Matrix, c: &Matrix) -> Result<Self> {
        if g.dim() != c.dim() {
            return Err(error("AC Jacobian dimensions differ"));
        }
        let mut union = g.clone();
        union.add_scaled(c, 1.);
        let pattern = CscPattern::from_matrix(&union)?.pattern;
        let mut flow = Vec::with_capacity(pattern.row_idx.len());
        let mut charge = Vec::with_capacity(pattern.row_idx.len());
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for &i in &pattern.row_idx[col[0]..col[1]] {
                flow.push(g.get(i, j));
                charge.push(c.get(i, j));
            }
        }
        Self::from_csc(pattern, flow, charge)
    }

    /// Both real arrays must follow the same CSC slot order as `pattern`.
    pub fn from_csc(pattern: CscPattern, g: Vec<f64>, c: Vec<f64>) -> Result<Self> {
        if pattern.n == 0 || g.len() != pattern.row_idx.len() || c.len() != g.len() {
            return Err(error("invalid AC pencil dimensions"));
        }
        if g.iter().chain(&c).any(|x| !x.is_finite()) {
            return Err(error("non-finite AC pencil"));
        }
        let prototype = ComplexGpLu::analyze(&pattern)?;
        Ok(Self {
            pattern,
            g,
            c,
            prototype,
        })
    }

    /// Solve in the supplied order. Band boundaries depend only on `band_size`.
    /// An error at any point rejects the entire sweep.
    pub fn sweep(&self, frequencies: &[Frequency<'_>], config: SweepConfig) -> Result<SweepReport> {
        self.sweep_grid(frequencies, None, config)
    }

    /// Sweep a constant forward drive on a grid in Hz. Preserve the direct
    /// LU stamp order (C * Hz) * 2π, including the first rounding.
    pub fn sweep_hz(&self, hz: &[f64], rhs: &[Z], config: SweepConfig) -> Result<SweepReport> {
        self.sweep_grid(&Self::forward_grid(hz, rhs), Some(hz), config)
    }

    fn forward_grid<'a>(hz: &[f64], rhs: &'a [Z]) -> Vec<Frequency<'a>> {
        hz.iter()
            .map(|&f| Frequency {
                omega: TAU * f,
                forward: Some(rhs),
                transpose: None,
            })
            .collect()
    }

    /// Project a single independently scheduled band, retaining a full solution
    /// only until it has seeded the next point. The caller chooses the band
    /// boundaries and concurrency instead of `band_size` and `workers`.
    pub fn map_band_hz<T>(
        &self,
        hz: &[f64],
        rhs: &[Z],
        config: SweepConfig,
        project: impl Fn(AcPoint) -> T,
    ) -> Result<ProjectedBand<T>> {
        let grid = Self::forward_grid(hz, rhs);
        self.validate_grid(&grid, Some(hz), config)?;
        let (mut lu, mut hits, mut worst) = (0, 0, 0_f64);
        let points = self.solve_band(&grid, Some(hz), config, |i, p| {
            let s = p
                .forward
                .ok_or_else(|| error("missing recycled AC solution"))?;
            lu += p.lu_factorizations;
            hits += p.recycled_subspace_hits;
            worst = worst.max(s.backward_error);
            Ok(project(AcPoint {
                frequency_hz: hz[i],
                x: s.x,
            }))
        })?;
        Ok(ProjectedBand {
            points,
            lu_factorizations: lu,
            recycled_subspace_hits: hits,
            max_backward_error: worst,
        })
    }

    fn validate_grid(
        &self,
        frequencies: &[Frequency<'_>],
        hz: Option<&[f64]>,
        config: SweepConfig,
    ) -> Result<()> {
        if frequencies.is_empty()
            || config.band_size == 0
            || config.workers == 0
            || !(0. < config.tol && config.tol < 1.)
            || config.max_iters == 0
            || config.recycle >= BASIS
            || config
                .readouts
                .is_some_and(|rows| rows.iter().any(|&i| i >= self.pattern.n))
        {
            return Err(error("invalid recycled AC sweep configuration"));
        }
        for (index, f) in frequencies.iter().enumerate() {
            let location = || {
                hz.map_or_else(
                    || format!("index {index}"),
                    |grid| format!("{} Hz", grid[index]),
                )
            };
            if !f.omega.is_finite() || f.omega <= 0. {
                return Err(error(format!(
                    "invalid AC angular frequency at {}",
                    location()
                )));
            }
            // Hz grids borrow the same forward RHS at every frequency.
            if hz.is_some() && index != 0 {
                continue;
            }
            if (f.forward.is_none() && f.transpose.is_none())
                || [f.forward, f.transpose]
                    .into_iter()
                    .flatten()
                    .any(|b| b.len() != self.pattern.n || !norm(b).is_finite())
            {
                return Err(error(format!("invalid AC excitation at {}", location())));
            }
        }
        Ok(())
    }

    fn sweep_grid(
        &self,
        frequencies: &[Frequency<'_>],
        hz: Option<&[f64]>,
        config: SweepConfig,
    ) -> Result<SweepReport> {
        self.validate_grid(frequencies, hz, config)?;
        let bands = BranchPool::map_sweep(
            frequencies.len().div_ceil(config.band_size),
            config.workers,
            || Ok(()),
            |_, band| {
                let start = band * config.band_size;
                let end = start
                    .saturating_add(config.band_size)
                    .min(frequencies.len());
                let band = &frequencies[start..end];
                match hz {
                    Some(grid) => {
                        self.solve_band(band, Some(&grid[start..end]), config, |_, p| Ok(p))
                    }
                    None => self.band(band, config),
                }
            },
        )?;
        Ok(SweepReport::collect(bands.into_iter().flatten().collect()))
    }

    fn band(&self, frequencies: &[Frequency<'_>], config: SweepConfig) -> Result<Vec<SweepPoint>> {
        self.solve_band(frequencies, None, config, |_, p| Ok(p))
    }

    fn solve_band<T>(
        &self,
        frequencies: &[Frequency<'_>],
        hz: Option<&[f64]>,
        config: SweepConfig,
        mut project: impl FnMut(usize, SweepPoint) -> Result<T>,
    ) -> Result<Vec<T>> {
        // Start from identical symbolic state even if the lane ran another band.
        let mut lu = self.prototype.clone();
        let mut scratch = vec![Z::default(); self.pattern.n];
        let mut live = vec![Z::default(); self.g.len()];
        let mut anchor = Vec::with_capacity(live.len());
        let mut saved: [Vec<Vector>; 2] = Default::default();
        let mut shifted = ShiftSpace::default();
        // Only Hz grids guarantee one unchanged forward drive. Amortize
        // two-word basis storage on large systems where repeated QR dominates.
        let shifts = hz.filter(|_| config.recycle > 0 && self.pattern.n >= 1024);
        // After two consecutive failed shifts, use certified direct solves
        // for the rest of this band. Each new band tries Arnoldi afresh.
        let mut shift_failures = 0;
        let mut points = Vec::with_capacity(frequencies.len());
        let mut previous: Option<SweepPoint> = None;
        for (i, f) in frequencies.iter().enumerate() {
            for ((z, &g), &c) in live.iter_mut().zip(&self.g).zip(&self.c) {
                *z = Z::new(
                    g,
                    hz.map_or_else(|| c * f.omega, |grid| (c * grid[i]) * TAU),
                );
                if !z.is_finite() {
                    return Err(error(format!("AC stamp overflow at {} rad/s", f.omega)));
                }
            }
            let mut work = Work::default();
            let mut lu_factorizations = 0;
            let mut refresh = previous.is_none() || shift_failures >= SHIFT_FAILURE_LIMIT;
            let seeds = previous
                .as_ref()
                .map_or([None, None], |p| [p.forward.as_ref(), p.transpose.as_ref()]);
            // A retry replaces both solutions. Discard both recycle spaces
            // when the anchor changes, retaining the work already spent.
            let [forward, transpose] = 'attempt: loop {
                if refresh {
                    work.hits = 0;
                    let before = lu.stats();
                    // A failed iteration may have crossed a change in pivot order.
                    lu.start_frequency_chunk();
                    lu.factor_frequency(&live)
                        .map_err(|e| error(format!("AC anchor at {} rad/s: {e}", f.omega)))?;
                    let after = lu.stats();
                    lu_factorizations = ((after.factor_calls - before.factor_calls)
                        + (after.refactor_calls - before.refactor_calls))
                        as usize;
                    anchor.clone_from(&live);
                    saved = Default::default();
                    if let Some(grid) = shifts {
                        shifted = ShiftSpace {
                            hz: grid[i],
                            ..Default::default()
                        };
                    }
                }
                let mut solutions = [None, None];
                for (side, rhs) in [f.forward, f.transpose].into_iter().enumerate() {
                    let Some(b) = rhs else {
                        saved[side].clear();
                        continue;
                    };
                    let mut system = System {
                        pattern: &self.pattern,
                        values: &live,
                        transpose: side == 1,
                        lu: &lu,
                        scratch: &mut scratch,
                    };
                    let solution = if refresh {
                        system.direct(b, config.tol).ok_or_else(|| {
                            error(format!("uncertified AC anchor at {} rad/s", f.omega))
                        })?
                    } else {
                        let trial = if let Some(grid) = shifts {
                            shifted.solve(&mut system, grid[i], &anchor, b, config, &mut work)
                        } else {
                            system.gmres(
                                b,
                                seeds[side],
                                &anchor,
                                &mut saved[side],
                                config,
                                &mut work,
                            )
                        };
                        let Some(solution) = trial else {
                            if shifts.is_some() {
                                shift_failures += 1;
                            }
                            refresh = true;
                            continue 'attempt;
                        };
                        shift_failures = 0;
                        solution
                    };
                    solutions[side] = Some(solution);
                }
                if let (Some(b), Some(c), [Some(forward), Some(adjoint)]) =
                    (f.forward, f.transpose, &solutions)
                {
                    if !dual_responses_agree(b, c, &forward.x, &adjoint.x) {
                        if refresh {
                            return Err(error(format!("AC duality failed at {} rad/s", f.omega)));
                        }
                        refresh = true;
                        continue 'attempt;
                    }
                }
                break solutions;
            };
            let point = SweepPoint {
                omega: f.omega,
                forward,
                transpose,
                lu_factorizations,
                krylov_iters: work.steps,
                recycled_subspace_hits: work.hits,
            };
            if let Some(p) = previous.replace(point) {
                points.push(project(i - 1, p)?);
            }
        }
        if let Some(p) = previous {
            points.push(project(frequencies.len() - 1, p)?);
        }
        Ok(points)
    }
}

#[derive(Default)]
struct Work {
    steps: usize,
    hits: usize,
}

impl SweepReport {
    fn collect(points: Vec<SweepPoint>) -> Self {
        // Hash each row separately to bound temporary storage for wide sweeps.
        // Words are little endian, including both IEEE words of each phasor.
        let mut digest = b"ac-recycling-v1".to_vec();
        let mut row = Vec::new();
        let mut max_relative_residual = 0_f64;
        let mut max_backward_error = 0_f64;
        for p in &points {
            row.clear();
            row.extend(p.omega.to_le_bytes());
            for count in [
                p.lu_factorizations,
                p.krylov_iters,
                p.recycled_subspace_hits,
            ] {
                row.extend((count as u64).to_le_bytes());
            }
            for s in [&p.forward, &p.transpose] {
                row.push(u8::from(s.is_some()));
                if let Some(s) = s {
                    max_relative_residual = max_relative_residual.max(s.relative_residual);
                    max_backward_error = max_backward_error.max(s.backward_error);
                    row.extend(s.relative_residual.to_le_bytes());
                    row.extend((s.x.len() as u64).to_le_bytes());
                    for z in &s.x {
                        row.extend(z.re.to_le_bytes());
                        row.extend(z.im.to_le_bytes());
                    }
                }
            }
            digest.extend(portable_sha::sha256_bytes(&row));
        }
        Self {
            total_frequencies: points.len(),
            lu_factorizations: points.iter().map(|p| p.lu_factorizations).sum(),
            total_krylov_iters: points.iter().map(|p| p.krylov_iters).sum(),
            recycled_subspace_hits: points.iter().map(|p| p.recycled_subspace_hits).sum(),
            max_relative_residual,
            max_backward_error,
            sha256: portable_sha::hex(&portable_sha::sha256_bytes(&digest)),
            points,
        }
    }
}

fn norm(x: &[Z]) -> f64 {
    let square = x.iter().map(|z| z.re * z.re + z.im * z.im).sum::<f64>();
    if square.is_normal() || square.is_nan() {
        square.sqrt()
    } else {
        // Preserve the residual test for very large and very small drives.
        x.iter().fold(0_f64, |a, z| a.hypot(z.re).hypot(z.im))
    }
}

fn dot(x: &[Z], y: &[Z]) -> Z {
    x.iter()
        .zip(y)
        .fold(Z::default(), |s, (&x, &y)| s + x.conj() * y)
}

// Backward error alone cannot bound the response of an ill-conditioned
// circuit. Use the plain transpose here, with compensation for cancellation.
fn dual_responses_agree(b: &[Z], c: &[Z], x: &[Z], lambda: &[Z]) -> bool {
    let response = |u: &[Z], v: &[Z]| {
        let mut sum = ComplexSum::default();
        for (&a, &b) in u.iter().zip(v) {
            sum.add_product(a, b);
        }
        sum.value()
    };
    let forward = response(c, x);
    let adjoint = response(lambda, b);
    let scale = 1_f64.max(forward.abs()).max(adjoint.abs());
    scale.is_finite() && (forward - adjoint).abs() / scale <= 1e-11
}

fn axpy(y: &mut [Z], a: Z, x: &[Z]) {
    for (v, &u) in y.iter_mut().zip(x) {
        *v += a * u;
    }
}

// Keep corrections smaller than an ulp of a node voltage on refinement
// and restart. Ordinary first attempts need only one word per component.
fn correct(x: &mut [Z], low: &mut [Z], a: Z, u: &[Z]) {
    if low.is_empty() {
        return axpy(x, a, u);
    }
    for ((x, tail), &v) in x.iter_mut().zip(low).zip(u) {
        let delta = a * v + *tail;
        (x.re, tail.re) = two_sum(x.re, delta.re);
        (x.im, tail.im) = two_sum(x.im, delta.im);
    }
}

fn divide(x: &mut [Z], d: f64) {
    for z in x {
        z.re /= d;
        z.im /= d;
    }
}

struct System<'a> {
    pattern: &'a CscPattern,
    values: &'a [Z],
    transpose: bool,
    lu: &'a ComplexGpLu,
    scratch: &'a mut [Z],
}

// For a constant drive and anchor A, A(f) A⁻¹ = I + t D A⁻¹,
// with t = f / f_anchor - 1 and D = jω_anchor C. Arnoldi on D A⁻¹
// therefore serves every shift. Grow Q and U = A⁻¹Q once per anchor,
// then project only the small Hessenberg matrix at each frequency.
#[derive(Default)]
struct ShiftSpace {
    hz: f64,
    q: Vec<Vector>,
    u: Vec<Vec<ComplexSum>>,
    h: Vec<Vector>,
    fixed: Vec<(usize, Z)>,
}

impl ShiftSpace {
    // A grounded voltage source imposes ±x_j = b_i. In particular a
    // zero quadrature there must stay exactly zero after projection.
    fn constraints(&mut self, pattern: &CscPattern, anchor: &[Z], b: &[Z]) {
        let mut degree = vec![0_usize; pattern.n];
        for &i in &pattern.row_idx {
            degree[i] += 1;
        }
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for k in col[0]..col[1] {
                let i = pattern.row_idx[k];
                let a = anchor[k];
                if degree[i] == 1 && a.im == 0. && a.re.abs() == 1. {
                    self.fixed.push((j, b[i] * a.re));
                }
            }
        }
    }

    fn extend(&mut self, system: &mut System<'_>, anchor: &[Z]) -> Option<()> {
        let q = self.q.get(self.u.len())?;
        let mut u = q.clone();
        system.solve_anchor(&mut u);
        // Refine each physical column once, retaining the sub-ULP voltage
        // corrections that carry current across milliohm links.
        let mut correction = system.residual_at(anchor, q, &u);
        system.solve_anchor(&mut correction);
        let mut column = Vec::with_capacity(u.len());
        for (x, dx) in u.iter_mut().zip(correction) {
            let mut z = ComplexSum::from(*x);
            z.add(dx);
            *x = z.value();
            column.push(z);
        }
        let mut v = vec![Z::default(); u.len()];
        system.products(anchor, &u, |i, a, x| {
            v[i].re -= a.im * x.im;
            v[i].im += a.im * x.re;
        });
        let mut h = vec![Z::default(); self.q.len()];
        for _ in 0..2 {
            for (entry, q) in h.iter_mut().zip(&self.q) {
                let d = dot(q, &v);
                *entry += d;
                axpy(&mut v, d * -1., q);
            }
        }
        let sub = norm(&v);
        if !sub.is_finite() {
            return None;
        }
        h.push(Z::new(sub, 0.));
        self.u.push(column);
        self.h.push(h);
        if sub > 0. {
            divide(&mut v, sub);
            self.q.push(v);
        }
        Some(())
    }

    fn solve(
        &mut self,
        system: &mut System<'_>,
        hz: f64,
        anchor: &[Z],
        b: &[Z],
        config: SweepConfig,
        work: &mut Work,
    ) -> Option<Solution> {
        let scale = norm(b);
        if scale == 0. {
            return Some(Solution {
                x: b.to_vec(),
                relative_residual: 0.,
                backward_error: 0.,
            });
        }
        let reused = !self.q.is_empty();
        if !reused {
            self.constraints(system.pattern, anchor, b);
            let mut q = b.to_vec();
            divide(&mut q, scale);
            self.q.push(q);
        }
        let t = (hz - self.hz) / self.hz;
        // Eliminate the single subdiagonal of I + t H one column at a
        // time. The trailing RHS estimates the unrepresented residual.
        let mut target = 0.1 * config.tol * scale;
        let mut upper = Vec::new();
        let mut multipliers = Vec::new();
        let mut y = vec![Z::new(scale, 0.)];
        for j in 0..config.recycle {
            if j == self.h.len() {
                if work.steps >= config.refresh_iters.min(config.max_iters) {
                    return None;
                }
                self.extend(system, anchor)?;
                work.steps += 1;
            }
            let mut col: Vector = self.h[j].iter().map(|&v| v * t).collect();
            col[j].re += 1.;
            for (i, &m) in multipliers.iter().enumerate() {
                let update = col[i] * m;
                col[i + 1] -= update;
            }
            let m = col[j + 1] / col[j];
            if !m.is_finite() {
                return None;
            }
            multipliers.push(m);
            upper.push(col);
            let tail = m * y[j] * -1.;
            // A small reactive response can be the entire imaginary
            // quadrature. Resolve it relative to the first shift correction.
            if j == 0 {
                target = target.min(0.1 * config.tol * tail.abs());
            }
            if tail.abs() <= target {
                break;
            }
            y.push(tail);
        }
        if y.len() != upper.len() {
            return None;
        }
        let mut sum = vec![ComplexSum::default(); b.len()];
        for j in (0..y.len()).rev() {
            let weight = y[j] / upper[j][j];
            axpy(&mut y[..j], weight * -1., &upper[j][..j]);
            for (s, &u) in sum.iter_mut().zip(&self.u[j]) {
                s.add_scaled(u, weight);
            }
        }
        for &(j, value) in &self.fixed {
            sum[j] = ComplexSum::from(value);
        }
        let x: Vector = sum.iter().map(|z| z.value()).collect();
        let low: Vector = sum
            .into_iter()
            .zip(&x)
            .map(|(z, &v)| z.difference(v.into()))
            .collect();
        // Only the independently stamped live equations can accept a trial.
        let (_, relative_residual, error) =
            system.checked_residual(b, &x, &low, scale, |r, rel| {
                system.trial_error(b, &x, r, rel, config)
            });
        let backward_error = error?;
        work.hits += usize::from(reused);
        Some(Solution {
            x,
            relative_residual,
            backward_error,
        })
    }
}

// Paired columns in physical coordinates. Y U = Q with Qᴴ Q = I.
struct Column {
    u: Vector,
    q: Vector,
}

// Add the projection to an iterate, or subtract it from a trial column
// to keep Y U = Q during orthogonalization.
fn project(space: &[Column], r: &mut [Z], mut update: impl FnMut(Z, &[Z])) {
    for column in space {
        let h = dot(&column.q, r);
        axpy(r, h * -1., &column.q);
        update(h, &column.u);
    }
}

impl System<'_> {
    fn solve_anchor(&mut self, x: &mut [Z]) {
        if self.transpose {
            self.lu.solve_transpose(x, self.scratch);
        } else {
            self.lu.solve(x, self.scratch);
        }
    }

    fn products(&self, values: &[Z], x: &[Z], mut add: impl FnMut(usize, Z, Z)) {
        for (j, col) in self.pattern.col_ptr.windows(2).enumerate() {
            let slots = col[0]..col[1];
            for (&i, &v) in self.pattern.row_idx[slots.clone()]
                .iter()
                .zip(&values[slots])
            {
                // No conjugation in the circuit adjoint.
                if self.transpose {
                    add(j, v, x[i]);
                } else {
                    add(i, v, x[j]);
                }
            }
        }
    }

    fn product(&self, values: &[Z], x: &[Z]) -> Vector {
        let mut y = vec![Z::default(); x.len()];
        self.products(values, x, |i, a, b| y[i] += a * b);
        y
    }

    // Re-evaluate the *live* CSC equations, including the low words lost
    // when capacitor and inductor currents cancel at a tank resonance.
    fn residual(&self, b: &[Z], x: &[Z]) -> Vector {
        self.residual_at(self.values, b, x)
    }

    fn residual_at(&self, values: &[Z], b: &[Z], x: &[Z]) -> Vector {
        let mut r: Vec<_> = b.iter().copied().map(ComplexSum::from).collect();
        self.products(values, x, |i, a, v| r[i].add_product(a, v * -1.));
        r.into_iter().map(ComplexSum::value).collect()
    }

    // A small current residual at a high-impedance gate can still imply a
    // large voltage error. Bound each row by (||A_i||₁ ||x||∞ + |b_i|) tol.
    // This implies the normwise backward-error bound without letting a via
    // set the scale for every row. The transpose uses the live column sums.
    fn certified_error(&self, b: &[Z], x: &[Z], r: &[Z], relative: f64, tol: f64) -> Option<f64> {
        if !relative.is_finite() || relative > tol {
            return None;
        }
        let xmax = x.iter().map(|z| z.abs()).fold(0., f64::max);
        let mut sums = vec![0.; b.len()];
        self.products(self.values, x, |i, a, _| sums[i] += a.abs());
        let mut worst = 0_f64;
        for ((sum, b), r) in sums.into_iter().zip(b).zip(r) {
            let scale = sum * xmax + b.abs();
            let defect = r.abs();
            if !scale.is_finite() || !defect.is_finite() || defect > tol * scale {
                return None;
            }
            if scale > 0. {
                worst = worst.max(defect / scale);
            }
        }
        Some(worst)
    }

    // Rounding a voltage across a milliohm can change the current by more
    // than tol * ||b||. Test the norm of b - A(x + low) and use that residual
    // for the next correction. Check every row and report the norm on x itself.
    fn checked_residual(
        &self,
        b: &[Z],
        x: &[Z],
        low: &[Z],
        scale: f64,
        check: impl FnOnce(&[Z], f64) -> Option<f64>,
    ) -> (Vector, f64, Option<f64>) {
        let r = self.residual(b, x);
        let d = norm(&r);
        let relative = if scale == 0. && d == 0. {
            0.
        } else {
            d / scale
        };
        if !relative.is_finite() {
            return (r, relative, None);
        }
        let refined = (!low.is_empty()).then(|| self.residual(&r, low));
        let error = check(&r, refined.as_ref().map_or(relative, |v| norm(v) / scale));
        (refined.unwrap_or(r), relative, error)
    }

    fn direct(&mut self, b: &[Z], tol: f64) -> Option<Solution> {
        let scale = norm(b);
        let mut x = vec![Z::default(); b.len()];
        let mut low = Vec::new();
        let mut r = b.to_vec();
        for _ in 0..=3 {
            self.solve_anchor(&mut r);
            correct(&mut x, &mut low, Z::new(1., 0.), &r);
            let (next, relative_residual, error) =
                self.checked_residual(b, &x, &low, scale, |r, rel| {
                    self.certified_error(b, &x, r, rel, tol)
                });
            if let Some(backward_error) = error {
                return Some(Solution {
                    x,
                    relative_residual,
                    backward_error,
                });
            }
            low.resize(b.len(), Z::default());
            r = next;
        }
        None
    }

    fn gmres(
        &mut self,
        b: &[Z],
        seed: Option<&Solution>,
        anchor: &[Z],
        saved: &mut Vec<Vector>,
        config: SweepConfig,
        work: &mut Work,
    ) -> Option<Solution> {
        let scale = norm(b);
        if scale == 0. {
            return Some(Solution {
                x: b.to_vec(),
                relative_residual: 0.,
                backward_error: 0.,
            });
        }
        // A scalar system has no room for a recycled subspace. Use the
        // live quotient as its trial and certify it like any other seed.
        let mut x = if b.len() == 1 {
            vec![b[0] / self.values[0]]
        } else {
            seed.map_or_else(|| vec![Z::default(); b.len()], |s| s.x.clone())
        };
        let mut r = self.residual(b, &x);
        let mut before = norm(&r);
        if !before.is_finite() || before > scale {
            x.fill(Z::default());
            r.copy_from_slice(b);
            before = scale;
        }
        let start = work.steps;
        let width = BASIS.min(b.len());
        let keep = config.recycle.min(width - 1);
        let mut low = Vec::new();
        let mut relative_residual = before / scale;
        let mut certified = self.trial_error(b, &x, &r, relative_residual, config);
        let mut reused = false;
        while certified.is_none() {
            let cycle_start = work.steps;
            let mut space = self.refresh_space(std::mem::take(saved));
            if work.steps == start {
                reused = !space.is_empty();
            }
            for _ in 0..2 {
                project(&space, &mut r, |h, col| correct(&mut x, &mut low, h, col));
            }
            let mut beta = norm(&r);
            if beta != 0. && self.trial_error(b, &x, &r, beta / scale, config).is_none() {
                divide(&mut r, beta);
                let mut v = r.clone();
                while space.len() < width && work.steps - start < config.max_iters {
                    work.steps += 1;
                    let (cos, sin, breakdown) = self.arnoldi(&mut space, &mut v, &mut r)?;
                    if work.steps - start > config.refresh_iters {
                        return None;
                    }
                    correct(&mut x, &mut low, cos.conj() * beta, &space.last()?.u);
                    beta *= sin;
                    // Leave room for the discrepancy between the recursive
                    // residual and the independent CSC check below.
                    if breakdown || beta / scale <= 0.5 * config.tol {
                        break;
                    }
                }
            }
            (r, relative_residual, certified) =
                self.checked_residual(b, &x, &low, scale, |r, rel| {
                    self.trial_error(b, &x, r, rel, config)
                });
            let after = norm(&r);
            if !after.is_finite()
                || (certified.is_none()
                    && (work.steps - start == config.max_iters
                        || after >= before
                        || work.steps == cycle_start))
            {
                return None;
            }
            *saved = self.harmonic(space, anchor, keep);
            if certified.is_none() && relative_residual > config.tol {
                low.resize(b.len(), Z::default());
            }
            before = after;
        }
        work.hits += usize::from(reused);
        Some(Solution {
            x,
            relative_residual,
            backward_error: certified?,
        })
    }

    // A row scaled by the largest voltage can hide a tiny branch current.
    // Keep the original certificate, then bound each quadrature by the
    // absolute contributions that actually enter that equation.
    fn trial_error(
        &self,
        b: &[Z],
        x: &[Z],
        r: &[Z],
        relative: f64,
        config: SweepConfig,
    ) -> Option<f64> {
        let error = self.certified_error(b, x, r, relative, config.tol)?;
        if let Some(readouts) = config.readouts.filter(|_| !self.transpose) {
            let mut terms: Vec<_> = b.iter().map(|z| Z::new(z.re.abs(), z.im.abs())).collect();
            self.products(self.values, x, |i, a, v| {
                terms[i].re += (a.re * v.re).abs() + (a.im * v.im).abs();
                terms[i].im += (a.re * v.im).abs() + (a.im * v.re).abs();
            });
            for (s, r) in terms.iter().zip(r) {
                if !s.is_finite()
                    || r.re.abs() > config.tol * s.re
                    || r.im.abs() > config.tol * s.im
                {
                    return None;
                }
            }
            // A row can still have a defect of tol * s. In at least one
            // incident equation per quadrature, keep that budget (or the
            // roundoff floor) within 1e-11 of the readout's contribution.
            let floor = config.tol.max(4. * f64::EPSILON) / 1e-11;
            for &j in readouts {
                let mut real = false;
                let mut imag = false;
                for k in self.pattern.col_ptr[j]..self.pattern.col_ptr[j + 1] {
                    let a = self.values[k];
                    let s = terms[self.pattern.row_idx[k]];
                    if a.re != 0. {
                        real |= (a.re * x[j].re).abs() >= floor * s.re;
                        imag |= (a.re * x[j].im).abs() >= floor * s.im;
                    }
                    if a.im != 0. {
                        real |= (a.im * x[j].re).abs() >= floor * s.im;
                        imag |= (a.im * x[j].im).abs() >= floor * s.re;
                    }
                }
                if !real || !imag {
                    return None;
                }
            }
        }
        Some(error)
    }

    // The operator changed. Repeat QR on the new images, applying the
    // inverse triangular transformation to the physical columns as well.
    fn refresh_space(&self, saved: Vec<Vector>) -> Vec<Column> {
        let mut space: Vec<Column> = Vec::with_capacity(BASIS);
        for mut u in saved {
            let mut q = self.product(self.values, &u);
            let scale = norm(&q);
            for _ in 0..2 {
                project(&space, &mut q, |h, col| axpy(&mut u, h * -1., col));
            }
            let d = norm(&q);
            if d.is_finite() && d > 64. * f64::EPSILON * scale {
                divide(&mut q, d);
                divide(&mut u, d);
                if u.iter().all(|z| z.is_finite()) {
                    space.push(Column { u, q });
                }
            }
        }
        space
    }

    // [Q, tail] spans the recycled images and all Arnoldi vectors so far.
    // Orthogonalize Y P v twice in this rotated basis. For every Q component
    // removed from the image, remove its U component from P v. The two-column
    // unitary update then gives the next QR column and residual direction.
    fn arnoldi(
        &mut self,
        space: &mut Vec<Column>,
        v: &mut Vector,
        tail: &mut [Z],
    ) -> Option<(Z, f64, bool)> {
        let mut u = std::mem::take(v);
        self.solve_anchor(&mut u);
        *v = self.product(self.values, &u);
        let scale = norm(v);
        let mut h = Z::default();
        for _ in 0..2 {
            project(space, v, |h, col| axpy(&mut u, h * -1., col));
            let t = dot(tail, v);
            h += t;
            axpy(v, t * -1., tail);
        }
        let sub = norm(v);
        let d = h.abs().hypot(sub);
        let floor = 64. * f64::EPSILON * scale;
        if !d.is_finite() || d <= floor {
            return None;
        }
        let cos = Z::new(h.re / d, h.im / d);
        let sin = sub / d;
        divide(&mut u, d);
        if sub != 0. {
            divide(v, sub);
        }
        let mut q = Vec::with_capacity(v.len());
        for (t, &w) in tail.iter_mut().zip(v.iter()) {
            q.push(*t * cos + w * sin);
            *t = *t * sin - w * cos.conj();
        }
        space.push(Column { u, q });
        Some((cos, sin, sub <= floor))
    }

    // For B = Y Y_a^-1, the augmented search basis in right-preconditioned
    // coordinates is V = Y_a U. Since B V = Q, harmonic orthogonality gives
    // Qᴴ (Q z - θ V z) = 0, or (Qᴴ V) z = z / θ. This includes the old
    // recycle columns without forming normal equations or a dense MNA matrix.
    fn harmonic(&self, space: Vec<Column>, anchor: &[Z], keep: usize) -> Vec<Vector> {
        if keep == 0 {
            return Vec::new();
        }
        let m = space.len();
        if m <= keep {
            return space.into_iter().map(|col| col.u).collect();
        }
        let mut projected = vec![vec![Z::default(); m]; m];
        for (j, col) in space.iter().enumerate() {
            let v = self.product(anchor, &col.u);
            for (row, test) in projected.iter_mut().zip(&space) {
                row[j] = dot(&test.q, &v);
            }
        }
        let Ok(mut roots) = crate::passive::eigen(projected.clone()) else {
            // An unresolved small projection drops only the recycle space.
            return Vec::new();
        };
        // A pole can be close to either the live shift or the anchor.
        // Prioritize max(|θ - 1|, |1/θ - 1|) for outliers on either side.
        roots.retain(|&z| z != Z::default());
        let distance = |z: Z| (z - Z::new(1., 0.)).abs() / z.abs().min(1.);
        roots.sort_by(|&a, &b| distance(b).total_cmp(&distance(a)));
        roots
            .into_iter()
            .filter_map(|root| {
                let weights = ritz_vector(&projected, root)?;
                let mut u = vec![Z::default(); self.pattern.n];
                for (col, a) in space.iter().zip(weights) {
                    axpy(&mut u, a, &col.u);
                }
                Some(u)
            })
            .take(keep)
            .collect()
    }
}

// Complete pivoting on the tiny shifted projection. Leave the weakest
// coordinate free and check the candidate against the original eigenproblem.
fn ritz_vector(a: &[Vector], root: Z) -> Option<Vector> {
    let n = a.len();
    let mut t = a.to_vec();
    let mut order: Vec<_> = (0..n).collect();
    for (i, row) in t.iter_mut().enumerate() {
        row[i] -= root;
    }
    for k in 0..n - 1 {
        let (mut p, mut q, mut best) = (k, k, 0.);
        for (i, row) in t.iter().enumerate().skip(k) {
            for (j, z) in row.iter().enumerate().skip(k) {
                let size = z.re.abs().max(z.im.abs());
                if size > best {
                    (p, q, best) = (i, j, size);
                }
            }
        }
        if best == 0. {
            break;
        }
        t.swap(k, p);
        order.swap(k, q);
        for row in &mut t {
            row.swap(k, q);
        }
        let (pivot, rest) = t[k..].split_first_mut()?;
        for row in rest {
            let factor = row[k] / pivot[k];
            axpy(&mut row[k + 1..], factor * -1., &pivot[k + 1..]);
        }
    }
    let mut v = vec![Z::default(); n];
    v[order[n - 1]].re = 1.;
    for i in (0..n - 1).rev() {
        if t[i][i] != Z::default() {
            let mut sum = Z::default();
            for j in i + 1..n {
                sum -= t[i][j] * v[order[j]];
            }
            v[order[i]] = sum / t[i][i];
        }
    }
    for (row, &x) in a.iter().zip(&v) {
        let mut defect = root * x;
        let mut scale = root.abs();
        for (&b, &y) in row.iter().zip(&v) {
            defect -= b * y;
            scale += b.abs() * y.abs();
        }
        if !defect.is_finite() || defect.abs() > 1e-8 * scale {
            return None;
        }
    }
    Some(v)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{linear::Backend, CircuitBuilder, Source, GROUND};

    const PEAKS: [usize; 5] = [25, 62, 99, 136, 173];

    #[test]
    fn excitation_checks_carriers_before_cancellation_and_the_full_direct_rhs() -> Result<()> {
        let run = |omit_pair: bool, reverse: bool, mismatch: f64| {
            let mut builder = CircuitBuilder::new();
            let p = builder.node("p");
            let n = builder.node("n");
            builder.resistor(p, GROUND, 2.);
            builder.resistor(n, GROUND, 4.);
            let ac = Z::new(0.5, -0.25);
            builder.named_current("Ia", n, p, Source::Dc(0.), ac)?;
            builder.named_current("Ib", p, n, Source::Dc(0.), ac)?;
            builder.named_current("Ic", GROUND, p, Source::Dc(0.), ac)?;
            let mut drives = BTreeMap::from([("ic".into(), ((p, GROUND), ac))]);
            if !omit_pair {
                let rows = if reverse { (n, p) } else { (p, n) };
                drives.insert("ia".into(), (rows, ac + Z::new(mismatch, 0.)));
                drives.insert("ib".into(), ((n, p), ac));
            }
            let excitation = AcExcitation::bind(&mut builder, drives, None)?;
            let circuit = builder.build()?;
            excitation.checked_rhs(&circuit, &circuit.initial(), 1.)
        };
        let (rhs, checks) = run(false, false, 0.)?;
        assert_eq!(rhs, [Z::new(0.5, -0.25), Z::default()]);
        assert_eq!(checks, 1);
        assert!(run(true, false, 0.).is_err());
        assert!(run(false, true, 0.).is_err());
        // One ULP on an active source is below the solve tolerance.
        assert!(run(false, false, f64::EPSILON / 2.).is_err());
        Ok(())
    }

    #[test]
    fn shifted_band_builds_each_krylov_column_once_and_refreshes_at_capacity() -> Result<()> {
        // Three distinct RC poles, regardless of the number of copies.
        let n = 1024;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).collect(),
            row_idx: (0..n).collect(),
        };
        let c: Vec<_> = (0..n).map(|i| (1 + i % 3) as f64).collect();
        let pencil = AcPencil::from_csc(pattern, vec![2.; n], c)?;
        let drive = vec![Z::new(1., -0.25); n];
        let hz = [1., 1.5, 2., 2.5, 3.];
        let config = SweepConfig::default();
        let sweep = pencil.sweep_hz(&hz, &drive, config)?;
        assert_eq!(sweep.lu_factorizations, 1);
        assert_eq!(sweep.total_krylov_iters, 3);
        assert_eq!(sweep.recycled_subspace_hits, hz.len() - 2);
        for (point, f) in sweep.points.iter().zip(hz) {
            let solution = point.forward.as_ref().unwrap();
            for (&z, &c) in solution.x.iter().zip(&pencil.c) {
                let expected = drive[0] / Z::new(2., c * f * TAU);
                assert!((z - expected).abs() <= 1e-11 * expected.abs());
            }
        }
        let cap = SweepConfig {
            recycle: 1,
            ..config
        };
        let limited = pencil.sweep_hz(&hz, &drive, cap)?;
        assert_eq!(limited.lu_factorizations, hz.len());
        assert_eq!(limited.total_krylov_iters, 2);
        assert_eq!(limited.recycled_subspace_hits, 0);

        // Repeating the new anchor builds one column, then reuses it. The
        // failed projection at 3 Hz is not a hit and starts a fresh streak.
        let mixed = pencil.sweep_hz(&[1., 2., 2., 2., 3., 4., 5.], &drive, cap)?;
        assert_eq!(mixed.lu_factorizations, 5);
        assert_eq!(mixed.recycled_subspace_hits, 1);
        assert_eq!(mixed.points[3].recycled_subspace_hits, 1);
        assert_eq!(mixed.points[4].recycled_subspace_hits, 0);
        assert_eq!(mixed.points[5].krylov_iters, 1);
        assert_eq!(mixed.points[6].krylov_iters, 0);
        Ok(())
    }

    fn deterministic_sweep_hz(
        pencil: &AcPencil,
        hz: &[f64],
        b: &[Z],
        config: SweepConfig,
    ) -> Result<SweepReport> {
        let run = |workers| pencil.sweep_hz(hz, b, SweepConfig { workers, ..config });
        let one = run(1)?;
        for workers in [4, 8] {
            let parallel = run(workers)?;
            assert_eq!(one.sha256, parallel.sha256);
            assert_eq!(one, parallel);
        }
        Ok(one)
    }

    #[test]
    fn shifted_live_residual_rejects_a_converged_projection_and_refreshes() -> Result<()> {
        // A(f) = (1 + jf) I needs just one Arnoldi column and has zero
        // projected tail. At 2^28 Hz the real part of jf / (1 + jf) rounds
        // to one. Shifting back to 1 Hz amplifies that lost bit.
        let n = 1024;
        let pattern = CscPattern {
            n,
            col_ptr: (0..=n).collect(),
            row_idx: (0..n).collect(),
        };
        let pencil = AcPencil::from_csc(pattern, vec![1.; n], vec![1. / TAU; n])?;
        let b = vec![Z::new(1., 0.); n];
        let high = 2_f64.powi(28);
        let band = [high, high / 2., high / 4., 1., 2., 3.];
        let config = SweepConfig {
            band_size: band.len(),
            ..Default::default()
        };
        // Expose the same finite trial with a looser certificate. No column
        // limit intervenes and the live residual exceeds the usual tolerance.
        let loose = pencil.sweep_hz(
            &band,
            &b,
            SweepConfig {
                tol: 1e-8,
                ..config
            },
        )?;
        assert_eq!(loose.lu_factorizations, 1);
        assert_eq!(loose.total_krylov_iters, 1);
        assert_eq!(loose.recycled_subspace_hits, 4);
        assert!(loose.points[3].forward.as_ref().unwrap().relative_residual > config.tol);

        let mut lu = ComplexGpLu::analyze(&pencil.pattern)?;
        lu.factor(&vec![Z::new(1., 1.); n])?;
        let mut direct = b.clone();
        lu.solve(&mut direct, &mut vec![Z::default(); n]);
        let one = deterministic_sweep_hz(&pencil, &band.repeat(8), &b, config)?;
        assert_eq!(one.recycled_subspace_hits, 16);
        // Both the original anchor and the refresh at 1 Hz are followed
        // by one basis build and one hit.
        for (i, p) in one.points.iter().enumerate() {
            assert_eq!(p.lu_factorizations, usize::from(i % 3 == 0));
            assert_eq!(p.krylov_iters, usize::from(i % 3 == 1));
            assert_eq!(p.recycled_subspace_hits, usize::from(i % 3 == 2));
        }
        let refreshed = one.points[3].forward.as_ref().unwrap();
        assert_eq!(refreshed.x, direct);
        assert_eq!(refreshed.relative_residual, 0.);
        assert_eq!(refreshed.backward_error, 0.);
        Ok(())
    }

    #[test]
    fn shifted_high_q_ladder_bounds_failed_arnoldi_work_per_band() -> Result<()> {
        // Ground one end and drive the open end. With 3k + 1 sections the
        // ladder has a mode at 1 MHz, where each shunt has Q = 10,000.
        let mut builder = CircuitBuilder::new();
        let mut end = GROUND;
        for i in 0..2047 {
            let node = builder.node(&format!("v{i}"));
            builder.inductor(end, node, 1. / (TAU * 1e6));
            builder.capacitor(node, GROUND, 1. / (TAU * 1e6));
            builder.resistor(node, GROUND, 1e4);
            end = node;
        }
        let circuit = builder.build()?;
        let (g, c) = circuit.ac_jacobians(0., &circuit.initial())?;
        let pencil = AcPencil::new(&g, &c)?;
        let mut b = vec![Z::default(); g.dim()];
        b[end.0] = Z::new(1., 0.);
        let hz: Vec<_> = (0..=200).map(|i| 5e5 + 5e3 * f64::from(i)).collect();
        let config = SweepConfig::default();
        let report = deterministic_sweep_hz(&pencil, &hz, &b, config)?;
        let gain = |i: usize| report.points[i].forward.as_ref().unwrap().x[end.0].abs();
        assert!(gain(100) > 4. * gain(99).max(gain(101)));
        assert_eq!(report.lu_factorizations, hz.len());
        assert_eq!(report.recycled_subspace_hits, 0);
        assert!(report.max_backward_error <= 1e-11);
        // Eight full bands and a final one-point band. Only the two shifts
        // after each full band's anchor may spend the 18-column budget.
        assert_eq!(report.total_krylov_iters, 8 * 2 * config.recycle);
        let mut direct = ComplexGpLu::analyze(&pencil.pattern)?;
        let mut scratch = vec![Z::default(); g.dim()];
        for (i, (&f, point)) in hz.iter().zip(&report.points).enumerate() {
            let attempts = matches!(i % config.band_size, 1 | 2);
            assert_eq!(
                point.krylov_iters,
                if attempts { config.recycle } else { 0 }
            );
            let values: Vec<_> = pencil
                .g
                .iter()
                .zip(&pencil.c)
                .map(|(&g, &c)| Z::new(g, (c * f) * TAU))
                .collect();
            direct.factor(&values)?;
            let mut reference = b.clone();
            direct.solve(&mut reference, &mut scratch);
            let x = &point.forward.as_ref().unwrap().x;
            let bits = |z: &Z| (z.re.to_bits(), z.im.to_bits());
            assert!(x.iter().map(bits).eq(reference.iter().map(bits)), "{f} Hz");
        }
        eprintln!(
            "{} unknowns, 201 points, LU {}, hits {}, Arnoldi {}, max backward error {:e}",
            g.dim(),
            report.lu_factorizations,
            report.recycled_subspace_hits,
            report.total_krylov_iters,
            report.max_backward_error
        );
        Ok(())
    }

    #[test]
    fn readout_floor_tracks_the_permitted_row_defect() -> Result<()> {
        // x0 + x1 = b0, 4 x1 = 4. The readout x0 = b0 - 1 contributes
        // (b0 - 1)/(2 b0) of the row scale. Perturb b0 just inside the
        // residual budget so that reusing the seed tests the floor itself.
        let mut g = Matrix::new(2);
        g.add(0, 0, 1.);
        g.add(0, 1, 1.);
        g.add(1, 1, 4.);
        let pencil = AcPencil::new(&g, &Matrix::new(2))?;
        for tol in [1e-14, 1e-12] {
            for fraction in [1.01, 0.9] {
                let share = fraction * tol / 1e-11;
                let b0 = 1. / (1. - 2. * share);
                let mut rhs = [[Z::new(2., b0), Z::new(4., 4.)]; 2];
                rhs[1][0].im += 0.95 * tol * (2. * b0);
                let grid = [0, 1].map(|i| Frequency {
                    omega: 1. + i as f64,
                    forward: Some(&rhs[i]),
                    transpose: None,
                });
                let config = SweepConfig {
                    tol,
                    readouts: Some(&[0]),
                    ..Default::default()
                };
                let report = pencil.sweep(&grid, config)?;
                let point = &report.points[1];
                let got = point.forward.as_ref().unwrap().x[0].im;
                let exact = rhs[1][0].im - 1.;
                assert!((got - exact).abs() <= 1e-11 * exact);
                assert_eq!(point.lu_factorizations, usize::from(fraction < 1.));
                if fraction > 1. {
                    assert_eq!(point.krylov_iters, 0);
                }
            }
        }
        Ok(())
    }

    fn omega(i: usize) -> f64 {
        1e4 * 10_f64.powf(3. * i as f64 / 199.)
    }

    // Common input and summing output, five stagger-tuned banks, each
    // with twenty capacitively and resistively coupled active LC stages.
    // The branch current of every winding is a separate MNA unknown.
    fn amplifier() -> Result<(Matrix, Matrix, Vector, Vector)> {
        let mut builder = CircuitBuilder::new();
        let input = builder.node("in");
        let output = builder.node("out");
        builder.resistor(input, GROUND, 1.);
        builder.resistor(output, GROUND, 1.);
        builder.resistor(output, input, 5e3);
        builder.current(GROUND, input, Source::Dc(0.18));
        builder.diode(input, GROUND, 1e-6, 0.026);
        for peak in PEAKS {
            let mut last = None;
            for k in 0..20 {
                let v = builder.node(&format!("tank_{peak}_{k}"));
                let w = omega(peak) * (1. + 0.0003 * (k as f64 - 9.5));
                builder.inductor(v, GROUND, 1. / w);
                builder.capacitor(v, GROUND, 1. / w);
                builder.resistor(v, GROUND, 120.);
                builder.vccs(GROUND, v, input, GROUND, 0.12);
                builder.vccs(GROUND, output, v, GROUND, 0.06);
                if let Some(prev) = last {
                    builder.resistor(prev, v, 400.);
                    builder.capacitor(prev, v, 0.002 / w);
                    builder.vccs(GROUND, v, prev, GROUND, 0.004);
                }
                last = Some(v);
            }
        }
        let mut circuit = builder.build()?;
        let bias = circuit.operating_point(None, None, &Backend::Auto)?;
        let (g, c) = circuit.ac_jacobians(0., &bias)?;
        assert!(g.dim() >= 200);
        let mut b = vec![Z::default(); g.dim()];
        let mut probe = b.clone();
        b[input.0] = Z::new(1., -0.3);
        probe[output.0] = Z::new(0.6, 0.8);
        Ok((g, c, b, probe))
    }

    fn grid<'a>(b: &'a [Z], probe: &'a [Z]) -> Vec<Frequency<'a>> {
        (0..200)
            .map(|i| Frequency {
                omega: omega(i),
                forward: Some(b),
                transpose: Some(probe),
            })
            .collect()
    }

    // Independently accumulate the two real Jacobians in row order.
    fn check_residual(g: &Matrix, c: &Matrix, w: f64, transpose: bool, b: &[Z], x: &[Z]) -> f64 {
        let mut y = vec![Z::default(); b.len()];
        for (m, factor) in [(g, Z::new(1., 0.)), (c, Z::new(0., w))] {
            for i in 0..m.dim() {
                for &(j, a) in m.row(i) {
                    let (row, col) = if transpose { (j, i) } else { (i, j) };
                    y[row] += factor * a * x[col];
                }
            }
        }
        relative_error(&y, b)
    }

    fn relative_error(x: &[Z], reference: &[Z]) -> f64 {
        assert_eq!(x.len(), reference.len());
        let d = x
            .iter()
            .zip(reference)
            .fold(0_f64, |s, (&x, &y)| s.hypot((x - y).abs()));
        d / reference.iter().fold(0_f64, |s, y| s.hypot(y.abs()))
    }

    #[test]
    fn resonant_amplifier_forward_and_transpose_against_200_fresh_lu() -> Result<()> {
        let (g, c, b, probe) = amplifier()?;
        let pencil = AcPencil::new(&g, &c)?;
        let frequencies = grid(&b, &probe);
        let config = SweepConfig::default();
        let result = pencil.sweep(&frequencies, config)?;
        let unrecycled = SweepConfig {
            recycle: 0,
            ..config
        };
        let plain = pencil.sweep(&frequencies, unrecycled)?;
        let mut peaks = Vec::new();
        let mut worst_error = 0_f64;
        let mut worst_residual = 0_f64;
        let mut scratch = vec![Z::default(); g.dim()];
        let pattern = &pencil.pattern;
        let symbolic = ComplexGpLu::analyze(pattern)?;
        assert_eq!(result.points.len(), 200);
        for (i, p) in result.points.iter().enumerate() {
            assert_eq!(p.omega.to_bits(), omega(i).to_bits());
            let mut values = Vec::new();
            for (j, col) in pattern.col_ptr.windows(2).enumerate() {
                for &r in &pattern.row_idx[col[0]..col[1]] {
                    values.push(Z::new(g.get(r, j), c.get(r, j) * omega(i)));
                }
            }
            let mut direct = symbolic.clone();
            direct.factor(&values)?;
            let forward = p.forward.as_ref().unwrap();
            let adjoint = p.transpose.as_ref().unwrap();
            let response =
                |a: &[Z], x: &[Z]| a.iter().zip(x).fold(Z::default(), |s, (&a, &x)| s + a * x);
            let gain = response(&probe, &forward.x);
            let transposed_gain = response(&b, &adjoint.x);
            assert!((gain - transposed_gain).abs() <= 1e-11 * (1. + gain.abs()));
            peaks.push(gain.abs());
            for (transpose, rhs, solution) in [(false, &b, forward), (true, &probe, adjoint)] {
                let mut reference = rhs.clone();
                if transpose {
                    direct.solve_transpose(&mut reference, &mut scratch);
                } else {
                    direct.solve(&mut reference, &mut scratch);
                }
                let err = relative_error(&solution.x, &reference);
                let residual = check_residual(&g, &c, p.omega, transpose, rhs, &solution.x);
                assert!(
                    err <= 1e-11,
                    "point {i} transpose={transpose} error {err:e}"
                );
                assert!(
                    residual <= 1e-12,
                    "point {i} transpose={transpose} residual {residual:e}"
                );
                assert!(solution.relative_residual <= 1e-12);
                worst_error = worst_error.max(err);
                worst_residual = worst_residual.max(residual);
            }
        }
        eprintln!("{} unknowns, 200 paired points, LU {} (plain {}), Arnoldi {} (plain {}), hits {}, max error {worst_error:e}, independent residual {worst_residual:e}, certified residual {:e}, SHA-256 {}",
            g.dim(), result.lu_factorizations, plain.lu_factorizations, result.total_krylov_iters,
            plain.total_krylov_iters, result.recycled_subspace_hits, result.max_relative_residual, result.sha256);
        for i in PEAKS {
            assert!(
                peaks[i] > 4. * peaks[i - 1].max(peaks[i + 1]),
                "peak {i}: {:?}",
                &peaks[i - 1..=i + 1]
            );
        }
        assert_eq!(result.total_frequencies, 200);
        assert!((1..=20).contains(&result.lu_factorizations));
        assert!(result.lu_factorizations <= plain.lu_factorizations);
        assert!(result.max_relative_residual <= 1e-12);
        assert!(result.recycled_subspace_hits > 0);
        assert_eq!(plain.recycled_subspace_hits, 0);
        assert!(result.total_krylov_iters > 0);
        assert!(result.total_krylov_iters < plain.total_krylov_iters);

        // Isolate deflation from adaptive placement. Restart both methods
        // at the union of their anchors, excluding all failed trials.
        let boundaries: Vec<_> = (0..frequencies.len())
            .filter(|&i| result.points[i].lu_factorizations + plain.points[i].lu_factorizations > 0)
            .chain([frequencies.len()])
            .collect();
        let (mut recycled_steps, mut plain_steps) = (0, 0);
        for pair in boundaries.windows(2) {
            let band = &frequencies[pair[0]..pair[1]];
            let recycled = pencil.band(band, config)?;
            let baseline = pencil.band(band, unrecycled)?;
            for (i, (p, q)) in recycled.iter().zip(&baseline).enumerate() {
                assert_eq!(p.lu_factorizations, usize::from(i == 0));
                assert_eq!(q.lu_factorizations, p.lu_factorizations);
                recycled_steps += p.krylov_iters;
                plain_steps += q.krylov_iters;
            }
        }
        eprintln!(
            "{} common anchors, Arnoldi {recycled_steps} (plain {plain_steps})",
            boundaries.len() - 1
        );
        assert!(recycled_steps < plain_steps);
        Ok(())
    }

    #[test]
    fn one_and_four_workers_are_bit_exact() -> Result<()> {
        let (g, c, b, probe) = amplifier()?;
        let frequencies = grid(&b, &probe);
        let pencil = AcPencil::new(&g, &c)?;
        let run = |workers| {
            pencil.sweep(
                &frequencies,
                SweepConfig {
                    workers,
                    ..Default::default()
                },
            )
        };
        let one = run(1)?;
        let four = run(4)?;
        assert_eq!(one, run(8)?);
        assert_eq!(one.sha256.len(), 64);
        assert_eq!(one.total_frequencies, four.total_frequencies);
        assert_eq!(one.sha256, four.sha256);
        assert_eq!(one.lu_factorizations, four.lu_factorizations);
        assert_eq!(one.total_krylov_iters, four.total_krylov_iters);
        assert_eq!(one.recycled_subspace_hits, four.recycled_subspace_hits);
        assert_eq!(
            one.max_relative_residual.to_bits(),
            four.max_relative_residual.to_bits()
        );
        assert_eq!(one.points.len(), four.points.len());
        for (p, q) in one.points.iter().zip(&four.points) {
            assert_eq!(p.omega.to_bits(), q.omega.to_bits());
            assert_eq!(p.lu_factorizations, q.lu_factorizations);
            assert_eq!(p.krylov_iters, q.krylov_iters);
            assert_eq!(p.recycled_subspace_hits, q.recycled_subspace_hits);
            for (s, t) in [(&p.forward, &q.forward), (&p.transpose, &q.transpose)] {
                let (s, t) = (s.as_ref().unwrap(), t.as_ref().unwrap());
                assert_eq!(s.relative_residual.to_bits(), t.relative_residual.to_bits());
                let bits = |z: &Z| (z.re.to_bits(), z.im.to_bits());
                assert!(s.x.iter().map(bits).eq(t.x.iter().map(bits)));
            }
        }
        Ok(())
    }

    // A high-impedance input drives a common-source stage on local rails.
    // The gate sees a 100 MΩ bias path, input feedthrough and Miller coupling.
    fn via_amplifier() -> Result<(Matrix, Matrix, Vector, Vector)> {
        let mut builder = CircuitBuilder::new();
        let pad = builder.node("vdd_pad");
        let vdd = builder.node("vdd");
        let vss = builder.node("vss");
        let input = builder.node("in");
        let gate = builder.node("gate");
        let out = builder.node("out");
        let supply = builder.voltage(pad, GROUND, Source::Dc(0.));
        let drive = builder.voltage(input, vss, Source::Dc(0.));
        builder.resistor(pad, vdd, 1e-3);
        builder.resistor(vss, GROUND, 1e-3);
        builder.capacitor(vdd, vss, 100e-12);
        builder.resistor(input, gate, 100e6);
        builder.capacitor(input, gate, 1e-18);
        builder.capacitor(gate, out, 1e-18);
        builder.capacitor(gate, vss, 10e-15);
        builder.vccs(out, vss, gate, vss, 4e-3);
        builder.resistor(out, vdd, 1500.);
        builder.resistor(out, vss, 50e3);
        builder.capacitor(out, vss, 100e-15);

        let circuit = builder.build()?;
        let (g, c) = circuit.ac_jacobians(0., &circuit.initial())?;
        for branch in [supply, drive] {
            assert_eq!(g.get(branch.0, branch.0), 0.);
            assert_eq!(c.get(branch.0, branch.0), 0.);
        }
        assert_eq!(g.get(pad.0, vdd.0), -1e3);
        assert!(g.get(vss.0, vss.0) >= 1e3);
        assert_eq!(c.get(gate.0, out.0), -1e-18);
        let mut b = vec![Z::default(); g.dim()];
        let mut probe = b.clone();
        b[drive.0] = Z::new(1., -0.25);
        b[supply.0] = Z::new(0.01, 0.005);
        probe[out.0] = Z::new(0.6, 0.8);
        probe[vss.0] = probe[out.0] * -1.;
        Ok((g, c, b, probe))
    }

    // Independent of the Krylov products and anchor. The infinity norm of
    // the transpose uses the column sums of the live complex matrix.
    fn scaled_backward_error(
        pattern: &CscPattern,
        values: &[Z],
        transpose: bool,
        rhs: &[Z],
        x: &[Z],
    ) -> f64 {
        let mut residual = rhs.to_vec();
        let mut sums = vec![0.; pattern.n];
        for (j, col) in pattern.col_ptr.windows(2).enumerate() {
            for k in col[0]..col[1] {
                let i = pattern.row_idx[k];
                let (row, column) = if transpose { (j, i) } else { (i, j) };
                residual[row] -= values[k] * x[column];
                sums[row] += values[k].abs();
            }
        }
        let inf = |v: &[Z]| {
            assert!(v.iter().all(|z| z.is_finite()));
            v.iter().map(|z| z.abs()).fold(0., f64::max)
        };
        let scale = sums.into_iter().fold(0., f64::max) * inf(x) + inf(rhs);
        assert!(scale.is_finite() && scale > 0.);
        inf(&residual) / scale
    }

    #[test]
    fn extreme_scale_mna_certification_and_adjoint_duality() -> Result<()> {
        let (g, c, b, probe) = via_amplifier()?;
        let pencil = AcPencil::new(&g, &c)?;
        // Ten intervals per decade from 10 Hz through 100 GHz, inclusive.
        let frequencies: Vec<_> = (0..=100)
            .map(|i| Frequency {
                omega: std::f64::consts::TAU * 10_f64.powf(1. + f64::from(i) / 10.),
                forward: Some(&b),
                transpose: Some(&probe),
            })
            .collect();
        let config = SweepConfig::default();
        let one = pencil.sweep(&frequencies, config)?;
        let four = pencil.sweep(
            &frequencies,
            SweepConfig {
                workers: 4,
                ..config
            },
        )?;
        // The digest covers both IEEE words of every phasor, including signed zeros.
        assert_eq!(one.sha256, four.sha256);
        assert_eq!(one, four);
        assert_eq!(one.points.len(), frequencies.len());
        assert!(one
            .points
            .iter()
            .any(|p| p.lu_factorizations == 0 && p.recycled_subspace_hits == 2));
        let response =
            |u: &[Z], v: &[Z]| u.iter().zip(v).fold(Z::default(), |s, (&a, &b)| s + a * b);
        let defect = |u: Z, v: Z| (u - v).abs() / 1_f64.max(u.abs()).max(v.abs());
        let pattern = &pencil.pattern;
        let mut direct = ComplexGpLu::analyze(pattern)?;
        let mut scratch = vec![Z::default(); g.dim()];
        let mut values = Vec::with_capacity(pattern.row_idx.len());
        let mut worst_duality = 0_f64;
        let mut worst_eta = 0_f64;
        let mut worst_error = 0_f64;
        for (point, f) in one.points.iter().zip(&frequencies) {
            assert_eq!(point.omega.to_bits(), f.omega.to_bits());
            let hz = f.omega / std::f64::consts::TAU;
            // Restamp the original Jacobians and pivot afresh at every shift.
            values.clear();
            for (j, col) in pattern.col_ptr.windows(2).enumerate() {
                for &i in &pattern.row_idx[col[0]..col[1]] {
                    values.push(Z::new(g.get(i, j), c.get(i, j) * f.omega));
                }
            }
            direct.factor(&values)?;
            let forward = point.forward.as_ref().unwrap();
            let adjoint = point.transpose.as_ref().unwrap();
            let gain = response(&probe, &forward.x);
            let dual = response(&b, &adjoint.x);
            let duality = defect(gain, dual);
            assert!(duality <= 1e-11, "{hz:e} Hz duality {duality:e}");
            worst_duality = worst_duality.max(duality);
            for (transpose, rhs, readout, solution) in
                [(false, &b, &probe, forward), (true, &probe, &b, adjoint)]
            {
                let mut reference = rhs.clone();
                if transpose {
                    direct.solve_transpose(&mut reference, &mut scratch);
                } else {
                    direct.solve(&mut reference, &mut scratch);
                }
                let err = relative_error(&solution.x, &reference);
                let gain_err = defect(
                    response(readout, &solution.x),
                    response(readout, &reference),
                );
                let eta = scaled_backward_error(pattern, &values, transpose, rhs, &solution.x);
                assert!(
                    err <= 1e-11 && gain_err <= 1e-11,
                    "{hz:e} Hz transpose={transpose} LU error {err:e}, gain error {gain_err:e}"
                );
                assert!(
                    eta <= config.tol,
                    "{hz:e} Hz transpose={transpose} backward error {eta:e}"
                );
                assert!(solution.relative_residual <= config.tol);
                worst_error = worst_error.max(err);
                worst_eta = worst_eta.max(eta);
            }
        }
        eprintln!("10 Hz to 100 GHz, {} pairs, LU {}, hits {}, max backward error {worst_eta:e}, duality {worst_duality:e}, LU error {worst_error:e}",
            one.total_frequencies, one.lu_factorizations, one.recycled_subspace_hits);
        Ok(())
    }

    #[test]
    fn milliohm_link_preserves_the_tiny_shunt_current_through_refinement() -> Result<()> {
        // A 1 V source, a 1 mΩ link and a 1 TΩ return. Use the actual
        // stamped diagonal for the analytic voltage and source current.
        let mut g = Matrix::new(3);
        let diagonal = 1e3 + 1e-12;
        g.add(0, 0, 1e3);
        g.add(0, 1, -1e3);
        g.add(1, 0, -1e3);
        g.add(1, 1, diagonal);
        g.add(0, 2, 1.);
        g.add(2, 0, 1.);
        let pencil = AcPencil::new(&g, &Matrix::new(3))?;
        let drive = [Z::default(), Z::default(), Z::new(1., 0.)];
        let f = Frequency {
            omega: TAU * 1e6,
            forward: Some(&drive),
            transpose: Some(&drive),
        };
        let config = SweepConfig {
            tol: 1e-14,
            ..Default::default()
        };
        let voltage = 1e3 / diagonal;
        let current = -(diagonal - 1e3) * voltage;
        // Even the nearest FP64 voltage cannot meet the RHS norm test.
        let defect = diagonal.mul_add(voltage, -1e3).abs();
        assert!(defect > config.tol);
        let report = pencil.sweep(&[f], config)?;
        assert_eq!(report.lu_factorizations, 1);
        let point = &report.points[0];
        for solution in [&point.forward, &point.transpose] {
            let s = solution.as_ref().unwrap();
            assert_eq!(s.x[0], drive[2]);
            assert_eq!(s.x[1], Z::new(voltage, 0.));
            assert!((s.x[2] - Z::new(current, 0.)).abs() <= config.tol * current.abs());
            assert!(s.relative_residual >= defect);
            assert!(s.backward_error >= defect / (1e3 + diagonal));
            assert!(s.backward_error <= config.tol);
        }
        // A two-word solution cannot excuse an unrepresentable row bound.
        let strict = SweepConfig {
            tol: 1e-18,
            ..config
        };
        assert!(pencil.sweep(&[f], strict).is_err());
        Ok(())
    }

    #[test]
    fn asymmetric_refinement_certifies_distinct_forward_and_transpose_drives() -> Result<()> {
        // At ω = 1, A = [[k, 2jk, 1], [1, 0, 0], [-jk/2, d, 0]].
        // The product (2jk)(-jk/2) leaves a tiny current set by d - k.
        let k = 1e3;
        let d = k + 1e-12;
        let mut g = Matrix::new(3);
        let mut c = Matrix::new(3);
        g.add(0, 0, k);
        c.add(0, 1, 2. * k);
        g.add(0, 2, 1.);
        g.add(1, 0, 1.);
        c.add(2, 0, -0.5 * k);
        g.add(2, 1, d);
        let pencil = AcPencil::new(&g, &c)?;
        let one = Z::new(1., 0.);
        let j = Z::new(0., 1.);
        let b = [Z::default(), one, Z::default()];
        let probe = [Z::default(), Z::default(), j];
        let f = Frequency {
            omega: 1.,
            forward: Some(&b),
            transpose: Some(&probe),
        };
        let config = SweepConfig {
            tol: 1e-14,
            ..Default::default()
        };
        let report = pencil.sweep(&[f], config)?;
        assert_eq!(report.lu_factorizations, 1);
        let point = &report.points[0];
        let v = k / d;
        let current = -(d - k) * v;
        let forward = point.forward.as_ref().unwrap();
        let adjoint = point.transpose.as_ref().unwrap();
        assert_eq!(forward.x[..2], [one, j * (0.5 * v)]);
        assert_eq!(adjoint.x[0], j);
        assert_eq!(adjoint.x[2], one * (2. * v));
        // Independently evaluate b - Ax and c - Aᵀλ on the rounded phasors.
        // Both norms exceed tol, so acceptance requires low-word refinement.
        for (s, i, scale) in [
            (forward, forward.x[2], 0.5),
            (adjoint, adjoint.x[1] * j.conj(), 2.),
        ] {
            assert!((i - one * current).abs() <= config.tol * current.abs());
            let defect = k.mul_add(v, -k) - i.re;
            let residual = defect.hypot(scale * d.mul_add(v, -k));
            assert!(residual > config.tol);
            assert!((s.relative_residual / residual - 1.).abs() <= 1e-14);
            assert!(s.backward_error > 0. && s.backward_error <= config.tol);
        }
        Ok(())
    }

    #[test]
    fn cancelling_responses_refresh_both_seeds_despite_small_residuals() -> Result<()> {
        // For A = I the exact solutions are the RHS vectors. Each perturbation
        // is below the relative tolerance, but the readouts cancel to near zero.
        let mut g = Matrix::new(2);
        g.add(0, 0, 1.);
        g.add(1, 1, 1.);
        let pencil = AcPencil::new(&g, &Matrix::new(2))?;
        let mut b = [[Z::new(1., 0.), Z::new(-1., 0.)]; 2];
        let mut c = [[Z::new(1e3, 0.); 2]; 2];
        b[1][0].re += 5e-13;
        c[1][1].re += 2e-10;
        let frequencies = [0, 1].map(|i| Frequency {
            omega: 1. + i as f64,
            forward: Some(&b[i]),
            transpose: Some(&c[i]),
        });
        let report = pencil.sweep(&frequencies, SweepConfig::default())?;
        let retry = &report.points[1];
        assert_eq!(retry.krylov_iters, 0);
        assert_eq!(retry.lu_factorizations, 1);
        assert_eq!(retry.forward.as_ref().unwrap().x, b[1]);
        assert_eq!(retry.transpose.as_ref().unwrap().x, c[1]);

        // Prime a forward space, then invalidate just the adjoint seed.
        // The duality retry must discard the certified forward hit too.
        let twice = b[0].map(|z| z * 2.);
        let mut paired = [frequencies[0], frequencies[0], frequencies[1]];
        paired[0].forward = Some(&twice);
        paired[2].forward = Some(&twice);
        let refreshed = pencil.sweep(&paired, SweepConfig::default())?;
        assert_eq!(refreshed.points[2].lu_factorizations, 1);
        assert_eq!(refreshed.recycled_subspace_hits, 0);
        paired[2].transpose = Some(&c[0]);
        let accepted = pencil.sweep(&paired, SweepConfig::default())?;
        assert_eq!(accepted.points[2].lu_factorizations, 0);
        assert_eq!(accepted.recycled_subspace_hits, 1);
        Ok(())
    }

    fn tank(loss: f64) -> Result<AcPencil> {
        let mut g = Matrix::new(2);
        let mut c = Matrix::new(2);
        g.add(0, 0, loss);
        g.add(0, 1, 1.);
        g.add(1, 0, 1.);
        c.add(0, 0, 1.);
        c.add(1, 1, -1.);
        AcPencil::new(&g, &c)
    }

    #[test]
    fn harmonic_projection_recovers_a_slow_mode_in_a_complex_basis() -> Result<()> {
        // The first preconditioned eigenvalue is near 0.1, the second near
        // one. Mix their images by a unitary rotation with complex entries.
        let pattern = CscPattern {
            n: 2,
            col_ptr: vec![0, 1, 2],
            row_idx: vec![0, 1],
        };
        let anchor = [Z::new(1., 100.), Z::new(1., 0.1)];
        let live = [Z::new(1., 10.), Z::new(1., 0.01)];
        let mut lu = ComplexGpLu::analyze(&pattern)?;
        lu.factor(&anchor)?;
        let system = System {
            pattern: &pattern,
            values: &live,
            transpose: false,
            lu: &lu,
            scratch: &mut [Z::default(); 2],
        };
        let a = std::f64::consts::FRAC_1_SQRT_2;
        let (r, i) = (Z::new(a, 0.), Z::new(0., a));
        let space = [vec![r, i], vec![i, r]]
            .into_iter()
            .map(|q| Column {
                u: vec![q[0] / live[0], q[1] / live[1]],
                q,
            })
            .collect();
        let retained = system.harmonic(space, &anchor, 1);
        assert_eq!(retained.len(), 1);
        assert!(retained[0][1].abs() < 1e-12 * retained[0][0].abs());
        Ok(())
    }

    #[test]
    fn iteration_limit_and_refresh_reseed_both_directions_at_resonance() -> Result<()> {
        let pencil = tank(0.005)?;
        let drive = [Z::new(1., 0.), Z::default()];
        let probe = [Z::default(), Z::new(0., 1.)];
        let frequencies = [0.5, 1., 1. + 1e-10].map(|omega| Frequency {
            omega,
            forward: Some(&drive),
            transpose: Some(&probe),
        });
        for (max_iters, refresh_iters, expected) in [(1, 8, 1), (8, 1, 2)] {
            let report = pencil.sweep(
                &frequencies,
                SweepConfig {
                    max_iters,
                    refresh_iters,
                    ..Default::default()
                },
            )?;
            assert_eq!(report.lu_factorizations, 2);
            let pole = &report.points[1];
            assert_eq!(pole.lu_factorizations, 1);
            assert_eq!(pole.krylov_iters, expected);
            assert!((pole.forward.as_ref().unwrap().x[0] - Z::new(200., 0.)).abs() < 1e-10);
            assert!((pole.transpose.as_ref().unwrap().x[0] - Z::new(200., 0.)).abs() < 1e-10);
            assert_eq!(report.points[2].lu_factorizations, 0);
            assert_eq!(report.points[2].krylov_iters, 2);
            assert_eq!(report.total_krylov_iters, expected + 2);
            assert!(report.max_relative_residual <= 1e-12);
        }
        // Hold the forward solution at [1, 0]. Only the transpose can
        // exhaust the budget, and its retry must still use one shared LU.
        let drives = frequencies.map(|f| [Z::new(0.005, f.omega), Z::new(1., 0.)]);
        let paired: Vec<_> = frequencies
            .iter()
            .zip(&drives)
            .map(|(f, b)| Frequency {
                forward: Some(b),
                ..*f
            })
            .collect();
        let report = pencil.sweep(
            &paired,
            SweepConfig {
                max_iters: 1,
                ..Default::default()
            },
        )?;
        assert_eq!(report.lu_factorizations, 2);
        assert_eq!(report.points[1].lu_factorizations, 1);
        assert_eq!(report.points[1].krylov_iters, 1);
        assert_eq!(report.points[2].krylov_iters, 1);
        // Remove the shunt loss. Both a singular first point and a failed
        // iterative solve at the exact pole must reject the entire sweep.
        let lossless = tank(0.)?;
        assert!(lossless
            .sweep(&frequencies[1..], Default::default())
            .is_err());
        assert!(lossless.sweep(&frequencies, Default::default()).is_err());
        Ok(())
    }

    #[test]
    fn invalid_pencils_excitations_and_uncertified_direct_solutions_fail_closed() -> Result<()> {
        let mut g = Matrix::new(1);
        g.add(0, 0, 3.);
        let c = Matrix::new(1);
        let pencil = AcPencil::new(&g, &c)?;
        assert!(AcPencil::new(&g, &Matrix::new(2)).is_err());
        assert!(AcPencil::new(&c, &c).is_err());
        let pattern = CscPattern {
            n: 1,
            col_ptr: vec![0, 1],
            row_idx: vec![0],
        };
        assert!(AcPencil::from_csc(pattern.clone(), vec![1.], vec![]).is_err());
        assert!(AcPencil::from_csc(pattern.clone(), vec![1.], vec![f64::NAN]).is_err());
        assert!(AcPencil::from_csc(
            CscPattern {
                row_idx: vec![1],
                ..pattern
            },
            vec![1.],
            vec![1.]
        )
        .is_err());
        let point = Frequency {
            omega: 1.,
            forward: Some(&[Z::new(1., 0.)]),
            transpose: None,
        };
        let config = SweepConfig::default();
        assert!(pencil.sweep(&[], config).is_err());
        for omega in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(pencil
                .sweep(&[point, Frequency { omega, ..point }], config)
                .is_err());
        }
        for tol in [0., -1., f64::NAN, f64::INFINITY, 1e-25] {
            // Even refinement cannot represent 1/3 to the last tolerance.
            assert!(pencil
                .sweep(&[point], SweepConfig { tol, ..config })
                .is_err());
        }
        for forward in [
            None,
            Some([].as_slice()),
            Some([Z::new(0., f64::NAN)].as_slice()),
        ] {
            assert!(pencil
                .sweep(&[Frequency { forward, ..point }], config)
                .is_err());
        }
        assert!(pencil
            .sweep(
                &[Frequency {
                    transpose: Some(&[]),
                    ..point
                }],
                config
            )
            .is_err());
        for bad in [
            SweepConfig {
                band_size: 0,
                ..config
            },
            SweepConfig {
                workers: 0,
                ..config
            },
            SweepConfig {
                max_iters: 0,
                ..config
            },
            SweepConfig {
                recycle: BASIS,
                ..config
            },
        ] {
            assert!(pencil.sweep(&[point], bad).is_err());
        }
        Ok(())
    }

    #[test]
    fn varying_rhs_and_single_direction_sweeps_keep_caller_order() -> Result<()> {
        let mut g = Matrix::new(1);
        let mut c = Matrix::new(1);
        g.add(0, 0, 2.);
        c.add(0, 0, 0.25);
        let pencil = AcPencil::new(&g, &c)?;
        let drives = [1., 2., 0., -3., 1.].map(|x| [Z::new(x, -x)]);
        let mut inputs: Vec<_> = drives
            .iter()
            .enumerate()
            .map(|(i, b)| Frequency {
                omega: 10. - i as f64,
                forward: None,
                transpose: Some(b),
            })
            .collect();
        let config = SweepConfig {
            workers: 4,
            band_size: 3,
            ..Default::default()
        };
        let adjoint = pencil.sweep(&inputs, config)?;
        for (point, f) in adjoint.points.iter().zip(&inputs) {
            assert_eq!(point.omega.to_bits(), f.omega.to_bits());
            assert!(point.forward.is_none());
            let x = point.transpose.as_ref().unwrap().x[0];
            assert!((x - f.transpose.unwrap()[0] / Z::new(2., f.omega * 0.25)).abs() <= 1e-12);
        }
        for f in &mut inputs {
            f.forward = f.transpose.take();
        }
        let forward = pencil.sweep(&inputs, config)?;
        assert_ne!(forward.sha256, adjoint.sha256);
        for (p, q) in forward.points.iter().zip(&adjoint.points) {
            assert_eq!(p.forward, q.transpose);
            assert!(p.transpose.is_none());
        }
        Ok(())
    }
}
