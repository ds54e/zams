//! Parameter derivatives of a normalized Fourier coefficient of a driven HB orbit.
use super::{
    tangent::{resolution_hint, ChargeKnees, Tangent},
    *,
};
use crate::circuit::sens::{
    difference, diode_partials, point, Device, ParameterPair, ParameterStencil, SourceBias, Stamp,
};
use crate::{voltage, Node, SensitivityTable};

#[path = "mismatch.rs"]
mod mismatch;
use mismatch::Columns;
pub use mismatch::{HbMismatch, HbMismatchParameter, HbMismatchPoint};

// Each spectrum is a real waveform, including for the imaginary readout.
struct Dual {
    lambda: Spectrum,
    rate: Spectrum,
}

impl Dual {
    fn solve(
        tangent: &Tangent,
        orbit: &HarmonicBalance,
        harmonic: usize,
        selector: &[f64],
        unit: Z,
    ) -> Result<Self> {
        let mut readout = vec![vec![Z::default(); selector.len()]; tangent.bands()];
        // Use L = y + <lambda, R>. Thus J* lambda = -grad(y). Parseval
        // counts both signs of a positive harmonic, while y reads only +h.
        let weight = if harmonic == 0 { -1. } else { -0.5 };
        for (z, &v) in readout[harmonic].iter_mut().zip(selector) {
            *z = unit * (weight * v);
        }
        let lambda = tangent.solve_adjoint(readout)?;
        let rate = time_derivative(&lambda, TAU * orbit.frequency_hz);
        if rate.iter().flatten().any(|z| !z.is_finite()) {
            return Err(error("non-finite HB sensitivity adjoint"));
        }
        Ok(Self { lambda, rate })
    }

    fn linear_partial(&self, orbit: &HarmonicBalance, stamp: &Stamp) -> f64 {
        let mut sum = -difference(&self.lambda[0], stamp.rows).re * stamp.dc_rhs();
        for (h, band) in orbit.harmonics.iter().enumerate() {
            let v = difference(band, stamp.control);
            let flow = inner(difference(&self.lambda[h], stamp.rows), v) * stamp.g;
            let charge = inner(difference(&self.rate[h], stamp.rows), v) * stamp.c;
            sum += if h == 0 { 1. } else { 2. } * (flow - charge);
        }
        sum
    }
}

struct PhaseGrid {
    states: Vec<Vec<f64>>,
    offsets: Vec<usize>,
    duals: Vec<Vec<SampledDual>>,
}

impl PhaseGrid {
    fn new(
        orbit: &HarmonicBalance,
        duals: &[Vec<Dual>],
        n: usize,
        shift: f64,
        rows: &[usize],
    ) -> Self {
        let states = if shift == 0. {
            synthesize(&orbit.harmonics, n)
        } else {
            synthesize(&shifted_harmonics(&orbit.harmonics, shift), n)
        };
        // Only nonlinear terminal projections read time-domain adjoints.
        // Keep one contiguous trace per residual row and reuse the FFT bin
        // buffer and rotations across both quadratures and their rates.
        let mut offsets = vec![usize::MAX; states[0].len()];
        for (i, &row) in rows.iter().enumerate() {
            offsets[row] = i * n;
        }
        let rotations: Vec<_> = (0..duals[0][0].lambda.len())
            .map(|h| phase(h as f64 * shift))
            .collect();
        let mut bins = vec![Z::default(); n];
        let mut sample = |x: &Spectrum| {
            let mut traces = Vec::with_capacity(n * rows.len());
            for &row in rows {
                bins.fill(Z::default());
                bins[0] = x[0][row];
                for (h, band) in x.iter().enumerate().skip(1) {
                    let mut z = band[row];
                    if shift != 0. {
                        z = z * rotations[h];
                    }
                    bins[h] = z;
                    bins[n - h] = z.conj();
                }
                fft(&mut bins, true);
                traces.extend(bins.iter().map(|z| z.re));
            }
            traces
        };
        Self {
            states,
            offsets,
            duals: duals
                .iter()
                .map(|pair| {
                    pair.iter()
                        .map(|d| SampledDual {
                            lambda: sample(&d.lambda),
                            rate: sample(&d.rate),
                        })
                        .collect()
                })
                .collect(),
        }
    }

    fn terminal(&self, x: &[f64], i: usize, row: Node) -> f64 {
        if row == GROUND {
            0.
        } else {
            x[self.offsets[row.0] + i]
        }
    }

    // Periodic integration by parts gives -lambda_dot^T dq/dp.
    fn add_terminal(&self, sum: &mut [Projection], i: usize, row: Node, df: f64, dq: f64) {
        for (acc, pair) in sum.iter_mut().zip(&self.duals) {
            acc.add(
                quadratures(pair, |d| self.terminal(&d.lambda, i, row) * df),
                quadratures(pair, |d| -self.terminal(&d.rate, i, row) * dq),
            );
        }
    }

    fn mos1_projections(
        &self,
        partial: &crate::Mos1,
        rows: [Node; 4],
        axis: &str,
        gate: Option<(&crate::device::MeyerGate, [Node; 7])>,
    ) -> Vec<Projection> {
        let mut sum = vec![Projection::default(); self.duals.len()];
        let mut local = Vec::new();
        let mut stamp = crate::LocalStamp::default();
        for (i, x) in self.states.iter().enumerate() {
            crate::circuit::evaluate(
                partial,
                0.,
                x,
                crate::circuit::EvalMode::SAMPLE,
                &mut local,
                &mut stamp,
            );
            for (j, row) in rows.into_iter().enumerate() {
                self.add_terminal(&mut sum, i, row, stamp.f[j], stamp.q[j]);
            }
            // The Meyer oxide charge lives on separate rate equations.
            // Their adjoints carry the bias-dependent terminal partition.
            if let Some((gate, gate_rows)) = gate {
                gate.partial(axis, x, &mut stamp);
                for (j, row) in gate_rows.into_iter().enumerate() {
                    self.add_terminal(&mut sum, i, row, stamp.f[j], stamp.q[j]);
                }
            }
        }
        sum
    }

    fn diode_projections(
        &self,
        d: &crate::circuit::Diode,
        cap: crate::device::DiodeCapacitance,
        rows: Rows,
        columns: usize,
    ) -> Vec<Vec<Projection>> {
        let mut sum = vec![vec![Projection::default(); columns]; self.duals.len()];
        for (i, x) in self.states.iter().enumerate() {
            let v = row_difference(x, (d.p, d.n));
            let diff =
                |trace: &[f64]| self.terminal(trace, i, rows.0) - self.terminal(trace, i, rows.1);
            for (j, (_, _, part)) in diode_partials(d, v, cap).enumerate() {
                for (totals, pair) in sum.iter_mut().zip(&self.duals) {
                    totals[j].add(
                        quadratures(pair, |d| -diff(&d.lambda) * part.rhs),
                        quadratures(pair, |d| -diff(&d.rate) * part.q),
                    );
                }
            }
        }
        sum
    }
}

// Keep flow and charge, and both readout quadratures, independent so
// cancellation in their sum cannot conceal an aliased parameter partial.
#[derive(Default, Clone, Copy)]
struct Projection {
    sum: [Z; 2],
    magnitude: [Z; 2],
    roundoff: [Z; 2],
}

impl Projection {
    fn add(&mut self, flow: Z, charge: Z) {
        for (i, term) in [flow, charge].into_iter().enumerate() {
            self.sum[i] += term;
            self.magnitude[i] += Z::new(term.re.abs(), term.im.abs());
        }
    }

    fn checked_mean(
        base: &Self,
        check: &Self,
        grids: &[PhaseGrid; 2],
        label: &str,
        h: usize,
        k: usize,
    ) -> Result<Z> {
        let [a, b] = grids.each_ref().map(|g| 1. / g.states.len() as f64);
        for i in 0..2 {
            let left = base.sum[i] * a;
            let right = check.sum[i] * b;
            let scale = base.magnitude[i] * a + check.magnitude[i] * b;
            let floor = base.roundoff[i] * a + check.roundoff[i] * b;
            for (x, y, s, noise) in [
                (left.re, right.re, scale.re, floor.re),
                (left.im, right.im, scale.im, floor.im),
            ] {
                if !noise.is_finite()
                    || !s.is_finite()
                    || !x.is_finite()
                    || !y.is_finite()
                    || (x - y).abs() > 1e-8 * y.abs() + 1e-12 * s + noise
                {
                    let kind = ["flow", "charge"][i];
                    return Err(error(format!(
                        "unresolved HB sensitivity {kind} projection for {label} at output harmonic {h} (K={k}), {}",
                        resolution_hint(k + 1)
                    )));
                }
            }
        }
        Ok((base.sum[0] + base.sum[1]) * a)
    }
}

struct SampledDual {
    lambda: Vec<f64>,
    rate: Vec<f64>,
}

// Bound the readout-dependent work before constructing the tangent. Each real
// adjoint retains lambda and its time derivative, on both grids for nonlinear
// projections. Include the heap row headers even for small circuit dimensions.
const MAX_BATCH_BYTES: usize = 256 * 1024 * 1024;

fn check_batch_bytes(
    k: usize,
    dim: usize,
    readouts: &[usize],
    output_count: usize,
    samples: Option<[usize; 2]>,
    columns: usize,
) -> Result<usize> {
    let quadratures: usize = readouts.iter().map(|&h| if h == 0 { 1 } else { 2 }).sum();
    let row_bytes =
        |element: usize| size_of::<Vec<f64>>().saturating_add(dim.saturating_mul(element));
    let spectrum = (k + 1).saturating_mul(row_bytes(size_of::<Z>()));
    let fields = 2 * quadratures;
    let mut bytes = spectrum.saturating_mul(fields + 1); // also allow a temporary spectrum
    if let Some([n, check]) = samples {
        let grids = (n + check).saturating_mul(row_bytes(size_of::<f64>()));
        bytes = bytes
            .saturating_add(grids.saturating_mul(1 + fields))
            .saturating_add(3 * check * size_of::<Z>()); // odd-grid transform work
    }
    // Derivative rows grow as nonlinear columns are appended.
    let row = columns.saturating_mul(size_of::<Z>());
    bytes = bytes.saturating_add(row.saturating_mul(2 * readouts.len()));
    // Every requested point owns its row, even when the adjoint is shared.
    let point = row.saturating_add(size_of::<crate::SensitivityPoint>());
    bytes = bytes.saturating_add(point.saturating_mul(output_count));
    check_budget(bytes)
}

fn check_budget(bytes: usize) -> Result<usize> {
    if bytes > MAX_BATCH_BYTES {
        return Err(error(format!("HB sensitivity batch scratch exceeds {MAX_BATCH_BYTES} byte budget. Request fewer harmonics")));
    }
    Ok(bytes)
}

type Rows = (Node, Node);
fn row_difference(x: &[f64], (p, n): Rows) -> f64 {
    voltage(x, p) - voltage(x, n)
}

fn inner(a: Z, b: Z) -> f64 {
    a.re * b.re + a.im * b.im
}

// Re and Im of the selected output are two independent real adjoints.
// Keep each parameter reduction in phase order regardless of worker count.
fn quadratures<T>(both: &[T], f: impl Fn(&T) -> f64) -> Z {
    Z::new(f(&both[0]), both.get(1).map_or(0., f))
}

impl Circuit {
    /// Absolute parameter derivatives of `X[h,p] - X[h,n]` on this circuit's
    /// converged driven orbit. A branch-current output pairs its row with ground.
    /// The result contains one point at `h * f0`, in the normalized Fourier units
    /// of [HarmonicBalance]. Drive frequency and source time origin are fixed.
    ///
    /// Columns cover named R, C, L, mutual couplings, controlled gains, DC and
    /// SIN source levels, diode IS/VT and active depletion parameters CJO/VJ/M,
    /// and MOS1 and supported OSDI instance W/L in meters.
    /// SIN phase derivatives are per degree. All columns share the adjoint for
    /// each quadrature, including device-local flow and charge partials.
    pub fn hb_sensitivity(
        &self,
        orbit: &HarmonicBalance,
        harmonic: usize,
        output: (Node, Node),
    ) -> Result<SensitivityTable> {
        self.hb_sensitivities(orbit, &[harmonic], output)
    }

    fn hb_readouts(
        orbit: &HarmonicBalance,
        harmonics: &[usize],
    ) -> Result<(Vec<usize>, [usize; MAX_HARMONICS + 1])> {
        if harmonics.is_empty() {
            return Err(error("empty HB sensitivity harmonic list"));
        }
        let k = orbit
            .harmonics
            .len()
            .checked_sub(1)
            .ok_or_else(|| error("empty HB sensitivity orbit"))?;
        if !(1..=MAX_HARMONICS).contains(&k) {
            return Err(error("HB sensitivity requires 1 <= K <= 31"));
        }
        let mut unique = Vec::new();
        let mut indices = [usize::MAX; MAX_HARMONICS + 1];
        for &h in harmonics {
            if h >= orbit.harmonics.len() {
                return Err(error(format!(
                    "HB sensitivity requires a retained output harmonic, got {h} at K={k}, {}",
                    resolution_hint(h)
                )));
            }
            if indices[h] == usize::MAX {
                indices[h] = unique.len();
                unique.push(h);
            }
        }
        Ok((unique, indices))
    }

    /// Compute [Self::hb_sensitivity] for a nonempty list of retained harmonics.
    /// Points follow request order, including repeats, and share parameter columns.
    /// All distinct readouts use one verified tangent and the same device samples.
    /// Batch spectra, sampled grids and derivative rows have a 256 MiB scratch budget.
    pub fn hb_sensitivities(
        &self,
        orbit: &HarmonicBalance,
        harmonics: &[usize],
        output: (Node, Node),
    ) -> Result<SensitivityTable> {
        let (unique, indices) = Self::hb_readouts(orbit, harmonics)?;
        self.check_full_sensitivity()?;
        if self.core.sens_devices.is_empty() {
            return Err(error("no supported named HB sensitivity parameters"));
        }
        let knees = ChargeKnees::new(self, &orbit.harmonics);
        let k = knees.adjoint_order(orbit.harmonics.len() - 1);
        let mut sampled = false;
        let mut columns = 0usize;
        for (_, device) in &self.core.sens_devices {
            sampled |= matches!(
                device,
                Device::Diode { .. } | Device::Osdi(_) | Device::Mos1(..)
            );
            columns = columns.saturating_add(match device {
                Device::Diode { .. } => 5,
                Device::Source { .. } => 3,
                Device::Osdi(_) | Device::Mos1(..) | Device::Switch(_) => 2,
                _ => 1,
            });
        }
        check_batch_bytes(
            k,
            self.core.init.len(),
            &unique,
            harmonics.len(),
            sampled.then(|| knees.projection_grid(k)),
            columns,
        )?;
        let mut all = Columns::default();
        let mut derivatives = self.hb_derivatives(orbit, k, &knees, &unique, output, &mut all)?;
        let parameters = all.labels;
        if parameters.is_empty() {
            return Err(error("no supported named HB sensitivity parameters"));
        }
        if parameters.iter().any(|(_, v)| !v.is_finite()) {
            return Err(error("non-finite HB sensitivity parameter"));
        }
        let mut first = [usize::MAX; MAX_HARMONICS + 1];
        let mut points: Vec<crate::SensitivityPoint> = Vec::with_capacity(harmonics.len());
        for &h in harmonics {
            let row = if first[h] == usize::MAX {
                first[h] = points.len();
                std::mem::take(&mut derivatives[indices[h]])
            } else {
                points[first[h]].derivatives.clone()
            };
            points.push(point(
                Some(orbit.frequency_hz * h as f64),
                difference(&orbit.harmonics[h], output),
                row,
            )?);
        }
        Ok(SensitivityTable { parameters, points })
    }

    fn hb_derivatives(
        &self,
        orbit: &HarmonicBalance,
        k: usize,
        knees: &ChargeKnees,
        unique: &[usize],
        output: Rows,
        columns: &mut Columns<'_>,
    ) -> Result<Vec<Vec<Z>>> {
        let selector = self.sens_output(output)?;
        // The adjoints share immutable factors. At this stage only spectra
        // are retained. Allow each concurrent solve a 32-vector GMRES basis,
        // its grids, tail check and Hessenberg storage within the batch cap.
        let dim = selector.len();
        let retained = check_batch_bytes(k, dim, unique, 0, None, 0)?;
        let n = knees.grid(k);
        let check = tangent::verification_count(n);
        let scratch = (64 * (2 * k + 1) + 8 * check)
            .saturating_mul((dim + 3) * size_of::<f64>())
            .saturating_add(16 * 1024);
        let workers = if self.core.recipes.is_empty() {
            self.workspace
                .lock()
                .unwrap()
                .workers
                .min(unique.len())
                .min((MAX_BATCH_BYTES - retained) / scratch)
                .max(1)
        } else {
            1
        };
        // Parallelize either readouts or band solves. A private serial
        // tangent prevents nested dispatch and leaves caller settings intact.
        let tangent = if workers > 1 {
            let local = self.worker_clone()?;
            local.set_osdi_workers(1);
            Tangent::with_order(&local, orbit, k, knees)?
        } else {
            Tangent::with_order(self, orbit, k, knees)?
        };
        let mut duals: Vec<_> = unique.iter().map(|_| Vec::with_capacity(2)).collect();
        parallel(&mut duals, workers, 1, |i, pair| {
            let h = unique[i];
            let solve = |unit| {
                Dual::solve(&tangent, orbit, h, &selector, unit)
                    .map_err(|e| error(format!("HB sensitivity output harmonic {h}: {e}")))
            };
            pair.push(solve(Z::new(1., 0.))?);
            if h != 0 {
                pair.push(solve(Z::new(0., 1.))?);
            }
            Ok(())
        })?;
        let (_, _, shift) = tangent.verification_grid();
        let [n, count] = knees.projection_grid(k);
        drop(tangent);

        // Builder-named sources need not have a corresponding SPICE card.
        let mut extra = Vec::new();
        if columns.axes.is_some() {
            let mut recorded = vec![false; self.core.sources.len()];
            for (_, d) in &self.core.sens_devices {
                if let Device::Source { index: i, .. } = *d {
                    recorded[i] = true;
                }
            }
            for (name, source) in &self.core.named_sources {
                if !recorded[source.index] {
                    extra.push((
                        name.clone(),
                        Device::Source {
                            index: source.index,
                            polar: None,
                            bias_axis: SourceBias::Independent,
                        },
                    ));
                }
            }
        }
        let devices = self.core.sens_devices.iter().chain(&extra);
        let linear = self.hb_linear_partials(devices.clone())?;
        // Retain all L/K stamps through collection so each winding includes dM/dL.
        let targets = if columns.axes.is_none() {
            columns.labels = linear.labels;
            None
        } else {
            Some(
                linear
                    .labels
                    .into_iter()
                    .map(|(name, value)| columns.register(name, value))
                    .collect::<Result<Vec<_>>>()?,
            )
        };
        let mut derivatives = vec![vec![Z::default(); columns.labels.len()]; unique.len()];
        for stamp in &linear.stamps {
            let indices = targets
                .as_ref()
                .map_or(std::slice::from_ref(&stamp.param), |t| &t[stamp.param]);
            for &j in indices {
                for (row, pair) in derivatives.iter_mut().zip(&duals) {
                    row[j] += quadratures(pair, |d| d.linear_partial(orbit, stamp));
                }
            }
        }
        let grids = std::cell::LazyCell::new(|| {
            let rows: Vec<_> = HbDevices::new(self)
                .linear_rows
                .iter()
                .enumerate()
                .filter_map(|(i, linear)| (!linear).then_some(i))
                .collect();
            [
                PhaseGrid::new(orbit, &duals, n, 0., &rows),
                PhaseGrid::new(orbit, &duals, count, shift, &rows),
            ]
        });
        for (name, device) in devices {
            match *device {
                Device::Source { index: i, .. } => {
                    let (p, q, ref src) = self.core.sources[i];
                    if let Source::Analytic(w) = src {
                        let sin = w
                            .hb_sin_parameters(orbit.frequency_hz)
                            .ok_or_else(|| error("HB sensitivity requires a SIN waveform"))?;
                        let rows = (self.residual_row(p), self.residual_row(q));
                        for j in columns.register(format!("{name}.offset"), sin.offset)? {
                            for (row, pair) in derivatives.iter_mut().zip(&duals) {
                                row.resize(columns.labels.len(), Z::default());
                                row[j] = quadratures(pair, |d| -difference(&d.lambda[0], rows).re);
                            }
                        }
                        if let Some(unit) = sin.unit_tone {
                            let unit = self.hb_sin_quadratures((p, q), unit, sin.phase_degrees);
                            for (suffix, nominal, drive) in [
                                ("amplitude", sin.amplitude, unit),
                                (
                                    "phase",
                                    sin.phase_degrees,
                                    unit * Z::new(0., sin.amplitude.to_radians()),
                                ),
                            ] {
                                for j in columns.register(format!("{name}.{suffix}"), nominal)? {
                                    for (row, pair) in derivatives.iter_mut().zip(&duals) {
                                        row.resize(columns.labels.len(), Z::default());
                                        row[j] = quadratures(pair, |d| {
                                            -2. * inner(difference(&d.lambda[1], rows), drive)
                                        });
                                    }
                                }
                            }
                        }
                    }
                }
                Device::Diode { index, cap } if columns.wants_diode(name) => {
                    let d = &self.core.diodes[index];
                    let rows = (self.residual_row(d.p), self.residual_row(d.n));
                    let parts: Vec<_> = diode_partials(d, 0., cap).collect();
                    let [base, check] = grids
                        .each_ref()
                        .map(|g| g.diode_projections(d, cap, rows, parts.len()));
                    for (j, (suffix, value, _)) in parts.into_iter().enumerate() {
                        let label = format!("{name}.{suffix}");
                        for target in columns.register(label.clone(), value)? {
                            for (i, row) in derivatives.iter_mut().enumerate() {
                                row.resize(columns.labels.len(), Z::default());
                                row[target] = Projection::checked_mean(
                                    &base[i][j],
                                    &check[i][j],
                                    &grids,
                                    &label,
                                    unique[i],
                                    k,
                                )?;
                            }
                        }
                    }
                }
                Device::Mos1(ref mos, ref gate, ..) if columns.axes.is_none() => {
                    let gate = gate
                        .as_deref()
                        .map(|g| (g, g.nodes.map(|n| self.residual_row(n))));
                    let rows = mos.terminals.map(|n| self.residual_row(n));
                    for (axis, nominal, partial) in mos.geometry_partials() {
                        let label = format!("{name}.{axis}");
                        let [base, check] = grids
                            .each_ref()
                            .map(|g| g.mos1_projections(&partial, rows, axis, gate));
                        for (i, row) in derivatives.iter_mut().enumerate() {
                            row.push(Projection::checked_mean(
                                &base[i], &check[i], &grids, &label, unique[i], k,
                            )?);
                        }
                        columns.labels.push((label, nominal));
                    }
                }
                Device::Osdi(index) if columns.axes.is_none() => {
                    for mut stencil in self.geometry_stencils(index, name)? {
                        let column = self.hb_parameter_partials(&mut stencil, &grids, unique, k)?;
                        for (row, z) in derivatives.iter_mut().zip(column) {
                            row.push(z);
                        }
                        columns.labels.push((stencil.label, stencil.value));
                    }
                }
                _ => (),
            }
        }
        if let Some(axes) = columns.axes {
            for (j, axis) in axes.iter().enumerate() {
                match axis {
                    HbMismatchParameter::Osdi(p) => {
                        let mut stencil = self.mismatch_stencil(p)?;
                        let column = self.hb_parameter_partials(&mut stencil, &grids, unique, k)?;
                        for (row, z) in derivatives.iter_mut().zip(column) {
                            row[j] = z;
                        }
                        columns.labels[j] = (stencil.label, stencil.value);
                    }
                    HbMismatchParameter::Primitive(name) if columns.labels[j].0.is_empty() => {
                        return Err(error(format!(
                            "unknown or unsupported HB mismatch axis {name}"
                        )));
                    }
                    _ => (),
                }
            }
        }
        Ok(derivatives)
    }

    fn hb_parameter_partials(
        &self,
        stencil: &mut ParameterStencil,
        grids: &[PhaseGrid; 2],
        harmonics: &[usize],
        k: usize,
    ) -> Result<Vec<Z>> {
        let rows = stencil.fine.plus.scatter().local_to_external.clone();
        let dest: Vec<_> = rows
            .iter()
            .map(|&r| self.residual_row(Node(r as usize)))
            .collect();
        let mut local = vec![0.; rows.len()];
        for grid in grids {
            for x in &grid.states {
                for (v, &r) in local.iter_mut().zip(&rows) {
                    *v = x[r as usize];
                }
                stencil.check_center(&local, 0., zams_osdi::abi::ANALYSIS_TRAN)?;
            }
        }
        let mut centered = |pair: &mut ParameterPair| -> Result<Vec<Z>> {
            if [&pair.plus, &pair.minus]
                .iter()
                .any(|side| !side.purity_report().periodic_memoryless())
            {
                return Err(error(
                    "HB parameter sensitivity requires memoryless perturbed devices",
                ));
            }
            let flags = zams_osdi::abi::ANALYSIS_TRAN;
            let mut project = |grid: &PhaseGrid| -> Result<Vec<Projection>> {
                let mut sum = vec![Projection::default(); harmonics.len()];
                for (i, x) in grid.states.iter().enumerate() {
                    for (v, &r) in local.iter_mut().zip(&rows) {
                        *v = x[r as usize];
                    }
                    let p = pair
                        .plus
                        .eval_dae_with_gmin(&local, 0., flags, self.core.gmin, false)
                        .map_err(crate::native_error)?;
                    let m = pair
                        .minus
                        .eval_dae_with_gmin(&local, 0., flags, self.core.gmin, false)
                        .map_err(crate::native_error)?;
                    for (j, &row) in dest.iter().enumerate() {
                        let df = (p.f[j] - m.f[j]) / pair.span;
                        let dq = (p.q[j] - m.q[j]) / pair.span;
                        // The model rounds each terminal evaluation before
                        // subtraction. Propagate that uncertainty through the
                        // same adjoints, separately for both quadratures.
                        let uncertainty = |hi: f64, lo: f64| {
                            (f64::EPSILON * hi.abs() + f64::EPSILON * lo.abs()) / pair.span
                        };
                        let ef = uncertainty(p.f[j], m.f[j]);
                        let eq = uncertainty(p.q[j], m.q[j]);
                        for (acc, dual) in sum.iter_mut().zip(&grid.duals) {
                            let flow = quadratures(dual, |d| grid.terminal(&d.lambda, i, row));
                            let rate = quadratures(dual, |d| grid.terminal(&d.rate, i, row));
                            acc.add(flow * df, rate * -dq);
                            acc.roundoff[0] += Z::new(flow.re.abs(), flow.im.abs()) * ef;
                            acc.roundoff[1] += Z::new(rate.re.abs(), rate.im.abs()) * eq;
                        }
                    }
                }
                Ok(sum)
            };
            let base = project(&grids[0])?;
            let check = project(&grids[1])?;
            harmonics
                .iter()
                .enumerate()
                .map(|(i, &h)| {
                    Projection::checked_mean(&base[i], &check[i], grids, &stencil.label, h, k)
                })
                .collect()
        };
        let fine = centered(&mut stencil.fine)?;
        let coarse = centered(stencil.coarse.as_mut().expect("two-scale stencil"))?;
        Ok(fine
            .into_iter()
            .zip(coarse)
            .map(|(f, c)| f + (f - c) * (1. / 3.))
            .collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn batch_budget_counts_both_grids_and_distinct_quadratures() {
        let harmonics: Vec<_> = (0..=31).collect();
        assert!(check_batch_bytes(31, 10_000, &[1], 1, Some([128, 257]), 5).is_ok());
        assert!(check_batch_bytes(31, 2_000, &harmonics, harmonics.len(), None, 5).is_ok());
        assert!(
            check_batch_bytes(31, 2_000, &harmonics, harmonics.len(), Some([128, 257]), 5).is_err()
        );
        assert!(
            check_batch_bytes(31, 10_000, &harmonics, harmonics.len(), Some([128, 257]), 5)
                .is_err()
        );
        assert!(check_batch_bytes(31, usize::MAX, &[0], 1, Some([128, 257]), 1).is_err());
    }

    #[test]
    fn repeated_harmonics_budget_every_output_row() {
        assert!(check_batch_bytes(1, 1, &[1], 10_000, None, 1024).is_ok());
        assert!(check_batch_bytes(1, 1, &[1], 20_000, None, 1024).is_err());
        assert!(check_batch_bytes(1, 1, &[1], usize::MAX, None, 1).is_err());
    }

    #[test]
    fn oversized_batch_is_rejected_before_tangent_setup() -> Result<()> {
        let mut b = crate::CircuitBuilder::new();
        for i in 0..1024 {
            let node = b.node(&format!("n{i}"));
            b.resistor(node, crate::GROUND, 1.);
            b.record_sens_primitive(&format!("r{i}"), 'r', None);
        }
        let node = b.node("n0");
        b.resistor(node, crate::GROUND, 1.);
        b.record_sens_primitive("r.m", 'r', None);
        b.diode(node, crate::GROUND, 1e-14, 0.026);
        b.record_sens_diode("d1", Default::default());
        let c = b.build()?;
        // Empty bands ensure a missing preflight fails cheaply in tangent setup.
        let orbit = HarmonicBalance {
            frequency_hz: 1.,
            harmonics: vec![vec![]; 32],
            fft_size: 128,
        };
        let all: Vec<_> = (0..=31).collect();
        // Only the diode axis needs sampled adjoints, even with
        // a diode-like suffix on the resistor. The linear case reaches tangent setup.
        for (name, oversized) in [("r.m", false), ("D1.IS", true)] {
            let axis = HbMismatchParameter::Primitive(name.into());
            let err = c
                .hb_mismatch(
                    &orbit,
                    &all,
                    (node, crate::GROUND),
                    &[axis],
                    &[[(0, 1.)]],
                    None,
                )
                .unwrap_err();
            assert_eq!(err.to_string().contains("byte budget"), oversized, "{err}");
        }
        for request in [all, vec![1; 20_000]] {
            let err = c
                .hb_sensitivities(&orbit, &request, (node, crate::GROUND))
                .unwrap_err();
            assert!(err.to_string().contains("byte budget"), "{err}");
        }
        Ok(())
    }
}
