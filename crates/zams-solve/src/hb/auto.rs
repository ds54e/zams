//! Autonomous lumped HB with a differential, fundamental-only probe.
use super::*;
use crate::Node;

/// Search one resonator mode in the indicated frequency band. The probe
/// fundamental is phase referenced to a positive cosine of its differential
/// voltage. Use GROUND as the negative terminal for a single-ended probe.
#[derive(Clone, Copy, Debug)]
pub struct AutoHb {
    pub probe: (Node, Node),
    /// Band containing both the small-signal resonance and the final frequency.
    pub frequency_band_hz: (f64, f64),
    /// Highest positive harmonic, in 1..=31.
    pub harmonics: usize,
    /// Starting peak differential voltage on the amplitude ladder (volts).
    /// Choose a small swing in the oscillator's negative-conductance region.
    pub initial_amplitude: f64,
}

#[derive(Clone, Copy)]
pub(super) struct Probe {
    p: usize,
    n: Node,
    // Test equation and its orientation relative to Vp - Vn.
    row: usize,
    sign: f64,
}

// The physical and clamped matrices share a fixed CSC pattern. Differential
// probes can merge four entries at one destination, so replay the original
// CSC additions, including zeros.
pub(super) struct ProbeClamp {
    destinations: Vec<usize>,
    pivot: usize,
}

impl ProbeClamp {
    pub(super) fn apply(&self, values: impl ExactSizeIterator<Item = Z>, minor: &mut Vec<Z>) {
        debug_assert_eq!(values.len(), self.destinations.len());
        minor.clear();
        minor.resize(values.len(), Z::default());
        for (&slot, value) in self.destinations.iter().zip(values) {
            if slot != usize::MAX {
                minor[slot] += value;
            }
        }
        minor[self.pivot] = Z::new(1., 0.);
    }
}

/// Machine-readable outcomes. Unclassified errors are unresolved solves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AutoHbDiagnostic {
    NoStart,
    WrongMode,
    InitialAmplitude,
    Squegging,
}

impl AutoHbDiagnostic {
    pub(super) fn error(self, message: &str) -> crate::api::AmsError {
        error(format!("{message} [auto_hb reason={self:?}]"))
    }

    pub fn from_error(err: &crate::api::AmsError) -> Option<Self> {
        let crate::api::AmsError::ProtocolViolation(message) = err else {
            return None;
        };
        match message.split_once("[auto_hb reason=")?.1.split_once(']')?.0 {
            "NoStart" => Some(Self::NoStart),
            "WrongMode" => Some(Self::WrongMode),
            "InitialAmplitude" => Some(Self::InitialAmplitude),
            "Squegging" => Some(Self::Squegging),
            _ => None,
        }
    }
}

impl Probe {
    fn shunt(p: usize, n: Node) -> Self {
        Self {
            p,
            n,
            row: p,
            sign: 1.,
        }
    }

    // A shunt test current across an ideal voltage source can only change
    // its branch current. Instead inject a series voltage in its KVL row.
    // Both KCLs then remain intact. The normalized loop mismatch replaces
    // the admittance, and vanishes at the same unforced solution.
    fn new(c: &Circuit, p: Node, n: Node, (g, cap): &Jacobian) -> Self {
        for law in c.core.kvl.iter().filter(|law| law.is_voltage_source) {
            let (_, _, a, b, _) = c.core.linear_branches[law.voltage_term];
            let (a, b) = (c.residual_row(a), c.residual_row(b));
            if (a, b) != (p, n) && (a, b) != (n, p) {
                continue;
            }
            // Preserve a regular shunt clamp if the current is sensed,
            // e.g. by a behavioral law with finite output impedance.
            let row = law.row.0;
            if (0..g.dim()).all(|i| {
                let incidence = f64::from(i == a.0) - f64::from(i == b.0);
                g.get(i, row) == incidence && cap.get(i, row) == 0.
            }) {
                return Self {
                    p: p.0,
                    n,
                    row,
                    sign: if a == p { 1. } else { -1. },
                };
            }
        }
        Self::shunt(p.0, n)
    }

    // The sum of omitted amplitudes bounds the voltage error at every
    // phase. The probe fundamental may still be in clamped coordinates.
    fn check_tail(self, x: &[Vec<Z>], k: usize, half: f64, rtol: f64) -> Result<()> {
        let tail: f64 = x[k + 1..]
            .iter()
            .map(|z| (z[self.p] - z.get(self.n.0).copied().unwrap_or_default()).abs())
            .sum();
        if !half.is_finite() || !tail.is_finite() || tail > rtol * half {
            return Err(error(format!(
                "autonomous harmonic truncation at K={k}: unresolved probe voltage tail {tail:e}"
            )));
        }
        Ok(())
    }

    // Only a shunt probe contributes to the negative terminal's KCL.
    fn return_row(self) -> Node {
        if self.row == self.p {
            self.n
        } else {
            GROUND
        }
    }

    fn merged_row(self, i: usize) -> usize {
        if i == self.row {
            self.return_row().0
        } else {
            i
        }
    }

    fn merged_col(self, j: usize) -> usize {
        if j == self.p {
            self.n.0
        } else {
            j
        }
    }

    // Union of the physical MNA pattern and the clamped differential minor.
    pub(super) fn pattern(self, g: &Matrix) -> Result<PatternMap> {
        let mut m = Matrix::new(g.dim());
        for i in 0..g.dim() {
            for &(j, _) in g.row(i) {
                m.add(i, j, 1.);
                let (r, c) = (self.merged_row(i), self.merged_col(j));
                if r < g.dim() && c < g.dim() {
                    m.add(r, c, 1.);
                }
            }
        }
        // The artificial pivot is also visited during the merge. Its
        // destination need not exist in either physical voltage row.
        m.add(self.row, self.p, 1.);
        if self.n != GROUND {
            m.add(self.n.0, self.n.0, 1.);
        }
        CscPattern::from_matrix(&m)
    }

    // At fixed differential voltage the two node perturbations coincide.
    // Merge their columns and pivot on the freed KCL or KVL equation.
    pub(super) fn prepare_clamp(self, pat: &CscPattern) -> ProbeClamp {
        let mut destinations = vec![usize::MAX; pat.row_idx.len()];
        let slot = |i, j: usize| {
            let start = pat.col_ptr[j];
            start
                + pat.row_idx[start..pat.col_ptr[j + 1]]
                    .binary_search(&i)
                    .unwrap()
        };
        for j in 0..pat.n {
            let c = self.merged_col(j);
            if c >= pat.n {
                continue;
            }
            let range = pat.col_ptr[j]..pat.col_ptr[j + 1];
            for (dst, &i) in destinations[range.clone()]
                .iter_mut()
                .zip(&pat.row_idx[range])
            {
                let r = self.merged_row(i);
                if r < pat.n {
                    *dst = slot(r, c);
                }
            }
        }
        ProbeClamp {
            destinations,
            pivot: slot(self.row, self.p),
        }
    }

    fn lift(self, fundamental: &mut [Z], half: f64) {
        fundamental[self.p] =
            fundamental.get(self.n.0).copied().unwrap_or_default() + Z::new(half, 0.);
    }

    fn combine(self, fundamental: &mut [Z]) {
        let other = self.return_row();
        if other != GROUND {
            let pos = fundamental[self.row];
            fundamental[other.0] += pos;
        }
    }

    // Clamp Vp - Vn = 1 and recover the excitation from the physical test row.
    // This solve remains regular at an open-circuit (zero-admittance) resonance.
    fn admittance(
        self,
        jac: &Jacobian,
        blocks: &mut Blocks,
        omega: f64,
        x: &mut [Z],
        work: &mut [Z],
    ) -> Result<Z> {
        let block = &mut blocks.factors[0];
        let pat = &blocks.pattern;
        // Only the probe column is needed before clamping. Stream the
        // pencil straight into the DC block's reusable assembly buffer.
        let pencil = |&(g, c): &(f64, f64)| Z::new(g, omega * c);
        x.fill(Z::default());
        let column = pat.col_ptr[self.p]..pat.col_ptr[self.p + 1];
        for slot in column {
            x[pat.row_idx[slot]] -= pencil(&blocks.mean[slot]);
        }
        self.combine(x);
        x[self.row] = Z::default();
        blocks
            .clamp
            .as_ref()
            .expect("probe pattern")
            .apply(blocks.mean.iter().map(pencil), &mut block.values);
        block.lu.factor_if_changed(&block.values)?;
        block.lu.solve(x, work);
        self.lift(x, 1.);
        let mut y = Z::default();
        for (j, &v) in x.iter().enumerate() {
            y += Z::new(jac.0.get(self.row, j), omega * jac.1.get(self.row, j)) * v;
        }
        if !y.is_finite() || x.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite DC probe admittance"));
        }
        Ok(y * self.sign)
    }

    // Differentiate the clamped DC pencil in log frequency. The unit probe
    // voltage is constant, so its differential sensitivity is zero.
    fn susceptance_slope(self, jac: &Jacobian, lu: &ComplexGpLu, omega: f64, x: &[Z]) -> f64 {
        let mut rhs: Vec<_> = (0..x.len())
            .map(|i| {
                let mut current = Z::default();
                for &(j, c) in jac.1.row(i) {
                    current += Z::new(0., omega * c) * x[j];
                }
                Z::default() - current
            })
            .collect();
        let direct = -rhs[self.row].im;
        self.combine(&mut rhs);
        rhs[self.row] = Z::default();
        lu.solve(&mut rhs, &mut vec![Z::default(); x.len()]);
        self.lift(&mut rhs, 0.);
        let mut slope = direct;
        for (j, v) in rhs.iter().enumerate() {
            slope += jac.0.get(self.row, j) * v.im + omega * jac.1.get(self.row, j) * v.re;
        }
        slope * self.sign
    }

    fn seeds(
        self,
        jac: &Jacobian,
        band: (f64, f64),
        blocks: &mut Blocks,
        first_active: bool,
    ) -> Result<Vec<Seed>> {
        let mut seeds: Vec<Seed> = Vec::new();
        // The DC pencil is constant throughout the resonance scan. Gather
        // it once, without averaging away a signed zero. Newton replaces
        // these entries with the phase mean before factoring any band.
        let pat = &blocks.pattern;
        blocks.mean.clear();
        for j in 0..pat.n {
            for &i in &pat.row_idx[pat.col_ptr[j]..pat.col_ptr[j + 1]] {
                blocks.mean.push((jac.0.get(i, j), jac.1.get(i, j)));
            }
        }
        let mut shape = vec![Z::default(); blocks.pattern.n];
        let mut work = vec![Z::default(); blocks.pattern.n];
        let mut sample = |blocks: &mut Blocks, omega, shape: &mut [Z]| {
            self.admittance(jac, blocks, omega, shape, &mut work)
        };
        let mut lo = band.0;
        let mut left = sample(blocks, lo, &mut shape)?;
        // After the regularity check a purely algebraic DC pencil cannot
        // supply a positive susceptance slope, even with active gain.
        if (0..jac.1.dim()).all(|i| jac.1.row(i).iter().all(|&(_, c)| c == 0.)) {
            return Ok(seeds);
        }
        let log_lo = lo.ln();
        let span = band.1.ln() - log_lo;
        // Scan in log frequency, then bisect the susceptance, not the narrow
        // peak of |Z| (whose width shrinks as 1/Q).
        for i in 1..=80 {
            let hi = if i == 80 {
                band.1
            } else {
                (log_lo + span * i as f64 / 80.).exp()
            };
            let right = sample(blocks, hi, &mut shape)?;
            if let Some((mut a, mut b)) = rising_bracket(lo, hi, left.im, right.im, |omega| {
                Ok(sample(blocks, omega, &mut shape)?.im)
            })? {
                for _ in 0..55 {
                    let m = a + (b - a) * 0.5;
                    if m == a || m == b {
                        break;
                    }
                    if sample(blocks, m, &mut shape)?.im < 0. {
                        a = m
                    } else {
                        b = m
                    }
                }
                let omega = a + (b - a) * 0.5;
                let y = sample(blocks, omega, &mut shape)?;
                let slope = self.susceptance_slope(jac, &blocks.factors[0].lu, omega, &shape);
                if slope.is_finite()
                    && slope > 0.
                    && y.im.abs() <= 1e-9 * slope
                    && seeds
                        .last()
                        .is_none_or(|s| (omega - s.omega).abs() > 8. * f64::EPSILON * omega)
                {
                    seeds.push(Seed {
                        omega,
                        g: y.re,
                        slope,
                        shape: shape.clone(),
                    });
                    if first_active && y.re < 0. {
                        break;
                    }
                }
            }
            lo = hi;
            left = right;
        }
        Ok(seeds)
    }
}

// A crystal's series crossing and the rising parallel crossing can lie in
// one scan interval. On a net drop with like-signed ends, look for a turn.
// If the midpoint overshoots either end, follow the falling half containing
// the series resonance until the rising zero is bracketed or the drop is
// monotone at the sampled points. Keep the original brackets elsewhere.
fn rising_bracket(
    mut lo: f64,
    mut hi: f64,
    mut left: f64,
    mut right: f64,
    mut sample: impl FnMut(f64) -> Result<f64>,
) -> Result<Option<(f64, f64)>> {
    if left <= 0. && right >= 0. {
        return Ok(Some((lo, hi)));
    }
    while left > right && (right > 0. || left < 0.) {
        let mid = lo.midpoint(hi);
        if mid == lo || mid == hi {
            break;
        }
        let y = sample(mid)?;
        if y <= 0. && right > 0. {
            return Ok(Some((mid, hi)));
        }
        if left < 0. && y >= 0. {
            return Ok(Some((lo, mid)));
        }
        if y > left {
            (lo, left) = (mid, y);
        } else if y < right {
            (hi, right) = (mid, y);
        } else {
            break;
        }
    }
    Ok(None)
}

struct Seed {
    omega: f64,
    g: f64,
    slope: f64,
    shape: Vec<Z>,
}

#[derive(Clone, Copy, Debug)]
enum Stage {
    Ladder { half: f64 },
    Free { lo: f64, hi: f64, dg_dhalf: f64 },
}

enum LinearRhs<'a> {
    Newton(&'a [Vec<Z>]),
    Slope(&'a [Vec<Z>]),
}

// The ladder, free solve and slope checks visit the same phase grid.
#[derive(Default)]
struct OscillatorWorkspace {
    linear: HbGmresScratch,
    column: Spectrum,
    physical: Spectrum,
}

struct Oscillator {
    system: System,
    dc_open: Vec<usize>,
    seed: Seed,
    probe: Probe,
    band: (f64, f64),
    zeros: Vec<usize>,
}

// A homogeneous linear row with just one remaining term and nonzero G
// fixes that unknown to zero at DC and at every harmonic. Propagate these
// constraints through e.g. a grounded test source and its RC filter.
// The probe injects into both test rows during the amplitude ladder.
fn fixed_zeros(
    circuit: &Circuit,
    probe: Probe,
    (g, c): &Jacobian,
    drive: &[f64],
    pattern: &CscPattern,
) -> Vec<usize> {
    let linear = HbDevices::new(circuit).linear_rows;
    let mut fixed = vec![false; g.dim()];
    let eligible =
        |&i: &usize| linear[i] && drive[i] == 0. && i != probe.row && i != probe.return_row().0;
    let mut pending: Vec<_> = (0..g.dim()).filter(eligible).collect();
    let mut zeros = Vec::new();
    while let Some(i) = pending.pop() {
        let mut terms = g.row(i).iter().filter(|&&(j, v)| v != 0. && !fixed[j]);
        let Some(&(j, _)) = terms.next() else {
            continue;
        };
        if j == probe.p
            || terms.next().is_some()
            || c.row(i)
                .iter()
                .any(|&(k, v)| v != 0. && k != j && !fixed[k])
        {
            continue;
        }
        fixed[j] = true;
        zeros.push(j);
        let rows = &pattern.row_idx[pattern.col_ptr[j]..pattern.col_ptr[j + 1]];
        pending.extend(rows.iter().copied().filter(eligible));
    }
    zeros
}

fn truncated(e: &crate::api::AmsError) -> bool {
    matches!(e,crate::api::AmsError::ProtocolViolation(s) if s.starts_with("autonomous harmonic truncation"))
}

impl Oscillator {
    fn half(&self, x: &[Vec<Z>], stage: Stage) -> f64 {
        match stage {
            Stage::Ladder { half } => half,
            Stage::Free { .. } => x[1][self.probe.p].re,
        }
    }

    fn physical_into(&self, x: &[Vec<Z>], stage: Stage, physical: &mut Spectrum) {
        x.clone_into(physical);
        self.probe.lift(&mut physical[1], self.half(x, stage));
    }

    // Equilibrate the complex probe equation in excitation and log frequency.
    fn transform(&self, fundamental: &mut [Z], stage: Stage, excitation: f64) {
        self.probe.combine(fundamental);
        let z = &mut fundamental[self.probe.row];
        let (a, real_scale) = match stage {
            Stage::Ladder { half } => (half, -half),
            Stage::Free { lo, dg_dhalf, .. } => (lo, lo * dg_dhalf),
        };
        z.re = (self.probe.sign * z.re - excitation) / real_scale;
        z.im = self.probe.sign * z.im / (a * self.seed.slope);
    }

    fn sample(
        &mut self,
        x: &[Vec<Z>],
        stage: Stage,
        mode: SampleMode,
        column: Option<&mut Spectrum>,
        grid: &mut PhaseGrid,
        physical: &mut Spectrum,
    ) -> Result<NewtonSample> {
        let slot = x[1][self.probe.p];
        self.system.omega = self.seed.omega * slot.im.exp();
        if !(self.band.0..=self.band.1).contains(&self.system.omega) {
            return Err(error("oscillation frequency left the search band"));
        }
        let half = self.half(x, stage);
        if let Stage::Free { lo, hi, .. } = stage {
            if !(lo..=hi).contains(&half) {
                return Err(error("oscillation amplitude left the conductance bracket"));
            }
        }
        self.physical_into(x, stage, physical);
        let mut e = self.system.evaluate(physical, 0., mode, column, grid)?;
        e.jacobians.iter().try_for_each(stability::check_jacobian)?;
        let excitation = match stage {
            Stage::Ladder { .. } => half * slot.re,
            Stage::Free { .. } => 0.,
        };
        if !excitation.is_finite() {
            return Err(error("non-finite probe excitation"));
        }
        // Test the physical equations before mixing/scaling the residual rows.
        e.residual[1][self.probe.row].re -= self.probe.sign * excitation;
        let other = self.probe.return_row();
        if other != GROUND {
            e.residual[1][other.0].re += excitation;
        }
        let converged = mode == SampleMode::Newton
            && scaled_peak(&e.residual, &e.scale, &e.roundoff, self.system.omega, 2e-13) <= 1.;
        self.transform(&mut e.residual[1], stage, 0.);
        grid.spare.scale = e.scale;
        grid.spare.roundoff = e.roundoff;
        Ok(NewtonSample {
            residual: e.residual,
            jacobians: e.jacobians,
            converged,
        })
    }

    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()> {
        // A pool barrier can cost more than factoring a short ladder of
        // tiny blocks. Budget at least 64 sparse entries per factor lane.
        let slots = blocks
            .pattern
            .row_idx
            .len()
            .saturating_mul(blocks.factors.len());
        let lanes = crate::linear::workers_for(self.system.workers.len(), slots, 64);
        blocks.factor(lanes, jacobians, &self.system.waves, |h| {
            self.system.omega * h as f64
        })
    }

    fn newton(
        &mut self,
        mut x: Spectrum,
        stage: Stage,
        blocks: &mut Blocks,
        workspace: &mut OscillatorWorkspace,
    ) -> Result<Spectrum> {
        let OscillatorWorkspace {
            linear: scratch,
            column,
            physical,
        } = workspace;
        resize_rows(column, x.len(), x[0].len());
        project_zeros(&mut x, &self.zeros);
        project_zeros(&mut x[..1], &self.dc_open);
        let mut guard = NewtonGuard::default();
        let mut predicted = None;
        loop {
            let e = match predicted.take() {
                Some(e) => e,
                None => self.sample(
                    &x,
                    stage,
                    SampleMode::Newton,
                    Some(column),
                    &mut scratch.matvec.grid,
                    physical,
                )?,
            };
            if e.converged {
                scratch.matvec.grid.spare.jacobians = e.jacobians;
                scratch.matvec.grid.residual = e.residual;
                return Ok(x);
            }
            guard.peak_voltage = Some(2. * self.half(&x, stage));
            // Frequency is a Newton unknown. Always check the current
            // clamped matrix, even on a decreasing residual.
            self.factor(blocks, &e.jacobians)?;
            scratch.precondition_newton(blocks, &e.residual);
            guard.begin(&scratch.rhs)?;
            blocks.linear_solves += 1;
            self.solve_step(
                blocks,
                stage,
                &e.jacobians,
                column,
                LinearRhs::Newton(&e.residual),
                scratch,
            )
            .map_err(|e| guard.linear_failure(e))?;
            project_zeros(&mut scratch.matvec.input, &self.zeros);
            project_zeros(&mut scratch.matvec.input[..1], &self.dc_open);
            scratch.matvec.grid.spare.jacobians = e.jacobians;
            let mut residual = e.residual;
            // A full step usually wins. Its F and Q are identical in both
            // modes. Keep the unpreconditioned sample only on acceptance.
            // Avoid speculative native calls, and let the residual alone
            // decide damping if the extra derivative evaluation fails.
            let mut full = !self.system.workers[0].traits().osdi;
            let next = scratch.backtrack(&mut guard, blocks, &x, |trial, grid| {
                if std::mem::take(&mut full) {
                    if let Ok(sample) = self.sample(
                        trial,
                        stage,
                        SampleMode::Newton,
                        Some(column),
                        grid,
                        physical,
                    ) {
                        residual.clone_from(&sample.residual);
                        predicted = Some(sample);
                        return Ok(std::mem::take(&mut residual));
                    }
                }
                if let Some(rejected) = predicted.take() {
                    grid.spare.jacobians = rejected.jacobians;
                    residual = rejected.residual;
                }
                Ok(self
                    .sample(trial, stage, SampleMode::LineSearch, None, grid, physical)?
                    .residual)
            })?;
            scratch.trial = std::mem::replace(&mut x, next);
            scratch.matvec.grid.residual = residual;
        }
    }

    // On a high-Q arm, transforming the winding current to the time grid
    // and back leaks the fundamental into the other bins. Multiplication by
    // j h omega L amplifies that leakage in the derivative residual. Apply
    // the linear winding equations directly, retaining mutual terms.
    fn slope_product(
        &self,
        x: &[Vec<Z>],
        jacobians: &[Jacobian],
        grid: &mut PhaseGrid,
        out: &mut Spectrum,
    ) {
        self.system.product_into(x, jacobians, grid, out);
        for branch in self.system.workers[0].inductor_branches() {
            for (h, (v, r)) in x.iter().zip(out.iter_mut()).enumerate().skip(1) {
                r[branch.0] = linear_harmonic_balance(
                    &jacobians[0],
                    branch.0,
                    self.system.omega * h as f64,
                    v,
                    (Z::default(), 0.),
                )
                .0;
            }
        }
    }

    // Differentiate the fixed-amplitude equations at the unforced solution.
    // J (dg/da, dη/da, ...) = -∂R/∂a, a = A/2. This follows frequency
    // pulling along the tuned branch and tests the local, not secant, slope.
    fn check_kurokawa(
        &mut self,
        orbit: &[Vec<Z>],
        blocks: &mut Blocks,
        workspace: &mut OscillatorWorkspace,
    ) -> Result<()> {
        let p = self.probe.p;
        let half = orbit[1][p].re;
        let stage = Stage::Ladder { half };
        // The last free Newton sample has exactly this clamped voltage and
        // frequency. Switching coordinates changes only the probe equation.
        let scratch = &mut workspace.linear;
        let column = &workspace.column;
        let jacobians = std::mem::take(&mut scratch.matvec.grid.spare.jacobians);
        debug_assert_eq!(jacobians.len(), self.system.n);
        self.factor(blocks, &jacobians)?;
        let mut direction = std::mem::take(&mut scratch.trial);
        resize_rows(&mut direction, orbit.len(), orbit[0].len());
        for row in &mut direction {
            row.fill(Z::default());
        }
        direction[1][p].re = -1.;
        let mut rhs = std::mem::take(&mut scratch.matvec.grid.residual);
        self.slope_product(&direction, &jacobians, &mut scratch.matvec.grid, &mut rhs);
        self.transform(&mut rhs[1], stage, 0.);
        self.solve_step(
            blocks,
            stage,
            &jacobians,
            column,
            LinearRhs::Slope(&rhs),
            scratch,
        )?;
        let slope = scratch.matvec.input[1][p].re;
        if !slope.is_finite() || slope <= 0. {
            return Err(error("unresolved or unstable Kurokawa conductance slope"));
        }
        // At fixed probe voltage, inject a quadrature excitation A/2 * B.
        // In the scaled ladder equations a unit imaginary RHS corresponds
        // to B = seed.slope. All other harmonic voltages respond freely.
        direction[1][p] = Z::default();
        direction[1][self.probe.row] = Z::new(0., 1.);
        self.solve_step(
            blocks,
            stage,
            &jacobians,
            column,
            LinearRhs::Slope(&direction),
            scratch,
        )?;
        let db_deta = self.seed.slope / scratch.matvec.input[1][p].im;
        if !db_deta.is_finite() || db_deta <= 0. {
            return Err(error("unresolved or unstable Kurokawa susceptance slope"));
        }
        Ok(())
    }

    fn solve_step(
        &self,
        blocks: &Blocks,
        stage: Stage,
        jacobians: &[Jacobian],
        column: &[Vec<Z>],
        rhs: LinearRhs<'_>,
        scratch: &mut HbGmresScratch,
    ) -> Result<()> {
        let multiply = |v: &mut Spectrum, grid: &mut PhaseGrid, r: &mut Spectrum| {
            let slot = v[1][self.probe.p];
            let (dv, di) = match stage {
                Stage::Ladder { half } => (0., half * slot.re),
                Stage::Free { .. } => (slot.re, 0.),
            };
            self.probe.lift(&mut v[1], dv);
            if matches!(rhs, LinearRhs::Slope(_)) {
                self.slope_product(v, jacobians, grid, r);
            } else {
                self.system.product_into(v, jacobians, grid, r);
            }
            for (r, q) in r.iter_mut().flatten().zip(column.iter().flatten()) {
                *r += *q * slot.im;
            }
            self.transform(&mut r[1], stage, di);
        };
        let (rhs, rtol) = match rhs {
            LinearRhs::Newton(rhs) => match scratch.solve(blocks, 1e-6, 32, multiply) {
                // A high-Q motional branch can stall the left-preconditioned solve.
                Err(e) if gmres_exhausted(&e) => (rhs, 1e-6),
                result => return result,
            },
            // The slopes decide stability without a subsequent Newton residual
            // check. Internal device rows can dominate the preconditioned norm
            // and leave even the sign of the probe response unresolved.
            LinearRhs::Slope(rhs) => (rhs, 1e-10),
        };
        // Right preconditioning checks J M^-1 y = b in the original equations.
        let mut work = Vec::new();
        let mut product = Spectrum::new();
        let mut inverse = |v: &[f64], x: &mut Spectrum| {
            unpack_into(v, blocks.pattern.n, x);
            blocks.solve_into(x, &mut work);
        };
        let x = &mut scratch.matvec.input;
        let y = gmres(&pack(rhs), 1e-14, rtol, |v, out| {
            inverse(v, x);
            multiply(x, &mut scratch.matvec.grid, &mut product);
            pack_into(&product, out);
        })?;
        inverse(&y, x);
        Ok(())
    }

    // A clamped amplitude ladder can follow a different branch from the
    // startup transient. Use the complete shooting state as a predictor,
    // excluding the repeated endpoint, then solve the free HB equations.
    fn refine_shooting(
        &mut self,
        shot: &crate::floquet::AutonomousOrbit,
        blocks: &mut Blocks,
    ) -> Result<HarmonicBalance> {
        let k = self.system.waves.len() - 1;
        let dim = self.seed.shape.len();
        let count = shot.samples().count().saturating_sub(1);
        if count <= 2 * k || shot.samples().any(|(_, x)| x.len() != dim) {
            return Err(error("incompatible shooting mesh for autonomous HB"));
        }
        let mut x = vec![vec![Z::default(); dim]; k + 1];
        let mut bins = vec![Z::default(); count];
        for i in 0..dim {
            for (bin, (_, state)) in bins.iter_mut().zip(shot.samples()) {
                *bin = Z::new(state[i], 0.);
            }
            fft(&mut bins, false);
            for (row, &bin) in x.iter_mut().zip(&bins) {
                row[i] = bin;
            }
        }
        let p = self.probe.p;
        let z = x[1][p] - x[1].get(self.probe.n.0).copied().unwrap_or_default();
        let half = z.abs();
        if !half.is_finite() || half <= 0. {
            return Err(error("unresolved shooting fundamental for autonomous HB"));
        }
        x = shifted_harmonics(&x, -z.im.atan2(z.re));
        x[1][p] = Z::new(half, (TAU / shot.period / self.seed.omega).ln());
        // The small-signal conductance only scales the Newton row here.
        // Check the actual tuned slope on the converged solution.
        let stage = Stage::Free {
            lo: 0.5 * half,
            hi: 2. * half,
            dg_dhalf: -self.seed.g / half,
        };
        blocks.extend(k)?;
        let mut workspace = OscillatorWorkspace::default();
        let x = self.newton(x, stage, blocks, &mut workspace)?;
        self.check_kurokawa(&x, blocks, &mut workspace)?;
        self.verify_orbit(&x, stage, false)
    }

    fn orbit(
        &mut self,
        dc: Vec<f64>,
        k: usize,
        mut half: f64,
        blocks: &mut Blocks,
        workspace: &mut OscillatorWorkspace,
    ) -> Result<(Spectrum, Stage)> {
        let p = self.probe.p;
        let mut x = vec![vec![Z::default(); dc.len()]; k + 1];
        for (v, value) in x[0].iter_mut().zip(dc) {
            v.re = value
        }
        for (v, &shape) in x[1].iter_mut().zip(&self.seed.shape) {
            *v = shape * half
        }
        x[1][p] = Z::new(self.seed.g, 0.);
        x = self.newton(x, Stage::Ladder { half }, blocks, workspace)?;
        if x[1][p].re >= 0. {
            return Err(AutoHbDiagnostic::InitialAmplitude.error(
                "unresolved: initial probe amplitude exceeds the negative-conductance region",
            ));
        }
        let mut ratio = 2.;
        for _ in 0..100 {
            let next = half * ratio;
            let mut trial = x.clone();
            for (j, v) in trial[1].iter_mut().enumerate() {
                if j != p {
                    *v = *v * ratio
                }
            }
            let upper = match self.newton(trial, Stage::Ladder { half: next }, blocks, workspace) {
                Ok(sol) => sol,
                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                Err(e) => {
                    ratio = 1. + (ratio - 1.) * 0.5;
                    if ratio < 1.001 {
                        return Err(error(format!(
                            "amplitude ladder failed near {} V: {e}",
                            2. * half
                        )));
                    }
                    continue;
                }
            };
            if upper[1][p].re >= 0. {
                return self.finish((half, x), (next, upper), blocks, workspace);
            }
            x = upper;
            half = next;
            ratio = (1. + (ratio - 1.) * 1.5).min(2.);
        }
        Err(error("no zero of probe conductance on amplitude ladder"))
    }

    fn finish(
        &mut self,
        mut low: (f64, Spectrum),
        mut high: (f64, Spectrum),
        blocks: &mut Blocks,
        workspace: &mut OscillatorWorkspace,
    ) -> Result<(Spectrum, Stage)> {
        let p = self.probe.p;
        // Keep the two fixed-amplitude solutions until the free Newton step
        // succeeds. A curved tuning branch can send its first predictor
        // outside the bracket. Bisect on g and retry from the narrower pair.
        let mut attempts = 0;
        loop {
            attempts += 1;
            let g0 = low.1[1][p].re;
            let dg = high.1[1][p].re - g0;
            let stage = Stage::Free {
                lo: low.0,
                hi: high.0,
                dg_dhalf: dg / (high.0 - low.0),
            };
            let interpolate = |fraction: f64| -> Spectrum {
                low.1
                    .iter()
                    .zip(&high.1)
                    .map(|(a, b)| {
                        a.iter()
                            .zip(b)
                            .map(|(&a, &b)| a + (b - a) * fraction)
                            .collect()
                    })
                    .collect()
            };
            let fraction = -g0 / dg;
            let mut trial = interpolate(fraction);
            trial[1][p].re = low.0 + (high.0 - low.0) * fraction;
            match self.newton(trial, stage, blocks, workspace) {
                Ok(mut x) => {
                    // Carry the free probe amplitude and log frequency to
                    // each larger basis. The original conductance bracket
                    // belongs to the first projection only.
                    let mut stage = stage;
                    let k = self.system.waves.len() - 1;
                    let first = x.len() - 1;
                    for h in orders(k).filter(|&h| h > first) {
                        blocks.extend(h)?;
                        x.resize(h + 1, vec![Z::default(); x[0].len()]);
                        let half = x[1][p].re;
                        stage = Stage::Free {
                            lo: 0.5 * half,
                            hi: 2. * half,
                            dg_dhalf: dg / (high.0 - low.0),
                        };
                        x = self.newton(x, stage, blocks, workspace)?;
                    }
                    return Ok((x, stage));
                }
                Err(e) if is_fatal_osdi_error(&e) => return Err(e),
                Err(e) => {
                    if attempts == 24 {
                        return Err(error(format!(
                            "free autonomous HB Newton failed within the conductance bracket: {e}"
                        )));
                    }
                    let half = low.0 + (high.0 - low.0) * 0.5;
                    if half == low.0 || half == high.0 {
                        return Err(error(format!("unresolved probe conductance bracket: {e}")));
                    }
                    let x =
                        self.newton(interpolate(0.5), Stage::Ladder { half }, blocks, workspace)?;
                    if x[1][p].re < 0. {
                        low = (half, x)
                    } else {
                        high = (half, x)
                    }
                }
            }
        }
    }

    // Retry the amplitude ladder only before certification. Once Newton
    // has found a branch, every physical and stability check is binding.
    fn certify(
        &mut self,
        x: Spectrum,
        stage: Stage,
        blocks: &mut Blocks,
        workspace: &mut OscillatorWorkspace,
    ) -> Result<HarmonicBalance> {
        self.check_kurokawa(&x, blocks, workspace)?;
        let result = self.verify_orbit(&x, stage, true);
        if !result.as_ref().is_err_and(truncated) {
            return result;
        }
        let k = x.len() - 1;
        let mos = !self.system.workers[0].core.mos1_group.is_empty();
        if mos && self.probe.n == GROUND {
            // A single-ended spectrum outside the deck limit needs the
            // differential cutoff solve before attempting projection.
            self.verify_orbit(&x, stage, false)?;
        }
        let order = if mos && self.probe.n != GROUND {
            // Resolve MOS cutoff on a finer basis. The same probe bound
            // applies to every projection back to the requested order.
            REFINED_HARMONICS
        } else if k == MAX_HARMONICS {
            // At the public limit require the requested spectrum to pass
            // before resolving a private tail for the timing adjoint.
            if !mos {
                self.verify_orbit(&x, stage, false)?;
            }
            2 * k + 1
        } else {
            (self.system.n / 4).min(MAX_HARMONICS)
        };
        if order <= k {
            return self.verify_orbit(&x, stage, false);
        }

        let (n, omega) = (self.system.n, self.system.omega);
        if order > MAX_HARMONICS {
            self.system.n = 2 * pac::conversion_grid(order);
        }
        self.system.waves.resize_with(order + 1, Vec::new);
        blocks.extend(order)?;
        let mut seed = x.clone();
        seed.resize(order + 1, vec![Z::default(); x[0].len()]);
        let y = match self.newton(seed, stage, blocks, workspace) {
            Ok(y) => y,
            Err(e) if refinement_stalled(&e) => {
                self.system.n = n;
                self.system.omega = omega;
                self.system.waves.truncate(k + 1);
                blocks.factors.truncate(k + 1);
                return self.verify_orbit(&x, stage, false);
            }
            Err(e) => return Err(e),
        };
        self.probe.check_tail(
            &y,
            k,
            self.half(&y, stage),
            self.system.workers[0].hb_truncation_rtol(),
        )?;
        self.check_kurokawa(&y, blocks, workspace)?;
        self.verify_orbit(&y, stage, false)
    }

    // Strict verification uses VERIFY_RTOL. It decides whether a refinement
    // is worthwhile, while the deck's own limit decides acceptance.
    fn verify_orbit(&self, x: &[Vec<Z>], stage: Stage, strict: bool) -> Result<HarmonicBalance> {
        let mut physical = Spectrum::new();
        self.physical_into(x, stage, &mut physical);
        self.system.workers[0]
            .hb_check_osdi_time(self.system.omega / TAU, |i| physical[0][i].re)?;
        let fundamental = &physical[1];
        let measured = fundamental[self.probe.p]
            - fundamental.get(self.probe.n.0).copied().unwrap_or_default();
        let half = self.half(x, stage);
        if (measured.re - half).abs() > 1e-8 * half || measured.re <= 0. {
            return Err(error("unresolved fundamental probe voltage"));
        }
        let n = 2 * self.system.n + 1;
        let mut e = self
            .system
            .evaluate_grid(&physical, 0., SampleMode::Verify, n, n / 2, None)?;
        let mut check = Verification::default();
        let circuit = &self.system.workers[0];
        let (rtol, defect) = if strict {
            (
                VERIFY_RTOL,
                check.measure(&e, self.system.omega, VERIFY_RTOL),
            )
        } else {
            (
                circuit.hb_truncation_rtol(),
                circuit.hb_truncation_defect(&mut check, &mut e, self.system.omega),
            )
        };
        if defect > 1. {
            return Err(error(format!(
                "autonomous harmonic truncation at K={} exceeds tolerance {rtol:e} (scaled defect {defect:e}), {}",
                x.len() - 1,
                circuit.hb_truncation_hint()
            )));
        }
        check.warn("autonomous HB");
        Ok(HarmonicBalance {
            frequency_hz: self.system.omega / TAU,
            harmonics: physical,
            fft_size: self.system.n,
        })
    }
}

// Interpolate the first rising section, including the interval across
// the period seam. An exact hit must retain the sampled state bit for bit.
fn rising_seed(wave: &[Vec<f64>], p: usize, crossing: f64) -> Result<Arc<[f64]>> {
    if wave.iter().flatten().any(|x| !x.is_finite()) {
        return Err(error("non-finite HB shooting waveform"));
    }
    for (a, b) in wave.iter().zip(wave.iter().cycle().skip(1)) {
        if a[p] <= crossing && b[p] > crossing {
            if a[p] == crossing {
                return Ok(Arc::from(a.as_slice()));
            }
            // Opposite, finite endpoints can have an infinite difference.
            let span = b[p] - a[p];
            let u = if span.is_finite() {
                (crossing - a[p]) / span
            } else {
                (0.5 * crossing - 0.5 * a[p]) / (0.5 * b[p] - 0.5 * a[p])
            };
            let x: Arc<[f64]> = a
                .iter()
                .zip(b)
                .enumerate()
                .map(|(i, (&x, &y))| {
                    // Interpolating opposite extremes can lose the entire
                    // section voltage. Its value is already known.
                    if i == p {
                        return crossing;
                    }
                    // Subtracting identical negative zeros produces +0.
                    if x.to_bits() == y.to_bits() {
                        return x;
                    }
                    let delta = y - x;
                    if delta.is_finite() {
                        x + u * delta
                    } else {
                        (1. - u) * x + u * y
                    }
                })
                .collect();
            if x.iter().any(|v| !v.is_finite()) {
                return Err(error("non-finite HB shooting seed"));
            }
            return Ok(x);
        }
    }
    Err(error("HB seed misses shooting section"))
}

impl crate::PulseWaveform {
    /// Use only the first pulse as a startup source. Preserve its transient
    /// edges and hold the low level indefinitely after the falling edge.
    pub fn single_shot(self) -> Result<Source> {
        if !self.valid() {
            return Err(error("invalid PULSE timing or levels"));
        }
        let [start, rise, high, end, _] = self.points(self.delay);
        let mut points = vec![start, rise, high, end];
        points.dedup(); // A triangular pulse has zero width at the peak.
        let source = Source::Pwl(points);
        if !source.valid() {
            return Err(error("unrepresentable single-shot PULSE edges"));
        }
        Ok(source)
    }
}

// PWL extrapolation holds even an unfinished ramp at its last value. Require
// an explicit plateau or a pulse excursion beyond both endpoint levels.
fn startup_end(points: &[(f64, f64)]) -> Option<f64> {
    let &(end, bias) = points.last()?;
    if let [.., (_, previous), _] = points {
        let initial = points[0].1;
        if *previous != bias
            && !points
                .iter()
                .any(|&(_, v)| v < initial.min(bias) || v > initial.max(bias))
        {
            return None;
        }
    }
    Some(end)
}

impl Circuit {
    // Only called after autonomous_after has certified constant forcing.
    // Replace completed startup pulses in the seed circuit only.
    pub(crate) fn hb_shooting_seed(
        &self,
        time: f64,
        cfg: crate::floquet::AutonomousShooting,
    ) -> Result<(Arc<[f64]>, f64)> {
        let mut c = self.clone();
        for (_, _, source) in c.edit_sources() {
            *source = Source::Dc(source.value(time));
        }
        let hz = cfg.shooting.period.recip();
        let orbit = c.harmonic_balance_auto(AutoHb {
            probe: (cfg.probe, GROUND),
            frequency_band_hz: (0.8 * hz, 1.25 * hz),
            initial_amplitude: 0.02 * cfg.min_swing,
            harmonics: MAX_HARMONICS,
        })?;
        let wave = synthesize(&orbit.harmonics, 512);
        let seed = rising_seed(&wave, cfg.probe.0, cfg.v_cross)?;
        Ok((seed, orbit.frequency_hz.recip()))
    }

    pub(crate) fn autonomous_operating_point(&self) -> Result<(f64, Vec<f64>)> {
        self.reject_bjt_ptf("autonomous HB")?;
        if let Some(control) = self.hb_transient_control {
            return Err(error(format!("autonomous HB does not support {control}")));
        }
        self.hb_validate_devices()?;
        if !self.core.tlines.is_empty()
            || !self.core.delay_taps.is_empty()
            || !self.channels.is_empty()
        {
            return Err(error(
                "autonomous HB requires a lumped circuit without wave or delay terms",
            ));
        }
        let invalid =
            || error("autonomous HB requires finite DC sources or completed startup waveforms");
        let mut settle = 0_f64;
        for (_, _, source) in &self.core.sources {
            let end = match source {
                Source::Pwl(points) => startup_end(points).ok_or_else(invalid)?,
                Source::RepeatingPwl(p) => p.end(),
                _ => continue,
            };
            settle = settle.max(end);
        }
        // A single shot has finite PWL edges. Check the full repeating
        // suffix of any periodic PULSE or repeating PWL, even after a kick.
        if !settle.is_finite() || !self.autonomous_after(settle) {
            return Err(invalid());
        }
        let bias = self
            .core
            .sources
            .iter()
            .map(|(_, _, s)| {
                let value = s.value(settle);
                value.is_finite().then_some(value).ok_or_else(invalid)
            })
            .collect::<Result<_>>()?;
        Ok((settle, bias))
    }

    pub(super) fn autonomous_bias(&self) -> Result<Vec<f64>> {
        self.autonomous_operating_point().map(|(_, bias)| bias)
    }

    fn auto_voltage(&self, v: Node) -> bool {
        self.core.current_rows.get(v.0) == Some(&false)
    }

    fn check_auto_probe(&self, p: Node, n: Node) -> Result<()> {
        if !self.auto_voltage(p) || !(n == GROUND || self.auto_voltage(n)) || p == n {
            return Err(error("invalid differential voltage probe"));
        }
        Ok(())
    }

    /// Check the omitted voltage spectrum at a readout other than the
    /// search probe. Call after hb_auto_adjoint on the same circuit and
    /// orbit so that an absent refinement means no projection was needed.
    pub fn check_hb_auto_probe_tail(
        &self,
        orbit: &HarmonicBalance,
        (p, n): (Node, Node),
    ) -> Result<()> {
        let (p, n) = if p == GROUND { (n, p) } else { (p, n) };
        self.check_auto_probe(p, n)?;
        let Some(full) = self.auto_refinement(orbit)? else {
            return Ok(());
        };
        let fundamental = &full.harmonics[1];
        let half = (fundamental[p.0] - fundamental.get(n.0).copied().unwrap_or_default()).abs();
        Probe::shunt(p.0, n).check_tail(
            &full.harmonics,
            orbit.harmonics.len() - 1,
            half,
            self.hb_truncation_rtol(),
        )
    }

    /// Find an unforced periodic solution of a smooth lumped oscillator from
    /// its DC operating point. A PWL kick must have a return edge or an
    /// explicit final plateau. Its last value is held for the solve. The returned
    /// series has zero probe excitation and a real positive probe fundamental.
    /// Acceptance requires positive tuned conductance and clamped susceptance slopes and physical
    /// residuals through Nyquist on a coprime 2N+1 grid. The limit is the same
    /// RELTOL / 10 within 1e-6 through 1e-4 as for driven HB (default 1e-5).
    /// Check DC separately and compare AC against each row's largest retained AC
    /// scale. Warn when a retained harmonic exceeds tolerance on its own scale.
    pub fn harmonic_balance_auto(&self, options: AutoHb) -> Result<HarmonicBalance> {
        self.harmonic_balance_auto_counted(options).map(|v| v.0)
    }

    /// Also report all Newton corrections attempted across orders and amplitudes.
    pub fn harmonic_balance_auto_counted(
        &self,
        options: AutoHb,
    ) -> Result<(HarmonicBalance, usize)> {
        self.solve_auto(options, None, None)
    }

    /// Require one starting mode, at the resonance nearest the requested
    /// nominal frequency. A passive target cannot be replaced by a spur.
    pub fn harmonic_balance_auto_mode(
        &self,
        options: AutoHb,
        nominal_hz: f64,
    ) -> Result<HarmonicBalance> {
        self.solve_auto(options, Some(nominal_hz), None)
            .map(|v| v.0)
    }

    /// Retry an unstable primary orbit from stable startup. Keep the nominal
    /// target for the resonance scan and compare the two verified HB frequencies.
    pub fn harmonic_balance_auto_from_shooting(
        &self,
        options: AutoHb,
        nominal_hz: f64,
        primary: &HarmonicBalance,
        shot: &crate::floquet::AutonomousOrbit,
    ) -> Result<HarmonicBalance> {
        shot.require_stable()?;
        let (orbit, _) = self.solve_auto(options, Some(nominal_hz), Some(shot))?;
        // Two saturated branches can share a single small-signal resonance.
        // The shooting period seeds Newton but cannot select a farther mode.
        if (orbit.frequency_hz - nominal_hz).abs() > (primary.frequency_hz - nominal_hz).abs() {
            return Err(AutoHbDiagnostic::WrongMode.error("startup reached a different HB mode"));
        }
        Ok(orbit)
    }

    fn solve_auto(
        &self,
        options: AutoHb,
        target: Option<f64>,
        shot: Option<&crate::floquet::AutonomousOrbit>,
    ) -> Result<(HarmonicBalance, usize)> {
        if target.is_some_and(|hz| !(hz > 0. && (TAU * hz).is_finite())) {
            return Err(HbInputDiagnostic::InvalidFrequency.error("invalid nominal frequency"));
        }
        let (orbit, steps) = self.solve_auto_full(options, target, shot)?;
        Ok((self.project_auto(orbit, options.harmonics), steps))
    }

    fn solve_auto_full(
        &self,
        options: AutoHb,
        target: Option<f64>,
        shot: Option<&crate::floquet::AutonomousOrbit>,
    ) -> Result<(HarmonicBalance, usize)> {
        let k = options.harmonics;
        let samples = collocation_size(k)?;
        let (lo, hi) = options.frequency_band_hz;
        let band = (lo * TAU, hi * TAU);
        if !(lo > 0. && band.0 < band.1 && (band.1 * samples as f64).is_finite()) {
            return Err(HbInputDiagnostic::InvalidFrequency.error(format!(
                "invalid autonomous HB frequency band ({lo}, {hi}) Hz, expected finite 0 < lo < hi within grid range"
            )));
        }
        if !(options.initial_amplitude.is_finite() && options.initial_amplitude * 0.5 > 0.) {
            return Err(error("invalid autonomous HB initial amplitude"));
        }
        let bias = self.autonomous_bias()?;
        let (p, n) = options.probe;
        let (p, n) = (self.residual_row(p), self.residual_row(n));
        self.check_auto_probe(p, n)?;
        for (name, source) in &self.core.named_sources {
            if !matches!(self.core.sources[source.index].2, Source::Dc(_)) {
                let _ = writeln!(
                    std::io::stderr(),
                    "autonomous HB: holding {name} at terminal DC bias {:e}",
                    bias[source.index]
                );
            }
        }
        let (circuit, dc, dc_drive) = self.hb_bias(bias)?;
        let jac = circuit.transient_jacobians(0., &dc)?;
        stability::check_jacobian(&jac)?;
        let probe = Probe::new(self, p, n, &jac);
        // Through the last intermediate order, preserve the rounding of
        // already convergent amplitude ladders (including phase noise).
        // Larger bases start with the fundamental to limit Krylov work.
        let first = if k <= 7 { k } else { 1 };
        let mut blocks = Blocks::with_probe(&jac.0, first + 1, Some(probe))?;
        let retry_peer = |shape: &[Z], original, spent| {
            if n == GROUND && !is_fatal_osdi_error(&original) {
                let peer = self
                    .core
                    .names
                    .iter()
                    .filter(|&(_, &v)| {
                        v != p
                            && self.auto_voltage(v)
                            && shape.get(v.0).is_some_and(|z| z.abs() > 1e-8)
                    })
                    .max_by(|a, b| shape[a.1 .0].abs().total_cmp(&shape[b.1 .0].abs()));
                if let Some((name, &other)) = peer {
                    let retry = self.solve_auto_full(
                        AutoHb {
                            probe: (p, other),
                            ..options
                        },
                        target,
                        shot,
                    );
                    // A resolved starting mode with an excessive tail is
                    // a failed solve, even if the original port was passive.
                    let (mut orbit, count) = match retry {
                        Err(e) if truncated(&e) || is_fatal_osdi_error(&e) => return Err(e),
                        Err(_) => return Err(original),
                        Ok(solution) => solution,
                    };
                    let z = orbit.harmonics[1][p.0];
                    if z.abs() > 0. {
                        // A small differential tail need not imply a
                        // small tail on the requested single-ended node.
                        probe.check_tail(
                            &orbit.harmonics,
                            k,
                            z.abs(),
                            self.hb_truncation_rtol(),
                        )?;
                        orbit.harmonics = shifted_harmonics(&orbit.harmonics, -z.im.atan2(z.re));
                        orbit.harmonics[1][p.0] = Z::new(z.abs(), 0.);
                        let _ =
                            writeln!(std::io::stderr(), "autonomous HB: differential peer {name}");
                        return Ok((orbit, count + spent));
                    }
                }
            }
            Err(original)
        };
        let mut seeds = probe.seeds(&jac, band, &mut blocks, target.is_none())?;
        if let Some(target) = target {
            let distance = |s: &Seed| (s.omega - TAU * target).abs();
            let active = seeds.iter().filter(|s| s.g < 0.).count();
            if active > 1
                || (active == 1
                    && seeds
                        .iter()
                        .min_by(|a, b| distance(a).total_cmp(&distance(b)))
                        .is_some_and(|s| s.g >= 0.))
            {
                return Err(AutoHbDiagnostic::WrongMode.error("competing autonomous HB resonances"));
            }
            if seeds.is_empty()
                && probe
                    .seeds(&jac, (band.0 / 4., band.1 * 4.), &mut blocks, true)?
                    .iter()
                    .any(|s| s.g < 0.)
            {
                return Err(
                    AutoHbDiagnostic::WrongMode.error("active resonance outside requested band")
                );
            }
        }
        let Some(index) = seeds.iter().position(|s| s.g < 0.) else {
            if probe.row != probe.p && seeds.is_empty() {
                let mut name = self.diagnostic_row_name(p.0);
                if n != GROUND {
                    name.push_str(&format!(",{}", self.diagnostic_row_name(n.0)));
                }
                return Err(AutoHbDiagnostic::NoStart.error(&format!(
                    "no in-band resonance at ideal voltage probe v({name}). Try a feedback node without an ideal voltage source"
                )));
            }
            let err = AutoHbDiagnostic::NoStart
                .error("no negative-conductance DC probe susceptance zero in the frequency band");
            if target.is_none() {
                if let Some(passive) = seeds.last() {
                    return retry_peer(&passive.shape, err, 0);
                }
            }
            return Err(err);
        };
        let seed = seeds.swap_remove(index);
        let zeros = fixed_zeros(&circuit, probe, &jac, &dc_drive, &blocks.pattern);
        let system = System {
            drive_bin: 1,
            load: None,
            workers: circuit.into_phase_workers(samples)?,
            n: samples,
            omega: seed.omega,
            dc_drive,
            drive: vec![vec![Z::default(); dc.len()]],
            waves: vec![vec![]; k + 1],
        };
        let mut oscillator = Oscillator {
            dc_open: system.dc_open_currents(&HbDevices::new(&system.workers[0])),
            system,
            seed,
            probe,
            band,
            zeros,
        };
        if let Some(shot) = shot {
            let orbit = oscillator.refine_shooting(shot, &mut blocks)?;
            self.check_lumped_band(orbit.frequency_hz, k as f64 * orbit.frequency_hz)?;
            return Ok((orbit, blocks.linear_solves));
        }
        let half = 0.5 * options.initial_amplitude;
        let mut workspace = OscillatorWorkspace::default();
        let (x, stage) =
            match oscillator.orbit(dc.clone(), first, half, &mut blocks, &mut workspace) {
                Err(e) if k > 1 && !is_fatal_osdi_error(&e) => {
                    let retry = if first == 1 { k } else { 1 };
                    blocks.factors.truncate(retry + 1);
                    blocks.extend(retry)?;
                    workspace = OscillatorWorkspace::default();
                    oscillator.orbit(dc, retry, half, &mut blocks, &mut workspace)
                }
                result => result,
            }?;
        let orbit = match oscillator.certify(x, stage, &mut blocks, &mut workspace) {
            // Changing the probe cannot certify an excessive tail on
            // the user's selected output.
            Err(e) if truncated(&e) && !e.to_string().contains("probe voltage tail") => {
                return retry_peer(&oscillator.seed.shape, e, blocks.linear_solves)
            }
            other => other?,
        };
        self.check_lumped_band(orbit.frequency_hz, k as f64 * orbit.frequency_hz)?;
        Ok((orbit, blocks.linear_solves))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{adjoint::CellError, CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp};

    #[test]
    fn shooting_section_voltage_survives_cancellation_with_finite_span() -> Result<()> {
        let wave = [vec![-1e20, 1.], vec![1e20, 3.]];
        let seed = rising_seed(&wave, 0, 1.)?;
        assert_eq!(&*seed, &[1., 2.]);
        Ok(())
    }

    #[test]
    fn shooting_seed_crosses_the_seam_and_keeps_exact_sample_bits() -> Result<()> {
        let wave = [vec![1., 2.], vec![-1., 0.], vec![-0., -0.]];
        let seed = rising_seed(&wave, 0, 0.)?;
        assert!(seed.iter().all(|v| v.to_bits() == (-0_f64).to_bits()));
        assert_eq!(&*rising_seed(&wave, 0, 0.5)?, &[0.5, 1.]);
        assert!(rising_seed(&wave, 0, 1.).is_err());
        let large = [
            vec![-f64::MAX, f64::MAX, -0.],
            vec![f64::MAX, -f64::MAX, -0.],
        ];
        let seed = rising_seed(&large, 0, 1.)?;
        assert_eq!(seed[0], 1.);
        assert_eq!(seed[1], 0.);
        assert_eq!(seed[2].to_bits(), (-0_f64).to_bits());
        assert!(rising_seed(&[vec![0., f64::NAN], vec![1., 0.]], 0, 0.).is_err());
        Ok(())
    }

    #[test]
    fn differential_probe_between_ideal_voltage_sources_returns_an_error() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        b.voltage(p, GROUND, Source::Dc(1.));
        b.voltage(n, GROUND, Source::Dc(0.));
        let c = b.build()?;
        let result = c.harmonic_balance_auto(AutoHb {
            probe: (p, n),
            frequency_band_hz: (1., 2.),
            harmonics: 1,
            initial_amplitude: 0.01,
        });
        assert!(result.is_err());
        Ok(())
    }

    #[test]
    fn prepared_probe_clamp_preserves_csc_sum_order_and_clears_old_values() -> Result<()> {
        let mut g = Matrix::new(3);
        for i in 0..3 {
            for j in 0..3 {
                g.add(i, j, 1.);
            }
        }
        let words = |values: &[Z]| {
            values
                .iter()
                .flat_map(|v| [v.re.to_bits(), v.im.to_bits()])
                .collect::<Vec<_>>()
        };
        for n in [GROUND, Node(1)] {
            let probe = Probe::shunt(0, n);
            let pattern = probe.pattern(&g)?.pattern;
            let clamp = probe.prepare_clamp(&pattern);
            let mut minor = vec![Z::new(f64::NAN, 0.); 9];
            for last in [2., 3., 2.] {
                // Column-major. Merging the first two nodes in row-major
                // order would preserve the unit between cancelling terms.
                let a = [1e16, 1., 4., -1e16, last, 5., 6., 7., -0.].map(|v| Z::new(v, -0.));
                clamp.apply(a.into_iter(), &mut minor);
                let expected = if n == GROUND {
                    [1., 0., 0., 0., last, 5., 0., 7., 0.]
                } else {
                    [1., 0., 0., 0., last, 9., 0., 13., 0.]
                };
                assert_eq!(words(&minor), words(&expected.map(|v| Z::new(v, 0.))));
            }
        }
        Ok(())
    }

    #[test]
    fn probe_scan_buffer_reused_for_unclamped_dc_at_zero_ulp() -> Result<()> {
        // Equal shunts give Y for a grounded probe and Y/2 across the
        // pair. Put the terminals at opposite ends of the row partitions.
        let dim = 1281;
        let mut g = Matrix::new(dim);
        let mut c = Matrix::new(dim);
        for i in 0..dim {
            g.add(i, i, 2.);
            c.add(i, i, -0.25);
        }
        g.freeze();
        c.freeze();
        let samples = vec![(g, c); 128];
        let bits = |z: Z| [z.re.to_bits(), z.im.to_bits()];
        for n in [GROUND, Node(0)] {
            let probe = Probe::shunt(dim - 1, n);
            let run = |workers| -> Result<_> {
                let mut blocks = Blocks::with_probe(&samples[0].0, 2, Some(probe))?;
                blocks.mean = vec![(2., -0.25); dim];
                let mut x = vec![Z::default(); dim];
                let mut work = x.clone();
                for omega in [0., 8., 8., 0.] {
                    let y = probe.admittance(&samples[0], &mut blocks, omega, &mut x, &mut work)?;
                    let scale = if n == GROUND { 1. } else { 0.5 };
                    let expected = Z::new(2., 0. - 0.25 * omega) * scale;
                    assert_eq!(bits(y), bits(expected));
                    assert_eq!(x[probe.p].re, scale);
                    assert_eq!(x[0].re, scale - 1.);
                }
                let buffer = blocks.factors[0].values.as_ptr();
                assert_eq!(blocks.factors[0].minor.capacity(), 0);
                blocks.factor(workers, &samples, &[vec![], vec![]], |h| 8. * h as f64)?;
                let dc = &blocks.factors[0];
                assert_eq!(dc.values.as_ptr(), buffer);
                assert!(dc.values.iter().all(|&z| bits(z) == bits(Z::new(2., -0.))));
                let mut rhs = vec![vec![Z::new(-0., 1.); dim]; 2];
                rhs[0][probe.p] = Z::new(1., -0.);
                blocks.solve_into(&mut rhs, &mut work);
                assert_eq!(rhs[0][probe.p].re, 0.5);
                assert_eq!(rhs[1][probe.p].im, 1.);
                Ok(rhs.into_iter().flatten().map(bits).collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        Ok(())
    }

    #[test]
    fn clamped_factors_follow_frequency_and_match_fresh_solves() -> Result<()> {
        let run = |workers| -> Result<_> {
            let mut g = Matrix::new(2);
            g.add(0, 0, 2.);
            g.add(1, 1, 3.);
            let mut c = Matrix::new(2);
            c.add(1, 1, 0.25);
            let samples = [(g, c)];
            let probe = Probe::shunt(0, Node(1));
            let make = || Blocks::with_probe(&samples[0].0, 3, Some(probe));
            let mut blocks = make()?;
            let mut words = Vec::new();
            let mut minor = None;
            for (omega, calls) in [(2., 1), (2., 1), (3., 2), (2., 3)] {
                let frequency = |h| omega * h as f64;
                let waves = [vec![], vec![], vec![]];
                blocks.factor(workers, &samples, &waves, frequency)?;
                let fundamental = &blocks.factors[1];
                assert_eq!(blocks.factors[0].lu.stats().factor_calls, 1);
                assert_eq!(fundamental.lu.stats().factor_calls, calls);
                assert_eq!(
                    *minor.get_or_insert(fundamental.minor.as_ptr()),
                    fundamental.minor.as_ptr()
                );
                let mut fresh = make()?;
                fresh.factor(workers, &samples, &waves, frequency)?;
                let rhs = vec![vec![Z::new(-0., 0.), Z::new(1., -0.)]; 3];
                for (a, b) in blocks.solve(rhs.clone()).iter().zip(fresh.solve(rhs)) {
                    assert_eq!(a.to_bits(), b.to_bits());
                    words.push(a.to_bits());
                }
            }
            Ok(words)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn high_q_phase_noise_preserves_fresh_block_rounding() -> Result<()> {
        use crate::{NoiseCapability, PowerLaw};

        // Match the cubic current and product order of the schema v1 LC
        // oscillator. A lagged block can change the timing adjoint even
        // when the orbit passes the physical residual checks.
        struct Limiter {
            tank: Node,
            flicker: bool,
        }
        impl DeviceEval for Limiter {
            fn nodes(&self) -> &[Node] {
                std::slice::from_ref(&self.tank)
            }
            fn is_time_invariant(&self) -> bool {
                true
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn noise_capability(&self) -> NoiseCapability {
                if self.flicker {
                    NoiseCapability::Colored
                } else {
                    NoiseCapability::WhiteOnly
                }
            }
            fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
                Ok(vec![])
            }
            fn flicker_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, PowerLaw)>> {
                Ok(if self.flicker {
                    vec![(
                        self.tank,
                        GROUND,
                        PowerLaw {
                            pwr: 1e-18,
                            exp: 1.,
                        },
                    )]
                } else {
                    vec![]
                })
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                let v = p.x[0];
                let a = (4e-6 / 3.) * v;
                s.f[0] = -2e-6 * v + a * v * v;
                s.jf[0] = -2e-6 + ((a + a) * v + a * v);
                EvalFlags::default()
            }
        }
        for flicker in [false, true] {
            let mut b = CircuitBuilder::new();
            let tank = b.node("tank");
            // Raw SPICE stamps multiply the coefficient by its unit scale.
            b.inductor(tank, GROUND, 50. * 1e-9);
            b.capacitor(tank, GROUND, 200. * 1e-12);
            b.resistor(tank, GROUND, 1e6);
            b.device(Box::new(Limiter { tank, flicker }));
            let c = b.build()?;
            let cfg = AutoHb {
                probe: (tank, GROUND),
                frequency_band_hz: (0.9 * 50e6, 1.1 * 50e6),
                harmonics: 7,
                initial_amplitude: 0.02,
            };
            for workers in [1, 20] {
                c.set_osdi_workers(workers);
                let hb = c.harmonic_balance_auto(cfg)?;
                assert_eq!(hb.frequency_hz, 50329212.10370064);
                if flicker {
                    let noise = c.hb_auto_pnoise_at(&hb, 10.)?;
                    #[cfg(all(target_os = "linux", target_env = "gnu"))]
                    {
                        assert_eq!(noise.phase_psd, 1.1539611552448928e-10);
                        assert_eq!(noise.flicker_phase_psd, 6.291151492873172e-11);
                    }
                    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
                    {
                        assert!(
                            (noise.phase_psd / 1.1539611552448928e-10 - 1.).abs() < 1e-10,
                            "phase_psd={:e}",
                            noise.phase_psd
                        );
                        assert!(
                            (noise.flicker_phase_psd / 6.291151492873172e-11 - 1.).abs() < 1e-10,
                            "flicker_phase_psd={:e}",
                            noise.flicker_phase_psd
                        );
                    }
                } else {
                    let got_c = c.hb_auto_pnoise(&hb)?.c;
                    #[cfg(all(target_os = "linux", target_env = "gnu"))]
                    assert_eq!(got_c, 1.0360044900909876e-24);
                    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
                    assert!(
                        (got_c / 1.0360044900909876e-24 - 1.).abs() < 1e-10,
                        "got={got_c:e}"
                    );
                    // The gain squared overflows, but the projected white
                    // density keeps the final phase noise representable.
                    let reference = c.hb_auto_pnoise_at(&hb, 1.)?;
                    let low = c.hb_auto_pnoise_at(&hb, 1e-147)?;
                    assert!((low.phase_psd / reference.phase_psd / 1e294 - 1.).abs() < 1e-12);
                    assert_eq!(low.flicker_phase_psd.to_bits(), 0);
                }
            }
        }
        Ok(())
    }

    struct Cubic(Node, f64, f64);
    impl DeviceEval for Cubic {
        fn nodes(&self) -> &[Node] {
            std::slice::from_ref(&self.0)
        }
        fn is_time_invariant(&self) -> bool {
            true
        }
        fn has_nonlinear_resist(&self) -> bool {
            true
        }
        fn has_nonlinear_charge(&self) -> bool {
            false
        }
        fn noise_capability(&self) -> crate::NoiseCapability {
            crate::NoiseCapability::WhiteOnly
        }
        fn white_noise_sources(&self, _: &[f64]) -> Result<Vec<(Node, Node, f64)>> {
            Ok(vec![])
        }
        fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
            let v = p.x[0];
            let Self(_, linear, cubic) = *self;
            s.f[0] = linear * v + cubic * v * v * v;
            s.jf[0] = linear + 3. * cubic * v * v;
            EvalFlags::default()
        }
    }

    #[test]
    fn autonomous_lc_crosses_the_diode_depletion_knee() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        b.inductor(a, GROUND, 1e-9);
        b.capacitor(a, GROUND, 1e-12);
        b.resistor(a, GROUND, 300.);
        b.device(Box::new(Cubic(a, -0.01, 0.02)));
        b.diode_with_capacitance(
            a,
            GROUND,
            1e-18,
            0.02585,
            crate::DiodeCapacitance::new(1e-13, 0.8, 0.5, 0.5, 0.)?,
        );
        let c = b.build()?;
        let options = AutoHb {
            probe: (a, GROUND),
            frequency_band_hz: (4e9, 6e9),
            harmonics: 31,
            initial_amplitude: 0.02,
        };
        let low = AutoHb {
            harmonics: 7,
            ..options
        };
        assert!(truncated(&c.harmonic_balance_auto(low).unwrap_err()));
        c.set_osdi_workers(1);
        let orbit = c.harmonic_balance_auto(options)?;
        // Frequency and positive peak from an 80-period transient.
        assert!(
            (orbit.frequency_hz - 4.7705e9).abs() < 1e5,
            "{}",
            orbit.frequency_hz
        );
        let peak = synthesize(&orbit.harmonics, 4096)
            .iter()
            .map(|x| x[a.0])
            .fold(0., f64::max);
        assert!((peak - 0.6560).abs() < 1e-4, "{peak}");
        c.set_osdi_workers(4);
        assert!(stability::same_orbit(
            &orbit,
            &c.harmonic_balance_auto(options)?
        ));
        Ok(())
    }

    #[test]
    fn current_tuned_varactor_sensitivity_is_per_copy_at_one_and_twenty_workers() -> Result<()> {
        let solve = |value: f64, m: f64, workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let tank = b.node("tank");
            let tune = b.node("tune");
            b.named_current_scaled(
                "itune",
                GROUND,
                tune,
                crate::Source::Dc(value * m),
                Z::default(),
                m,
            )?;
            b.resistor(tune, GROUND, 50.);
            b.diode_with_capacitance(
                tank,
                tune,
                1e-14,
                0.025,
                crate::DiodeCapacitance::new(2e-12, 0.8, 0.5, 0.5, 0.)?,
            );
            b.inductor(tank, GROUND, 10e-9);
            b.capacitor(tank, GROUND, 9e-12);
            b.resistor(tank, GROUND, 1e3);
            b.device(Box::new(Cubic(tank, -0.0032, 0.002)));
            let c = b.build()?;
            c.set_osdi_workers(workers);
            let orbit = c.harmonic_balance_auto(AutoHb {
                probe: (tank, GROUND),
                frequency_band_hz: (450e6, 550e6),
                harmonics: 7,
                initial_amplitude: 0.05,
            })?;
            Ok((c, orbit))
        };
        let sensitivity = |value, m, workers| -> Result<_> {
            let (c, orbit) = solve(value, m, workers)?;
            let df = c.hb_auto_adjoint(&orbit)?.source_sensitivities["itune"];
            Ok([orbit.frequency_hz, df])
        };
        let [f, df] = sensitivity(0.04, 1., 1)?;
        let h = 5e-5;
        let slope = (solve(0.02 + h, 2., 1)?.1.frequency_hz
            - solve(0.02 - h, 2., 1)?.1.frequency_hz)
            / (2. * h);
        assert!(slope > 0. && (2. * df / slope - 1.).abs() < 1e-5);
        for workers in [1, 20] {
            assert_eq!(
                sensitivity(0.02, 2., workers)?.map(f64::to_bits),
                [f, 2. * df].map(f64::to_bits)
            );
        }
        Ok(())
    }

    #[test]
    fn floating_varactor_bias_has_sensitivity_and_phase_noise() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let tank = b.node("tank");
        let shifted = b.node("shifted");
        b.inductor(tank, GROUND, 10e-9);
        b.capacitor(tank, GROUND, 10e-12);
        b.resistor(tank, GROUND, 1e3);
        b.device(Box::new(Cubic(tank, -0.0032, 0.002)));
        b.named_voltage("vbias", shifted, tank, crate::Source::Dc(3.), Z::default())?;
        b.diode_with_capacitance(
            GROUND,
            shifted,
            1e-16,
            0.025,
            crate::DiodeCapacitance::new(4e-12, 0.8, 0.5, 0.5, 0.)?,
        );
        let c = b.build()?;
        let run = |workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let orbit = c.harmonic_balance_auto(AutoHb {
                probe: (tank, GROUND),
                frequency_band_hz: (420e6, 520e6),
                harmonics: 15,
                initial_amplitude: 0.05,
            })?;
            let df = c.hb_auto_adjoint(&orbit)?.source_sensitivities["vbias"];
            let noise = c.hb_auto_pnoise_at(&orbit, 1e5)?.phase_psd;
            assert!((orbit.frequency_hz - 462.179266e6).abs() < 1e3);
            assert!(df.is_finite() && df > 0.);
            assert!(noise.is_finite() && noise > 0.);
            Ok([orbit.frequency_hz, df, noise].map(f64::to_bits))
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    fn diode_tank() -> Result<(Circuit, Node)> {
        diode_tank_with_startup(None)
    }

    fn diode_tank_with_startup(kick: Option<Source>) -> Result<(Circuit, Node)> {
        let mut b = CircuitBuilder::new();
        let v = b.node("tank");
        b.capacitor(v, GROUND, 1e-9);
        b.inductor(v, GROUND, 1e-9);
        b.vccs(v, GROUND, v, GROUND, -1e-3);
        b.diode(v, GROUND, 1e-12, 0.025);
        b.diode(GROUND, v, 1e-12, 0.025);
        if let Some(source) = kick {
            b.current(GROUND, v, source);
        }
        Ok((b.build()?, v))
    }

    #[test]
    fn autonomous_hb_uses_the_terminal_kick_bias_for_orbit_and_adjoint() -> Result<()> {
        let (bare, v) = diode_tank()?;
        let options = AutoHb {
            probe: (v, GROUND),
            frequency_band_hz: (0.9e9 / TAU, 1.1e9 / TAU),
            harmonics: 31,
            initial_amplitude: 0.05,
        };
        let reference = bare.harmonic_balance_auto(options)?;
        let kick = Source::Pwl(vec![(0., 0.), (100e-12, 5e-3), (200e-12, 0.)]);
        let pulse = crate::PulseWaveform {
            lo: 0.,
            hi: 5e-3,
            delay: 0.,
            rise: 100e-12,
            width: 0.,
            fall: 100e-12,
            period: 1e-9,
        };
        let shot = pulse.single_shot()?;
        assert_eq!(shot.value(pulse.rise), pulse.hi);
        assert_eq!(shot.value(pulse.period + pulse.rise), pulse.lo);
        for source in [kick, shot] {
            let (circuit, _) = diode_tank_with_startup(Some(source))?;
            let orbit = circuit.harmonic_balance_auto(options)?;
            assert_eq!(orbit.frequency_hz, reference.frequency_hz);
            assert_eq!(orbit.harmonics, reference.harmonics);
        }
        let (driven, _) = diode_tank_with_startup(Some(Source::Pulse(pulse)))?;
        assert!(driven.autonomous_bias().is_err());

        // A nonzero final value also has to reach the adjoint residual check.
        let kick = Source::Pwl(vec![(0., 0.), (100e-12, -5e-3), (200e-12, 1e-4)]);
        let (biased, _) = diode_tank_with_startup(Some(kick))?;
        assert_eq!(biased.autonomous_bias()?, [1e-4]);
        let orbit = biased.harmonic_balance_auto(options)?;
        biased.hb_auto_adjoint(&orbit)?;
        Ok(())
    }

    #[test]
    fn autonomous_hb_single_shot_keeps_its_edges_for_transient_analysis() -> Result<()> {
        let c = crate::parse_netlist(
            "I1 0 p PWL(2 1 3 3 6 3 8 1)\nI2 0 p PWL(0 0 20 4 21 4)\nI3 0 p PULSE(2 2 0 1 1 3 10)\nR1 p 0 1",
        )?;
        assert_eq!(c.autonomous_bias()?, [1., 4., 2.]);
        let shot = crate::PulseWaveform {
            lo: 1.,
            hi: 3.,
            delay: 2.,
            rise: 1.,
            width: 3.,
            fall: 2.,
            period: 10.,
        }
        .single_shot()?;
        for pulse in [&c.core.sources[0].2, &shot] {
            assert_eq!(
                [0., 2.5, 5., 7., 8., 15.].map(|t| pulse.value(t)),
                [1., 2., 3., 2., 1., 1.]
            );
        }
        assert!(!c.autonomous_after(8.));
        assert!(c.autonomous_after(20.));
        Ok(())
    }

    #[test]
    fn autonomous_hb_requires_a_finite_end_to_excitation() -> Result<()> {
        for wave in [
            "PWL(0 0 1 1)",
            "PWL(0 0 1 1 2 2)",
            "PWL(0 1 1 1 2 0)",
            "PULSE(0 5m 0 100p 100p 0 1n)",
            "PULSE(0 5m 0 100p 100p 0 1)",
            "SIN(0 5m 1meg)",
            "PWL(0 0 100p 5m 200p 0) R=0",
            "EXP(0 5m 0 10p 100p 10p)",
        ] {
            let c = crate::parse_netlist(&format!("I1 0 p {wave}\nR1 p 0 1"))?;
            assert!(c.autonomous_bias().is_err(), "{wave}");
        }
        Ok(())
    }

    #[test]
    fn hb_kick_precedes_seeded_shooting_and_floquet() -> std::result::Result<(), CellError> {
        let end = 110e-12;
        let kick = Source::Pwl(vec![(0., 0.), (10e-12, 1e-3), (100e-12, 1e-3), (end, 0.)]);
        check_seeded_startup(kick, end, None)
    }

    #[test]
    fn seeded_shooting_starts_after_a_single_pulse() -> std::result::Result<(), CellError> {
        let pulse = crate::PulseWaveform {
            lo: 0.,
            hi: 1e-3,
            delay: 0.,
            rise: 10e-12,
            width: 80e-12,
            fall: 10e-12,
            period: 1e-9,
        };
        check_seeded_startup(pulse.single_shot()?, 100e-12, None)
    }

    #[test]
    fn seeded_shooting_holds_the_final_supply_voltage() -> std::result::Result<(), CellError> {
        let end = 200e-12;
        let ramp = Source::Pwl(vec![(0., 0.), (100e-12, 1.2), (end, 1.2)]);
        check_seeded_startup(ramp, end, Some(1.2))
    }

    fn check_seeded_startup(
        source: Source,
        end: f64,
        supply_voltage: Option<f64>,
    ) -> std::result::Result<(), CellError> {
        use crate::floquet::{
            AutonomousOrbit, AutonomousShooting, Boundary, PeriodicOrbit, Shooting, WarmStart,
        };
        let mut b = CircuitBuilder::new();
        let v = b.node("tank");
        b.inductor(v, GROUND, 10e-9);
        b.capacitor(v, GROUND, 10e-12);
        let rail = if supply_voltage.is_some() {
            let rail = b.node("vdd");
            b.voltage(rail, GROUND, source);
            rail
        } else {
            b.current(GROUND, v, source);
            GROUND
        };
        b.resistor(v, rail, 200.);
        b.device(Box::new(Cubic(v, -0.01, 0.003)));
        let circuit = b.build()?;
        let hb = circuit.harmonic_balance_auto(AutoHb {
            probe: (v, GROUND),
            frequency_band_hz: (4e8, 6e8),
            harmonics: 9,
            initial_amplitude: 0.1,
        })?;
        let period = hb.frequency_hz.recip();
        let seed = rising_seed(&synthesize(&hb.harmonics, 1024), v.0, 0.5)?;
        let cfg = AutonomousShooting {
            shooting: Shooting {
                period,
                max_newton: 12,
                atol: 1e-12,
                rtol: 1e-7,
            },
            probe: v,
            v_cross: seed[v.0],
            min_swing: 0.5,
            intervals: 512,
            mesh_rtol: 1e-3,
        };
        let run = |osdi_workers| -> std::result::Result<_, CellError> {
            let config = Config {
                method: crate::Method::TrBdf2,
                adaptive: false,
                initial_step: period / 1024.,
                max_step: period / 1024.,
                osdi_workers,
                ..Default::default()
            };
            let mut sim = Simulator::new(circuit.clone(), config, vec![], true)?;
            assert!(AutonomousOrbit::shoot(&sim, cfg).is_err());
            sim.x = seed.clone();
            let shot = AutonomousOrbit::shoot(&sim, cfg)?;
            assert_eq!(sim.time, 0.);
            assert_eq!(sim.x, seed);
            assert!((shot.period / period - 1.).abs() < 3e-6);
            let (start, x) = shot.samples().next().unwrap();
            assert_eq!(start, end);
            if let Some(voltage) = supply_voltage {
                assert!(shot.samples().all(|(_, x)| x[rail.0] == voltage));
            }
            // A valid orbit seed cannot turn a running sine into a startup source.
            let sine = crate::AnalyticWaveform::parse("sin", &[0., 1e-3, 1e9], 1e-12, period)?;
            let mut driven = Simulator::new(circuit.clone(), sim.config.clone(), vec![], true)?;
            driven.x = seed.clone();
            driven.circuit.add_test_tone(v, Source::Analytic(sine));
            let err = AutonomousOrbit::shoot(&driven, cfg).unwrap_err();
            assert!(err.to_string().contains("requires unforced"), "{err}");
            let h = shot.period / 1024.;
            sim.config.initial_step = h;
            sim.config.max_step = h + 2048. * f64::EPSILON * shot.period;
            let mut replay = Simulator::new(circuit.clone(), sim.config, vec![], true)?;
            replay.x = x.into();
            let orbit = PeriodicOrbit::settle(
                &mut replay,
                WarmStart {
                    period: shot.period,
                    max_periods: 2,
                    atol: 1e-8,
                    rtol: 1e-6,
                },
            )?;
            assert_eq!(orbit.samples().next().unwrap().0, end);
            let map = orbit.monodromy(Boundary::Periodic)?;
            let mu = map.top_multipliers(map.dimension())?;
            assert!((mu[0].re - 1.).abs() < 1e-5 && mu[1].abs() < 0.9);
            let mut bits = vec![
                shot.period.to_bits(),
                shot.closure_error.to_bits(),
                orbit.closure_error.to_bits(),
            ];
            for m in mu {
                bits.extend([m.re.to_bits(), m.im.to_bits()]);
            }
            for (t, x) in shot.samples().chain(orbit.samples()) {
                bits.push(t.to_bits());
                bits.extend(x.iter().map(|v| v.to_bits()));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(4)?);
        Ok(())
    }

    #[test]
    fn autonomous_shooting_closes_from_hb_rising_section() -> Result<()> {
        use crate::floquet::{AutonomousOrbit, AutonomousShooting, Shooting};
        let run = |osdi_workers| -> Result<_> {
            let (circuit, probe) = diode_tank()?;
            let mut sim = Simulator::new(
                circuit,
                Config {
                    osdi_workers,
                    ..Default::default()
                },
                vec![],
                false,
            )?;
            let cfg = AutonomousShooting {
                shooting: Shooting {
                    period: TAU / 1e9,
                    max_newton: 8,
                    atol: 1e-10,
                    rtol: 1e-8,
                },
                probe,
                v_cross: -0.,
                min_swing: 0.5,
                intervals: 96,
                mesh_rtol: 0.001,
            };
            let (seed, period) = sim.circuit.hb_shooting_seed(sim.time, cfg)?;
            assert!((seed[probe.0] - cfg.v_cross).abs() < cfg.shooting.atol);
            sim.x = seed;
            let orbit = AutonomousOrbit::shoot(&sim, cfg)?;
            assert!(orbit.closure_error <= 1.);
            assert!((orbit.period / period - 1.).abs() < cfg.mesh_rtol);
            let noise = orbit.phase_noise_at(1.)?;
            assert!(noise.phase_psd > 0.);
            Ok(sim
                .x
                .iter()
                .copied()
                .chain([
                    period,
                    orbit.period,
                    orbit.closure_error,
                    noise.phase_psd,
                    noise.l_dbc_per_hz,
                ])
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn diode_frequency_pulling_outside_band_is_bounded() -> Result<()> {
        let (circuit, v) = diode_tank()?;
        // Include the small-signal resonance but exclude the large-signal one.
        let options = AutoHb {
            probe: (v, GROUND),
            frequency_band_hz: ((1e9 - 0.1) / TAU, (1e9 + 0.1) / TAU),
            harmonics: 31,
            initial_amplitude: 0.5,
        };
        let run = |workers| {
            circuit.set_osdi_workers(workers);
            circuit.harmonic_balance_auto(options).unwrap_err()
        };
        let err = run(1);
        assert_eq!(err, run(20));
        assert!(err.to_string().contains("frequency left the search band"));
        let d = HbNewtonDiagnostic::from_error(&err).unwrap();
        assert_eq!(d.reason, HbNewtonFailure::LineSearch);
        assert!(d.residual_norm.is_finite() && d.residual_norm > 0.);
        assert_eq!(d.trial_norm, None);
        assert_eq!(d.damping, 1. / 4096.);
        Ok(())
    }

    fn check_tank_replay(circuit: Circuit, probe: (Node, Node)) -> Result<f64> {
        let (p, n) = probe;
        let options = AutoHb {
            probe,
            frequency_band_hz: (0.9e9 / TAU, 1.1e9 / TAU),
            harmonics: 31,
            initial_amplitude: 0.05,
        };
        circuit.set_osdi_workers(1);
        let (serial, steps) = circuit.harmonic_balance_auto_counted(options)?;
        assert!((serial.frequency_hz * TAU / 1e9 - 1.).abs() < 1e-3);
        assert!(serial.harmonics[3][p.0].abs() > 1e-7);
        circuit.set_osdi_workers(20);
        let (parallel, other_steps) = circuit.harmonic_balance_auto_counted(options)?;
        assert_eq!(steps, other_steps);
        assert_eq!(
            serial.frequency_hz.to_bits(),
            parallel.frequency_hz.to_bits()
        );
        let bits = |h: &HarmonicBalance| {
            h.harmonics
                .iter()
                .flatten()
                .map(|z| [z.re.to_bits(), z.im.to_bits()])
                .collect::<Vec<_>>()
        };
        assert_eq!(bits(&serial), bits(&parallel));
        let fundamental = &serial.harmonics[1];
        Ok(2. * (fundamental[p.0] - fundamental.get(n.0).copied().unwrap_or_default()).re)
    }

    #[test]
    fn antiparallel_diode_oscillator_replays_bit_exactly() -> Result<()> {
        let (circuit, v) = diode_tank()?;
        let peak = check_tank_replay(circuit, (v, GROUND))?;
        assert!((0.45..0.65).contains(&peak), "peak={peak}");
        Ok(())
    }

    #[test]
    fn cross_coupled_mos_oscillator_replays_bit_exactly() -> Result<()> {
        use crate::{Mos1, MosType};

        // The shared tail current limits the negative conductance as the
        // differential swing grows.
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let n = b.node("n");
        let rail = b.node("rail");
        let tail = b.node("tail");
        b.voltage(rail, GROUND, Source::Dc(1.5));
        b.current(tail, GROUND, Source::Dc(1e-4));
        b.resistor(p, n, 1. / 1.5e-4);
        for (d, g) in [(p, n), (n, p)] {
            b.capacitor(d, GROUND, 1e-9);
            b.inductor(d, rail, 1e-9);
            let mut m = Mos1::new(MosType::Nmos, d, g, tail, GROUND);
            m.lambda = 0.;
            b.mos1(m);
        }
        let peak = check_tank_replay(b.build()?, (p, n))?;
        assert!((0.2..0.5).contains(&peak), "peak={peak}");
        Ok(())
    }

    #[test]
    fn refined_mos_orbit_drives_adjoint_and_carrier_sidebands() -> Result<()> {
        let mut c = crate::parse_netlist(
            "Vdd vdd 0 DC 2
             It tail 0 DC 1m
             La vdd a 10n
             Lb vdd b 10n
             Ra vdd a 2k
             Rb vdd b 2k
             Ca a 0 1.6p
             Cb b 0 1.6p
             M1 a b tail 0 nm w=20u l=1u
             M2 b a tail 0 nm w=20u l=1u
             .model nm nmos(level=1 vto=0.5 kp=200u gamma=0.3 phi=0.7)",
        )?;
        let probe = (c.node("a").unwrap(), c.node("b").unwrap());
        let opts = AutoHb {
            probe,
            harmonics: 15,
            frequency_band_hz: (0.8e9, 1.6e9),
            initial_amplitude: 0.02,
        };
        // At K=15 the differential tail is 4.57e-5 of the fundamental.
        // K=31 resolves it at the default limit. Exercise the K=15
        // adjoint at an explicit spectral limit that admits its tail.
        let err = c.harmonic_balance_auto(opts).unwrap_err();
        assert!(err.to_string().contains("probe voltage tail"), "{err}");
        let fine = c.harmonic_balance_auto(AutoHb {
            harmonics: 31,
            ..opts
        })?;
        c.set_hb_truncation_rtol(1e-4)?;
        let orbit = c.harmonic_balance_auto(opts)?;
        assert!((orbit.frequency_hz / fine.frequency_hz - 1.).abs() < 1e-9);
        assert_eq!(orbit.harmonics.len(), opts.harmonics + 1);
        let adj = c.hb_auto_adjoint(&orbit)?;
        adj.check_frequency()?;
        assert_eq!(adj.harmonics.len(), orbit.harmonics.len());
        assert!(adj.mu.abs() <= 1e-9 && adj.normalization_error <= 1e-6);
        // Independent time-domain difference at 0.99 and 1.01 mA.
        let slope = adj.source_sensitivities["it"];
        assert!((slope / -4.346e7 - 1.).abs() < 1e-3, "{slope}");
        let fm = 1e5;
        let upper = c.hb_auto_pxf(&orbit, orbit.frequency_hz + fm, probe)?;
        let lower = c.hb_auto_pxf(&orbit, orbit.frequency_hz - fm, probe)?;
        assert_eq!(upper.points.len(), 2 * opts.harmonics + 1);
        assert_eq!(upper.sources[0], crate::XfSource::Current("it".into()));
        let y = orbit.resolved_carrier(probe).unwrap();
        let u = upper.points[opts.harmonics - 1].gains[0] / y;
        let l = (lower.points[opts.harmonics - 1].gains[0] / y).conj();
        let fm_pm = fm * (u - l).abs() * 0.5;
        assert!((fm_pm / slope.abs() - 1.).abs() < 1e-3, "{fm_pm}");

        // A modified projection cannot inherit the original certificate.
        let mut edited = orbit.clone();
        edited.harmonics[1][probe.0 .0].re += 0.1;
        assert!(c.hb_auto_adjoint(&edited).is_err());
        assert_eq!(c.hb_auto_adjoint(&orbit)?.harmonics, adj.harmonics);
        Ok(())
    }

    #[test]
    fn clamped_current_detects_negative_large_signal_susceptance_slope() -> Result<()> {
        // x=cos(theta), y=-sin(theta) is an exact orbit. The radial
        // conductance increases with amplitude but the reactive slope of
        // the clamped branch is negative (both storage terms are negative).
        struct Tank([Node; 2]);
        impl DeviceEval for Tank {
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn is_time_invariant(&self) -> bool {
                true
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                true
            }
            fn charge_conserving_terminals(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                let (x, y) = (p.x[0], p.x[1]);
                let g = 0.1 * (x * x + y * y - 1.);
                s.q.copy_from_slice(&[-x, -y]);
                s.jq.copy_from_slice(&[-1., 0., 0., -1.]);
                s.f.copy_from_slice(&[g * x + y, g * y - x]);
                s.jf.copy_from_slice(&[
                    g + 0.2 * x * x,
                    1. + 0.2 * x * y,
                    -1. + 0.2 * x * y,
                    g + 0.2 * y * y,
                ]);
                EvalFlags::default()
            }
        }
        let mut b = CircuitBuilder::new();
        let nodes = ["x", "y"].map(|name| b.node(name));
        b.device(Box::new(Tank(nodes)));
        let c = b.build()?;
        let probe = Probe::shunt(nodes[0].0, GROUND);
        let mut blocks =
            Blocks::with_probe(&c.transient_jacobians(0., &[0., 0.])?.0, 4, Some(probe))?;
        let mut orbit = vec![vec![Z::default(); 2]; 4];
        orbit[1] = vec![Z::new(0.5, 0.), Z::new(0., 0.5)];
        let n = collocation_size(3)?;
        let mut oscillator = Oscillator {
            dc_open: Vec::new(),
            system: System {
                drive_bin: 1,
                load: None,
                workers: vec![c],
                omega: 1.,
                n,
                dc_drive: vec![0.; 2],
                drive: vec![vec![Z::default(); 2]],
                waves: vec![vec![]; 4],
            },
            seed: Seed {
                omega: 1.,
                g: -0.1,
                slope: 1.,
                shape: vec![],
            },
            probe,
            band: (0.9, 1.1),
            zeros: vec![],
        };
        let mut workspace = OscillatorWorkspace::default();
        let stage = Stage::Free {
            lo: 0.25,
            hi: 1.,
            dg_dhalf: 1.,
        };
        let orbit = oscillator.newton(orbit, stage, &mut blocks, &mut workspace)?;
        let err = oscillator
            .check_kurokawa(&orbit, &mut blocks, &mut workspace)
            .unwrap_err();
        assert!(err.to_string().contains("susceptance slope"), "{err}");
        assert!(!refinement_stalled(&err));
        Ok(())
    }
}
