//! Autonomous lumped HB with a differential, fundamental-only current probe.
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
}

impl Probe {
    fn merged(self, i: usize) -> usize {
        if i == self.p {
            self.n.0
        } else {
            i
        }
    }

    // Union of the physical MNA pattern and the clamped differential minor.
    pub(super) fn pattern(self, g: &Matrix) -> Result<PatternMap> {
        let mut m = Matrix::new(g.dim());
        for i in 0..g.dim() {
            for &(j, _) in g.row(i) {
                m.add(i, j, 1.);
                let (r, c) = (self.merged(i), self.merged(j));
                if r < g.dim() && c < g.dim() {
                    m.add(r, c, 1.);
                }
            }
        }
        m.add(self.p, self.p, 1.);
        CscPattern::from_matrix(&m)
    }

    // At fixed differential voltage the two node perturbations coincide.
    // Sum their KCLs, merge their columns, and pivot on the freed probe slot.
    pub(super) fn clamp_into(self, pat: &CscPattern, a: &[Z], minor: &mut Vec<Z>) {
        minor.clear();
        minor.resize(a.len(), Z::default());
        let slot = |i, j: usize| {
            let start = pat.col_ptr[j];
            start
                + pat.row_idx[start..pat.col_ptr[j + 1]]
                    .binary_search(&i)
                    .unwrap()
        };
        for j in 0..pat.n {
            let c = self.merged(j);
            if c >= pat.n {
                continue;
            }
            for k in pat.col_ptr[j]..pat.col_ptr[j + 1] {
                let r = self.merged(pat.row_idx[k]);
                if r < pat.n {
                    minor[slot(r, c)] += a[k];
                }
            }
        }
        minor[slot(self.p, self.p)] = Z::new(1., 0.);
    }

    fn lift(self, fundamental: &mut [Z], half: f64) {
        fundamental[self.p] =
            fundamental.get(self.n.0).copied().unwrap_or_default() + Z::new(half, 0.);
    }

    fn combine(self, fundamental: &mut [Z]) {
        if self.n != GROUND {
            let pos = fundamental[self.p];
            fundamental[self.n.0] += pos;
        }
    }

    // Clamp Vp - Vn = 1 and recover the test current from the physical p row.
    // This solve remains regular at an open-circuit (zero-admittance) resonance.
    fn admittance(
        self,
        jac: &Jacobian,
        pat: &CscPattern,
        block: &mut HarmonicBlock,
        omega: f64,
        x: &mut [Z],
        work: &mut [Z],
    ) -> Result<Z> {
        let a = &mut block.values;
        a.clear();
        x.fill(Z::default());
        for j in 0..pat.n {
            for &i in &pat.row_idx[pat.col_ptr[j]..pat.col_ptr[j + 1]] {
                let value = Z::new(jac.0.get(i, j), omega * jac.1.get(i, j));
                a.push(value);
                if j == self.p {
                    x[i] -= value;
                }
            }
        }
        self.combine(x);
        x[self.p] = Z::default();
        self.clamp_into(pat, a, &mut block.minor);
        block.lu.factor_if_changed(&block.minor)?;
        block.lu.solve(x, work);
        self.lift(x, 1.);
        let mut y = Z::default();
        for (j, &v) in x.iter().enumerate() {
            y += Z::new(jac.0.get(self.p, j), omega * jac.1.get(self.p, j)) * v;
        }
        if !y.is_finite() || x.iter().any(|v| !v.is_finite()) {
            return Err(error("non-finite DC probe admittance"));
        }
        Ok(y)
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
        let direct = -rhs[self.p].im;
        self.combine(&mut rhs);
        rhs[self.p] = Z::default();
        lu.solve(&mut rhs, &mut vec![Z::default(); x.len()]);
        self.lift(&mut rhs, 0.);
        let mut slope = direct;
        for (j, v) in rhs.iter().enumerate() {
            slope += jac.0.get(self.p, j) * v.im + omega * jac.1.get(self.p, j) * v.re;
        }
        slope
    }

    fn seed(self, jac: &Jacobian, band: (f64, f64), blocks: &mut Blocks) -> Result<Seed> {
        let block = &mut blocks.factors[0];
        let mut shape = vec![Z::default(); blocks.pattern.n];
        let mut work = vec![Z::default(); blocks.pattern.n];
        let mut sample = |block: &mut HarmonicBlock, omega, shape: &mut [Z]| {
            self.admittance(jac, &blocks.pattern, block, omega, shape, &mut work)
        };
        let mut lo = band.0;
        let mut left = sample(block, lo, &mut shape)?;
        // Scan in log frequency, then bisect the susceptance, not the narrow
        // peak of |Z| (whose width shrinks as 1/Q).
        for i in 1..=80 {
            let hi = if i == 80 {
                band.1
            } else {
                (band.0.ln() + (band.1.ln() - band.0.ln()) * i as f64 / 80.).exp()
            };
            let right = sample(block, hi, &mut shape)?;
            if left.im <= 0. && right.im >= 0. {
                let (mut a, mut b) = (lo, hi);
                for _ in 0..55 {
                    let m = a + (b - a) * 0.5;
                    if m == a || m == b {
                        break;
                    }
                    if sample(block, m, &mut shape)?.im < 0. {
                        a = m
                    } else {
                        b = m
                    }
                }
                let omega = a + (b - a) * 0.5;
                let y = sample(block, omega, &mut shape)?;
                let slope = self.susceptance_slope(jac, &block.lu, omega, &shape);
                if y.re < 0. && slope.is_finite() && slope > 0. && y.im.abs() <= 1e-9 * slope {
                    return Ok(Seed {
                        omega,
                        g: y.re,
                        slope,
                        shape,
                    });
                }
            }
            lo = hi;
            left = right;
        }
        Err(error(
            "no negative-conductance DC probe susceptance zero in the frequency band",
        ))
    }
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

// The ladder, free solve and slope checks visit the same phase grid.
#[derive(Default)]
struct OscillatorWorkspace {
    linear: HbGmresScratch,
    column: Spectrum,
    physical: Spectrum,
}

struct Oscillator {
    system: System,
    seed: Seed,
    probe: Probe,
    band: (f64, f64),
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

    // The summed row has no probe current. Equilibrate the remaining complex
    // current equation in conductance (or voltage) and log-frequency units.
    fn transform(&self, fundamental: &mut [Z], stage: Stage, current: f64) {
        self.probe.combine(fundamental);
        let z = &mut fundamental[self.probe.p];
        let (a, real_scale) = match stage {
            Stage::Ladder { half } => (half, -half),
            Stage::Free { lo, dg_dhalf, .. } => (lo, lo * dg_dhalf),
        };
        z.re = (z.re - current) / real_scale;
        z.im /= a * self.seed.slope;
    }

    fn sample(
        &mut self,
        x: &[Vec<Z>],
        stage: Stage,
        mode: SampleMode,
        column: Option<&mut Spectrum>,
        grid: &mut PhaseGrid,
        physical: &mut Spectrum,
    ) -> Result<(Evaluation, bool)> {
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
        let current = match stage {
            Stage::Ladder { .. } => half * slot.re,
            Stage::Free { .. } => 0.,
        };
        if !current.is_finite() {
            return Err(error("non-finite probe current"));
        }
        // Test both physical KCLs before mixing/scaling the residual rows.
        e.residual[1][self.probe.p].re -= current;
        if self.probe.n != GROUND {
            e.residual[1][self.probe.n.0].re += current;
        }
        let converged = mode == SampleMode::Newton
            && scaled_peak(&e.residual, &e.scale, &e.roundoff, self.system.omega, 2e-13) <= 1.;
        self.transform(&mut e.residual[1], stage, 0.);
        Ok((e, converged))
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
        let mut guard = NewtonGuard::default();
        loop {
            let (e, done) = self.sample(
                &x,
                stage,
                SampleMode::Newton,
                Some(column),
                &mut scratch.matvec.grid,
                physical,
            )?;
            if done {
                return Ok(x);
            }
            guard.peak_voltage = Some(2. * self.half(&x, stage));
            // Frequency is a Newton unknown. Always check the current
            // clamped matrix, even on a decreasing residual.
            self.system.factor(blocks, &e.jacobians)?;
            scratch.precondition(blocks, e.residual);
            guard.begin(&scratch.rhs)?;
            blocks.linear_solves += 1;
            self.solve_step(blocks, stage, &e.jacobians, column, scratch)
                .map_err(|e| guard.linear_failure(e))?;
            x = scratch.backtrack(&mut guard, blocks, &x, |trial, grid| {
                let (next, _) =
                    self.sample(trial, stage, SampleMode::LineSearch, None, grid, physical)?;
                Ok(next.residual)
            })?;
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
        let mut x = orbit.to_vec();
        x[1][p].re = 0.;
        let mut direction = vec![vec![Z::default(); x[0].len()]; x.len()];
        let OscillatorWorkspace {
            linear: scratch,
            column,
            physical,
        } = workspace;
        resize_rows(column, x.len(), x[0].len());
        let (e, _) = self.sample(
            &x,
            stage,
            SampleMode::Newton,
            Some(column),
            &mut scratch.matvec.grid,
            physical,
        )?;
        self.system.factor(blocks, &e.jacobians)?;
        direction[1][p].re = -1.;
        let mut rhs = e.residual;
        self.system
            .product_into(&direction, &e.jacobians, &mut scratch.matvec.grid, &mut rhs);
        self.transform(&mut rhs[1], stage, 0.);
        scratch.precondition(blocks, rhs);
        self.solve_step(blocks, stage, &e.jacobians, column, scratch)?;
        let slope = scratch.matvec.input[1][p].re;
        if !slope.is_finite() || slope <= 0. {
            return Err(error("unresolved or unstable Kurokawa conductance slope"));
        }
        // At fixed probe voltage, inject a quadrature current A/2 * B.
        // In the scaled ladder equations a unit imaginary RHS corresponds
        // to B = seed.slope. All other harmonic voltages respond freely.
        direction[1][p] = Z::new(0., 1.);
        scratch.precondition(blocks, direction);
        self.solve_step(blocks, stage, &e.jacobians, column, scratch)?;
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
        scratch: &mut HbGmresScratch,
    ) -> Result<()> {
        // A high-Q motional branch loses significant digits in G + jωC.
        // Use inexact Newton corrections and test the full nonlinear residual.
        scratch.solve(blocks, 1e-6, 32, |v, grid, r| {
            let slot = v[1][self.probe.p];
            let (dv, di) = match stage {
                Stage::Ladder { half } => (0., half * slot.re),
                Stage::Free { .. } => (slot.re, 0.),
            };
            self.probe.lift(&mut v[1], dv);
            self.system.product_into(v, jacobians, grid, r);
            for (r, q) in r.iter_mut().flatten().zip(column.iter().flatten()) {
                *r += *q * slot.im;
            }
            self.transform(&mut r[1], stage, di);
        })
    }

    fn orbit(
        &mut self,
        dc: Vec<f64>,
        k: usize,
        mut half: f64,
        blocks: &mut Blocks,
    ) -> Result<HarmonicBalance> {
        let p = self.probe.p;
        let mut x = vec![vec![Z::default(); dc.len()]; k + 1];
        for (v, value) in x[0].iter_mut().zip(dc) {
            v.re = value
        }
        for (v, &shape) in x[1].iter_mut().zip(&self.seed.shape) {
            *v = shape * half
        }
        x[1][p] = Z::new(self.seed.g, 0.);
        let mut workspace = OscillatorWorkspace::default();
        x = self.newton(x, Stage::Ladder { half }, blocks, &mut workspace)?;
        if x[1][p].re >= 0. {
            return Err(error(
                "initial probe amplitude exceeds the negative-conductance region",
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
            let upper =
                match self.newton(trial, Stage::Ladder { half: next }, blocks, &mut workspace) {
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
                return self.finish((half, x), (next, upper), blocks, &mut workspace);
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
    ) -> Result<HarmonicBalance> {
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
                    self.check_kurokawa(&x, blocks, workspace)?;
                    return self.verify_orbit(&x, stage);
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

    fn verify_orbit(&self, x: &[Vec<Z>], stage: Stage) -> Result<HarmonicBalance> {
        let mut physical = Spectrum::new();
        self.physical_into(x, stage, &mut physical);
        let fundamental = &physical[1];
        let measured = fundamental[self.probe.p]
            - fundamental.get(self.probe.n.0).copied().unwrap_or_default();
        let half = self.half(x, stage);
        if (measured.re - half).abs() > 1e-8 * half || measured.re <= 0. {
            return Err(error("unresolved fundamental probe voltage"));
        }
        let n = 2 * self.system.n + 1;
        let e = self
            .system
            .evaluate_grid(&physical, 0., SampleMode::Verify, n, n / 2, None)?;
        let defect = scaled_peak(&e.residual, &e.scale, &e.roundoff, self.system.omega, 1e-6);
        if defect > 1. {
            return Err(error(format!(
                "autonomous harmonic truncation at K={} (scaled defect {defect:e})",
                x.len() - 1
            )));
        }
        Ok(HarmonicBalance {
            frequency_hz: self.system.omega / TAU,
            harmonics: physical,
            fft_size: self.system.n,
        })
    }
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
        for (_, _, source) in &mut Arc::make_mut(&mut c.core).sources {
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
        let p = cfg.probe.0;
        for (a, b) in wave.iter().zip(wave.iter().cycle().skip(1)) {
            if a[p] <= cfg.v_cross && b[p] > cfg.v_cross {
                let u = (cfg.v_cross - a[p]) / (b[p] - a[p]);
                let x = a.iter().zip(b).map(|(x, y)| x + u * (y - x)).collect();
                return Ok((x, orbit.frequency_hz.recip()));
            }
        }
        Err(error("HB seed misses shooting section"))
    }

    pub(super) fn autonomous_bias(&self) -> Result<Vec<f64>> {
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
        self.core
            .sources
            .iter()
            .map(|(_, _, s)| match s {
                Source::Dc(v) if v.is_finite() => Ok(*v),
                _ => Err(error("autonomous HB requires finite DC sources")),
            })
            .collect()
    }

    /// Find an unforced periodic solution of a smooth lumped oscillator from
    /// its DC operating point. All independent sources must be DC. The returned
    /// series has zero probe current and a real positive probe fundamental.
    /// Acceptance requires positive tuned conductance and clamped susceptance slopes and physical
    /// residuals through Nyquist on a coprime 2N+1 grid (relative tolerance 1e-6).
    pub fn harmonic_balance_auto(&self, options: AutoHb) -> Result<HarmonicBalance> {
        self.harmonic_balance_auto_counted(options).map(|v| v.0)
    }

    /// Also report all Newton corrections attempted across orders and amplitudes.
    pub fn harmonic_balance_auto_counted(
        &self,
        options: AutoHb,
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
        let voltage = |v: Node| self.core.current_rows.get(v.0) == Some(&false);
        if !voltage(p) || !(n == GROUND || voltage(n)) || p == n {
            return Err(error("invalid differential voltage probe"));
        }
        let probe = Probe { p: p.0, n };
        let (circuit, dc, dc_drive) = self.hb_bias(bias)?;
        let jac = circuit.transient_jacobians(0., &dc)?;
        // Through the last intermediate order, preserve the rounding of
        // already convergent amplitude ladders (including phase noise).
        // Larger bases start with the fundamental to limit Krylov work.
        let first = if k <= 7 { k } else { 1 };
        let mut blocks = Blocks::with_probe(&jac.0, first + 1, Some(probe))?;
        let seed = probe.seed(&jac, band, &mut blocks)?;
        let system = System {
            drive_bin: 1,
            load: None,
            workers: circuit.into_phase_workers(samples)?,
            n: samples,
            omega: seed.omega,
            dc_drive,
            drive: vec![Z::default(); dc.len()],
            waves: vec![vec![]; k + 1],
        };
        let mut oscillator = Oscillator {
            system,
            seed,
            probe,
            band,
        };
        let half = 0.5 * options.initial_amplitude;
        let orbit = match oscillator.orbit(dc.clone(), first, half, &mut blocks) {
            Err(e) if k > 1 && !is_fatal_osdi_error(&e) => {
                let retry = if first == 1 { k } else { 1 };
                blocks.factors.truncate(retry + 1);
                blocks.extend(retry)?;
                oscillator.orbit(dc, retry, half, &mut blocks)?
            }
            result => result?,
        };
        Ok((orbit, blocks.linear_solves))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp};

    #[test]
    fn clamped_factors_follow_frequency_and_match_fresh_solves() -> Result<()> {
        let run = |workers| -> Result<_> {
            let mut g = Matrix::new(2);
            g.add(0, 0, 2.);
            g.add(1, 1, 3.);
            let mut c = Matrix::new(2);
            c.add(1, 1, 0.25);
            let samples = [(g, c)];
            let probe = Probe { p: 0, n: Node(1) };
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
                    assert_eq!(noise.phase_psd, 1.1539611552448928e-10);
                    assert_eq!(noise.flicker_phase_psd, 6.291151492873172e-11);
                } else {
                    assert_eq!(c.hb_auto_pnoise(&hb)?.c, 1.0360044900909876e-24);
                }
            }
        }
        Ok(())
    }

    fn diode_tank() -> Result<(Circuit, Node)> {
        let mut b = CircuitBuilder::new();
        let v = b.node("tank");
        b.capacitor(v, GROUND, 1e-9);
        b.inductor(v, GROUND, 1e-9);
        b.vccs(v, GROUND, v, GROUND, -1e-3);
        b.diode(v, GROUND, 1e-12, 0.025);
        b.diode(GROUND, v, 1e-12, 0.025);
        Ok((b.build()?, v))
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
        let probe = Probe {
            p: nodes[0].0,
            n: GROUND,
        };
        let mut blocks =
            Blocks::with_probe(&c.transient_jacobians(0., &[0., 0.])?.0, 4, Some(probe))?;
        let mut orbit = vec![vec![Z::default(); 2]; 4];
        orbit[1] = vec![Z::new(0.5, 0.), Z::new(0., 0.5)];
        let n = collocation_size(3)?;
        let mut oscillator = Oscillator {
            system: System {
                drive_bin: 1,
                load: None,
                workers: vec![c],
                omega: 1.,
                n,
                dc_drive: vec![0.; 2],
                drive: vec![Z::default(); 2],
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
        };
        let err = oscillator
            .check_kurokawa(&orbit, &mut blocks, &mut OscillatorWorkspace::default())
            .unwrap_err();
        assert!(err.to_string().contains("susceptance slope"), "{err}");
        Ok(())
    }
}
