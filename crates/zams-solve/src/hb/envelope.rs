//! Slow-time BDF2 on the raw charges of the fast HB collocation grid.
use super::*;

#[path = "envelope_adaptive.rs"]
mod adaptive;
pub use adaptive::{EnvelopeOptions, EnvelopeTrace};

/// Work across the stationary initialization and all outer step attempts.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct EnvelopeWork {
    /// Accepted slow-time steps, excluding the initial stationary point.
    pub outer_steps: usize,
    /// Outer attempts discarded by the controller.
    pub rejected_steps: usize,
    /// HB Newton linear systems (one GMRES call each) plus direct linear HB solves.
    pub hb_linear_solves: usize,
}

type Samples = Vec<Vec<f64>>;
const NEWTON_RTOL: f64 = 1e-11;

pub(super) struct ChargeHistory {
    previous: Samples,
    // q[n-1] - q[n-2], at the very same carrier phases.
    difference: Samples,
}

impl ChargeHistory {
    pub(super) fn stationary(system: &System, x: &Spectrum, n: usize) -> Result<Self> {
        let previous = charge_samples(system, x, n)?;
        // The clamped resonator current is a spectral unknown only. Keep
        // both histories in physical charge coordinates at every phase.
        let difference = previous.iter().map(|q| vec![0.; q.len()]).collect();
        Ok(Self {
            previous,
            difference,
        })
    }

    pub(super) fn advance(&mut self, mut next: Samples) {
        self.advance_reusing(&mut next);
    }

    fn advance_reusing(&mut self, next: &mut Samples) {
        for ((difference, q), p) in self
            .difference
            .iter_mut()
            .zip(next.iter())
            .zip(&self.previous)
        {
            debug_assert_eq!(difference.len(), q.len());
            for ((d, &q), &p) in difference.iter_mut().zip(q).zip(p) {
                *d = q - p;
            }
        }
        std::mem::swap(&mut self.previous, next);
    }

    // Difference before Fourier analysis so even a very large stationary
    // charge drops out exactly. Keep the two terms separate for scaling.
    fn nonlinear_bdf(&self, grid: &mut PhaseGrid, row: usize) {
        // balance_samples has finished with both length-n transform buffers.
        let (delta, old) = (&mut grid.bins.f, &mut grid.bins.q);
        for (i, q) in grid.charge.iter().enumerate() {
            delta[i] = Z::new(q[row] - self.previous[i][row], 0.);
            old[i] = Z::new(self.difference[i][row], 0.);
        }
        fft(delta, false);
        fft(old, false);
    }
}

fn add_bdf_jacobian((g, c): &mut Jacobian, alpha: f64) -> Result<()> {
    for i in 0..c.dim() {
        for &(j, value) in c.row(i) {
            if value != 0. {
                *g.checked_entry_mut(i, j)
                    .ok_or_else(|| error("HB envelope charge slot outside flow pattern"))? +=
                    alpha * value;
            }
        }
    }
    Ok(())
}

pub(super) fn charge_samples(system: &System, x: &Spectrum, n: usize) -> Result<Samples> {
    let mut states = vec![vec![0.; system.workers[0].core.init.len()]; n];
    synthesize_into(x, &mut states, &mut vec![Z::default(); n]);
    let batches = sample_grid(&system.workers, &states, Vec::new(), |worker, s, batch| {
        batch.push(worker.charges(s)?);
        Ok(())
    })?;
    Ok(batches.into_iter().flatten().collect())
}

pub(super) struct Step<'a> {
    pub(super) driven: &'a DrivenSystem,
    pub(super) previous: &'a [Vec<Z>],
    pub(super) older: &'a [Vec<Z>],
    pub(super) last_carrier: &'a [Z],
    pub(super) history: &'a ChargeHistory,
    // Slow derivative = alpha * (q[n] - q[n-1]) - beta * (q[n-1] - q[n-2]).
    pub(super) alpha: f64,
    pub(super) beta: f64,
}

impl Step<'_> {
    fn solve_point(
        &self,
        gain: f64,
        blocks: &mut Blocks,
        scratch: &mut HbGmresScratch,
    ) -> Result<Spectrum> {
        let x = self.newton_into(self.previous.to_vec(), gain, blocks, scratch)?;
        // Once the carrier is off, the last digits of a decaying response
        // can survive in the spectrum but disappear in the biased samples.
        // Try an exact DC solution only at the voltage roundoff floor.
        // The full BDF residual must still close with the unchanged charge
        // history, and the independent grid checks the returned spectrum.
        let c = &self.driven.system.workers[0];
        if gain == 0.
            && self
                .driven
                .devices
                .nonlinear_inputs
                .iter()
                .any(|&j| x[1..].iter().any(|band| band[j] != Z::default()))
            && x[0].iter().enumerate().all(|(j, bias)| {
                c.source_branch(j)
                    || 2. * x[1..].iter().map(|b| b[j].abs()).sum::<f64>()
                        <= 32. * f64::EPSILON * bias.re.abs()
            })
        {
            let mut dc = x.clone();
            for band in &mut dc[1..] {
                band.fill(Z::default());
            }
            let mut grid = PhaseGrid::default();
            if self
                .newton_sample(&dc, gain, SampleMode::Newton, &mut grid)?
                .converged
            {
                scratch.matvec.grid.charge = grid.charge;
                return Ok(dc);
            }
        }
        Ok(x)
    }

    #[cfg(test)]
    fn evaluate(&self, x: &[Vec<Z>], gain: f64, mode: SampleMode) -> Result<(Evaluation, Samples)> {
        let mut grid = PhaseGrid::default();
        let e = self.evaluate_into(x, gain, mode, &mut grid)?;
        Ok((e, grid.charge))
    }

    fn evaluate_into(
        &self,
        x: &[Vec<Z>],
        gain: f64,
        mode: SampleMode,
        grid: &mut PhaseGrid,
    ) -> Result<Evaluation> {
        let n = self.history.previous.len();
        let highest = if mode == SampleMode::Verify {
            n / 2
        } else {
            x.len() - 1
        };
        let system = &self.driven.system;
        let mut samples = system.phase_samples(x, gain, mode, n, grid)?;
        for jacobian in &mut samples.jacobians {
            add_bdf_jacobian(jacobian, self.alpha)?;
        }
        let mut e = system.balance_samples(x, gain, highest, None, samples, grid)?;
        let dc = &mut grid.ac_magnitudes;
        dc.clear();
        dc.extend(
            x[0][..self.driven.devices.linear_rows.len()]
                .iter()
                .map(|v| v.re),
        );
        // An affine flow law may have a constant offset. Evaluate its DC
        // term at X0 alone so no projection of the carrier enters that bin.
        let (flow, _, _) = system.workers[0].terminal_balance(0., dc, DcTerms::CLEAN, true)?;
        let peaks = AcPeaks::new(&x[1..]);
        for (row, &linear) in self.driven.devices.linear_rows.iter().enumerate() {
            if linear {
                self.linear_balance(&mut e, row, x, gain, flow[row]);
                if mode != SampleMode::LineSearch {
                    // The DC flow may be the difference of nearly equal
                    // biased voltages. Keep its rounding allowance in DC
                    // alone, independent of even a tiny carrier.
                    let rtol = if mode == SampleMode::Verify {
                        system.workers[0].hb_truncation_rtol()
                    } else {
                        NEWTON_RTOL
                    };
                    let (g, c) = &self.driven.jacobian;
                    let magnitude = |m: &Matrix| {
                        m.row(row)
                            .iter()
                            .map(|&(j, a)| (a * x[0][j].re).abs())
                            .sum::<f64>()
                    };
                    e.scale[0][row] +=
                        (f64::EPSILON / rtol) * (magnitude(g) + self.alpha * magnitude(c));
                }
            } else {
                self.history.nonlinear_bdf(grid, row);
                for (h, r) in e.residual.iter_mut().enumerate() {
                    let a = grid.bins.f[h] * self.alpha;
                    let b = grid.bins.q[h] * self.beta;
                    r[row] += a - b;
                    if h < x.len() {
                        e.scale[h][row] += a.abs() + b.abs();
                    }
                }
                e.roundoff[row].0 += self.alpha * e.roundoff[row].1;
            }
            let peak = e.scale[1..x.len()]
                .iter()
                .map(|s| s[row])
                .fold(0., f64::max);
            e.scale[x.len()][row] = peak;
            if linear {
                let (g, c) = &self.driven.jacobian;
                let norm = |m: &Matrix| peaks.row_norm(m.row(row));
                let (flow, charge) = (norm(g) + self.alpha * norm(c), norm(c));
                e.roundoff[row] = (
                    32. * f64::EPSILON * peak.max(flow),
                    32. * f64::EPSILON * charge,
                );
            }
            // After turn-off, the source and its termination can both round
            // to zero. A control terminal can be marked nonlinear even if
            // its own equation is algebraic. Bound cancellation in that
            // row's units using the last driven fundamental. Keep storage
            // rows relative to the live BDF terms throughout ring-down.
            let (g, c) = &self.driven.jacobian;
            if gain == 0. && c.row(row).iter().all(|&(_, v)| v == 0.) {
                let active = g
                    .row(row)
                    .iter()
                    .map(|&(j, v)| (self.last_carrier[j] * v).abs())
                    .sum::<f64>();
                e.roundoff[row].0 = e.roundoff[row].0.max(32. * f64::EPSILON * active);
            }
        }
        if e.residual.iter().flatten().any(|r| !r.is_finite())
            || e.scale.iter().flatten().any(|s| !s.is_finite())
            || e.roundoff.iter().any(|(f, _)| !f.is_finite())
        {
            return Err(error("non-finite envelope balance"));
        }
        Ok(e)
    }

    fn verified_charge(&self, x: &[Vec<Z>], gain: f64, n: usize) -> Result<Samples> {
        let mut grid = PhaseGrid::default();
        self.verify_into(x, gain, n, &mut grid)?;
        Ok(grid.charge)
    }

    fn verify_into(&self, x: &[Vec<Z>], gain: f64, n: usize, grid: &mut PhaseGrid) -> Result<()> {
        let mut e = self.evaluate_into(x, gain, SampleMode::Verify, grid)?;
        let mut check = Verification::default();
        let circuit = &self.driven.system.workers[0];
        let defect = circuit.hb_truncation_defect(&mut check, &mut e, self.driven.system.omega);
        if defect > 1. {
            let k = x.len() - 1;
            return Err(error(format!(
                "HB envelope harmonic truncation at step {n}, K={k} (scaled defect {defect:e}), {}",
                circuit.hb_truncation_hint()
            )));
        }
        self.driven.check_nonlinear_inputs(x, &grid.states)?;
        check.warn(format_args!("HB envelope step {n}"));
        grid.residual = e.residual;
        grid.spare.scale = e.scale;
        grid.spare.roundoff = e.roundoff;
        Ok(())
    }

    fn linear_balance(&self, e: &mut Evaluation, row: usize, x: &[Vec<Z>], gain: f64, dc: f64) {
        let system = &self.driven.system;
        for (h, r) in e.residual.iter_mut().enumerate() {
            let Some(state) = x.get(h) else {
                r[row] = Z::default();
                continue;
            };
            let (mut value, mut scale) = if h == 0 {
                (Z::new(dc - system.dc_drive[row], 0.), e.scale[0][row])
            } else {
                let rhs = if h == 1 {
                    system.drive[0][row] * gain
                } else {
                    Z::default()
                };
                self.driven
                    .linear_balance(row, h as f64 * system.omega, state, (rhs, rhs.abs()))
            };
            for &(j, cap) in self.driven.jacobian.1.row(row) {
                let previous = self.previous[h][j];
                let a = ((state[j] - previous) * cap) * self.alpha;
                let b = ((previous - self.older[h][j]) * cap) * self.beta;
                value += a - b;
                scale += a.abs() + b.abs();
            }
            if system.load.is_some() {
                for &(i, j, y) in &system.waves[h] {
                    if i == row {
                        value += y * state[j];
                    }
                }
            }
            r[row] = value;
            e.scale[h][row] = e.scale[h][row].max(scale);
        }
    }
}

impl HbNewton for Step<'_> {
    type Gain = f64;

    fn ac_zeros(&self, gain: f64) -> Vec<usize> {
        // At turn-off the ideal carrier sources become DC rails. Only
        // homogeneous algebraic rows propagate zeros, so stored charge
        // can still drive ring-down through the BDF history.
        self.driven.ac_zeros(gain)
    }

    fn newton_sample(
        &self,
        x: &[Vec<Z>],
        gain: f64,
        mode: SampleMode,
        grid: &mut PhaseGrid,
    ) -> Result<NewtonSample> {
        let e = self.evaluate_into(x, gain, mode, grid)?;
        let converged = mode == SampleMode::Newton
            && scaled_peak(
                &e.residual,
                &e.scale,
                &e.roundoff,
                self.driven.system.omega,
                NEWTON_RTOL,
            ) <= 1.;
        grid.spare.scale = e.scale;
        grid.spare.roundoff = e.roundoff;
        Ok(NewtonSample {
            residual: e.residual,
            jacobians: e.jacobians,
            converged,
        })
    }

    fn product_into(
        &self,
        x: &[Vec<Z>],
        jacobians: &[Jacobian],
        grid: &mut PhaseGrid,
        result: &mut Spectrum,
    ) {
        self.driven.system.product_into(x, jacobians, grid, result)
    }

    fn factor(&self, blocks: &mut Blocks, jacobians: &[Jacobian]) -> Result<()> {
        self.driven.system.factor(blocks, jacobians)
    }
}

impl DrivenSystem {
    // Freeze slow time at each accepted state. The physical carrier
    // Jacobians exclude the artificial damping of the BDF companion.
    // Linear circuits keep the same poles as the checked initial point.
    fn envelope_point(
        &self,
        c: &Circuit,
        frequency_hz: f64,
        harmonics: Spectrum,
    ) -> Result<HarmonicBalance> {
        if self.system.workers[0].traits().nonlinear() {
            return self.checked_orbit(c, frequency_hz, harmonics);
        }
        Ok(HarmonicBalance {
            frequency_hz,
            harmonics,
            fft_size: self.system.n,
        })
    }
}

impl Circuit {
    /// Split a single-tone IQ drive into a circuit held at the SIN offsets
    /// and a peak phasor per equation. Use the same source signs, scaling
    /// and phases as the stationary HB solve, including port injections.
    pub fn hb_envelope_forcing(&self, f0: f64) -> Result<(Circuit, Vec<Z>)> {
        if self
            .core
            .sources
            .iter()
            .any(|(_, _, s)| !matches!(s, Source::Dc(_) | Source::Analytic(_)))
        {
            return Err(error("IQ envelope requires a single-tone SIN drive"));
        }
        let (bias, [mut drive]) = self.hb_drives([f0], [1])?;
        let mut peak = drive.remove(0);
        for z in &mut peak {
            *z = *z * 2.;
        }
        Ok((self.hb_biased_worker(bias)?, peak))
    }

    /// Check fast-time Floquet stability of a lumped envelope point computed
    /// by an external integrator, such as the complex I/Q solver.
    pub fn check_envelope_stability(&self, point: &HarmonicBalance) -> Result<()> {
        self.validate_lumped_envelope()?;
        let k = point.harmonics.len().saturating_sub(1);
        driven_grid(self.needs_fine_hb_grid(), point.frequency_hz, k, 1)?;
        if point.harmonics[0].iter().any(|z| z.im != 0.)
            || point
                .harmonics
                .iter()
                .any(|row| row.len() != self.core.init.len() || row.iter().any(|z| !z.is_finite()))
        {
            return Err(error("invalid HB envelope coefficients"));
        }
        stability::driven(self, point, &self.worker_clone()?)
    }

    /// RF circuit envelope on a uniform slow-time grid. Each entry of `gains`
    /// multiplies the SIN sources' carrier amplitudes, preserving their phases
    /// and DC offsets. Result `n` contains the normalized Fourier coefficients
    /// at slow time `n * dtau` (seconds), with a common carrier phase origin.
    ///
    /// The first point and prehistory are stationary at `gains[0]`. Subsequent
    /// points use implicit BDF2 on charge at each RF phase. Requires a lumped
    /// driven circuit and slow-grid Nyquist frequency at most `f0 / 4`.
    pub fn hb_envelope(
        &self,
        f0: f64,
        k: usize,
        dtau: f64,
        gains: &[f64],
    ) -> Result<Vec<HarmonicBalance>> {
        Ok(self.hb_envelope_with_work(f0, k, dtau, gains)?.0)
    }

    /// Uniform envelope with the same work accounting as the adaptive solver.
    pub fn hb_envelope_with_work(
        &self,
        f0: f64,
        k: usize,
        dtau: f64,
        gains: &[f64],
    ) -> Result<(Vec<HarmonicBalance>, EnvelopeWork)> {
        self.solve_envelope(f0, k, dtau, gains, self.hb_transient_control)
    }

    fn validate_lumped_envelope(&self) -> Result<()> {
        if !self.core.tlines.is_empty()
            || !self.core.delay_taps.is_empty()
            || !self.channels.is_empty()
        {
            return Err(error(
                "HB envelope does not support distributed or delay elements",
            ));
        }
        Ok(())
    }

    fn initial_envelope(
        &self,
        f0: f64,
        k: usize,
        gain: f64,
        unsupported: Option<&str>,
    ) -> Result<(DrivenSystem, HarmonicBalance, usize)> {
        let (mut driven, seed) = self.driven_hb(f0, k, unsupported)?;
        let carrier = driven.system.drive[0].clone();
        for z in &mut driven.system.drive[0] {
            *z = *z * gain;
        }
        let (initial, solves) = driven.stationary_counted(seed)?;
        let initial = driven.checked_orbit(self, f0, initial)?;
        driven.system.drive[0] = carrier;
        Ok((driven, initial, solves))
    }

    fn solve_envelope(
        &self,
        f0: f64,
        k: usize,
        dtau: f64,
        gains: &[f64],
        unsupported: Option<&str>,
    ) -> Result<(Vec<HarmonicBalance>, EnvelopeWork)> {
        self.validate_lumped_envelope()?;
        driven_grid(self.needs_fine_hb_grid(), f0, k, 1)?;
        let inv_two_dt = 0.5 / dtau;
        if !(dtau.is_finite() && dtau > 0. && inv_two_dt <= f0 / 4.) {
            return Err(error(
                "HB envelope requires finite dtau > 0 and 1/(2*dtau) <= f0/4",
            ));
        }
        if gains.is_empty() || gains.iter().any(|g| !g.is_finite()) {
            return Err(error(
                "HB envelope requires a nonempty sequence of finite drive gains",
            ));
        }
        let (driven, initial, solves) = self.initial_envelope(f0, k, gains[0], unsupported)?;
        let system = &driven.system;
        let mut history = ChargeHistory::stationary(system, &initial.harmonics, system.n)?;
        // Linear laws cannot generate omitted harmonics. For nonlinear laws
        // maintain separate history sampled on the independent verification grid.
        let mut check = if system.workers[0].traits().nonlinear() {
            Some(ChargeHistory::stationary(
                system,
                &initial.harmonics,
                verification_size(system.n, self.needs_fine_hb_grid()),
            )?)
        } else {
            None
        };
        let mut blocks = Blocks::new(&driven.jacobian.0, k + 1)?;
        let mut scratch = HbGmresScratch::default();
        let mut fine = PhaseGrid::default();
        let needs_history = driven.devices.linear_rows.contains(&false);
        let mut points = Vec::with_capacity(gains.len());
        points.push(initial);
        let mut last_active = 0;
        for (n, &gain) in gains.iter().enumerate().skip(1) {
            let step = Step {
                driven: &driven,
                previous: &points[n - 1].harmonics,
                last_carrier: &points[last_active].harmonics[1],
                older: &points[n.saturating_sub(2)].harmonics,
                history: &history,
                alpha: 3. * inv_two_dt,
                beta: inv_two_dt,
            };
            let x = step.solve_point(gain, &mut blocks, &mut scratch)?;
            if let Some(history) = &mut check {
                let verify = Step { history, ..step };
                verify.verify_into(&x, gain, n, &mut fine)?;
                history.advance_reusing(&mut fine.charge);
            }
            if system.workers[0].evolution.is_some() {
                // A live reduced transient can have a separate charge model.
                history.advance(charge_samples(system, &x, system.n)?);
            } else if needs_history {
                // The final Newton sample already holds the unlimited charges
                // at x in phase order. Linear rows use spectral history only.
                history.advance_reusing(&mut scratch.matvec.grid.charge);
            }
            points.push(driven.envelope_point(self, f0, x)?);
            if gain != 0. {
                last_active = n;
            }
        }
        let work = EnvelopeWork {
            outer_steps: points.len() - 1,
            hb_linear_solves: solves + blocks.linear_solves,
            rejected_steps: 0,
        };
        Ok((points, work))
    }
}

impl Simulator {
    /// Run [`Circuit::hb_envelope`] under this simulator's analysis controls.
    pub fn hb_envelope(
        &self,
        f0: f64,
        k: usize,
        dtau: f64,
        gains: &[f64],
    ) -> Result<Vec<HarmonicBalance>> {
        if !self.guards.is_empty() {
            return Err(error("HB envelope does not support guards"));
        }
        Ok(self
            .circuit
            .solve_envelope(f0, k, dtau, gains, self.config.hb_unsupported_control())?
            .0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AnalyticWaveform, CircuitBuilder, NonlinearCapacitor};

    #[test]
    fn envelope_feedback_matches_the_norton_bias() -> Result<()> {
        let run = |buffer: &str| -> Result<_> {
            let c = crate::parse_netlist(&format!(
                "Vcc vcc 0 5
                 Vin in 0 sin(0 20m 1meg)
                 Rs in s 50
                 Ci s b 100n
                 Rb vb b 3k
                 Q1 c b e q
                 Re e 0 330
                 Rc vcc c 2k
                 Cl c 0 20p
                 Vref ref 0 1
                 {buffer}
                 Cb vb 0 1n
                 .model q npn is=1e-15 bf=100 vaf=50 cje=1p cjc=0.5p tf=20p rb=50"
            ))?;
            let points = c.hb_envelope(1e6, 9, 4e-6, &[1., 1.25, 0.8])?;
            let output = c.node("c").unwrap().0;
            Ok(points
                .into_iter()
                .map(|p| p.harmonics[1][output])
                .collect::<Vec<_>>())
        };
        let expected = run("Gb 0 vb ref vb 1\nRo vb 0 1k")?;
        for (v, reference) in run("Eb x 0 ref vb 1000\nRo x vb 1k")?
            .into_iter()
            .zip(expected)
        {
            assert!((v - reference).abs() < 1e-10);
        }
        Ok(())
    }

    #[test]
    fn envelope_preserves_an_isolated_feedback_bias() -> Result<()> {
        let signal =
            "V1 in 0 sin(0 0.1 1meg)\nR1 in c 1k\nD1 c 0 dd\n.model dd d cjo=1p\nC1 c 0 100p";
        let buffer = "Vr vr 0 1\nEb x 0 vr vb 100\nRo x vb 1k\nCb vb 0 1n";
        let plain = crate::parse_netlist(signal)?;
        let biased = crate::parse_netlist(&format!("{signal}\n{buffer}"))?;
        let gains = [1., 1.25, 0.8];
        let reference = plain.hb_envelope(1e6, 9, 4e-6, &gains)?;
        let points = biased.hb_envelope(1e6, 9, 4e-6, &gains)?;
        let vb = biased.node("vb").unwrap().0;
        for (point, expected) in points.iter().zip(reference) {
            assert!((point.harmonics[0][vb].re - 100. / 101.).abs() < 1e-12);
            for (a, b) in point.harmonics.iter().zip(expected.harmonics) {
                assert!(
                    (a[biased.node("c").unwrap().0] - b[plain.node("c").unwrap().0]).abs() < 1e-12
                );
            }
        }
        Ok(())
    }

    #[test]
    fn clamped_arm_current_does_not_shift_charge_history_between_phases() -> Result<()> {
        let c = crate::parse_netlist("I1 0 x SIN(0 1 1)\nR1 x 0 1\nC1 x 0 1")?;
        let (driven, mut x) = c.driven_hb(1., 1, None)?;
        // The extra spectral coordinate carries arm current, never charge.
        for band in &mut x {
            band.push(Z::default());
        }
        let mut history = ChargeHistory::stationary(&driven.system, &x, 4)?;
        x[0][0].re = 4.;
        x[1][0] = Z::new(0.5, -1.);
        x[1][1].re = 7.;
        history.advance(charge_samples(&driven.system, &x, 4)?);
        // A 1 F capacitor sees 4 + cos(theta) + 2 sin(theta).
        assert_eq!(history.difference, [[5.], [6.], [3.], [2.]]);
        Ok(())
    }

    #[test]
    fn missing_envelope_charge_slot_is_an_error() {
        let mut g = Matrix::new(2);
        g.add(1, 1, 1.);
        g.freeze();
        let mut c = Matrix::new(2);
        c.add(1, 0, 1.);
        let err = add_bdf_jacobian(&mut (g, c), 1.).unwrap_err();
        assert!(err.to_string().contains("outside flow pattern"));
    }

    #[test]
    fn envelope_jacobian_matches_residual_directional_derivative() -> Result<()> {
        let mut b = CircuitBuilder::new();
        let a = b.node("a");
        let z = b.node("z");
        b.resistor(a, GROUND, 2.);
        b.resistor(z, GROUND, 5.);
        b.nonlinear_capacitor(NonlinearCapacitor::new(a, z, 0.8, 0.25));
        let source = AnalyticWaveform::parse("sin", &[0., 1., 1.], 0.01, 1.)?;
        b.current(GROUND, a, Source::Analytic(source));
        let (driven, mut x) = b.build()?.driven_hb(1., 2, None)?;
        let system = &driven.system;
        let history = ChargeHistory::stationary(system, &x, system.n)?;
        let initial = x.clone();
        let step = Step {
            driven: &driven,
            previous: &initial,
            last_carrier: &initial[1],
            older: &initial,
            history: &history,
            alpha: 0.75,
            beta: 0.25,
        };
        x[0][a.0] = Z::new(0.75, 0.);
        x[1][z.0] = Z::new(0.5, 0.2);
        let direction = unpack(&[0.3, 0.1, -0.5, 0.8, 0.2, 0.4, 0.1, -0.2, 0.6, 0.7], 2);
        let (at_x, _) = step.evaluate(&x, 1., SampleMode::Newton)?;
        let mut product = Spectrum::new();
        step.product_into(
            &direction,
            &at_x.jacobians,
            &mut PhaseGrid::default(),
            &mut product,
        );
        let product = pack(&product);
        let residual = |eps: f64| -> Result<Vec<f64>> {
            let mut trial = x.clone();
            for (v, &d) in trial.iter_mut().flatten().zip(direction.iter().flatten()) {
                *v += d * eps;
            }
            Ok(pack(
                &step
                    .evaluate(&trial, 1., SampleMode::LineSearch)?
                    .0
                    .residual,
            ))
        };
        let eps = 1e-5;
        for ((plus, minus), exact) in residual(eps)?.iter().zip(residual(-eps)?).zip(product) {
            let finite_difference = (plus - minus) / (2. * eps);
            assert!(
                (exact - finite_difference).abs() < 1e-8,
                "{exact} vs {finite_difference}"
            );
        }
        Ok(())
    }
}
