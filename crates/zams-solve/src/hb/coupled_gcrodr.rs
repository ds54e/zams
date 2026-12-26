//! Single-tone voltage sweep in fixed Fourier coordinates.
use super::*;
use crate::Node;
use std::collections::VecDeque;

#[derive(Clone, Copy, Debug)]
pub struct HbPowerSweepConfig {
    pub frequency_hz: f64,
    pub harmonics: usize,
    pub source: Node,
    pub output: Node,
    /// Relative Newton tolerance. May tighten the usual 1e-11.
    pub rtol: f64,
    /// Opt in to independent cold HB solves to measure the work ratio.
    pub measure_cold: bool,
}

/// Distortions are linear amplitude ratios to the output fundamental.
/// THD includes every retained harmonic above the fundamental.
#[derive(Debug)]
pub struct HbPowerPoint {
    pub input_v: f64,
    pub gain_db: f64,
    pub hd2: f64,
    pub hd3: f64,
    pub thd: f64,
    pub orbit: HarmonicBalance,
    pub work: Vec<KrylovWork>,
}

#[derive(Default, Debug)]
pub struct HbPowerSweepReport {
    pub points: Vec<super::HbPowerPoint>,
    /// First 1 dB drop from the initial gain, interpolating dB in peak volts.
    pub p1db_input_v: Option<f64>,
    /// Jacobian products including Ritz refreshes and linear residual checks.
    /// Nonlinear residual evaluations and block solves are separate work.
    pub matvecs: usize,
    /// Independent cold products, present only when requested.
    pub cold_matvecs: Option<usize>,
}

impl HbPowerSweepReport {
    /// Cold products per recycled product, including Ritz refresh and checks.
    pub fn matvec_reduction(&self) -> Option<f64> {
        let cold = self.cold_matvecs?;
        (self.matvecs != 0).then(|| cold as f64 / self.matvecs as f64)
    }

    fn predict(&self, seed: &Spectrum, input: f64) -> Spectrum {
        let Some((last, older)) = self.points.split_last() else {
            return seed.clone();
        };
        let mut x = last.orbit.harmonics.clone();
        if let Some(prev) = older.last() {
            let step = (input - last.input_v) / (last.input_v - prev.input_v);
            // Trust the secant for at most two previous drive increments.
            if !(0.0..=2.0).contains(&step) {
                return x;
            }
            let previous = prev.orbit.harmonics.iter().flatten();
            for (v, &u) in x.iter_mut().flatten().zip(previous) {
                *v += (*v - u) * step;
                if !v.is_finite() {
                    return last.orbit.harmonics.clone();
                }
            }
        }
        x
    }

    fn record(
        &mut self,
        input_v: f64,
        output: Node,
        orbit: HarmonicBalance,
        work: Vec<KrylovWork>,
    ) -> Result<()> {
        let mag = |band: &Vec<Z>| band[output.0].abs();
        let h = &orbit.harmonics;
        let fundamental = mag(&h[1]);
        let gain_db = 20. * (2. * fundamental / input_v).log10();
        let thd = h[2..].iter().map(mag).fold(0., f64::hypot) / fundamental;
        if !gain_db.is_finite() || !thd.is_finite() {
            return Err(error("invalid HB output fundamental or distortion"));
        }
        if let Some(prev) = self.points.last() {
            let target = self.points[0].gain_db - 1.;
            if self.p1db_input_v.is_none() && gain_db <= target {
                let t = (prev.gain_db - target) / (prev.gain_db - gain_db);
                self.p1db_input_v = Some(prev.input_v + (input_v - prev.input_v) * t);
            }
        }
        self.matvecs += products(&work);
        self.points.push(HbPowerPoint {
            input_v,
            gain_db,
            hd2: mag(&h[2]) / fundamental,
            hd3: mag(&h[3]) / fundamental,
            thd,
            orbit,
            work,
        });
        Ok(())
    }
}

fn products(work: &[KrylovWork]) -> usize {
    work.iter().map(|w| w.matvecs).sum()
}

pub(super) const RESTART: usize = 32;

// Keep at most one restart's worth of physical directions u and their
// already computed images c = J u, normalized so c has unit norm.
pub(super) struct SweepCorrections {
    pairs: VecDeque<(Vec<f64>, Vec<f64>)>,
    recycle: bool,
}

impl SweepCorrections {
    fn new(recycle: bool) -> Self {
        Self {
            pairs: VecDeque::new(),
            recycle,
        }
    }

    pub(super) fn remember(&mut self, direction: &[Vec<Z>], image: &[Vec<Z>]) {
        if !self.recycle {
            return;
        }
        let mut c = pack(image);
        let norm = newton::norm(&c);
        if !norm.is_finite() || norm == 0. {
            return;
        }
        let mut u = pack(direction);
        for z in u.iter_mut().chain(&mut c) {
            *z /= norm;
        }
        if u.iter().all(|z| z.is_finite()) {
            if self.pairs.len() == RESTART {
                self.pairs.pop_front();
            }
            self.pairs.push_back((u, c));
        }
    }

    // After a full Newton correction, try up to two chord steps with the
    // factored blocks. The images came from different Jacobians, so treat
    // the projection only as a proposal and resample the nonlinear system.
    pub(super) fn refine(
        &self,
        x: &mut Spectrum,
        e: &mut NewtonSample,
        blocks: &Blocks,
        grid: &mut PhaseGrid,
        sample: impl Fn(&[Vec<Z>], SampleMode, &mut PhaseGrid) -> Result<NewtonSample>,
    ) -> Result<()> {
        for _ in 0..2 {
            if e.converged {
                break;
            }
            let mut r = pack(&e.residual);
            let before = newton::norm(&r);
            if !before.is_finite() || before == 0. {
                break;
            }
            let mut trial = pack(x);
            // Successive projections, newest first. A second pass removes
            // components reintroduced by nonorthogonal images.
            for _ in 0..2 {
                for (u, c) in self.pairs.iter().rev() {
                    let t: f64 = r.iter().zip(c).map(|(a, b)| a * b).sum();
                    for (v, d) in trial.iter_mut().zip(u) {
                        *v -= t * d;
                    }
                    for (v, d) in r.iter_mut().zip(c) {
                        *v -= t * d;
                    }
                }
            }
            // Apply the same block inverse to whatever the projection left.
            let mut tail = unpack(&r, blocks.pattern.n);
            blocks.solve_into(&mut tail, &mut Vec::new());
            for (v, d) in trial.iter_mut().zip(pack(&tail)) {
                *v -= d;
            }
            if !trial.iter().all(|v| v.is_finite()) {
                break;
            }
            let trial = unpack(&trial, blocks.pattern.n);
            // Require at least a halving of the true residual for an
            // intermediate update. Only the usual HB tests can finish a point.
            match sample(&trial, SampleMode::Newton, grid) {
                Ok(next)
                    if next.converged || newton::norm(&pack(&next.residual)) < 0.5 * before =>
                {
                    *x = trial;
                    *e = next;
                }
                Err(err) if is_fatal_osdi_error(&err) => return Err(err),
                _ => break,
            }
        }
        Ok(())
    }
}

fn coupled(recycle: usize) -> HbKrylov {
    HbKrylov::GcroDr {
        bandwidth: 2,
        restart: RESTART,
        recycle,
    }
}

impl Circuit {
    /// Select a SIN voltage branch (from CircuitBuilder::voltage or Circuit::branch)
    /// and a single-ended voltage output. Use K >= 3 to resolve HD3.
    pub fn hb_power_sweep_config(f0: f64, k: usize, rf: Node, output: Node) -> HbPowerSweepConfig {
        HbPowerSweepConfig {
            frequency_hz: f0,
            harmonics: k,
            source: rf,
            output,
            rtol: 1e-11,
            measure_cold: false,
        }
    }

    /// Sweep strictly increasing peak volts, preserving DC, phase and other drives.
    /// Use the last verified spectrum when the step exceeds twice the previous
    /// increment or the secant prediction overflows. Carry a harmonic Ritz vector
    /// between drives and reuse recent Krylov products for checked chord steps.
    /// Set `measure_cold` to true to also run independent unrecycled coupled HB solves.
    pub fn run_hb_power_sweep_recycled(
        &self,
        amplitudes: &[f64],
        config: super::HbPowerSweepConfig,
    ) -> Result<super::HbPowerSweepReport> {
        self.run_hb_power_sweep(amplitudes, config, Some(SweepCorrections::new(true)))
    }

    fn run_hb_power_sweep(
        &self,
        amplitudes: &[f64],
        config: HbPowerSweepConfig,
        mut corrections: Option<SweepCorrections>,
    ) -> Result<HbPowerSweepReport> {
        let (f0, k) = (config.frequency_hz, config.harmonics);
        let (source, output) = (config.source, config.output);
        if amplitudes.is_empty()
            || amplitudes.iter().any(|&a| !a.is_finite() || a <= 0.)
            || amplitudes.windows(2).any(|w| w[0] >= w[1])
        {
            return Err(error("expected increasing positive finite HB amplitudes"));
        }
        if k < 3
            || !(config.rtol > 0. && config.rtol <= 1e-11)
            || self.core.current_rows.get(output.0) != Some(&false)
            || self.core.current_rows.get(source.0) != Some(&true)
        {
            return Err(error("invalid HB sweep order, tolerance or terminals"));
        }
        let sources = &self.core.sources;
        let unit = sources
            .iter()
            .find_map(|(p, n, s)| match s {
                Source::Analytic(w) if *p == source && *n == GROUND => {
                    w.hb_sin_parameters(f0)?.unit_tone
                }
                _ => None,
            })
            .ok_or_else(|| error("HB sweep requires a SIN voltage source at the fundamental"))?;
        let (mut driven, dc) = self.driven_hb(f0, k, self.hb_transient_control)?;
        let mut blocks = Blocks::new(&driven.jacobian.0, k + 1)?;
        let recycle = usize::from(corrections.as_ref().is_some_and(|s| s.recycle));
        blocks.krylov = Some((coupled(recycle), driven.system.omega));
        let mut scratch = HbGmresScratch::default();
        let mut solver = GcroDr::new(RESTART, recycle);
        let mut report = HbPowerSweepReport {
            cold_matvecs: config.measure_cold.then_some(0),
            ..Default::default()
        };
        for &input in amplitudes {
            let tone = unit * input;
            if !tone.is_finite() || tone == Z::default() {
                return Err(error("unrepresentable HB drive"));
            }
            driven.system.drive[0][source.0] = tone;
            let x = if self.traits().nonlinear() {
                let seed = report.predict(&dc, input);
                driven.newton_with(
                    seed,
                    &mut blocks,
                    &mut scratch,
                    Some(&mut solver),
                    corrections.as_mut(),
                    |x, mode, grid| driven.driven_sample(x, 1., mode, grid, config.rtol),
                )?
            } else {
                let mut x = dc.clone();
                driven.linear_drives(&mut blocks, &mut x)?;
                x
            };
            driven.verify(&x)?;
            let orbit = driven.checked_orbit(self, f0, x)?;
            if let Some(total) = &mut report.cold_matvecs {
                let (cold, _, history) = driven.stationary(dc.clone(), Some(coupled(0)))?;
                driven.checked_orbit(self, f0, cold)?;
                *total += products(&history);
            }
            report.record(input, output, orbit, std::mem::take(&mut blocks.history))?;
        }
        Ok(report)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{AnalyticWaveform, CircuitBuilder};

    fn amplifier(peak: f64) -> Result<(Circuit, HbPowerSweepConfig)> {
        let mut b = CircuitBuilder::new();
        let input = b.node("rf");
        let out = b.node("out");
        let wave = AnalyticWaveform::parse("sin", &[0.225, peak, 1e9, 0., 0., 37.], 1e-12, 1.)?;
        let src = b.voltage(input, GROUND, Source::Analytic(wave));
        b.vccs(GROUND, out, input, GROUND, 0.04);
        b.resistor(out, GROUND, 50.);
        b.diode(out, GROUND, 1e-12, 0.025);
        let config = Circuit::hb_power_sweep_config(1e9, 31, src, out);
        Ok((b.build()?, config))
    }

    #[test]
    fn diode_compression_sweep() -> Result<()> {
        let a = [
            0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.065, 0.066, 0.07, 0.08, 0.10,
        ];
        let (c, cfg) = amplifier(1.)?;
        c.set_osdi_workers(1);
        // Keep the drive sequence, predictor, bandwidth, restart and
        // tolerances fixed. Also control for the two block chord steps.
        assert!(!cfg.measure_cold);
        let seed_only = c.run_hb_power_sweep(&a, cfg, None)?;
        let plain = c.run_hb_power_sweep(&a, cfg, Some(SweepCorrections::new(false)))?;
        let measured = HbPowerSweepConfig {
            measure_cold: true,
            ..cfg
        };
        let r = c.run_hb_power_sweep_recycled(&a, measured)?;
        let mut worst = 0_f64;
        let mut count = 0;
        for sweep in [&seed_only, &plain, &r] {
            assert_eq!(sweep.points.len(), a.len());
            let mut total = 0;
            for w in sweep.points.iter().flat_map(|p| &p.work) {
                assert!(!w.fallback);
                assert_eq!(w.matvecs, w.recycled + w.iterations + w.restarts + 1);
                total += w.matvecs;
            }
            assert_eq!(sweep.matvecs, total);
        }
        for (i, drive) in a.into_iter().enumerate() {
            let (cold_circuit, _) = amplifier(drive)?;
            cold_circuit.set_osdi_workers(1);
            let (cold, work) = cold_circuit.harmonic_balance_krylov(1e9, 31, coupled(0))?;
            count += products(&work);
            assert!(work.iter().all(|w| w.recycled == 0));
            for sweep in [&seed_only, &plain, &r] {
                let p = &sweep.points[i];
                assert_eq!(p.input_v, drive);
                assert_eq!(p.orbit.harmonics.len(), cold.harmonics.len());
                for (band, reference) in p.orbit.harmonics.iter().zip(&cold.harmonics) {
                    assert_eq!(band.len(), reference.len());
                    for (&x, &y) in band.iter().zip(reference) {
                        let error = (x - y).abs();
                        assert!(error < 1e-11, "{drive} V: {x:?} vs {y:?}");
                        worst = worst.max(error);
                    }
                }
            }
            assert!(seed_only.points[i]
                .work
                .iter()
                .chain(&plain.points[i].work)
                .all(|w| w.recycled == 0));
            assert_eq!(r.points[i].work[0].recycled > 0, i != 0);
        }
        let warm = r.matvecs;
        eprintln!(
            "matvecs cold {count}, continuation {}, with block refinement {}, \
             recycled {warm}, worst spectrum error {worst:e}",
            seed_only.matvecs, plain.matvecs
        );
        assert_eq!(r.cold_matvecs, Some(count));
        assert!(warm < plain.matvecs && warm < seed_only.matvecs);
        assert!(r.matvec_reduction().is_some_and(|ratio| ratio >= 3.));
        // Independent 2048-phase DFT after bisecting V + 50 Is expm1(V/Vt) = 2 Vin.
        let p = &r.points[5];
        assert!((p.gain_db - 4.351573517554).abs() < 1e-10);
        assert!((p.hd2 - 0.099303365041).abs() < 1e-11);
        assert!((p.hd3 - 0.023198662296).abs() < 1e-11);
        assert!((p.thd - 0.102024563862).abs() < 1e-11);
        let p1 = r.p1db_input_v.ok_or_else(|| error("missing P1dB"))?;
        assert!((p1 - 0.065145419236).abs() < 1e-11);
        for (workers, options) in [(4, cfg), (8, measured)] {
            c.set_osdi_workers(workers);
            let q = c.run_hb_power_sweep_recycled(&a, options)?;
            assert_eq!(q.points.len(), a.len());
            assert_eq!(q.matvecs, warm);
            assert_eq!(q.cold_matvecs, options.measure_cold.then_some(count));
            assert_eq!(q.p1db_input_v.map(f64::to_bits), Some(p1.to_bits()));
            for (x, y) in r.points.iter().zip(&q.points) {
                let bits = |p: &HbPowerPoint| {
                    let mut v = vec![p.input_v, p.gain_db, p.hd2, p.hd3, p.thd];
                    for z in p.orbit.harmonics.iter().flatten() {
                        v.extend([z.re, z.im]);
                    }
                    v.into_iter().map(f64::to_bits).collect::<Vec<_>>()
                };
                assert_eq!(bits(x), bits(y));
                assert_eq!(x.work, y.work);
            }
        }
        Ok(())
    }

    #[test]
    fn predictor_discards_excessive_or_nonfinite_extrapolation() -> Result<()> {
        let (c, cfg) = amplifier(1.)?;
        let mut r = c.run_hb_power_sweep_recycled(&[0.005, 0.01], cfg)?;
        let dc = Spectrum::new();
        let last = r.points[1].orbit.harmonics.clone();
        assert!(last.iter().flatten().all(|z| z.is_finite()));
        // A ratio of two is allowed. Larger and overflowing ratios fall back.
        assert_ne!(r.predict(&dc, 0.02), last);
        for input in [0.03, f64::MAX] {
            assert_eq!(r.predict(&dc, input), last);
        }
        // Overflow a late coefficient at a valid ratio. Even the earlier
        // coefficients must revert to the verified spectrum.
        r.points[0].orbit.harmonics[cfg.harmonics][cfg.output.0].im = f64::MAX;
        assert_eq!(r.predict(&dc, 0.02), last);
        Ok(())
    }

    #[test]
    fn sweep_rejects_bad_inputs_and_unconverged_points() -> Result<()> {
        let (c, mut cfg) = amplifier(1.)?;
        for a in [&[][..], &[1., 1.], &[2., 1.]] {
            assert!(c.run_hb_power_sweep_recycled(a, cfg).is_err());
        }
        for rtol in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(c.run_hb_power_sweep_recycled(&[rtol], cfg).is_err());
            let bad = HbPowerSweepConfig { rtol, ..cfg };
            assert!(c.run_hb_power_sweep_recycled(&[0.01], bad).is_err());
        }
        let small = c.run_hb_power_sweep_recycled(&[0.01], cfg)?;
        assert_eq!((small.p1db_input_v, small.cold_matvecs), (None, None));
        assert_eq!(small.matvec_reduction(), None);
        // Even maximum damping cannot keep the diode residual finite.
        let failure = c
            .run_hb_power_sweep_recycled(&[0.01, 1e5], cfg)
            .unwrap_err();
        let d = HbNewtonDiagnostic::from_error(&failure).expect("Newton failure evidence");
        assert_eq!(d.reason, HbNewtonFailure::LineSearch);
        assert_eq!(d.damping, 1. / (1 << crate::policy::HB_MAX_HALVINGS) as f64);
        assert!(d.residual_norm.is_finite() && d.residual_norm > 0.);
        assert_eq!(d.trial_norm, None);
        assert!(failure
            .to_string()
            .contains("non-finite harmonic balance residual"));
        // A converged collocation solve can still fail fine-grid validation.
        let unresolved = c.run_hb_power_sweep_recycled(&[0.01, 5.], cfg).unwrap_err();
        assert!(unresolved
            .to_string()
            .contains("harmonic truncation at K=31 exceeds tolerance"));
        cfg.output = GROUND;
        assert!(c.run_hb_power_sweep_recycled(&[0.01], cfg).is_err());
        Ok(())
    }
}
