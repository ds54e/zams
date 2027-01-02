//! Single- and two-tone voltage sweeps in fixed Fourier coordinates.
use super::*;
use crate::Node;
use std::cell::Cell;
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
}

type Work = Vec<KrylovWork>;

trait Sweep {
    fn history(&self) -> impl DoubleEndedIterator<Item = (f64, &Spectrum)>;
    fn record(&mut self, input: f64, output: Node, hb: HarmonicBalance, work: Work) -> Result<()>;
    fn record_refinements(&mut self, _: &SweepCorrections) {}

    fn predict(&self, seed: &Spectrum, input: f64) -> Spectrum {
        let mut history = self.history().rev();
        let Some((last_input, last)) = history.next() else {
            return seed.clone();
        };
        let mut x = last.clone();
        if let Some((prev_input, prev)) = history.next() {
            let step = (input - last_input) / (last_input - prev_input);
            // Trust the secant for at most two previous drive increments.
            if !(0.0..=2.0).contains(&step) {
                return x;
            }
            let previous = prev.iter().flatten();
            for (v, &u) in x.iter_mut().flatten().zip(previous) {
                *v += (*v - u) * step;
                if !v.is_finite() {
                    return last.clone();
                }
            }
        }
        x
    }
}

impl Sweep for HbPowerSweepReport {
    fn history(&self) -> impl DoubleEndedIterator<Item = (f64, &Spectrum)> {
        self.points.iter().map(|p| (p.input_v, &p.orbit.harmonics))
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

#[derive(Clone, Copy, Debug)]
pub struct HbTwoToneSweepConfig {
    pub sweep: HbPowerSweepConfig,
    pub tones: [usize; 2],
    /// Reference resistance for output power only.
    pub load_ohm: f64,
}

impl HbPowerSweepConfig {
    /// Use the SIN at the beat frequency as a phase and DC template for
    /// two equal peak voltages at the specified multiples of that frequency.
    pub fn two_tone(self, tones: [usize; 2]) -> HbTwoToneSweepConfig {
        HbTwoToneSweepConfig {
            sweep: self,
            tones,
            load_ohm: 50.,
        }
    }
}

#[derive(Debug)]
pub struct HbTwoTonePoint {
    pub input_v: f64,
    /// Per-tone output powers in ascending frequency order.
    pub fund_dbm: [f64; 2],
    /// Relative to the adjacent carrier. Unresolved products are absent.
    pub im3_lo_dbc: Option<f64>,
    pub im3_hi_dbc: Option<f64>,
    pub orbit: HarmonicBalance,
    pub work: Vec<KrylovWork>,
}

#[derive(Debug)]
pub struct HbTwoToneSweepReport {
    pub config: HbTwoToneSweepConfig,
    pub points: Vec<HbTwoTonePoint>,
    /// Lower-side per-tone intercepts in peak volts, checked on both sides.
    pub iip3_v: Option<f64>,
    pub oip3_v: Option<f64>,
    /// Krylov Jacobian products only, including refreshes and checks.
    pub matvecs: usize,
    pub cold_matvecs: Option<usize>,
    /// Extra nonlinear evaluations of predicted seeds and chord trials.
    pub refinement_samples: usize,
    /// Full-spectrum factored block solves for chord trials, including rejects.
    pub refinement_solves: usize,
}

impl HbTwoToneSweepReport {
    /// Ratio of Krylov products alone. Refinement costs are reported separately.
    pub fn matvec_reduction(&self) -> Option<f64> {
        let cold = self.cold_matvecs?;
        (self.matvecs != 0).then(|| cold as f64 / self.matvecs as f64)
    }

    fn intercepts(&self) -> Option<(f64, f64)> {
        let mut resolved = self
            .points
            .iter()
            .filter_map(|p| Some((p, [p.im3_lo_dbc?, p.im3_hi_dbc?])));
        let (p, a) = resolved.next()?;
        let (q, b) = resolved.next()?;
        let step = 20. * (q.input_v / p.input_v).log10();
        for i in 0..2 {
            let carrier = q.fund_dbm[i] - p.fund_dbm[i];
            let product = carrier + (b[i] - a[i]);
            let linear = (carrier / step - 1.).abs() < 0.05;
            let cubic = (product / step - 3.).abs() < 0.05;
            if !(step > 1e-6 && a[i] < 0. && b[i] < 0. && linear && cubic) {
                return None;
            }
        }
        let [k1, k2] = self.config.tones;
        let v = |k: usize| p.orbit.harmonics[k][self.config.sweep.output.0].abs();
        let scale = (v(k1) / v(2 * k1 - k2)).sqrt();
        let (i, o) = (p.input_v * scale, 2. * v(k1) * scale);
        (i.is_finite() && o.is_finite()).then_some((i, o))
    }
}

impl Sweep for HbTwoToneSweepReport {
    fn record_refinements(&mut self, s: &SweepCorrections) {
        self.refinement_samples = s.samples.get();
        self.refinement_solves = s.solves.get();
    }

    fn history(&self) -> impl DoubleEndedIterator<Item = (f64, &Spectrum)> {
        self.points.iter().map(|p| (p.input_v, &p.orbit.harmonics))
    }

    fn record(&mut self, input_v: f64, out: Node, hb: HarmonicBalance, work: Work) -> Result<()> {
        let [a, b] = self.config.tones;
        let peak = |k: usize| 2. * hb.harmonics[k][out.0].abs();
        let [lo, hi, x, y] = [a, b, 2 * a - b, 2 * b - a].map(peak);
        let relative = (100. * self.config.sweep.rtol).max(1e-12);
        let floor = (relative * lo.max(hi)).max(64. * f64::EPSILON * peak(0));
        if ![lo, hi, x, y].iter().all(|v| v.is_finite()) || lo.min(hi) <= 1e-12 {
            return Err(error("invalid two-tone HB output"));
        }
        let dbc = |v: f64, f: f64| (v > floor).then(|| 20. * (v.log10() - f.log10()));
        let dbm = 10. * (500_f64.log10() - self.config.load_ohm.log10());
        self.matvecs += products(&work);
        self.points.push(HbTwoTonePoint {
            input_v,
            fund_dbm: [lo, hi].map(|v| 20. * v.log10() + dbm),
            im3_lo_dbc: dbc(x, lo),
            im3_hi_dbc: dbc(y, hi),
            orbit: hb,
            work,
        });
        Ok(())
    }
}

fn products(work: &[KrylovWork]) -> usize {
    work.iter().map(|w| w.matvecs).sum()
}

// Called only for positive bins bounded by MAX_HARMONICS.
fn im3_collision([a, b]: [usize; 2]) -> bool {
    let (a, b) = (a as isize, b as isize);
    (-3_isize..=3).any(|m| {
        let limit = 3 - m.abs();
        (-limit..=limit).any(|n| {
            !matches!((m, n), (2, -1) | (-1, 2))
                && [2 * a - b, 2 * b - a].contains(&(m * a + n * b))
        })
    })
}

pub(super) const RESTART: usize = 32;

// Keep at most one restart's worth of physical directions u and their
// already computed images c = J u, normalized so c has unit norm.
pub(super) struct SweepCorrections {
    pairs: VecDeque<(Vec<f64>, Vec<f64>)>,
    recycle: bool,
    samples: Cell<usize>,
    solves: Cell<usize>,
}

impl SweepCorrections {
    fn new(recycle: bool) -> Self {
        Self {
            pairs: VecDeque::new(),
            recycle,
            samples: Cell::new(0),
            solves: Cell::new(0),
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

    fn warm_seed(
        &self,
        seed: Spectrum,
        blocks: &Blocks,
        mut sample: impl FnMut(&[Vec<Z>]) -> Result<NewtonSample>,
    ) -> Result<Spectrum> {
        self.samples.set(self.samples.get() + 1);
        let mut x = seed.clone();
        match sample(&seed).and_then(|mut e| self.chords(&mut x, &mut e, blocks, true, sample)) {
            Ok(()) => Ok(x),
            Err(err) if is_fatal_osdi_error(&err) => Err(err),
            Err(_) => Ok(seed),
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
        self.chords(x, e, blocks, false, |x| sample(x, SampleMode::Newton, grid))
    }

    fn chords(
        &self,
        x: &mut Spectrum,
        e: &mut NewtonSample,
        blocks: &Blocks,
        warm: bool,
        mut sample: impl FnMut(&[Vec<Z>]) -> Result<NewtonSample>,
    ) -> Result<()> {
        // Each drive drains the Krylov history, so only a warm seed enters
        // here with no products yet. One last chord step can resolve weak IM3
        // even when the predicted orbit already meets the convergence test.
        for i in 0..3 {
            let polish = e.converged;
            if (polish && !warm) || (i == 2 && !polish) {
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
            self.solves.set(self.solves.get() + 1);
            blocks.solve_into(&mut tail, &mut Vec::new());
            for (v, d) in trial.iter_mut().zip(pack(&tail)) {
                *v -= d;
            }
            if !trial.iter().all(|v| v.is_finite()) {
                if warm {
                    return Err(error("non-finite warm HB refinement"));
                }
                break;
            }
            let trial = unpack(&trial, blocks.pattern.n);
            // Require at least a halving of the true residual for an
            // intermediate update. Only the usual HB tests can finish a point.
            self.samples.set(self.samples.get() + 1);
            match sample(&trial) {
                Ok(next) => {
                    let after = newton::norm(&pack(&next.residual));
                    if warm && !after.is_finite() {
                        return Err(error("warm HB refinement did not reduce the residual"));
                    }
                    if warm && after >= before {
                        break;
                    }
                    if !next.converged && (polish || after >= 0.5 * before) {
                        break;
                    }
                    *x = trial;
                    *e = next;
                    if polish {
                        break;
                    }
                }
                Err(err) if warm || is_fatal_osdi_error(&err) => return Err(err),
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
        corrections: Option<SweepCorrections>,
    ) -> Result<HbPowerSweepReport> {
        let mut report = HbPowerSweepReport::default();
        report.cold_matvecs =
            self.solve_sweep(amplitudes, config, &[1], corrections, &mut report)?;
        Ok(report)
    }

    /// Sweep per-tone peak volts on the beat grid. Require a single SIN drive.
    /// The first two resolved levels must show linear carriers and cubic IM3.
    pub fn run_hb_two_tone_sweep_recycled(
        &self,
        amplitudes: &[f64],
        config: HbTwoToneSweepConfig,
    ) -> Result<HbTwoToneSweepReport> {
        self.run_hb_two_tone_sweep(amplitudes, config, Some(SweepCorrections::new(true)))
    }

    fn run_hb_two_tone_sweep(
        &self,
        amplitudes: &[f64],
        config: HbTwoToneSweepConfig,
        reuse: Option<SweepCorrections>,
    ) -> Result<HbTwoToneSweepReport> {
        let [a, b] = config.tones;
        let valid = a < b && b <= MAX_HARMONICS && 2 * a > b && 2 * b - a <= config.sweep.harmonics;
        let load = config.load_ohm;
        if !valid || im3_collision(config.tones) || !load.is_finite() || load <= 0. {
            return Err(error("invalid two-tone HB bins or load"));
        }
        let mut report = HbTwoToneSweepReport {
            config,
            points: Vec::new(),
            iip3_v: None,
            oip3_v: None,
            matvecs: 0,
            cold_matvecs: None,
            refinement_samples: 0,
            refinement_solves: 0,
        };
        report.cold_matvecs =
            self.solve_sweep(amplitudes, config.sweep, &config.tones, reuse, &mut report)?;
        (report.iip3_v, report.oip3_v) = report.intercepts().unzip();
        Ok(report)
    }

    fn solve_sweep(
        &self,
        amplitudes: &[f64],
        config: HbPowerSweepConfig,
        bins: &[usize],
        mut corrections: Option<SweepCorrections>,
        report: &mut impl Sweep,
    ) -> Result<Option<usize>> {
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
        if let &[_, high] = bins {
            let drive = &mut driven.system.drive;
            drive[0][source.0] = Z::default();
            if drive.iter().flatten().any(|&v| v != Z::default()) {
                return Err(error("unexpected additional HB drive"));
            }
            drive.resize(high, vec![Z::default(); dc[0].len()]);
        }
        let mut blocks = Blocks::new(&driven.jacobian.0, k + 1)?;
        let recycle = usize::from(corrections.as_ref().is_some_and(|s| s.recycle));
        blocks.krylov = Some((coupled(recycle), driven.system.omega));
        let mut scratch = HbGmresScratch::default();
        let mut solver = GcroDr::new(RESTART, recycle);
        let mut cold_matvecs = config.measure_cold.then_some(0);
        for &input in amplitudes {
            let tone = unit * input;
            if !tone.is_finite() || tone == Z::default() {
                return Err(error("unrepresentable HB drive"));
            }
            for &bin in bins {
                driven.system.drive[bin - 1][source.0] = tone;
            }
            let x = if self.traits().nonlinear() {
                let mut seed = report.predict(&dc, input);
                let sample = |x: &[Vec<Z>], mode, grid: &mut PhaseGrid| {
                    driven.driven_sample(x, 1., mode, grid, config.rtol)
                };
                // Try the previous drive's factored blocks on the predicted beat spectrum.
                let prior = corrections.as_ref().filter(|s| !s.pairs.is_empty());
                if let (Some(s), [_, _]) = (prior, bins) {
                    let grid = &mut scratch.matvec.grid;
                    seed = s.warm_seed(seed, &blocks, |x| sample(x, SampleMode::Newton, grid))?;
                }
                driven.newton_with(
                    seed,
                    &mut blocks,
                    &mut scratch,
                    (Some(&mut solver), corrections.as_mut()),
                    driven.dc_rails(),
                    sample,
                )?
            } else {
                let mut x = dc.clone();
                driven.linear_drives(&mut blocks, &mut x)?;
                x
            };
            driven.verify(&x)?;
            let orbit = driven.checked_orbit(self, f0, x)?;
            if let Some(total) = &mut cold_matvecs {
                let (cold, _, history) = driven.stationary(dc.clone(), Some(coupled(0)))?;
                driven.checked_orbit(self, f0, cold)?;
                *total += products(&history);
            }
            report.record(input, output, orbit, std::mem::take(&mut blocks.history))?;
        }
        if let Some(s) = &corrections {
            report.record_refinements(s);
        }
        Ok(cold_matvecs)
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
    fn gcro_sweep_matches_cold_hb_on_a_high_impedance_tank() -> Result<()> {
        let circuit = crate::parse_netlist(
            "V1 in 0 dc 0.2 sin(0.2 0.03 1meg)
             R1 in out 100k
             L1 out b 1m
             Cb b 0 1u
             C1 out 0 25p
             D1 out 0 dd
             .model dd d is=1n",
        )?;
        let output = circuit.node("out").unwrap();
        let config = Circuit::hb_power_sweep_config(1e6, 15, circuit.branch("v1").unwrap(), output);
        let cold = circuit.harmonic_balance(1e6, 15)?;
        let sweep = circuit.run_hb_power_sweep_recycled(&[0.01, 0.03], config)?;
        let warm = &sweep.points[1].orbit;
        assert!((warm.harmonics[1][output.0] - cold.harmonics[1][output.0]).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn warm_seed_fallback() -> Result<()> {
        let (c, cfg) = amplifier(2e-4)?;
        let plain = c.run_hb_two_tone_sweep(&[1e-4, 2e-4], cfg.two_tone([9, 10]), None)?;
        let (mut d, _) = c.driven_hb(1e9, 31, None)?;
        let tone = d.system.drive.pop().unwrap();
        d.system.drive.resize(8, vec![Z::default(); tone.len()]);
        d.system.drive.extend([tone.clone(), tone]);
        let mut blocks = Blocks::new(&d.jacobian.0, cfg.harmonics + 1)?;
        blocks.krylov = Some((coupled(0), d.system.omega));
        d.factor(&mut blocks, std::slice::from_ref(&d.jacobian))?;
        let mut scratch = HbGmresScratch::default();
        let [seed, expected] = [0, 1].map(|i| &plain.points[i].orbit.harmonics);
        let flags = zams_osdi::abi::EVAL_RET_FLAG_FATAL;
        let fatal = crate::circuit::native_error(zams_osdi::OsdiError::EvalFailed { flags });
        // Fail on the predictor or after accepting the first chord step.
        for fail in [1, 3] {
            let mut inject = |err: crate::api::AmsError| {
                let s = SweepCorrections::new(true);
                s.warm_seed(seed.clone(), &blocks, |x| {
                    let e = d.newton_sample(x, 1., SampleMode::Newton, &mut scratch.matvec.grid)?;
                    (s.samples.get() != fail).then_some(e).ok_or(err.clone())
                })
            };
            assert!(is_fatal_osdi_error(&inject(fatal.clone()).unwrap_err()));
            let x = inject(error("sample failed"))?;
            assert_eq!(&x, seed);
            assert_eq!(d.newton_into(x, 1., &mut blocks, &mut scratch)?, *expected);
        }
        Ok(())
    }

    #[test]
    fn two_tone_diode() -> Result<()> {
        let (c, mut cfg) = amplifier(1.)?;
        c.set_osdi_workers(1);
        cfg.measure_cold = true;
        let mut tones = cfg.two_tone([9, 10]);
        let a = std::array::from_fn::<_, 10, _>(|i| 1e-4 + i as f64 * 2.5e-5);
        let mut r = c.run_hb_two_tone_sweep_recycled(&a, tones)?;
        let (mut worst, mut count) = (0_f64, 0);
        let db = |v: f64| 20. * v.log10();
        assert_eq!(r.points.len(), a.len());
        let (ip, op) = (r.iip3_v.unwrap(), r.oip3_v.unwrap());
        for (i, p) in r.points.iter().enumerate() {
            let (fresh, _) = amplifier(a[i])?;
            fresh.set_osdi_workers(1);
            let (mut d, dc) = fresh.driven_hb(1e9, 31, None)?;
            let tone = d.system.drive.pop().unwrap();
            d.system.drive.resize(8, vec![Z::default(); tone.len()]);
            d.system.drive.extend([tone.clone(), tone]);
            let (x, _, work) = d.stationary(dc, Some(coupled(0)))?;
            let cold = d.checked_orbit(&fresh, 1e9, x)?;
            count += products(&work);
            let h = &p.orbit.harmonics;
            let out = cfg.output.0;
            for k in [8, 9, 10, 11] {
                worst = worst.max(2. * (h[k][out] - cold.harmonics[k][out]).abs());
            }
            assert_eq!(p.input_v, a[i]);
            let [lo, hi] = [p.im3_lo_dbc.unwrap(), p.im3_hi_dbc.unwrap()];
            for (j, k, m, dbc) in [(0, 9, 8, lo), (1, 10, 11, hi)] {
                let v = 2. * h[k][out].abs();
                let im = 2. * h[m][out].abs();
                let cold_dbc = db(cold.harmonics[m][out].abs() / cold.harmonics[k][out].abs());
                assert!((dbc - cold_dbc).abs() < 1e-6, "level {i}, bin {m}");
                assert!((p.fund_dbm[j] - 10. * (v * v * 10.).log10()).abs() < 1e-10);
                assert!((dbc - db(im / v)).abs() < 1e-10);
                assert!(db(a[i] * (v / im).sqrt() / ip).abs() < 0.05);
                assert!(db(v * (v / im).sqrt() / op).abs() < 0.05);
                if i > 0 {
                    let first = r.points[0].orbit.harmonics[m][out].abs();
                    let slope = db(im / (2. * first)) / db(a[i] / a[0]);
                    assert!((slope - 3.).abs() < 0.002, "{slope}");
                }
            }
        }
        let warm = r.matvecs;
        eprintln!("cold {count}, recycled {warm}, worst {worst:e} V, IIP3 {ip}, OIP3 {op}");
        assert!(r.points[1].work[0].recycled > 0);
        assert_eq!(warm, r.points.iter().map(|p| products(&p.work)).sum());
        assert!(worst < 1e-10);
        assert_eq!(r.cold_matvecs, Some(count));
        assert!(r.matvec_reduction().is_some_and(|x| x >= 2.5));
        let bits = |s: &HbTwoToneSweepReport| {
            let mut v = vec![s.iip3_v.unwrap(), s.oip3_v.unwrap()];
            for p in &s.points {
                v.extend([p.input_v, p.im3_lo_dbc.unwrap(), p.im3_hi_dbc.unwrap()]);
                v.extend(p.fund_dbm);
                let coefficients = p.orbit.harmonics.iter().flatten();
                v.extend(coefficients.flat_map(|z| [z.re, z.im]));
            }
            v.into_iter().map(f64::to_bits).collect::<Vec<_>>()
        };
        assert!(r.refinement_solves >= 2 * a.len());
        assert_eq!(r.refinement_samples, r.refinement_solves + a.len() - 1);
        let plain = c.run_hb_two_tone_sweep(&a, tones, None)?;
        assert_eq!((plain.refinement_samples, plain.refinement_solves), (0, 0));
        assert!(warm < plain.matvecs);
        for (n, measure) in [(4, true), (8, true), (1, false), (4, false), (8, false)] {
            c.set_osdi_workers(n);
            tones.sweep.measure_cold = measure;
            let q = c.run_hb_two_tone_sweep_recycled(&a, tones)?;
            assert_eq!(q.matvecs, warm);
            assert_eq!(q.cold_matvecs, measure.then_some(count));
            assert_eq!(q.refinement_samples, r.refinement_samples);
            assert_eq!(q.refinement_solves, r.refinement_solves);
            assert_eq!(bits(&r), bits(&q));
            for (x, y) in r.points.iter().zip(&q.points) {
                assert_eq!(x.work, y.work);
            }
        }
        r.points[1].im3_hi_dbc = r.points[0].im3_hi_dbc;
        assert!(r.intercepts().is_none());
        Ok(())
    }

    #[test]
    fn two_tone_limits() -> Result<()> {
        for feedback in [0., 0.04] {
            let mut b = CircuitBuilder::new();
            let [rf, out] = ["rf", "out"].map(|s| b.node(s));
            let sin = AnalyticWaveform::parse("sin", &[0., 1., 1e9], 1e-12, 1.)?;
            let src = b.voltage(rf, GROUND, Source::Analytic(sin));
            b.vccs(GROUND, out, rf, GROUND, 0.04);
            b.resistor(out, GROUND, 50.);
            b.capacitor(out, GROUND, 2e-11);
            b.vccs(GROUND, out, out, GROUND, feedback);
            let cfg = Circuit::hb_power_sweep_config(1e9, 11, src, out);
            let c = b.build()?;
            let run = |a: &[f64], t| c.run_hb_two_tone_sweep_recycled(a, cfg.two_tone(t));
            let a = &[0.01, 0.02];
            let t = [9, 10];
            if feedback > 0. {
                let err = run(a, t).unwrap_err();
                assert!(err.to_string().contains("unstable orbit"), "{err}");
                continue;
            }
            for t in [[0, 1], [9, 9], [10, 9], [4, 8], [9, 11], [1, usize::MAX]] {
                assert!(run(a, t).is_err());
            }
            // Both IM3 bins coincide with second-order products.
            for t in [[4, 6], [2, 3]] {
                assert!(run(a, t).is_err());
            }
            for x in [-1., 0., 1., 2., f64::NAN, f64::INFINITY] {
                assert!(run(&[x, 1.], t).is_err());
            }
            assert!(run(&[], t).is_err());
            let mut r = run(a, t)?;
            assert_eq!((r.iip3_v, r.oip3_v), (None, None));
            let mut hb = r.points[0].orbit.clone();
            hb.harmonics[8][out.0] = hb.harmonics[9][out.0] * 1e-10;
            for (rtol, resolved) in [(1e-11, false), (1e-13, true)] {
                r.config.sweep.rtol = rtol;
                r.record(a[0], out, hb.clone(), vec![])?;
                assert_eq!(r.points.pop().unwrap().im3_lo_dbc.is_some(), resolved);
            }
            for p in r.points {
                assert_eq!((p.im3_lo_dbc, p.im3_hi_dbc), (None, None));
            }
        }
        Ok(())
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
