//! DC continuation and frequency-domain small-signal analysis.
use super::dc::DcScratch;
use super::{inject, voltage, Analysis, Circuit, DcTerms, Equation, EvalMode, Node};
use crate::linear::Backend;
use crate::sparse_lu::SparseLuBackend;
use crate::{error, Complex64, DcSweep, Result, SensOutput, SpiceDeck, SpiceLine};
use std::sync::atomic::AtomicBool;
use std::sync::Arc;

#[derive(Clone, Debug)]
pub struct DcPoint {
    /// Applied DC source value in volts or amperes.
    pub value: f64,
    /// MNA unknowns in circuit order, including branch currents.
    pub x: Vec<f64>,
}

#[derive(Clone, Debug)]
pub struct NestedDcPoint {
    pub inner: f64,
    pub outer: f64,
    pub x: Vec<f64>,
}

#[derive(Clone, Copy, Debug)]
pub struct TransferFunction {
    /// Signed incremental output per unit of the named input source.
    pub gain: f64,
    /// Resistance seen by the input source, in ohms (positive infinity for an open).
    pub r_in: f64,
    /// Output port resistance with independent excitations zeroed, in ohms
    /// (positive infinity for an open current probe).
    pub r_out: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AcScale {
    Lin,
    Dec,
    Oct,
}

impl AcScale {
    pub(crate) fn name(self) -> &'static str {
        match self {
            Self::Lin => "LIN",
            Self::Dec => "DEC",
            Self::Oct => "OCT",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct AcSweep {
    pub scale: AcScale,
    /// Total samples for LIN, or intervals per decade/octave for DEC/OCT.
    pub points: usize,
    /// First frequency in Hz. Only linear AC sweeps can start at DC.
    pub start: f64,
    /// Positive normal upper frequency in Hz. Log sweeps include an on-grid stop.
    pub stop: f64,
}

#[derive(Clone, Debug)]
pub struct AcPoint {
    pub frequency_hz: f64,
    /// Voltage and branch-current phasors in the same order as the DC solution.
    pub x: Vec<Complex64>,
}

// Indexed grids avoid accumulated roundoff. Keep every index exactly representable.
fn validate_span(span: f64) -> Result<()> {
    if !(0.0..((1_u64 << 53) as f64).min(usize::MAX as f64)).contains(&span) {
        return Err(error("unrepresentable sweep size"));
    }
    Ok(())
}

fn log_intervals(span: f64) -> Result<(usize, bool)> {
    validate_span(span)?;
    let nearest = span.round();
    let aligned = (span - nearest).abs() <= 4. * f64::EPSILON * span;
    Ok((
        if aligned { nearest } else { span.floor() } as usize,
        aligned,
    ))
}

impl SpiceDeck {
    /// Bind a deferred `.dc` or control-block `dc` command at this deck point.
    /// Call once per selected command, before attaching measurements. A second
    /// sweep cannot replace the grid of an earlier measurement. A nested sweep
    /// declared in one command is still a single analysis.
    pub fn bind_dc_sweep(&mut self, card: &SpiceLine) -> Result<()> {
        let diagnostic = |message: &str| match &card.source {
            Some(origin) => error(format!("{origin}: {message}")),
            None => error(message),
        };
        if self.dc.is_some() || self.dc2.is_some() || self.dc_list.is_some() {
            return Err(diagnostic("only one DC sweep is supported per deck"));
        }
        let mut text = card.text.trim().to_ascii_lowercase();
        let command = text.split_whitespace().next().unwrap_or_default();
        if !matches!(command, ".dc" | "dc") {
            return Err(diagnostic("expected a DC sweep command"));
        }

        // A deferred control command has already been identified as an
        // analysis. Make it explicit when replaying outside .control, where
        // a bare Dc is also a valid diode name.
        if command == "dc" {
            text.insert(0, '.');
        }

        // Reuse the ordinary card parser for expressions, comma separators,
        // and the bitwise check before converting a LIST to a regular grid.
        // Round-trip resolved values (including -0) without engineering units.
        let mut lines = Vec::with_capacity(self.parameters.len() + 2);
        for (key, value) in &self.parameters {
            lines.push(SpiceLine {
                text: format!(".param {key}={value}"),
                source: None,
            });
        }
        if !self.parameters.contains_key("temper") {
            let temp = self.options.get("temp").map_or("27", String::as_str);
            lines.push(SpiceLine {
                text: format!(".param temper={temp}"),
                source: None,
            });
        }
        lines.push(SpiceLine {
            text,
            source: card.source.clone(),
        });
        let bound = crate::parse_spice_lines(lines)?;
        self.dc = bound.dc;
        self.dc2 = bound.dc2;
        self.dc_list = bound.dc_list;
        Ok(())
    }
}

impl DcSweep {
    fn invalid(&self, reason: &str) -> crate::api::AmsError {
        // Parameter .step grids have no DC source. Their callers translate
        // this exact error into a directive-specific diagnostic.
        if self.source.is_empty() {
            return error("invalid DC sweep");
        }
        error(format!(
            "invalid DC sweep: {reason} (source={}, start={:?}, stop={:?}, step={:?})",
            self.source, self.start, self.stop, self.step
        ))
    }

    pub(crate) fn intervals(&self) -> Result<(usize, bool)> {
        let Self {
            start, stop, step, ..
        } = *self;
        if !start.is_finite() {
            return Err(self.invalid("start must be finite"));
        }
        if !stop.is_finite() {
            return Err(self.invalid("stop must be finite"));
        }
        if !step.is_finite() {
            return Err(self.invalid("step must be finite"));
        }
        if step == 0. {
            return Err(self.invalid("step must be nonzero"));
        }
        if stop > start && step < 0. {
            return Err(self.invalid("step must be positive for an ascending sweep"));
        }
        if stop < start && step > 0. {
            return Err(self.invalid("step must be negative for a descending sweep"));
        }
        let delta = stop - start;
        let span = if delta.is_finite() {
            delta / step
        } else {
            stop / step - start / step
        };
        validate_span(span)?;
        let nearest = span.round();
        let aligned = self.aligned(nearest, stop);
        Ok((
            if aligned { nearest } else { span.floor() } as usize,
            aligned,
        ))
    }

    fn aligned(&self, index: f64, target: f64) -> bool {
        // Budget roundoff in source units, scaling before addition to
        // avoid overflow. Never snap a substantial fraction of a step.
        let eps = f64::EPSILON;
        let tolerance =
            (eps * self.start.abs() + eps * target.abs() + (eps * index) * self.step.abs())
                .min(self.step.abs() / 8.);
        index > 0. && (self.step.mul_add(index, self.start) - target).abs() <= tolerance
    }

    /// Applied source values in continuation order, including an on-grid stop.
    pub fn values(&self) -> Result<Vec<f64>> {
        let (n, aligned) = self.intervals()?;
        let Self {
            start, stop, step, ..
        } = *self;
        // Decimal inputs can leave a small FMA residual at a nominal
        // zero crossing. Use the same alignment budget as an explicit
        // zero stop, without disturbing either signed endpoint.
        let zero = if start.is_sign_negative() != stop.is_sign_negative() {
            let index = (-start / step).round();
            self.aligned(index, 0.).then_some(index as usize)
        } else {
            None
        };
        grid(n + 1, step > 0., |k| {
            if k == 0 {
                start
            } else if k == n && aligned {
                stop
            } else if Some(k) == zero {
                0.
            } else {
                step.mul_add(k as f64, start)
            }
        })
    }
}

fn grid(n: usize, ascending: bool, sample: impl Fn(usize) -> f64) -> Result<Vec<f64>> {
    collect_grid(checked_grid(n, ascending, sample))
}

fn collect_grid(samples: impl ExactSizeIterator<Item = Result<f64>>) -> Result<Vec<f64>> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(samples.len())
        .map_err(|_| error("sweep exceeds available storage"))?;
    for value in samples {
        values.push(value?);
    }
    Ok(values)
}

fn checked_grid(
    n: usize,
    ascending: bool,
    sample: impl Fn(usize) -> f64,
) -> impl ExactSizeIterator<Item = Result<f64>> {
    let mut previous = None;
    (0..n).map(move |k| {
        let v = sample(k);
        if !v.is_finite()
            || previous.is_some_and(|prev| if ascending { v <= prev } else { v >= prev })
        {
            return Err(error("unrepresentable sweep increment"));
        }
        previous = Some(v);
        Ok(v)
    })
}

impl AcSweep {
    fn invalid(&self, reason: &str) -> crate::api::AmsError {
        error(format!(
            "invalid AC frequency sweep: {reason} (scale={}, start={:?} Hz, stop={:?} Hz, points={})",
            self.scale.name(), self.start, self.stop, self.points
        ))
    }

    fn validate_range(&self) -> Result<()> {
        let (start, stop) = (self.start, self.stop);
        let reason = if self.points == 0 {
            "expected a positive point count"
        } else if !start.is_finite() {
            "start frequency must be finite"
        } else if !stop.is_finite() {
            "stop frequency must be finite"
        } else if self.scale != AcScale::Lin && start <= 0. {
            "logarithmic start frequency must be positive"
        } else if start < 0. {
            "linear start frequency must be nonnegative"
        } else if stop <= 0. {
            "stop frequency must be positive"
        } else if stop < start {
            "stop frequency is below start frequency"
        } else {
            return Ok(());
        };
        Err(self.invalid(reason))
    }

    pub(crate) fn validate(&self) -> Result<()> {
        self.validate_range()?;
        if self.start.is_subnormal() {
            return Err(self.invalid("start frequency is subnormal"));
        }
        if self.stop.is_subnormal() {
            return Err(self.invalid("stop frequency is subnormal"));
        }
        // Only a grid starting at DC can have a subnormal interior
        // frequency with normal bounds. Check before allocating the grid.
        if self.start == 0. && self.points > 2 && self.linear_sample(1) < f64::MIN_POSITIVE {
            return Err(self.invalid("first positive frequency is subnormal or rounds to zero"));
        }
        Ok(())
    }

    fn linear_sample(&self, k: usize) -> f64 {
        if k == self.points - 1 {
            self.stop
        } else {
            self.start + (self.stop - self.start) * (k as f64 / (self.points - 1) as f64)
        }
    }

    /// Frequencies in Hz, in solve order. Positive frequencies must be normal.
    /// Equal bounds and LIN with one point sample the start exactly once,
    /// after validating both bounds.
    pub fn frequencies(&self) -> Result<Vec<f64>> {
        collect_grid(self.frequency_iter()?)
    }

    /// Stream the same AC grid as [`Self::frequencies`] without allocating it.
    pub fn frequency_iter(&self) -> Result<impl ExactSizeIterator<Item = Result<f64>> + '_> {
        self.validate()?;
        // ngspice-47 acan.c only redistributes DEC intervals for bands
        // spanning at least one decade. Narrower bands may have just one point.
        self.samples(self.scale == AcScale::Dec && self.stop / 10. >= self.start)
    }

    /// Noise and S-parameter sweeps keep the nominal logarithmic density.
    pub fn fixed_frequencies(&self) -> Result<Vec<f64>> {
        self.validate()?;
        collect_grid(self.samples(false)?)
    }

    /// Parameter sweeps retain fixed logarithmic density even across partial
    /// decades. Unlike frequencies, parameter values can be subnormal.
    pub fn parameter_values(&self) -> Result<Vec<f64>> {
        self.validate_range()?;
        collect_grid(self.samples(false)?)
    }

    fn samples(&self, include_stop: bool) -> Result<impl ExactSizeIterator<Item = Result<f64>> + '_> {
        let log_base = match self.scale {
            AcScale::Dec => std::f64::consts::LN_10,
            AcScale::Oct => std::f64::consts::LN_2,
            AcScale::Lin => 0.,
        };
        let (n, aligned, log_range) = if self.start == self.stop {
            (0, true, 0.)
        } else if self.scale == AcScale::Lin {
            (self.points - 1, true, 0.)
        } else {
            let relative = (self.stop - self.start) / self.start;
            let range = if relative.is_finite() {
                relative.ln_1p()
            } else {
                self.stop.ln() - self.start.ln()
            };
            let (n, aligned) = log_intervals(range / log_base * self.points as f64)?;
            (n, aligned, range)
        };
        Ok(checked_grid(n + 1, true, move |k| {
            if k == 0 {
                return self.start;
            }
            if self.scale == AcScale::Lin {
                return self.linear_sample(k);
            }
            if k == n && (aligned || include_stop) {
                return self.stop;
            }
            // Whole octaves are exact binary scalings. Keep the multiplier
            // finite even when a tiny start spans more than 1023 octaves.
            if self.scale == AcScale::Oct {
                let mut octaves = k as f64 / self.points as f64;
                let mut value = self.start;
                while octaves > 1023. {
                    value *= 2_f64.powi(1023);
                    octaves -= 1023.;
                }
                return value * octaves.exp2();
            }
            let exponent = if include_stop && !aligned {
                log_range * (k as f64 / n as f64)
            } else {
                log_base * (k as f64 / self.points as f64)
            };
            let ratio = exponent.exp();
            if ratio.is_finite() {
                self.start * ratio
            } else {
                (self.start.ln() + exponent).exp()
            }
        }))
    }
}

// Use actual intervals even on indexed grids: rounding and endpoint
// snapping can change their lengths. Never project across a repeat,
// a reversal, or a jump of more than two previous steps.
fn secant_ratio(older: f64, last: f64, next: f64) -> Option<f64> {
    let step = last - older;
    if step == 0. {
        return None;
    }
    let ratio = (next - last) / step;
    (ratio > 0. && ratio <= 2.).then_some(ratio)
}

#[derive(Default)]
struct DcPredictor {
    // Reuse the direction as the Newton seed, never mutating accepted points.
    seed: Vec<f64>,
}

impl DcPredictor {
    // History is newest first, with all other source values held fixed.
    fn predict<'a>(
        &mut self,
        circuit: &Circuit,
        next: f64,
        mut history: impl Iterator<Item = (f64, &'a [f64])>,
    ) -> Option<&[f64]> {
        if !circuit.can_predict_dc() {
            return None;
        }
        let (v2, last) = history.next()?;
        let (v1, prior) = history.next()?;
        let ratio = secant_ratio(v1, v2, next)?;
        self.seed.clear();
        self.seed.extend(last.iter().zip(prior).map(|(a, b)| a - b));

        // On a smooth stretch, add the quadratic divided difference of the
        // two secants. Express both slopes in units of the most recent step.
        if let Some((v0, older)) = history.next() {
            if let Some(previous) = secant_ratio(v0, v1, v2) {
                // (next - v1) / (v2 - v0), without forming the wider spans.
                let weight = (1. + ratio) * previous / (1. + previous);
                for ((delta, &b), &a) in self.seed.iter_mut().zip(prior).zip(older) {
                    let difference = *delta - previous * (b - a);
                    let correction = weight * difference;
                    // Keep the ordinary secant at turns and sharp knees.
                    let bound = 0.5 * delta.abs();
                    if difference.abs() <= bound && correction.abs() <= bound {
                        *delta += correction;
                    }
                }
            }
        }
        let ratio = circuit.extrapolation_ratio(ratio, |i| self.seed[i]);
        for (d, &x) in self.seed.iter_mut().zip(last) {
            *d = x + ratio * *d;
            if !d.is_finite() {
                return None;
            }
        }
        (self.seed != last).then_some(&self.seed)
    }
}

// Speculation may land on a singular tangent or overflow a stamp. Keep
// configuration errors and fatal device evaluations visible to the caller.
fn retryable_prediction_error(msg: &str) -> bool {
    matches!(
        msg,
        "Newton iteration limit"
            | "DC residual exceeds tolerance"
            | "DC line search exhausted"
            | "ill-conditioned dense matrix"
            | "invalid HELIX-LU input values"
            | "non-finite linear solution"
            | "non-finite CSC residual"
            | "fresh LU failed backward error check"
    ) || msg.starts_with("singular ")
        || msg.starts_with("structurally singular matrix at column ")
        || msg.starts_with("non-finite sparse factor entry")
        || msg.starts_with("linear solve failed backward error check")
        || msg.starts_with("CSC solve failed backward error check")
}

impl Circuit {
    pub(super) fn sweep_source(&self, name: &str) -> Result<super::NamedSource> {
        self.core
            .named_sources
            .get(&name.to_ascii_lowercase())
            .copied()
            .ok_or_else(|| {
                if self.branch(name).is_some() {
                    error(format!(
                        "branch '{name}' cannot be used as an independent source"
                    ))
                } else {
                    error(format!("unknown independent source '{name}'"))
                }
            })
    }

    /// Copy the on/off bits in switch assembly order. After a successful
    /// [`Circuit::operating_point`], these are the settled states. Read-only
    /// analyses settle a private copy and leave this snapshot unchanged.
    pub fn switch_state_snapshot(&self) -> Vec<bool> {
        let mut state = Vec::new();
        self.save_switch_state(&mut state);
        state
    }

    fn save_switch_state(&self, state: &mut Vec<bool>) {
        state.clear();
        state.extend(self.switches.iter().map(|s| s.on));
    }

    /// Continue from a snapshot of a circuit with the same switch order.
    /// For a nested DC sweep, seed a new row from the previous row's first
    /// accepted point. Reject a size mismatch before changing any switch.
    pub fn seed_switch_state(&mut self, state: &[bool]) -> Result<()> {
        if state.len() != self.switches.len() {
            return Err(error(format!(
                "switch state length mismatch: expected {}, got {}",
                self.switches.len(),
                state.len()
            )));
        }
        if !state.is_empty() {
            self.finish_input_edit();
            for (switch, &on) in Arc::make_mut(&mut self.switches).iter_mut().zip(state) {
                switch.on = on;
            }
        }
        Ok(())
    }

    pub(super) fn with_sweep_state<T>(
        &self,
        run: impl FnOnce(&mut Circuit) -> Result<T>,
    ) -> Result<T> {
        if self.run_inputs.is_some() {
            return run(&mut self.analysis_start()?);
        }
        self.with_preserved_state(run)
    }

    // Frozen analyses must retain accepted switches and device histories.
    // The clone owns switch changes, but native history needs explicit rollback.
    pub(super) fn with_preserved_state<T>(
        &self,
        run: impl FnOnce(&mut Circuit) -> Result<T>,
    ) -> Result<T> {
        let transaction = self.native_transaction();
        let _guard = transaction.as_ref().map(|m| m.lock().unwrap());
        let image = self.native_snapshot();
        let result = run(&mut self.clone());
        self.native_restore(&image)?;
        result
    }

    /// Stay on the previous solution for hysteretic devices and circuits
    /// with active controls that can admit disconnected equilibria.
    pub fn can_predict_dc(&self) -> bool {
        self.core.dc_prediction
    }

    /// Try only direct Newton from a speculative sweep seed. On nonconvergence
    /// restore the accepted native history before the caller retries from last.
    pub fn try_dc_prediction(
        &mut self,
        seed: &[f64],
        (source, value): (&str, f64),
        backend: &Backend,
    ) -> Result<Option<Vec<f64>>> {
        if !value.is_finite() {
            return Err(error("invalid DC prediction"));
        }
        self.validate_dc_guess(seed, "prediction")?;
        let terms = DcTerms {
            swept: Some(self.sweep_source(source)?.swept(value)?),
            ..DcTerms::CLEAN
        };
        if !self.can_predict_dc() {
            return Ok(None);
        }
        self.predicted_bias(seed, backend, terms)
    }

    // A purity probe may never have visited a speculative bias. Save
    // every instance, including private data written only on overshoot.
    pub(super) fn sweep_snapshot(&self) -> Option<crate::integrate::NativeImage> {
        let workspace = self.workspace.lock().unwrap();
        workspace.native.as_ref().map(|native| {
            native
                .pool
                .lock()
                .unwrap()
                .devices
                .iter()
                .enumerate()
                .map(|(i, device)| (i, device.snapshot()))
                .collect()
        })
    }

    fn predicted_bias(
        &self,
        seed: &[f64],
        backend: &Backend,
        terms: DcTerms,
    ) -> Result<Option<Vec<f64>>> {
        #[cfg(any(test, feature = "profiling-counters"))]
        let _profile = self.profile_dc();
        self.workspace.lock().unwrap().dc_stats = Default::default();
        let image = self.sweep_snapshot();
        let probe = terms.sweep_probe();
        match self.dc_newton(0., seed, backend, probe, &AtomicBool::new(false)) {
            Ok(x) => Ok(Some(x)),
            Err(e) => {
                self.native_restore(&image)?;
                match &e {
                    crate::api::AmsError::ProtocolViolation(msg)
                        if retryable_prediction_error(msg) =>
                    {
                        Ok(None)
                    }
                    _ => Err(e),
                }
            }
        }
    }

    fn sweep_bias(
        &mut self,
        guess: &[f64],
        seed: Option<&[f64]>,
        backend: &Backend,
        mut terms: DcTerms,
        prev_bias: Option<f64>,
        scratch: &mut DcScratch,
    ) -> Result<Vec<f64>> {
        // Try one direct solve before continuation. An overshoot must not
        // change the limiter history used by the last accepted bias.
        let predicted = match seed {
            Some(seed) => self.predicted_bias(seed, backend, terms)?,
            None => None,
        };
        let mut x = match predicted {
            Some(x) => x,
            None => self.dc_op_with_scratch(0., guess, backend, terms, prev_bias, scratch)?,
        };
        if self.switches.is_empty() {
            return Ok(x);
        }
        terms.cold_init = false;
        for _ in 0..32 {
            if !self.update_switches(&x) {
                return Ok(x);
            }
            let next = self.dc_op_with_scratch(0., &x, backend, terms, None, scratch)?;
            self.recycle_solution(x);
            x = next;
        }
        Err(error("DC sweep switch state did not settle"))
    }

    fn with_dc_sweep_state<T>(
        &self,
        run: impl FnOnce(&mut Circuit, &mut DcScratch) -> Result<T>,
    ) -> Result<T> {
        self.with_sweep_state(|c| c.with_dc_scratch(run))
    }

    /// Sweep a named independent source at time zero on the assembled circuit.
    /// Try a bounded prediction where allowed, then the last accepted
    /// solution. Subdivide and continue warm before restarting cold.
    pub fn dc_sweep(&self, sweep: &DcSweep, backend: &Backend) -> Result<Vec<DcPoint>> {
        self.dc_sweep_values(&sweep.source, &sweep.values()?, backend)
    }

    /// Continue one source through an explicit bias list in declaration
    /// order. Repeated points and direction changes retain switch history.
    pub fn dc_sweep_values(
        &self,
        name: &str,
        values: &[f64],
        backend: &Backend,
    ) -> Result<Vec<DcPoint>> {
        let source = self.sweep_source(name)?;
        if values.is_empty() || values.iter().any(|v| !v.is_finite()) {
            return Err(error("expected a nonempty list of finite DC biases"));
        }
        self.with_dc_sweep_state(|circuit, scratch| {
            let mut points = Vec::<DcPoint>::new();
            points
                .try_reserve_exact(values.len())
                .map_err(|_| error("sweep exceeds available storage"))?;
            let mut predictor = DcPredictor::default();
            let mut prev_bias = None;
            // Keep bias order independent of the worker count. Parallelism
            // is inside each Newton solve, so no chunk needs a new seed.
            for &value in values {
                let guess = points
                    .last()
                    .map_or(self.core.init.as_slice(), |p| p.x.as_slice());
                let history = points.iter().rev().map(|p| (p.value, p.x.as_slice()));
                let seed = predictor.predict(circuit, value, history);
                let swept = source.swept(value)?;
                let terms = DcTerms {
                    swept: Some(swept),
                    cold_init: points.is_empty(),
                    ..DcTerms::CLEAN
                };
                let x = circuit
                    .sweep_bias(guess, seed, backend, terms, prev_bias, scratch)
                    .map_err(|e| error(format!("DC sweep {name}={value}: {e}")))?;
                prev_bias = Some(swept.1);
                points.push(DcPoint { value, x });
            }
            Ok(points)
        })
    }

    /// Sweep the first source fastest. A new row continues from the accepted
    /// first point of the preceding row, including hysteretic device state.
    pub fn dc_sweep_nested(
        &self,
        inner: &DcSweep,
        outer: &DcSweep,
        backend: &Backend,
    ) -> Result<Vec<NestedDcPoint>> {
        let inner_source = self.sweep_source(&inner.source)?;
        let outer_source = self.sweep_source(&outer.source)?;
        if inner_source.index == outer_source.index {
            return Err(error(format!(
                "nested DC sweep requires distinct sources: duplicate source axes (inner={}, outer={})",
                inner.source, outer.source
            )));
        }
        let count = (inner.intervals()?.0 + 1)
            .checked_mul(outer.intervals()?.0 + 1)
            .ok_or_else(|| error("unrepresentable nested DC sweep size"))?;
        let mut points = Vec::<NestedDcPoint>::new();
        points
            .try_reserve_exact(count)
            .map_err(|_| error("sweep exceeds available storage"))?;
        let columns = inner.values()?;
        let rows = outer.values()?;
        self.with_dc_sweep_state(|c, scratch| {
            let mut anchor = None;
            // Reuse the row anchor's bit buffer without sharing the switches
            // themselves, which would force a copy on every inner sweep.
            let mut anchor_switches = Vec::new();
            let mut predictor = DcPredictor::default();
            for (row, &y) in rows.iter().enumerate() {
                let row_start = points.len();
                let outer_bias = outer_source.swept(y)?;
                let mut previous = None;
                let mut prev_bias = None;
                if let Some((index, bias, image)) = anchor.take() {
                    c.seed_switch_state(&anchor_switches)?;
                    c.native_restore(&image)?;
                    previous = Some(index);
                    prev_bias = Some(bias);
                }
                for (column, &x) in columns.iter().enumerate() {
                    let guess = previous
                        .map_or(self.core.init.as_slice(), |i: usize| points[i].x.as_slice());
                    let inner_bias = inner_source.swept(x)?;
                    // Warm subdivision varies only the primary source. At a
                    // row boundary the anchor has the same inner coordinate.
                    let (moving, fixed) = if column == 0 {
                        (outer_bias, inner_bias)
                    } else {
                        (inner_bias, outer_bias)
                    };
                    let terms = DcTerms {
                        swept: Some(moving),
                        swept2: Some(fixed),
                        cold_init: previous.is_none(),
                        ..DcTerms::CLEAN
                    };
                    // Row starts form their own outer sweep at fixed inner bias.
                    let seed = if column == 0 {
                        let starts = points
                            .chunks_exact(columns.len())
                            .rev()
                            .map(|r| (r[0].outer, r[0].x.as_slice()));
                        predictor.predict(c, y, starts)
                    } else {
                        let history = points[row_start..]
                            .iter()
                            .rev()
                            .map(|p| (p.inner, p.x.as_slice()));
                        predictor.predict(c, x, history)
                    };
                    let solution = c
                        .sweep_bias(guess, seed, backend, terms, prev_bias, scratch)
                        .map_err(|e| {
                            error(format!(
                                "DC sweep {}={x}, {}={y}: {e}",
                                inner.source, outer.source
                            ))
                        })?;
                    let index = points.len();
                    points.push(NestedDcPoint {
                        inner: x,
                        outer: y,
                        x: solution,
                    });
                    if column == 0 && row + 1 < rows.len() {
                        c.save_switch_state(&mut anchor_switches);
                        anchor = Some((index, outer_bias.1, c.sweep_snapshot()));
                    }
                    previous = Some(index);
                    prev_bias = Some(inner_bias.1);
                }
            }
            Ok(points)
        })
    }

    // Removing an open voltage source separates two components. A unit
    // excitation shifts one component uniformly, leaving every other
    // voltage difference and all branch currents unchanged. Use topology
    // because LU roundoff can exceed the current of a real high-value load.
    fn open_dc_transfer(&self, branch: Node, p: Node, n: Node) -> Option<f64> {
        let law = self.core.kvl.iter().find(|k| k.row == branch)?;
        let (_, _, a, b, _) = self.core.linear_branches[law.voltage_term];
        let mut sets = super::circuit_components::Components::new(0);
        self.dc_voltage_components(false, Some(law.voltage_term), &mut sets);
        let ground = self.core.init.len();
        let mut component = |node: Node| sets.root(node.0.min(ground));
        let positive = component(a);
        if positive == component(b) {
            return None;
        }
        Some(f64::from(component(p) == positive) - f64::from(component(n) == positive))
    }

    /// Linearize at the settled nominal DC operating point. The forward solve
    /// applies a unit input. The adjoint measures the output port's response to
    /// a unit test current (voltage readout) or series voltage (current readout).
    pub fn dc_transfer_function(
        &self,
        output: &SensOutput,
        input: &str,
        backend: &Backend,
    ) -> Result<TransferFunction> {
        let (drive_p, drive_n, _) = self.core.sources[self.sweep_source(input)?.index];
        let current_output = matches!(output, SensOutput::Current(_));
        if let SensOutput::Current(name) = output {
            self.sweep_source(name)
                .map_err(|_| error(".tf current output requires an independent voltage source"))?;
        }
        let (out_p, out_n) = output.resolve(self)?;
        let voltage_input = self.branch(input).is_some();
        // MNA branch current is positive into the voltage source.
        let resistance = |current: f64, open: bool| -> Result<f64> {
            if open || current == 0. {
                return Ok(f64::INFINITY);
            }
            let ohms = -1. / current;
            if ohms.is_finite() {
                Ok(ohms)
            } else {
                Err(error("DC transfer resistance overflow"))
            }
        };
        self.with_sweep_state(|c| {
            let bias = c.operating_point(None, None, backend)?;
            let mut work = vec![0.; bias.len()];
            let mut response = vec![0.; bias.len()];
            inject(&mut response, c.residual_row(drive_p), 1.);
            inject(&mut response, c.residual_row(drive_n), -1.);
            let mut adjoint = vec![0.; bias.len()];
            let lu = {
                let mut w = c.workspace.lock().unwrap();
                w.mode = EvalMode {
                    analysis: Analysis::Dc,
                    ..EvalMode::SAMPLE
                };
                w.stamp(c, 0., &bias, Equation::Dc(DcTerms::CLEAN));
                if let Some(e) = w.native_error.take() {
                    return Err(e);
                }
                let lu = crate::adjoint::factor(&w.matrix)?;
                if c.core.resistor_branches.is_empty() {
                    lu.solve(&mut response, &mut work);
                } else {
                    // A tiny series drop can be smaller than one ulp of the
                    // common voltage. Refine once against the original KCL
                    // and KVL rows before reading either port. Reuse the
                    // adjoint buffer for the unit drive and correction.
                    adjoint.copy_from_slice(&response);
                    lu.solve(&mut response, &mut work);
                    w.matrix.compensated_residual(&response, &adjoint, &mut work);
                    lu.solve(&mut work, &mut adjoint);
                    for (x, &dx) in response.iter_mut().zip(&work) {
                        *x += dx;
                    }
                    adjoint.fill(0.);
                }
                lu
            };
            let gain = voltage(&response, out_p) - voltage(&response, out_n);
            let input_response = voltage(&response, drive_p) - voltage(&response, drive_n);
            inject(&mut adjoint, out_p, 1.);
            inject(&mut adjoint, out_n, -1.);
            lu.solve_transpose(&mut adjoint, &mut work);
            let test_response =
                voltage(&adjoint, c.residual_row(out_p)) - voltage(&adjoint, c.residual_row(out_n));
            if !response.iter().chain(&adjoint).all(|v| v.is_finite())
                || ![gain, input_response, test_response]
                    .iter()
                    .all(|v| v.is_finite())
            {
                return Err(error("non-finite DC transfer response"));
            }
            let open_input = if voltage_input {
                c.open_dc_transfer(drive_p, out_p, out_n)
            } else {
                None
            };
            // Driving the probe with a test voltage detects an open even
            // when a dependent current source injects into the island.
            let open_output = if current_output && voltage_input && out_p == drive_p {
                open_input
            } else if current_output {
                c.open_dc_transfer(out_p, drive_p, drive_n)
            } else {
                None
            };
            // Only a reciprocal network permits using that reverse transfer
            // as the forward gain.
            let reverse = open_output.filter(|_| c.core.passive_rlc && c.switches.is_empty());
            let gain = open_input.or(reverse).unwrap_or(gain);
            let r_in = if voltage_input {
                resistance(input_response, open_input.is_some())?
            } else {
                input_response
            };
            let r_out = if current_output {
                resistance(test_response, open_output.is_some())?
            } else {
                test_response
            };
            Ok(TransferFunction { gain, r_in, r_out })
        })
    }

    /// Solve (dF/dx + j 2πf dQ/dx) x = b at the full-strength DC bias.
    /// The backend selects the bias solver. AC uses complex sparse GpLu.
    ///
    /// ```
    /// use zams_solve::{linear::Backend, parse_spice_str, Result};
    /// # fn main() -> Result<()> {
    /// let deck = parse_spice_str("RC filter\nV1 in 0 DC 2 AC 1\nR1 in out 1k\nC1 out 0 1u\n.ac dec 10 1 1k", None)?;
    /// // This deck uses built-in elements only.
    /// let circuit = unsafe { deck.build_circuit() }?;
    /// let response = circuit.ac_sweep(deck.ac.as_ref().unwrap(), &Backend::Auto)?;
    /// let out = circuit.node("out").unwrap();
    /// assert!(response.last().unwrap().x[out.0].abs() < 0.2);
    /// # Ok(()) }
    /// ```
    pub fn ac_sweep(&self, sweep: &AcSweep, backend: &Backend) -> Result<Vec<AcPoint>> {
        self.map_ac_frequencies(&sweep.frequencies()?, None, 20, backend, |point| point)
    }

    /// Frozen-state AC: solve `(G(x) + j 2πf C(x)) dx = b` with the
    /// Jacobians evaluated at a supplied time and state vector (for example
    /// an accepted transient endpoint) rather than at the DC bias.
    pub fn ac_sweep_at_state(
        &self,
        sweep: &AcSweep,
        t: f64,
        state: &[f64],
        backend: &Backend,
    ) -> Result<Vec<AcPoint>> {
        self.map_ac_frequencies_at_state(&sweep.frequencies()?, (t, state), 20, backend, |p| p)
    }

    /// Rows that carry branch currents rather than node voltages.
    pub fn branch_rows(&self) -> impl Iterator<Item = Node> + '_ {
        self.core
            .current_rows
            .iter()
            .enumerate()
            .filter_map(|(row, &current)| current.then_some(Node(row)))
    }
}

#[cfg(test)]
#[path = "sweep_tests.rs"]
mod tests;
