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

    // Read-only analyses start from this circuit's switches. The clone owns
    // any changes to them, but native device history needs explicit rollback.
    pub(super) fn with_sweep_state<T>(
        &self,
        run: impl FnOnce(&mut Circuit) -> Result<T>,
    ) -> Result<T> {
        if self.run_inputs.is_some() {
            return run(&mut self.analysis_start()?);
        }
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
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{api::AmsError, parse_netlist};

    #[test]
    fn wide_log_grids_cross_overflowing_frequency_ratios() -> Result<()> {
        let sweep = AcSweep {
            scale: AcScale::Dec,
            points: 1,
            start: 1e-300,
            stop: 1e300,
        };
        let dec = sweep.frequencies()?;
        assert_eq!(dec.len(), 601);
        assert_eq!((dec[0], dec[600]), (sweep.start, sweep.stop));
        for k in [300, 309, 500] {
            let expected = 10_f64.powi(k as i32 - 300);
            assert!((dec[k] / expected - 1.).abs() < 3e-13);
        }
        let oct = AcSweep {
            scale: AcScale::Oct,
            points: 1,
            start: f64::MIN_POSITIVE,
            stop: 2_f64.powi(1023),
        }
        .frequencies()?;
        assert_eq!(oct.len(), 2046);
        assert!(oct.windows(2).all(|w| w[1] == 2. * w[0]));
        Ok(())
    }

    #[test]
    fn ac_list_and_rf_ports_preserve_descending_repeated_samples() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let hz = [1e6, 1e3, 1e3, 1.];
        let c = parse_netlist("Vin in 0 AC 1\nR1 in out 1k\nC1 out 0 1u")?;
        let out = c.node("out").unwrap();
        let values = c.map_ac_frequencies_ref(&hz, None, 2, &Backend::Auto, |p| p.x[out.0])?;
        for (v, f) in values.iter().zip(hz) {
            let expected =
                Complex64::new(1., 0.) / Complex64::new(1., std::f64::consts::TAU * f * 1e-3);
            assert!((*v - expected).abs() < 1e-13);
        }
        for short in [true, false] {
            let mut b = CircuitBuilder::new();
            let a = b.node("a");
            b.rf_port(a, GROUND, 50., 0.)?;
            if short {
                b.voltage(a, GROUND, Source::Dc(0.));
            }
            let ports = b.build()?.port_sweep(&hz, &Backend::Sparse)?;
            assert_eq!(ports.len(), hz.len());
            for (p, f) in ports.iter().zip(hz) {
                assert_eq!(p.frequency_hz, f);
                let reflection = if short { -1. } else { 1. };
                assert!((p.s[0][0] - Complex64::new(reflection, 0.)).abs() < 1e-14);
                assert_eq!(p.y.is_none(), short);
                assert_eq!(p.z.is_some(), short);
                assert_eq!(p.c_b[0][0], Complex64::default());
            }
        }
        Ok(())
    }

    #[test]
    fn audit_tf_open_probe_in_driven_ladder() -> Result<()> {
        // The VCCS injects 2 A per volt, but presents no shunt admittance.
        let c = parse_netlist("Vin in 0 1\nVm a 0 0\nR1 a b 1k\nR2 b c 100\nG1 0 c in 0 2")?;
        let probe = SensOutput::Current("vm".into());
        let tf = c.dc_transfer_function(&probe, "vin", &Backend::Sparse)?;
        assert!((tf.gain - 2.).abs() < 1e-12, "{tf:?}");
        assert_eq!(tf.r_out, f64::INFINITY, "{tf:?}");
        Ok(())
    }

    fn command(text: &str) -> SpiceLine {
        SpiceLine {
            text: text.into(),
            source: None,
        }
    }

    #[test]
    fn deferred_list_uses_the_active_mixed_deck_temperature() -> Result<()> {
        use std::path::Path;
        let template = crate::SpiceTemplate::spectre(
            "simulator lang=spectre
vin (a 0) vsource dc=0
simulator lang=spice
.temp -0 27 77",
            Path::new("corner.scs"),
            Path::new("."),
            &mut Default::default(),
        )?
        .unwrap();
        let card = command(".dc vin LIST {0.4+temper*1m} 0.5");
        for (i, temp) in [-0.0_f64, 27., 77.].into_iter().enumerate() {
            let mut deck = template.point(i)?;
            let mut direct = deck.clone();
            direct.bind_dc_sweep(&command(".dc vin LIST {temper}"))?;
            assert_eq!(direct.dc.unwrap().start.to_bits(), temp.to_bits());
            deck.bind_dc_sweep(&card)?;
            assert_eq!(
                deck.dc.unwrap().start.to_bits(),
                (0.4 + temp * 1e-3).to_bits()
            );
        }
        Ok(())
    }

    #[test]
    fn deferred_dc_cannot_replace_a_measurement_grid() -> Result<()> {
        for first in ["dc V1 0 1 0.5", ".dc V1 LIST 0 1 0"] {
            let mut deck = SpiceDeck::default();
            deck.bind_dc_sweep(&command(first))?;
            for second in ["dc V2 0 1 0.5", ".dc V2 list 0 1 0"] {
                let err = deck.bind_dc_sweep(&command(second)).unwrap_err();
                assert!(err.to_string().contains("only one DC sweep"), "{err}");
            }
            assert_eq!(
                deck.dc
                    .map(|s| s.source)
                    .or_else(|| deck.dc_list.map(|s| s.0))
                    .unwrap(),
                "v1"
            );
        }
        Ok(())
    }

    #[test]
    fn deferred_comma_list_runs_all_loaded_divider_biases() -> Result<()> {
        let c = parse_netlist("Vin in 0 2\nR1 in out 1k\nR2 out 0 1k\nIload out 0 0.5m")?;
        let out = c.node("out").unwrap();
        let run = |card, workers| -> Result<_> {
            c.set_osdi_workers(workers);
            let mut deck = SpiceDeck::default();
            deck.bind_dc_sweep(&command(card))?;
            let (name, values) = deck.dc_list.unwrap();
            let points = c.dc_sweep_values(&name, &values, &Backend::Auto)?;
            assert_eq!(points.len(), 3);
            for (point, v) in points.iter().zip([1., 0.5, 1.5]) {
                assert!((point.x[out.0] - v).abs() < 1e-14);
            }
            assert_eq!(points[0].value.to_bits(), (-0.0_f64).to_bits());
            Ok(points
                .into_iter()
                .flat_map(|p| std::iter::once(p.value).chain(p.x))
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        let reference = run(".dc Iload list -0 1m -1m", 1)?;
        for workers in [1, 20] {
            assert_eq!(run(".dc Iload LIST, -0, 1m, -1m", workers)?, reference);
        }
        Ok(())
    }

    fn voltage_transfer(c: &Circuit, output: &str, input: &str) -> Result<TransferFunction> {
        let probe = SensOutput::Voltage(output.into(), "0".into());
        c.dc_transfer_function(&probe, input, &Backend::Sparse)
    }

    #[test]
    fn tf_loaded_inverting_amplifier() -> Result<()> {
        let c = parse_netlist(
            "Vin in 0 0.25\nRin in 0 10k\nEamp amp 0 in 0 -10\nRs amp out 1k\nRl out 0 4k",
        )?;
        let tf = voltage_transfer(&c, "out", "VIN")?;
        for (actual, expected) in [(tf.gain, -8.), (tf.r_in, 10000.), (tf.r_out, 800.)] {
            assert!((actual - expected).abs() < 1e-10, "{actual} vs {expected}");
        }
        Ok(())
    }

    #[test]
    fn tf_missing_ports_identify_the_unknown_name() -> Result<()> {
        let c = parse_netlist("Vin in 0 1\nRin in 0 1k")?;
        for (output, input, detail) in [
            ("absent", "Vin", "unknown output node absent"),
            ("in", "Vlost", "unknown independent source 'Vlost'"),
        ] {
            let err = voltage_transfer(&c, output, input).unwrap_err();
            assert!(
                matches!(err, AmsError::ProtocolViolation(ref msg) if msg.contains(detail)),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn tf_floating_output_has_no_dc_reference() -> Result<()> {
        let c = parse_netlist("Vin in 0 1\nC1 in out 1u")?;
        let err = voltage_transfer(&c, "out", "Vin").unwrap_err();
        assert!(
            matches!(err, AmsError::ProtocolViolation(ref msg)
            if msg.contains("singular") && msg.contains("out")),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn tf_singular_bias_is_an_error_even_for_an_isolated_load() -> Result<()> {
        let c = parse_netlist("Vin in 0 1\nVdup in 0 1\nRload out 0 1k")?;
        let err = voltage_transfer(&c, "out", "Vin").unwrap_err();
        assert!(
            matches!(err, AmsError::ProtocolViolation(ref msg)
            if msg.contains("singular")),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn tf_capacitor_blocks_dc_gain_but_preserves_port_resistances() -> Result<()> {
        let c = parse_netlist("Vin in 0 1\nRin in 0 1k\nC1 in out 1u\nRout out 0 2k")?;
        let tf = voltage_transfer(&c, "out", "Vin")?;
        assert_eq!(tf.gain, 0.);
        assert!((tf.r_in - 1000.).abs() < 1e-10);
        assert!((tf.r_out - 2000.).abs() < 1e-10);
        Ok(())
    }

    #[test]
    fn tf_open_ladder_draws_exactly_zero_current() -> Result<()> {
        let c =
            parse_netlist("Vin in 0 1\nR1 in mid 1k\nC1 mid 0 1p\nR2 mid out 100\nC2 out 0 1p")?;
        let voltage = voltage_transfer(&c, "out", "Vin")?;
        assert_eq!(voltage.gain, 1.);
        assert_eq!(voltage.r_in, f64::INFINITY);
        assert!((voltage.r_out - 1100.).abs() < 1e-10);
        let drop = SensOutput::Voltage("in".into(), "out".into());
        assert_eq!(
            c.dc_transfer_function(&drop, "Vin", &Backend::Sparse)?.gain,
            0.
        );

        let probe = SensOutput::Current("Vin".into());
        let tf = c.dc_transfer_function(&probe, "Vin", &Backend::Sparse)?;
        assert_eq!(tf.gain, 0.);
        assert_eq!(tf.r_in, f64::INFINITY);
        assert_eq!(tf.r_out, f64::INFINITY);
        Ok(())
    }

    #[test]
    fn tf_open_probe_carries_the_injected_current() -> Result<()> {
        let c = parse_netlist("Vm 0 in 0\nR1 in mid 1k\nR2 mid out 100\nIin 0 out 0")?;
        let probe = SensOutput::Current("Vm".into());
        let tf = c.dc_transfer_function(&probe, "Iin", &Backend::Sparse)?;
        assert_eq!(tf.gain, -1.);
        assert!((tf.r_in - 1100.).abs() < 1e-10);
        assert_eq!(tf.r_out, f64::INFINITY);
        Ok(())
    }

    #[test]
    fn tf_distinguishes_a_weak_load_from_resistance_overflow() -> Result<()> {
        let c = parse_netlist("Vin in 0 1\nRload in 0 1e18")?;
        let probe = SensOutput::Current("Vin".into());
        let tf = c.dc_transfer_function(&probe, "Vin", &Backend::Sparse)?;
        assert!((tf.gain + 1e-18).abs() < 1e-30);
        assert!((tf.r_in - 1e18).abs() < 256.);
        assert!((tf.r_out - 1e18).abs() < 256.);

        // This finite shunt conductance has no representable reciprocal.
        let c = parse_netlist("Vin in 0 0\nGload in 0 in 0 1e-310")?;
        let err = voltage_transfer(&c, "in", "Vin").unwrap_err();
        assert!(
            matches!(err, AmsError::ProtocolViolation(ref msg)
            if msg.contains("resistance overflow")),
            "{err}"
        );
        Ok(())
    }

    #[test]
    fn secants_require_bounded_steps_in_the_same_direction() {
        for sign in [1., -1.] {
            assert_eq!(secant_ratio(0., sign, 1.5 * sign), Some(0.5));
            assert_eq!(secant_ratio(0., sign, 3. * sign), Some(2.));
            assert_eq!(secant_ratio(0., sign, 3.01 * sign), None);
            assert_eq!(secant_ratio(0., sign, 0.), None);
            assert_eq!(secant_ratio(0., sign, sign), None);
            assert_eq!(secant_ratio(sign, sign, 0.), None);
        }
        assert_eq!(secant_ratio(-1e308, 1e308, 1.1e308), None);
        assert_eq!(secant_ratio(0., f64::MIN_POSITIVE, f64::MAX), None);
    }

    #[test]
    fn smooth_secants_follow_unequal_intervals_and_discard_stale_curvature() -> Result<()> {
        use crate::{CircuitBuilder, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.diode(p, GROUND, 1e-15, 0.025);
        let c = b.build()?;
        let mut predictor = DcPredictor::default();
        let mut predict = |points: [(f64, f64); 3], next| {
            let history = points
                .iter()
                .rev()
                .map(|(v, x)| (*v, std::slice::from_ref(x)));
            predictor.predict(&c, next, history).map(|x| x[0])
        };
        // x = v^2. Both directions have unequal steps.
        assert_eq!(predict([(4., 16.), (5., 25.), (7., 49.)], 7.5), Some(56.25));
        assert_eq!(predict([(8., 64.), (7., 49.), (5., 25.)], 4.), Some(16.));
        // The previous interval repeated, reversed, or was too small.
        // A sharp change in the response also keeps the two-point seed.
        for older in [(5., 25.), (6., 36.), (4.5, 20.25), (4., 26.), (4., 24.)] {
            assert_eq!(predict([older, (5., 25.), (7., 49.)], 8.), Some(61.));
        }
        // A longer next step can amplify even a moderate change of slope.
        assert_eq!(predict([(4., 17.5), (5., 25.), (7., 49.)], 11.), Some(97.));
        let points = [(4., 16.), (5., 25.), (7., 49.)];
        for next in [7., 6., 12.] {
            assert_eq!(predict(points, next), None);
        }
        assert_eq!(predict([(0., 1.), (1., 1.), (2., 1.)], 3.), None);
        assert_eq!(predict([(0., 0.), (1., 0.), (2., f64::MAX)], 3.), None);
        Ok(())
    }

    #[test]
    fn diode_sweep_preserves_quadratic_curve_bits() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        let q = b.node("q");
        b.diode(p, GROUND, 1e-15, 0.025);
        b.resistor(q, p, 100.);
        b.named_current("bias", GROUND, q, Source::Dc(0.), Default::default())?;
        let c = b.build()?;
        assert!(c.can_predict_dc());
        // Round-tripping samples from before scratch reuse. The smooth stretch
        // admits quadratic seeds, then a repeat and reversal discard them.
        let values = [1e-3, 1.02e-3, 1.04e-3, 1.06e-3, 1.08e-3, 1.08e-3, 1.01e-3];
        let expected = [
            [0.6907755278982387, 0.7907755278982386],
            [0.6912705935806427, 0.7932705935806427],
            [0.6917560457270698, 0.7957560457270698],
            [0.6922322506013368, 0.7982322506013367],
            [0.6926995539266401, 0.80069955392664],
            [0.6926995539266401, 0.80069955392664],
            [0.6910242861695677, 0.7920242861695677],
        ];
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let points = c.dc_sweep_values("bias", &values, &Backend::Auto)?;
            assert_eq!(points.len(), values.len());
            for ((point, value), voltages) in points.iter().zip(values).zip(expected) {
                assert_eq!(point.value.to_bits(), value.to_bits());
                let actual = [point.x[p.0], point.x[q.0]];
                assert_eq!(
                    actual.map(f64::to_bits),
                    voltages.map(f64::to_bits),
                    "I={value}"
                );
            }
        }
        Ok(())
    }

    fn axis(source: &str, start: f64, stop: f64, step: f64) -> DcSweep {
        DcSweep {
            source: source.into(),
            start,
            stop,
            step,
        }
    }

    // Round-tripping output voltages from the original nested sweep. Check
    // every MNA unknown and both axes, including the first point of each row.
    fn check_surface<const N: usize>(
        c: &Circuit,
        inner: DcSweep,
        outer: DcSweep,
        outputs: [[f64; 4]; 4],
        solution: impl Fn(f64, f64) -> [f64; N],
    ) -> Result<()> {
        use crate::circuit::workspace_tests::ALLOCATIONS;

        let columns = inner.values()?;
        let rows = outer.values()?;
        assert_eq!((columns.len(), rows.len()), (4, 4));
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            let points = c.dc_sweep_nested(&inner, &outer, &Backend::Auto)?;
            assert_eq!(points.len(), columns.len() * rows.len());
            for (i, point) in points.iter().enumerate() {
                let (row, col) = (i / columns.len(), i % columns.len());
                let x = columns[col];
                let y = rows[row];
                assert_eq!(point.inner.to_bits(), x.to_bits());
                assert_eq!(point.outer.to_bits(), y.to_bits());
                let expected = solution(outputs[row][col], x);
                assert_eq!(point.x.len(), N);
                for (j, (&actual, expected)) in point.x.iter().zip(expected).enumerate() {
                    assert_eq!(
                        actual.to_bits(),
                        expected.to_bits(),
                        "workers={workers}, inner={x}, outer={y}, unknown={j}"
                    );
                }
            }
        }

        // Extend every row after warming Newton. Each extra point owns one
        // solution vector, even when the bias needs multiple block solves.
        c.set_osdi_workers(1);
        let count = |axis: &DcSweep| -> Result<usize> {
            ALLOCATIONS.set(Some(0));
            let result = c.dc_sweep_nested(axis, &outer, &Backend::Auto);
            let allocations = ALLOCATIONS.take().unwrap();
            assert_eq!(result?.len(), axis.values()?.len() * rows.len());
            Ok(allocations)
        };
        let longer = DcSweep {
            stop: inner.step.mul_add(7., inner.start),
            ..inner.clone()
        };
        assert_eq!(count(&longer)?, count(&inner)? + 4 * rows.len());
        Ok(())
    }

    #[test]
    fn nested_warm_sweep_restores_the_first_columns_switch_state() -> Result<()> {
        let run = |workers| -> Result<_> {
            let c = parse_netlist(
                "Vrow row 0 0
Vcol ctl row 0
I1 0 out 1m
S1 out 0 ctl 0 2 20 0.5 0.25
D1 out 0 1p 25m",
            )?;
            c.set_osdi_workers(workers);
            let out = c.node("out").unwrap().0;
            // Each row ends with the switch off. At 0.5 V the first column
            // must inherit the on state from 1 V, even inside the deadband.
            let columns = axis("vcol", -0., -32., -32.);
            let rows = axis("vrow", 1., -0., -0.5);
            let points = c.dc_sweep_nested(&columns, &rows, &Backend::Sparse)?;
            assert_eq!(points.len(), 6);
            // The last row stays off, so no switch re-solve masks the
            // subdivision of the 32 V jump beyond the warm Newton limit.
            let stats = c.dc_stats();
            assert_eq!(stats.stage, 2);
            assert_eq!(stats.steps.sources, 4);
            assert!(stats.portfolio_index.is_none());
            let mut bits = Vec::new();
            for (i, point) in points.iter().enumerate() {
                let inner = [-0.0_f64, -32.][i % 2];
                let outer = [1.0_f64, 0.5, -0.][i / 2];
                assert_eq!(point.inner.to_bits(), inner.to_bits());
                assert_eq!(point.outer.to_bits(), outer.to_bits());
                let expected = if i == 0 || i == 2 { 0.002 } else { 0.020 };
                assert!((point.x[out] - expected).abs() < 1e-9, "point {i}");
                bits.extend(point.x.iter().map(|v| v.to_bits()));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn nested_warm_sweep_subdivides_only_the_moving_scaled_source() -> Result<()> {
        use crate::{CircuitBuilder, Source, TabulatedPassive, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("out");
        b.device(Box::new(TabulatedPassive::resistor(
            [p, GROUND],
            300.,
            &[0.5, 0.75],
            &[300.],
            &[1., 0.25],
        )?));
        b.named_current_scaled("drive", GROUND, p, Source::Dc(0.), Default::default(), 2.)?;
        b.named_current("offset", GROUND, p, Source::Dc(0.), Default::default())?;
        let c = b.build()?;
        // Net current goes from -1 to +1 A. Only the scaled quarter
        // steps hit the knee at 0.5 V before Newton starts cycling.
        let drive = axis("drive", -1., -0., 1.);
        let offset = axis("offset", 1., 1., 1.);
        for workers in [1, 20] {
            c.set_osdi_workers(workers);
            for (inner, outer, moving_inner) in [(&drive, &offset, true), (&offset, &drive, false)]
            {
                let points = c.dc_sweep_nested(inner, outer, &Backend::Sparse)?;
                assert_eq!(points.len(), 2);
                assert_eq!(c.dc_stats().stage, 2);
                assert_eq!(c.dc_stats().steps.sources, 4);
                for (point, (bias, voltage)) in points.iter().zip([(-1_f64, -1_f64), (-0., 0.625)])
                {
                    let (x, y) = if moving_inner { (bias, 1.) } else { (1., bias) };
                    assert_eq!(point.inner.to_bits(), x.to_bits());
                    assert_eq!(point.outer.to_bits(), y.to_bits());
                    assert_eq!(point.x[p.0].to_bits(), voltage.to_bits());
                }
            }
        }
        Ok(())
    }

    #[test]
    fn nested_diode_surface_is_bit_exact() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.diode(p, GROUND, 1e-15, 0.025);
        for source in ["bias", "offset"] {
            b.named_current(source, GROUND, p, Source::Dc(0.), Default::default())?;
        }
        let c = b.build()?;
        assert!(c.can_predict_dc());
        check_surface(
            &c,
            axis("bias", 1e-3, 1.06e-3, 2e-5),
            axis("offset", 3e-5, 0., -1e-5),
            [
                [
                    0.6915144979542767,
                    0.6919952820024733,
                    0.6924669941100825,
                    0.692929970304263,
                ],
                [
                    0.6912705935806428,
                    0.6917560457270698,
                    0.6922322506013366,
                    0.6926995539266401,
                ],
                [
                    0.6910242861695677,
                    0.6915144979542766,
                    0.6919952820024733,
                    0.6924669941100825,
                ],
                [
                    0.6907755278982388,
                    0.6912705935806427,
                    0.6917560457270698,
                    0.6922322506013368,
                ],
            ],
            |voltage, _| [voltage],
        )
    }

    #[test]
    fn nested_mos_surface_is_bit_exact() -> Result<()> {
        use crate::{CircuitBuilder, Mos1, MosType, Source, GROUND};
        let mut b = CircuitBuilder::new();
        let d = b.node("d");
        let g = b.node("g");
        b.mos1(Mos1::new(MosType::Nmos, d, g, GROUND, GROUND));
        b.resistor(d, GROUND, 1e3);
        b.named_voltage("vg", g, GROUND, Source::Dc(0.), Default::default())?;
        b.named_current("id", GROUND, d, Source::Dc(0.), Default::default())?;
        let c = b.build()?;
        assert!(!c.can_predict_dc());
        check_surface(
            &c,
            axis("vg", 0.4, 1.3, 0.3),
            axis("id", 0.5e-3, 1.1e-3, 0.2e-3),
            [
                [
                    0.49999999949,
                    0.46845721376294097,
                    0.3649018536201263,
                    0.2927868983188217,
                ],
                [
                    0.69999999929,
                    0.6683322916393931,
                    0.5470992772593859,
                    0.4262275031038944,
                ],
                [
                    0.89999999909,
                    0.8682073695158452,
                    0.7464918613628854,
                    0.5733219905954644,
                ],
                [
                    1.0999999988900002,
                    1.0680824473922974,
                    0.9458886857696581,
                    0.7395916122067494,
                ],
            ],
            |drain, gate| [drain, gate, 0.],
        )
    }

    fn npn_circuit() -> Result<Circuit> {
        parse_netlist("Vbias b 0 0\nVc c 0 1\nQ1 c b 0 qm\n.model qm npn(is=1e-16 bf=100)")
    }

    #[test]
    fn transistor_sweep_matches_fresh_block_solves_bit_for_bit() -> Result<()> {
        let values = [0.48, 0.52, 0.56, 0.60, 0.64, 0.68, 0.72];
        let mut reference = npn_circuit()?;
        assert!(!reference.can_predict_dc());
        reference.set_osdi_workers(1);
        // Each operating_point gets fresh block and residual storage. Carry
        // only the last accepted solution, just as the sweep does for a BJT.
        let mut expected = Vec::new();
        for value in values {
            let guess = expected.last().map(Vec::as_slice);
            expected.push(reference.operating_point(
                guess,
                Some(("Vbias", value)),
                &Backend::Auto,
            )?);
        }
        for workers in [1, 20] {
            let c = npn_circuit()?;
            c.set_osdi_workers(workers);
            let points = c.dc_sweep_values("Vbias", &values, &Backend::Auto)?;
            assert_eq!(points.len(), values.len());
            for ((point, value), x) in points.iter().zip(values).zip(&expected) {
                assert_eq!(point.value.to_bits(), value.to_bits());
                assert_eq!(point.x.len(), x.len());
                for (row, (a, b)) in point.x.iter().zip(x).enumerate() {
                    assert_eq!(a.to_bits(), b.to_bits(), "Vbias={value}, row={row}");
                }
            }
        }
        Ok(())
    }

    #[test]
    fn settled_sweep_allocates_only_one_solution_per_extra_point() -> Result<()> {
        use crate::circuit::workspace_tests::ALLOCATIONS;

        let c = npn_circuit()?;
        c.set_osdi_workers(1);
        // Repeated biases still evaluate every block and check convergence,
        // but require no new block factors. Warm the sparse Newton workspace.
        let values = [0.60; 28];
        c.dc_sweep_values("Vbias", &values[..4], &Backend::Sparse)?;
        let count = |values: &[f64]| -> Result<usize> {
            ALLOCATIONS.set(Some(0));
            let result = c.dc_sweep_values("Vbias", values, &Backend::Sparse);
            let allocations = ALLOCATIONS.take().unwrap();
            assert_eq!(result?.len(), values.len());
            Ok(allocations)
        };
        let short = count(&values[..4])?;
        assert_eq!(count(&values)?, short + values.len() - 4);
        Ok(())
    }

    #[test]
    fn adjacent_sparse_biases_share_one_analysis_and_reduce_newton_work() -> Result<()> {
        use crate::linear::SPARSE_ANALYSES;
        use crate::{CircuitBuilder, Source, GROUND};

        let build = || -> Result<_> {
            let mut b = CircuitBuilder::new();
            let p = b.node("out");
            b.diode(p, GROUND, 1e-15, 0.025);
            b.named_current("code", GROUND, p, Source::Dc(0.), Default::default())?;
            b.resistor(p, GROUND, 1e4);
            let mut previous = p;
            for _ in 1..48 {
                let next = b.private_node();
                b.resistor(previous, next, 10.);
                b.resistor(next, GROUND, 1e6);
                previous = next;
            }
            // A downstream block disables secants and would normally
            // trigger a separate sparse analysis of the ladder per bias.
            let sense = b.node("sense");
            b.vccs(sense, GROUND, previous, GROUND, 1e-4);
            b.resistor(sense, GROUND, 1e4);
            b.build()
        };
        let values: Vec<_> = (0..256).map(|i| 1e-6 * i as f64).collect();
        let mut cold = build()?;
        cold.set_osdi_workers(1);
        let mut cold_iterations = 0;
        for &value in &values {
            cold.operating_point(None, Some(("code", value)), &Backend::Sparse)?;
            cold_iterations += cold.dc_stats().iterations;
        }
        let run = |workers| -> Result<_> {
            let c = build()?;
            assert!(!c.can_predict_dc());
            c.set_osdi_workers(workers);
            let before = SPARSE_ANALYSES.get();
            let points = c.dc_sweep_values("code", &values, &Backend::Sparse)?;
            assert_eq!(points.len(), values.len());
            assert_eq!(SPARSE_ANALYSES.get() - before, 1);
            // At zero bias every block is already balanced. From there
            // each Newton iteration uses one full-system sparse solve.
            let (full, updates) = c.sparse_calls();
            assert_eq!(full, 1);
            assert!(updates >= values.len() as u64);
            assert!(
                full + updates < cold_iterations as u64,
                "{} warm iterations vs {cold_iterations} cold",
                full + updates
            );
            let mut bits = Vec::new();
            let source = c.sweep_source("code")?;
            for (point, &value) in points.iter().zip(&values) {
                assert_eq!(point.value.to_bits(), value.to_bits());
                let terms = DcTerms {
                    swept: Some(source.swept(value)?),
                    ..DcTerms::CLEAN
                };
                assert!(c.dc_balanced(0., &point.x, terms)?);
                bits.extend(point.x.iter().map(|x| x.to_bits()));
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn hysteretic_jump_restarts_cold_with_the_accepted_switch_state() -> Result<()> {
        let build = || {
            parse_netlist("Vctl ctl 0 0\nI1 0 out 1m\nS1 out 0 ctl 0 2 20 0.5 0.2\nD1 out 0 1p 25m")
        };
        let mut cold = build()?;
        cold.switch_mut(0).on = true;
        let expected = cold.operating_point(None, Some(("vctl", 0.5)), &Backend::Sparse)?;
        let run = |workers| -> Result<_> {
            let c = build()?;
            c.set_osdi_workers(workers);
            // The 15.5 V jump takes fifteen 1 V corrections, one half-volt
            // correction and a final convergence check on the warm path.
            // Resetting the switch in the deadband would change the branch.
            let points = c.dc_sweep_values("vctl", &[16., 0.5], &Backend::Sparse)?;
            assert_eq!(c.dc_stats().iterations, 17);
            assert_eq!(c.dc_stats().stage, 0);
            assert!(points[1]
                .x
                .iter()
                .zip(&expected)
                .all(|(a, b)| a.to_bits() == b.to_bits()));
            let cycle = c.dc_sweep_values("vctl", &[16., 0.5, -0., 0., 0.5], &Backend::Sparse)?;
            assert_eq!(cycle[2].value.to_bits(), (-0_f64).to_bits());
            assert_eq!(cycle[3].value.to_bits(), 0_f64.to_bits());
            let out = c.node("out").unwrap().0;
            assert!(cycle[1].x[out] < 0.003 && cycle[4].x[out] > 0.019);
            Ok(cycle
                .into_iter()
                .flat_map(|p| p.x)
                .map(f64::to_bits)
                .collect::<Vec<_>>())
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn smooth_diode_sweeps_reduce_newton_work_on_both_axes() -> Result<()> {
        use crate::{CircuitBuilder, Source, GROUND};
        let run = |workers| -> Result<_> {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.diode(p, GROUND, 1e-15, 0.025);
            for source in ["bias", "offset"] {
                b.named_current(source, GROUND, p, Source::Dc(0.), Default::default())?;
            }
            let c = b.build()?;
            c.set_osdi_workers(workers);
            let fixed = DcSweep {
                source: "offset".into(),
                start: 0.,
                stop: 0.,
                step: 1.,
            };
            let mut bits = Vec::new();
            for (start, stop, step) in [(1e-3, 1.06e-3, 2e-5), (1.06e-3, 1e-3, -2e-5)] {
                let sweep = DcSweep {
                    source: "bias".into(),
                    start,
                    stop,
                    step,
                };
                let values = sweep.values()?;
                // The shorter sweep reaches the same endpoint with only
                // two previous biases available for the final Newton solve.
                c.dc_sweep_values("bias", &values[1..], &Backend::Auto)?;
                let two_point = c.dc_stats().iterations;
                let points = c.dc_sweep(&sweep, &Backend::Auto)?;
                assert!(c.dc_stats().iterations < two_point);
                assert_eq!(points.len(), values.len());
                for (point, value) in points.iter().zip(values) {
                    assert_eq!(point.value.to_bits(), value.to_bits());
                    let expected = 0.025 * (point.value / 1e-15).ln_1p();
                    assert!((point.x[p.0] - expected).abs() < 1e-12);
                    bits.push((point.value.to_bits(), point.x[p.0].to_bits()));
                }
                for (inner, outer) in [(&fixed, &sweep), (&sweep, &fixed)] {
                    let nested = c.dc_sweep_nested(inner, outer, &Backend::Auto)?;
                    assert!(c.dc_stats().iterations < two_point);
                    assert_eq!(points.len(), nested.len());
                    for (point, sample) in points.iter().zip(nested) {
                        assert_eq!(point.x[p.0].to_bits(), sample.x[p.0].to_bits());
                    }
                }
            }
            Ok(bits)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn speculative_linear_failures_are_retryable() {
        for msg in [
            "singular dense matrix pivot",
            "singular sparse pivot at ordered column 0",
            "singular matrix: excessive row-scaled CSC residual",
            "non-finite linear solution",
            "non-finite CSC residual",
            "non-finite sparse factor entry at ordered column 17",
            "linear solve failed backward error check",
            "linear solve failed backward error check (eta=1e-3, estimated kappa_1=inf)",
            "CSC solve failed backward error check (eta=1e-1, estimated kappa_1=1e18)",
        ] {
            assert!(retryable_prediction_error(msg), "{msg}");
        }
        assert!(!retryable_prediction_error("invalid Schur border"));
        assert!(!retryable_prediction_error("OSDI: EvalFailed"));
    }

    #[test]
    fn tabulated_negative_differential_resistance_disables_secants() -> Result<()> {
        use crate::{CircuitBuilder, TabulatedPassive, GROUND};
        for (resistances, allowed) in [([1., 1.5], true), ([1., 3.], false)] {
            let mut b = CircuitBuilder::new();
            let p = b.node("p");
            b.device(Box::new(TabulatedPassive::resistor(
                [p, GROUND],
                300.,
                &[1., 2.],
                &[300.],
                &resistances,
            )?));
            assert_eq!(b.build()?.can_predict_dc(), allowed);
        }
        Ok(())
    }

    #[test]
    fn secant_in_saturation_retries_from_last_bias() -> Result<()> {
        use crate::{
            CircuitBuilder, DeviceEval, EvalFlags, EvalPoint, LocalStamp, Node, Source, GROUND,
        };
        use std::sync::{atomic::Ordering, Arc};
        struct Load([Node; 2], Arc<AtomicBool>);
        impl DeviceEval for Load {
            // This fixture is monotone over the positive sweep range.
            fn allows_dc_prediction(&self) -> bool {
                true
            }
            fn nodes(&self) -> &[Node] {
                &self.0
            }
            fn has_nonlinear_resist(&self) -> bool {
                true
            }
            fn has_nonlinear_charge(&self) -> bool {
                false
            }
            fn evaluate(&self, p: &EvalPoint<'_>, s: &mut LocalStamp) -> EvalFlags {
                let v = p.x[0] - p.x[1];
                let (i, g) = if v >= 2. {
                    self.1.store(true, Ordering::Relaxed);
                    (3., 0.)
                } else {
                    (0.5 * v * (v + 1.), v + 0.5)
                };
                s.f.copy_from_slice(&[i, -i]);
                s.jf.copy_from_slice(&[g, -g, -g, g]);
                EvalFlags::default()
            }
        }
        // The first two solutions are 0 and 1 V. Their secant predicts
        // 2 V, where the Jacobian is singular. Starting at 1 V converges.
        let hit = Arc::new(AtomicBool::new(false));
        let mut b = CircuitBuilder::new();
        let p = b.node("p");
        b.device(Box::new(Load([p, GROUND], hit.clone())));
        b.named_current("i", GROUND, p, Source::Dc(0.), Complex64::default())?;
        let sweep = DcSweep {
            source: "i".into(),
            start: 0.,
            stop: 2.,
            step: 1.,
        };
        let c = b.build()?;
        let points = c.dc_sweep(&sweep, &Backend::Auto)?;
        assert!(hit.load(Ordering::Relaxed));
        assert_eq!(c.dc_stats().stage, 0);
        assert!((points[2].x[p.0] - (17_f64.sqrt() - 1.) / 2.).abs() < 1e-12);
        Ok(())
    }

    #[test]
    fn explicit_biases_continue_switch_history_like_a_step_grid() -> Result<()> {
        let text = "simulator lang=spectre
Vctl (ctl 0) vsource dc=0
Vin (in 0) vsource dc=1
R1 (in out) resistor r=1k
simulator lang=spice
S1 out 0 ctl 0 sm
.model sm sw(ron=1k roff=1g vt=0.5 vh=0.2)
simulator lang=spectre
";
        let deck = crate::parse_spice_str(
            &format!(
                "{text}bias sweep dev=Vctl param=dc values=[1 0.75 0.5 0.25 0] {{
point dc
}}"
            ),
            None,
        )?;
        let grid = crate::parse_spice_str(
            &format!("{text}bias dc dev=Vctl start=1 stop=0 step=-0.25"),
            None,
        )?;
        let irregular = crate::parse_spice_str(
            &format!("{text}bias dc dev=Vctl values=[0.5 1 0.5 0.5 0 0.5]"),
            None,
        )?;
        let (source, values) = irregular.dc_list.as_ref().unwrap();
        let run = |workers| -> Result<_> {
            let c = unsafe { deck.build_circuit()? };
            c.set_osdi_workers(workers);
            let node = c.node("out").unwrap().0;
            let stepped = c.dc_sweep(grid.dc.as_ref().unwrap(), &Backend::Auto)?;
            let listed = c.dc_sweep(deck.dc.as_ref().unwrap(), &Backend::Auto)?;
            assert_eq!(listed.len(), 5);
            assert_eq!(listed[2].x[node], 0.5);
            assert!(listed[3].x[node] > 0.99);
            let bits = |points: Vec<DcPoint>| {
                points
                    .into_iter()
                    .flat_map(|p| p.x)
                    .map(f64::to_bits)
                    .collect::<Vec<_>>()
            };
            let result = bits(listed);
            assert_eq!(result, bits(stepped));
            let cycle = c.dc_sweep_values(source, values, &Backend::Auto)?;
            assert!(cycle[0].x[node] > 0.99 && cycle[5].x[node] > 0.99);
            assert_eq!(cycle[2].x[node], 0.5);
            assert_eq!(cycle[3].x[node], 0.5);
            Ok(result)
        };
        assert_eq!(run(1)?, run(20)?);
        Ok(())
    }

    #[test]
    fn dc_grid_supports_signed_steps_and_exact_decimal_endpoints() {
        let values = |start, stop, step| axis("v", start, stop, step).values();
        assert_eq!(values(0., 0.3, 0.1).unwrap(), [0., 0.1, 0.2, 0.3]);
        assert_eq!(values(1., 0., -0.3).unwrap().len(), 4);
        for step in [-1., 1.] {
            assert_eq!(values(3., 3., step).unwrap(), [3.]);
        }
        assert_eq!(values(-1e308, 1e308, 1e308).unwrap(), [-1e308, 0., 1e308]);
        assert!(values(1e16, 1e16 + 4., 1.).is_err());
    }

    fn assert_invalid_dc_grid(c: &Circuit, sweep: DcSweep, reason: &str) {
        let err = sweep.values().unwrap_err();
        let context = format!(
            "source={}, start={:?}, stop={:?}, step={:?}",
            sweep.source, sweep.start, sweep.stop, sweep.step
        );
        assert!(
            matches!(&err, AmsError::ProtocolViolation(msg)
                if msg.contains("invalid DC sweep") && msg.contains(reason) && msg.contains(&context)),
            "{sweep:?}: {err}"
        );
        assert_eq!(c.dc_sweep(&sweep, &Backend::Auto).unwrap_err(), err);
        let valid = axis("v2", 0., 1., 1.);
        for (inner, outer) in [(&sweep, &valid), (&valid, &sweep)] {
            assert_eq!(
                c.dc_sweep_nested(inner, outer, &Backend::Auto).unwrap_err(),
                err
            );
        }
    }

    #[test]
    fn dc_rejects_zero_steps_even_at_equal_bounds() -> Result<()> {
        let c = parse_netlist("V1 x 0 0\nV2 y 0 0")?;
        for step in [0., -0.] {
            for stop in [1., 0., -1.] {
                assert_invalid_dc_grid(&c, axis("V1", 0., stop, step), "step must be nonzero");
            }
        }
        Ok(())
    }

    #[test]
    fn dc_rejects_steps_away_from_stop_in_both_directions() -> Result<()> {
        let c = parse_netlist("V1 x 0 0\nV2 y 0 0")?;
        assert_invalid_dc_grid(&c, axis("V1", 0., 1., -0.1), "step must be positive");
        assert_invalid_dc_grid(&c, axis("V1", 1., 0., 0.1), "step must be negative");
        Ok(())
    }

    #[test]
    fn dc_rejects_nonfinite_start_stop_and_step() -> Result<()> {
        let c = parse_netlist("V1 x 0 0\nV2 y 0 0")?;
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert_invalid_dc_grid(&c, axis("V1", bad, 1., 1.), "start must be finite");
            assert_invalid_dc_grid(&c, axis("V1", 0., bad, 1.), "stop must be finite");
            assert_invalid_dc_grid(&c, axis("V1", 0., 0., bad), "step must be finite");
        }
        Ok(())
    }

    #[test]
    fn nested_dc_rejects_duplicate_sources_case_insensitively() -> Result<()> {
        let c = parse_netlist("V1 x 0 0")?;
        let inner = axis("V1", 0., 1., 1.);
        for name in ["V1", "v1"] {
            let outer = axis(name, 1., 0., -1.);
            let err = c
                .dc_sweep_nested(&inner, &outer, &Backend::Auto)
                .unwrap_err();
            assert!(
                matches!(&err, AmsError::ProtocolViolation(msg)
                    if msg.contains("duplicate source") && msg.contains("inner=V1")
                        && msg.contains(&format!("outer={name}"))),
                "{err}"
            );
        }
        Ok(())
    }

    #[test]
    fn deferred_dc_and_linear_steps_share_zero_but_list_keeps_its_sign() -> Result<()> {
        let mut deck = SpiceDeck::default();
        deck.bind_dc_sweep(&command("dc V1 -0.009 0.009 0.001"))?;
        let values = deck.dc.unwrap().values()?;
        assert_eq!(values.len(), 19);
        assert_eq!(values[9].to_bits(), 0);
        let mut grid = crate::SweepGrid::default();
        grid.take_card(".step", "param p -0.009 0.009 0.001", |s| {
            Ok(s.parse::<f64>().unwrap())
        })?;
        assert_eq!(grid.coordinates(9)?["p"].to_bits(), 0);

        let mut list = SpiceDeck::default();
        list.bind_dc_sweep(&command(".dc V1 LIST -1 -0 1"))?;
        assert_eq!(list.dc_list.unwrap().1[1].to_bits(), (-0_f64).to_bits());
        Ok(())
    }

    #[test]
    fn dc_zero_crossing_is_exact_only_for_aligned_grids() -> Result<()> {
        let c = parse_netlist("V1 x 0 0\nR1 x 0 1k")?;
        let x = c.node("x").unwrap().0;
        for step in [0.001_f64, -0.001] {
            let start = 0.009_f64.copysign(-step);
            let sweep = axis("v1", start, 12. * step, step);
            let grid = sweep.values()?;
            assert_eq!(grid[9].to_bits(), 0);
            for k in [8, 10] {
                assert_eq!(grid[k], step.mul_add(k as f64, start));
            }
            let off = start + step * 1e-10;
            assert_eq!(
                axis("v1", off, -start, step).values()?[9],
                step.mul_add(9., off)
            );
            let run = |workers| -> Result<_> {
                c.set_osdi_workers(workers);
                let points = c.dc_sweep(&sweep, &Backend::Auto)?;
                assert_eq!(points[9].x[x], 0.);
                Ok(points
                    .iter()
                    .flat_map(|p| p.x.iter().map(|v| v.to_bits()))
                    .collect::<Vec<_>>())
            };
            assert_eq!(run(1)?, run(20)?);
        }
        assert_eq!(
            axis("v1", -0., 1., 1.).values()?[0].to_bits(),
            (-0_f64).to_bits()
        );
        assert_eq!(
            axis("v1", -1., -0., 1.).values()?[1].to_bits(),
            (-0_f64).to_bits()
        );
        Ok(())
    }

    #[test]
    fn dc_decimal_grids_snap_only_roundoff_at_the_stop() -> Result<()> {
        let sweep = |start, stop, step| DcSweep {
            source: "v1".into(),
            start,
            stop,
            step,
        };
        for (a, b, h) in [
            (1.1, 1.2, 0.05),
            (1.2, 1.1, -0.05),
            (1e12 + 0.1, 1e12 + 0.2, 0.05),
        ] {
            let grid = sweep(a, b, h).values()?;
            assert_eq!(grid, [a, h.mul_add(1., a), b]);
            assert_eq!(sweep(a, a + h * 0.1, h).values()?, [a]);
            assert_eq!(sweep(a, a + h * 0.75, h).values()?, [a]);
        }
        for h in [0.05, -0.05] {
            let start = 1.1;
            let stop = start + 2. * h;
            let before = sweep(start, stop - h * 1e-10, h).values()?;
            assert_eq!(before.len(), 2);
            let after = sweep(start, stop + h * 1e-10, h).values()?;
            assert_eq!(after[2], stop);
        }
        assert_eq!(sweep(1e15, 1e15 + 1.75, 1.).values()?.len(), 2);
        let c = crate::parse_netlist("V1 x 0 0\nV2 y 0 0")?;
        let outer = DcSweep {
            source: "v2".into(),
            ..sweep(1.2, 1.1, -0.05)
        };
        let points = c.dc_sweep_nested(&sweep(1.1, 1.2, 0.05), &outer, &Backend::Auto)?;
        assert_eq!(points.len(), 9);
        assert_eq!((points[8].inner, points[8].outer), (1.2, 1.1));
        Ok(())
    }

    fn assert_invalid_ac_grid(sweep: AcSweep, reason: &str) {
        let err = sweep.frequencies().unwrap_err();
        assert!(
            matches!(&err, AmsError::ProtocolViolation(msg)
                if msg.contains("invalid AC frequency sweep")
                    && msg.contains(sweep.scale.name()) && msg.contains(reason)
                    && msg.contains(&format!("points={}", sweep.points))),
            "{sweep:?}: {err}"
        );
    }

    #[test]
    fn ac_requires_points_even_for_equal_bounds() {
        for scale in [AcScale::Lin, AcScale::Dec, AcScale::Oct] {
            for stop in [1., 10.] {
                assert_invalid_ac_grid(
                    AcSweep {
                        scale,
                        points: 0,
                        start: 1.,
                        stop,
                    },
                    "positive point count",
                );
            }
        }
    }

    #[test]
    fn ac_rejects_invalid_bounds_before_single_point_shortcuts() {
        for scale in [AcScale::Lin, AcScale::Dec, AcScale::Oct] {
            for (start, stop, reason) in [
                (-1., 2., "start frequency"),
                (0., 0., "positive"),
                (2., 0., "stop frequency"),
                (2., -1., "stop frequency"),
                (2., 1., "below start"),
                (f64::NAN, 1., "start frequency must be finite"),
                (f64::INFINITY, 1., "start frequency must be finite"),
                (f64::NEG_INFINITY, 1., "start frequency must be finite"),
                (1., f64::NAN, "stop frequency must be finite"),
                (1., f64::INFINITY, "stop frequency must be finite"),
                (1., f64::NEG_INFINITY, "stop frequency must be finite"),
                (f64::INFINITY, f64::INFINITY, "finite"),
            ] {
                let sweep = AcSweep {
                    scale,
                    points: 1,
                    start,
                    stop,
                };
                assert_invalid_ac_grid(sweep, reason);
            }
        }
    }

    #[test]
    fn ac_rejects_subnormal_bounds_and_linear_samples_but_accepts_min_normal() -> Result<()> {
        let min = f64::MIN_POSITIVE;
        for scale in [AcScale::Lin, AcScale::Dec, AcScale::Oct] {
            let sweep = |start, stop| AcSweep {
                scale,
                points: 1,
                start,
                stop,
            };
            for tiny in [f64::from_bits(1), min.next_down()] {
                assert_invalid_ac_grid(sweep(tiny, min), "start frequency is subnormal");
                assert_invalid_ac_grid(sweep(tiny, tiny), "subnormal");
                assert_invalid_ac_grid(sweep(min, tiny), "below start");
            }
            assert_eq!(sweep(min, min).frequencies()?, [min]);
        }
        let lin = |points, stop| AcSweep {
            scale: AcScale::Lin,
            points,
            start: 0.,
            stop,
        };
        assert_invalid_ac_grid(lin(1, min.next_down()), "stop frequency is subnormal");
        assert_invalid_ac_grid(lin(3, min), "first positive frequency is subnormal");
        assert_eq!(lin(2, min).frequencies()?, [0., min]);
        assert_eq!(lin(3, min * 2.).frequencies()?, [0., min, min * 2.]);
        Ok(())
    }

    #[test]
    fn ac_grids_preserve_indexed_sample_and_endpoint_bits() -> Result<()> {
        use std::f64::consts::{LN_10, SQRT_2};
        for (scale, points, stop, expected) in [
            (AcScale::Lin, 4, 2., [1., 1. + 1. / 3., 1. + 2. / 3., 2.]),
            (
                AcScale::Dec,
                1,
                1000.,
                [1., LN_10.exp(), (2. * LN_10).exp(), 1000.],
            ),
            (AcScale::Oct, 2, 3., [1., SQRT_2, 2., 2. * SQRT_2]),
        ] {
            let sweep = AcSweep {
                scale,
                points,
                start: 1.,
                stop,
            };
            let actual: Vec<_> = sweep.frequencies()?.into_iter().map(f64::to_bits).collect();
            assert_eq!(actual, expected.map(f64::to_bits), "{scale:?}");
        }
        Ok(())
    }

    #[test]
    fn ac_grids_follow_linear_counts_and_logarithmic_density() {
        let grid = |scale, points, start, stop| {
            AcSweep {
                scale,
                points,
                start,
                stop,
            }
            .frequencies()
        };
        assert_eq!(grid(AcScale::Lin, 3, 0., 4.).unwrap(), [0., 2., 4.]);
        assert_eq!(grid(AcScale::Lin, 1, 2., 4.).unwrap(), [2.]);
        assert_eq!(grid(AcScale::Dec, 5, 3., 3.).unwrap(), [3.]);
        let d = grid(AcScale::Dec, 2, 1., 101.).unwrap();
        assert_eq!(d.len(), 5);
        for (i, f) in d.iter().enumerate() {
            assert!((f / 101f64.powf(i as f64 / 4.) - 1.).abs() < 1e-14);
        }
        let oct = grid(AcScale::Oct, 1, 2., 16.).unwrap();
        assert_eq!(oct, [2., 4., 8., 16.]);
        assert!(grid(AcScale::Oct, 1, 0., 1.).is_err());
        assert!(grid(AcScale::Lin, 0, 0., 1.).is_err());
        assert!(grid(AcScale::Lin, 1, 3., 1.).is_err());
    }
}
