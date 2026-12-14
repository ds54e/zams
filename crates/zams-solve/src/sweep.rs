//! DC continuation and frequency-domain small-signal analysis.
use super::{inject, voltage, Analysis, Circuit, DcTerms, Equation, EvalMode};
use crate::linear::Backend;
use crate::sparse_lu::SparseLuBackend;
use crate::{error, Complex64, DcSweep, Result, SensOutput};
use std::sync::atomic::AtomicBool;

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
    /// Output port resistance with independent excitations zeroed, in ohms.
    pub r_out: f64,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AcScale {
    Lin,
    Dec,
    Oct,
}

#[derive(Clone, Copy, Debug)]
pub struct AcSweep {
    pub scale: AcScale,
    /// Total samples for LIN, or intervals per decade/octave for DEC/OCT.
    pub points: usize,
    /// First frequency in Hz.
    pub start: f64,
    /// Upper frequency in Hz. Logarithmic sweeps include an on-grid stop.
    pub stop: f64,
}

#[derive(Clone, Debug)]
pub struct AcPoint {
    pub frequency_hz: f64,
    /// Voltage and branch-current phasors in the same order as the DC solution.
    pub x: Vec<Complex64>,
}

// Indexed grids avoid accumulated roundoff. Snap only an on-grid endpoint
// whose interval count rounded slightly away from an integer.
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

impl DcSweep {
    pub(crate) fn intervals(&self) -> Result<(usize, bool)> {
        let Self {
            start, stop, step, ..
        } = *self;
        if ![start, stop, step].iter().all(|x| x.is_finite())
            || step == 0.
            || (stop > start && step < 0.)
            || (stop < start && step > 0.)
        {
            return Err(error("invalid DC sweep"));
        }
        let delta = stop - start;
        let span = if delta.is_finite() {
            delta / step
        } else {
            stop / step - start / step
        };
        validate_span(span)?;
        // Subtraction can lose most of the significant bits at a large DC
        // offset. Budget roundoff in source units, scaling before addition
        // to avoid overflow, and never snap a substantial fraction of a step.
        let nearest = span.round();
        let eps = f64::EPSILON;
        let tolerance = (eps * start.abs() + eps * stop.abs() + (eps * nearest) * step.abs())
            .min(step.abs() / 8.);
        let aligned = nearest > 0. && (step.mul_add(nearest, start) - stop).abs() <= tolerance;
        Ok((
            if aligned { nearest } else { span.floor() } as usize,
            aligned,
        ))
    }

    /// Applied source values in continuation order, including an on-grid stop.
    pub fn values(&self) -> Result<Vec<f64>> {
        let (n, aligned) = self.intervals()?;
        let Self {
            start, stop, step, ..
        } = *self;
        grid(n + 1, step > 0., |k| {
            if k == 0 {
                start
            } else if k == n && aligned {
                stop
            } else {
                step.mul_add(k as f64, start)
            }
        })
    }
}

fn grid(n: usize, ascending: bool, sample: impl Fn(usize) -> f64) -> Result<Vec<f64>> {
    let mut values = Vec::new();
    values
        .try_reserve_exact(n)
        .map_err(|_| error("sweep exceeds available storage"))?;
    for k in 0..n {
        let v = sample(k);
        if !v.is_finite()
            || values
                .last()
                .is_some_and(|&prev| if ascending { v <= prev } else { v >= prev })
        {
            return Err(error("unrepresentable sweep increment"));
        }
        values.push(v);
    }
    Ok(values)
}

impl AcSweep {
    pub(crate) fn validate(&self) -> Result<()> {
        if self.points == 0
            || !self.start.is_finite()
            || !self.stop.is_finite()
            || self.start < 0.
            || self.stop < self.start
            || (self.scale != AcScale::Lin && self.start == 0.)
        {
            return Err(error("invalid AC frequency sweep"));
        }
        Ok(())
    }

    /// Frequencies in Hz, in solve order. LIN with one point samples the start.
    pub fn frequencies(&self) -> Result<Vec<f64>> {
        self.validate()?;
        if self.start == self.stop || (self.points == 1 && self.scale == AcScale::Lin) {
            return Ok(vec![self.start]);
        }
        if self.scale == AcScale::Lin {
            return grid(self.points, true, |k| {
                if k == self.points - 1 {
                    self.stop
                } else {
                    self.start + (self.stop - self.start) * (k as f64 / (self.points - 1) as f64)
                }
            });
        }
        let log_base = match self.scale {
            AcScale::Dec => std::f64::consts::LN_10,
            AcScale::Oct => std::f64::consts::LN_2,
            AcScale::Lin => unreachable!(),
        };
        let relative = (self.stop - self.start) / self.start;
        let log_range = if relative.is_finite() {
            relative.ln_1p()
        } else {
            self.stop.ln() - self.start.ln()
        };
        let (n, aligned) = log_intervals(log_range / log_base * self.points as f64)?;
        grid(n + 1, true, |k| {
            if k == 0 {
                return self.start;
            }
            if k == n && aligned {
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
            let exponent = log_base * (k as f64 / self.points as f64);
            let ratio = exponent.exp();
            if ratio.is_finite() {
                self.start * ratio
            } else {
                (self.start.ln() + exponent).exp()
            }
        })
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

    // A read-only sweep may evaluate devices with private native history.
    pub(super) fn with_sweep_state<T>(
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
        if !value.is_finite()
            || seed.len() != self.core.init.len()
            || !seed.iter().all(|x| x.is_finite())
        {
            return Err(error("invalid DC prediction"));
        }
        let terms = DcTerms {
            swept: Some(self.sweep_source(source)?.swept(value)?),
            ..DcTerms::CLEAN
        };
        if !self.can_predict_dc() {
            return Ok(None);
        }
        self.predicted_bias(seed, backend, terms)
    }

    fn predicted_bias(
        &self,
        seed: &[f64],
        backend: &Backend,
        terms: DcTerms,
    ) -> Result<Option<Vec<f64>>> {
        // A purity probe may never have visited the extrapolated bias.
        // Save every instance, including private data written only on overshoot.
        let image = {
            let mut workspace = self.workspace.lock().unwrap();
            workspace.dc_stats = Default::default();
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
        };
        match self.dc_newton(0., seed, backend, terms, &AtomicBool::new(false)) {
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
        secant: Option<(&[f64], f64)>,
        backend: &Backend,
        mut terms: DcTerms,
    ) -> Result<Vec<f64>> {
        // Try one direct solve before continuation. An overshoot must not
        // change the limiter history used by the last accepted bias.
        let mut predicted = None;
        if let Some((prior, ratio)) = secant.filter(|_| self.can_predict_dc()) {
            let seed = self.extrapolate(guess, prior, ratio);
            if seed.iter().all(|x| x.is_finite()) {
                predicted = self.predicted_bias(&seed, backend, terms)?;
            }
        }
        let mut x = match predicted {
            Some(x) => x,
            None => self.dc_op_with_terms(0., guess, backend, terms)?,
        };
        if self.switches.is_empty() {
            return Ok(x);
        }
        terms.cold_init = false;
        for _ in 0..32 {
            if !self.update_switches(&x) {
                return Ok(x);
            }
            x = self.dc_op_with_terms(0., &x, backend, terms)?;
        }
        Err(error("DC sweep switch state did not settle"))
    }

    /// Sweep a named independent source at time zero on the assembled circuit.
    /// Predict from the last two accepted biases, falling back to the last point.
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
        self.with_sweep_state(|circuit| {
            let mut points = Vec::<DcPoint>::new();
            let initial = self.initial();
            for &value in values {
                let guess = points.last().map_or(initial.as_slice(), |p| p.x.as_slice());
                let secant = match points.as_slice() {
                    [.., a, b] if a.value != b.value => {
                        let ratio = (value - b.value) / (b.value - a.value);
                        (ratio > 0. && ratio <= 2.).then_some((a.x.as_slice(), ratio))
                    }
                    _ => None,
                };
                let terms = DcTerms {
                    swept: Some(source.swept(value)?),
                    cold_init: points.is_empty(),
                    ..DcTerms::CLEAN
                };
                let x = circuit
                    .sweep_bias(guess, secant, backend, terms)
                    .map_err(|e| error(format!("DC sweep {name}={value}: {e}")))?;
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
            return Err(error("nested DC sweep requires distinct sources"));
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
        self.with_sweep_state(|c| {
            let mut anchor = None;
            for (row, &y) in rows.iter().enumerate() {
                let mut previous = None;
                if let Some((index, switches, image)) = anchor.take() {
                    c.switches = switches;
                    c.native_restore(&image)?;
                    previous = Some(index);
                }
                for (column, &x) in columns.iter().enumerate() {
                    let guess = previous
                        .map_or(self.core.init.as_slice(), |i: usize| points[i].x.as_slice());
                    let terms = DcTerms {
                        swept: Some(inner_source.swept(x)?),
                        swept2: Some(outer_source.swept(y)?),
                        cold_init: previous.is_none(),
                        ..DcTerms::CLEAN
                    };
                    // Never extrapolate across the reset of the inner axis.
                    let secant = (column >= 2).then(|| {
                        let i = points.len() - 1;
                        let (a, b) = (&points[i - 1], &points[i]);
                        (a.x.as_slice(), (x - b.inner) / (b.inner - a.inner))
                    });
                    let solution = c.sweep_bias(guess, secant, backend, terms).map_err(|e| {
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
                        anchor = Some((index, c.switches.clone(), c.native_snapshot()));
                    }
                    previous = Some(index);
                }
            }
            Ok(points)
        })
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
        let resistance = |current: f64| {
            if current == 0. {
                f64::INFINITY
            } else {
                -1. / current
            }
        };
        self.with_sweep_state(|c| {
            let bias = c.operating_point(None, None, backend)?;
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
                crate::adjoint::factor(&w.matrix)?
            };
            let mut work = vec![0.; bias.len()];
            let mut response = vec![0.; bias.len()];
            inject(&mut response, c.residual_row(drive_p), 1.);
            inject(&mut response, c.residual_row(drive_n), -1.);
            lu.solve(&mut response, &mut work);
            let gain = voltage(&response, out_p) - voltage(&response, out_n);
            let input_response = voltage(&response, drive_p) - voltage(&response, drive_n);
            let r_in = if voltage_input {
                resistance(input_response)
            } else {
                input_response
            };

            let mut adjoint = vec![0.; bias.len()];
            inject(&mut adjoint, out_p, 1.);
            inject(&mut adjoint, out_n, -1.);
            lu.solve_transpose(&mut adjoint, &mut work);
            let test_response =
                voltage(&adjoint, c.residual_row(out_p)) - voltage(&adjoint, c.residual_row(out_n));
            if ![gain, input_response, test_response]
                .iter()
                .all(|v| v.is_finite())
            {
                return Err(error("non-finite DC transfer response"));
            }
            let r_out = if current_output {
                resistance(test_response)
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

    #[test]
    fn speculative_linear_failures_are_retryable() {
        for msg in [
            "singular dense matrix pivot",
            "singular sparse pivot at ordered column 0",
            "singular matrix: excessive row-scaled CSC residual",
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
        let values = |start, stop, step| {
            DcSweep {
                source: "v".into(),
                start,
                stop,
                step,
            }
            .values()
        };
        assert_eq!(values(0., 0.3, 0.1).unwrap(), [0., 0.1, 0.2, 0.3]);
        assert_eq!(values(1., 0., -0.3).unwrap().len(), 4);
        assert_eq!(values(3., 3., -1.).unwrap(), [3.]);
        assert_eq!(values(-1e308, 1e308, 1e308).unwrap(), [-1e308, 0., 1e308]);
        assert!(values(0., 1., -0.1).is_err());
        assert!(values(0., 1., 0.).is_err());
        assert!(values(0., f64::NAN, 1.).is_err());
        assert!(values(1e16, 1e16 + 4., 1.).is_err());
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
            assert!((f / 10f64.powf(i as f64 / 2.) - 1.).abs() < 1e-14);
        }
        let oct = grid(AcScale::Oct, 1, 2., 16.).unwrap();
        assert_eq!(oct, [2., 4., 8., 16.]);
        assert!(grid(AcScale::Oct, 1, 0., 1.).is_err());
        assert!(grid(AcScale::Lin, 0, 0., 1.).is_err());
        assert!(grid(AcScale::Lin, 1, 3., 1.).is_err());
    }
}
