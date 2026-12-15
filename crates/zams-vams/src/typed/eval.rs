use super::{Binary, Op, PowPartial, TypedAnalogIr, Unary};
use crate::{Diagnostic, Span};

/// SPICE default operating temperature, 27 degrees Celsius, in kelvin.
pub const DEFAULT_TEMPERATURE_K: f64 = 300.15;
pub(super) const K_OVER_Q: f64 = 1.380_649e-23 / 1.602_176_634e-19;

/// Values of one oriented contribution `f + ddt(q)` and its two Jacobian rows.
/// Columns follow [`TypedAnalogIr::nodes`], then idt states, then [`TypedAnalogIr::delay_taps`] outputs.
#[derive(Clone, Debug, PartialEq)]
pub struct BranchValue {
    pub f: f64,
    pub q: f64,
    pub df_dv: Vec<f64>,
    pub dq_dv: Vec<f64>,
}

#[derive(Clone, Debug, PartialEq)]
pub struct Evaluation {
    pub branches: Vec<BranchValue>,
    /// One residual (-u) and charge (z) per idt call, in state order.
    pub integrators: Vec<BranchValue>,
    /// Launch contributions -u(x) in delay_taps() order.
    pub delay_launches: Vec<BranchValue>,
    /// Only explicit Newton replay can request another iteration.
    pub limited: bool,
    /// Trial points for explicit Newton replay. Empty for fixed-knee evaluation.
    pub limiter_points: Vec<f64>,
}

#[derive(Clone, Copy, Default)]
struct Dual {
    value: f64,
    derivative: f64,
}

impl Dual {
    fn pow_exponent_slope(self, exponent: Self) -> Self {
        let a = self.value;
        let b = exponent.value;
        // a^b ln(a) tends to zero as a approaches zero for b > 0.
        // Its base partial also tends to zero for b > 1. A nonzero
        // seed at a singular base partial still triggers the VM's diagnostic.
        if a == 0. && b > 0. {
            return self.chain(0., if b > 1. { 0. } else { f64::NEG_INFINITY });
        }
        let log = a.ln();
        let value = a.powf(b) * log;
        let base = if self.derivative == 0. {
            0.
        } else {
            a.powf(b - 1.) * (1. + b * log) * self.derivative
        };
        Self {
            value,
            derivative: base + value * log * exponent.derivative,
        }
    }

    fn chain(self, value: f64, slope: f64) -> Self {
        // An unseeded constant has zero derivative even at a vertical tangent.
        let derivative = if self.derivative == 0. {
            0.
        } else {
            slope * self.derivative
        };
        Self { value, derivative }
    }

    fn unary(self, op: Unary) -> Self {
        let x = self.value;
        match op {
            Unary::Not => Self {
                value: f64::from(x == 0.),
                derivative: 0.,
            },
            Unary::Neg => self.chain(-x, -1.),
            Unary::Exp => {
                let y = x.exp();
                self.chain(y, y)
            }
            Unary::Ln => self.chain(x.ln(), x.recip()),
            Unary::Sqrt => {
                let y = x.sqrt();
                self.chain(y, 0.5 / y)
            }
            Unary::Sin => self.chain(x.sin(), x.cos()),
            Unary::Cos => self.chain(x.cos(), -x.sin()),
            Unary::Tanh => {
                let y = x.tanh();
                self.chain(y, 1. - y * y)
            }
        }
    }

    fn binary(self, op: Binary, rhs: Self) -> Self {
        let (a, da) = (self.value, self.derivative);
        let (b, db) = (rhs.value, rhs.derivative);
        let (value, derivative) = match op {
            Binary::Lt => (f64::from(a < b), 0.),
            Binary::Le => (f64::from(a <= b), 0.),
            Binary::Gt => (f64::from(a > b), 0.),
            Binary::Ge => (f64::from(a >= b), 0.),
            Binary::Eq => (f64::from(a == b), 0.),
            Binary::Ne => (f64::from(a != b), 0.),
            Binary::And => (f64::from(a != 0. && b != 0.), 0.),
            Binary::Or => (f64::from(a != 0. || b != 0.), 0.),
            Binary::Add => (a + b, da + db),
            Binary::Sub => (a - b, da - db),
            Binary::Mul => (a * b, da * b + a * db),
            Binary::Div => {
                let y = a / b;
                (y, (da - y * db) / b)
            }
            Binary::Pow => {
                let y = a.powf(b);
                let base = if da == 0. || b == 0. {
                    0.
                } else {
                    b * a.powf(b - 1.) * da
                };
                let exponent = if db == 0. || (a == 0. && b > 0.) {
                    0.
                } else {
                    y * a.ln() * db
                };
                (y, base + exponent)
            }
        };
        Self { value, derivative }
    }
}

impl From<f64> for Dual {
    fn from(value: f64) -> Self {
        Self {
            value,
            derivative: 0.,
        }
    }
}

impl PowPartial {
    fn eval(self, base: Dual, exponent: Dual) -> Dual {
        if matches!(self, Self::Exponent) {
            return base.pow_exponent_slope(exponent);
        }
        let b = exponent.value;
        // For a locally fixed zero exponent the power is identically one,
        // including at zero base. Avoid evaluating the unused negative power.
        if b == 0. && exponent.derivative == 0. {
            return 0.0.into();
        }
        let power = base.binary(Binary::Pow, exponent.binary(Binary::Sub, 1.0.into()));
        exponent.binary(Binary::Mul, power)
    }

    pub(super) fn value(self, base: f64, exponent: f64) -> f64 {
        self.eval(base.into(), exponent.into()).value
    }
}

impl Unary {
    pub(super) fn value(self, x: f64) -> f64 {
        Dual::from(x).unary(self).value
    }
}

impl Binary {
    pub(super) fn value(self, a: f64, b: f64) -> f64 {
        Dual::from(a).binary(self, b.into()).value
    }
}

const FIXED_KNEE: f64 = 80.;
const INITIAL_NEWTON_KNEE: f64 = 40.;

pub(super) fn fixed_limexp(x: f64) -> (f64, f64) {
    let point = x.min(FIXED_KNEE);
    let slope = point.exp();
    (slope * (1. + (x - point)), slope)
}

impl Dual {
    fn fixed_limexp(self) -> Self {
        let (value, slope) = fixed_limexp(self.value);
        self.chain(value, slope)
    }
}

// Only callers of the explicit replay API supply iteration history.
#[derive(Clone, Copy)]
enum Limiter<'a> {
    Fixed,
    Newton(Option<&'a [f64]>),
}

struct Vm<'a> {
    inputs: &'a [f64],
    voltages: usize,
    delay_offset: usize,
    kelvin: f64,
}

impl Op {
    #[cold]
    fn non_finite_message(self, result: Dual, registers: &[Dual]) -> String {
        let arg = |i: usize| registers[i].value;
        match self {
            Op::Unary(op, a) => op.domain_error(arg(a), result.value),
            Op::LimExp { arg: a, .. } if result.value.is_finite() => {
                format!("limexp derivative overflow at argument {:?}", arg(a))
            }
            Op::LimExp { arg: a, .. } => format!("limexp overflow at argument {:?}", arg(a)),
            Op::Binary(Binary::Pow, a, b) | Op::IntegerPow(a, b) if !result.value.is_finite() => {
                super::diagnostics::power_domain_error(arg(a), arg(b))
            }
            Op::Binary(Binary::Pow, a, b) | Op::PowSlope(_, a, b) => {
                format!(
                    "non-finite pow derivative for base {:?} and exponent {:?}",
                    arg(a),
                    arg(b)
                )
            }
            _ => "non-finite expression value or derivative".into(),
        }
    }
}

impl Vm<'_> {
    fn noise(&self, name: &str, row: &super::NoiseRow) -> Result<(f64, f64), Diagnostic> {
        let mut registers = vec![Dual::default(); row.ops.len()];
        self.run(&row.ops, None, &mut registers, |_, x| x.fixed_limexp())?;
        let power = registers[row.power].value;
        if power < 0. {
            return Err(Diagnostic::error(
                "VAMS-EVAL002",
                row.span,
                format!("{name} power must be nonnegative, got {power:?}"),
            ));
        }
        Ok((power, registers[row.exponent].value))
    }

    fn run(
        &self,
        ops: &[(Op, Span)],
        seed: Option<usize>,
        registers: &mut [Dual],
        mut limexp: impl FnMut(usize, Dual) -> Dual,
    ) -> Result<(), Diagnostic> {
        let input = |node: Option<usize>| Dual {
            value: node.map_or(0., |i| self.inputs[i]),
            derivative: f64::from(node.is_some() && node == seed),
        };
        let mut index = 0;
        while index < ops.len() {
            let (op, span) = ops[index];
            let val = match op {
                Op::Constant(value) => value.into(),
                Op::ThermalVoltage => (self.kelvin * K_OVER_Q).into(),
                Op::Temperature => self.kelvin.into(),
                Op::Guard { cond, when, end } => {
                    index = if (registers[cond].value != 0.) == when {
                        index + 1
                    } else {
                        end
                    };
                    continue;
                }
                Op::Select { cond, yes, no } => {
                    registers[if registers[cond].value != 0. { yes } else { no }]
                }
                Op::Voltage(p, n) => input(p).binary(Binary::Sub, input(n)),
                Op::State(site) => input(Some(self.voltages + site)),
                Op::Laplace(_) => return Err(super::error(span, "unbound Laplace output")),
                Op::Delayed(site) => input(Some(self.delay_offset + site)),
                Op::Unary(op, arg) => registers[arg].unary(op),
                Op::IntegerDiv(a, b) => {
                    super::integer_div(registers[a].value, registers[b].value).into()
                }
                Op::IntegerPow(a, b) => {
                    super::integer_pow(registers[a].value, registers[b].value).into()
                }
                Op::Binary(op, a, b) => registers[a].binary(op, registers[b]),
                Op::PowSlope(partial, a, b) => partial.eval(registers[a], registers[b]),
                Op::LimExp { arg, site } => limexp(site, registers[arg]),
            };
            if !val.value.is_finite() || !val.derivative.is_finite() {
                return Err(Diagnostic::error(
                    "VAMS-EVAL002",
                    span,
                    op.non_finite_message(val, registers),
                ));
            }
            registers[index] = val;
            index += 1;
        }
        Ok(())
    }
}

impl TypedAnalogIr {
    /// Evaluates branches and auxiliary equations, including both Jacobians.
    /// Supply node voltages followed by idt states and delayed outputs.
    pub fn evaluate(&self, inputs: &[f64]) -> Result<Evaluation, Diagnostic> {
        self.evaluate_at_temperature(inputs, DEFAULT_TEMPERATURE_K)
    }

    /// Stateless evaluation at the supplied temperature. Above 80, limexp follows
    /// the tangent to exp at 80, with the same first derivative at the knee.
    pub fn evaluate_at_temperature(
        &self,
        inputs: &[f64],
        kelvin: f64,
    ) -> Result<Evaluation, Diagnostic> {
        self.evaluate_inner(inputs, kelvin, Limiter::Fixed)
    }

    /// Evaluates at the supplied temperature in kelvin with caller-owned Newton state.
    /// Each limexp initially uses the
    /// tangent to exp at 40 for arguments above 40. On successive iterations the
    /// knee may advance by one natural-log unit beyond the previous point. At
    /// convergence both the value and slope equal exp(x). Discard a rejected
    /// trial's returned points to replay from the previous state.
    pub fn evaluate_with_limits(
        &self,
        inputs: &[f64],
        kelvin: f64,
        previous: Option<&[f64]>,
    ) -> Result<Evaluation, Diagnostic> {
        self.evaluate_inner(inputs, kelvin, Limiter::Newton(previous))
    }

    fn vm<'a>(&self, inputs: &'a [f64], kelvin: f64) -> Result<Vm<'a>, Diagnostic> {
        self.require_bound_laplace()?;
        let invalid = |msg| Diagnostic::error("VAMS-EVAL001", Span::default(), msg);
        if !kelvin.is_finite() || kelvin <= 0. {
            return Err(invalid("expected a finite positive temperature in kelvin"));
        }
        if inputs.len() != self.input_count() || !inputs.iter().all(|v| v.is_finite()) {
            return Err(invalid(
                "expected one finite value per node voltage, idt state and delay output",
            ));
        }
        Ok(Vm {
            inputs,
            voltages: self.nodes.len(),
            delay_offset: self.nodes.len() + self.integrators.len(),
            kelvin,
        })
    }

    /// Evaluate only the one-sided noise power roots, in noise_rows() order.
    pub fn noise_powers(&self, inputs: &[f64], kelvin: f64) -> Result<Vec<f64>, Diagnostic> {
        let vm = self.vm(inputs, kelvin)?;
        self.noise_rows
            .iter()
            .map(|row| Ok(vm.noise("white_noise", row)?.0))
            .collect()
    }

    /// Evaluate the 1 Hz powers and frequency exponents in flicker_rows() order.
    pub fn flicker_powers(
        &self,
        inputs: &[f64],
        kelvin: f64,
    ) -> Result<Vec<(f64, f64)>, Diagnostic> {
        if let (Some(analysis), Some(row)) = (
            zams_api::noise::white_noise_requirement(),
            self.flicker_rows.first(),
        ) {
            return Err(Diagnostic::error(
                "VAMS-EVAL002",
                row.span,
                format!("{analysis} does not support a declared 1/f flicker noise source"),
            ));
        }
        let vm = self.vm(inputs, kelvin)?;
        self.flicker_rows
            .iter()
            .map(|row| vm.noise("flicker_noise", row))
            .collect()
    }

    /// Fraction of a Newton step allowed by the active limexp arguments.
    /// Limit large forward jumps into the exponential region logarithmically.
    /// Once the allowed increment reaches the knee, the remaining linear tail
    /// needs no damping.
    pub fn damping(&self, old: &[f64], new: &[f64], kelvin: f64) -> f64 {
        if self.limiter_count == 0 {
            return 1.;
        }
        let mut old_args = vec![None::<f64>; self.limiter_count];
        let mut registers = vec![Dual::default(); self.ops.len()];
        let mut alpha = 1_f64;
        for (trial, inputs) in [(false, old), (true, new)] {
            let Ok(vm) = self.vm(inputs, kelvin) else {
                return 0.5;
            };
            let run = vm.run(&self.ops, None, &mut registers, |site, x| {
                if trial {
                    if let Some(a) = old_args[site] {
                        let forward = x.value - a.max(0.);
                        if forward > 2. {
                            // Cross the reverse-biased region freely before limiting
                            // the remaining forward excursion in argument units.
                            let increment = forward.ln_1p();
                            if increment < FIXED_KNEE - a.max(0.) {
                                let step = increment - a.min(0.);
                                alpha = alpha.min(step / (x.value - a));
                            }
                        }
                    }
                } else {
                    old_args[site] = Some(x.value);
                }
                x.fixed_limexp()
            });
            if run.is_err() {
                return alpha.min(0.5);
            }
        }
        alpha
    }

    fn evaluate_inner(
        &self,
        inputs: &[f64],
        kelvin: f64,
        limiter: Limiter<'_>,
    ) -> Result<Evaluation, Diagnostic> {
        let vm = self.vm(inputs, kelvin)?;
        let limiter_points = match limiter {
            Limiter::Fixed => Vec::new(),
            Limiter::Newton(None) => vec![0.; self.limiter_count],
            Limiter::Newton(Some(points)) => {
                if points.len() != self.limiter_count || points.iter().any(|v| !v.is_finite()) {
                    return Err(Diagnostic::error(
                        "VAMS-EVAL001",
                        Span::default(),
                        "expected one finite linearization point per limexp site",
                    ));
                }
                points.to_vec()
            }
        };

        let empty_row = || BranchValue {
            f: 0.,
            q: 0.,
            df_dv: vec![0.; inputs.len()],
            dq_dv: vec![0.; inputs.len()],
        };
        let mut result = Evaluation {
            branches: self.contributions.iter().map(|_| empty_row()).collect(),
            integrators: self.integrators.iter().map(|_| empty_row()).collect(),
            delay_launches: self.delay_taps.iter().map(|_| empty_row()).collect(),
            limiter_points,
            limited: false,
        };
        let mut registers = vec![Dual::default(); self.ops.len()];
        // Seed one independent input at a time. Constant-only partitions
        // still require one value pass.
        for col in 0..inputs.len().max(1) {
            vm.run(&self.ops, Some(col), &mut registers, |site, x| {
                if let Limiter::Newton(previous) = limiter {
                    let knee = previous.map_or(INITIAL_NEWTON_KNEE, |p| {
                        (p[site] + 1.).max(INITIAL_NEWTON_KNEE)
                    });
                    let point = x.value.min(knee);
                    result.limiter_points[site] = point;
                    result.limited |= x.value > knee;
                    let slope = point.exp();
                    x.chain(slope * (1. + (x.value - point)), slope)
                } else {
                    x.fixed_limexp()
                }
            })?;
            let branches = self.contributions.iter().map(|r| (r.f, r.q.unwrap_or(0)));
            let states = self.integrators.iter().map(|r| (r.residual, r.state));
            for ((f, q), out) in branches
                .chain(states)
                .chain(self.delay_taps.iter().map(|s| (s.launch, 0)))
                .zip(
                    result
                        .branches
                        .iter_mut()
                        .chain(&mut result.integrators)
                        .chain(&mut result.delay_launches),
                )
            {
                let f = registers[f];
                let q = registers[q];
                out.f = f.value;
                out.q = q.value;
                if !inputs.is_empty() {
                    out.df_dv[col] = f.derivative;
                    out.dq_dv[col] = q.derivative;
                }
            }
        }
        Ok(result)
    }
}
