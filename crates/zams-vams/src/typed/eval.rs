use super::{Binary, BinaryMath, Op, PowPartial, TypedAnalogIr, Unary};
use crate::{Diagnostic, Span};
use std::cell::RefCell;

mod chunk;

/// SPICE default operating temperature, 27 degrees Celsius, in kelvin.
pub const DEFAULT_TEMPERATURE_K: f64 = 300.15;
pub(super) const K_OVER_Q: f64 = 1.380_649e-23 / 1.602_176_634e-19;

/// Values of one oriented contribution `f + ddt(q)` and its two Jacobian rows.
/// Columns follow [`TypedAnalogIr::nodes`], then idt states, then [`TypedAnalogIr::delay_taps`] outputs, slots and ramps.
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

#[derive(Default)]
struct EvalScratch {
    registers: Vec<Dual>,
    chunks: Vec<chunk::Chunk>,
    old_args: Vec<Option<f64>>,
    event_inputs: Vec<f64>,
}

impl EvalScratch {
    fn with<R>(f: impl FnOnce(&mut Self) -> R) -> R {
        thread_local! {
            static SCRATCH: RefCell<EvalScratch> = RefCell::default();
        }
        SCRATCH.with(|slot| match slot.try_borrow_mut() {
            Ok(mut scratch) => f(&mut scratch),
            // A nested evaluation must leave the outer VM's registers intact.
            Err(_) => f(&mut Self::default()),
        })
    }

    fn reset<T: Default + Clone>(buffer: &mut Vec<T>, len: usize) -> &mut [T] {
        // Keep the allocation but start each program with fresh registers,
        // including slots skipped by guards or left over after an error.
        buffer.clear();
        buffer.resize(len, T::default());
        buffer
    }
}

// Keep the low 32 bits, including unsigned masks. A cast alone would turn
// a non-finite operand into a valid word and hide the domain error.
pub(super) fn word(x: f64) -> Option<i32> {
    x.is_finite().then(|| (x % 4_294_967_296.) as i64 as i32)
}

// Keep the signed zero exponent of a directly seeded base partial. All
// other inactive terms contribute +0, even when the unused slope is singular.
fn pow_tangent(
    a: f64,
    b: f64,
    da: f64,
    db: f64,
    base_slope: impl FnOnce() -> f64,
    exponent_slope: impl FnOnce() -> f64,
) -> f64 {
    if b == 0. && db == 0. {
        return BinaryMath::PowZeroExponent.value(da, b);
    }
    let base = if da == 0. || b == 0. {
        0.
    } else {
        base_slope() * da
    };
    let exponent = if db == 0. || (a == 0. && b > 0.) {
        0.
    } else {
        exponent_slope() * db
    };
    base + exponent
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
        let (value, slope) = op.value_slope(self.value);
        match slope {
            Some(slope) => self.chain(value, slope),
            None => value.into(),
        }
    }

    fn math(self, op: BinaryMath, rhs: Self) -> Self {
        let (value, tangent) = op.evaluate(self.value, rhs.value);
        Self {
            value,
            derivative: tangent(self.derivative, rhs.derivative),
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
            // Floating remainder also handles MIN % -1 and returns NaN on zero.
            Binary::Mod if a.is_finite() && b.is_finite() => {
                let remainder = a % b;
                (if remainder == 0. { 0. } else { remainder }, 0.)
            }
            Binary::Mod => (f64::NAN, 0.),
            Binary::BitAnd | Binary::BitOr | Binary::BitXor | Binary::BitXnor => {
                let (Some(x), Some(y)) = (word(a), word(b)) else {
                    return f64::NAN.into();
                };
                let result = match op {
                    Binary::BitAnd => x & y,
                    Binary::BitOr => x | y,
                    Binary::BitXor => x ^ y,
                    Binary::BitXnor => !(x ^ y),
                    _ => unreachable!(),
                };
                (f64::from(result), 0.)
            }
            Binary::Shl | Binary::Ashl | Binary::Shr | Binary::Ashr => {
                let Some(x) = word(a) else {
                    return f64::NAN.into();
                };
                if !b.is_finite() || b < 0. {
                    return f64::NAN.into();
                }
                // Check the full count. Only arithmetic right shifts retain
                // the sign bit at and beyond the word width.
                let count = b as u32;
                let result = match op {
                    Binary::Shl | Binary::Ashl => x.checked_shl(count).unwrap_or(0),
                    Binary::Shr => (x as u32).checked_shr(count).unwrap_or(0) as i32,
                    Binary::Ashr => x >> count.min(31),
                    _ => unreachable!(),
                };
                (f64::from(result), 0.)
            }
            Binary::Add => (a + b, da + db),
            Binary::Sub => (a - b, da - db),
            Binary::Mul => (a * b, da * b + a * db),
            Binary::Div => {
                let y = a / b;
                (y, (da - y * db) / b)
            }
            Binary::Pow => {
                let y = a.powf(b);
                (
                    y,
                    pow_tangent(a, b, da, db, || b * a.powf(b - 1.), || y * a.ln()),
                )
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
            return b.into();
        }
        let power = base.binary(Binary::Pow, exponent.binary(Binary::Sub, 1.0.into()));
        exponent.binary(Binary::Mul, power)
    }

    pub(super) fn value(self, base: f64, exponent: f64) -> f64 {
        self.eval(base.into(), exponent.into()).value
    }
}

impl Unary {
    // None gives a +0 tangent even for a negative seed.
    fn value_slope(self, x: f64) -> (f64, Option<f64>) {
        match self {
            Self::Not => (f64::from(x == 0.), None),
            Self::Round { .. } => (word(x.round()).map_or(f64::NAN, f64::from), None),
            Self::BitNot => (word(x).map_or(f64::NAN, |n| f64::from(!n)), None),
            // Preserve a signed zero for subsequent real promotion or power.
            Self::IntegerNeg if x == 0. => (-x, None),
            Self::IntegerNeg => (
                word(x).map_or(f64::NAN, |n| f64::from(n.wrapping_neg())),
                None,
            ),
            Self::IntegerAbs => (
                word(x).map_or(f64::NAN, |n| f64::from(n.wrapping_abs())),
                None,
            ),
            Self::Neg => (-x, Some(-1.)),
            Self::Exp => {
                let y = x.exp();
                (y, Some(y))
            }
            Self::Ln => (x.ln(), Some(x.recip())),
            Self::Sqrt => {
                let y = x.sqrt();
                (y, Some(0.5 / y))
            }
            Self::Sin => (x.sin(), Some(x.cos())),
            Self::Cos => (x.cos(), Some(-x.sin())),
            Self::Sinh => (x.sinh(), Some(x.cosh())),
            Self::Cosh => (x.cosh(), Some(x.sinh())),
            Self::Abs if x == 0. => (0., None),
            Self::Abs => (x.abs(), Some(x.signum())),
            Self::Tanh | Self::TanhSlope => {
                let y = x.tanh();
                // 1 - tanh(x)^2 loses the entire slope near saturation.
                let slope = if x.abs() < 1. {
                    1. - y * y
                } else {
                    let e = (-x.abs()).exp();
                    (2. * e / (1. + e * e)).powi(2)
                };
                if matches!(self, Self::Tanh) {
                    (y, Some(slope))
                } else {
                    (slope, Some(-2. * y * slope))
                }
            }
        }
    }

    pub(super) fn value(self, x: f64) -> f64 {
        Dual::from(x).unary(self).value
    }
}

impl Binary {
    pub(super) fn value(self, a: f64, b: f64) -> f64 {
        Dual::from(a).binary(self, b.into()).value
    }
}

impl BinaryMath {
    // Half the radius fits even at MAX, MAX. If halving erased both
    // coordinates, scale first by an exact power of two and retry.
    fn atan2_radius(a: f64, b: f64) -> (f64, f64) {
        let r = (0.5 * a).hypot(0.5 * b);
        if r == 0. && (a != 0. || b != 0.) {
            let scale = 2.0_f64.powi(512);
            return ((0.5 * (a * scale)).hypot(0.5 * (b * scale)), scale);
        }
        (r, 1.)
    }

    pub(super) fn value(self, a: f64, b: f64) -> f64 {
        match self {
            Self::Hypot => a.hypot(b),
            Self::Atan2 => a.atan2(b),
            // LRM 2.4 §4.3.1 uses strict comparisons, so even a signed-zero
            // tie takes b. Propagate the first NaN, including its payload.
            Self::Min | Self::Max if a.is_nan() => a,
            Self::Min if a < b => a,
            Self::Max if a > b => a,
            Self::Min | Self::Max => b,
            // A normal coordinate survives halving. Avoid a second hypot
            // on the ordinary symbolic path.
            Self::Atan2Scale if a.is_normal() || b.is_normal() => 1.,
            Self::Atan2Scale => Self::atan2_radius(a, b).1,
            Self::RadialRatio if b == 0. => 0.,
            Self::RadialRatio => a / b,
            // At the origin the cross term is already a signed, seeded zero.
            Self::Atan2Slope if b == 0. => a,
            // The final division can itself underflow on a very long axis.
            Self::Atan2Slope => a / b + 0.,
            Self::PowZeroExponent if b == 0. && a > 0. => b,
            Self::PowZeroExponent => 0.,
            Self::PowTerm if b == 0. => a + 0.,
            Self::PowTerm => a,
        }
    }

    // Share the partials across Jacobian lanes and the scalar replay path.
    fn evaluate(self, a: f64, b: f64) -> (f64, impl Fn(f64, f64) -> f64) {
        let value = self.value(a, b);
        let (x, y, scale) = match self {
            Self::Hypot if value == 0. => (0., 0., 1.),
            Self::Hypot => (a / value, b / value, 1.),
            Self::Atan2 => {
                let (r, scale) = Self::atan2_radius(a, b);
                if r == 0. {
                    (0., 0., 1.)
                } else {
                    (
                        0.25 * (b * scale / r) / r,
                        -0.25 * (a * scale / r) / r,
                        scale,
                    )
                }
            }
            Self::Atan2Scale
            | Self::RadialRatio
            | Self::Atan2Slope
            | Self::PowZeroExponent
            | Self::Min
            | Self::Max
            | Self::PowTerm => (0., 0., 1.),
        };
        let term = |slope: f64, seed: f64| if seed == 0. { 0. } else { slope * seed };
        (value, move |da, db| match self {
            // Copy the chosen seed exactly. Adding a zero term can erase -0.
            Self::Min | Self::Max if value.is_nan() => value,
            Self::Min | Self::Max if value == b => db,
            Self::Min | Self::Max => da,
            // Only the sign of a zero primal changes.
            Self::PowTerm => da,
            Self::RadialRatio | Self::Atan2Slope if b != 0. => {
                // Same order as Dual::binary(Div), without a reciprocal
                // that could overflow before cancellation.
                (da - value * db) / b
            }
            _ => {
                // Undo the subnormal rescaling after combining the terms so
                // a radial direction can cancel before either term overflows.
                (term(x, da) + term(y, db)) * scale
            }
        })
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

impl Evaluation {
    fn limexp(&mut self, limiter: Limiter<'_>, site: usize, x: f64) -> (f64, f64) {
        let Limiter::Newton(previous) = limiter else {
            return fixed_limexp(x);
        };
        let knee = previous.map_or(INITIAL_NEWTON_KNEE, |p| {
            (p[site] + 1.).max(INITIAL_NEWTON_KNEE)
        });
        let point = x.min(knee);
        self.limiter_points[site] = point;
        self.limited |= x > knee;
        let slope = point.exp();
        (slope * (1. + (x - point)), slope)
    }
}

struct Vm<'a> {
    inputs: &'a [f64],
    voltages: usize,
    delay_offset: usize,
    slot_offset: usize,
    ramp_offset: usize,
    time: f64,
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
            Op::Binary(Binary::Pow, a, b) | Op::Integer(super::IntegerOp::Pow, a, b)
                if !result.value.is_finite() =>
            {
                super::diagnostics::power_domain_error(arg(a), arg(b))
            }
            Op::Binary(Binary::Pow, a, b) | Op::PowSlope(_, a, b) => {
                format!(
                    "non-finite pow derivative for base {:?} and exponent {:?}",
                    arg(a),
                    arg(b)
                )
            }
            Op::Integer(super::IntegerOp::Div, _, b) if arg(b) == 0. => "division by zero".into(),
            Op::Binary(op, _, b) => op
                .domain_error(arg(b))
                .unwrap_or("non-finite expression value or derivative")
                .into(),
            _ => "non-finite expression value or derivative".into(),
        }
    }
}

impl Vm<'_> {
    fn noise(
        &self,
        name: &str,
        row: &super::NoiseRow,
        scratch: &mut EvalScratch,
    ) -> Result<(f64, f64), Diagnostic> {
        let registers = EvalScratch::reset(&mut scratch.registers, row.ops.len());
        self.run(&row.ops, None, registers, |_, x| x.fixed_limexp())?;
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

    // An extracted guard can jump past the last instruction. Report whether
    // that root was evaluated so an inactive comparison cannot look like zero.
    fn run(
        &self,
        ops: &[(Op, Span)],
        seed: Option<usize>,
        registers: &mut [Dual],
        mut limexp: impl FnMut(usize, Dual) -> Dual,
    ) -> Result<bool, Diagnostic> {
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
                    } else if end == ops.len() {
                        return Ok(false);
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
                Op::Slot(i) => input(Some(self.slot_offset + i)),
                Op::Transition(i) => input(Some(self.ramp_offset + i)),
                Op::Time => self.time.into(),
                Op::Laplace(_) => return Err(super::error(span, "unbound Laplace output")),
                Op::Delayed(site) => input(Some(self.delay_offset + site)),
                Op::Unary(op, arg) => registers[arg].unary(op),
                Op::Integer(op, a, b) => op.value(registers[a].value, registers[b].value).into(),
                Op::Binary(op, a, b) => registers[a].binary(op, registers[b]),
                Op::Math(op, a, b) => registers[a].math(op, registers[b]),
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
        Ok(true)
    }
}

impl TypedAnalogIr {
    /// Evaluates branches and auxiliary equations, including both Jacobians.
    /// Supply inputs in [`TypedAnalogIr::input_count`] order.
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
            slot_offset: self.slot_offset(),
            ramp_offset: self.slot_offset() + self.slots,
            time: 0.,
            kelvin,
        })
    }

    /// Evaluate only the one-sided noise power roots, in noise_rows() order.
    pub fn noise_powers(&self, inputs: &[f64], kelvin: f64) -> Result<Vec<f64>, Diagnostic> {
        let vm = self.vm(inputs, kelvin)?;
        EvalScratch::with(|scratch| {
            self.noise_rows
                .iter()
                .map(|row| Ok(vm.noise("white_noise", row, scratch)?.0))
                .collect()
        })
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
        EvalScratch::with(|scratch| {
            self.flicker_rows
                .iter()
                .map(|row| vm.noise("flicker_noise", row, scratch))
                .collect()
        })
    }

    /// Fraction of a Newton step allowed by the active limexp arguments.
    /// Limit large forward jumps into the exponential region logarithmically.
    /// Once the allowed increment reaches the knee, the remaining linear tail
    /// needs no damping.
    pub fn damping(&self, old: &[f64], new: &[f64], kelvin: f64) -> f64 {
        if self.limiter_count == 0 {
            return 1.;
        }
        EvalScratch::with(|scratch| self.damping_inner(old, new, kelvin, scratch))
    }

    fn damping_inner(
        &self,
        old: &[f64],
        new: &[f64],
        kelvin: f64,
        scratch: &mut EvalScratch,
    ) -> f64 {
        // A guarded site may be active only at the trial point.
        let old_args = EvalScratch::reset(&mut scratch.old_args, self.limiter_count);
        let registers = EvalScratch::reset(&mut scratch.registers, self.ops.len());
        let mut alpha = 1_f64;
        for (trial, inputs) in [(false, old), (true, new)] {
            let Ok(vm) = self.vm(inputs, kelvin) else {
                return 0.5;
            };
            let run = vm.run(&self.ops, None, registers, |site, x| {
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
        EvalScratch::with(|scratch| {
            let result = self.empty_evaluation(limiter)?;
            match self.evaluate_chunks(&vm, limiter, scratch, result) {
                Some(result) => Ok(result),
                // A later column can fail at an earlier instruction. Discard
                // partial rows and limiter updates and replay in column order.
                None => self.evaluate_vm(vm, limiter, scratch),
            }
        })
    }

    fn empty_evaluation(&self, limiter: Limiter<'_>) -> Result<Evaluation, Diagnostic> {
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

        let width = self.input_count();
        let empty_row = || BranchValue {
            f: 0.,
            q: 0.,
            df_dv: vec![0.; width],
            dq_dv: vec![0.; width],
        };
        Ok(Evaluation {
            branches: self.contributions.iter().map(|_| empty_row()).collect(),
            integrators: self.integrators.iter().map(|_| empty_row()).collect(),
            delay_launches: self.delay_taps.iter().map(|_| empty_row()).collect(),
            limiter_points,
            limited: false,
        })
    }

    fn output_rows<'a>(
        &'a self,
        result: &'a mut Evaluation,
    ) -> impl Iterator<Item = ((usize, usize), &'a mut BranchValue)> {
        let branches = self.contributions.iter().map(|r| (r.f, r.q.unwrap_or(0)));
        let states = self.integrators.iter().map(|r| (r.residual, r.state));
        branches
            .chain(states)
            .chain(self.delay_taps.iter().map(|s| (s.launch, 0)))
            .zip(
                result
                    .branches
                    .iter_mut()
                    .chain(&mut result.integrators)
                    .chain(&mut result.delay_launches),
            )
    }

    // Scalar reference and diagnostic path. Keep the original seed order,
    // including a single pass for programs with no input columns.
    fn evaluate_vm(
        &self,
        vm: Vm<'_>,
        limiter: Limiter<'_>,
        scratch: &mut EvalScratch,
    ) -> Result<Evaluation, Diagnostic> {
        let inputs = vm.inputs;
        let mut result = self.empty_evaluation(limiter)?;
        let registers = EvalScratch::reset(&mut scratch.registers, self.ops.len());
        for col in 0..inputs.len().max(1) {
            vm.run(&self.ops, Some(col), registers, |site, x| {
                let (value, slope) = result.limexp(limiter, site, x.value);
                x.chain(value, slope)
            })?;
            for ((f, q), out) in self.output_rows(&mut result) {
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

fn run_event<T>(
    ops: &[(Op, Span)],
    voltages: &[f64],
    slots: &[f64],
    time: f64,
    kelvin: f64,
    read: impl FnOnce(&[Dual], bool) -> T,
) -> Result<T, Diagnostic> {
    EvalScratch::with(|scratch| {
        let inputs = &mut scratch.event_inputs;
        inputs.clear();
        inputs.extend_from_slice(voltages);
        inputs.extend_from_slice(slots);
        let vm = Vm {
            inputs,
            voltages: voltages.len(),
            slot_offset: voltages.len(),
            delay_offset: inputs.len(),
            ramp_offset: inputs.len(),
            time,
            kelvin,
        };
        let regs = EvalScratch::reset(&mut scratch.registers, ops.len());
        let active = vm.run(ops, None, regs, |_, x| x.fixed_limexp())?;
        Ok(read(regs, active))
    })
}

pub(super) fn event_values(
    ops: &[(Op, Span)],
    voltages: &[f64],
    slots: &[f64],
    time: f64,
    kelvin: f64,
) -> Result<Vec<f64>, Diagnostic> {
    run_event(ops, voltages, slots, time, kelvin, |regs, _| {
        regs.iter().map(|r| r.value).collect()
    })
}

pub(super) fn guard_value(
    ops: &[(Op, Span)],
    root: usize,
    voltages: &[f64],
    slots: &[f64],
    time: f64,
    kelvin: f64,
) -> Result<Option<f64>, Diagnostic> {
    run_event(ops, voltages, slots, time, kelvin, |regs, active| {
        active.then(|| regs[root].value)
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn compile(body: &str) -> TypedAnalogIr {
        let src = format!("module m(inout electrical a,b); analog begin\n{body}\nend endmodule");
        crate::compile_typed_vams(&src, &Default::default()).unwrap()
    }

    #[test]
    fn shifts_and_bitwise_ops_reject_non_finite_operands_before_conversion() {
        use Binary::*;
        for (op, expected) in [
            (Shl, [-7., -2147483648., 0., 0.]),
            (Ashl, [-7., -2147483648., 0., 0.]),
            (Shr, [-7., 1., 0., 0.]),
            (Ashr, [-7., -1., -1., -1.]),
        ] {
            assert!(op.value(-7., -1.).is_nan());
            for (count, value) in [0., 31., 32., 33.].into_iter().zip(expected) {
                assert_eq!(
                    op.value(-7., count).to_bits(),
                    f64::to_bits(value),
                    "{op:?} {count}"
                );
            }
        }
        for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(word(bad).is_none());
            assert!(Unary::BitNot.value(bad).is_nan());
            for op in [Shl, Ashl, Shr, Ashr, BitAnd, BitOr, BitXor, BitXnor] {
                assert!(op.value(bad, 0.).is_nan(), "{op:?}");
                assert!(op.value(bad, 33.).is_nan(), "{op:?}");
                assert!(op.value(-7., bad).is_nan(), "{op:?}");
            }
        }
    }

    #[test]
    fn integer_stores_only_mark_bias_dependent_rounding_piecewise() {
        use crate::typed::Capabilities;
        let mut options = crate::ElaborateOptions::default();
        options.lint.strict_discontinuity = false;
        let build = |rhs: &str| {
            let src = format!(
                "module m(inout electrical p); integer n;
                analog begin n={rhs}; I(p)<+n*absdelay(V(p),0); end endmodule"
            );
            crate::compile_typed_vams(&src, &options).unwrap()
        };
        for rhs in ["2", "1+1", "2.5", "$temperature"] {
            let ir = build(rhs);
            if rhs == "2" {
                assert!(!ir
                    .ops
                    .iter()
                    .any(|(op, _)| matches!(op, Op::Unary(Unary::Round { .. }, _))));
            }
            let caps = ir.capabilities();
            assert!(!caps.contains(Capabilities::PIECEWISE));
            assert!(caps.contains(Capabilities::ADJOINT));
            assert!(caps.contains(Capabilities::CHECKPOINT));
        }
        let caps = build("V(p)").capabilities();
        assert!(caps.contains(Capabilities::PIECEWISE));
        assert!(!caps.contains(Capabilities::ADJOINT));
        assert!(!caps.contains(Capabilities::CHECKPOINT));
    }

    #[test]
    fn integer_sums_differences_and_negation_wrap_before_promotion() {
        let src = "module m(inout electrical p);
            localparam integer lo=2147483647+1;
            localparam integer hi=lo-1;
            localparam integer neg=-lo;
            integer n;
            analog begin
                n=V(p);
                I(p)<+n+1;
                I(p)<+n-1;
                I(p)<+-n;
                I(p)<+n+1.0;
                I(p)<+-(2**31);
                I(p)<+(2**60)+1;
            end endmodule";
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let flat = crate::compile_vams(src, &opts).unwrap().analog_ir;
        assert_eq!(flat.params["lo"], f64::from(i32::MIN));
        assert_eq!(flat.params["hi"], f64::from(i32::MAX));
        assert_eq!(flat.params["neg"], f64::from(i32::MIN));
        let ir = crate::compile_typed_vams(src, &opts).unwrap();
        for n in [i32::MIN, i32::MAX] {
            let rows = ir.evaluate(&[f64::from(n)]).unwrap().branches;
            let values = [
                f64::from(n.wrapping_add(1)),
                f64::from(n.wrapping_sub(1)),
                f64::from(n.wrapping_neg()),
                f64::from(n) + 1.,
                f64::from(i32::MIN),
                1.,
            ];
            assert_eq!(rows.iter().map(|r| r.f).collect::<Vec<_>>(), values);
        }
        let va = flat.emit_openvaf_va();
        for expr in ["m_$iadd0(n, 1)", "m_$isub0(n, 1)", "m_$ineg(n)"] {
            assert!(va.contains(expr), "{va}");
        }
        for invalid in [f64::INFINITY, f64::NEG_INFINITY, f64::NAN] {
            assert!(Unary::IntegerNeg.value(invalid).is_nan());
            for op in [super::super::IntegerOp::Add, super::super::IntegerOp::Sub] {
                assert!(op.value(invalid, 1.).is_nan());
                assert!(op.value(1., invalid).is_nan());
            }
        }
    }

    #[test]
    fn integer_products_wrap_before_real_promotion() {
        let src = "module m(inout electrical p);
            parameter integer k=2147483647;
            localparam integer square=k*k;
            integer n;
            analog begin
                n=V(p);
                I(p)<+square;
                I(p)<+n*(n*k);
                n=n*n;
                I(p)<+n;
                I(p)<+n*(-0.0);
            end endmodule";
        let mut opts = crate::ElaborateOptions::default();
        opts.lint.strict_discontinuity = false;
        let ir = crate::compile_typed_vams(src, &opts).unwrap();
        for x in [i32::MAX, -i32::MAX, i32::MIN, 65537] {
            let rows = ir.evaluate(&[f64::from(x)]).unwrap().branches;
            let square = x.wrapping_mul(x);
            assert_eq!(rows[0].f, 1.);
            assert_eq!(rows[1].f, f64::from(square.wrapping_mul(i32::MAX)));
            assert_eq!(rows[2].f, f64::from(square));
            assert_eq!(rows[2].df_dv, [0.]);
            assert_eq!(rows[3].f.to_bits(), (-0.0_f64).to_bits());
        }
        let va = crate::compile_vams(src, &opts)
            .unwrap()
            .analog_ir
            .emit_openvaf_va();
        assert!(va.contains("m_$imul0(n, m_$imul1(n, k))"), "{va}");
        assert!(va.contains("m_$iword(x) * m_$iword(y)"), "{va}");
    }

    fn assert_bits(actual: &Evaluation, expected: &Evaluation) {
        let bits = |values: &[f64]| values.iter().map(|v| v.to_bits()).collect::<Vec<_>>();
        assert_eq!(actual.limited, expected.limited);
        assert_eq!(bits(&actual.limiter_points), bits(&expected.limiter_points));
        for (rows, reference) in [
            (&actual.branches, &expected.branches),
            (&actual.integrators, &expected.integrators),
            (&actual.delay_launches, &expected.delay_launches),
        ] {
            assert_eq!(rows.len(), reference.len());
            for (a, b) in rows.iter().zip(reference) {
                assert_eq!(a.f.to_bits(), b.f.to_bits());
                assert_eq!(a.q.to_bits(), b.q.to_bits());
                assert_eq!(bits(&a.df_dv), bits(&b.df_dv));
                assert_eq!(bits(&a.dq_dv), bits(&b.dq_dv));
            }
        }
    }

    fn check_kernels(ir: &TypedAnalogIr, inputs: &[f64]) -> Result<Evaluation, Diagnostic> {
        let vm = ir.vm(inputs, DEFAULT_TEMPERATURE_K).unwrap();
        let limiter = Limiter::Fixed;
        let chunk = ir.evaluate_chunks(
            &vm,
            limiter,
            &mut EvalScratch::default(),
            ir.empty_evaluation(limiter).unwrap(),
        );
        let scalar = ir.evaluate_vm(vm, limiter, &mut EvalScratch::default());
        match &scalar {
            Ok(rows) => assert_bits(&chunk.unwrap(), rows),
            Err(error) => {
                assert!(chunk.is_none());
                assert_eq!(&ir.evaluate(inputs).unwrap_err(), error);
            }
        }
        scalar
    }

    #[test]
    fn crossing_residual_and_latched_ramp_agree_bitwise_across_jacobian_chunks() {
        let src = "module m(inout electrical a,b,c,d,e,f,g,h,out);
            real delta;
            analog begin
                delta=V(a,b)*V(c,d)+sin(V(e,f))-V(g,h);
                I(out)<+delta;
                I(out)<+transition(delta>0.0 ? 1.25 : -0.5, 0, 30p);
            end endmodule";
        let ir = crate::compile_typed_vams(src, &Default::default()).unwrap();
        let g = ir.expr_crossings().next().unwrap();
        let mut slots = [0.];
        for a in [-2., -0., 0., 3., -2.] {
            let v = [a, 0., 0.75, 0.25, 0.5, 0.25, 0.75, 0.5, 0.];
            let residual = ir
                .eval_expr_crossing(g.event, 0., 300., &v, &slots)
                .unwrap()
                .unwrap();
            ir.fire(g.event, 0., 300., &v, &mut slots).unwrap();
            let target = ir.transition_targets(&slots, 300.).unwrap();
            let inputs = [&v[..], &slots, &target].concat();
            let rows = check_kernels(&ir, &inputs).unwrap().branches;
            assert_eq!(residual.to_bits(), rows[0].f.to_bits());
            assert_eq!(rows[1].f, if residual > 0. { 1.25 } else { -0.5 });
            assert_eq!(rows[1].df_dv[10], 1.);
        }
    }

    #[test]
    fn min_max_and_abs_match_folded_parameters_and_both_jacobian_kernels() {
        let tiny = f64::from_bits(1);
        let eps = f64::EPSILON;
        let large = f64::MAX;
        let cases = [-large, -2., -eps, -tiny, -0., 0., tiny, eps, 2., large];
        for a in cases {
            for b in cases {
                let src = format!(
                    "module m(inout electrical a,b);
                     localparam real x={a:e}, y={b:e};
                     localparam real lo=min(x,y), hi=max(x,y), mag=abs(x);
                     analog begin
                        I(a) <+ lo;  I(a) <+ min(x,y); I(a) <+ min(V(a),V(b));
                        I(a) <+ hi;  I(a) <+ max(x,y); I(a) <+ max(V(a),V(b));
                        I(a) <+ mag; I(a) <+ abs(x);   I(a) <+ abs(V(a));
                        I(a) <+ ddt(abs(-V(a)));
                     end endmodule"
                );
                let ir = crate::compile_typed_vams(&src, &Default::default()).unwrap();
                let rows = check_kernels(&ir, &[a, b]).unwrap().branches;
                let left = (a, [1., 0.]);
                let right = (b, [0., 1.]);
                let slope = if a == 0. { 0. } else { a.signum() };
                let expected = [
                    if a < b { left } else { right },
                    if a > b { left } else { right },
                    (a.abs(), [slope, 0.]),
                ];
                // Each triple uses the folded parameter, unseeded call and
                // voltage-dependent call, in that order.
                let (groups, charge) = rows.as_chunks::<3>();
                assert_eq!(groups.len(), expected.len());
                for (group, (value, gradient)) in groups.iter().zip(expected) {
                    for (row, want) in group.iter().zip([[0.; 2], [0.; 2], gradient]) {
                        assert_eq!(row.f.to_bits(), value.to_bits(), "{a:?}, {b:?}");
                        assert_eq!(
                            [row.df_dv[0], row.df_dv[1]].map(f64::to_bits),
                            want.map(f64::to_bits),
                            "{a:?}, {b:?}"
                        );
                    }
                }
                // A zero slope multiplied by the negative seed would give -0.
                assert_eq!(charge[0].q.to_bits(), a.abs().to_bits());
                assert_eq!(charge[0].dq_dv[0].to_bits(), slope.to_bits());
            }
        }
    }

    #[test]
    fn min_max_copy_the_selected_tangent_across_chunk_boundaries() {
        let ir = wide_program(
            9,
            "I(n0) <+ min(V(n0), -2.0*V(n8));
             I(n0) <+ ddt(max(V(n0), -2.0*V(n8)));",
        );
        let mut inputs = [0.; 9];
        inputs[0] = 2.;
        inputs[8] = -1.;
        let rows = check_kernels(&ir, &inputs).unwrap().branches;
        // The product rule produces -0 in every unseeded lane of the right arm.
        for gradient in [&rows[1].df_dv, &rows[2].dq_dv] {
            assert!(gradient[..8]
                .iter()
                .all(|d| d.to_bits() == (-0_f64).to_bits()));
            assert_eq!(gradient[8].to_bits(), (-2_f64).to_bits());
        }
    }

    #[test]
    fn polar_partials_match_ddx_bits_including_signed_origins_and_axes() {
        let ir = compile(
            "I(a) <+ hypot(V(a), V(b));
             I(a) <+ ddx(hypot(V(a), V(b)), V(a));
             I(a) <+ ddx(hypot(V(a), V(b)), V(b));
             I(a) <+ atan2(V(a), V(b));
             I(a) <+ ddx(atan2(V(a), V(b)), V(a));
             I(a) <+ ddx(atan2(V(a), V(b)), V(b));",
        );
        for [a, b] in [
            [0., 0.],
            [-0., 0.],
            [0., -0.],
            [-0., -0.],
            [3., 4.],
            [-1.25, 4.1],
            [1., -0.],
            [-0., -2.],
            [1e-150, -2e-150],
            [1e308, -1e308],
        ] {
            let rows = check_kernels(&ir, &[a, b]).unwrap().branches;
            let radius = a.hypot(b);
            let half = (0.5 * a).hypot(0.5 * b);
            let expected = if radius == 0. {
                for i in [1, 2, 4, 5] {
                    assert_eq!(rows[i].df_dv, [0., 0.]);
                }
                [[0.; 2]; 2]
            } else {
                // Preserve the original operation order away from the origin.
                [
                    [a / radius, b / radius],
                    [0.25 * (b / half) / half, -0.25 * (a / half) / half],
                ]
            };
            for (i, primal, slopes) in [(0, radius, expected[0]), (3, a.atan2(b), expected[1])] {
                assert_eq!(rows[i].f.to_bits(), primal.to_bits());
                for (j, slope) in slopes.into_iter().enumerate() {
                    let bits = rows[i].df_dv[j].to_bits();
                    assert_eq!(
                        bits,
                        (slope + 0.).to_bits(),
                        "({a}, {b}), row {i}, column {j}"
                    );
                    assert_eq!(
                        rows[i + 1 + j].f.to_bits(),
                        bits,
                        "({a}, {b}), row {i}, column {j}"
                    );
                }
            }
        }
    }

    #[test]
    fn negative_seeds_preserve_signed_zero_in_ad_and_ddx() {
        for (expr, node, inputs, expected) in [
            ("hypot(-V(a), V(b))", "a", &[0., 1.][..], 0.0_f64),
            ("hypot(-V(a), V(b))", "a", &[-0., 1.], 0.),
            ("hypot(-V(a), -V(a))", "a", &[0.], -0.),
            ("atan2(-V(a), -V(a))", "a", &[0.], -0.),
            ("atan2(-V(a), V(a))", "a", &[-0.], 0.),
            ("atan2(-V(a), 0)", "a", &[1.], 0.),
            ("atan2(-V(a), 2)", "a", &[1e308], 0.),
            ("pow(0, -V(b))", "b", &[-1.], 0.),
            ("pow(-V(a), 2)", "a", &[-0.], 0.),
            ("pow(-V(a), 2-V(a))", "a", &[-0.], 0.),
            ("pow(V(a), V(b))", "a", &[-0., 2.], 0.),
            ("pow(V(a), -0.0)", "a", &[2.], -0.),
            ("pow(-V(a), -0.0)", "a", &[-2.], 0.),
            ("pow(-2, pow(V(a), -0.0))", "a", &[2.], 0.),
        ] {
            let ir = compile(&format!(
                "I({node}) <+ {expr}; I({node}) <+ ddx({expr}, V({node}));"
            ));
            let rows = check_kernels(&ir, inputs).unwrap().branches;
            let ad = rows[0].df_dv[0].to_bits();
            assert_eq!(ad, expected.to_bits(), "{expr} at {inputs:?}");
            assert_eq!(rows[1].f.to_bits(), ad, "{expr} at {inputs:?}");
        }
    }

    #[test]
    fn least_subnormal_is_not_the_origin() {
        let tiny = f64::from_bits(1);
        assert_eq!(0.5 * tiny, 0.);
        let ir = compile(
            "I(a) <+ hypot(V(a), V(b));
             I(a) <+ ddx(hypot(V(a), V(b)), V(a));",
        );
        let rows = check_kernels(&ir, &[tiny, 0.]).unwrap().branches;
        assert_eq!(rows[0].f.to_bits(), tiny.to_bits());
        assert_eq!(rows[0].df_dv, [1., 0.]);
        assert_eq!(rows[1].f.to_bits(), rows[0].df_dv[0].to_bits());
        assert_eq!(rows[1].df_dv, [0., 0.]);

        // The radial derivative is zero. The transverse derivative -1/tiny
        // genuinely overflows, and must still trigger the VM diagnostic.
        let (angle, tangent) = BinaryMath::Atan2.evaluate(tiny, 0.);
        assert_eq!(angle.to_bits(), tiny.atan2(0.).to_bits());
        assert_eq!(tangent(1., 0.).to_bits(), 0f64.to_bits());
        assert_eq!(tangent(0., 1.), f64::NEG_INFINITY);
        // Check the symbolic values without seeding an overflowing second
        // derivative of hypot or the transverse derivative of atan2.
        let ir = compile(
            "I(a) <+ ddx(hypot(V(a), V(b)), V(b));
             I(a) <+ ddx(atan2(V(a), V(b)), V(a));",
        );
        let regs = event_values(&ir.ops, &[tiny, 0.], &[], 0., DEFAULT_TEMPERATURE_K).unwrap();
        assert_eq!(
            regs[ir.contributions[0].f].to_bits(),
            rows[0].df_dv[1].to_bits()
        );
        assert_eq!(
            regs[ir.contributions[1].f].to_bits(),
            tangent(1., 0.).to_bits()
        );
        for expr in ["atan2(V(a), V(b))", "ddx(atan2(V(a), V(b)), V(b))"] {
            let ir = compile(&format!("I(a) <+ {expr};"));
            let err = check_kernels(&ir, &[tiny, 0.]).unwrap_err();
            assert_eq!(err.code, "VAMS-EVAL002");
            let values = event_values(&ir.ops, &[tiny, 0.], &[], 0., DEFAULT_TEMPERATURE_K);
            assert_eq!(values.is_err(), expr.starts_with("ddx"));
        }
        for expr in ["atan2(V(a), 0)", "atan2(V(a), V(a))", "atan2(0, V(a))"] {
            let ir = compile(&format!("I(a) <+ {expr}; I(a) <+ ddx({expr}, V(a));"));
            let rows = check_kernels(&ir, &[tiny]).unwrap().branches;
            assert_eq!(rows[0].df_dv[0].to_bits(), 0f64.to_bits());
            assert_eq!(rows[1].f.to_bits(), rows[0].df_dv[0].to_bits());
            assert_eq!(rows[1].df_dv, [0.]);
        }
    }

    #[test]
    fn ddx_zero_base_power_checks_the_runtime_exponent_even_without_a_seed() {
        let ir = compile("I(b) <+ ddx(pow(0, V(b)), V(b));");
        for b in [f64::from_bits(1), 0.5, 1., 2.] {
            let row = &check_kernels(&ir, &[b]).unwrap().branches[0];
            assert_eq!(row.f.to_bits(), 0f64.to_bits());
            assert_eq!(row.df_dv, [0.]);
        }
        for b in [-1., -0., 0.] {
            let error = check_kernels(&ir, &[b]).unwrap_err();
            assert_eq!(error.code, "VAMS-EVAL002");
            // A seeded primal pow can fail first and mask a wrongly folded ddx.
            let unseeded = event_values(&ir.ops, &[b], &[], 0., DEFAULT_TEMPERATURE_K).unwrap_err();
            assert_eq!(unseeded, error);
        }
    }

    fn wide_program(nodes: usize, body: &str) -> TypedAnalogIr {
        let ports = (0..nodes).map(|i| format!("n{i}")).collect::<Vec<_>>();
        let sum = ports
            .iter()
            .enumerate()
            .map(|(i, name)| format!("{}*V({name})", i + 1))
            .collect::<Vec<_>>()
            .join(" + ");
        let src = format!(
            "module m(inout electrical {}); analog begin
             I(n0) <+ tanh(({sum})/100) + ddt(sin({sum}));
             {body}
             end endmodule",
            ports.join(",")
        );
        crate::compile_typed_vams(&src, &Default::default()).unwrap()
    }

    #[test]
    fn eight_lane_chunks_match_scalar_bits_at_width_boundaries() {
        for width in [0, 1, 7, 8, 9, 15, 16, 17] {
            let ir = if width == 0 {
                compile("I(gnd) <+ limexp(47) + ddt(-0.0);")
            } else {
                // At width 17 the state and delay output straddle a chunk boundary.
                let (nodes, extra) = if width == 17 {
                    (15, "I(n0) <+ idt(V(n0,n14)) + absdelay(V(n13), 2n);")
                } else {
                    (width, "")
                };
                let last = nodes - 1;
                wide_program(
                    nodes,
                    &format!(
                        "I(n0) <+ V(n0);
                     I(n0) <+ ddt(V(n0));
                     I(n0) <+ V(n0)*(-2.0);
                     I(n0) <+ V(n0) > 0 ? sqrt(V(n0)) : 0;
                     I(n0) <+ limexp(47+V(n0));
                     I(n0) <+ 2147483647 * 2147483647;
                     I(n0) <+ ddx(pow(2+V(n0), 3+V(n{last})), V(n0));
                     I(n0) <+ ddt(ddx(pow(2+V(n0), 3+V(n{last})), V(n{last})));
                     {extra}"
                    ),
                )
            };
            assert_eq!(ir.input_count(), width);
            let mut inputs: Vec<_> = (0..width).map(|i| i as f64 / 16.).collect();
            if width > 0 {
                inputs[0] = -0.;
            }
            for limiter in [
                Limiter::Fixed,
                Limiter::Newton(None),
                Limiter::Newton(Some(&[41.])),
            ] {
                let vm = ir.vm(&inputs, 310.).unwrap();
                // Exercise the chunk kernel itself so a silent scalar retry cannot pass.
                let candidate = ir
                    .evaluate_chunks(
                        &vm,
                        limiter,
                        &mut EvalScratch::default(),
                        ir.empty_evaluation(limiter).unwrap(),
                    )
                    .unwrap();
                let baseline = ir
                    .evaluate_vm(vm, limiter, &mut EvalScratch::default())
                    .unwrap();
                assert_bits(&candidate, &baseline);
                assert_bits(
                    &ir.evaluate_inner(&inputs, 310., limiter).unwrap(),
                    &baseline,
                );
                if width > 0 {
                    let negative_zero = (-0.0_f64).to_bits();
                    assert_eq!(candidate.branches[1].f.to_bits(), negative_zero);
                    assert_eq!(candidate.branches[2].q.to_bits(), negative_zero);
                    for d in &candidate.branches[3].df_dv[1..] {
                        assert_eq!(d.to_bits(), negative_zero);
                    }
                }
            }
        }
    }

    #[test]
    fn non_finite_replay_reports_the_first_column_before_the_first_span() {
        let ir = wide_program(
            17,
            "I(n0) <+ sqrt(V(n15));
             I(n0) <+ sqrt(V(n8));",
        );
        // The first chunk succeeds. In the second, lane 7 fails at the
        // earlier span, but the scalar VM encounters lane 0's error first.
        let inputs = [0.; 17];
        let baseline = ir
            .evaluate_vm(
                ir.vm(&inputs, DEFAULT_TEMPERATURE_K).unwrap(),
                Limiter::Fixed,
                &mut EvalScratch::default(),
            )
            .unwrap_err();
        assert_eq!(baseline.span.line, 4);
        assert_eq!(ir.evaluate(&inputs).unwrap_err(), baseline);
    }

    #[test]
    fn zero_exponent_partial_preserves_seed_dependent_signed_zero() {
        let ir = compile("I(a) <+ ddx(pow(V(a), V(b)), V(a));");
        let inputs = [2., -0.];
        let baseline = ir
            .evaluate_vm(
                ir.vm(&inputs, DEFAULT_TEMPERATURE_K).unwrap(),
                Limiter::Fixed,
                &mut EvalScratch::default(),
            )
            .unwrap();
        assert_eq!(baseline.branches[0].f.to_bits(), (-0.0_f64).to_bits());
        assert_bits(&ir.evaluate(&inputs).unwrap(), &baseline);

        // A seeded zero exponent falls back to scalar replay. Its last
        // column must not change the sign observed for the base partial.
        for (expr, inputs, col) in [
            ("pow(V(a), V(b))", [2., -0.], 0),
            ("pow(V(b), V(a))", [-0., 2.], 1),
        ] {
            let ir = compile(&format!(
                "I(a) <+ {expr}; I(a) <+ ddx({expr}, V({}));",
                ["a", "b"][col]
            ));
            let rows = ir.evaluate(&inputs).unwrap().branches;
            assert_eq!(rows[0].df_dv[col].to_bits(), (-0.0_f64).to_bits());
            assert_eq!(rows[1].f.to_bits(), rows[0].df_dv[col].to_bits());
        }
    }

    #[test]
    fn reused_registers_match_fresh_scalar_passes_bit_for_bit() {
        let ir = compile(
            "I(a) <+ V(a);
            I(b) <+ ddt(V(a));
            I(a) <+ V(a)*V(b);
            I(a,b) <+ V(b) > 0 ? limexp(V(b)) : 1;
            I(a) <+ idt(V(a,b)) + absdelay(V(b), 2n);",
        );
        for a in [-0.0_f64, 0.0, -1.25, -0.0] {
            for b in [81., -2., 0., 41.5] {
                let inputs = [a, b, -0., 0.25];
                for limiter in [
                    Limiter::Fixed,
                    Limiter::Newton(None),
                    Limiter::Newton(Some(&[41.])),
                ] {
                    let expected = ir
                        .evaluate_vm(
                            ir.vm(&inputs, 310.).unwrap(),
                            limiter,
                            &mut EvalScratch::default(),
                        )
                        .unwrap();
                    let actual = match limiter {
                        Limiter::Fixed => ir.evaluate_at_temperature(&inputs, 310.),
                        Limiter::Newton(previous) => {
                            ir.evaluate_with_limits(&inputs, 310., previous)
                        }
                    }
                    .unwrap();
                    assert_bits(&actual, &expected);
                    assert_eq!(actual.branches[0].f.to_bits(), a.to_bits());
                    assert_eq!(actual.branches[1].q.to_bits(), a.to_bits());
                    // Product rule in scalar order: for a = -0 and b < 0
                    // both terms are negative zero.
                    let db = 0.0 * b + a * 1.0;
                    assert_eq!(actual.branches[2].df_dv[1].to_bits(), db.to_bits());
                }
            }
        }
    }

    #[test]
    fn errors_preserve_spans_and_do_not_poison_later_evaluations() {
        let ir = compile("I(a) <+ sqrt(V(a));");
        for a in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY, -1., -0., 0.] {
            let inputs = [a];
            let fresh = ir
                .vm(&inputs, DEFAULT_TEMPERATURE_K)
                .and_then(|vm| ir.evaluate_vm(vm, Limiter::Fixed, &mut EvalScratch::default()))
                .unwrap_err();
            let error = ir.evaluate(&inputs).unwrap_err();
            assert_eq!(error, fresh);
            if a.is_finite() {
                assert_eq!(error.code, "VAMS-EVAL002");
                assert_eq!((error.span.line, error.span.col), (2, 9));
            } else {
                assert_eq!(error.code, "VAMS-EVAL001");
                assert_eq!(error.span, Span::default());
            }
            assert_eq!(
                ir.evaluate(&[4.]).unwrap().branches[0].f.to_bits(),
                2f64.to_bits()
            );
        }
    }

    #[test]
    fn nested_evaluation_keeps_live_registers_and_reuses_the_outer_buffer() {
        let ir = compile("I(a) <+ V(a) + limexp(V(b));");
        let nested = compile("I(a) <+ V(a) + white_noise(V(b));");
        let vm = ir.vm(&[3., 0.], 300.).unwrap();
        let ptr = EvalScratch::with(|scratch| {
            let registers = EvalScratch::reset(&mut scratch.registers, ir.ops.len());
            vm.run(&ir.ops, Some(0), registers, |_, x| {
                let value = nested.evaluate(&[-0., 1.]).unwrap();
                assert_eq!(value.branches[0].f.to_bits(), (-0f64).to_bits());
                let noise = nested.noise_powers(&[0., -0.], 300.).unwrap();
                assert_eq!(noise[0].to_bits(), (-0f64).to_bits());
                assert!(nested.noise_powers(&[0., -1.], 300.).is_err());
                x.fixed_limexp()
            })
            .unwrap();
            let out = registers[ir.contributions[0].f];
            assert_eq!(out.value.to_bits(), 4f64.to_bits());
            assert_eq!(out.derivative.to_bits(), 1f64.to_bits());
            registers.as_ptr()
        });
        ir.evaluate(&[1., 2.]).unwrap();
        EvalScratch::with(|scratch| assert_eq!(ptr, scratch.registers.as_ptr()));
    }

    #[test]
    fn damping_forgets_sites_skipped_at_the_old_point() {
        let ir = compile("I(a) <+ V(a) > 0 ? limexp(V(a)) : 1;");
        let trial = [30.];
        assert!(ir.damping(&[1.], &trial, 300.) < 1.);
        assert_eq!(ir.damping(&[-1.], &trial, 300.).to_bits(), 1f64.to_bits());
    }
}
